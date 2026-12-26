"""Gets the current branch ready to merge: everything that the tests on GitHub can't do.

usage: python scripts/finish.py path/to/oeisdata

It takes about an hour in a cloud session, and longer the first time, to download the b-files. Finish one pull request
at a time, just before it is merged, because the next one then has to include it. The steps are
  1. merge origin/main. It resolves conflicts in the ledger, the tables and generated files. If there are others, it
     stops: resolve them, "git add" the files, and run it again
  2. build, and run the steps in docs/to_finish/, which it then deletes
  3. get the b-files, pack the site data, and run the tests
  4. run check_native on all native sequences, and record what passed in the ledger
  5. commit. It never pushes
If anything fails, it stops and says why. Run it again after fixing that. It does the full check only if the code or
the site data changed since the last one.

A file in docs/to_finish/ has the name of its branch, such as mu-2.txt, and a step on each line: a script in scripts/
and its arguments, where {oeisdata} and {native} stand for the clone and the native build. Text after # is a comment.
What no script can do starts with "by hand:", and then a person or a session has to do it and delete the line.
  fetch_bfiles.py {oeisdata} MU
  multiplicative.py {oeisdata} {native}/fit_multiplicative
"""

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import ready
from ready import RECORD, ROOT, TO_FINISH, git

NATIVE = ROOT / "build" / "native"
MADE_AGAIN = "docs/families/", "web/data/names/", "web/data/terms/", "web/data/snapshot.json", RECORD
WITH_ROWS = "docs/ledger/ledger.csv", "web/data/tables/"


def run(*command):
    print("\n> " + " ".join(map(str, command))[:200], flush=True)
    if subprocess.run(list(map(str, command)), cwd=ROOT).returncode:
        sys.exit(f"\nThis step failed, so the branch isn't finished: {' '.join(map(str, command))[:200]}")


def script(name, *arguments):
    run(sys.executable, ROOT / "scripts" / name, *arguments)


def commit(change, *details):
    """Commits everything, if there is anything. The branch had no changes at the start, so these are all ours."""
    message = "\n\n".join([f"finish: {change}", *details])
    git("add", "--all")
    if git("diff", "--cached", "--quiet", fine=(0, 1))[0]:
        git("commit", "--quiet", "-m", message)
        print(f"committed: {change}")


# ---- merging main ----

def merge_rows(before, ours, theirs):
    """Merges three versions of a table where the first column says which row it is, or None if both changed a row in
    different ways."""
    header = next(csv.reader(io.StringIO(ours)))
    versions = []
    for text in (before, ours, theirs):
        first, *rows = csv.reader(io.StringIO(text)) if text else [header]
        if first != header:
            return None
        versions.append({row[0]: row for row in rows})
    old, mine, other = versions
    merged = {}
    for key in sorted(old.keys() | mine.keys() | other.keys()):
        a, b, c = old.get(key), mine.get(key), other.get(key)
        if b != c and a != b and a != c:
            return None
        row = c if a == b else b
        if row:
            merged[key] = row
    output = io.StringIO()
    csv.writer(output, lineterminator="\n").writerows([header, *merged.values()])
    return output.getvalue()


def resolve(path, folder=ROOT):
    """Resolves the conflicts in a file, if that is possible without a person"""
    if path.startswith(MADE_AGAIN):  # what is in it doesn't matter
        if git("checkout", "--theirs", "--", path, folder=folder, fine=(0, 1))[0]:
            git("rm", "--quiet", "--", path, folder=folder)
        else:
            git("add", "--", path, folder=folder)
        return True
    if not path.startswith(WITH_ROWS):
        return False
    versions = []
    for stage in (1, 2, 3):  # the common ancestor, this branch, and main
        code, text = git("show", f":{stage}:{path}", folder=folder, fine=(0, 128))
        if code and stage != 1:
            return False
        versions.append(text)
    merged = merge_rows(*versions)
    if merged is None:
        return False
    (folder / path).write_text(merged, encoding="utf-8", newline="\n")
    git("add", "--", path, folder=folder)
    return True


def merge(main="origin/main", folder=ROOT):
    """Merges main, and returns the files with conflicts that are left"""
    going_on = git("rev-parse", "--quiet", "--verify", "MERGE_HEAD", folder=folder, fine=(0, 1))[0] == 0
    if not going_on:
        if git("merge", "--no-edit", main, folder=folder, fine=(0, 1))[0] == 0:
            return []
    in_conflict = git("diff", "--name-only", "--diff-filter=U", folder=folder)[1].splitlines()
    left = [path for path in in_conflict if not resolve(path, folder)]
    if not left:
        git("commit", "--quiet", "--no-edit", folder=folder)
    return left


# ---- the steps of a branch ----

def read_steps(text, oeisdata):
    """[(script, arguments)] from a file in docs/to_finish/"""
    steps = []
    for line in text.splitlines():
        words = line.split("#")[0].split()
        if not words:
            continue
        if line.lower().startswith("by hand"):
            sys.exit(f"This step is left, and no script can do it. Delete the line when it is done:\n  {line}")
        if not (ROOT / "scripts" / words[0]).is_file() or Path(words[0]).name != words[0]:
            sys.exit(f"there is no script {words[0]} in scripts/")
        places = {"{oeisdata}": str(oeisdata), "{native}": str(NATIVE)}
        for place, folder in places.items():
            words = [word.replace(place, folder) for word in words]
        steps.append((words[0], words[1:]))
    return steps


def run_steps(files, oeisdata):
    steps = [step for file in files for step in read_steps(file.read_text(encoding="utf-8"), oeisdata)]
    for name, arguments in steps:
        script(name, *arguments)
    for file in files:
        file.unlink()
    commit("Run the steps that were left", "\n".join(dict.fromkeys(name for name, _ in steps)))


# ---- the full check ----

def make_reference(oeisdata):
    """reference/ has to be from the commit of the OEIS that web/data/ is from."""
    made = ROOT / "reference" / "snapshot.json"
    wanted = json.loads((ROOT / "web" / "data" / "snapshot.json").read_text())["oeis_commit"]
    if (found := git("rev-parse", "HEAD", folder=oeisdata)[1]) != wanted:
        sys.exit(f"{oeisdata} is at commit {found}, but web/data/snapshot.json needs {wanted}")
    if not made.exists() or json.loads(made.read_text())["oeis_commit"] != wanted:
        script("import_oeis.py", oeisdata)


def new_sequences():
    """Those that are native, but not in the ledger yet"""
    import families

    ledger = families.read_ledger()
    result = subprocess.run([str(NATIVE / "seqcalc"), "--list"], cwd=ROOT, check=True, capture_output=True, text=True)
    return [id for id in result.stdout.split() if ledger[int(id[1:])].status != "native"]


def full_check(oeisdata):
    new = new_sequences()
    script("fetch_bfiles.py", oeisdata)
    for start in range(0, len(new), 2000):  # Windows limits the length of a command
        script("fetch_bfiles.py", oeisdata, ",".join(new[start:start + 2000]))
    script("pack_site.py", NATIVE / "seqcalc")
    commit("Pack the site data")  # already now, because this script can't be run again with changes left
    # The next step does the same as published_terms, and more.
    run("ctest", "--preset", "native", "--exclude-regex", "published_terms")
    script("families.py", "check", NATIVE / "check_native")
    run(sys.executable, ROOT / "tests" / "test_families.py")
    run(sys.executable, ROOT / "tests" / "test_site_data.py", NATIVE / "seqcalc", "--finishing")
    commit(f"Record {len(new):,} new native sequences" if new else "Update the ledger")
    (ROOT / RECORD).write_text(json.dumps(ready.checksums("HEAD"), indent=2) + "\n", encoding="utf-8", newline="\n")
    commit("Record the full check")


def main():
    if len(sys.argv) != 2 or not Path(sys.argv[1]).is_dir():
        sys.exit(__doc__)
    oeisdata = Path(sys.argv[1]).resolve()
    if git("branch", "--show-current")[1] in ("", "main"):
        sys.exit("switch to the branch of the pull request first")
    merging = git("rev-parse", "--quiet", "--verify", "MERGE_HEAD", fine=(0, 1))[0] == 0
    if not merging and git("status", "--porcelain")[1]:
        sys.exit("There are changes that aren't committed. Commit them, or undo them with \"git restore .\"")

    git("fetch", "--quiet", "origin", "main")
    if left := merge():
        sys.exit("Resolve the conflicts in these files, \"git add\" them, and run this again:\n  " + "\n  ".join(left))
    files = sorted((ROOT / TO_FINISH).glob("*.txt"))
    if files or not ready.passed_full_check():
        make_reference(oeisdata)
        run("cmake", "--preset", "native")
        run("cmake", "--build", "--preset", "native")
        run_steps(files, oeisdata)
    script("families.py", "pages")  # the merge took those of main, and a test compares them with the ledger
    commit("Write the family pages again")
    if not ready.passed_full_check():
        full_check(oeisdata)
    if left := ready.whats_left():
        sys.exit("\nStill not finished: " + "; ".join(left))
    print("\nFinished. Push it, and merge the pull request when all its checks are green.")


if __name__ == "__main__":
    main()
