"""Gets the current branch ready to merge: checks its own sequences, and a sample of the others if the code changed.

usage: python scripts/finish.py path/to/oeisdata [branches]

It takes 10 to 20 minutes, and longer if the branch adds thousands of sequences. Merging other pull requests doesn't
undo it. The steps are
  1. merge origin/main. If there are conflicts, it stops: resolve them, "git add" the files, and run it again
  2. build, and run the tests
  3. try the steps in docs/to_finish/, get the b-files, and run check_native on the sequences that they changed, on new
     compiled-in ones of this branch, and on the sample (including a sample of compiled-in ones already checked by
     merged branches in docs/to_finish/)
  4. undo what the steps wrote, but save the rows of the tables that they changed in docs/to_finish/. Also record there
     that these changes were checked, how many new sequences this branch adds to each family, and any new compiled-in IDs
     it added
  5. commit. It never pushes
If anything fails, it stops and says why. Run it again after fixing that. The files that the steps make, the site data
and the ledger only change in the next full check, see full_check.py. Otherwise, all branches would conflict in them.

A file in docs/to_finish/ has the name of its branch, such as mu-2.txt, and a step on each line: a script in scripts/
and its arguments, where {oeisdata} and {native} stand for the clone and the native build. Text after # is a comment.
What no script can do starts with "by hand:", and then a person or a session has to do it and delete the line.
  fetch_bfiles.py {oeisdata} MU
  multiplicative.py {oeisdata} {native}/fit_multiplicative

The rows go into a file such as mu-2.csv, which looks like the tables. A sequence without anything after its number lost
its row. The full check puts these rows into the tables instead of running the steps again, except for families.py, which
changes the ledger. See D42.

Branches that were merged without saved rows need their steps run once more. To do that before the full check, name them
on a new branch, such as "python scripts/finish.py path/to/oeisdata ff-totients,restricted-growth". Name those with the
same steps together, because each step then only runs once.
"""

import csv
import io
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import families
import ready
from ready import MADE, ROOT, TO_FINISH, git
from recurrences import COLUMNS, csv_line, write_table

NATIVE = ROOT / "build" / "native"
TABLES = "web/data/tables"
WRONG = ("tools/wrong_bfiles.csv", "tools/wrong_terms.csv")
LEDGER_SCRIPT = "families.py"  # the only one that changes the ledger and its pages
AT_ONCE = 2000  # sequences for one command, because Windows limits its length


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

def take_from_main(path, main="origin/main", folder=ROOT):
    if git("cat-file", "-e", f"{main}:{path}", folder=folder, fine=(0, 128))[0]:
        git("rm", "--quiet", "--force", "--", path, folder=folder)
    else:
        git("checkout", main, "--", path, folder=folder)


def merge(main="origin/main", folder=ROOT):
    """Merges main, and returns the files with conflicts that are left. It takes the files that scripts make from main."""
    going_on = git("rev-parse", "--quiet", "--verify", "MERGE_HEAD", folder=folder, fine=(0, 1))[0] == 0
    if not going_on:
        if git("merge", "--no-edit", main, folder=folder, fine=(0, 1))[0] == 0:
            return []
    left = []
    for path in git("diff", "--name-only", "--diff-filter=U", folder=folder)[1].splitlines():
        if path.startswith(MADE):
            take_from_main(path, main, folder)
        else:
            left.append(path)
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
        steps.append((words[0], tuple(words[1:])))
    return steps


def merged_branches(commit="origin/main", folder=ROOT):
    """The branches with files in docs/to_finish/, in the order in which they were merged. Later ones can use the rows of
    earlier ones, and replace them."""
    there = {Path(file).stem for file in
             git("ls-tree", "--name-only", commit, f"{TO_FINISH}/", folder=folder)[1].splitlines()}
    # Every branch with steps has a record. Its rows don't count here, because they can come later.
    added = git("log", "--first-parent", "-m", "--diff-filter=A", "--name-only", "--format=", commit, "--",
                f":(glob){TO_FINISH}/*.json", folder=folder)[1].splitlines()
    newest_first = dict.fromkeys(Path(file).stem for file in added if file)
    return [name for name in reversed(newest_first) if name in there] + sorted(there - newest_first.keys())


def saved_rows(branch):
    return ROOT / TO_FINISH / f"{branch}.csv"


def run_steps(branch, oeisdata, done, use_saved=True):
    """Runs the steps of a branch that aren't in done, and adds them to it. If its rows are saved, they go into the tables,
    and only the steps that change the ledger run."""
    file = ROOT / TO_FINISH / f"{branch}.txt"
    steps = read_steps(file.read_text(encoding="utf-8"), oeisdata) if file.exists() else []
    if use_saved and saved_rows(branch).exists():
        print(f"\n> the saved rows of {branch}", flush=True)
        put_rows(saved_rows(branch).read_text(encoding="utf-8"))
        steps = [step for step in steps if step[0] == LEDGER_SCRIPT]
    for name, arguments in steps:
        if (name, arguments) not in done:
            script(name, *arguments)
            done[name, arguments] = True


def own_branches(named=()):
    """The names of the files in docs/to_finish/ whose steps this branch has to run: those with steps or rows that it
    adds or changes, and the named ones."""
    files = ready.changed_files([f":(glob){TO_FINISH}/*.txt", f":(glob){TO_FINISH}/*.csv"])
    names = {Path(file).stem for file in files} | set(named)
    own = {name for name in names if (ROOT / TO_FINISH / f"{name}.txt").exists()}
    if alone := [name for name in sorted(names - own) if saved_rows(name).exists()]:
        sys.exit(f"{TO_FINISH}/ has rows but no steps for {', '.join(alone)}, so they can't be checked")
    return own


# ---- the quick check ----

def make_reference(oeisdata):
    """reference/ has to be from the commit of the OEIS that web/data/ is from."""
    made = ROOT / "reference" / "snapshot.json"
    wanted = json.loads((ROOT / "web" / "data" / "snapshot.json").read_text())["oeis_commit"]
    if (found := git("rev-parse", "HEAD", folder=oeisdata)[1]) != wanted:
        sys.exit(f"{oeisdata} is at commit {found}, but web/data/snapshot.json needs {wanted}")
    if not made.exists() or json.loads(made.read_text())["oeis_commit"] != wanted:
        script("import_oeis.py", oeisdata)


def build(oeisdata):
    make_reference(oeisdata)
    run("cmake", "--preset", "native")
    run("cmake", "--build", "--preset", "native")


def native_sequences():
    result = subprocess.run([str(NATIVE / "seqcalc"), "--list"], cwd=ROOT, check=True, capture_output=True, text=True)
    return result.stdout.split()


def fetch_bfiles(oeisdata, sequences):
    for start in range(0, len(sequences), AT_ONCE):
        script("fetch_bfiles.py", oeisdata, ",".join(sequences[start:start + AT_ONCE]))


def read_rows(text):
    """{sequence: its rows} of a table"""
    rows = {}
    for row in list(csv.reader(io.StringIO(text)))[1:]:
        rows.setdefault(row[0], []).append(row)
    return rows


def table_rows():
    return {sequence: rows for file in sorted((ROOT / TABLES).glob("*.csv"))
            for sequence, rows in read_rows(file.read_text(encoding="utf-8")).items()}


def different(before, after):
    return {sequence for sequence in before.keys() | after.keys() if before.get(sequence) != after.get(sequence)}


def changed_rows(before, after):
    """The text of a file with the rows that changed, see the top"""
    return csv_line(COLUMNS) + "".join(csv_line(row) for sequence in sorted(different(before, after))
                                       for row in after.get(sequence, [[sequence] + [""] * (len(COLUMNS) - 1)]))


def put_rows(text, folder=ROOT / TABLES):
    """Puts the rows from changed_rows into the tables."""
    if next(csv.reader(io.StringIO(text)), None) != list(COLUMNS):
        sys.exit("The saved rows don't have the columns of the tables, so they have to be made again")
    rows = read_rows(text)
    lines = [(int(sequence[1:]), csv_line(row)) for sequence, some in rows.items() for row in some if any(row[1:])]
    write_table(folder, lines, stays=lambda row: row["sequence"] not in rows)


def only_rows_changed():
    """Did the steps only change the tables and the ledger? Anything else can't be saved."""
    files = git("status", "--porcelain", "--untracked-files=all", "--", *MADE)[1].splitlines()
    # Without the two letters before the path. git() strips the output, so the first line can lack a space.
    return all(line.split(maxsplit=1)[1].startswith((TABLES, "docs/ledger", "docs/families")) for line in files)


def checked_compiled(main="origin/main", folder=ROOT):
    """Compiled-in sequence IDs already checked and recorded by merged branches in docs/to_finish/*.json."""
    files = git("ls-tree", "--name-only", main, f"{TO_FINISH}/", folder=folder)[1].splitlines()
    found = set()
    for path in files:
        if path.endswith(".json"):
            data = json.loads(git("show", f"{main}:{path}", folder=folder)[1])
            found.update(data.get("compiled", ()))
    return found


def sample(ledger, extra=()):
    """The same ones every time: every 25th native sequence of a family, but at least 20, or all if it has fewer.
    extra holds compiled-in IDs already checked on merged branches that aren't marked native in the ledger yet."""
    of_family = {}
    for id, row in sorted(ledger.items()):
        sequence = f"A{id:06}"
        if row.status == "native" or sequence in extra:
            of_family.setdefault(row.family, []).append(sequence)
    return {sequence for ids in of_family.values() for sequence in ids[::max(1, min(25, len(ids) // 20))]}


def count_by_family(sequences, ledger):
    """{code of the family: how many of these are in it}, such as {"FM": 9125}"""
    names = [ledger[int(sequence[1:])].family for sequence in sequences]
    return dict(sorted(Counter(families.CODES.get(name, name) for name in names).items()))


def check_native(sequences):
    """Prints only what failed, because there can be thousands."""
    for start in range(0, len(sequences), AT_ONCE):
        some = sequences[start:start + AT_ONCE]
        print(f"\n> check_native, {start + len(some):,} of {len(sequences):,} sequences", flush=True)
        result = subprocess.run([str(NATIVE / "check_native"), "--only", ",".join(some)], cwd=ROOT, capture_output=True,
                                text=True)
        *lines, last = result.stdout.splitlines() or [""]
        if result.returncode:
            wrong = [line for line in lines if line.startswith("A") and not line.endswith(" 0 wrong")]
            sys.exit("\n".join([*wrong, last, result.stderr, "check_native failed, so the branch isn't finished"]))
        print(last)


def run_own_steps(own, oeisdata):
    """Runs the steps of these branches, after putting in the saved rows of those that were merged before them. Returns
    {branch: the text with its rows}, the sequences that changed, and the new ones of branches that aren't merged."""
    merged, done, texts, changed, new = merged_branches(), {}, {}, set(), set()
    for name in merged + sorted(own - set(merged)):
        if len(texts) == len(own):
            break  # those that were merged later don't matter for these
        if name not in own:
            if saved_rows(name).exists():
                run_steps(name, oeisdata, done)
            elif (ROOT / TO_FINISH / f"{name}.txt").exists():
                print(f"{name} was merged before and has no saved rows, so the steps can't use what it adds")
            continue
        before = table_rows()
        run_steps(name, oeisdata, done, use_saved=False)
        after = table_rows()
        texts[name] = changed_rows(before, after)
        changed |= different(before, after)
        if name not in merged:  # the records of the others already count theirs
            new |= after.keys() - before.keys()
    return texts, changed, new


def quick_check(oeisdata, own_names):
    """What to record: how many sequences it checked, how many new ones this branch adds per family, and its new
    compiled-in sequence IDs. Also {branch: the text with its rows}, which is empty if they can't be saved."""
    build(oeisdata)
    run("ctest", "--preset", "native", "--exclude-regex", "published_terms")
    ledger = families.read_ledger()
    known = {f"A{id:06}" for id, row in ledger.items() if row.status == "native"}
    earlier = checked_compiled()
    chosen = sample(ledger, earlier) if ready.changed_files(["src", "tools"]) else set()
    try:
        rows, own, new = run_own_steps(own_names, oeisdata)
        if rows and not only_rows_changed():
            print("\nThe steps change more than the tables and the ledger, so the full check has to run them again")
            rows = {}
        native = native_sequences()
        if gone := sorted(known - set(native)):
            print(f"\n{len(gone):,} sequences aren't native anymore: {', '.join(gone[:20])}{', ...' * (len(gone) > 20)}")
        own_compiled = sorted(set(native) - table_rows().keys() - known - earlier)
        own |= set(own_compiled)
        for path in WRONG:
            wrong_before = read_rows(git("show", f"origin/main:{path}", fine=(0, 128))[1])  # 128 if it is new
            own |= different(wrong_before, read_rows((ROOT / path).read_text(encoding="utf-8")))
        sequences = [sequence for sequence in native if sequence in own | chosen]
        print(f"\n{len(own & set(native)):,} sequences of this branch, and {len(sequences):,} with the sample")
        fetch_bfiles(oeisdata, sequences)
        check_native(sequences)
    finally:  # there were no other changes before, so this only undoes what the steps wrote
        git("restore", "--staged", "--worktree", "--source=HEAD", "--", *MADE)
        git("clean", "--force", "--quiet", "-d", "--", *MADE)
    new = (new & set(native) | set(own_compiled)) - known - earlier
    record = {"sequences_checked": len(sequences), "new": count_by_family(new, ledger)}
    if own_compiled:
        record["compiled"] = own_compiled
    return record, rows


def save_rows(own_names, rows):
    """Writes the files with the rows, and removes older ones that aren't right anymore."""
    for name in own_names:
        if name in rows:
            saved_rows(name).write_text(rows[name], encoding="utf-8", newline="\n")
        else:
            saved_rows(name).unlink(missing_ok=True)
    commit("Save the rows of the steps")


def leave_made_files():
    """Takes the files that scripts make from main, if an older version of this script committed them."""
    if made := ready.changed_files(MADE):
        for path in made:
            take_from_main(path)
        commit("Leave the files that scripts make to the full check")


def start(most=1):
    """The clone and the branch, after checking that there are at most so many arguments and that everything is
    committed"""
    if not 2 <= len(sys.argv) <= most + 1 or not Path(sys.argv[1]).is_dir():
        sys.exit(sys.modules["__main__"].__doc__)
    merging = git("rev-parse", "--quiet", "--verify", "MERGE_HEAD", fine=(0, 1))[0] == 0
    if not merging and git("status", "--porcelain")[1]:
        sys.exit("There are changes that aren't committed. Commit them, or undo them with \"git restore .\"")
    git("fetch", "--quiet", "origin", "main")
    return Path(sys.argv[1]).resolve(), git("branch", "--show-current")[1]


def main():
    oeisdata, branch = start(most=2)
    if branch in ("", "main") or branch.startswith("full-check"):
        sys.exit("switch to the branch of the pull request first. The full check is scripts/full_check.py")
    if ready.changed_files([TABLES]) and not own_branches():
        sys.exit(f"This branch changes {TABLES}/. Put the scripts that do that in {TO_FINISH}/{branch}.txt instead")
    if left := merge():
        sys.exit("Resolve the conflicts in these files, \"git add\" them, and run this again:\n  " + "\n  ".join(left))
    leave_made_files()
    named = sys.argv[2].split(",") if len(sys.argv) == 3 else []
    if missing := [name for name in named if not (ROOT / TO_FINISH / f"{name}.txt").exists()]:
        sys.exit(f"{TO_FINISH}/ has no steps for {', '.join(missing)}")
    if named or not ready.passed_quick_check():
        own = own_branches(named)
        checked, rows = quick_check(oeisdata, own)
        save_rows(own, rows)  # before the record, because that is also about the rows
        record = ROOT / TO_FINISH / f"{branch.replace('/', '-')}.json"
        record.parent.mkdir(exist_ok=True)
        text = json.dumps({"changes": ready.changes(), **checked}, indent=2)
        record.write_text(text + "\n", encoding="utf-8", newline="\n")
        commit("Record the quick check")
    if left := ready.whats_left():
        sys.exit("\nStill not finished: " + "; ".join(left))
    print("\nFinished. Push it, and merge the pull request when all its checks are green.")


if __name__ == "__main__":
    main()
