"""Checks all native sequences, for everything that was merged since the last time, and writes the files that scripts make.

usage: python scripts/full_check.py path/to/oeisdata

It takes about an hour in a cloud session, and longer the first time, to download the b-files. Other pull requests can be
merged while it runs: the next full check covers them. The steps are
  1. make the branch full-check-... from origin/main
  2. build, and go through docs/to_finish/ in the order of the merges: put the saved rows of each branch into the tables,
     or run its steps if it has none, which can take hours. finish.py can save them before, see there. It then empties
     that folder, and moves the rows in docs/ai_use/ to docs/AI_USE.md
  3. get the b-files, pack the site data, and run the tests
  4. run check_native on all native sequences, and record what passed in the ledger
  5. commit. It never pushes
If anything fails, it stops and says why. Then find the pull request that caused it, among those that it lists at the
start, and fix that in a new one. After that is merged, run this again. On a branch full-check-... it goes on where it
stopped, so it can also check one that you made yourself, such as for an update of the OEIS data.
"""

import json
import sys

import ai_use
import finish
import ready
from finish import NATIVE, commit, git, run, script
from ready import RECORD, ROOT, TO_FINISH


def switch(branch):
    """To the branch of this check"""
    if branch.startswith("full-check"):
        return
    name = "full-check-" + git("rev-parse", "--short", "origin/main")[1]
    exists = git("rev-parse", "--quiet", "--verify", f"refs/heads/{name}", fine=(0, 1))[0] == 0
    git("switch", "--quiet", *([name] if exists else ["--no-track", "--create", name, "origin/main"]))
    print(f"on the branch {name}")


def print_merged():
    last = git("log", "-1", "--format=%H", "--", RECORD)[1]
    print("since the last full check:")
    print(git("log", "--first-parent", "--format=- %h %s", f"{last}..HEAD")[1], flush=True)


def full_check(oeisdata):
    script("fetch_bfiles.py", oeisdata)
    ledger = finish.families.read_ledger()
    new = [id for id in finish.native_sequences() if ledger[int(id[1:])].status != "native"]
    finish.fetch_bfiles(oeisdata, new)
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
    oeisdata, branch = finish.start()
    switch(branch)
    waiting = sorted((ROOT / TO_FINISH).glob("*"))
    if not waiting and ready.passed_full_check():
        return print("Everything here already passed the full check.")
    print_merged()
    finish.build(oeisdata)
    done = {}
    for name in finish.merged_branches("HEAD"):
        finish.run_steps(name, oeisdata, done)
    for file in waiting:
        file.unlink()
    ai_use.collect()
    commit("Run the steps of the merged branches", "\n".join(dict.fromkeys(name for name, _ in done)))
    full_check(oeisdata)
    if left := ready.whats_left():
        sys.exit("\nStill not finished: " + "; ".join(left))
    print("\nFinished. Push it, and open a pull request with the title \"finish: Record the full check\".")


if __name__ == "__main__":
    main()
