"""Finds the newest commit that passed everything, which the branch prod points to. The site is made from prod.

usage: python scripts/prod.py              print the commit where prod should be, without looking at the tests on GitHub
       python scripts/prod.py --github     move prod there, for .github/workflows/prod.yml

It looks at the commits that main had since prod, the newest first, and takes the first one where
  - the code and site data are exactly those that passed the last full check, and no steps are left
  - all tests on GitHub are green
If others were merged while a full check ran, main has more than what was checked. Then it is the last commit of the
branch of the full check. Changes to the page or the docs don't need a full check, so they get to prod right away if
nothing else is waiting for one.

prod only ever moves forward, along commits that are in main. So merge pull requests with a merge commit: after "Squash
and merge", the commit that was checked isn't in main.
--github needs the program gh and the variable GITHUB_REPOSITORY.
"""

import json
import os
import sys

import ready
from ready import ROOT, git

PROD = "origin/prod"


def passed(commit, folder=ROOT):
    steps = git("ls-tree", "--name-only", commit, f"{ready.TO_FINISH}/", folder=folder)[1]
    return not steps and ready.passed_full_check(commit, folder)


def candidates(main="origin/main", prod=PROD, folder=ROOT):
    """The commits that prod could move to, the newest first"""
    missing, now = git("rev-parse", "--quiet", "--verify", prod, folder=folder, fine=(0, 1))
    new = main if missing else f"{prod}..{main}"
    for line in git("log", "--first-parent", "--format=%H %P", new, folder=folder)[1].splitlines():
        commit, *parents = line.split(" ")
        if passed(commit, folder):
            yield commit
        elif len(parents) == 2 and parents[1] == now:
            return  # the merge of the full check that prod is at. The rest is older
        elif len(parents) == 2 and ready.is_full_check(parents[1], parents[0], folder):
            yield parents[1]


def is_green(commit):
    """Did the tests on GitHub run for this commit, and are all of them green?"""
    path = f"repos/{os.environ['GITHUB_REPOSITORY']}/actions/runs?head_sha={commit}&per_page=100"
    runs = [run for run in json.loads(ready.github("api", path))["workflow_runs"] if run["name"] == "tests"]
    return bool(runs) and all(run["conclusion"] == "success" for run in runs)


def main():
    if sys.argv[1:] not in ([], ["--github"]):
        sys.exit(__doc__)
    on_github = sys.argv[1:] == ["--github"]
    commit = next((commit for commit in candidates() if not on_github or is_green(commit)), None)
    if not commit:
        return print("prod stays where it is: nothing newer has passed everything")
    print("prod should be at " + git("log", "-1", "--format=%h %s", commit)[1])
    if on_github:
        git("push", "origin", f"{commit}:refs/heads/prod")  # Git refuses this if it isn't a step forward
        print("moved it there")
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
            output.write("moved=true\n")  # then the workflow publishes the site


if __name__ == "__main__":
    main()
