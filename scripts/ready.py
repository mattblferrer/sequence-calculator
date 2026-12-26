"""Says whether a pull request is ready to merge, or what is left to do. finish.py does what is left.

usage: python scripts/ready.py [branch or commit]      default: the current commit, compared with origin/main
       python scripts/ready.py --github                makes every open pull request a draft if something is left, and
                                                       ready for review if not. The status "ready to merge" says what

It looks at what main would be after the merge, without changing anything. That is ready if
  - there are no conflicts
  - docs/to_finish/ is empty. A session leaves its remaining steps there, in a file with the name of its branch
  - the code and site data are exactly those that passed the last full check, recorded in docs/ledger/checked.json
  - the titles of the new commits have the right format, see titles.py. --github checks that of the pull request too

So a branch that doesn't change the code or the site data stays ready when main moves on, and any other has to be
finished again after another one is merged.

--github is for the workflow .github/workflows/ready.yml. It needs the program gh and the variable GITHUB_REPOSITORY.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import titles

ROOT = Path(__file__).parent.parent
TO_FINISH = "docs/to_finish"
RECORD = "docs/ledger/checked.json"
CHECKED = "src", "web/data"  # what the full check depends on
MOST_CHARACTERS = 140  # of a status on GitHub


def git(*arguments, folder=ROOT, fine=(0,)):
    """(exit code, output)"""
    result = subprocess.run(["git", *arguments], cwd=folder, capture_output=True, text=True, encoding="utf-8")
    if result.returncode not in fine:
        raise RuntimeError(f"git {' '.join(arguments)} failed:\n{result.stderr}")
    return result.returncode, result.stdout.strip()


def checksums(tree, folder=ROOT):
    """Git's checksums of the folders that the full check depends on"""
    return {path: git("rev-parse", f"{tree}:{path}", folder=folder)[1] for path in CHECKED}


def passed_full_check(tree="HEAD", folder=ROOT):
    code, record = git("show", f"{tree}:{RECORD}", folder=folder, fine=(0, 128))
    return code == 0 and json.loads(record) == checksums(tree, folder)


def bad_titles(head, main, folder=ROOT):
    """The new commits with a title in the wrong format, as a list of short texts"""
    bad = []
    for line in git("log", "--no-merges", "--format=%h %s", f"{main}..{head}", folder=folder)[1].splitlines():
        commit, _, title = line.partition(" ")
        has_rule = git("cat-file", "-e", f"{commit}:scripts/titles.py", folder=folder, fine=(0, 128))[0] == 0
        if has_rule and (mistake := titles.mistake(title)):
            bad.append(f"the title of commit {commit} {mistake}")
    return bad


def whats_left(head="HEAD", main="origin/main", folder=ROOT):
    """What has to be done before the merge, as a list of short texts"""
    conflicts, output = git("merge-tree", "--write-tree", "--name-only", "--no-messages", main, head, folder=folder,
                            fine=(0, 1))
    tree, *files = output.splitlines()
    if conflicts:
        return [f"conflicts with main in {', '.join(dict.fromkeys(files))}"]
    left = []
    if steps := git("ls-tree", "-r", "--name-only", tree, f"{TO_FINISH}/", folder=folder)[1].splitlines():
        left.append(f"steps left in {', '.join(steps)}")
    if not passed_full_check(tree, folder):
        left.append("the full check has to run")
    return left + bad_titles(head, main, folder)


def github(*arguments):
    command = ["gh", *arguments]
    return subprocess.run(command, check=True, capture_output=True, text=True, encoding="utf-8").stdout


def update_pull_requests():
    repo = os.environ["GITHUB_REPOSITORY"]
    for pull in json.loads(github("api", f"repos/{repo}/pulls?state=open&base=main&per_page=100")):
        number, commit = pull["number"], pull["head"]["sha"]
        git("fetch", "--quiet", "origin", f"refs/pull/{number}/head")
        left = whats_left(commit)
        if mistake := titles.mistake(pull["title"], of_pull_request=True):
            left.insert(0, f"the title {mistake}")
        text = f"Not finished: {'; '.join(left)}" if left else "Finished. Merge it once the tests are green too"
        if len(text) > MOST_CHARACTERS:
            text = text[:MOST_CHARACTERS - 3] + "..."
        # Yellow while something is left, because red is for tests that fail.
        github("api", f"repos/{repo}/statuses/{commit}", "-f", f"state={'pending' if left else 'success'}",
               "-f", "context=ready to merge", "-f", f"description={text}")
        if pull["draft"] != bool(left):
            github("pr", "ready", str(number), "--repo", repo, *(["--undo"] if left else []))
        print(f"#{number}: {text}")


def main():
    if sys.argv[1:] == ["--github"]:
        return update_pull_requests()
    if len(sys.argv) > 2 or sys.argv[1:2] in (["-h"], ["--help"]):
        sys.exit(__doc__)
    left = whats_left(*sys.argv[1:])
    print("\n".join(["not finished:", *left]) if left else "ready to merge, once the tests are green")
    sys.exit(1 if left else 0)


if __name__ == "__main__":
    main()
