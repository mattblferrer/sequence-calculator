"""Says whether a pull request is ready to merge, or what is left to do. finish.py does what is left.

usage: python scripts/ready.py [branch or commit]      default: the current commit, compared with origin/main
       python scripts/ready.py --github                makes every open pull request a draft if something is left, and
                                                       ready for review if not. The status "ready to merge" says what

It changes nothing. A branch is ready if
  - there are no conflicts with main
  - finish.py checked its changes, and recorded that in docs/to_finish/, in a file with the name of the branch. The record
    is about the changes and not about main, so it stays valid when others are merged
  - it leaves the files that scripts make alone, such as the ledger and the site data. Only full_check.py changes those
  - the titles of the new commits have the right format, see titles.py
  - no new commit names an AI tool as its author, or says that one made it. Only docs/AI_USE.md says that
--github also checks the pull request itself: its title and text in the same way, that its branch is named after the
change, and that docs/ai_use/ has its row, which ai_use.py writes.
The branch of a full check is ready if its code and site data are exactly those that passed, as recorded in
docs/ledger/checked.json.

--github is for the workflow .github/workflows/ready.yml. It needs the program gh and the variable GITHUB_REPOSITORY.
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

import titles

ROOT = Path(__file__).parent.parent
TO_FINISH = "docs/to_finish"
RECORD = "docs/ledger/checked.json"
CHECKED = "src", "web/data"  # what the full check depends on
# Only full_check.py commits changes to these, or all branches would conflict in them.
MADE = "docs/ledger", "docs/families", "web/data/names", "web/data/terms", "web/data/tables", "web/data/snapshot.json"
MOST_CHARACTERS = 140  # of a status on GitHub
AI_TOOLS = (r"\b(?:claude|anthropic|openai|chatgpt|codex|copilot|gemini|antigravity|cursor|cursoragent|windsurf|aider|"
            r"devin-ai|google-labs-jules)\b")  # without tools whose name is also a common first name
AI_AUTHOR = re.compile(AI_TOOLS + r"|\[bot\]", re.IGNORECASE)
# "Co-Authored-By: Claude", "Generated with [Claude Code]" or a link to a session. Other texts may name the tools.
ATTRIBUTION = re.compile(rf"^\W*co-authored-by:.*{AI_TOOLS}|(?<![a-z])generated (?:with|by|using)\b.{{0,20}}{AI_TOOLS}|"
                         r"^\W*[\w-]+-session: *http", re.IGNORECASE | re.MULTILINE)
BRANCH_NAME = re.compile(r"[a-z0-9]+(?:-[a-z0-9]+)*")  # tools put a / in the names that they generate
LAST_WITH_ANY_NAME = 75  # the pull requests up to this one are from before the rule about names


def git(*arguments, folder=ROOT, fine=(0,), given=None):
    """(exit code, output)"""
    result = subprocess.run(["git", *arguments], cwd=folder, input=given, capture_output=True, text=True,
                            encoding="utf-8")
    if result.returncode not in fine:
        raise RuntimeError(f"git {' '.join(arguments)} failed:\n{result.stderr}")
    return result.returncode, result.stdout.strip()


def checksums(tree, folder=ROOT):
    """Git's checksums of the folders that the full check depends on"""
    return {path: git("rev-parse", f"{tree}:{path}", folder=folder)[1] for path in CHECKED}


def passed_full_check(tree="HEAD", folder=ROOT):
    code, record = git("show", f"{tree}:{RECORD}", folder=folder, fine=(0, 128))
    return code == 0 and json.loads(record) == checksums(tree, folder)


def changed_files(paths, head="HEAD", main="origin/main", folder=ROOT):
    """The files in these folders that the branch changed since it left main"""
    return git("diff", "--name-only", "--no-renames", f"{main}...{head}", "--", *paths, folder=folder)[1].splitlines()


def changes(head="HEAD", main="origin/main", folder=ROOT):
    """A checksum of what the branch changed in the code, its steps and their saved rows, or "" if nothing. It leaves out
    line numbers and the lines around a change, so it stays the same when the branch merges main."""
    paths = ["src", "tools", f":(glob){TO_FINISH}/*.txt", f":(glob){TO_FINISH}/*.csv"]
    if changed_files(paths[2:], head, main, folder):
        paths.append("scripts")  # the steps run these
    diff = git("diff", "--unified=0", "--no-renames", "--no-color", "--no-ext-diff", "--diff-algorithm=myers",
               f"{main}...{head}", "--", *paths, folder=folder)[1]
    return git("patch-id", "--verbatim", folder=folder, given=diff + "\n")[1].split(" ")[0]


def passed_quick_check(head="HEAD", main="origin/main", folder=ROOT):
    wanted = changes(head, main, folder)
    records = git("ls-tree", "--name-only", head, f"{TO_FINISH}/", folder=folder)[1].splitlines()
    return not wanted or any(json.loads(git("show", f"{head}:{file}", folder=folder)[1])["changes"] == wanted
                             for file in records if file.endswith(".json"))


def is_full_check(head="HEAD", main="origin/main", folder=ROOT):
    """Did the full check run on this branch, with exactly the files that it has?"""
    return (bool(changed_files([RECORD], head, main, folder)) and passed_full_check(head, folder)
            and not git("ls-tree", "--name-only", head, f"{TO_FINISH}/", folder=folder)[1])


def bad_titles(head, main, folder=ROOT):
    """The new commits with a title in the wrong format, as a list of short texts"""
    bad = []
    for line in git("log", "--no-merges", "--format=%h %s", f"{main}..{head}", folder=folder)[1].splitlines():
        commit, _, title = line.partition(" ")
        has_rule = git("cat-file", "-e", f"{commit}:scripts/titles.py", folder=folder, fine=(0, 128))[0] == 0
        if has_rule and (mistake := titles.mistake(title)):
            bad.append(f"the title of commit {commit} {mistake}")
    return bad


def attributions(head, main, folder=ROOT):
    """The new commits that name an AI tool as the one who made them, as a list of short texts"""
    bad = []
    commits = git("log", "--format=%h%x00%an <%ae> %cn <%ce>%x00%B%x01", f"{main}..{head}", folder=folder)[1]
    for entry in filter(None, (entry.strip() for entry in commits.split("\x01"))):
        commit, people, message = entry.split("\x00")
        if AI_AUTHOR.search(people):
            bad.append(f"commit {commit} has an AI tool as its author or committer")
        if ATTRIBUTION.search(message):
            bad.append(f"commit {commit} says that an AI tool made it")
    return bad


def has_ai_use(number, head, folder=ROOT):
    """Is there a row for this pull request? The full check moves the older ones to the table."""
    import ai_use  # not at the top, because it imports this file

    texts = [git("show", f"{head}:{path}", folder=folder, fine=(0, 128)) for path in
             (f"{ai_use.ROWS}/{number}.md", ai_use.TABLE)]
    return any(ai_use.number_of(line) == number for code, text in texts if code == 0 for line in text.splitlines())


def wrong_with_pull_request(pull, head, folder=ROOT):
    """What is wrong with the pull request itself, as GitHub describes it, as a list of short texts"""
    number, branch, left = pull["number"], pull["head"]["ref"], []
    if mistake := titles.mistake(pull["title"]):
        left.append(f"the title {mistake}")
    if number > LAST_WITH_ANY_NAME and not BRANCH_NAME.fullmatch(branch):
        left.append("the branch isn't named after the change, like mu-1")
    if ATTRIBUTION.search(pull["body"] or ""):
        left.append("its text says that an AI tool made it")
    if not has_ai_use(number, head, folder):
        left.append(f"docs/ai_use/{number}.md is missing or wrong")
    return left


def whats_left(head="HEAD", main="origin/main", folder=ROOT):
    """What has to be done before the merge, as a list of short texts"""
    conflicts, output = git("merge-tree", "--write-tree", "--name-only", "--no-messages", main, head, folder=folder,
                            fine=(0, 1))
    if conflicts:
        files = output.splitlines()[1:]
        return [f"conflicts with main in {', '.join(dict.fromkeys(files))}"]
    left = []
    if not is_full_check(head, main, folder):
        if made := changed_files(MADE, head, main, folder):
            left.append(f"only full_check.py may change {', '.join(made)}")
        if not passed_quick_check(head, main, folder):
            left.append("finish.py has to check it")
    return left + bad_titles(head, main, folder) + attributions(head, main, folder)


def github(*arguments):
    command = ["gh", *arguments]
    return subprocess.run(command, check=True, capture_output=True, text=True, encoding="utf-8").stdout


def update_pull_requests():
    repo = os.environ["GITHUB_REPOSITORY"]
    for pull in json.loads(github("api", f"repos/{repo}/pulls?state=open&base=main&per_page=100")):
        number, commit = pull["number"], pull["head"]["sha"]
        git("fetch", "--quiet", "origin", f"refs/pull/{number}/head")
        left = wrong_with_pull_request(pull, commit) + whats_left(commit)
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
