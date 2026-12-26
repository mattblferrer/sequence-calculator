"""Tests in small Git repositories when a branch counts as ready to merge, and which conflicts finish.py resolves. Also
the format of titles."""

import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import finish  # noqa: E402
import ready  # noqa: E402
import titles  # noqa: E402

HEADER = "sequence,status,note\n"
LEDGER = "docs/ledger/ledger.csv"


class Repository:
    def __init__(self, name):
        self.folder = Path(name)
        self.git("init", "--quiet", "--initial-branch=main")
        for key, value in (("name", "Test"), ("email", "test@example.com")):
            self.git("config", f"user.{key}", value)
        self.git("config", "commit.gpgsign", "false")
        self.save({"src/a.cpp": "1\n", "web/data/snapshot.json": "1\n", "docs/families/README.md": "1 native\n",
                   LEDGER: HEADER + "A000001,todo,\nA000002,todo,\nA000003,todo,\n"})
        self.record()

    def git(self, *arguments):
        return ready.git(*arguments, folder=self.folder)[1]

    def save(self, files, message="change"):
        for path, text in files.items():
            file = self.folder / path
            file.parent.mkdir(parents=True, exist_ok=True)
            if text is None:
                file.unlink()
            else:
                file.write_text(text, encoding="utf-8", newline="\n")
        self.git("add", "--all")
        self.git("commit", "--quiet", "-m", message)

    def record(self):
        self.save({ready.RECORD: json.dumps(ready.checksums("HEAD", self.folder))})

    def left(self, branch):
        return ready.whats_left(branch, "main", self.folder)

    def read(self, path):
        return (self.folder / path).read_text(encoding="utf-8")


def in_repository(test):
    def run():
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as name:  # Windows can keep files of Git open
            test(Repository(name))
    return run


@in_repository
def test_ready(repo):
    assert repo.left("main") == []
    for branch in ("notes", "code", "other-code", "steps"):
        repo.git("branch", branch)

    repo.git("switch", "--quiet", "notes")
    repo.save({"NOTES.md": "a note\n"})
    assert repo.left("notes") == []

    repo.git("switch", "--quiet", "steps")
    repo.save({"docs/to_finish/steps.txt": "pack_site.py x\n"})
    assert repo.left("steps") == ["steps left in docs/to_finish/steps.txt"]
    repo.save({"docs/to_finish/steps.txt": None})
    assert repo.left("steps") == []

    repo.git("switch", "--quiet", "code")
    repo.save({"src/b.cpp": "2\n"})
    assert repo.left("code") == ["the full check has to run"]
    repo.record()
    assert repo.left("code") == []
    repo.git("switch", "--quiet", "other-code")
    repo.save({"src/c.cpp": "3\n"})
    repo.record()
    assert repo.left("other-code") == []

    # after one is merged, the other code has to be checked again, but the notes don't
    repo.git("switch", "--quiet", "main")
    repo.git("merge", "--quiet", "--no-edit", "code")
    assert repo.left("notes") == []
    assert repo.left("other-code") == [f"conflicts with main in {ready.RECORD}"]
    repo.git("switch", "--quiet", "other-code")
    assert finish.merge("main", repo.folder) == []
    assert repo.left("other-code") == ["the full check has to run"]
    repo.record()
    assert repo.left("other-code") == []


@in_repository
def test_merge(repo):
    repo.git("switch", "--quiet", "--create", "branch")
    repo.save({LEDGER: HEADER + "A000001,todo,\nA000002,native,\nA000003,todo,\n",
               "docs/families/README.md": "2 native\n",
               "web/data/tables/000.csv": HEADER + 'A000002,x,"1, 2"\n', "NOTES.md": "ours\n"})
    repo.git("switch", "--quiet", "main")
    repo.save({LEDGER: HEADER + "A000001,native,\nA000002,todo,\nA000003,native,\n",
               "docs/families/README.md": "3 native\n",
               "web/data/tables/000.csv": HEADER + "A000001,y,\n"})
    repo.git("switch", "--quiet", "branch")
    assert finish.merge("main", repo.folder) == []
    assert repo.git("status", "--porcelain") == ""
    assert repo.read(LEDGER) == HEADER + "A000001,native,\nA000002,native,\nA000003,native,\n"
    assert repo.read("web/data/tables/000.csv") == HEADER + 'A000001,y,\nA000002,x,"1, 2"\n'
    assert repo.read("docs/families/README.md") == "3 native\n"  # it is written again later

    # a person has to look at the others, and then it goes on
    repo.git("switch", "--quiet", "main")
    repo.save({"NOTES.md": "theirs\n", LEDGER: HEADER + "A000001,native,1\nA000002,todo,\nA000003,native,\n"})
    repo.git("switch", "--quiet", "branch")
    repo.save({LEDGER: HEADER + "A000001,native,2\nA000002,native,\nA000003,native,\n"})
    assert finish.merge("main", repo.folder) == ["NOTES.md", LEDGER]
    assert finish.merge("main", repo.folder) == ["NOTES.md", LEDGER]
    for path, text in (("NOTES.md", "both\n"), (LEDGER, HEADER)):
        (repo.folder / path).write_text(text)
        repo.git("add", path)
    assert finish.merge("main", repo.folder) == []
    assert repo.git("status", "--porcelain") == "" and repo.left("branch") == ["the full check has to run"]


def test_rows():
    before = HEADER + "A1,a,\nA2,b,\nA3,c,\n"
    def merged(ours, theirs):
        return finish.merge_rows(before, HEADER + ours, HEADER + theirs)

    assert merged("A1,a,\nA3,c,\n", "A1,x,\nA2,b,\nA3,c,\nA4,d,\n") == HEADER + "A1,x,\nA3,c,\nA4,d,\n"
    assert merged("A1,x,\n", "A1,x,\n") == HEADER + "A1,x,\n"
    assert merged("A1,x,\n", "A1,y,\n") is None
    assert finish.merge_rows("", HEADER + "A1,a,\n", HEADER + "A2,b,\n") == HEADER + "A1,a,\nA2,b,\n"
    assert finish.merge_rows(before, before, "other,columns\nA1,a\n") is None


def test_steps():
    text = "# all of MU\nfetch_bfiles.py {oeisdata} MU  # a comment\n\npack_site.py {native}/seqcalc\n"
    assert finish.read_steps(text, "/clone") == [("fetch_bfiles.py", ["/clone", "MU"]),
                                                 ("pack_site.py", [f"{finish.NATIVE}/seqcalc"])]
    for bad in ("by hand: look at A000001", "missing.py", "../tests/test_finish.py", "rm x"):
        try:
            finish.read_steps(bad, "/clone")
        except SystemExit:
            continue
        raise AssertionError(bad)


def test_titles():
    long = "num: Add " + "x" * 63
    for good in ("CD: Add 7,428 constants from OEIS expressions", "LR-12: Fix A000045",
                 "num: Speed up x", "native: Add x (P8.1)", "web: Add x (P10.1)", 'Revert "anything at all."', long):
        assert titles.mistake(good) is None, good
    for bad in ("Add 7,428 constants", "Formulas: sign(x)", "XY: Add a family", "cd: Add a constant",
                "CD: add a constant", "CD:Add a constant", "CD-1, CD-2: Add constants", "num: Add x.",
                "num: ", "", long + "x"):
        assert titles.mistake(bad), bad

    # that of a pull request ends with the checklist item, if it is about a family
    for good in ("CD: Add constants (P9.3)", "FM-1: Add formulas (P9.1, P9.4)", "num: Speed up x",
                 "docs: Explain x (P10.4)"):
        assert titles.mistake(good, of_pull_request=True) is None, good
    for bad in ("CD: Add constants", "CD: Add constants P9.3", "CD: Add constants (P9)", "CD (P9.3): Add constants"):
        assert titles.mistake(bad, of_pull_request=True), bad


@in_repository
def test_titles_of_commits(repo):
    repo.git("switch", "--quiet", "--create", "branch")
    repo.save({"NOTES.md": "1\n"}, "before the rule")
    assert repo.left("branch") == []
    repo.save({"scripts/titles.py": "\n"}, "process: Add the rule")
    repo.save({"NOTES.md": "2\n"}, "Bad title")
    commit = repo.git("log", "-1", "--format=%h")
    assert repo.left("branch") == [f"the title of commit {commit} isn't like \"CD: Add ...\""]
    repo.git("commit", "--quiet", "--amend", "-m", "docs: Add a note")
    assert repo.left("branch") == []


if __name__ == "__main__":
    for test in (test_ready, test_merge, test_rows, test_steps, test_titles, test_titles_of_commits):
        test()
    print("finish tests passed")
