"""Tests in small Git repositories when a branch counts as ready to merge, and which conflicts finish.py resolves. Also
which sequences it checks, where the branch prod goes, the format of titles, and the rules for pull requests."""

import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import families  # noqa: E402
import finish  # noqa: E402
import prod  # noqa: E402
import ready  # noqa: E402
import recurrences  # noqa: E402
import titles  # noqa: E402

HEADER = "sequence,status,note\n"
LEDGER = "docs/ledger/ledger.csv"
MANY_LINES = "".join(f"{i}\n" for i in range(1, 11))
UNCHECKED = "finish.py has to check it"


class Repository:
    def __init__(self, name):
        self.folder = Path(name)
        self.git("init", "--quiet", "--initial-branch=main")
        for key, value in (("name", "Test"), ("email", "test@example.com")):
            self.git("config", f"user.{key}", value)
        self.git("config", "commit.gpgsign", "false")
        self.save({"src/a.cpp": MANY_LINES, "web/data/snapshot.json": "1\n", "docs/families/README.md": "1 native\n",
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

    def quick_check(self, branch):
        self.save({f"docs/to_finish/{branch}.json": json.dumps({"changes": ready.changes("HEAD", "main", self.folder)})})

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
    for branch in ("notes", "code", "other-code", "steps", "made"):
        repo.git("branch", branch)

    repo.git("switch", "--quiet", "notes")
    repo.save({"NOTES.md": "a note\n"})
    assert repo.left("notes") == []

    repo.git("switch", "--quiet", "made")
    repo.save({LEDGER: HEADER})
    assert repo.left("made") == [f"only full_check.py may change {LEDGER}"]

    repo.git("switch", "--quiet", "steps")
    repo.save({"docs/to_finish/steps.txt": "pack_site.py x\n"})
    assert repo.left("steps") == [UNCHECKED]
    repo.quick_check("steps")
    assert repo.left("steps") == []
    repo.save({"scripts/a.py": "1\n"})  # the steps could use it
    assert repo.left("steps") == [UNCHECKED]
    repo.quick_check("steps")
    repo.save({"docs/to_finish/steps.csv": "A000001\n"})  # nobody can change the saved rows after the check
    assert repo.left("steps") == [UNCHECKED]
    repo.quick_check("steps")
    assert repo.left("steps") == []

    for branch in ("code", "other-code"):  # in the same file, but without a conflict
        repo.git("switch", "--quiet", branch)
        repo.save({"src/a.cpp": MANY_LINES.replace("5\n", "") if branch == "code" else MANY_LINES + "11\n"})
        assert repo.left(branch) == [UNCHECKED]
        repo.quick_check(branch)
        assert repo.left(branch) == []

    # after one is merged, the others are still ready, also if they include it
    repo.git("switch", "--quiet", "main")
    repo.git("merge", "--quiet", "--squash", "code")
    repo.git("commit", "--quiet", "-m", "code")
    for branch in ("notes", "steps", "other-code"):
        assert repo.left(branch) == [], branch
    repo.git("switch", "--quiet", "other-code")
    assert finish.merge("main", repo.folder) == [] and repo.left("other-code") == []
    repo.save({"src/a.cpp": repo.read("src/a.cpp") + "12\n"})
    assert repo.left("other-code") == [UNCHECKED]


@in_repository
def test_ready_after_full_check(repo):
    repo.git("switch", "--quiet", "--create", "full-check-1")
    repo.save({"docs/to_finish/code.txt": "pack_site.py x\n", "web/data/terms/000.txt": "A000002 1\n"})
    repo.record()
    assert repo.left("full-check-1")  # steps are left
    repo.save({"docs/to_finish/code.txt": None})
    assert repo.left("full-check-1") == []
    # others can be merged while it runs
    repo.git("switch", "--quiet", "main")
    repo.save({"src/b.cpp": "2\n", "docs/to_finish/b.json": "{}\n"})
    assert repo.left("full-check-1") == []
    repo.git("merge", "--quiet", "--no-edit", "full-check-1")
    assert not ready.passed_full_check("main", repo.folder)
    # its record is no excuse for a later branch
    repo.git("switch", "--quiet", "--create", "later")
    repo.save({"src/b.cpp": None, "docs/to_finish/b.json": None})
    assert ready.passed_full_check("later", repo.folder) and repo.left("later") == [UNCHECKED]


@in_repository
def test_prod(repo):
    def merge(branch):
        repo.git("switch", "--quiet", "main")
        repo.git("merge", "--quiet", "--no-ff", "--no-edit", branch)
        return repo.git("rev-parse", "main")

    def candidates():
        return list(prod.candidates("main", "prod", repo.folder))

    checked = repo.git("rev-parse", "main")
    assert candidates() == [checked]  # there is no prod yet
    repo.git("branch", "prod", checked)
    assert candidates() == []

    # the page doesn't need a full check
    repo.git("switch", "--quiet", "--create", "page")
    repo.save({"web/app.js": "1\n"})
    assert candidates() == []  # it isn't merged yet
    with_page = merge("page")
    assert candidates() == [with_page]
    repo.git("branch", "--force", "prod", with_page)

    # code does, and so do steps
    repo.git("switch", "--quiet", "--create", "code")
    repo.save({"src/b.cpp": "1\n", "docs/to_finish/code.txt": "pack_site.py x\n"})
    repo.record()
    merge("code")
    assert candidates() == []

    # others are merged while the full check runs, so main isn't what was checked
    repo.git("switch", "--quiet", "--create", "full-check-1")
    repo.save({"docs/to_finish/code.txt": None, "web/data/terms/000.txt": "A000001 1\n"})
    repo.record()
    full_check = repo.git("rev-parse", "HEAD")
    repo.git("switch", "--quiet", "--create", "later", "main")
    repo.save({"src/c.cpp": "1\n"})
    merge("later")
    assert candidates() == []
    merge("full-check-1")
    assert candidates() == [full_check]
    repo.git("merge-base", "--is-ancestor", "prod", full_check)  # fails if it isn't a step forward
    repo.git("branch", "--force", "prod", full_check)
    assert candidates() == []  # it is there already, so the site isn't published again


@in_repository
def test_merge(repo):
    repo.git("switch", "--quiet", "--create", "branch")
    repo.save({LEDGER: HEADER + "A000001,native,\n", "docs/families/README.md": "2 native\n",
               "web/data/tables/000.csv": HEADER + "A000002,x,\n", "web/data/tables/001.csv": HEADER})
    repo.git("switch", "--quiet", "main")
    repo.save({LEDGER: HEADER + "A000002,native,\n", "docs/families/README.md": None,
               "web/data/tables/000.csv": HEADER + "A000001,y,\n"})
    repo.git("switch", "--quiet", "branch")
    assert finish.merge("main", repo.folder) == [] and repo.git("status", "--porcelain") == ""
    assert repo.read(LEDGER) == HEADER + "A000002,native,\n"
    assert repo.read("web/data/tables/000.csv") == HEADER + "A000001,y,\n"
    assert not (repo.folder / "docs/families/README.md").exists()
    finish.take_from_main("web/data/tables/001.csv", "main", repo.folder)
    assert not (repo.folder / "web/data/tables/001.csv").exists()
    repo.git("commit", "--quiet", "-m", "docs: Leave it")

    # a person has to look at the others, and then it goes on
    repo.save({"NOTES.md": "ours\n"})
    repo.git("switch", "--quiet", "main")
    repo.save({"NOTES.md": "theirs\n"})
    repo.git("switch", "--quiet", "branch")
    assert finish.merge("main", repo.folder) == ["NOTES.md"]
    assert finish.merge("main", repo.folder) == ["NOTES.md"]
    (repo.folder / "NOTES.md").write_text("both\n")
    repo.git("add", "NOTES.md")
    assert finish.merge("main", repo.folder) == [] and repo.git("status", "--porcelain") == ""


def test_chosen_sequences():
    before = finish.read_rows(HEADER + 'A1,a,\nA2,"b\n2",\nA2,c,\nA3,d,\n')
    after = finish.read_rows(HEADER + 'A1,a,\nA2,"b\n2",\nA2,x,\nA4,d,\n')
    assert finish.different(before, before) == set() and finish.different(before, after) == {"A2", "A3", "A4"}

    ledger = {id: families.Row("series", status="native") for id in range(1, 11)}
    ledger |= {id: families.Row("formulas", status="native") for id in range(100, 200)}
    ledger |= {id: families.Row("counting", status="native") for id in range(1000, 2000)}
    ledger |= {id: families.Row("counting") for id in range(3000, 4000)}
    chosen = finish.sample(ledger)
    assert [sum(low <= int(id[1:]) < high for id in chosen) for low, high in ((1, 11), (100, 200), (1000, 2000))] \
        == [10, 20, 40] and len(chosen) == 70
    # compiled-in IDs already checked on merged branches are sampled just like ledger sequences
    extra = {f"A{id:06}" for id in range(3000, 3050)}
    with_extra = finish.sample(ledger, extra)
    assert sum(1000 <= int(id[1:]) < 3050 for id in with_extra) == 42  # 1050 // 25 = 42
    ledger[5000] = families.Row("x-hard")
    assert finish.count_by_family({"A000100", "A000001", "A000101", "A005000"}, ledger) == {"FM": 2, "SR": 1, "x-hard": 1}


@in_repository
def test_checked_compiled(repo):
    assert finish.checked_compiled("main", repo.folder) == set()
    repo.save({
        "docs/to_finish/a.json": json.dumps({"changes": "1", "compiled": ["A000001", "A000002"]}),
        "docs/to_finish/b.json": json.dumps({"changes": "2", "new": {"DF": 1}}),
    })
    repo.git("switch", "--quiet", "--create", "branch")
    repo.save({"docs/to_finish/branch.json": json.dumps({"changes": "3", "compiled": ["A000003"]})})
    # reads origin/main ("main" here), so the branch's own record doesn't exclude its own sequences
    assert finish.checked_compiled("main", repo.folder) == {"A000001", "A000002"}


@in_repository
def test_order_of_merges(repo):
    def merge(branch, files):
        repo.git("switch", "--quiet", "--create", branch)
        for file, text in files.items():  # in several commits, like finish.py
            repo.save({f"docs/to_finish/{file}": text})
        repo.git("switch", "--quiet", "main")
        repo.git("merge", "--quiet", "--no-ff", "--no-edit", branch)

    def order():
        return finish.merged_branches("main", repo.folder)

    assert order() == []
    merge("zeros", {"zeros.txt": "1\n", "zeros.json": "{}\n"})
    merge("ones", {"ones.txt": "1\n", "ones.csv": "1\n", "ones.json": "{}\n"})
    merge("code", {"code.json": "{}\n"})
    assert order() == ["zeros", "ones", "code"]
    # rows that were saved later don't change the order. One without a record comes last
    merge("save-zeros", {"zeros.csv": "1\n", "by-hand.txt": "1\n", "save-zeros.json": "{}\n"})
    assert order() == ["zeros", "ones", "code", "save-zeros", "by-hand"]
    # after a full check, the same name can come again
    repo.git("rm", "--quiet", "-r", "docs/to_finish")
    repo.git("commit", "--quiet", "-m", "full check")
    assert order() == []
    merge("twos", {"twos.json": "{}\n"})
    merge("zeros-2", {"zeros.json": "{}\n"})
    assert order() == ["twos", "zeros"]


def table_texts(folder):
    return {path.name: path.read_text(encoding="utf-8") for path in folder.glob("*.csv")}


def rows_in(folder):
    return {sequence: rows for text in table_texts(folder).values() for sequence, rows in finish.read_rows(text).items()}


def test_saved_rows():
    def line(id, formula):
        return id, recurrences.csv_line([f"A{id:06}", 0, "formula", "proven", "", "", formula])

    def write(folder, *lines):
        recurrences.write_table(folder, [line(*one) for one in lines], stays=lambda row: False)

    with tempfile.TemporaryDirectory() as name:
        before, after = Path(name) / "before", Path(name) / "after"
        # the same, changed, gone with its whole file, and new with a new file
        write(before, (1, "n"), (2, "n+1"), (3, "n"), (1500, "n^2"))
        write(after, (1, "n"), (2, 'max(n,"a")\nb'), (4, "n,2"), (2500, "n^3"))
        text = finish.changed_rows(rows_in(before), rows_in(after))
        assert [row[0] for row in finish.read_rows(text).values() for row in row] \
            == ["A000002", "A000003", "A000004", "A001500", "A002500"]
        finish.put_rows(text, before)
        assert table_texts(before) == table_texts(after) and len(table_texts(after)) == 2
        finish.put_rows(text, before)  # again changes nothing
        assert table_texts(before) == table_texts(after)
        # nothing changed
        nothing = finish.changed_rows(rows_in(after), rows_in(after))
        finish.put_rows(nothing, before)
        assert table_texts(before) == table_texts(after)
        # the tables have other columns by now
        for bad in ("", text.replace("first_terms", "terms", 1)):
            try:
                finish.put_rows(bad, before)
            except SystemExit:
                continue
            raise AssertionError(bad)


def with_fakes(fakes, test):
    """Calls the test while these functions of finish.py are replaced."""
    real = {name: getattr(finish, name) for name in fakes}
    try:
        for name, fake in fakes.items():
            setattr(finish, name, fake)
        test()
    finally:
        for name, function in real.items():
            setattr(finish, name, function)


def test_running_steps():
    """Which steps run, and with which rows in the tables. The scripts are replaced by what they would write."""
    with tempfile.TemporaryDirectory() as name:
        root, tables, ran = Path(name), {"A000001": [["A000001", "x"]]}, []
        folder = root / finish.TO_FINISH
        folder.mkdir(parents=True)
        (root / "scripts").mkdir()
        for script in ("formulas.py", "transforms.py", "families.py"):
            (root / "scripts" / script).touch()
        for branch, steps in (("a", "formulas.py FF\nfamilies.py move A000009 UN\n"), ("b", "formulas.py FF\n"),
                              ("c", "transforms.py TF\n"), ("own", "transforms.py PW\n")):
            (folder / f"{branch}.txt").write_text(steps)
        (folder / "a.csv").write_text("A000002")

        def run_script(script, *arguments):
            ran.append((script, *arguments))
            if script != finish.LEDGER_SCRIPT:
                tables[f"A{len(tables) + 1:06}"] = [[script]]

        def put_rows(text):
            ran.append(text)
            tables[text] = [[text, "saved"]]

        def run(own):
            ran.clear()
            return finish.run_own_steps(own, "/clone")

        def test():
            # a new branch gets the saved rows of what was merged, but those aren't its own
            texts, changed, new = run({"own"})
            assert ran == ["A000002", ("families.py", "move", "A000009", "UN"), ("transforms.py", "PW")]
            assert changed == new == {"A000003"} and texts == {"own": "A000003"}
            # what was merged later doesn't matter, the same step runs once, and saved rows are made again
            texts, changed, new = run({"a", "b"})
            assert ran == [("formulas.py", "FF"), ("families.py", "move", "A000009", "UN")]
            assert changed == {"A000004"} and new == set() and texts == {"a": "A000004", "b": ""}
            assert run(set()) == ({}, set(), set()) and ran == []
            # the full check
            ran.clear()
            done = {}
            for branch in finish.merged_branches():
                finish.run_steps(branch, "/clone", done)
            assert ran == ["A000002", ("families.py", "move", "A000009", "UN"), ("formulas.py", "FF"),
                           ("transforms.py", "TF")]

        with_fakes({"ROOT": root, "script": run_script, "put_rows": put_rows, "table_rows": lambda: dict(tables),
                    "merged_branches": lambda *_: ["a", "b", "c"],
                    "changed_rows": lambda before, after: ",".join(sorted(finish.different(before, after)))}, test)


def test_what_can_be_saved():
    def can(status):
        answers = []
        with_fakes({"git": lambda *_: (0, status.strip())}, lambda: answers.append(finish.only_rows_changed()))
        return answers[0]

    assert can("") and can(" M web/data/tables/000.csv\n?? web/data/tables/400.csv\n M docs/ledger/ledger.csv\n")
    assert not can(" M web/data/terms/000.txt\n") and not can(" M docs/families/UN.md\n M web/data/snapshot.json\n")


def test_steps():
    text = "# all of MU\nfetch_bfiles.py {oeisdata} MU  # a comment\n\npack_site.py {native}/seqcalc\n"
    assert finish.read_steps(text, "/clone") == [("fetch_bfiles.py", ("/clone", "MU")),
                                                 ("pack_site.py", (f"{finish.NATIVE}/seqcalc",))]
    for bad in ("by hand: look at A000001", "missing.py", "../tests/test_finish.py", "rm x"):
        try:
            finish.read_steps(bad, "/clone")
        except SystemExit:
            continue
        raise AssertionError(bad)


def test_titles():
    long = "num: Add " + "x" * 63
    for good in ("CD: Add 7,428 constants from OEIS expressions (P9.3)", "FM-1: Add formulas (P9.1, P9.4)",
                 "VS: Add value-search engine (P9.11.1)", "LR: Fix the start of a recurrence (LR-12)",
                 "MU: Fix a term (A000005, D20)", "num: Speed up x",
                 "native: Add x (P8.1)", "web: Add x (P10.1)", 'Revert "anything at all."', long):
        assert titles.mistake(good) is None, good
    for bad in ("Add 7,428 constants", "Formulas: sign(x)", "XY: Add a family (P9.3)", "cd: Add a constant (P9.3)",
                "CD: add a constant (P9.3)", "CD:Add a constant (P9.3)", "CD-1, CD-2: Add constants (P9.3)",
                "num: Add x.", "num: ", "", long + "x"):
        assert titles.mistake(bad), bad
    # those about a family need an ID at the end
    for bad in ("CD: Add constants", "CD: Add constants P9.3", "CD: Add constants (P9)", "CD (P9.3): Add constants",
                "CD: Add constants (P9.11.1.1)", "CD: Add constants (XY-1)", "CD: Add constants (A45)"):
        assert titles.mistake(bad), bad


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


@in_repository
def test_attributions(repo):
    def left(message="docs: Add a note", *more):
        repo.git("commit", "--quiet", "--amend", *more, "-m", message)
        return [text.split(" ", 2)[2] for text in repo.left("branch")]

    repo.git("switch", "--quiet", "--create", "branch")
    repo.save({"NOTES.md": "1\n"})
    author, made = "has an AI tool as its author or committer", "says that an AI tool made it"
    for tail in ("Co-Authored-By: Claude <noreply@anthropic.com>", "Generated with [Claude Code](https://claude.com)",
                 "co-authored-by: Copilot <x@example.com>", "Claude-Session: https://example.com/1"):
        assert left("docs: Add a note\n\n" + tail) == [made], tail
    # these only talk about the tools, or are about a person
    for tail in ("The cost of Claude Opus 5.6 was wrong.", "The rows are generated by triangles.py.",
                 "Co-authored-by: Ada <ada@example.com>"):
        assert left("docs: Turn off the attribution of Claude Code\n\n" + tail) == [], tail
    assert left("docs: Add a note", "--author", "Claude <noreply@anthropic.com>") == [author]
    assert left("docs: Add a note", "--author", "some-tool[bot] <x@example.com>") == [author]
    assert left("docs: Add a note", "--author", "Ada <ada@example.com>") == []
    # an older commit that is wrong isn't hidden by a newer one, also if the newer one is a merge
    left("docs: Add a note", "--author", "Codex <x@example.com>")
    repo.git("switch", "--quiet", "main")
    repo.save({"other.md": "1\n"})
    repo.git("switch", "--quiet", "branch")
    repo.git("merge", "--quiet", "--no-edit", "main")
    assert len(repo.left("branch")) == 1


@in_repository
def test_pull_requests(repo):
    def wrong(number=80, branch="mu-1", body="Adds x.", title="num: Add x"):
        pull = {"number": number, "title": title, "body": body, "head": {"ref": branch}}
        return ready.wrong_with_pull_request(pull, "main", repo.folder)

    row = "| #{} | Claude Code | Claude Opus 5.6 | High | 1.86 |\n"
    missing = ["docs/ai_use/80.md is missing or wrong"]
    assert wrong() == missing
    for text in (row.format(81), "80\n"):  # that of another one, and not a row
        repo.save({"docs/ai_use/80.md": text})
        assert wrong() == missing
    repo.save({"docs/ai_use/80.md": row.format(80), "docs/AI_USE.md": row.format(7)})
    assert wrong() == wrong(body=None) == wrong(7) == []
    assert len(wrong(title="Add x")) == 1

    for branch in ("core-sequences", "full-check-71efca3", "main2"):
        assert wrong(branch=branch) == [], branch
    for branch in ("claude/quirky-planck-jl8jr3", "codex/fix", "Fix_it", "a--b"):
        assert wrong(branch=branch) == ["the branch isn't named after the change, like mu-1"], branch
    assert wrong(7, branch="claude/old-name") == []

    assert wrong(body="Adds x.\n\n---\n_Generated by [Claude Code](https://claude.ai/code)_") == [
        "its text says that an AI tool made it"]
    assert wrong(body="Changes the rules for Claude Code sessions, see https://claude.ai/code.") == []


if __name__ == "__main__":
    for test in (test_ready, test_ready_after_full_check, test_prod, test_merge, test_chosen_sequences,
                 test_checked_compiled, test_order_of_merges, test_saved_rows, test_running_steps,
                 test_what_can_be_saved, test_steps, test_titles, test_titles_of_commits, test_attributions,
                 test_pull_requests):
        test()
    print("finish tests passed")
