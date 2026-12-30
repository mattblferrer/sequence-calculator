"""Tests the rows of docs/AI_USE.md: what a pull request cost, from a small log, and how they get into the table."""

import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import ai_use  # noqa: E402

TABLE = """# AI use

| Pull request | Tool | Model | Effort | Cost at API prices (USD) |
|---|---|---|---|---|
| #2 | Claude Code | Claude Opus 5.5 | High | 1.00 |
| #10 | Claude Code | Claude Opus 5.6 | High | not recorded |

A note.
"""


def answer(id, branch, model, **usage):
    return json.dumps({"type": "assistant", "gitBranch": branch, "message": {"id": id, "model": model, "usage": usage}})


def test_row(folder):
    written = {"cache_creation_input_tokens": 300000, "cache_creation": {"ephemeral_5m_input_tokens": 100000}}
    (folder / "project").mkdir()
    (folder / "project" / "log.jsonl").write_text("\n".join([
        answer("a", "mu-1", "claude-opus-5-6", input_tokens=1),  # the same answer again, with its next part
        answer("a", "mu-1", "claude-opus-5-6", input_tokens=1000000, output_tokens=100000),  # 4 + 2
        answer("b", "mu-1", "claude-opus-5-5", cache_read_input_tokens=1000000, **written),  # 0.2 + 0.5 + 1.6
        answer("c", "mu-2", "claude-opus-5-6", output_tokens=50000),  # 1
        answer("d", "mu-1", "<synthetic>"),
        json.dumps({"type": "user", "message": {"content": "hello"}}),
        '{"type": "assis',
    ]))
    assert ai_use.row(7, ["mu-1"], folder, effort="High, High") == "| #7 | Claude Code | Claude Opus 5.6 and 5.5 | High, High | 8.30 |"
    assert ai_use.row(8, ["mu-1", "mu-2"], folder).endswith("| not recorded | 9.30 |")
    assert ai_use.names({"claude-haiku-5-5", "claude-opus-5-6"}) == "Claude Opus 5.6 and Haiku 5.5"
    try:
        ai_use.row(9, ["mu-3"], folder)
    except SystemExit as error:
        assert "nothing on mu-3" in str(error)
    else:
        raise AssertionError("a branch that isn't in the log")


def test_collect(folder):
    table, rows = folder / ai_use.TABLE, folder / ai_use.ROWS
    rows.mkdir(parents=True)
    table.write_text(TABLE, encoding="utf-8")
    ai_use.collect(folder)
    assert table.read_text(encoding="utf-8") == TABLE
    new = {number: f"| #{number} | Claude Code | Claude Opus 5.6 | High | {number}.50 |" for number in (3, 10, 11)}
    for number, row in new.items():
        (rows / f"{number}.md").write_text(row + "\n", encoding="utf-8")
    ai_use.collect(folder)
    lines = TABLE.splitlines()
    kept = [float(line.split("|")[5]) for line in lines[:5] if ai_use.number_of(line) and "not recorded" not in line]
    total = f"| **Total** | | | | **{sum(kept) + 25.5:.2f}** |"
    assert table.read_text(encoding="utf-8").splitlines() == lines[:5] + list(new.values()) + [total] + lines[6:]
    assert not list(rows.glob("*"))

    # the total isn't there twice after the next one, and a pull request without a cost doesn't change it
    last = "| #12 | Antigravity | Gemini Neon | High | not recorded |"
    (rows / "12.md").write_text(last + "\n", encoding="utf-8")
    ai_use.collect(folder)
    assert table.read_text(encoding="utf-8").splitlines() == lines[:5] + [*new.values(), last, total] + lines[6:]

    for wrong in ("| #13 | Antigravity | Gemini Neon | not recorded |", "| #13 | Claude Code | Claude Opus 5.6 | High | $3 |"):
        (rows / "13.md").write_text(wrong + "\n", encoding="utf-8")
        try:
            ai_use.collect(folder)
        except SystemExit as error:
            assert "13.md" in str(error)
        else:
            raise AssertionError("a line that isn't a row")


if __name__ == "__main__":
    for test in (test_row, test_collect):
        with tempfile.TemporaryDirectory() as name:
            test(Path(name))
    print("ai_use tests passed")
