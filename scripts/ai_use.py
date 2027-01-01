"""Writes the row of a pull request for docs/AI_USE.md: which AI tool, model, and effort made it, and what that cost.

usage: python scripts/ai_use.py 48 [--effort High]     from the log of Claude Code, for the current branch
       python scripts/ai_use.py 48 df-1 old-name       for these branches, such as after renaming one

The row goes to docs/ai_use/48.md, because pull requests that are open together would conflict in the table. The next
full check moves it there. Run it again if much was done since. The cost is an estimate at API prices, not a bill. The log
is on the computer that the session ran on, and has the branch of the main folder, so work in a Git worktree is counted
under the branch that was checked out there. For another tool, write the file by hand, with the same columns.
"""

import json
import re
import sys
from pathlib import Path

from ready import ROOT, git

TABLE = "docs/AI_USE.md"
ROWS = "docs/ai_use"
TOTAL = "| **Total** |"
# Name in the table, and USD for a million tokens: input, output, read from the cache, written to it for 5 minutes, or
# for an hour. Opus is from the costs in the logs of Claude Code. Haiku's cache prices are in the same proportion.
MODELS = {
    "claude-opus-5-6": ("Opus 5.6", 4, 20, 0.2, 5, 8),
    "claude-opus-5-5": ("Opus 5.5", 4, 20, 0.2, 5, 8),
    "claude-sonnet-5-6": ("Sonnet 5.6", 2, 10, 0.1, 2.5, 4),
    "claude-haiku-5-5": ("Haiku 5.5", 0.1, 0.5, 0.005, 0.125, 0.2),
}


def cost(model, usage):
    def tokens(name, group=usage):
        return group.get(name) or 0

    written = usage.get("cache_creation") or {}
    short = tokens("ephemeral_5m_input_tokens", written)
    counts = (tokens("input_tokens"), tokens("output_tokens"), tokens("cache_read_input_tokens"), short,
              tokens("cache_creation_input_tokens") - short)
    return sum(count * price for count, price in zip(counts, MODELS[model][1:])) / 1e6


def answers(folder):
    """(branch, model, usage) of every answer in the logs. One with several parts is there several times."""
    found = {}
    for file in sorted(folder.rglob("*.jsonl")):
        for line in file.read_text(encoding="utf-8").splitlines():
            try:
                entry = json.loads(line)
            except ValueError:  # the last line of a session that is still running
                continue
            message = entry.get("message") or {}
            if entry.get("type") == "assistant" and message.get("model") != "<synthetic>":  # not from a model
                found[message["id"]] = entry.get("gitBranch"), message["model"], message.get("usage") or {}
    return list(found.values())


def names(models):
    """Such as Claude Opus 5.6 and 5.5, in the order of MODELS"""
    found, last = [], ""
    for model, (name, *_) in MODELS.items():
        if model in models:
            family, version = name.split()
            found.append(version if family == last else name)
            last = family
    return "Claude " + " and ".join(found)


def row(number, branches, folder, effort="not recorded"):
    costs = {}
    for branch, model, usage in answers(folder):
        if branch in branches:
            if model not in MODELS:
                sys.exit(f"Add the name and prices of {model} to MODELS in scripts/ai_use.py")
            costs[model] = costs.get(model, 0) + cost(model, usage)
    if not costs:
        sys.exit(f"The log has nothing on {', '.join(branches)}. Give the branches that it was made on")
    return f"| #{number} | Claude Code | {names(costs)} | {effort} | {sum(costs.values()):.2f} |"


def number_of(line):
    """48 for a row such as | #48 | Claude Code | Claude Opus 5.6 | High | 12.34 |"""
    match = re.match(r"\| #(\d+) \|(?:[^|]+\|){3} (?:\d+\.\d\d|not recorded) \|$", line)
    return int(match[1]) if match else None


def total(rows):
    """The last line of the table. Rows without a cost don't count."""
    costs = [line.split("|")[5].strip() for line in rows]
    return f"{TOTAL} | | | **{sum(float(cost) for cost in costs if cost != 'not recorded'):.2f}** |"


def collect(root=ROOT):
    """Moves the rows of the merged pull requests into the table, in place of older ones with the same number, and adds up
    their costs."""
    files = sorted((root / ROWS).glob("*.md"))
    if not files:
        return
    lines = (root / TABLE).read_text(encoding="utf-8").splitlines()
    rows = {number_of(line): line for line in lines if number_of(line)}
    first = next(i for i, line in enumerate(lines) if number_of(line))
    rest = [line for line in lines if not number_of(line) and not line.startswith(TOTAL)]
    for file in files:
        for line in file.read_text(encoding="utf-8").split("\n"):
            if line and not number_of(line):
                sys.exit(f"{file.name} has a line that isn't a row of {TABLE}: {line}")
            if line:
                rows[number_of(line)] = line
    rows = [rows[number] for number in sorted(rows)]
    lines = rest[:first] + rows + [total(rows)] + rest[first:]
    (root / TABLE).write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    for file in files:
        file.unlink()


def main():
    args, effort = sys.argv[1:], "not recorded"
    if "--effort" in args:
        i = args.index("--effort")
        if i + 1 >= len(args):
            sys.exit(__doc__)
        effort = args[i + 1]
        args = args[:i] + args[i + 2:]
    if not args or not args[0].isdigit():
        sys.exit(__doc__)
    branches = args[1:] or [git("branch", "--show-current")[1]]
    text = row(int(args[0]), branches, Path.home() / ".claude" / "projects", effort=effort)
    file = ROOT / ROWS / f"{args[0]}.md"
    file.parent.mkdir(exist_ok=True)
    file.write_text(text + "\n", encoding="utf-8", newline="\n")
    print(text)


if __name__ == "__main__":
    main()
