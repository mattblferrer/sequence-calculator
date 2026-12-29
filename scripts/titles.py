"""The format of the titles of commits and pull requests: "area: Verb what changed (ID)". See AGENTS.md, "Titles".

ready.py uses this. A commit is only checked if it already contains this file, so older ones stay as they are.
"""

import re

import families

AREAS = "native", "num", "engine", "cli", "web", "scripts", "tools", "tests", "build", "docs", "process", "finish"
MOST_CHARACTERS = 72
FAMILY = "|".join(sorted(families.CODES.values()))
FORMAT = re.compile(rf"(?:(?P<family>{FAMILY})(?:-\d+)?|{'|'.join(AREAS)}): [A-Z].*[^.\s]")
# a step or subtask of the checklist, a batch, a sequence or a decision
ID = rf"(?:P\d+\.\d+(?:\.\d+)?|(?:{FAMILY})-\d+|A\d{{6}}|D\d+)"
ENDS_WITH_IDS = re.compile(rf" \({ID}(?:, {ID})*\)$")


def mistake(title):
    """What is wrong with a title, as a short text, or None"""
    if title.startswith('Revert "'):  # Git and GitHub write these
        return None
    if not (parts := FORMAT.fullmatch(title)):
        return 'isn\'t like "CD: Add ..."'
    if len(title) > MOST_CHARACTERS:
        return f"has {len(title)} characters, and {MOST_CHARACTERS} is the most"
    if parts["family"] and not ENDS_WITH_IDS.search(title):
        return "doesn't end with an ID, like (P9.3)"
    return None
