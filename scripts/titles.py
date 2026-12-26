"""The format of the titles of commits and pull requests: "area: Verb what changed". See AGENTS.md, "Titles".

ready.py uses this. A commit is only checked if it already contains this file, so older ones stay as they are.
"""

import re

import families

AREAS = "native", "num", "engine", "cli", "web", "scripts", "tools", "tests", "build", "docs", "process", "finish"
MOST_CHARACTERS = 72
FAMILY = "|".join(sorted(families.CODES.values()))
FORMAT = re.compile(rf"(?:(?P<family>{FAMILY})(?:-\d+)?|{'|'.join(AREAS)}): [A-Z].*[^.\s]")
CHECKLIST_ID = re.compile(r" \(P\d+\.\d+(?:, P\d+\.\d+)*\)$")


def mistake(title, of_pull_request=False):
    """What is wrong with a title, as a short text, or None"""
    if title.startswith('Revert "'):  # Git and GitHub write these
        return None
    if not (parts := FORMAT.fullmatch(title)):
        return 'isn\'t like "CD: Add ..."'
    if len(title) > MOST_CHARACTERS:
        return f"has {len(title)} characters, and {MOST_CHARACTERS} is the most"
    if of_pull_request and parts["family"] and not CHECKLIST_ID.search(title):
        return "doesn't end with its checklist item, like (P9.3)"
    return None
