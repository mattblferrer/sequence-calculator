"""Checks the data in reference/: one line for each sequence, in the right file.

Exits with 77, which CTest shows as skipped, if it hasn't been made.
"""

import json
import re
import sys
from pathlib import Path

DATA = Path(__file__).parent.parent / "reference"
LINE = re.compile(r"A\d{6} -?\d+ -?\d+(,-?\d+)* .*")


def main():
    if not (DATA / "snapshot.json").exists():
        print("reference/ is not there, so there is nothing to check")
        sys.exit(77)
    snapshot = json.loads((DATA / "snapshot.json").read_text())
    ids = []
    for file in sorted((DATA / "terms").glob("*.txt")):
        for line in file.read_text(encoding="utf-8").splitlines():
            assert LINE.fullmatch(line) and line[1:4] == file.stem, line[:100]
            ids.append(line[:7])
    assert ids == sorted(set(ids)) and len(ids) == snapshot["sequences_with_terms"], len(ids)
    names = (DATA / "names.txt").read_text(encoding="utf-8").splitlines()
    assert len(names) == snapshot["sequences"] and names[44].startswith("A000045 Fibonacci numbers"), names[44]
    print("reference tests passed")


if __name__ == "__main__":
    main()
