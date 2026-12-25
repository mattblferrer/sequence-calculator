"""Tests the linear recurrences of the calculator far beyond the lists of the OEIS.

usage: python test_recurrences.py path/to/seqcalc
"""

import csv
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA = ROOT / "web" / "data"
LARGE = (1000, 3001)


def check_far_terms(row):
    """The calculator jumps to a term. Here, it is one term after the other."""
    id, offset = row["sequence"], row["offset"]
    coefficients, a = (list(map(int, row[column].split())) for column in ("coefficients", "first_terms"))
    while len(a) <= max(LARGE):
        a.append(sum(c * a[-j] for j, c in enumerate(coefficients, 1)))
    for i in LARGE:
        n = int(offset) + i
        command = [sys.argv[1], id, str(n), "--data", str(DATA)]
        result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
        assert result.returncode == 0 and int(result.stdout) == a[i], f"{id}: a({n}) is wrong. {result.stderr}"


def test_far_terms():
    rows = []
    for path in sorted((DATA / "tables").glob("*.csv")):
        with open(path, encoding="utf-8", newline="") as file:
            rows += [row for row in csv.DictReader(file) if row["kind"] == "recurrence"]
    assert rows
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(check_far_terms, rows[::max(1, len(rows) // 200)]))  # at most about 400 of them


def main():
    sys.set_int_max_str_digits(0)
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("recurrence tests passed")


if __name__ == "__main__":
    main()
