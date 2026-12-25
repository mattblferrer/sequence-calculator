"""Tests scripts/recurrences.py, and the calculator far beyond the lists of the OEIS.

usage: python test_recurrences.py path/to/seqcalc
"""

import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from recurrences import is_conjecture, terms_needed  # noqa: E402

DATA = ROOT / "web" / "data"
LARGE = (1000, 3001)


def test_is_conjecture():
    recurrence = "a(n) = 2*a(n-1) + a(n-3)."
    for expected, lines in (
        (False, [f"%F A000001 {recurrence}"]),
        (False, []),  # only the signature, which the OEIS lists as a fact
        (True, [f"%F A000001 Empirical: {recurrence}"]),
        (True, ["%F A000001 Conjectured g.f.: x/(1-2*x-x^3)."]),
        (True, ["%F A000001 Conjectures from _Someone_: (Start)", f"%F A000001 {recurrence}", "%F A000001 (End)"]),
        (False, ["%F A000001 Conjectures from _Someone_: (Start)", "%F A000001 a(n) > n. (End)",
                 f"%F A000001 {recurrence}"]),
        (True, ['%H A000001 <a href="/index/Rec#order_03">Index</a>, signature (2,0,1) (conjectured).']),
        (False, [f"%F A000001 Conjecture: {recurrence}", "%C A000001 The conjectured recurrence is true, see the link."]),
        (False, ["%C A000001 Conjecture: a(n) is never a square."]),
        (False, ['%H A000001 Someone, <a href="/x">Some conjectures about generating functions</a>.']),
    ):
        assert is_conjecture("\n".join(lines)) == expected, lines


def test_terms_needed():
    assert terms_needed([1, 1], [0, 1, 1, 2, 3, 5]) == 2
    assert terms_needed([1, 1], [7, 1, 1, 2, 3, 5]) == 3
    assert terms_needed([1, 1], [0, 1, 1, 2, 3, 6]) == 6


def check_far_terms(line):
    """The calculator jumps to a term. Here, it is one term after the other."""
    id, offset, _, *lists = line.split(" ")
    coefficients, a = (list(map(int, text.split(","))) for text in lists)
    while len(a) <= max(LARGE):
        a.append(sum(c * a[-j] for j, c in enumerate(coefficients, 1)))
    for i in LARGE:
        n = int(offset) + i
        command = [sys.argv[1], id, str(n), "--data", str(DATA)]
        result = subprocess.run(command, capture_output=True, text=True, encoding="utf-8")
        assert result.returncode == 0 and int(result.stdout) == a[i], f"{id}: a({n}) is wrong. {result.stderr}"


def test_far_terms():
    lines = [line for path in sorted((DATA / "recurrences").glob("*.txt"))
             for line in path.read_text(encoding="utf-8").splitlines()]
    assert lines
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(check_far_terms, lines[::max(1, len(lines) // 200)]))  # at most about 400 of them


def main():
    sys.set_int_max_str_digits(0)
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("recurrence tests passed")


if __name__ == "__main__":
    main()
