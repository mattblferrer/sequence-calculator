"""Tests scripts/oeis_triangle_parts.py, which reads from OEIS entries which part of a triangle or array a sequence is. The
expected terms are calculated here from binomial coefficients, and fit_formula has to get the same from the formulas.

usage: python tests/test_oeis_triangle_parts.py path/to/fit_formula
"""

import subprocess
import sys
import tempfile
from math import comb, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_triangle_parts import Parts, Source, Writer, is_missing, minus, plus  # noqa: E402

ROWS = 14
PASCAL = [comb(n, k) for n in range(ROWS) for k in range(n + 1)]
FROM_ONE = [n * k for n in range(1, ROWS) for k in range(1, n + 1)]                                    # n*k in rows of 1 to n
ARRAY = [(row + 1) * 10 + diagonal - row for diagonal in range(ROWS) for row in range(diagonal + 1)]   # 10*n+k, n >= 1, k >= 0
OTHERS = {7318: (0, "rows 0 0 n"), 900001: (1, "rows 1 1 n"), 900002: (5, "down 1 0"), 900003: (0, "")}
TERMS = {7318: PASCAL, 900001: FROM_ONE, 900002: ARRAY, 900003: PASCAL}

# (name, offset, terms, the first formula)
READ = [
    ("Column 3 of triangle A007318.", 0, [comb(n + 3, 3) for n in range(10)], "A007318(n+3,3)"),
    ("Fourth column (k=3) of A007318.", 3, [comb(n, 3) for n in range(3, 12)], "A007318(n,3)"),
    ("Third column of triangle A007318 divided by 3.", 1, [comb(n + 4, 5) // 3 for n in range(1, 5)], None),  # not true
    ("Third column of triangle A900001 divided by 3.", 1, list(range(3, 12)), "A900001(n+2,3)/3"),
    ("Row 2 of array A900002.", 0, list(range(20, 30)), "A900002(2,n)"),
    ("Column 2 of array in A900002.", 1, [10 * n + 2 for n in range(1, 9)], "A900002(n,2)"),
    ("Main diagonal of A900002.", 0, [11 * n + 10 for n in range(7)], "A900002(n+1,n)"),
    ("Central terms of triangle A007318.", 0, [comb(2 * n, n) for n in range(7)], "A007318(2*n,n)"),
    ("Row sums of A007318.", 0, [2 ** n for n in range(12)], "sum(k=0,n,A007318(n,k))"),
    ("Row sums of triangle in A900001.", 1, [n * n * (n + 1) // 2 for n in range(1, 12)], "sum(k=1,n,A900001(n,k))"),
    ("Sum of the squares of row n of A007318.", 0, [comb(2 * n, n) for n in range(9)], "sum(k=0,n,A007318(n,k)^2)"),
    ("Row products of A007318.", 0, [prod(comb(n, k) for k in range(n + 1)) for n in range(9)], "product(k=0,n,A007318(n,k))"),
    ("Largest term in row n of triangle A007318.", 0, [comb(n, n // 2) for n in range(12)], "maxof(k=0,n,A007318(n,k))"),
    ("Number of odd terms in row n of A007318.", 0, [2 ** n.bit_count() for n in range(12)], "sum(k=0,n,A007318(n,k)%2)"),
    ("Antidiagonal sums of A007318.", 0, [1, 1, 2, 3, 5, 8, 13, 21, 34], "sum(k=0,floor(n/2),A007318(n-k,k))"),
    ("Antidiagonal sums of array A900002.", 0,
     [sum(10 * (row + 1) + d - row for row in range(d + 1)) for d in range(10)], "sum(k=0,n,A900002(n-k+1,k))"),
    ("Final terms of rows of triangle A900001.", 1, [n * n for n in range(1, 10)], "A900001(n,n)"),
    ("a(n) = T(2n,n-1), T given by A007318.", 1, [comb(2 * n, n - 1) for n in range(1, 6)], "A007318(2*n,n-1)"),
    ("T(n,0) + T(n,1) + ... + T(n,[ n/2 ]), T given by A007318.", 0,
     [sum(comb(n, k) for k in range(n // 2 + 1)) for n in range(9)], "sum(k=0,floor(n/2),A007318(n,k))"),
    ("a(n) = Sum_{k=0..n-1} T(n,k) * T(n,k+1), with T given by A007318.", 1, [comb(2 * n, n - 1) for n in range(1, 9)],
     "sum(k=0,n-1,A007318(n,k)*A007318(n,k+1))"),
    ("Self-convolution of row n of array T given by A900001.", 1,
     [sum(n * k * n * (n + 1 - k) for k in range(1, n + 1)) for n in range(1, 9)],
     "sum(k=1,n,A900001(n,k)*A900001(n,n-k+1))"),
    # the array T(i,j) = binomial(i+j,i), of which the calculator only has the triangle
    ("a(n) = T(n,n+2), array T as in A007318.", 0, [comb(2 * n + 2, n) for n in range(6)], "A007318(2*n+2,n+2)"),
    # without a layout, entries are terms
    ("Column 2 of triangle A900003.", 2, [comb(n, 2) for n in range(2, 12)], "A900003(n*(n+1)/2+2)"),
    ("Row sums of A900003.", 0, [2 ** n for n in range(12)], "sum(k=0,n,A900003(n*(n+1)/2+k))"),
    # what isn't there
    ("Row sums of A007318.", 0, [1, 2, 4, 8, 16, 31, 57], None),
    ("Conjecture: row sums of A007318.", 0, [2 ** n for n in range(12)], None),
    ("Sums of A007318.", 0, [2 ** n for n in range(12)], None),
    ("Row sums of A900009.", 0, [2 ** n for n in range(12)], "A900009"),  # which isn't native
]


def entry(name):
    return f"%S A999999 0\n%N A999999 {name}\n"


def test_reading():
    parts = Parts(OTHERS, TERMS.get)
    for name, offset, terms, expected in READ:
        found = parts.suggestions(999999, entry(name), offset, terms)
        assert (found[0] if found else None) == expected, (name, found)
        assert is_missing(found) == (expected == "A900009")


def test_trees():
    n, k = ("name", "n"), ("name", "k")
    text = Writer({"k": ("number", 7)}).text
    assert text(plus(plus(n, 3), -3)) == "n" and text(plus(plus(n, 1), -3)) == "n-2"
    assert minus(("+", n, k), k) == n and minus(plus(n, 2), n) == ("number", 2) and minus(n, minus(n, k)) == k


def test_views():
    """Each view has the same entries as the terms say, and writes them for the layout in the calculator"""
    pairs = [(diagonal, place) for diagonal in range(ROWS) for place in range(diagonal + 1)]
    for native in ("rows 0 0 n", "rows 1 1 n", "up 1 1", "down 0 0"):
        way, row, column = native.split()[0], int(native.split()[1]), int(native.split()[2])
        for view in ("rows 0 0 n", "up 0 0", "down 0 0"):
            source = Source(7318, 0, view, PASCAL, native)
            for index, (diagonal, place) in enumerate(pairs):
                n, k = {"rows": (diagonal, place), "up": (diagonal - place, place), "down": (place, diagonal - place)}[source.way]
                assert source.at(n, k) == PASCAL[index]
                there = {"rows": (diagonal, place), "up": (diagonal - place, place), "down": (place, diagonal - place)}[way]
                written = source.entry(("number", n), ("number", k), Writer())
                assert written == f"A007318({there[0] + row},{there[1] + column})", (native, view, n, k, written)


def test_calculating(tool):
    """Only with A007318, which is in C++, and as triangle A900003 without its layout"""
    lines, parts = [], Parts(OTHERS, TERMS.get)
    for name, offset, terms, expected in READ:
        if "A007318" in name and expected and offset + len(terms) > 5:
            found = parts.suggestions(999999, entry(name), offset, terms)
            lines.append("\t".join(["A999999", str(offset), " ".join(map(str, terms)), *found]))
    assert len(lines) > 10
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder) / "tables").mkdir()
        answers = subprocess.run([tool, "--transforms", folder], input="\n".join(lines) + "\n", check=True, capture_output=True,
                                 text=True).stdout.splitlines()
    for line, answer in zip(lines, answers, strict=True):
        assert answer.split("\t")[1:4:2] == ["fits", "0"], (line, answer)


if __name__ == "__main__":
    test_reading()
    test_trees()
    test_views()
    test_calculating(sys.argv[1])
    print("oeis_triangle_parts: all tests passed")
