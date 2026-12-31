"""Tests scripts/oeis_triangle_pairs.py, which reads generating functions in two variables and recurrences for polynomials
from OEIS entries, and what scripts/triangles.py makes of them with the program fit_triangle.

usage: python tests/test_oeis_triangle_pairs.py path/to/fit_triangle path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import triangles  # noqa: E402
from oeis_triangle_pairs import suggestions  # noqa: E402
from recurrences import write_table  # noqa: E402
from test_oeis_triangles import entry, terms_of  # noqa: E402


def pairs(*lines, **more):
    return suggestions(entry(*lines, **more))[1]


def test_text():
    made = pairs("%N x", "%F G.f.: 1/(1-x-x*y).")
    assert made[:2] == ["[x^n*y^k]1/(1-x-x*y)", "n![x^n*y^k]1/(1-x-x*y)"]
    assert "[x^(n+k)*y^k]1/(1-x-x*y)" in pairs("%N x", "%F G.f.: 1/(1-x-y).")  # an array
    # products without a sign: t*z, and t*(1+t)^2, which isn't the square of t(1+t)
    assert pairs("%N x", "%F G.f.: G(t,z) = 1/(1-tz-z).")[0] == "[x^n*y^k]1/(1-y*x-x)"
    assert pairs("%N x", "%F G.f.: 1/(1-t(1+t)^2*z^2).")[0] == "[x^n*y^k]1/(1-y*(1+y)^2*x^2)"
    # names that the line explains
    assert pairs("%N x", "%F G.f.: 1/(1-y*x*C), where C = (1-sqrt(1-4*x))/(2*x).")[0] == "[x^n*y^k]1/(1-y*x*(1-sqrt(1-4*x))/(2*x))"
    assert pairs("%N x", "%F G.f.: Product_{i>=1} 1/(1-t*x^h(i)), where h(i) = i*(i+1)/2.")[0] == (
        "[x^n*y^k]product(n=1,1/(1-y*x^(n*(n+1)/2)))")
    # equations
    assert pairs("%N x", "%F G.f.: G=G(t,z) satisfies G = 1 + z*G + t*z^2*G^2.")[0] == "[x^n*y^k]solve(A=1+x*A+y*x^2*A^2,1)"
    assert pairs("%N x", "%F G.f.: G=G(t,z) satisfies t*z*G^2 - (1-z)*G + 1 = 0.")[0] == "[x^n*y^k]solve(y*x*A^2-(1-x)*A+1=0,1)"
    # the coefficients of a logarithm often have an n below them
    assert "n!/(n-1)![x^n*y^k]log(1+x*y)" in pairs("%N x", "%F G.f.: log(1+x*y).")
    # conjectures aren't facts, and one variable is for oeis_triangle_series.py
    assert not pairs("%N x", "%F Conjecture: g.f.: 1/(1-x-x*y).")
    assert not pairs("%N x", "%F G.f. of column k: x^k/(1-x)^(k+1).")


def test_programs():
    assert pairs("%N x", "%t CoefficientList[Series[1/(1-x-x*y), {x,0,9}], {x,y}]")[0] == "[x^n*y^k]1/(1-x-x*y)"
    assert pairs("%N x", "%o (PARI) T(n,k) = n!*polcoeff(polcoeff(exp(y*(exp(x+x*O(x^n))-1)), n, x), k, y)")[0] == (
        "n![x^n*y^k]exp(y*(exp(x)-1))")


def test_recurrences():
    assert pairs("%N x", "%F p(n,x) = x*p(n-1,x) + n*p(n-2,x).") == ["T(n-1,k-1)+n*T(n-2,k)", "T(n-1,k)+n*T(n-2,k-2)"]
    assert pairs("%N x", "%F p(n,x) = x*p(n-1,x) + p'(n-1,x).")[0] == "T(n-1,k-1)+(k+1)*T(n-1,k+1)"
    assert pairs("%N x", "%F p(n,x) = (1+x)*p(n-1,x) + x^n.")[0] == "T(n-1,k)+T(n-1,k-1)+if(k=n,1,0)"
    # constant coefficients give a fraction. x p(0) + x^2 p(1) + ... for p(n) = y p(n-1) + p(n-2)
    fraction = pairs("%N x", "%F p(n,x) = x*p(n-1,x) + p(n-2,x), where p(0,x) = 1, p(1,x) = x.")
    assert any(made.startswith("[x^n*y^k]") for made in fraction), fraction
    assert not pairs("%N x", "%F p(n,x) = p(n-1,x)^2 + x.")  # not linear


def jointly(count):
    """The coefficients of u(n,x) = u(n-1,x) + x*v(n-1,x), v(n,x) = u(n-1,x) + v(n-1,x) + 1, with u(1) = v(1) = 1"""
    u, v, rows = [1], [1], []
    for _ in range(count):
        rows.append(u)
        size = max(len(u), len(v)) + 1
        u, v = [u + [0] * (size - len(u)), v + [0] * (size - len(v))]
        u, v = [a + (v[i - 1] if i else 0) for i, a in enumerate(u)], [a + b + (i == 0) for i, (a, b) in enumerate(zip(u, v))]
        u, v = without_end(u), without_end(v)
    return rows


def without_end(polynomial):
    while len(polynomial) > 1 and polynomial[-1] == 0:
        polynomial = polynomial[:-1]
    return polynomial


def partitions(count):
    """The partitions of n into k different parts"""
    rows = [[1]] + [[0] for _ in range(1, count)]
    for part in range(1, count):
        for n in range(count - 1, part - 1, -1):
            for k, ways in enumerate(rows[n - part]):
                rows[n] += [0] * (k + 2 - len(rows[n]))
                rows[n][k + 1] += ways
    return [without_end(row) for row in rows]


def peaks(count):
    """Coefficients of G = 1 + z*G + t*z^3*G^2, whose rows have the lengths 1, 1, 1, 2, 2, 2, 3, ..."""
    rows = [[1]]
    for n in range(1, count):
        row = rows[n - 1] + [0] * (n + 1 - len(rows[n - 1]))
        for i in range(n - 2):
            for a, left in enumerate(rows[i]):
                for b, right in enumerate(rows[n - 3 - i]):
                    row[a + b + 1] += left * right
        rows.append(without_end(row))
    return rows


def late(count):
    """1/(1-x) + t*x^4/(1-x-t*x)^2: rows of the lengths 1, 1, 1, 1, 2, 3, 4, ..."""
    return [[1] + [(n - 3) * comb(n - 4, k) for k in range(n - 3)] for n in range(count)]


def test_fit(tool, seqcalc):
    """The whole way from entries to terms that are far out"""
    entries = [
        (999001, entry("%N x", "%F E.g.f.: exp(x)/(1-x*y).",
                       terms=terms_of([factorial(n) // factorial(n - k) for k in range(n + 1)] for n in range(9)))),
        (999002, entry("%N x", "%F u(n,x) = u(n-1,x) + x*v(n-1,x), v(n,x) = u(n-1,x) + v(n-1,x) + 1, where u(1,x) = 1, v(1,x) = 1.",
                       offset="1,3", keywords="nonn,tabf", terms=terms_of(jointly(13)))),
        # the rows get longer as the square root of n does
        (999003, entry("%N x", "%F G.f.: Product_{i>=1} (1+t*x^i).", keywords="nonn,tabf", terms=terms_of(partitions(24)))),
        (999004, entry("%N x", "%F G.f. G=G(t,z) satisfies G = 1 + z*G + t*z^3*G^2.", keywords="nonn,tabf", terms=terms_of(peaks(16)))),
        # several rows of the same length first
        (999005, entry("%N x", "%F G.f.: 1/(1-x) + t*x^4/(1-x-t*x)^2.", keywords="nonn,tabf", terms=terms_of(late(11)))),
        # the powers k^n by antidiagonals, T(0,0) = 1
        (999006, entry("%N Array read by antidiagonals.", "%F E.g.f.: 1/(1-y*exp(x)).",
                       terms=terms_of([k ** (s - k) for k in range(s + 1)] for s in range(9)))),
        # other terms
        (999007, entry("%N x", "%F G.f.: 1/(1-x-x*y).", terms=terms_of([n * k + 1 for k in range(n + 1)] for n in range(9)))),
    ]
    lines, left_out = triangles.rows_for(tool, entries)
    rows = {id: next(csv.reader([line])) for id, line in lines}
    assert left_out == {999007: "doesn't give the terms"}, left_out
    assert rows[999001][4].startswith("rows 0 0 n ") and rows[999001][6] == "n![x^n*y^k]exp(x)/(1-x*y)"
    assert rows[999002][6].startswith("[x^n*y^k]"), rows[999002]
    assert rows[999003][4].startswith("rows 0 0 floor((sqrt(8*n+1)-1)/2) ") and rows[999003][6] == "[x^n*y^k]product(n=1,1+y*x^n)"
    assert rows[999004][4].startswith("rows 0 0 floor(n/3) ") and "solve(" in rows[999004][6], rows[999004]
    assert rows[999005][4].startswith("rows 0 0 if(n<3,0,n-3) "), rows[999005]
    assert rows[999006][4].startswith(("up 0 0 ", "down 0 0 ")), rows[999006]

    with tempfile.TemporaryDirectory() as folder:
        write_table(Path(folder) / "tables", lines, stays=lambda row: False)
        for id, first, table, row, k in [(999001, 0, [[factorial(n) // factorial(n - k) for k in range(n + 1)] for n in range(31)], 30, 11),
                                         (999002, 1, jointly(31), 30, 7), (999003, 0, partitions(50), 49, 5),
                                         (999004, 0, peaks(31), 30, 4), (999005, 0, late(31), 30, 9),
                                         (999006, 0, [[k ** (s - k) for k in range(s + 1)] for s in range(26)], 25, 12)]:
            n = first + sum(map(len, table[:row])) + k
            result = subprocess.run([seqcalc, "--data", folder, f"A{id:06}", str(n)], capture_output=True, text=True)
            assert result.stdout.split()[:1] == [str(table[row][k])], (id, result.stdout[:200], result.stderr[:200])


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    test_text()
    test_programs()
    test_recurrences()
    test_fit(*sys.argv[1:])
    print("all right")
