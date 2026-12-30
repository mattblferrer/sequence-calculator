"""Tests scripts/oeis_triangle_series.py, which reads generating functions of rows and columns from OEIS entries, and what
scripts/triangles.py makes of them with the program fit_triangle.

usage: python tests/test_oeis_triangle_series.py path/to/fit_triangle path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb, factorial, gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import triangles  # noqa: E402
from oeis_triangle_series import suggestions  # noqa: E402
from recurrences import write_table  # noqa: E402
from test_oeis_triangles import entry, terms_of  # noqa: E402


def series(*lines, **more):
    """The formulas without the conditions that come after them"""
    return [made[1:].split("|")[0] if made[0] == "|" else made for made in suggestions(entry(*lines, **more))[1]]


def test_riordan_arrays():
    assert series("%N Riordan array (1/(1-x), x/(1-x)).")[0] == "[x^n](1/(1-x))*(x/(1-x))^N"
    assert series("%N Exponential Riordan array [exp(x), x].")[0] == "n![x^n](exp(x))*(x)^N/N!"
    assert series("%N Inverse of the Riordan array (1-x, x-x^2).")[0] == "[x^n]compose(1/(1-x),reverse(x-x^2))*reverse(x-x^2)^N"
    almost = suggestions(entry("%N Almost-Riordan array ( 1/(1-x) | 1/(1-x)^2, x/(1-x) )."))[1]
    assert almost == ["|[x^(n-1),N=k-1](1/(1-x)^2)*(x/(1-x))^N|k=0?[x^n,N=0]1/(1-x)"]


def test_text():
    assert series("%N x", "%F G.f. of column k: x^k/(1-x)^(k+1).")[0] == "[x^n]x^N/(1-x)^(N+1)"
    assert series("%N Triangle T(n,k) = [x^k] (1+x)^n.")[0] == "[x^k,N=n](1+x)^N"
    assert series("%N Triangle T(n,k) = [x^(n*k)] Product_{j=1..n} (1+x^j).")[0] == "[x^(n*k),N=n]product(k=1,N,1+x^k)"
    assert series("%N Coefficients of the polynomials p(n,x) = (1+x)^n.")[:2] == ["[x^k](1+x)^N", "[x^(n-k),N=n](1+x)^N"]
    # the coefficients of a sum over the powers of x are a formula already
    assert "binomial(n,k-0)" in series("%N x", "%F G.f. of row n: Sum_{k=0..n} binomial(n,k)*x^k.")
    # a value that the entry states for the first column
    stated = suggestions(entry("%N x", "%F G.f. of column k: x^k/(1-x)^(k+1).", "%F T(n,0) = 5."))[1]
    assert stated[0].startswith("|[x^n]x^N/(1-x)^(N+1)|k=0?5|")
    # fractions
    assert series("%N Denominators of a triangle.", "%F G.f. of row n: exp(n*x).", keywords="frac,tabl")[0] == "[x^k]denominator(exp(N*x))"
    # conjectures aren't facts
    assert not series("%N x", "%F Conjecture: g.f. of column k: x^k/(1-x)^(k+1).")
    assert not series("%N x", "%F Conjectures: (Start)", "%F G.f. of column k: x^k/(1-x)^(k+1). (End)")


def test_programs():
    assert series("%N x", "%t Table[CoefficientList[(1+x)^n, x], {n, 0, 9}]")[0] == "[x^k](1+x)^N"
    assert series("%N x", "%o (PARI) T(n,k) = polcoeff((1+x)^n, k)")[0] == "[x^k,N=n](1+x)^N"
    assert series("%N x", "%o (PARI) T(n,k) = my(A=(1+x)^n); 2*polcoeff(A, k)")[0] == "[x^k,N=n]2*(1+x)^N"
    # special polynomials, as sums that the calculator can read
    assert series("%N x", "%t CoefficientList[ChebyshevT[n, x], x]")[0] == (
        "[x^k]sum(k=0,floor(N/2),N*(-1)^k*binomial(N-k,k)*(2*x)^(N-2*k)/(2*(N-k)))")


def irregular(count):
    """The coefficients of (1+x+x^2)^n"""
    rows = [[1]]
    for _ in range(1, count):
        before = [0, 0, *rows[-1], 0, 0]
        rows.append([sum(before[i:i + 3]) for i in range(len(before) - 2)])
    return rows


def test_fit(tool, seqcalc):
    """The whole way from entries to terms that are far out"""
    entries = [
        (999001, entry("%N Riordan array (1/(1-x), x*(1+x)/(1-x)).", terms=terms_of(delannoy(9)))),
        # the entry doesn't say how long the rows are
        (999002, entry("%N x", "%F G.f. of row n: (1+x+x^2)^n.", keywords="nonn,tabf", terms=terms_of(irregular(9)))),
        # column 0 is different
        (999003, entry("%N x", "%F G.f. of column k: x^k/(1-x)^(k+1).",
                       terms=terms_of([int(n == 0) if k == 0 else comb(n, k) for k in range(n + 1)] for n in range(9)))),
        # an almost-Riordan array: 1/(1-3x), then Pascal's triangle
        (999004, entry("%N Almost-Riordan array ( 1/(1-3*x) | 1/(1-x), x/(1-x) ).",
                       terms=terms_of([3 ** n, *(comb(n - 1, k) for k in range(n))] for n in range(9)))),
        # fractions in lowest terms: n^k/k!
        (999005, entry("%N Array of denominators read by antidiagonals: the coefficients of the generating functions of the rows.",
                       "%F G.f. of row n: exp(n*x).", keywords="frac,tabl",
                       terms=terms_of([factorial(k) // gcd(factorial(k), (s - k) ** k) for k in range(s + 1)] for s in range(9)))),
        # a formula comes before a generating function
        (999006, entry("%N Triangle T(n,k) = 5*binomial(n,k).", "%F G.f. of row n: 5*(1+x)^n.",
                       terms=terms_of([5 * comb(n, k) for k in range(n + 1)] for n in range(9)))),
        # other terms
        (999007, entry("%N x", "%F G.f. of row n: (1+x)^n.",
                       terms=terms_of([n * k + 1 for k in range(n + 1)] for n in range(9)))),
    ]
    lines, left_out = triangles.rows_for(tool, entries)
    rows = {id: next(csv.reader([line])) for id, line in lines}
    assert left_out == {999007: "doesn't give the terms"}, left_out
    assert rows[999001][6] == "[x^n](1/(1-x))*(x*(1+x)/(1-x))^N"
    assert rows[999002][4].startswith("rows 0 0 2*n ") and rows[999002][6] == "[x^k](1+x+x^2)^N"
    assert rows[999003][6] == "if(k=0,if(n=0,1,0),[x^n]x^N/(1-x)^(N+1))"
    assert rows[999004][6] == "if(k=0,[x^n,N=0]1/(1-3*x),[x^(n-1),N=k-1](1/(1-x))*(x/(1-x))^N)"
    assert "denominator" in rows[999005][6]
    assert rows[999006][6] == "5*binomial(n,k)"

    with tempfile.TemporaryDirectory() as folder:
        write_table(Path(folder) / "tables", lines, stays=lambda row: False)
        far = delannoy(31)
        for id, n, expected in [(999001, 30 * 31 // 2 + 11, far[30][11]), (999002, 30 ** 2 + 17, irregular(31)[30][17]),
                                (999003, 30 * 31 // 2, 0), (999004, 30 * 31 // 2, 3 ** 30),
                                (999004, 30 * 31 // 2 + 4, comb(29, 3))]:
            result = subprocess.run([seqcalc, "--data", folder, f"A{id:06}", str(n)], capture_output=True, text=True)
            assert result.stdout.split()[:1] == [str(expected)], (id, result.stdout[:200], result.stderr[:200])


def delannoy(count):
    """Column k has the generating function x^k (1+x)^k / (1-x)^(k+1), so T(n,k) = T(n-1,k) + T(n-1,k-1) + T(n-2,k-1)"""
    rows = []
    for n in range(count):
        rows.append([int(k == 0) if n == 0 else sum(rows[n - a][k - b] for a, b in [(1, 0), (1, 1), (2, 1)]
                                                    if 0 <= k - b <= n - a) for k in range(n + 1)])
    return rows


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    test_riordan_arrays()
    test_text()
    test_programs()
    test_fit(*sys.argv[1:])
    print("all right")
