"""Tests scripts/oeis_triangles.py, which reads formulas for T(n,k) from OEIS entries, and scripts/triangles.py with the
programs fit_triangle and seqcalc.

usage: python tests/test_oeis_triangles.py path/to/fit_triangle path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb, factorial, gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas as formula_table  # noqa: E402
import triangles  # noqa: E402
from oeis_triangles import (Unreadable, layouts, maple_clauses, mathematica_clauses, pari_clauses, read_value,  # noqa: E402
                            suggestions, with_maple_conditions, wrapped)
from recurrences import write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formula_table.longer_list = lambda *_: None


def entry(*lines, terms="1", offset="0,1", keywords="nonn,tabl"):
    """An entry in the OEIS format, from lines such as "%F T(n,k) = n" """
    return "\n".join([f"%S A999001 {terms}", *(f"{line[:2]} A999001 {line[3:]}" for line in lines),
                      f"%K A999001 {keywords}", f"%O A999001 {offset}"]) + "\n"


def formulas(*lines, **more):
    return suggestions(entry(*lines, **more))[1]


def test_conditions():
    n, k, zero = ("name", "n"), ("name", "k"), ("number", 0)
    below = "compare", "<=", zero, k
    assert read_value("0<=k<=n") == ("call", "and", [below, ("compare", "<=", k, n)])
    assert read_value("k == 0 || !(k > n)") == ("call", "or", [("compare", "=", k, zero), ("call", "not", [("compare", ">", k, n)])])
    assert read_value("n\\2") == ("call", "floor", [("/", n, ("number", 2))])
    assert read_value("n%2") == ("%", n, ("number", 2))
    for text in ("n+", "k <=", "(n", "n ? 1", "", "__import__('os')"):
        try:
            read_value(text)
        except Unreadable:
            continue
        raise AssertionError(text)


def test_text():
    assert formulas("%N Triangle read by rows: T(n,k) = n*k + 1.") == ["n*k+1"]
    # other letters, an index that is k itself, and entries that come before
    assert formulas("%N Triangle T(n,m) = Sum_{k=m..n} binomial(n,k)*m^k.") == ["sum(j=k,n,binomial(n,j)*k^j)"]
    assert formulas("%N A triangle.", "%F T(n+1,k) = T(n,k) + 2*T(n,k-1).") == ["T((n-1),k)+2*T((n-1),k-1)"]
    assert "|T(n-1,k)+T(n-1,k-1)|k=0?T(n,n)|k=0?1|k=n?1" in formulas("%N A triangle.", "%F T(n,k) = T(n-1,k) + T(n-1,k-1), T(n,0) = T(n,n) = 1.")
    assert "|n*k|k=n?0|k=n-1?1" in formulas("%N A triangle.", "%F T(n,k) = n*k, T(n,n) = 0, T(n,n-1) = 1.")
    assert formulas("%N A triangle.", "%F T(n,k) = n*k; T(n,k) = 0 if k > n.") == ["|n*k|k>n?0"]
    # a formula without T(n,k) in the name
    assert "2^n*k" in formulas("%N Triangle read by rows: 2^n*k, 0 <= k <= n.")
    # conjectures aren't facts
    assert not formulas("%N A triangle.", "%F Conjecture: T(n,k) = n*k.")
    assert not formulas("%N A triangle.", "%F Conjectures: (Start)", "%F T(n,k) = n*k. (End)")
    assert not formulas("%N A triangle.", "%C The formulas have not yet been proved in general.", "%F T(n,k) = n*k.",
                        "%o (PARI) T(n,k) = n*k")
    # other triangles, with their own n and k
    assert formulas("%N Triangle T(n,k) = A007318(n,k)*A008279(k,n).") == ["(binomial(n,k))*(k!/(k-n)!)"]
    assert not formulas("%N Triangle T(n,k) = A123456(n,k).")
    # both signs of the Stirling numbers of the first kind
    found = formulas("%N Triangle T(n,k) = Stirling1(n,k)*k.")
    assert set(found) == {"(-1)^(n-k)*stirling1(n,k)*k", "stirling1(n,k)*k"}
    assert "root(k,n)" in formulas("%N Array T(n,k) = k^(1/n).")


def test_programs():
    def one(reads, program):
        clauses = list(reads(program))
        assert clauses, program
        return clauses

    first, second = one(mathematica_clauses, "T[n_, 0] := 1; T[n_, k_] := T[n, k] = If[k > n, 0, 2 T[n-1, k-1]]")
    assert first.args == [("name", "n"), ("number", 0)] and second.body[:2] == ("call", "if")
    assert formulas("%N x", "%t T[n_, 0] := 1; T[n_, k_] := T[n, k] = If[k > n, 0, 2 T[n-1, k-1]]") == [
        "|if(k>n,0,2*T(n-1,k-1))|k=0?1"]
    assert formulas("%N x", "%t T[n_, k_] /; k <= n := Sum[Binomial[n, j] k^j, {j, 0, n}]") == [
        "sum(j=0,n,binomial(n,j)*k^j)"]
    assert formulas("%N x", "%t f[n_, k_] := With[{q = Quotient[k, n]}, q^2 + Mod[k, n]]") == ["floor(k/n)^2+(k%n)"]
    assert formulas("%N x", "%t f[n_, k_] := DivisorSum[n, #^k &]") == ["sumdiv(j,n,j^k)"]
    # another function in its place, with a sum that needs a new letter
    assert formulas("%N x", "%o (PARI) g(m) = sum(j=0, m, j^2);", "%o T(n,k) = sum(j=1, k, g(n-j));") == [
        "sum(j=1,k,(sum(m=0,(n-j),m^2)))"]
    assert formulas("%N x", "%o (PARI) T(n,k) = if(k==0, 1, n%2, k\\2, stirling(n,k,2))") == []  # PARI's if has no more
    assert formulas("%N x", "%o (PARI) {T(n,k) = if(k<0||k>n, 0, stirling(n,k,2)*k!)}") == ["if(or(k<0,k>n),0,stirling2(n,k)*k!)"]
    assert formulas("%N x", "%p T := (n,k) -> add(binomial(n,j), j=0..k):") == ["sum(j=0,k,binomial(n,j))"]
    assert formulas("%N x", "%p A999001 := proc(n,k) option remember; if k = 0 then 1 elif k > n then 0 else procname(n-1,k-1)+n; "
                    "fi; end:") == ["if(k=0,1,if(k>n,0,T(n-1,k-1)+n))"]
    assert with_maple_conditions("if a then b else c end if").replace(" ", "") == "if((a),(b),(c))"
    assert not list(pari_clauses("T(n,k) = my(x=1); x+n")) and not list(maple_clauses("T := proc(n,k) local x; x := n end"))


def test_tables_and_layouts():
    ways, found = suggestions(entry("%N x", "%t Table[Binomial[n, k]*k, {n, 1, 10}, {k, 0, (n+1)/2}] // Flatten"))
    assert ways[0] == "rows 1 0 floor((n+1)/2)" and found == ["rows 1 0 floor((n+1)/2)|binomial(n,k)*k"]
    _, found = suggestions(entry("%N x", "%t a[n_, k_] := n^k; Table[a[n-k, k], {n, 10}, {k, n, 0, -1}]"))
    assert found == ["n^k", "rows 1 0 n-0|((n-(n-k))^(n-k))"]

    ways = layouts(entry("%N Irregular triangle T(n,k) for n >= 2 and 1 <= k <= n/2.", keywords="tabf"))
    assert ways[0].startswith("rows 2 1") and "rows 2 1 floor(n/2)" in ways
    assert layouts(entry("%N Array read by antidiagonals upwards."))[0] == "up 0 0"
    assert layouts(entry("%N Array read by antidiagonals."))[0] == "down 0 0"

    assert wrapped("n/k", "numerator") == "numerator(n/k)"
    assert wrapped("|n/k|k=0?1/n", "denominator") == "|denominator(n/k)|k=0?denominator(1/n)"


def terms_of(rows):
    return ",".join(str(value) for row in rows for value in row)


def test_fit(tool, seqcalc):
    """The whole way from entries to terms that are far out"""
    entries = [
        # Pascal's triangle from its recurrence. The formula is quicker
        (999001, entry("%N x", "%F T(n,k) = T(n-1,k) + T(n-1,k-1), T(0,0) = 1.",
                       terms=terms_of([comb(n, k) for k in range(n + 1)] for n in range(9)))),
        # borders that the recurrence needs, and a wrong one that it doesn't need
        (999002, entry("%N x", "%F T(n,k) = 2*T(n-1,k) + T(n-1,k-1), T(n,0) = 1, T(n,n) = 7.",
                       terms=terms_of(borders_and_twos(9)))),
        # it refers to the next one, so it needs a second round
        (999003, entry("%N Triangle T(n,k) = A999004(n,k) + 1.",
                       terms=terms_of([factorial(n) // factorial(k) * 3 + 1 for k in range(n + 1)] for n in range(9)))),
        (999004, entry("%N Triangle T(n,k) = 3*n!/k!.",
                       terms=terms_of([factorial(n) // factorial(k) * 3 for k in range(n + 1)] for n in range(9)))),
        # an array by antidiagonals, upwards although the name doesn't say so
        (999005, entry("%N Array T(n,k) = n^2+k, n, k >= 1, read by antidiagonals.", offset="1,2",
                       terms=terms_of([(s - k) ** 2 + k for k in range(1, s)] for s in range(2, 11)))),
        # denominators
        (999006, entry("%N Denominators of the triangle T(n,k) = k/n, 1 <= k <= n.", offset="1,3", keywords="frac,tabl",
                       terms=terms_of([n // gcd(n, k) for k in range(1, n + 1)] for n in range(1, 10)))),
        # a formula that gives other terms, and one with too few terms
        (999007, entry("%N Triangle T(n,k) = n+k.", terms=terms_of([n * k for k in range(n + 1)] for n in range(9)))),
        (999008, entry("%N Triangle T(n,k) = n+k.", terms="0,1,2")),
    ]
    lines, left_out = triangles.rows_for(tool, entries)
    rows = {id: next(csv.reader([line])) for id, line in lines}
    assert set(rows) == {999001, 999002, 999003, 999004, 999005, 999006}, left_out
    assert left_out == {999007: "doesn't give the terms", 999008: "too few terms to compare with"}
    assert rows[999001][4].startswith("rows 0 0 n ") and rows[999001][5:] == ["", "if(and(n=0,k=0),1,T(n-1,k)+T(n-1,k-1))"]
    assert rows[999002][5:] == ["", "if(k=0,1,2*T(n-1,k)+T(n-1,k-1))"]
    assert rows[999003][6] == "(3*n!/k!)+1"
    assert rows[999005][4].startswith("up 1 1") and rows[999006][6] == "denominator(k/n)"

    with tempfile.TemporaryDirectory() as folder:
        write_table(Path(folder) / "tables", lines, stays=lambda row: False)
        for id, n, expected in [(999001, 5048, comb(99, 98)), (999003, 5051, factorial(100) // factorial(1) * 3 + 1),
                                (999006, 5047, 100 // gcd(100, 97))]:
            result = subprocess.run([seqcalc, "--data", folder, f"A{id:06}", str(n)], capture_output=True, text=True)
            assert result.stdout.split()[:1] == [str(expected)], (id, result.stdout[:200], result.stderr[:200])


def borders_and_twos(count):
    rows = [[1]]
    for n in range(1, count):
        before = rows[-1] + [0]
        rows.append([1] + [2 * before[k] + before[k - 1] for k in range(1, n + 1)])
    return rows


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    test_conditions()
    test_text()
    test_programs()
    test_tables_and_layouts()
    test_fit(*sys.argv[1:])
    print("all right")
