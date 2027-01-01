"""Tests scripts/program_trees.py and scripts/oeis_programs.py, which read Maple and Mathematica programs with helper functions
from OEIS entries, and what scripts/triangles.py makes of them with the program fit_triangle.

usage: python tests/test_oeis_programs.py path/to/fit_triangle path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import oeis_programs  # noqa: E402
import triangles  # noqa: E402
from formula_trees import Unreadable  # noqa: E402
from oeis_programs import suggestions  # noqa: E402
from program_trees import Maple, Mathematica  # noqa: E402
from recurrences import write_table  # noqa: E402
from test_oeis_triangles import entry, terms_of  # noqa: E402

PARTITIONS = ["%p b:= proc(n, i) option remember; `if`(n=0, 1, `if`(i<1, 0,",
              "%p       expand(add(x^j*b(n-i*j, i-1), j=0..n/i))))",
              "%p     end:",
              "%p T:= n-> (p-> seq(coeff(p, x, i), i=0..degree(p)))(b(n$2)):",
              "%p seq(T(n), n=0..14);  # _A Person_, Jan 01 2020"]


def programs(*lines, **more):
    return suggestions(entry("%N x", *lines, **more))[1]


def test_trees():
    n, one = ("name", "n"), ("number", 1)
    assert Maple("f:= n-> n+1:").program() == [("assign", ("name", "f"), ("function", ["n"], ("+", n, one)))]
    assert Mathematica("f[n_] := n + 1").program() == [("assign", ("call", ("name", "f"), [("pattern", "n", None)]), ("+", n, one))]
    # a product without a sign, and a power from the right
    assert Mathematica("2 n^2^k").program() == [("*", ("number", 2), ("^", n, ("^", ("number", 2), ("name", "k"))))]
    # what can't be read is left out, and the next statement counts again
    assert Maple("f:= ):  n+1;").program()[-1] == ("+", n, one)


def test_maple():
    helper = "b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^j*b(n-i*j,i-1))));"
    assert programs(*PARTITIONS) == [f"rows 0 0 {helper}let(p=b(n,n),degree(p))|{helper}let(p=b(n,n),coef(p,k))"]
    # an array by antidiagonals
    made = programs("%p A:= proc(n, k) option remember; `if`(n=0, 1, k*A(n-1, k)+1) end:", "%p seq(seq(A(n, d-n), n=0..d), d=0..9);")
    assert made[0] == "down 0 0|A(n,k)=if(n=0,1,k*A(n-1,k)+1);A(n,k)"
    # statements in a procedure, and a row that is a list
    made = programs("%p T:= proc(n) local l; if n=1 then return 1 fi; l:= sort([seq(i*n, i=1..3)]); l[] end: seq(T(n), n=1..9);")
    row = "row_(n)=if(n=1,[1],let(l=sort(list(i=1,3,i*n)),l));"
    flat = row.replace("row_(n)=", "row_(n)=flat(").replace(";", ");")  # if it is a list of lists
    assert made == [f"rows 1 1 {row}len(row_(n))|{row}row_(n)[k]", f"rows 1 1 {flat}len(row_(n))|{flat}row_(n)[k]"]
    # a procedure that gives several items, for itself too
    made = programs("%p T:= proc(n) option remember; `if`(n=1, 1, [n, T(`if`(n::even, n/2, 3*n+1))][]) end: seq(T(n), n=1..9);")
    assert "T(n)=if(n=1,[1],join([n],T(if(n%2=0,n/2,3*n+1))));" in made[0], made
    # true and false aren't the x of the polynomials, which can have any name
    made = programs("%p b:= proc(x, t) option remember; `if`(x=0, 1, b(x-1, true)*`if`(t, z, 1)+b(x-1, false)) end:",
                    "%p T:= n-> seq(coeff(b(n, false), z, i), i=0..n): seq(T(n), n=0..9);")
    assert made and made[0].startswith("rows 0 0 n|") and "if(t,x,1)" in made[0], made


def test_mathematica():
    helper = "b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^j*b(n-i*j,i-1))));"
    assert programs("%t b[n_, i_] := b[n, i] = If[n == 0, 1, If[i < 1, 0, Sum[x^j*b[n-i*j, i-1], {j, 0, n/i}]]];",
                    "%t T[n_] := CoefficientList[b[n, n], x]; T /@ Range[0, 14] // Flatten") == [
        f"rows 0 0 {helper}degree(b(n,n))|{helper}coef(b(n,n),k)"]
    # the definition for fewer arguments comes first, wherever it is
    made = programs("%t t[n_, k_] := t[n, k] = t[n-1, k-1] + 2*t[n-1, k]; t[n_, n_] = 1; t[n_, 0] = 2; Table[t[n, k], {n, 0, 9}, {k, 0, n}]")
    assert made[0] == "rows 0 0 n|t(n,n_)=if(n=n_,1,if(n_=0,2,t(n-1,n_-1)+2*t(n-1,n_)));t(n,k)", made
    # a function inside another one, and a table that goes down
    made = programs("%t T[n_, k_] := Module[{f}, f[0] = 1; f[m_] := f[m] = k*f[m-1] + 1; f[n]]; Table[T[n, k], {n, 0, 9}, {k, n, 0, -1}]")
    assert made[0] == "rows 0 0 n|T(n,k)=f1(n,k);f1(m,k)=if(m=0,1,k*f1(m-1,k)+1);T(n,n-k)", made


def test_limits():
    """A program for the published terms only, such as with nmax = 9, could be wrong for later ones"""
    rows = "%t nmax = 9; row[n_] := Table[n*k, {k, 0, n}]; rows = Table[row[n], {n, 0, nmax}]; T[n_, k_] := rows[[n+1, k+1]];"
    assert programs(f"{rows} Table[T[n, k], {{n, 0, nmax}}, {{k, 0, n}}]")[:2] == [
        "rows 0 0 n|f_(n)=n;n*k", "rows 0 0 n|T(n,k)=row(n)[k+1];row(n)=list(k_=0,n,n*k_);T(n,k)"]
    for index in ("{i, nmax}", "{i, 40}"):
        assert not programs(f"%t nmax = 9; f[n_, k_] := Sum[i^k, {index}]; Table[f[n, k], {{n, 0, nmax}}, {{k, 0, n}}]"), index


def test_left_out():
    assert not programs("%p seq(seq(unknown(n, k), k=0..n), n=0..9);")
    assert not programs("%C Conjecture: this is right.", "%F Conjecture: T(n,k) = 1.", "%t f[n_] := Import[n]; Table[f[n], {n, 9}]")
    for text in ("import os; os.system('x')", "__import__('os')", "f[", ""):
        assert programs(f"%t {text}") == [], text
    # only a part of a fraction
    made = programs("%p T:= proc(n, k) option remember; `if`(n=0, 1, T(n-1, k)/(n+k)) end: seq(seq(T(n, k), k=0..n), n=0..9);", keywords="sign,frac,tabl")
    assert made[0].endswith(";numerator(T(n,k))"), made
    try:
        oeis_programs.iterator(("number", 1))
    except Unreadable:
        return
    raise AssertionError("an index")


def parts(count):
    """Partitions of n by the number of parts"""
    rows = [[1]] + [[0] * (n + 1) for n in range(1, count)]
    for part in range(1, count):
        for n in range(part, count):
            for k, ways in enumerate(rows[n - part]):
                rows[n][k + 1] += ways
    return rows


def steps(count):
    """Square array with a(0) = 1, a(n) = k*a(n-1) + 1, by antidiagonals from the first row down"""
    def value(n, k):
        return sum(k ** i for i in range(n + 1))
    return [[value(i, s - i) for i in range(s + 1)] for s in range(count)]


def multiples(count):
    return [[1]] + [[n, 2 * n, 3 * n] for n in range(2, count + 1)]


def test_fit(tool, seqcalc):
    """The whole way from entries to terms that are far out"""
    entries = [
        (999001, entry("%N x", *PARTITIONS, terms=terms_of(parts(13)))),
        (999002, entry("%N x", "%p A:= proc(n, k) option remember; `if`(n=0, 1, k*A(n-1, k)+1) end:",
                       "%p seq(seq(A(n, d-n), n=0..d), d=0..9);", terms=terms_of(steps(12)))),
        (999003, entry("%N x", "%p T:= proc(n) local l; if n=1 then return 1 fi; l:= sort([seq(i*n, i=1..3)]); l[] end:",
                       "%p seq(T(n), n=1..9);", offset="1,2", keywords="nonn,tabf", terms=terms_of(multiples(30)))),
        (999004, entry("%N x", *PARTITIONS, terms=terms_of(steps(12)))),  # other terms
    ]
    with tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "tables"
        output.mkdir()
        write_table(output, [], stays=lambda row: False)
        lines, left_out = triangles.rows_from_programs(tool, output, entries, [], {id: "" for id, _ in entries})
        rows = {id: next(csv.reader([line])) for id, line in lines}
        assert left_out == {999004: "doesn't give the terms"}, left_out
        assert rows[999001][4].startswith("rows 0 0 n "), rows[999001]  # the program for the lengths of the rows has a short formula
        assert rows[999002][4].startswith("down 0 0 "), rows[999002]
        assert rows[999003][4].startswith("rows 1 1 if(n=1,1,3) "), rows[999003]
        for id, first, table, row, k in [(999001, 0, parts(41), 40, 11), (999002, 0, steps(31), 30, 20), (999003, 1, multiples(200), 150, 2)]:
            index = first + sum(map(len, table[:row])) + k
            result = subprocess.run([seqcalc, "--data", folder, f"A{id:06}", str(index)], capture_output=True, text=True)
            assert result.stdout.split()[:1] == [str(table[row][k])], (id, result.stdout[:200], result.stderr[:200])


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    test_trees()
    test_maple()
    test_mathematica()
    test_limits()
    test_left_out()
    test_fit(*sys.argv[1:])
    print("all right")
