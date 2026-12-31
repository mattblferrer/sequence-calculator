"""Tests how oeis_mathematica.py reads formulas from the Mathematica programs of OEIS entries, and how they get into the tables.

usage: python test_mathematica.py path/to/fit_formula path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from math import gcd, lcm
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import formulas  # noqa: E402
from formulas import all_kinds, rows_for  # noqa: E402
from oeis_mathematica import suggestions  # noqa: E402
from recurrences import write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
formulas.longer_list = lambda *_: None


def entry(program, terms="1,2,3,4,5,6", offset=1):
    lines = [f"%S A999999 {terms}", "%N A999999 A test.", f"%O A999999 {offset},2"]
    return "\n".join([*lines, *(f"%t A999999 {line}" for line in program.split("\n"))])


def found(program, native=(), **others):
    return suggestions(entry(program, **others), 999999, set(native).__contains__)


def check(program, *expected, **others):
    assert found(program, **others) == list(expected), (program, found(program, **others))


# ---- reading ----


def test_tables():
    check("Table[GCD[n, EulerPhi[n]], {n, 1, 50}]", "gcd(n,A000010(n))", native=[10])
    check("Table[GCD[n, EulerPhi[n]], {n, 3, 50}]", "gcd(n+2,A000010(n+2))", native=[10])  # the first term is for n = 3
    check("Array[MultiplicativeOrder[2, 2 # + 1] &, 50]", "order(2,2*n+1)")
    check("a[n_] := LCM @@ (Range[n]^2 + 1)", "lcmof(k=1,n,k^2+1)")
    check("Rest[FoldList[Times, 1, Prime[Range[20]]]]", "product(k=1,n,A000040(k))", native=[40])
    check("GCD @@@ Partition[Prime[Range[90]] + 1, 2, 1]", "gcd(A000040(n)+1,A000040(n+1)+1)", native=[40])


def test_tables_of_factors():
    check("a[n_] := Times @@ (#[[1]]^(#[[2]] - 1) & /@ FactorInteger[n])", "prodprimes(n,p^(e-1))")
    check("a[n_] := Module[{f = FactorInteger[n], p, e}, p = f[[;; , 1]]; e = f[[;; , 2]]; Times @@ (p^e - 1)]",
          "prodprimes(n,p^e-1)")


def test_lists():
    check("Select[Range[100], EulerPhi[#] == 4 &]", "nth(k=1,n,A000010(k)=4)", native=[10], terms="1,8,10")
    check("a[n_] := Sum[If[PrimeQ[EulerPhi[k] + n], 1, 0], {k, 1, n/2}]\nTable[a[n], {n, 1, 100}]",  # up to floor(n/2)
          "sum(k=1,floor(n/2),if(isprime(A000010(k)+n),1,0))", native=[10])


def test_lists_that_grow():
    """The list of the terms so far gives a recurrence"""
    check("f[l_List] := Block[{k = 1}, While[MemberQ[l, k] || PrimeQ[GCD[k, l[[ -1]]]], k++ ]; Append[l, k]]; Nest[f, {1}, 72]",
          "least(k=1,and(not(used(k)),not(isprime(gcd(k,a(n-1))))))")
    check("Fold[Append[#1, Total@GCD[#1, #2]] &, {1}, Range@64]", "sum(k=1,n-1,gcd(a(k),n-1))")
    check("NestList[EulerPhi[#] + 3 &, 5, 40]", "prodprimes(a(n-1),(p-1)*p^(e-1))+3")


def test_left_out():
    """What it can't read has to give nothing, rather than something else"""
    for program in ("Block[{s = {1}}, s]",
                    "Table[{n, n^2}, {n, 9}]",  # a list of lists
                    "a[n_] := f[n] + 1",
                    "Import[\"b999999.txt\", \"Table\"]",
                    "Table[GCD[n, , {n, 9}]",
                    "a[n_] := Module[{s = 0, t = 1}, Do[s += t; t = 2 k, {k, n}]; s]",  # t is from the round before
                    "Table[Permanent[Table[LCM[i, j], {i, n}, {j, n}]], {n, 9}]"):
        check(program)


# ---- to a table ----


def test_script():
    """From programs to rows, and to the calculator."""
    lcms = [lcm(*(d + 1 for d in range(1, n + 1) if n % d == 0)) for n in range(1, 201)]
    terms = [1]
    while len(terms) < 200:
        terms.append(next(k for k in range(1, 1000) if k not in terms and gcd(k, terms[-1]) == 1 and k % 2 != terms[-1] % 2))
    entries = [(999991, entry("a[n_] := LCM @@ (Divisors[n] + 1)", ",".join(map(str, lcms[:40])))),
               (999992, entry("a = {1}; Do[k = 1; While[MemberQ[a, k] || GCD[k, a[[-1]]] > 1 || Mod[k + a[[-1]], 2] == 0, k++]; "
                              "AppendTo[a, k], {n, 2, 70}]; a", ",".join(map(str, terms[:40])))),
               (999993, entry("a[n_] := GCD @@ (Divisors[n] + 1)", ",".join(map(str, lcms[:40]))))]
    lines, left_out = rows_for(sys.argv[1], entries, all_kinds)
    assert [id for id, _ in lines] == [999991, 999992] and list(left_out) == [999993], (lines, left_out)
    with tempfile.TemporaryDirectory() as name:
        write_table(Path(name) / "tables", lines, stays=lambda row: True)
        for id, expected in (("A999991", lcms[199]), ("A999992", terms[199])):
            result = subprocess.run([sys.argv[2], id, "200", "--data", name], capture_output=True, text=True)
            assert result.stdout.strip() == str(expected), (id, result)


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("Mathematica tests passed")


if __name__ == "__main__":
    main()
