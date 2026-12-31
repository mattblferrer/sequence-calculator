"""Tests how conditions on k are read from the Mathematica programs in OEIS entries, and never anything that they don't say.

usage: python test_mathematica.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_mathematica import conditions  # noqa: E402
from oeis_numbers import searches_in_entry, simplified  # noqa: E402

COMPILED = {5, 10, 40, 203, 720, 1221, 1222, 4086, 5117, 7913, 8683, 8966}


def read(*lines, change=simplified):
    entry = "\n".join(f"%t A000001 {line}" for line in lines)
    return conditions(entry, COMPILED.__contains__, change)


def first(*lines):
    found = read(*lines)
    return found[0][0] if found else None


def test_conditions():
    for program, expected in {
        "Select[Range[100], EulerPhi[#] == EulerPhi[# + 2] &] (* _A. Name_, Jan 01 2020 *)": "A000010(k)=A000010(k+2)",
        "Select[ Range@ 100, DivisorSigma[ 1, #] > 3 # &]": "A000203(k)>3*k",
        "Do[If[DivisorSigma[1, n] > 3 n, Print[n]], {n, 1000}]": "A000203(k)>3*k",
        "lst={};Do[p=EulerPhi[n];If[PrimeQ[p+1]&&OddQ[n],AppendTo[lst,n]],{n,1000}];lst": "and(isprime(A000010(k)+1),k%2=1)",
        "Select[Range[100], PrimeNu[#] == PrimeOmega[#] == 3 &]": "and(A001221(k)=A001222(k),A001222(k)=3)",
        "Select[Range[100], IntegerQ[Sqrt[DivisorSigma[1, #]]] &]": "floor(sqrt(A000203(k)))^2=A000203(k)",
        "Select[Range[100], IntegerQ[DivisorSigma[1, #]/#] &]": "A000203(k)%k=0",
        "Select[Range[100], !Divisible[#, 4] &]": "k%4<>0",
        "Select[Range[100], Last/@FactorInteger[#]=={2,1}&]": "and(and(A001221(k)=2,sumprimes(k,if(r=1,e,0))=2),sumprimes(k,if(r=2,e,0))=1)",
        "Select[Range[100], FactorInteger[#][[-1, 1]] == 7 &]": "maxprimes(k,p)=7",
        "Select[Range[100], Max[FactorInteger[#][[All, 1]]] < 11 &]": "maxprimes(k,p)<11",
        "Select[Range[100], Total[Divisors[#]] == 2 # &]": "sumdiv(j,k,j)=2*k",
        "f[p_, e_] := (p + 1)*p^(e - 1); s[1] = 1; s[n_] := Times @@ f @@@ FactorInteger[n]; Select[Range[100], OddQ[s[#]] &]":
            "prodprimes(k,(p+1)*p^(e-1))%2=1",
        "q[n_] := Module[{e = FactorInteger[n][[;; , 2]]}, AllTrue[e, # > 1 &]]; Select[Range[100], q]": "sumprimes(k,e<=1)=0",
        "q=6; Do[If[Plus@@Last/@FactorInteger[n]==q, AppendTo[l,n]], {n,9!}]": "A001222(k)=6",
        "Select[Range[100], DigitCount[#, 4, 0] == 2 &]": "sumdigits(j,k,4,j=0)=2",
        "Select[Range[1000], PalindromeQ]": "k=A004086(k)",
        "Select[Range[100], If[EvenQ[#], DivisorSigma[0, #] == 6, False] &]": "and(k%2=0,A000005(k)=6)",
        "Flatten[Position[Table[MoebiusMu[n], {n, 100}], -1]]": "A008683(k)=-1",
        "Cases[Range[100], n_ /; GCD[n, EulerPhi[n]] == 1]": "gcd(k,A000010(k))=1",
        "Select[Prime[Range[100]], SquareFreeQ[# + 2] &]": "and(isprime(k),maxprimes(k+2,e)<=1)",
    }.items():
        assert first(program) and first(program).split(",", 2)[2] == expected + ")", (program, first(program))


def test_where_they_start():
    assert first("Select[Range[0, 100], EvenQ[#] &]") == "nth(k=0,n,k%2=0)"
    assert first("Select[Range[5, 100, 6], PrimeQ[# + 2] &]") == "nth(k=5,n,and(k%6=5,isprime(k+2)))"
    assert first("Join[{1}, Select[Range[2, 100], PrimeNu[#] == 2 &]]") == "nth(k=1,n,or(k=1,A001221(k)=2))"
    assert read("Select[Range[100]^2 + 1, EvenQ]") == [("nth(k=0,n,k%2=0)", "1 n^2+1")]


def test_what_a_pure_function_takes_in():
    # & ends a function before /@ and @@ take it, and inner functions have their own #
    assert first("Select[Range[100], And @@ (PrimeQ[# + 1] & /@ Divisors[#]) &]") == "nth(k=1,n,sumdiv(j,k,not(isprime(j+1)))=0)"
    assert first("Select[Range[100], Times @@ (Last[#] + 1 & /@ FactorInteger[#]) == 4 &]") == "nth(k=1,n,A000005(k)=4)"


def test_not_understood():
    for program in ("Select[Range[100], MyFunction[#] == 2 &]", "Select[Range[100], unknown[#] == 2 &]", "Select[data, PrimeQ]",
                    "Do[If[PrimeQ[n], Print[n^2]], {n, 100}]", "k = 1; While[k < 10, If[PrimeQ[k], Print[k]]; k++]",
                    "Select[Range[100], FromDigits[IntegerDigits[#, 2]] == 7 &]", "Select[Range[100], Length[Union[IntegerDigits[#]]] == 2 &]",
                    "Select[Range[100], EulerPhi[#] == 2 /. x -> 3 &]", "Select[Range[2.5, 100], PrimeQ]", "Select[Range[100], PrimeQ[# &]",
                    "Table[EulerPhi[n], {n, 100}]", "Select[Range[100], # == 1 &][[1]"):
        assert read(program) == [], (program, read(program))


def test_simpler_formulas():
    entry = "%%S A000001 1,4,9\n%%N A000001 Some numbers.\n%%o A000001 (PARI) isok(k) = %s;\n%%O A000001 1,2"
    for program, search in {
        "omega(2*k+1) == 2 && isprime(k+4)": "numbers 1; if A001221(2*k+1)=2; prime k+4",
        "if (k % 2, sumdigits(k) == 7)": "numbers 1; if k%2; if digitsum(k,10)=7",
        "!(sigma(k) % 3)": "numbers 1; if not(A000203(k)%3)",
        "ispower(k-1, 3)": "numbers 1; if or(k-1=0,sumprimes(k-1,e%3<>0)=0)",
        "sigma(3*k) == 7": "numbers 1; if A000203(3*k)=7",
        "sigma(k!) == 7": "numbers 1; if prodprimes(k!,(p^(e+1)-1)/(p-1))=7",
    }.items():
        assert searches_in_entry(entry % program, 1, COMPILED.__contains__)[:1] == [search], program


def test_left_out():
    entry = "%%S A000001 1,4,9\n%%N A000001 %s\n%%o A000001 (PARI) isok(k) = %s;\n%%O A000001 1,2"
    for name, program in {
        "Numbers k such that A123456(k) = 2.": "0",                       # not native
        "Numbers k that aren't easy.": "sum(j = 1, 1000, k == j^2)",     # only right for the first numbers
        "Numbers k such that k divides 2^k + 1.": "(3^k + 1) % k == 0",  # calculates the whole power
    }.items():
        assert searches_in_entry(entry % (name, program), 1, COMPILED.__contains__) == [], name


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
