"""Tests how searches for primes get from OEIS entries into the tables: oeis_primes.py turns names into searches, and
fit_search takes one of them for primes.py.

usage: python test_primes.py path/to/fit_search
"""

import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import oeis_primes  # noqa: E402
import prime_forms  # noqa: E402
import prime_programs  # noqa: E402
import search_tables  # noqa: E402
from oeis_primes import searches  # noqa: E402
from recurrences import write_table  # noqa: E402

FIT_SEARCH = str(Path(sys.argv[1]).resolve())


def first(name):
    found = searches(name)
    return found[0] if found else None


def test_names():
    for name, search in {
        "Primes congruent to {1, 3} mod 8.": "primes; mod 8 1 3",
        "Primes == +-1 (mod 7).": "primes; mod 7 1 6",
        "Primes of the form 4*k + 3.": "primes; mod 4 3",
        "Primes p such that 7 is not a square mod p.": "primes; nopower 2 7",
        "Inert rational primes in Q(sqrt(3)).": "primes; symbol 12 -1",
        "Rational primes that decompose in the quadratic field Q(sqrt(-11)).": "primes; symbol -11 1",
        "Primes that are squares mod 7.": "primes; mod 7 0 1 2 4",
        "Primes p such that x^5 = 2 has no solution mod p.": "primes; nopower 5 2",
        "Primes p such that x^4 = -1 has a solution mod p.": "primes; power 4 -1",
        "Primes with primitive root 2.": "primes; order 2 1",
        "Primes with 3 as smallest primitive root.": "primes; root 3",
        "Primes p such that the multiplicative order of 2 modulo p is (p-1)/3.": "primes; order 2 3",
        "Primes written in base 3.": "primes; give rebase(p,3,10)",
        "Primes multiplied by 4.": "primes; give 4*p",
        "Divisible only by primes congruent to 1 mod 3.": "made 3 1",
        "Primes having only {1, 4, 7} as digits.": "digits 10 1 4 7",
        "Primes that contain digits 1 and 9 only.": "digits 10 1 9",
        "Primes in A000045.": "terms A000045",
        "Primes p such that 2*p+1 and 4p+3 are also prime.": "primes; prime 2*p+1; prime 4*p+3",
        "Primes that remain prime through 2 iterations of function f(x) = 2x + 1.": "primes; prime 2*p+1; prime 4*p+3",
        "Primes p such that the differences between the 4 consecutive primes starting with p are (6, 4, 2).": "primes; gaps 6 4 2",
        "Primes p such that 28*p +- 3 are primes.": "primes; prime 28*p-3; prime 28*p+3",
        "Primes of the form 2^p-3 with p also prime.": "primes; prime 2^p-3; give 2^p-3",
        "Primes of the form 5*p^2+5*p+1, where p is a prime.": "primes; prime 5*p^2+5*p+1; give 5*p^2+5*p+1",
        "Primes of the form k^2 + 1.": "values 1 k^2+1",
        "Primes of the form x^2 + 3*y^2.": "form all 1 1 0 3",
        "Primes of the form x^4 + y^4, x > 0, y > 0.": "form nonneg 1 1 0 0 0 1",
        "Primes p == 7, 19, 23 (mod 40) such that (p-1)/2 is also prime.": "primes; mod 40 7 19 23; prime (p-1)/2",
    }.items():
        assert first(name) == search, (name, searches(name))


def test_forms():
    for name, search in {
        "Primes of the form k!!! + 1.": "values 1 product(j=0,floor((k-1)/3),k-3*j)+1",
        "Primes of the form k!4+8, where k!4 is the quadruple factorial number (A007662).":
            "values 1 product(j=0,floor((k-1)/4),k-4*j)+8",
        "Primes of the form 20*R_k + 1, where R_k is the repunit (A002275) of length k.": "values 1 20*((10^k-1)/9)+1",
        "Primes of the form prime(k)*k! + 1.": "values 1 A000040(k)*k!+1",
        "Primes of the form F(k)+k where F(k) is the k-th Fibonacci number.": "values 1 A000045(k)+k",
        "Primes of the form floor((7/6)^k).": "different 1 floor((7/6)^k)",
        "Primes of the form floor(k^Pi).": "different 1 floor(exp(pi*log(k)))",
        "Primes of the form p*q*r - 1, where p, q and r are primes (not necessarily distinct).":
            "grid p:prime q:prime r:prime p*q*r-1",
        "Primes of the form 2^i + q^j where i >= 0, j >= 1, q = odd prime.": "grid i:0 j:1 q:oddprime 2^i+q^j",
        "Primes of the form 2^i + 2^j + 1, i > j > 0.": "grid j:1 i:0>j 2^i+2^j+1",
        "Primes of the form F(i)^2 + F(j)^3, where F() are Fibonacci numbers.": "grid i:A000045@1 j:A000045@1 i^2+j^3",
        "Primes of form p^2+q^3 where p and q are primes.": "values 1 if(k=1,17,A000040(k)^3+4)",
        "Primes of the form p*q+4 where p and q are consecutive primes.": "values 1 A000040(k)*A000040(k+1)+4",
        "Primes of the form p*q + 2 where p and q are twin primes.": "primes; prime p+2; prime p*(p+2)+2; give p*(p+2)+2",
        "Primes not of the form p + 2^k, p prime and k >= 0.": "primes; nogrid k:0 p:prime p+2^k",
        "Primes of the form -x^2 + 3*x*y + 3*y^2 (as well as of the form 5*x^2 + 9*x*y + 3*y^2).": "primes; represented -1 3 3",
        "Primes of the form x^2 + 5x*y + y^2 for x and y nonnegative.": "form nonneg 1 1 5 1",
        "Primes formed by concatenating k with k-1.": "values 1 concat(k,k-1)",
        "Primes formed by reverse concatenation of 3 consecutive triangular numbers.":
            "values 1 concat(concat((k+2)*((k+2)+1)/2,(k+1)*((k+1)+1)/2),k*(k+1)/2)",
        "Prime sums of 3 distinct positive 5th powers.": "grid a:1 b:1>a c:1>b a^5+b^5+c^5",
        "Primes that are the sum of 401 consecutive primes.": "values 1 A007504(k+400)-if(k=1,0,A007504(k-1))",
        "Primes that are the sum of the cubes of four primes, not necessarily distinct.":
            "grid a:prime b:prime>=a c:prime>=b d:prime>=c a^3+b^3+c^3+d^3",
        "Primes that are sums of eighth powers of two distinct primes.": "grid a:prime b:prime>a a^8+b^8",
        "Primes that are the sum of 3 consecutive squares.": "values 1 (k+0)^2+(k+1)^2+(k+2)^2",
    }.items():
        found = prime_forms.searches(name)
        assert search in found, (name, found)
    for name in ("Primes.", "Number of primes of the form 4*k+1 below n.", "Primes of the form k^2 + 1 whose digits are odd.",
                 "Primes of the form g(k) + 1.", "Semiprimes of the form 2^k - 1.", "Primes of the form x + y with x*y squarefree."):
        assert prime_forms.searches(name) == [], (name, prime_forms.searches(name))


def test_programs():
    def found(*lines):
        entry = "\n".join(["%I A000353", "%S A000353 7,23", "%N A000353 Some primes.", *lines, "%O A000353 1,1"])
        return prime_programs.searches(entry, 353, lambda id: id == 40)
    assert found("%t A000353 Select[Table[k! + k + 1, {k, 1, 99}], PrimeQ]") == ["values 1 k!+k+1"]
    assert found("%t A000353 Select[Prime[Range[100]], PrimeQ[2 # + 1] &]")[0] == "primes; prime 2*p+1"
    assert found("%o A000353 (PARI) forprime(p=2, 999, if(isprime(2*p+1), print1(p, \", \")))")[0] == "primes; prime 2*p+1"
    assert found("%o A000353 (PARI) for(k=1, 999, if(isprime(k^2+1), print1(k, \", \")))")[0] == "numbers 1; prime k^2+1"
    # one that reads files, and one with a sequence that isn't native
    assert found("%o A000353 (PARI) for(k=1, 999, if(isprime(k), print1(read(k), \", \")))") == []
    assert found("%t A000353 Select[Range[100], PrimeQ[#] && PrimePi[#] > 5 &]") == []


def test_names_that_say_something_else():
    for name in ("Primes.", "Primes p such that p+2 is a square.", "Primes of the form k^2 + j*k + 1 + m.", "Primes with an odd digit.",
                 "Primes of the form a(n) + 1.", "Primes written in base 16.", "Primes in the sequence A000045 or A000032."):
        assert searches(name) == [], (name, searches(name))


def test_formulas():
    assert oeis_primes.formula("2p(p + 1)", ["p"]) == "2*p*(p+1)"
    assert oeis_primes.formula("p**2 - 2", ["p"]) == "p^2-2"
    assert oeis_primes.formula("2*q+1", ["p"]) is None
    assert oeis_primes.formula("2*+*p", ["p"]) is None
    assert oeis_primes.polynomial("(x^2+x)/2+1", "x") == [1, Fraction(1, 2), Fraction(1, 2)]
    assert oeis_primes.polynomial("2^x", "x") is None
    assert oeis_primes.form("(x^3+y^3)/2", "x", "y") == (2, [1, 0, 0, 1])
    assert oeis_primes.form("x^2+x*y+1", "x", "y") is None


def test_values_never_run_code():
    # names are downloaded, so nothing in them may run, or take long
    assert oeis_primes.value("2^3-1/2", {}) == Fraction(15, 2)
    for text in ("__import__('os')", "x.real", "(1).__class__", "[1]", "9^9^9^9", "1/0", "f(2)", "2;3"):
        assert oeis_primes.value(text, {"x": 1}) is None, text


def fitted(terms, *candidates, offset=1, tables=None):
    """What fit_search answers about a sequence with these terms"""
    with tempfile.TemporaryDirectory() as folder:
        if tables:
            write_table(Path(folder) / "tables", tables, stays=lambda row: False)
        line = "\t".join(["A000353", str(offset), " ".join(map(str, terms)), *candidates])
        result = subprocess.run([FIT_SEARCH, folder, "prime"], input=line + "\n", check=True, capture_output=True, text=True)
    id, *answer = result.stdout.rstrip("\n").split("\t")
    assert id == "A000353"
    return answer


def test_fit_takes_the_first_that_gives_all_terms():
    right = "primes; mod 40 7 19 23; prime (p-1)/2"
    assert fitted([7, 23, 47, 59, 167], "primes; mod 40 7", right, "primes; mod 40 7 19 23; prime (p-1)/2; prime p") \
        == ["fits", "", "", right]
    assert fitted([5, 13, 17], "primes; mod 4 3", "primes; mod 4 2 1") == ["none", "wrong at n = 1", "wrong at n = 1"]
    squares = [p * p for p in range(2, 200) if all(p % d for d in range(2, p))]
    assert fitted(squares, "primes; give p^2") == ["fits", "", "", "primes; give p^2"]


def test_largest_n():
    # one in 100,000 primes, or fewer, fits this
    rare = "primes; mod 100003 7; prime 2*p+3"
    terms = [p for p in range(7, 20_000_000, 100003) if all(q % d for q in (p, 2 * p + 3) for d in range(2, int(q**0.5) + 1))]
    result, status, largest, search = fitted(terms, rare)
    assert (result, status, search) == ("fits", "", rare) and len(terms) <= int(largest) < 300000, (terms, largest)
    # The primes 2^k - 1: a number above 3.3 * 10^24 isn't proven to be prime, and the 10th one is 2^89 - 1
    mersenne = [2**k - 1 for k in (2, 3, 5, 7, 13, 17, 19, 31, 61, 89)]
    assert fitted(mersenne[:7], "values 1 2^k-1") == ["fits", "", "9", "values 1 2^k-1"]
    status, largest = fitted(mersenne, "values 1 2^k-1")[1:3]
    assert status == "unproven" and int(largest) >= 10


def test_searches_in_tables():
    plus_1 = [(2522, "A002522,0,formula,,,,n^2+1\n")]
    assert fitted([2, 5, 17, 37], "terms A002522", tables=plus_1)[0] == "fits"
    assert fitted([2, 5, 17, 37], "terms A002522") == ["none", "needs A002522"]


def test_why_not():
    assert search_tables.why_not(["wrong at n = 1", "needs A002522"]) == "needs a sequence that isn't native"
    assert search_tables.why_not(["wrong at n = 3", "too much work"]) == "too much work"
    assert search_tables.why_not(["wrong at n = 3"]) == "wrong terms"
    assert search_tables.why_not(["bad row: the form isn't positive"]) == "the form isn't positive"


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
