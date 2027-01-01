"""Tests how searches for numbers with a property get from OEIS entries into the tables: oeis_numbers.py turns names into
searches, and fit_search takes one of them for number_searches.py. test_primes.py tests what both kinds of searches share.

usage: python test_number_searches.py path/to/fit_search
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_numbers import formula, searches  # noqa: E402

FIT_SEARCH = str(Path(sys.argv[1]).resolve())


def first(name):
    found = searches(name)
    return found[0] if found else None


def test_formulas():
    for text, expected in {
        "2k^2 + 1": "2*k^2+1",
        "(2k-1)(k+3)": "(2*k-1)*(k+3)",
        "k(k+1)/2": "k*(k+1)/2",
        "sigma(phi(k)) - 2 tau(k)": "A000203(A000010(k))-2*A000005(k)",
        "digsum(k^2) + k": "digitsum(k^2,10)+k",
        "gcd(k, 6)": "gcd(k,6)",
    }.items():
        assert formula(text, "k") == expected, (text, formula(text, "k"))
    for text in ("k!", "m + k", "sigma(k", "k)", "zeta(k)", "[k/2]", "k; import os", ""):
        assert formula(text, "k") is None, text


def test_names():
    for name, search in {
        "Numbers k such that phi(k) = phi(k+2).": "numbers 1; if A000010(k)=A000010(k+2)",
        "Numbers k such that phi(2k-1) < phi(2k), where phi is Euler's totient function A000010.":
            "numbers 1; if A000010(2*k-1)<A000010(2*k)",
        "Numbers n such that sigma(n) = 2*n = sigma(n+1).": "numbers 1; if A000203(k)=2*k; if 2*k=A000203(k+1)",
        "Numbers k such that (2k)^4 + 1 is prime.": "numbers 1; prime (2*k)^4+1",
        "Numbers k such that k^2+1 and k^2+3 are both prime.": "numbers 1; prime k^2+1; prime k^2+3",
        "Numbers k such that 6*k-1, 6*k+1 and 6*k+5 are primes.": "numbers 1; prime 6*k-1; prime 6*k+1; prime 6*k+5",
        "Numbers k such that 6*k +- 1 are twin primes.": "numbers 1; prime 6*k-1; prime 6*k+1",
        "Numbers k such that 3*k + 1 is a square.": "numbers 1; if A010052(3*k+1)",
        "Numbers that are the sum of 2 nonzero squares.": "sums 2 any 1 - 1 n^2",
        "Numbers that are the sum of three nonzero squares.": "sums 3 any 1 - 1 n^2",
        "Numbers that are the sum of 2 squares in exactly 3 ways.": "sums 2 any 3 3 1 n^2",
        "Numbers that are the sum of 3 nonnegative cubes in more than 1 way.": "sums 3 any 2 - 0 n^3",
        "Numbers that are the sum of 5 distinct positive cubes.": "sums 5 distinct 1 - 1 n^3",
        "Numbers that are the sum of eight fourth powers in ten or more ways.": "sums 8 any 10 - 1 n^4",
        "Numbers that are the sum of 4 nonzero 6th powers.": "sums 4 any 1 - 1 n^6",
        "Numbers that contain a 7.": "anydigit 10 7",
        "Numbers that contain only digits 1, 2 and 5.": "digits 10 1 2 5",
        "Numbers beginning with letter 'o' in English.": "numbers 0; spelled begins o",
        "Numbers k such that k and the sum of digits of k are prime.": "numbers 1; prime k; prime digitsum(k,10)",
        "Numbers k such that phi(k) == 2 (mod 6).": "numbers 1; if A000010(k)%6=2",
        "Composite numbers k such that sigma(k) == 4 (mod k).": "numbers 1; if (A000203(k)-4)%k=0; composite k",
        "Numbers k such that phi(k)+1 | sigma(k+1).": "numbers 1; if A000203(k+1)%(A000010(k)+1)=0",
        "Numbers k such that k and k+1 have the same number of divisors.": "numbers 1; if A000005(k)=A000005(k+1)",
        "Numbers n such that n, n+1 and n+2 are all semiprimes.": "numbers 1; if A001222(k)=2; if A001222(k+1)=2; if A001222(k+2)=2",
        "Odd abundant numbers k such that k+1 is squarefree.": "numbers 1; if k%2=1; if A000203(k)>2*k; if A008966(k+1)",
        "Numbers k such that the sum of the divisors of k is a square.": "numbers 1; if A010052(A000203(k))",
        "Numbers with exactly 3 distinct prime factors.": "numbers 1; if A001221(k)=3",
        "Products of 4 distinct primes.": "numbers 1; if A008966(k); if A001221(k)=4",
        "Triangular numbers that are squarefree.": "numbers 1; if A010052(8*k+1); if A008966(k)",
        "Numbers k such that phi(k) and sigma(k) are relatively prime.": "numbers 1; if gcd(A000010(k),A000203(k))=1",
    }.items():
        assert first(name) == search, (name, searches(name))


def test_names_that_say_something_else():
    for name in ("Numbers that are not the sum of 4 tetrahedral numbers.", 
                 "Numbers k such that phi(k) = phi(k+2) for some reason.", "Numbers k such that prime(k)+2 is prime.",
                 "Numbers that are the sum of 2 squares but not sum of 3 nonzero squares.", "Numbers k such that x^2+1 is prime.",
                 "Smallest number that is the sum of 2 squares in exactly n ways.", "Numbers that are the sum of 1 square."):
        assert searches(name) == [], (name, searches(name))


def fitted(terms, *candidates):
    """What fit_search answers about a sequence with these terms"""
    with tempfile.TemporaryDirectory() as folder:
        line = "\t".join(["A001494", "1", " ".join(map(str, terms)), *candidates])
        result = subprocess.run([FIT_SEARCH, folder, "number"], input=line + "\n", check=True, capture_output=True, text=True)
    id, *answer = result.stdout.rstrip("\n").split("\t")
    assert id == "A001494"
    return answer


def test_fit():
    multiples = list(range(0, 200, 7))
    from_1, from_0 = "numbers 1; if k%7=0", "numbers 0; if k%7=0"
    assert fitted(multiples, from_1, from_0) == ["fits", "", "", from_0]
    assert fitted(multiples[1:], from_1, from_0) == ["fits", "", "", from_1]
    assert fitted(multiples, from_1) == ["none", "wrong at n = 1"]
    # The k where 2^k - 1 is prime, with a proof for each
    exponents = [2, 3, 5, 7, 13, 17, 19, 31, 61, 89]
    status, largest = fitted(exponents, "numbers 1; prime 2^k-1")[1:3]
    assert status == "" and int(largest) >= 10
    # A proof for a prime with 1001 digits takes too long
    assert fitted([453], "numbers 453; prime 10^1000+k")[1] == "unproven"


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
