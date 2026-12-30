"""Tests scripts/oeis_primes.py, which turns names of OEIS entries about primes into searches."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import oeis_primes  # noqa: E402
from oeis_primes import searches  # noqa: E402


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
        "Primes of the form k^2 + 1.": "values 1 k^2+1",
        "Primes of the form x^2 + 3*y^2.": "form all 1 1 0 3",
        "Primes of the form x^4 + y^4, x > 0, y > 0.": "form nonneg 1 1 0 0 0 1",
        "Primes p == 7, 19, 23 (mod 40) such that (p-1)/2 is also prime.": "primes; mod 40 7 19 23; prime (p-1)/2",
    }.items():
        assert first(name) == search, (name, searches(name))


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


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
