"""Tests scripts/oeis_values.py, which turns names of OEIS entries about least and largest numbers into searches."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_values import searches  # noqa: E402


def test_names():
    for name, expected in {
        "Least k such that k*2^n+1 is prime.": ["least k >= 1; prime k*2^n+1", "least k >= 0; prime k*2^n+1"],
        "Least k > 0 such that 2^k+n is prime.": ["least k >= 1; prime 2^k+n"],
        "Least k such that n*k+1 is prime, or 0 if no such k exists.": ["least k >= 1; prime n*k+1", "least k >= 0; prime n*k+1"],
        "Smallest number with exactly n divisors.": ["first A000005(k) from 1"],
        "Least k such that A000005(k) = n.": ["first A000005(k) from 1", "first A000005(k) from 0"],
        "Smallest prime >= n.": ["least prime k >= n"],
        "Smallest prime > 2^n.": ["least prime k >= 2^n+1"],
        "Largest prime <= n.": ["greatest prime k <= n"],
        "Largest prime < 10^n.": ["greatest prime k <= 10^n-1"],
    }.items():
        assert searches(name) == expected, (name, searches(name))


def test_names_without_a_search():
    for name in (
        "Nearest prime to n.",
        "Least k such that the k-th word in English has n letters.",
        "Least number of the form k*2^m+1 that is prime.",
        "Smallest prime > x^y.",  # x and y aren't n
        "",
    ):
        assert searches(name) == [], name


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
