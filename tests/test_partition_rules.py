"""Tests scripts/oeis_partitions.py, which turns names of OEIS entries about partitions into rules for their parts."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import oeis_partitions  # noqa: E402
from partition_rules import largest_n, variants  # noqa: E402


def test_names():
    for name, rule in (
        ("Number of partitions of n into nonsquares.", "parts=not k^2"),
        ("Number of partitions of n into distinct 6k-1 primes.", "parts=primes where (k+1)%6=0;each=1"),
        ("Number of partitions of n into parts not of form 4k+2, 12k, 12k+1 or 12k-1.",
         "parts=not 0,1,2,6,10,11 mod 12"),
        ("Number of partitions of n in which the least part is 3.", "parts=if k>=3;with=3"),
        ("Number of partitions of n in which each part occurs an odd number (or zero) times.",
         "times=(m=0)+(m%2=1)>0"),
        ("Number of ways to write n as an ordered sum of 5 squares of positive integers.",
         "parts=k^2;count=5;order=composition"),
        ("Number of partitions of 2n+1 in which no parts are multiples of 4.", "parts=if k%4<>0;of=2*n+1"),
        ("Number of partitions of n-th semiprime into 2 squares.", "parts=k^2;count=2;of=A001358(n)"),
        ("Number of compositions (ordered partitions) of n into prime divisors of n.",
         "parts=divisors where isprime(k);order=composition"),
        ("The number of partitions of n in which at least one part is a multiple of 4.", "parts=0 mod 4 and all"),
        ("Number of partitions of n into sums of exactly two distinct powers of 2.", "parts=if A000120(k)=2"),
        ("Number of partitions of n into distinct parts from [1, 6].", "parts=1,2,3,4,5,6;each=1"),
        ("Number of partitions of n into 3 distinct parts from [ 1,8 ].", "parts=1,2,3,4,5,6,7,8;count=3;each=1"),
        ("Number of partitions of n with four parts in which no part occurs more than twice.", "count=4;each=2"),
    ):
        assert rule in oeis_partitions.rules(name), (name, oeis_partitions.rules(name))


def test_names_with_more_than_a_rule_for_parts():
    """A condition that isn't understood must not be dropped, because the rest would be another sequence."""
    for name in (
        "Number of set partitions of [n] into blocks of size 2.",
        "Number of partitions of n such that the median is an integer.",
        "Number of partitions of n into distinct parts with boundary size 2.",
        "Number of partitions of n whose reciprocal sum is an integer.",
        "Number of partitions of n of order n.",
        "Number of plane partitions of n.",
        "Number of partitions of n into 3 distinct parts [r,s,t] such that r < s < t where at least 1 part divides n.",
        "Total number of parts in all partitions of n into parts of size 1, 5, 10 or 25.",
        "Number of partitions of n into the sum of two refactorable numbers (A033950).",
        "Number of partitions of n into parts with at most one part <= 2.",
    ):
        assert not oeis_partitions.rules(name), (name, oeis_partitions.rules(name))


def test_largest_n():
    assert largest_n("parts=primes", 100) == 20000
    assert largest_n("parts=primes", 30000) == 30000  # never less than the last published term
    assert largest_n("parts=if k<=n;of=n^2+n", 60) == 60
    assert largest_n("parts=divisors", 200) == 1000


def test_variants():
    assert variants(["parts=primes"]) == ["parts=primes"]
    assert "parts=k^2;count<=4" in variants(["parts=k^2;count=4"])
    assert "parts=k^2;count=4;order=composition;zeros=1;kinds=2" in variants(["parts=k^2;count=4"])
    assert variants(["parts=k^2;count=3;each=1"])[1:] == ["parts=k^2;count=(j=3)+(j=2);each=1"]


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print(f"{name} passed")
