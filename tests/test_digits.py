"""Tests scripts/digits.py: parsing of table-driven digit function names."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from digits import (  # noqa: E402
    parse_circular,
    parse_comp,
    parse_concat,
    parse_digitwise,
    parse_filter,
    parse_frac_base,
    parse_iter,
    parse_map,
    parse_pal,
    parse_pow_first,
)


def test_parse_circular():
    assert parse_circular("Number of base 21 circular n-digit numbers with adjacent digits differing by 1 or less.") == [
        "circular 21 1"
    ]
    assert parse_circular("Number of base 5 circular n-digit numbers with adjacent digits differing by 3 or less.") == [
        "circular 5 3"
    ]
    assert parse_circular("Number of base 1 circular n-digit numbers with adjacent digits differing by 0 or less.") == []


def test_parse_comp():
    native = {40, 45, 72577}
    assert parse_comp("a(n) = A000040(A072577(n)).", native) == ["comp 40 72577"]
    assert parse_comp("a(n) = A000040(A999999(n)).", native) == []


def test_parse_pow_first():
    assert parse_pow_first("Powers of 2 with initial digit 2.") == ["pow_first 2 2 0", "pow_first 2 2 1"]
    assert parse_pow_first("Powers of 3 beginning with 7.") == ["pow_first 3 7 0", "pow_first 3 7 1"]


def test_parse_pal():
    assert parse_pal("Base-8 palindromes that start with 3.", [3, 27]) == ["pal 8 3 0 1"]
    assert parse_pal("Palindromes in base 5.", [0, 1, 2]) == ["pal 5 0 0 1", "pal 5 -1 0 1"]
    assert parse_pal("a(n) = (A002113(n) + 1) / 2.", [1, 2]) == ["pal 10 0 1 2", "pal 10 -1 1 2"]


def test_parse_iter():
    assert parse_iter("Reverse and Add! sequence starting with 196.", [196, 887]) == ["iter 196 rev_add 10 0"]
    assert parse_iter("Reverse and add (in base 3).", [1, 2]) == ["iter 1 rev_add 3 0"]
    assert parse_iter("RATS: Reverse Add Then Sort the digits applied to previous term, starting with 1.", [1, 2]) == [
        "iter 1 rats 10 0"
    ]
    assert parse_iter("Sort then Add, a(1)=3.", [3, 6]) == ["iter 3 sort_add 10 0"]


def test_parse_concat():
    assert parse_concat("a(n) = n concatenated with n + 1.", 0) == ["concat n_nk 10 10 1"]
    assert parse_concat("Concatenation of numbers from n down to 1.", 1) == ["concat n_to_1 10 10"]
    assert parse_concat("Concatenation of numbers from 1 to n in binary.", 1) == [
        "concat 1_to_n 2 2",
        "concat 1_to_n 2 10",
    ]


def test_parse_map():
    native = {45, 34686}
    assert parse_map("Sum of digits of 2^n.", native) == ["map exp 2 sum 10 1"]
    assert parse_map("Sum of squares of digits of n.", native) == ["map n sum 10 2"]
    assert parse_map("Product of decimal digits of n.", native) == ["map n prod 10"]
    assert parse_map("Number of 1's in binary expansion of Fibonacci(n).", native) == ["map fib count 2 1"]
    assert parse_map("Number of digits in the base 3 representation of n-th Fibonacci number.", native) == [
        "map fib len 3"
    ]
    assert parse_map("Final digit of prime(n).", native) == ["map prime last 10"]
    assert parse_map("Leading digit of n!.", native) == ["map fact first 10"]
    assert parse_map("2^n written in base 5.", native) == ["map exp 2 repr 5"]
    assert parse_map("Replace any decimal digit '1' with '2' and vice versa.", native) == ["map n swap 10 1 2"]
    assert parse_map("Delete all odd digits from n.", native) == ["map n omit_mask 10 682"]
    assert parse_map("Delete all digits '1' from the sequence of nonnegative integers.", native) == ["map n omit 10 1"]
    assert parse_map("Product of digits of A034686(n).", native) == [
        "map seq 34686 0 prod 10",
        "map seq 34686 1 prod 10",
        "map seq 34686 -1 prod 10",
    ]


def test_parse_filter():
    assert parse_filter("Multiples of 3 with all odd digits.") == ["filter lin 3 0 only_mask 10 682"]
    assert parse_filter("Multiples of 2 containing only digits 0,1,2.") == ["filter lin 2 0 only_mask 10 7"]
    assert parse_filter("Squares composed of digits {0, 1, 4}.") == ["filter sq only_mask 10 19"]
    assert parse_filter("Positive integers without digit 0.") == ["filter pos no_digit 10 0", "filter n no_digit 10 0"]


    assert parse_filter("Multiples of 3 containing a 3 in their decimal representation.") == [
        "filter lin 3 0 has_digit 10 3"
    ]
    assert parse_filter("Number of runs in the base 2 representation of n is congruent to 0 mod 8.") == [
        "filter n runs_mod 2 8 0",
        "filter pos runs_mod 2 8 0",
    ]


def test_parse_frac_base_and_digitwise():
    assert parse_frac_base("n written in fractional base 3/2.") == ["frac_base 3 2 repr"]
    assert parse_frac_base("Sum of digits of n written in fractional base 4/3.") == ["frac_base 4 3 sum"]
    assert parse_digitwise("Tersum n + 9.") == ["digitwise add 3 9"]
    assert parse_iter("Start with 1 and repeatedly reverse the digits and add 5 to get the next term.", [1, 6]) == [
        "iter 1 rev_add 10 5"
    ]
    assert parse_pal("a(n)=(s(n)+2)/3, where s(n)=n-th base 3 palindrome that starts with 1.", [1, 2]) == [
        "pal 3 1 2 3"
    ]
    assert parse_map("In the sequence of prime numbers, replace all the '2' digits with '0' and vice versa.", set()) == [
        "map prime swap 10 2 0"
    ]
    assert parse_map("In the number n, replace all (decimal) digits '0' with '1' and vice versa.", set()) == [
        "map n swap 10 0 1"
    ]
    assert parse_map("Number of distinct base-2 digits of n.", set()) == ["map n distinct 2"]
    assert parse_map("Number of distinct runs in base-2 digits of n.", set()) == ["map n druns 2"]


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all digits script tests passed")
