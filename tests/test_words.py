"""Tests scripts/words.py, which turns names of OEIS entries about words and strings into rules."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from words import word_rule  # noqa: E402


def test_names():
    for name, rule in (
        ("Number of binary strings of length n with equal numbers of 000 and 001 substrings.", "letters=0..1;length=n;where=count(000)=count(001)"),
        ("Number of n-length words w over a 3-ary alphabet {a_1,a_2,a_3} such that w contains never more than j consecutive letters a_j (for 1<=j<=3).",
         "letters=1..3;length=n;where=count(11)=0 & count(222)=0 & count(3333)=0"),
        ("Number of strings of numbers x(i=1..n) in 0..2 with sum i^2*x(i) equal to n^2*2.", "numbers=0..2;length=n;sum=i^2*x;total=2*n^2"),
        ("Number of strings of numbers x(i=1..3) in 0..n with sum i*x(i)^2 equal to n*9.", "numbers=0..n;length=3;sum=i*x^2;total=3*n^2"),
        ("Number of integer sequences of length n+1 with sum zero and sum of absolute values 32.", "numbers=any;length=n+1;absolute=32"),
        ("Number of strings over Z_3 of length n with trace 1 and subtrace 2.", "ring=Z3;length=n;trace=1;subtrace=2;count=all"),
        ("S(n; 0,1) = S(n; 2,3) where S(n; t,s) is the number of length n 4-ary strings whose digits sum to t mod 4 and whose sum of products of all "
         "pairs of digits sum to s mod 4.", "ring=Z4;length=n;trace=0;subtrace=1;count=all"),
        ("Number of inversion sequences of length n avoiding the consecutive patterns 012 and 210.", "inversions=012,210;length=n"),
        ("Number of ascent sequences of length n with no consecutive repeated letters.", "bounded=ascents;extra=1;length=n;flats=0"),
        ("Number of 10-ascent sequences of length n with no consecutive repeated letters.", "bounded=ascents;extra=10;length=n;flats=0"),
        ("Number of multisets of exactly two nonempty binary words with a total of n letters such that no word has a majority of 0's.",
         "words=majority;collection=multisets;total=n;exactly=2"),
        ("Number of sets of nonempty words with a total of n letters over n-ary alphabet such that within each prefix of a word every letter of the "
         "alphabet is at least as frequent as the subsequent alphabet letter.", "words=prefix;letters=n;collection=sets;total=n"),
        ("Christoffel word of slope 4/7.", "word=slope 4/7"),
    ):
        found = word_rule(name)
        assert found and found[0] == rule, (name, found)


def test_infinite_words():
    for name, terms, rule in (
        ("Limiting word of the morphism 0->1, 1->0100.", "1,0,1", "word=0->1, 1->0 1 0 0;start=0;limit=1"),
        ("{001->2}-transform of the infinite Fibonacci word A003849.", "0,1", "word=A003849;replace=0 0 1->2"),
        ("{1->2}-transform of the Sturmian word A080764.", "1,1", "word=0->1, 1->1 1 0;start=1;limit=1;replace=1->2"),
        # blocks can have several limits, so the rule has more letters of this one
        ("Limiting word of the mapping 00->1000, 10->00, starting with 00.", "1,0,0,0", "word=0 0->1 0 0 0, 1 0->0 0;start=0 0;limit=1 0 0 0"),
    ):
        found = word_rule(name, terms)
        assert found and found[0] == rule, (name, found)


def test_names_without_a_rule():
    for name in (
        "Number of squarefree ternary words of length n.",
        "Number of binary strings of length n with equal numbers of 000 and 001 substrings, up to reversal.",
        "Number of ascent sequences of length n avoiding the pattern 021.",
        "Yet another version of the ternary tribonacci word: fixed point of the morphism 1 -> 1,0; 0 -> 1,-1; -1 -> 1; starting from a(0) = 1.",
        "",
    ):
        assert word_rule(name) is None, name


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
