"""Tests scripts/oeis_formulas.py: which formulas of an OEIS entry count as facts, and which one is used."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_formulas import best_row, enough, evaluator, terms_needed  # noqa: E402

SQUARES = [n * n for n in range(20)]
LISTED = "recurrence", "proven", "3 -3 1", "0 1 4", ""
UNPROVEN = "recurrence", "unproven", "3 -3 1", "0 1 4", ""
CONJECTURE = "%F Empirical: a(n) = 3*a(n-1) - 3*a(n-2) + a(n-3)."


def row(*lines, terms=SQUARES, coefficients=(3, -3, 1), offset=0):
    text = "\n".join(f"{line[:2]} A000001 {line[3:]}" for line in lines)
    return best_row(text, list(coefficients), terms, offset)


def check(expected, *lines, **options):
    got = row(*lines, **options)
    assert got[1] == expected, (lines, got, expected)


def test_doubt():
    check(LISTED, "%N Squares.")
    check(LISTED, "%F a(n) = 3*a(n-1) - 3*a(n-2) + a(n-3).")
    check(LISTED, "%C Conjecture: a(n) is never a prime.")
    check(LISTED, '%H Someone, <a href="/x">Some conjectures about generating functions</a>.')
    check(UNPROVEN, CONJECTURE)
    check(UNPROVEN, "%F Conjectured g.f.: x*(1+x)/(1-x)^3.")
    check(UNPROVEN, "%F Conjectures from _Someone_: (Start)", "%F G.f.: x*(1+x)/(1-x)^3.", "%F (End)")
    check(LISTED, "%F Conjectures from _Someone_: (Start)", "%F a(n) > n. (End)", "%F G.f.: x*(1+x)/(1-x)^3.")
    check(UNPROVEN, '%H <a href="/index/Rec#order_03">Index</a>, signature (3,-3,1) (conjectured).')


def test_confirmed():
    for note in ("%F The above formula is correct.",
                 "%C The conjectured recurrence is true, see the link. - _Someone_, May 07 2016",
                 "%C The above g.f. was an empirical observation, but I now have a proof. This justifies the b-file.",
                 "%C The above conjectures are correct. The formula may be derived from another one.",
                 "%C These conjectures are true, see the link.", "%F Conjectures verified by _Someone_, Jun 27 2018.",
                 "%F The above g.f. is correct. See another entry for the order of the recurrence.",
                 "%F Formulas confirmed using the transfer matrix method.",
                 "%C In particular, Someone's conjectures are true.",
                 "%F The conjecture is correct.", "%F The conjectures are all correct; cf. another entry.",
                 "%F a(n+4) = a(n) + 20. This confirms Someone's conjecture.",
                 "%F a(n) = 3*a(n-1) - 3*a(n-2) + a(n-3) for n >= 3. [Proved in Someone (2026)]",
                 "%F Empirical formula verified: see link.", "%F The above conjectures are all correct.",
                 '%H Someone, <a href="/x">Proofs of the conjectured recurrences</a>, 2026.'):
        check(LISTED, CONJECTURE, note)
    check(LISTED, "%F G.f.: x*(1+x)/(1-x)^3. [Conjectured (correctly) by _Someone_.]")
    for note in ("%F The above formula is wrong.", "%C The conjectured g.f. is not yet proven.",
                 "%C The g.f. appears to be x/(1-x). This matches the first 1000 terms, so is probably correct.",
                 "%F Above conjecture confirmed by later additions of b-file.",
                 "%F Empirical formula confirmed by extension of first ten columns.",
                 "%C It follows from the above conjecture that a(n) is a square.",
                 "%C The conjecture about primes is true.",
                 "%F Empirical g.f. confirmed with more terms.",
                 "%C If the conjectured g.f. in another entry is true, then a(n) = n.",
                 "%C The recurrence seems to be right. Can anyone confirm this?",
                 "%C Conjecture: a(2*n) is even. [Proved from the g.f. by _Someone_]",
                 "%C It would not be difficult to prove that the above conjectures are correct.",
                 '%H Someone, <a href="/x">Proof of a conjecture</a>, 2026.'):
        check(UNPROVEN, CONJECTURE, note)
    # it may mean the other conjecture
    check(UNPROVEN, CONJECTURE, "%C Conjecture: a(n) is never a prime.", "%C The conjecture is correct.")
    check(LISTED, "%F G.f.: x*(1+x)/(1-x)^3. - conjectured by _Someone_; this follows easily from the formula.")
    # one that denies it counts more
    check(UNPROVEN, CONJECTURE, "%F The above formula is correct.", "%F The above formula is wrong for n = 1000.")


def test_other_formulas():
    check(("formula", "", "", "", "n^2"), CONJECTURE, "%F a(n) = n^2.")
    check(("formula", "", "", "", "n^2"), CONJECTURE, "%N a(n) = n^2 with a nice name.")
    check(("formula", "", "", "", "2*binomial(n,2)+n"), CONJECTURE, "%F a(n) = A000001(n) = 2*C(n, 2) + n for all n.")
    check(("formula", "", "", "0 1 4", "n^2"), CONJECTURE, "%F a(n) = n^2 for n > 2.")
    check(("formula", "", "", "", "n^2"), CONJECTURE, "%F a(n) = n^3.", "%F a(n) = n^2. - _Someone_, Jan 01 2020")
    for line in ("%F a(n) = n^2 at least until n = 10000.", "%F a(n) = n^2 (derived from g.f.).", "%F a(n) = n^2 (from g.f.).",
                 "%F Conjecture: a(n) = n^2.", "%F a(n) = n^2 except for n = 1000.", "%F a(n) = n^2 + A000001(n).",
                 "%F a(2*n) = 4*n^2.", "%F a(n) = n^2 for n > 17."):  # too few terms to check it on
        check(UNPROVEN, CONJECTURE, line)

    # a generating function helps against a conjectured recurrence, but not against a conjectured generating function
    series = "%F G.f.: x*(1+x)/(1-x)^3."
    check(LISTED, CONJECTURE, series)
    check(UNPROVEN, "%C The g.f. seems to be rational.", series)
    check(LISTED, "%C The g.f. seems to be rational.", "%N Expansion of x(1 + x)/(1 - 3x + 3x^2 - x^3).")
    check(LISTED, "%C The g.f. seems to be rational.", "%F a(n) = 3*a(n-1) - 3*a(n-2) + a(n-3) for n > 2.")
    check(UNPROVEN, CONJECTURE, "%F E.g.f.: x*(1+x)/(1-x)^3.")
    check(UNPROVEN, CONJECTURE, "%F G.f.: x*(1+x)/(1-x)^4.")
    # x^0 may go with the first term, whatever its n is
    check(("recurrence", "proven", "3 -3 1", "1 4 9", ""), CONJECTURE, "%F G.f.: (1+x)/(1-x)^3.", terms=SQUARES[1:], offset=1)
    # the numerator is longer, so more terms have to be given
    check(("recurrence", "proven", "2", "1 1 1 9", ""), CONJECTURE, "%F G.f.: 1 + x + x^2 + 9*x^3/(1-2*x).",
          terms=[1, 1, 1] + [9 * 2 ** i for i in range(12)], coefficients=[2])


def test_evaluator():
    for formula, n, expected in (("2+3*4^2^1-n", 5, 45), ("-2^2+n", 10, 6), ("(5*F(2*n+2)+L(2*n+1)-L(n+3))/2", 3, 58),
                                 ("floor(-n/2)", 7, -4), ("-7%n", 3, 2), ("binomial(n,7)", 5, 0), ("F(-n)", 8, -21),
                                 ("L(-n)", 7, -29), ("1|10*n|n^2", 7, 70), ("2^-1*n", 6, 3)):
        assert evaluator(formula)(n) == expected, formula
    for text in ("__import__('os')", "n.real", "x", "n;n", "a"):
        try:
            evaluator(text)
            assert False, f"{text} was accepted"
        except ValueError:
            pass


def test_enough():
    known = list(range(1000))
    assert enough(995, known[:1000]) is False  # it only fits the last 5 of 1000 terms
    assert enough(239, known) and enough(500, known) and not enough(501, known)
    assert enough(49, known[:54]) and not enough(50, known[:54])


def test_terms_needed():
    assert terms_needed([1, 1], [0, 1, 1, 2, 3, 5]) == 2
    assert terms_needed([1, 1], [7, 1, 1, 2, 3, 5]) == 3
    assert terms_needed([1, 1], [0, 1, 1, 2, 3, 6]) == 6


for name, test in list(globals().items()):
    if name.startswith("test_"):
        test()
print("formula tests passed")
