"""Tests scripts/oeis_multiplicative.py: which formulas for a(p^e) it reads from an OEIS entry, and what they mean. And
that it refuses what it only understands in part, and what the entry only conjectures."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from multiplicative_by_hand import BY_HAND  # noqa: E402
from oeis_multiplicative import resolved, suggestions  # noqa: E402

NATIVE = {5, 10, 40, 203, 8683}


def read(*lines, known=None):
    """The formulas in an entry with these lines, and the problems"""
    text = "\n".join(f"{line[:2]} A399999 {line[3:]}" for line in lines)
    found, problems = suggestions(text, NATIVE, known or {})
    assert all(coefficients == "" for coefficients, _ in found)
    return [formula.replace(" ", "") for _, formula in found], problems


def check(expected, *lines, **options):
    found, problems = read(*lines, **options)
    assert expected in found, (lines, found, problems)


def refused(*lines, **options):
    found, _ = read(*lines, **options)
    assert not found, (lines, found)


def test_plain():
    check("p^(e-1)*(p+1)", "%F Multiplicative with a(p^e) = p^(e-1)*(p+1).")
    check("(p+1)*p^(e-1)", "%F Multiplicative with a(p^e) = (p+1)*p^(e-1). - _Someone_, Jan 01 2020")
    check("(p+1)^e", "%F Completely multiplicative with a(p) = p+1.")
    check("1ifp=2;pifp%8in{1,3};-p", "%F Multiplicative with a(2^e) = 1, a(p^e) = p if p == 1 or 3 (mod 8), -p otherwise.")
    check("1ife=1;p^eife>1", "%F Multiplicative with a(p^e) = p^e, e > 1 and a(p) = 1.")
    refused("%F a(n) = n + 1.")
    refused("%N Number of things.")


def test_doubt():
    refused("%F Conjecture: multiplicative with a(p^e) = p^e.")
    refused("%F Apparently multiplicative with a(p^e) = p^e.")
    refused("%F Empirical: a(n) is multiplicative with a(p^e) = p^e.")


def test_only_in_part():
    refused("%F Multiplicative with a(p^e) = p^e if p is a nice prime, a(p^e) = 1 otherwise.")
    refused("%F Multiplicative with a(p^e) = f(e), where f is the function of someone.")
    refused("%F Multiplicative with a(p^e) = A123456(e).")


def test_others():
    check("A000005(e)", "%F Multiplicative with a(p^e) = A000005(e).")
    found, _ = read("%F Multiplicative with a(p^e) = A123456(e).", known={123456: "p^e"})
    assert found == ["at(e,p^e)"], found
    assert resolved("A000005(e)+A123456(p^e)", NATIVE, {123456: "e+1"}) == "A000005(e)+at(p^e,e+1)"
    assert resolved("A123456(A123457(p))", NATIVE, {123456: "e+1", 123457: "p"}) == "at(at(p,p),e+1)"


def test_series_and_transforms():
    keyword = "%K nonn,mult"
    check("coeff((1-x^2)/((1-x)*(1-p*x)))", "%F Dirichlet g.f.: zeta(s)*zeta(s-1)/zeta(2*s).", keyword)
    check("numerator(coeff(sum(k,0,e,A000010(p^k)*x^k)^(1/2)))",
          "%N Numerators of the rational valued sequence whose Dirichlet convolution with itself yields A000010.", keyword)
    check("sum(k,0,e,(-1if(p^k)%4=3;1if(p^k)%4=1;0))",
          "%F Moebius transform is period 4 sequence [ 1, 0, -1, 0, ...].", keyword)
    refused("%F Moebius transform is period 8 sequence [ 1, 0, -1, 0, ...].", keyword)
    refused("%F Moebius transform is period 4 sequence [ 1, 0, -1, 0, ...].")  # it doesn't say that it's multiplicative


def test_by_hand():
    assert all(len(row) in (2, 3) and all(row) for row in BY_HAND.values())
    assert suggestions("%N A051712 Something.", NATIVE, {}) == \
        ([("1 -1", "(2^(e-3) if e>2; 1) if p=2; 3^(e-1) if p=3; p^e")], [])


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("all tests passed")
