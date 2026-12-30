"""Tests how generating functions get from OEIS entries into the tables: oeis_series.py reads them, fit_series checks
them, and power_series.py writes the rows.

usage: python test_power_series.py path/to/fit_series path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from fractions import Fraction
from itertools import accumulate
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import power_series  # noqa: E402
from lattices import theta_series  # noqa: E402
from oeis_series import functions_of_numbers, suggestions  # noqa: E402
from power_series import as_series, fit, from_recurrence, put_in, rows_for  # noqa: E402
from recurrences import COLUMNS, csv_line, write_better, write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
power_series.longer_list = lambda *_: None

CATALAN = [comb(2 * n, n) // (n + 1) for n in range(20)]
ONES = [1] * 20


def entry(*lines):
    return "\n".join(f"{line[:2]} A999999 {line[3:]}" for line in lines)


def found(*lines, terms=ONES, offset=0):
    return suggestions(entry(*lines), terms, offset)


def first(name, **options):
    return next(iter(found(f"%N {name}", **options)), None)


# ---- reading ----

def test_expressions():
    for name, expected in {
        "Expansion of 1/(1-x-x^2).": "0 1 0 1/(1-x-x^2)",
        "Expansion of 1/((1-2x)(1-x)) in powers of x.": "0 1 0 1/((1-2*x)*(1-x))",
        "G.f.: (1-sqrt(1-4*x))/(2*x).": "0 1 0 (1-sqrt(1-4*x))/(2*x)",
        "G.f.: x - (x - x^2)": "0 1 0 x-(x-x^2)",
        "G.f.: 1/(x/(1-x))": "0 1 0 1/(x/(1-x))",
        "G.f.: (-x)^2/(1-x^2)^-3": "0 1 0 (-x)^2/(1-x^2)^(-3)",
        "G.f. A(x) = 1/(1-x)^(1/3) = 1 + x/3 + ...": "0 1 0 1/(1-x)^(1/3)",
        "Expansion of e.g.f. exp(x)*sec(x).": "1 1 0 exp(x)*1/cos(x)",
        "E.g.f. exp(x*tan(x)) (even powers only).": "1 1 0 exp(x*tan(x))",
        "sinh(arcsin(tan(x)))=x+4/3!*x^3+76/5!*x^5...": "1 1 0 sinh(arcsin(tan(x)))",
        "E.g.f.: -LambertW(-x).": "1 1 0 -lambertw(-x)",
        "L.g.f.: log(1/(1-x)).": "0 1 0 x*derivative(log(1/(1-x)))",
        "E.g.f.: 1 + Integral exp(x)*cos(x) + x dx.": "1 1 0 1+integral(exp(x)*cos(x)+x)",
        "Expansion of (1/x) * Series_Reversion( x*(1-x) ).": "0 1 1 reverse(x*(1-x))",
        "Expansion of e.g.f. (1/x) * Series_Reversion( x*exp(-x) ).": "1 1 0 reverse(x*exp(-x))/x",
        "a(n) = [x^n] 1/(1-3*x).": "0 1 0 1/(1-3*x)",
        "a(n) = n! * [x^n] exp(3*x).": "1 1 0 exp(3*x)",
        "Expansion of Product_{k>=1} (1 + x^k)^k.": "0 1 0 product(n=1,(1+x^n)^n)",
        "G.f.: Sum_{n>=0} x^n * Product_{k=1..n} (1 + k*x).": "0 1 0 sum(n=0,x^n*product(k=1,n,1+k*x))",
        "G.f.: Sum_{k>0} sigma(k)*x^k/k!.": "0 1 0 sum(n=1,A000203(n)*x^n/n!)",
        "G.f.: Sum_{n=-oo..+oo} x^(n^2).": "0 1 0 sum(n=0,x^(n^2))+sum(n=1,x^(n^2))",
        "Expansion of Product (1-m*q^m)^-2; m=1..infinity.": "0 1 0 product(n=1,(1-n*x^n)^(-2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_other_notation():
    for name, expected in {
        "Expansion of e.g.f. sin 3x + cos x.": "1 1 0 sin(3*x)+cos(x)",
        "Arctanh(tan(x)*x)=2/2!*x^2+...": "1 1 0 arctanh(tan(x)*x)",
        "Expansion of (q;q)_inf / (q^2;q^2)_inf^3.": "0 1 0 product(n=0,1-x*x^n)/product(n=0,1-x^2*(x^2)^n)^3",
        "G.f.: Sum_{n>=0} q^(n^2)/((1-q)*(1-q^3)...(1-q^(2n+1))).":
            "0 1 0 sum(n=0,x^(n^2)/product(k=0,n,1-x^(2*k+1)))",
        "G.f.: Sum_{i>=1, j>=1} x^(i*j).": "0 1 0 sum(n=1,sum(k=1,x^(n*k)))",
        "G.f.: Sum_{n>=1} Sum_{d|n} d*x^n/n.": "0 1 0 sum(n=1,sum(d|n,d*x^n/n))",
        "G.f.: Product_{p prime} 1/(1 - x^p).": "0 1 0 product(n=1,1/(1-x^A000040(n)))",
        "G.f.: sum(n>=0, x^n/prod(k=1, n, 1-k*x)).": "0 1 0 sum(n=0,x^n/product(k=1,n,1-k*x))",
        "Expansion of sum ( x^n / product( 1-x^k, k=1..4*n), n=0..inf ).":
            "0 1 0 sum(n=0,x^n/product(k=1,4*n,1-x^k))",
        "G.f.: Sum_{n>=0} (2*n-1)!!*x^n.": "0 1 0 sum(n=0,(2*n-1+1)!/(2^n*n!)*x^n)",
        "G.f.: 2F1(1/3, 1; 1/2; x).": "0 1 0 sum(n=0,product(k=0,n-1,1/3+k)/product(k=0,n-1,1/2+k)*x^n)",
        "G.f.: hypergeom([1/3], [1/2], x).": "0 1 0 sum(n=0,product(k=0,n-1,1/3+k)/(n!*product(k=0,n-1,1/2+k))*x^n)",
        "E.g.f.: BesselI(0, 2*x).": "1 1 0 sum(n=0,1/(n!*n!)*(2^2*x^2/4)^n)",
        "G.f.: 1/AGM(1, 1-16*x).": "0 1 0 1/(1/sum(n=0,binomial(2*n,n)^2*((1-(1-16*x)^2)/16)^n))",
        "E.g.f.: cosec(2*x) - cot(x)/2.": "1 1 0 (x/sin(2*x)-x/tan(x)/2)/x",
        "E.g.f.: cosh(sqrt(2)*x).": "1 1 0 cosh(sqrt(2)*x)",
        # negative powers of x are taken out of the sum
        "G.f.: Sum_{n=-oo..+oo} x^n*(1 - x^n)^n.": "0 1 0 sum(n=0,x^n*(1-x^n)^n)+sum(n=1,x^(n^2-n)*(x^n-1)^(-n))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_dots():
    for name, expected in {
        "Expansion of 1/((1-x)^2*(1-x^2)*(1-x^3)*...*(1-x^9)).": "0 1 0 1/((1-x)^2*product(k=0,7,1-x^(2+k)))",
        "G.f.: 1/((1-x)*(1-x^3)*(1-x^5)*(1-x^7)*...).": "0 1 0 1/product(n=0,1-x^(1+2*n))",
        "G.f. A(x) satisfies: A(x) = x*exp(A(x) + A(x^2)/2 + A(x^3)/3 + ...).":
            "0 1 0 solve(A=x*exp(sum(n=0,A(x^(1+n))/(1+n))),0)",
        "a(n) = coefficient of x^n in Product_{k=0..n} (1 + 2x + 3x^2 +...+ (k+1)*x^k).":
            "0 1 0 product(k=0,N,sum(n=0,k,(n+1)*x^n))",
    }.items():
        assert first(name, terms=[0, 1, 1]) == expected, (name, first(name, terms=[0, 1, 1]), expected)
    for name in ("G.f.: 1 + x + 2*x^2 + 5*x^3 + 14*x^4 + ...", "G.f.: 1/((1-x)*(1-x^2)*(1-x^4)*(1-x^7)*...).",
                 "G.f.: x + x^2 + ...", "Expansion of (1-x)*(1-x^2)*(1-x^3)*...*(1+x^9)."):
        assert found(f"%N {name}") == [], (name, found(f"%N {name}"))


def test_other_ways_to_write():
    for name, expected in {
        "G.f. is the polynomial (1-x^3) * (1-x^6) / (1-x)^2.": "0 1 0 (1-x^3)*(1-x^6)/(1-x)^2",
        "G.f.: theta_3(q)*theta_4(q).": "0 1 0 theta(x,x)*theta(-x,-x)",  # and not "the" and "ta_3(q)"
        "Expansion of e.g.f. = cosh(tan(x).exp(x)).": "1 1 0 cosh(tan(x)*exp(x))",
        "E.g.f. (even powers only) cos(x)^(cos(x)-1).": "1 1 0 cos(x)^(cos(x)-1)",
        "E.g.f. 1 - cos(3*x)^(1/3). (even powers only).": "1 1 0 1-cos(3*x)^(1/3)",
        "Denominators of the coefficients in exp(x/(1-x)) power series.": "0 1 0 denominator(exp(x/(1-x)))",
        "Numerators of terms in series expansion of tan(sin(x)).": "0 1 0 numerator(tan(sin(x)))",
        "Denominators of numbers with g.f. exp(1-(1-x)^(1/2)).": "0 1 0 denominator(exp(1-(1-x)^(1/2)))",
        "E.g.f. A(x) satisfies A'(x) = 1 + A(log(1+x)).": "1 1 0 solve(A=1+integral(1+A(log(1+x))),1)",
        "G.f.: A(x) satisfies: A(x) = 1 + x*A(x)^2.": "0 1 0 solve(A=1+x*A^2,1)",
        "G.f.: exp(Sum_{n>=1} sigma_n(2*n)*x^n/n).": "0 1 0 exp(sum(n=1,sum(d|2*n,d^n)*x^n/n))",
        "Expansion of Product_{k>=1} (1 + x^k)^(mod(k,3)).": "0 1 0 product(n=1,(1+x^n)^(n%3))",
        "Expansion of e.g.f. arccosh(exp(x^2)).": "1 1 0 2*arcsinh(sqrt((exp(x^2)-1)/2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    # Is k*x a part of the product? fit_series finds out which one is meant.
    assert "0 1 0 sum(n=0,x^n*product(k=1,n,n+1-k+k*x))" in found(
        "%N G.f.: Sum_{n>=0} x^n * Product_{k=1..n} (n+1-k) + k*x.")


def test_remainders():
    for name, expected in {
        "A binary m-sequence: expansion of reciprocal of x^4+x+1.": "0 1 0 mod(x^3/(x^4+x+1),2)",
        "A binary m-sequence: expansion of reciprocal of x^12+x^3 + 1 (mod 2, shifted by 11 initial 0's).":
            "0 1 0 mod(x^11/(x^12+x^3+1),2)",
        "Expansion of 1/(1-3*x+x^2) mod 5.": "0 1 0 mod(1/(1-3*x+x^2),5)",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_dirichlet_products():
    for name, expected in {
        "Dirichlet g.f.: Product_{k>=2} 1 / (1 - k^(-s))^3.": "0 1 0 dirichlet(n=2,1/(1-x)^3)",
        "Dirichlet g.f.: Product_{k>=2} (1 + k^(1-s)).": "0 1 0 dirichlet(n=2,1+n*x)",
        "Dirichlet g.f.: Product_{k>=2} (1 - 1/k^s)^k.": "0 1 0 dirichlet(n=2,(1-x)^n)",
        "Dirichlet g.f.: Product_{k>=2} (1 + mu(k) * k^(-s)).": "0 1 0 dirichlet(n=2,1+A008683(n)*x)",
    }.items():
        assert first(name, offset=1) == expected, (name, first(name, offset=1), expected)
    for name in ("Dirichlet g.f.: zeta(s)/(1-2^(-s)).", "Dirichlet g.f.: Product_{k>=1} (1 + k^(-s)).",
                 "Dirichlet g.f.: Product_{k>=2} (1 + s*k^(-s)).", "Dirichlet g.f.: Product_{p prime} (1 + p^(-s))."):
        assert found(f"%N {name}", offset=1) == [], (name, found(f"%N {name}", offset=1))


def test_other_series():
    """Series that an entry only names by the number of their sequence"""
    for name, expected in {
        "G.f.: 1/(1 - x*B(x^2)), where B(x) is the g.f. of A000041.": "0 1 0 1/(1-x*compose(A000041,x^2))",
        "G.f.: exp(E(x)) where E(x) is the e.g.f. of A000041.": "0 1 0 exp(sum(n=0,A000041(n)*x^n/n!))",
        "G.f.: 1 + x*(g.f. of A000041)^2.": "0 1 0 1+x*A000041^2",
        "Expansion of sqrt(T) in powers of q, where T = A000041.": "0 1 0 sqrt(A000041)",
        "G.f. A(x) satisfies A(x) = (1+x)^2 * B(x*A(x)), where B(x) is the g.f. of A001764.":
            "0 1 0 solve(A=(1+x)^2*compose(solve(A=1+x*A^3,1),x*A),1)",
        "Euler transform of A000041.": "0 1 0 euler(A000041)",
        "Inverse Euler transform of the partition numbers A000041.":
            "0 1 0 sum(n=1,A008683(n)/n*log(compose(A000041,x^n)))",
        "Inverse Euler transform of n^n.": "0 1 0 sum(n=1,A008683(n)/n*log(compose(1+sum(n=1,n^n*x^n),x^n)))",
        "Inverse Euler transform of odd primes.":
            "0 1 0 sum(n=1,A008683(n)/n*log(compose(1+sum(n=1,A000040(n+1)*x^n),x^n)))",
        "Inverse Euler transform of Bell numbers.": "0 1 0 sum(n=1,A008683(n)/n*log(compose(A000110,x^n)))",
        "Convolution of A000041 and A000009.": "0 1 0 A000041*A000009",
        "Convolution inverse of A000041.": "0 1 0 1/A000041",
        "Series reversion of x*exp(x).": "0 1 0 reverse(x*exp(x))",
        "Euler transform of period 3 sequence [ 1, 0, -2, ...].": "0 1 0 euler((1*x^1-2*x^3)/(1-x^3))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    assert "0 1 0 euler(x*A000041)" in found("%N Euler transform of A000041.")
    for name in ("Euler transform of A000041 and A000009.", "Euler transform of 3*A000041(n)+1."):
        assert found(f"%N {name}") == [], (name, found(f"%N {name}"))


def test_coefficients():
    """Another series for each term, and parts of fractions"""
    for name, expected in {
        "a(n) = [x^n] Product_{k=1..n} 1/(1 - k*x).": "0 1 0 product(k=1,N,1/(1-k*x))",
        "a(n) = n! * [x^n] exp(n^2*x)*tan(x).": "1 1 0 exp(N^2*x)*tan(x)",
        "a(n) = (n+1) * [x^(2*n)] (1+x)^(n^2).": "0 2 0 (N+1)*(1+x)^(N^2)",
        "Coefficient of x^(2n+1) in expansion of 1/(1-n*x-x^2).": "0 2 1 1/(1-N*x-x^2)",
        "a(n) = coefficient of x^n/n! in 1/(1-n*x).": "1 1 0 1/(1-N*x)",
        "Constant term in the expansion of (x + 1 + 1/x)^n * (1+x).":
            "0 1 0 x*derivative(reverse(x/(x*(x+1)+1)))/reverse(x/(x*(x+1)+1))"
            "*compose(1+x,reverse(x/(x*(x+1)+1)))",
        "a(n) = [x^n] Sum_{k>=0} x^k/(1-n*x).": "0 1 0 sum(n=0,x^n/(1-N*x))",
        "Numerators of coefficients in expansion of x/sin(x).": "0 1 0 numerator(x/sin(x))",
        "Denominator of [x^(2n)] in the Taylor expansion of cos(x)^2.": "0 2 0 denominator(cos(x)^2)",
        "Denominators of coefficients in Taylor series expansion of 1/(1-x/2).": "0 1 0 denominator(1/(1-x/2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    # f(x)^n g(x) needs only one series, by Lagrange's formula
    for name, f, g in (("a(n) = n! * [x^n] exp(n*x - exp(x) + 1).", "exp(x)", "exp(-exp(x)+1)"),
                       ("a(n) = [x^n] Product_{k>=1} (1+x^k)/(1-x^k)^n.", "product(n=1,1/(1-x^n))",
                        "product(n=1,1+x^n)"),
                       ("a(n) = [x^n] (1+x)^(2*n+1)/(1-x)^n.", "((1+x)^2/(1-x))", "1+x")):
        w = f"reverse(x/{f})"
        assert first(name)[6:] == f"x*derivative({w})/{w}*compose({g},{w})", (name, first(name))
    assert first("a(n) = [x^n] (1+x+x^2)^(n+1).") == "0 1 0 derivative(reverse(x/(1+x+x^2)))"
    # these say something about an unknown series, not what a(n) is
    for name in ("G.f. A(x) satisfies: [x^n] (1+x)^(n^4) / A(x) < 5 for n > 0.", "Numerators of primes."):
        assert found(f"%N {name}") == [], (name, found(f"%N {name}"))


def test_conditions():
    """[x^n] of something with A(x) in it is known for every n, which gives A one coefficient after the other"""
    for name, expected in {
        "G.f. A(x) satisfies: [x^n] A(x)^((n+1)^2) = 0 for n>1 with a(0)=a(1)=1.": "0 1 0 zero(A^((N+1)^2),2*x+1)",
        "G.f. satisfies: [x^n] A(x)^(n+1) = (n+1)^n for n>=0.": "0 1 0 zero(A^(N+1)-(N+1)^N*x^N,1)",
        "G.f. A(x) satisfies: 0 = [x^n] (1+x)^(n^2) / A(x) for n > 0.": "0 1 0 zero((1+x)^(N^2)/A,1)",
        "E.g.f. A(x) satisfies: [x^n] exp(n^2*x)/A(x) = 0 for n > 1.": "1 1 0 zero(exp(N^2*x)/A,2*x+1)",
    }.items():
        assert first(name, terms=[1, 2, 14]) == expected, (name, first(name, terms=[1, 2, 14]), expected)
    assert found("%F [x^n] A(x)^(n+1) = [x^n] (1 + x*A(x)^2)^(n+1) for n >= 0.", terms=[1, 1, 2])[0] == (
        "0 1 0 zero(A^(N+1)-(1+x*A^2)^(N+1),1)")


def test_modular_forms():
    for name, expected in {
        "Expansion of eta(q)^2 / eta(q^2) in powers of q.": "0 1 0 eta(x)^2/eta(x^2)",
        "Expansion of q^(-1/3) * eta(q)^8 in powers of q.": "0 1 0 eta(x)^8",
        "Expansion of eta(q^4)^24 in powers of q.": "0 1 0 x^4*eta(x^4)^24",
        "Expansion of (eta(q)/eta(q^25))^1 in powers of q.": "0 1 1 eta(x)/eta(x^25)",
        "Expansion of theta_3(q)*theta_2(q^2)/q^(1/2).": "0 1 0 theta(x,x)*2*theta((x^2)^2,(x^2)^6)",
        "Expansion of Jacobi theta function theta_4(q^5).": "0 1 0 theta(-(x^5),-(x^5))",
        "Expansion of e.g.f. theta_3^(-3/2).": "1 1 0 theta(x,x)^(-3/2)",
        # theta_2(q) starts with 2q^(1/4), so this is written with q^4 for q
        "Expansion of theta_3(z)*theta_3(13z)+theta_2(z)*theta_2(13z).":
            "0 1 0 theta(x^4,x^4)*theta(x^52,x^52)+x^14*2*theta((x^4)^2,(x^4)^6)*2*theta((x^52)^2,(x^52)^6)",
        "Expansion of phi(-x) * psi(x^2) in powers of x where phi(), psi() are Ramanujan theta functions.":
            "0 1 0 theta(-x,-x)*theta(x^2,(x^2)^3)",
        "Expansion of f(x, x^3) in powers of x where f(,) is Ramanujan's general theta function.": "0 1 0 theta(x,x^3)",
        "Expansion of E_4.": "0 1 0 1+240*sum(n=1,n^3*x^n/(1-x^n))",
        "Expansion of (E4(q) - E4(q^2))/240, where E4 is an Eisenstein series.":
            "0 1 0 (1+240*sum(n=1,n^3*x^n/(1-x^n))-(1+240*sum(n=1,n^3*(x^2)^n/(1-(x^2)^n))))/240",
        "Coefficients in expansion of q*E'_2 where E_2 is the Eisenstein Series.":
            "0 1 0 x*derivative(1-24*sum(n=1,n*x^n/(1-x^n)))",
        "Expansion of E_2*Delta^2 where Delta is the generating function of Ramanujan's tau function (A000594).":
            "0 1 0 x^2*(1-24*sum(n=1,n*x^n/(1-x^n)))*(eta(x)^24)^2",
        "Expansion of 1/j where j is the elliptic modular invariant (A000521).":
            "0 1 0 x*1/((1+240*sum(n=1,n^3*x^n/(1-x^n)))^3/eta(x)^24)",
        "Coefficients of series whose 12th power is E_2.": "0 1 0 (1-24*sum(n=1,n*x^n/(1-x^n)))^(1/12)",
        "G.f.: cube root of theta series of D_4 lattice (cf. A004011).":
            "0 1 0 ((theta(x,x)^4+theta(-x,-x)^4)/2)^(1/3)",
        # E_2 has no k in it, so it isn't a part of the product, but 1/2 is
        "Expansion of Product_{k>=1} (1 - x^k)^2 * E_2(x).":
            "0 1 0 product(n=1,(1-x^n)^2)*(1-24*sum(n=1,n*x^n/(1-x^n)))",
        "Expansion of Product_{k>=1} (1 + exp(x^k))/2.": "0 1 0 product(n=1,(1+exp(x^n))/2)",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    # These start with x^-1, so a(n) is the coefficient of x^(n+1) of x times the series.
    for name, expected in {
        "Expansion of 1/F + 1 + 3*F where F = eta(q^3) * eta(q^33) / (eta(q) * eta(q^11)) in powers of q.":
            "0 1 1 1/(eta(x^3)*eta(x^33)/(eta(x)*eta(x^11)))+x+x^2*3*eta(x^3)*eta(x^33)/(eta(x)*eta(x^11))",
        "Expansion of 1/Sum_{k>=1} x^k.": "0 1 1 x*1/sum(n=1,x^n)",
    }.items():
        assert expected in found(f"%N {name}", offset=-1), (name, found(f"%N {name}", offset=-1))


def test_equations():
    for name, expected in {
        "G.f. satisfies A(x) = 1 + x*A(x)^2.": "0 1 0 solve(A=1+x*A^2,1)",
        "E.g.f. satisfies A(x) = exp(x*A(x)).": "1 1 0 solve(A=exp(x*A),1)",
        "G.f. A(x) satisfies: 1 + x = A(x)/(1 + x*A(x)).": "0 1 0 solve(1+x=A/(1+x*A),1)",
        "G.f. A(x) satisfies A(x) = 1 + x*A(x^2)*A(-x).": "0 1 0 solve(A=1+x*A(x^2)*A(-x),1)",
        "E.g.f. satisfies: A'(x) = 1 + A(x)^2 with A(0) = 0.": "1 1 0 solve(A=0+integral(1+A^2),0)",
        "G.f. A(x) satisfies A(x) = 1 + x*A'(x).": "0 1 0 solve(A=1+x*derivative(A),1)",
        "G.f.: G(x)^2 where G(x) = 1 + x*G(x)^3.": "0 1 0 solve(A=1+x*A^3,1)^2",
        "G.f.: exp(x*B(x)), where B(x) is the g.f. of A001764.": "0 1 0 exp(x*solve(A=1+x*A^3,1))",
        "Expansion of 1/(1 - x*C(x^2)), where C = (1-(1-4*x)^(1/2))/(2*x).":
            "0 1 0 1/(1-x*(1-(1-4*x^2)^(1/2))/(2*x^2))",
        "a(n) = [x^n] (1+x+x^2)^n.": "0 1 0 x*derivative(reverse(x/(1+x+x^2)))/reverse(x/(1+x+x^2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    # with A(A(x)), the coefficient of x can have two values, so there is one suggestion with the known one
    assert "0 1 0 solve(A(A)=x+x^2,x)" in found("%N G.f. A(x) satisfies A(A(x)) = x + x^2.", terms=[1, 1, 0], offset=1)


def test_partition_notation():
    for name, expected in {
        "Expansion of Sum_{p prime, i>=1} x^(p^i)/(1 - x^(p^i)) / Product_{k>=1} (1 - x^k).":
            "0 1 0 sum(n=1,sum(k=1,x^(A000040(n)^k)/(1-x^(A000040(n)^k))))*1/product(n=1,1-x^n)",
        "G.f.: Product_{n in A007916} (1 + x^n).": "0 1 0 product(n=1,1+x^A007916(n))",
        "G.f.: 1 + Sum_{i,k>0} x^{i*k}/(1-x^i).": "0 1 0 1+sum(n=1,sum(k=1,x^(k*n)/(1-x^k)))",
        "O.g.f.: x^8 * product {k >= 1} 1/(1 - x^k).": "0 1 0 x^8*product(n=1,1/(1-x^n))",
        # names that the line explains
        "G.f.: f_9(x)/f_1(x)^2 where f_k(x) = Product_{m>=1} (1 - x^(m*k)).":
            "0 1 0 product(n=1,1-x^(9*n))/product(n=1,1-x^n)^2",
        "We write (a;q)_M as Q(a,q,M). G.f.: Q(-q,q,oo)/Q(q,q,oo)^2.":
            "0 1 0 product(n=0,1-(-x)*x^n)/product(n=0,1-x*x^n)^2",
        "G.f.: 1/(1 - Sum_{k>=1} x^p(k)), where p(k) is the number of partitions of k (A000041).":
            "0 1 0 1/(1-sum(n=1,x^A000041(n)))",
        "G.f.: Product_{j>=1} (1+x^p(j)), where p(j) is the j-th prime.": "0 1 0 product(n=1,1+x^A000040(n))",
        "G.f.: Sum_{n>=1} p(n-1)*x^n, where p(k) = A000041(k).": "0 1 0 sum(n=1,A000041(n-1)*x^n)",
        "G.f.: product(1 + x^F(j), j=4..infinity).": "0 1 0 product(n=4,1+x^F(n))",
        # coefficients that aren't at step*n + shift
        "a(n) = [x^(n^2)] 1/(1-x).": "0 1 0 at(N^2,1/(1-x))",
        "a(n) = [x^(5^n)] Product_{j=1..n} 1/(1-x^j).": "0 1 0 at(5^N,product(k=1,N,1/(1-x^k)))",
        "a(n) = (n^2)! * [x^(n^2)] exp(x).": "1 1 0 at(N^2,exp(x))",
        "a(n) = [x^A000204(n)] 1/(1-x).": "0 1 0 at(A000204(N),1/(1-x))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_functions_of_numbers():
    for line, expected in {
        "a(n) = p(n), where p(n) = A000041(n) and q(k) is the k-th prime.": {"p": "A000041", "q": "A000040"},
        "a(n) = c(n), where [ ] is the Iverson bracket and c is the prime characteristic (A010051).": {"c": "A010051"},
        "a(n) = A000005(n), where n is even.": {},
        "a(n) = p(n), where p(n) is A000041(n) or A000009(n).": {},  # two of them, so it isn't clear
        "G.f.: G(x), where G(x) = g.f. for A000009.": {},
        "a(n) = p(n), where p(n) is the n-th prime power.": {},
    }.items():
        assert functions_of_numbers(line) == expected, (line, functions_of_numbers(line))


def test_refused():
    """What it can't read has to give nothing, and not a part of it."""
    for name in ("Primes.", "Decimal expansion of Pi.", "G.f.: 1/(1-x) + frobnicate(x).", "G.f.: exp(Pi*x).",
                 "G.f.: 1 + x + 2*x^2 + 5*x^3 + ...", "G.f.: __import__('os').system('ls')", "G.f.: x!!",
                 "G.f.: Sum_{e|n} x^e, for n = 3.",
                 "Dirichlet g.f.: zeta(s)/(1-2^(-s)).", "G.f.: Sum_{d|n} x^d.", "G.f.: (1-x", "G.f.: 1.5*x/(1-x).",
                 "a(n) = [x^(n^2+k)] 1/(1-x).",
                 # this would put A into the equation for B, where it means something else
                 "G.f. A(x) satisfies A(x) = 1 + x*B(x), where B(x) = 1 + x*A(x)*B(x)^2."):
        assert found(f"%N {name}") == [], (name, found(f"%N {name}"))


def test_only_facts():
    good = "%F G.f.: 1/(1-x)."
    assert found("%N Ones.", good) == ["0 1 0 1/(1-x)"]
    assert found("%N Ones.", "%F Conjecture: g.f.: 1/(1-x).") == []
    assert found("%N Ones.", "%F Empirical g.f.: 1/(1-x).") == []
    assert found("%N Ones.", "%F Conjectures from _Someone_: (Start)", good, "%F (End)") == []
    assert found("%N Ones.", "%C G.f.: 1/(1-x).", "%p G.f.: 1/(1-x).") == []  # comments and programs aren't formulas
    assert found("%N Ones.", good, good) == ["0 1 0 1/(1-x)"]


# ---- checking ----

def answers(*questions):
    return fit(sys.argv[1], questions)


def test_fit():
    tangent = [1, 1, 0, 2, 0, 16, 0, 272, 0, 7936, 0, 353792, 0, 22368256, 0, 1903757312]
    good = ["0 1 0 1/(1-x)", "0 1 0 nonsense", "0 1 0 solve(A=1+x*A^2,1)"]
    wrong = CATALAN[:-1] + [CATALAN[-1] + 1]
    results = answers(
        (999999, 0, CATALAN, good),
        (999998, 0, wrong, good),
        (999997, 0, tangent, ["0 1 0 1+tan(x)"]),       # it is exponential, which the entry didn't say
        (999996, 1, tangent[1::2], ["1 1 0 tan(x)"]),    # only the odd powers
        (999995, 1, CATALAN[1:], ["0 1 0 solve(A=1+x*A^2,1)"]),
        (999994, 0, [1, 2, 3], ["0 1 0 1/(1-x)^2"]),
        (999993, 0, [1, 2, 3, 4, 5, 6, 7, 8], ["0 1 0 1+2*x+3*x^2+4*x^3+5*x^4+6*x^5+7*x^6+8*x^7"]),
        (999992, 0, ONES, ["0 1 0 sum(n=0,1/(1-x))"]),
        (45, 0, [0, 1, 1, 2, 3, 5, 8, 13, 21, 34], ["0 1 0 x/(1-x-x^2)"]),
    )
    assert results[0][:2] == ["fits", "2"] and results[0][2].startswith("0 1 0 "), results[0]
    assert int(results[0][2].split()[3]) >= 100
    assert results[1][0] == "none" and "fits" not in results[1], results[1]
    assert results[1][1:] == ["doesn't give the terms", "cannot read the formula nonsense", "doesn't give the terms"]
    assert results[2][2].startswith("1 1 0 "), results[2]
    assert results[3][2].startswith("1 2 -1 "), results[3]
    assert results[4][2].startswith("0 1 0 "), results[4]
    assert [row[1] for row in results[5:]] == [
        "too few terms to compare with", "is only a list of the terms", "the sum doesn't end", "built in already"]
    # The coefficients 1, 2, 3, ... and 0, 2, 4, ... both give these terms, but not the same ones after that.
    assert answers((999999, 0, [0] * 8 + [1], ["0 1 0 x^9+x^16+x^18"])) == [["none", "fits in several ways"]]


def test_fit_new_functions():
    register = [1]
    for n in range(1, 40):
        register.append((register[n - 1] + (register[n - 4] if n > 3 else 0)) % 2)
    ways = [0, 1] + [0] * 38  # to write n as a product of numbers above 1, in any order
    for k in range(2, 40):
        for n in range(k, 40, k):
            ways[n] += ways[n // k]
    results = answers((999999, 0, register, ["0 1 0 mod(1/(1-x+x^4),2)"]),
                      (999998, 1, ways[1:], ["0 1 0 dirichlet(n=2,1/(1-x))"]),
                      (999997, 1, ways[1:-1] + [7], ["0 1 0 dirichlet(n=2,1/(1-x))"]))
    assert [row[0] for row in results] == ["fits", "fits", "none"], results


def test_fit_other_kinds():
    """Another series for each term, and the parts of fractions"""
    middle = [comb(2 * n, n) for n in range(15)]
    harmonic = [sum(Fraction(1, k) for k in range(1, n + 1)) for n in range(1, 30)]
    results = answers(
        (999999, 0, middle, ["0 1 0 (1+x)^N", "0 1 0 (1+x)^(2*N)"]),
        (999998, 1, middle[1:], ["0 1 0 (1+x)^(2*N)"]),
        (999997, 0, [n ** n for n in range(12)], ["0 1 0 exp(N*x)"]),  # with n!, which the entry didn't say
        (999996, 0, middle[:-1] + [1], ["0 1 0 (1+x)^(2*N)"]),
        (999995, 0, [comb(4 * n, 2 * n + 1) for n in range(12)], ["0 2 1 (1+x)^(4*N)"]),
        (999994, 1, [h.numerator for h in harmonic], ["0 1 0 numerator(-log(1-x)/(1-x))"]),
        (999993, 1, [h.denominator for h in harmonic], ["0 1 0 denominator(-log(1-x)/(1-x))"]),
        (999992, 0, [2 * n + 1 for n in range(20)], ["0 1 0 denominator(arctan(x))"]),  # only the odd powers
        (999991, 0, [2 ** n for n in range(12)], ["0 1 0 cosh(sqrt(2)*x)"]),
    )
    rows = [" ".join(row[2].split()[:3]) if row[0] == "fits" else row[1] for row in results]
    assert rows == ["0 1 0", "0 1 0", "1 1 0", "doesn't give the terms", "0 2 1", "0 1 0", "0 1 0", "0 2 1",
                    "1 2 0"], rows
    assert results[0][1] == "1"


def test_fit_at_positions():
    """Coefficients of x^(n^2) and others that aren't at step*n + shift"""
    def count(total, largest):  # partitions of the total into parts up to the largest
        ways = [1] + [0] * total
        for part in range(1, largest + 1):
            for n in range(part, total + 1):
                ways[n] += ways[n - part]
        return ways[total]

    parts = [count(n * n, n) for n in range(1, 12)]
    question = ["0 1 0 at(N^2,product(k=1,N,1/(1-x^k)))"]
    results = answers(
        (999999, 1, parts, question),
        (999998, 1, parts[:-1] + [parts[-1] + 1], question),
        (999997, 0, [comb(2 ** n + 2, 2) for n in range(10)], ["0 1 0 at(2^N,1/(1-x)^3)"]),
        (999996, 0, [(n * n + 1) * factorial(n * n) for n in range(8)], ["1 1 0 at(N^2,1/(1-x)^2)"]),
        (999995, 0, [1] * 9, ["0 1 0 at(N-3,1/(1-x))"]),
    )
    assert [row[0] for row in results] == ["fits", "none", "fits", "fits", "none"], results
    assert results[1][1] == "gives only the first terms", results[1]
    assert results[0][3] == "at(N^2,product(k=1,N,1/(1-x^k)))" and int(results[0][2].split()[3]) >= 11, results[0]


def test_very_high_powers():
    """x^(k^n) with exponents far above 2^63 is 0 in the first coefficients."""
    perfect = {a ** b for a in range(2, 9) for b in range(2, 7)}
    ways = [sum(b ** k == n for b in range(2, 60) for k in range(2, 7)) for n in range(2, 60)]
    results = answers((999999, 2, ways, ["0 1 0 sum(n=2,sum(k=2,x^(n^k)))"]))
    assert results[0][0] == "fits" and {n for n, a in enumerate(ways, 2) if a} == {n for n in perfect if n < 60}, results


def test_rows_of_two_scripts():
    """For PT, power_series.py and formulas.py both make rows. The one that gets further is kept, in any order."""
    def line(id, kind, numbers, formula):
        return id, csv_line([f"A{id:06}", 0, kind, "", numbers, "", formula])

    series = [line(999001, "series", "0 1 0 5000", "a"), line(999002, "series", "0 1 0 500", "a"),
              line(999003, "series", "0 1 0 500", "a")]
    formulas = [line(999001, "formula", "1000", "b"), line(999002, "formula", "", "b"),
                line(999004, "formula", "70", "b")]
    other = line(999005, "partition", "", "parts=1,2"), line(998000, "series", "0 1 0 9", "another family")
    ids = set(range(999001, 999006))
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name)
        write_table(folder, list(other), stays=lambda row: True)
        runs = [("series", series), ("formula", formulas)]
        for order in (runs, runs, runs[::-1]):
            for kind, lines in order:
                write_better(folder, [*lines, line(999005, kind, "9", "c")], ids, kind)
            rows = [row for path in sorted(folder.glob("*.csv")) for row in
                    csv.DictReader(path.read_text(encoding="utf-8").splitlines())]
            assert [(row["sequence"], row["formula"]) for row in rows] == [
                ("A998000", "another family"), ("A999001", "a"), ("A999002", "b"), ("A999003", "a"),
                ("A999004", "b"), ("A999005", "parts=1,2")], rows
        write_better(folder, [], ids, "series")  # a sequence that has no row anymore
        assert "A999003" not in (folder / "999.csv").read_text(encoding="utf-8")


def test_sequences_in_formulas():
    """Sequences that the calculator doesn't have are replaced by their generating functions."""
    assert as_series("0 1 0 500", "1/(1-x)") == ("(1/(1-x))", "scaled((1/(1-x)),1/n!)")
    assert as_series("1 1 0 500", "exp(x)") == ("scaled(exp(x),n!)", "(exp(x))")
    assert as_series("0 1 2 500", "x^2/(1-x)") == ("((x^2/(1-x))/x^2)", "scaled(((x^2/(1-x))/x^2),1/n!)")
    for numbers, formula in (("0 2 0 500", "cos(x)"), ("0 1 0 500", "(1+x)^N"), ("0 1 0 9", "numerator(exp(x))")):
        assert as_series(numbers, formula) is None
    assert from_recurrence(0, [1, 1], [0, 1]) == "((1)*x^1)/((1)*x^0+(-1)*x^1+(-1)*x^2)"
    series = {999001: ("(1+x)", "(exp(x))")}
    assert put_in("0 1 0 A999001^2*A999002", series) == "0 1 0 (1+x)^2*A999002"
    assert put_in("0 1 0 log(sum(n=0,A999001(n)*x^n/n!))", series) == "0 1 0 log((exp(x)))"
    assert put_in("0 1 0 sum(n=1,A999001(n)*x^(2*n))", series) == "0 1 0 sum(n=1,A999001(n)*x^(2*n))"  # its terms

    squares = [n * n for n in range(1, 16)]
    once, twice = list(accumulate(squares)), list(accumulate(accumulate(squares)))
    def text(name, terms, *more):
        return entry(f"%N {name}", "%O 1,2", f"%S {','.join(map(str, terms))}", *more)

    others = {999001: text("Squares.", squares, "%F G.f.: x*(1+x)/(1-x)^3."),
              999002: text("Partial sums of A999001.", once)}
    entries = [(999003, text("Partial sums of A999002.", twice)), (999004, text("Partial sums of A999005.", squares))]
    lines, left_out = rows_for(sys.argv[1], entries,
                               lambda ids: [(id, others[id]) for id in sorted(ids & others.keys())])
    assert [id for id, _ in lines] == [999003] and lines[0][1].endswith(",,((x*(1+x)/(1-x)^3)/(1-x))/(1-x)\n"), lines
    assert left_out == {999004: "a sequence in the formula isn't there"}

    # In the same run, A999001 needs A999002, and that one A999003. Two that need each other are left out.
    entries = [(999001, text("Partial sums of A999002.", twice)), (999002, text("Partial sums of A999003.", once)),
               (999003, others[999001]),
               (999004, text("Partial sums of A999005.", once)), (999005, text("Partial sums of A999004.", once))]
    lines, left_out = rows_for(sys.argv[1], entries)
    assert [id for id, _ in lines] == [999001, 999002, 999003], lines
    assert lines[0][1].endswith(",,((x*(1+x)/(1-x)^3)/(1-x))/(1-x)\n"), lines[0]
    assert left_out.keys() == {999004, 999005}


def times(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(min(len(a), len(b)))]


def squares(shifted, dimension, count):
    """How many points have each sum of squares. The points are whole, or shifted by 1/2 in every coordinate, and then
    it is 4 times the sum."""
    steps = range(-count, count + 1)
    one = [0] * count
    for k in steps:
        square = (2 * k + 1) ** 2 if shifted else k * k
        if square < count:
            one[square] += 1
    result = [1] + [0] * (count - 1)
    for _ in range(dimension):
        result = times(result, one)
    return result


def niemeier_terms(coxeter, count):
    """E_12 + (24 h - 65520/691) Delta, while lattices.py has E_4^3 in it"""
    tau = [1] + [0] * (count - 1)
    for n in range(1, count):
        for _ in range(24):
            tau = [c - (tau[k - n] if k >= n else 0) for k, c in enumerate(tau)]
    first = Fraction(65520, 691)
    return [1] + [int(first * sum(d ** 11 for d in range(1, n + 1) if n % d == 0) + (24 * coxeter - first) * tau[n - 1])
                  for n in range(1, count)]


def test_lattices():
    whole = squares(False, 19, 24)
    fours = squares(False, 7, 12)
    dual = [a + (fours[k // 4] if k % 4 == 0 else 0) for k, a in enumerate(squares(True, 7, 40))]
    hexagonal = [sum(1 for a in range(-9, 10) for b in range(-9, 10) if a * a + a * b + b * b == n) for n in range(20)]
    e_8 = [0 if n % 2 else 240 * sum(d ** 3 for d in range(1, n) if n % (2 * d) == 0) if n else 1 for n in range(20)]
    lattices = {
        "D_19 lattice.": whole[::2],
        "D*_7 lattice.": dual,
        "{D_7}* lattice.": dual,
        "Niemeier lattice of type A_17 E_7.": niemeier_terms(18, 12),
        "24-dimensional Leech lattice (see A008408).": niemeier_terms(0, 12),
        "extremal even unimodular lattice in dimension 24.": niemeier_terms(0, 12),
        "9-dimensional odd unimodular lattice E_8 + Z.": times(e_8, squares(False, 1, 20)),
        "direct sum of 2 copies of hexagonal lattice.": times(hexagonal, hexagonal),
    }
    results = answers(*((999999, 0, terms, found(f"%N Theta series of {name}", terms=terms))
                        for name, terms in lattices.items()))
    assert [row[0] for row in results] == ["fits"] * len(lattices), results
    for name in ("A_5 lattice.", "Niemeier lattice of type A_17 E_8.", "b.c.c. lattice with respect to deep hole.",
                 "extremal even unimodular lattice in dimension 33."):
        assert theta_series(name) is None and found(f"%N Theta series of {name}") == [], name


def test_groups():
    """A long run is split into groups, the answers stay in order, and those of an earlier run are used again."""
    power_series.GROUP = 2
    questions = [(999990 + i, 0, [(i + 1) ** n for n in range(20)], [f"0 1 0 1/(1-{i + 1}*x)"]) for i in range(5)]
    with tempfile.TemporaryDirectory() as name:
        power_series.FITTED = Path(name)
        results = answers(*questions)
        assert [row[3] for row in results] == [f"1/(1-{i + 1}*x)" for i in range(5)], results
        kept = list(Path(name).iterdir())
        assert len(kept) == 3 and answers(*questions) == results
        for file in kept:
            file.write_text(file.read_text().replace("fits", "none"))
        assert [row[0] for row in answers(*questions)] == ["none"] * 5  # they came from the files
        questions[0][2].append(1)
        assert [row[0] for row in answers(*questions)] == ["fits"] * 2 + ["none"] * 3  # other questions, so not here
    power_series.GROUP = 500


def test_script():
    """From the entries to a table, and to the calculator."""
    entries = [
        (999997, entry("%N Catalan numbers.", "%O 0,3", f"%S {','.join(map(str, CATALAN))}",
                       "%F G.f. satisfies A(x) = 1 + x*A(x)^2.")),
        (999998, entry("%N Expansion of e.g.f. x*exp(x)/(1-x), \"quoted\".", "%O 0,3",
                       "%S " + ",".join(str(sum(factorial(n) // factorial(k) for k in range(n))) for n in range(15)))),
        (999999, entry("%N Primes.", "%O 1,1", "%S 2,3,5,7,11,13,17,19,23,29")),
    ]
    lines, left_out = rows_for(sys.argv[1], entries)
    assert [id for id, _ in lines] == [999997, 999998]
    assert left_out == {999999: "no generating function that can be read"}
    other = csv_line(["A999000", 0, "recurrence", "proven", "2", "1", ""])
    old = csv_line(["A999998", 0, "series", "", "0 1 0 9", "", "1/(1-x)"])
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name) / "tables"
        write_table(folder, [(999000, other), (999998, old)], stays=lambda row: True)
        write_table(folder, lines, stays=lambda row: row["sequence"] != "A999998")
        with (folder / "999.csv").open(encoding="utf-8", newline="") as file:
            rows = list(csv.DictReader(file))
        assert [row["sequence"] for row in rows] == ["A999000", "A999997", "A999998"] and tuple(rows[0]) == COLUMNS
        for id, n, expected in (("A999000", 10, 1024), ("A999997", 90, comb(180, 90) // 91),
                                ("A999998", 60, sum(factorial(60) // factorial(k) for k in range(60)))):
            result = subprocess.run([sys.argv[2], id, str(n), "--data", name], capture_output=True, text=True)
            assert result.stdout.strip() == str(expected), (id, result.stdout, result.stderr)


def test_long_bfiles():
    """check_native compares the whole b-file, so a sequence is left out if the calculator doesn't get to its end."""
    numbers = "0 1 0 19999"
    assert [power_series.up_to(numbers, last) for last in (None, 500, 20000, 50000)] == [
        numbers, numbers, "0 1 0 20000", None]
    entries = [(999997, entry("%N Expansion of 1/(1-x).", "%O 0,3", f"%S {','.join(map(str, ONES))}"))]
    folder = power_series.BFILES
    with tempfile.TemporaryDirectory() as name:
        power_series.BFILES = Path(name)
        for last, fits in ((100, True), (10 ** 9, False)):
            (Path(name) / "b999997.txt").write_text(f"# made up\n0 1\n{last} 1\n\n# the end\n")
            assert power_series.end_of_bfile(999997) == last
            lines, left_out = rows_for(sys.argv[1], entries)
            assert (len(lines) == 1) == fits and left_out == ({} if fits else {999997: power_series.TOO_SHORT})
    power_series.BFILES = folder


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("power series tests passed")


if __name__ == "__main__":
    main()
