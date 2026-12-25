"""Tests how generating functions get from OEIS entries into the tables: oeis_series.py reads them, fit_series checks
them, and power_series.py writes the rows.

usage: python test_power_series.py path/to/fit_series path/to/seqcalc
"""

import csv
import subprocess
import sys
import tempfile
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from oeis_series import suggestions  # noqa: E402
from power_series import fit, rows_for  # noqa: E402
from recurrences import COLUMNS, csv_line, write_table  # noqa: E402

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
        "Expansion of 1/(1-x-x^2).": "0 0 1/(1-x-x^2)",
        "Expansion of 1/((1-2x)(1-x)) in powers of x.": "0 0 1/((1-2*x)*(1-x))",
        "G.f.: (1-sqrt(1-4*x))/(2*x).": "0 0 (1-sqrt(1-4*x))/(2*x)",
        "G.f.: x - (x - x^2)": "0 0 x-(x-x^2)",
        "G.f.: 1/(x/(1-x))": "0 0 1/(x/(1-x))",
        "G.f.: (-x)^2/(1-x^2)^-3": "0 0 (-x)^2/(1-x^2)^(-3)",
        "G.f. A(x) = 1/(1-x)^(1/3) = 1 + x/3 + ...": "0 0 1/(1-x)^(1/3)",
        "Expansion of e.g.f. exp(x)*sec(x).": "1 0 exp(x)*1/cos(x)",
        "E.g.f. exp(x*tan(x)) (even powers only).": "1 0 exp(x*tan(x))",
        "sinh(arcsin(tan(x)))=x+4/3!*x^3+76/5!*x^5...": "1 0 sinh(arcsin(tan(x)))",
        "E.g.f.: -LambertW(-x).": "1 0 -lambertw(-x)",
        "L.g.f.: log(1/(1-x)).": "0 0 x*derivative(log(1/(1-x)))",
        "E.g.f.: 1 + Integral exp(x)*cos(x) + x dx.": "1 0 1+integral(exp(x)*cos(x)+x)",
        "Expansion of (1/x) * Series_Reversion( x*(1-x) ).": "0 1 reverse(x*(1-x))",
        "Expansion of e.g.f. (1/x) * Series_Reversion( x*exp(-x) ).": "1 0 reverse(x*exp(-x))/x",
        "a(n) = [x^n] 1/(1-3*x).": "0 0 1/(1-3*x)",
        "a(n) = n! * [x^n] exp(3*x).": "1 0 exp(3*x)",
        "Expansion of Product_{k>=1} (1 + x^k)^k.": "0 0 product(n=1,(1+x^n)^n)",
        "G.f.: Sum_{n>=0} x^n * Product_{k=1..n} (1 + k*x).": "0 0 sum(n=0,x^n*product(k=1,n,1+k*x))",
        "G.f.: Sum_{k>0} sigma(k)*x^k/k!.": "0 0 sum(n=1,A000203(n)*x^n/n!)",
        "G.f.: Sum_{n=-oo..+oo} x^(n^2).": "0 0 sum(n=0,x^(n^2))+sum(n=1,x^((-n)^2))",
        "Expansion of Product (1-m*q^m)^-2; m=1..infinity.": "0 0 product(n=1,(1-n*x^n)^(-2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_modular_forms():
    for name, expected in {
        "Expansion of eta(q)^2 / eta(q^2) in powers of q.": "0 0 eta(x)^2/eta(x^2)",
        "Expansion of q^(-1/3) * eta(q)^8 in powers of q.": "0 0 eta(x)^8",
        "Expansion of eta(q^4)^24 in powers of q.": "0 0 x^4*eta(x^4)^24",
        "Expansion of (eta(q)/eta(q^25))^1 in powers of q.": "0 1 eta(x)/eta(x^25)",
        "Expansion of theta_3(q)*theta_2(q^2)/q^(1/2).": "0 0 theta(x,x)*2*theta((x^2)^2,(x^2)^6)",
        "Expansion of phi(-x) * psi(x^2) in powers of x where phi(), psi() are Ramanujan theta functions.":
            "0 0 theta(-x,-x)*theta(x^2,(x^2)^3)",
        "Expansion of f(x, x^3) in powers of x where f(,) is Ramanujan's general theta function.": "0 0 theta(x,x^3)",
        "Expansion of E_4.": "0 0 1+240*sum(n=1,n^3*x^n/(1-x^n))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)


def test_equations():
    for name, expected in {
        "G.f. satisfies A(x) = 1 + x*A(x)^2.": "0 0 solve(A=1+x*A^2,1)",
        "E.g.f. satisfies A(x) = exp(x*A(x)).": "1 0 solve(A=exp(x*A),1)",
        "G.f. A(x) satisfies: 1 + x = A(x)/(1 + x*A(x)).": "0 0 solve(1+x=A/(1+x*A),1)",
        "G.f. A(x) satisfies A(x) = 1 + x*A(x^2)*A(-x).": "0 0 solve(A=1+x*A(x^2)*A(-x),1)",
        "E.g.f. satisfies: A'(x) = 1 + A(x)^2 with A(0) = 0.": "1 0 solve(A=0+integral(1+A^2),0)",
        "G.f. A(x) satisfies A(x) = 1 + x*A'(x).": "0 0 solve(A=1+x*derivative(A),1)",
        "G.f.: G(x)^2 where G(x) = 1 + x*G(x)^3.": "0 0 solve(A=1+x*A^3,1)^2",
        "G.f.: exp(x*B(x)), where B(x) is the g.f. of A001764.": "0 0 exp(x*solve(A=1+x*A^3,1))",
        "Expansion of 1/(1 - x*C(x^2)), where C = (1-(1-4*x)^(1/2))/(2*x).":
            "0 0 1/(1-x*(1-(1-4*x^2)^(1/2))/(2*x^2))",
        "a(n) = [x^n] (1+x+x^2)^n.": "0 0 x*derivative(reverse(x/(1+x+x^2)))/reverse(x/(1+x+x^2))",
    }.items():
        assert first(name) == expected, (name, first(name), expected)
    # with A(A(x)), the coefficient of x can have two values, so there is one suggestion with the known one
    assert "0 0 solve(A(A)=x+x^2,x)" in found("%N G.f. A(x) satisfies A(A(x)) = x + x^2.", terms=[1, 1, 0], offset=1)


def test_refused():
    """What it can't read has to give nothing, and not a part of it."""
    for name in ("Primes.", "Decimal expansion of Pi.", "G.f.: 1/(1-x) + frobnicate(x).", "G.f.: exp(Pi*x).",
                 "G.f.: 1 + x + 2*x^2 + 5*x^3 + ...", "G.f.: __import__('os').system('ls')", "G.f.: x!!",
                 "Dirichlet g.f.: zeta(s)/(1-2^(-s)).", "G.f.: Sum_{d|n} x^d.", "G.f.: (1-x", "G.f.: 1.5*x/(1-x).",
                 "G.f.: Sum_{i>=1, j>=1} x^(i*j).", "a(n) = [x^n] 1/(1-n*x)^(1/n).",
                 "G.f.: Sum_{n>=1} Sum_{k>=1} x^(n*k).",
                 # B(x*A(x)) would put A into the equation for B, where it means something else
                 "G.f. A(x) satisfies A(x) = (1+x)^2 * B(x*A(x)), where B(x) is the g.f. of A001764."):
        assert found(f"%N {name}") == [], (name, found(f"%N {name}"))


def test_only_facts():
    good = "%F G.f.: 1/(1-x)."
    assert found("%N Ones.", good) == ["0 0 1/(1-x)"]
    assert found("%N Ones.", "%F Conjecture: g.f.: 1/(1-x).") == []
    assert found("%N Ones.", "%F Empirical g.f.: 1/(1-x).") == []
    assert found("%N Ones.", "%F Conjectures from _Someone_: (Start)", good, "%F (End)") == []
    assert found("%N Ones.", "%C G.f.: 1/(1-x).", "%p G.f.: 1/(1-x).") == []  # comments and programs aren't formulas
    assert found("%N Ones.", good, good) == ["0 0 1/(1-x)"]


# ---- checking ----

def answers(*questions):
    return fit(sys.argv[1], questions)


def test_fit():
    tangent = [1, 1, 0, 2, 0, 16, 0, 272, 0, 7936, 0, 353792, 0, 22368256, 0, 1903757312]
    good = ["0 0 1/(1-x)", "0 0 nonsense", "0 0 solve(A=1+x*A^2,1)"]
    wrong = CATALAN[:-1] + [CATALAN[-1] + 1]
    results = answers(
        (999999, 0, CATALAN, good),
        (999998, 0, wrong, good),
        (999997, 0, tangent, ["0 0 1+tan(x)"]),       # it is exponential, which the entry didn't say
        (999996, 1, tangent[1::2], ["1 0 tan(x)"]),    # only the odd powers
        (999995, 1, CATALAN[1:], ["0 0 solve(A=1+x*A^2,1)"]),
        (999994, 0, [1, 2, 3], ["0 0 1/(1-x)^2"]),
        (999993, 0, [1, 2, 3, 4, 5, 6, 7, 8], ["0 0 1+2*x+3*x^2+4*x^3+5*x^4+6*x^5+7*x^6+8*x^7"]),
        (999992, 0, ONES, ["0 0 sum(n=0,1/(1-x))"]),
        (45, 0, [0, 1, 1, 2, 3, 5, 8, 13, 21, 34], ["0 0 x/(1-x-x^2)"]),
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
    assert answers((999999, 0, [0] * 8 + [1], ["0 0 x^9+x^16+x^18"])) == [["none", "fits in several ways"]]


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


def main():
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
    print("power series tests passed")


if __name__ == "__main__":
    main()
