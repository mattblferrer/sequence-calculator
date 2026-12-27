"""Tests how expressions for constants get from OEIS entries into the tables: oeis_constants.py reads them, fit_constants
checks them, and constants.py writes the rows.

usage: python test_constants.py path/to/fit_constants path/to/seqcalc
"""

import subprocess
import sys
import tempfile
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

import multiplicative  # noqa: E402
from constants import fit, rows_for  # noqa: E402
from oeis_constants import suggestions  # noqa: E402
from recurrences import COLUMNS, csv_line, write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
multiplicative.longer_list = lambda *_: None

PI = "3141592653589793238462643383279502884197"
E = "2718281828459045235360287471352662497757"
PI_E = "8539734222673567065463550869546574495034"


def entry(name, *formulas, digits=PI, offset=1, id=999999):
    lines = [f"%S {','.join(digits)}", f"%N {name}", *(f"%F {formula}" for formula in formulas), f"%O {offset},1"]
    return "\n".join(f"{line[:2]} A{id:06} {line[3:]}" for line in lines)


def found(name, *formulas, known={}):
    return suggestions(entry(name, *formulas), known)[1]


def test_names():
    for name, expected in {
        "Decimal expansion of 2*Pi/sqrt(3).": "2*pi/sqrt(3)",
        "Decimal expansion of -(1/2) * exp(Pi / 2).": "-1/2*exp(pi/2)",
        "Decimal expansion of 1/(2/3 - e).": "1/(2/3-e)",
        "Decimal expansion of Pi - (e - 1).": "pi-(e-1)",
        "Decimal expansion of Pi/(2*e).": "pi/(2*e)",
        "Decimal expansion of (-Pi)^2.": "(-pi)^2",
        "Decimal expansion of -Pi^2.": "-pi^2",
        "Decimal expansion of 2^(1/3).": "cbrt(2)",
        "Decimal expansion of Pi^(-3/4).": "1/root(pi,4)^3",
        "Decimal expansion of e^(1/Pi).": "exp(1/pi)",
        "Decimal expansion of sqrt(e).": "sqrt(e)",
        "Decimal expansion of Pi^e.": "pi^e",
        "Decimal expansion of (1+Pi)^(e+1).": "(1+pi)^(e+1)",
        "Decimal expansion of cube root of 86.": "cbrt(86)",
        "Decimal expansion of the 5th root of 66.": "root(66,5)",
        "Decimal expansion of square root of (2 + sqrt(3)).": "sqrt(2+sqrt(3))",
        "Decimal expansion of log_13 (11).": "log(11)/log(13)",
        "Decimal expansion of natural logarithm of 6.": "log(6)",
        "Decimal expansion of tangent of 22 degrees.": "tan(22*pi/180)",
        "Decimal expansion of sine of 1.": "sin(1)",
        "Decimal expansion of csc(Pi/8).": "1/sin(pi/8)",
        "Decimal expansion of arccot(9).": "arctan(1/9)",
        "Decimal expansion of sech(1).": "1/cosh(1)",
        "Decimal expansion of Gamma(1/4).": "Gamma(1/4)",
        "Decimal expansion of Gamma(9/4).": "5/16*Gamma(1/4)",
        "Decimal expansion of Gamma(-1/3).": "-3*Gamma(2/3)",
        "Decimal expansion of (1/4)!.": "1/4*Gamma(1/4)",
        "Decimal expansion of Gamma(1/2).": "sqrt(pi)",
        "Decimal expansion of zeta(3).": "zeta3",
        "Decimal expansion of zeta(4).": "1/90*pi^4",
        "Decimal expansion of zeta(5).": "zeta(5)",
        "Decimal expansion of golden ratio squared.": "phi^2",
        "Decimal expansion of square root of 3 divided by cube root of 4.": "sqrt(3)/cbrt(4)",
        "Decimal expansion of 1 minus log(2).": "1-log(2)",
        "Decimal expansion of Buffon's constant 2/Pi.": "2/pi",
        "Decimal expansion of Hermite's constant gamma_6 = 2/3^(1/6).": "2/root(3,6)",
        "Decimal expansion of 3*phi, where phi = (1+sqrt(5))/2.": "3*(1+sqrt(5))/2",
        "Decimal expansion of 1/(1+k*Pi), where k = 7.": "1/(1+7*pi)",
        "Decimal expansion of the constant sqrt(2)*Catalan.": "sqrt(2)*catalan",
        "Decimal expansion of | log(gamma) |.": None,
        "Decimal expansion of x satisfying x^2 = cos(x).": "solve(x^2-cos(x),?)",
        "Decimal expansion of Sum_{k>=1} 1/k^k.": "sum(1/k^k,1)",
        "Decimal expansion of zeta(Pi).": None,
        "Decimal expansion of A123456/2.": None,
        "Decimal expansion of 123456789012345678901/Pi.": None,
        "Continued fraction expansion of Pi^2.": None,
        "Engel expansion of Pi^2.": None,
        "Numbers k such that k*Pi is near an integer.": None,
    }.items():
        assert next(iter(found(name)), None) == expected, (name, found(name), expected)


def test_bases():
    for name, base in {"Expansion of Pi in base 7.": 7, "Binary expansion of Pi.": 2, "Decimal expansion of Pi.": 10,
                       "Hexadecimal expansion of Pi.": 16, "Base-3 expansion of Pi.": 3}.items():
        assert suggestions(entry(name), {})[:2] == (base, ["pi"]), name


def test_formulas():
    name = "Decimal expansion of the area of something."
    assert found(name) == []
    assert found(name, "Equals 2*Pi/3. - _Some One_, Jan 01 2020") == ["2*pi/3"]
    assert found(name, "Equals Sum_{k>=0} 1/k! = e.") == ["e", "sum(1/factorial(k),0)"]
    assert found(name, "This constant is equal to Pi^2.", "Equals e + 1.") == ["pi^2", "e+1"]
    assert found(name, "Conjecture: Equals Pi^2.", "It seems that this equals Pi^2.") == []
    assert found(name, "Conjectures from _Some One_: (Start)", "Equals Pi^2.", "(End)") == []
    assert found("Decimal expansion of Pi (conjectured).") == []
    assert found(name, "Equals 2*A000796.") == []
    assert found(name, "Equals 2*A000796.", known={796: "pi+1"}) == ["2*(pi+1)"]


def test_series():
    for name, expected in {
        "Sum_{k>=1} 1/(2^k+1).": "sum(1/(2^k+1),1)",
        "Sum_{k>=1} 1/(2^k-1).": "sum(1*(2^k+1)/((2^k-1)*2^(k^2)),1)",
        "Sum_{n>=0} 1/n!^2.": "sum(1/factorial(k)^2,0)",
        "Sum_{n>=1} 1/binomial(2n,n).": "sum(1/(factorial(2*k)/(factorial(k)*factorial(2*k-k))),1)",
        "Sum_{k>=0} 1/(2k+1)!!.": "sum(1/(factorial(2*(k+1))/(2^(k+1)*factorial(k+1))),0)",
        "Sum_{k>=1} (-1)^(k+1)*k/Fibonacci(2*k).": "sum((-1)^(k+1)*k/Fibonacci(2*k),1)",
        "Sum_{k>=1} 1/A000045(k).": "sum(1/Fibonacci(k),1)",
        "Sum_{p prime} 1/2^p.": "sum(1/2^prime(k),1)",
        "Product_{primes p} (1 - 1/p^2 + 1/p^3).": "product(1-1/prime(k)^2+1/prime(k)^3,1)",
        "Product_{p=primes} (1-1/2^p).": "product(1-1/2^prime(k),1)",
        "Product_{ p prime >= 3 } (1-1/(p-1)^2).": "product(1-1/(prime(k)-1)^2,2)",
        "Product_{p prime > 5} (1-1/p^2).": "product(1-1/prime(k)^2,4)",
        "Product_{prime p > 2} (1 + 1/(p(p-2))).": "product(1+1/(prime(k)*(prime(k)-2)),2)",
        "Product_{p prime > 2} 1-1/(p^2-3p+3), a constant related to a conjecture.": "product(1-1/(prime(k)^2-3*prime(k)+3),2)",
        "Product_{p odd prime} 1-2/(p*(p-1)).": "product(1-2/(prime(k)*(prime(k)-1)),2)",
        "Sum_{p} 1/(p^2-1), summed over the primes p = A000040.": "sum(1/(prime(k)^2-1),1)",
        "the sum of 1/(p-1)^2 over all primes p.": "sum(1/(prime(k)-1)^2,1)",
        "the prime zeta function at 3.": "sum(1/prime(k)^3,1)",
        "P(4)/zeta(4), where P is the prime zeta function.": "sum(1/prime(k)^4,1)/(1/90*pi^4)",
        "Sum 1/p^2 over primes == 2 (mod 3).": None,
        "Product_{primes p == 1 (mod 4)} 1/(1-1/p^2).": None,
        "Sum_{p prime, p == 3 (mod 4)} 1/p^2.": None,
        "Sum_{k>=1} mu(k)/2^k, where mu is the Moebius function (A008683).": "sum(mu(k)/2^k,1)",
        "Sum_{k>=1} sigma_2(k)*H(k)/k!.": "sum(sigma(k,2)*harmonic(k)/factorial(k),1)",
        "Sum_{n>=0} r^n/n!, where r = golden ratio.": "sum(phi^k/factorial(k),0)",
        "Sum_{n>=1} 1/Gamma(n+1)^n.": "sum(1/factorial(k+1-1)^k,1)",
        "Product_{k>=1} (1 - 1/2^k).": "(1+sum((-1)^k*(2^k+1)/2^(k*(3*k+1)/2),1))",
        "Product_{k>=0} 1-1/(2*3^k).": "product(1-1/(2*3^k),0)",
        "1 + 2*Sum_{k>=1} exp(-Pi*k^2).": "1+2*sum(exp(-pi*k^2),1)",
        "Sum_{k=1..10} 1/2^k.": None,
        "Sum_{k>=1} 1/A092143(k).": None,
        "Sum_{k>=1} Sum_{j>=1} 1/2^(j*k).": None,
    }.items():
        series = next((text for text in found(f"Decimal expansion of {name}") if text.count("sum(") + text.count("product(")), None)
        assert series == expected, (name, series)


def test_equations():
    for name, expected in {
        "least x > 0 satisfying 2*x^2 - 3*x = 4*sin(x).": "2*x^2-3*x-4*sin(x)",
        "greatest x having 4*x^2+3x=2*cos(x), negated.": "4*x^2+3*x-2*cos(x)",
        "least x satisfying x^2 - 2*cos(x) = 2*sin(x) (negated).": "x^2-2*cos(x)-2*sin(x)",
        "x satisfying x^2 = csc(x) and 0 < x < Pi.": "x^2-1/sin(x)",
        "least x>0 having sin(4x)=(sin 3x)^2.": "sin(4*x)-sin(3*x)^2",
        "the number x satisfying x+3=exp(-x).": "x+3-exp(-x)",
        "real root of x^3 - x - 1.": "x^3-x-1",
        "the positive root of the equation 1 = t*e^t.": "1-x*exp(x)",
        "solution to x*2^x = 1.": "x*2^x-1",
        "the solution of k*x = cot(x). Case k=4.": "4*x-1/tan(x)",
        "the fixed point of cos(x).": "cos(x)-x",
        "the root of x^3 = phi, where phi = (1+sqrt(5))/2.": "x^3-(1+sqrt(5))/2",
        "x satisfying x + y = 3.": None,
        "the root of the function.": None,
        "x satisfying Gamma(x) = 3.": None,
    }.items():
        equation = next((text for text in found(f"Decimal expansion of {name}") if "solve" in text), None)
        assert equation == (expected and f"solve({expected},?)"), (name, equation)
    side = "Decimal expansion of the side of something."
    assert found(side, "The minimal polynomial is x^4 - 10*x^2 + 1.") == ["solve(x^4-10*x^2+1,?)"]
    assert found(side, "Conjecture: this is the root of x^2 - 7.") == []
    assert found("Binary expansion of the root of x^2 - 7.") == []  # the start is only known in decimal


def test_fit(tool):
    def answer(digits, base, *expressions, offset=1):
        return fit(tool, [(1, offset, [int(digit) for digit in digits], base, list(expressions))])[0]

    assert answer(PI, 10, "e", "pi") == ["fits", "1", "pi"]
    assert answer(PI[:-1] + "8", 10, "pi") == ["wrong", "different from digit 40 of 40"]
    assert answer(PI, 10, "-pi") == ["fits", "0", "pi"]
    assert answer(PI, 10, "e-pi-e") == ["fits", "0", "-(e-pi-e)"]
    assert answer(PI, 10, "pi", offset=0) == ["fits", "0", "pi/10"]
    assert answer(PI, 10, "pi/100") == ["fits", "0", "pi/100*100"]
    assert answer("0" + PI, 10, "pi/10") == ["fits", "0", "pi/10"]
    assert answer("11001001000011111101101010100010001", 2, "pi", offset=2) == ["fits", "0", "pi"]
    big = isqrt(2 * 7**500)  # with 212 digits
    assert answer(str(big), 10, "7^250*sqrt(2)", offset=212) == ["fits", "0", "7^250*sqrt(2)"]
    assert answer(str(big + 1), 10, "7^250*sqrt(2)", offset=212) == ["wrong", "different from digit 212 of 212"]
    root_2 = "14142135623730950488"
    assert answer(root_2, 10, "solve(x^2-2,?)") == ["fits", "0", "solve(x^2-2,1.4)"]
    assert answer(root_2, 10, "solve(x+x^3-3*x^2-3*x+4,?)")[0] == "wrong"
    assert answer(root_2, 10, "solve(exp(x)-exp(-sqrt(2)),?)") == ["fits", "0", "-solve(exp(x)-exp(-sqrt(2)),-1.4)"]
    assert answer(root_2, 10, "solve(x-100*sqrt(2),?)", offset=3) == ["fits", "0", "solve(x-100*sqrt(2),141)"]
    assert answer("00" + root_2, 10, "solve(1000*x-sqrt(2),?)", offset=0) == ["fits", "0", "solve(1000*x-sqrt(2),0.0014)"]
    assert answer(root_2, 10, "solve(100000*x-sqrt(2),?)", offset=-4) == ["fits", "0", "solve(100000*x-sqrt(2),0.000014)"]
    assert answer("1" + "0" * 20, 10, "solve(x^2-1,?)")[0] == "wrong"  # it can't be told apart from 0.999...
    assert answer(PI, 10, "sqrt(-1)") == ["wrong", "the root of a negative number"]
    assert answer(PI, 10, "pie")[0] == "wrong"
    assert answer(PI, 10, "e-e")[0] == "wrong"


def test_rows(tool, seqcalc):
    entries = [
        (1, entry("Decimal expansion of A000004*e.", id=1, digits=PI_E)),  # needs a later one
        (999002, entry("Decimal expansion of A000004*e.", "Equals Sum_{k>=1} Pi*e/2^k.", id=999002, digits=PI_E)),  # not the sum
        (3, entry("Decimal expansion of Sum_{k>=1} A000004/2^k.", id=3)),
        (4, entry("Decimal expansion of Pi.", id=4)),
        (999005, entry("Decimal expansion of Pi.", id=999005, digits=PI[:10])),
        (999006, entry("Decimal expansion of Pi.", id=999006, digits=E)),
        (999007, entry("Decimal expansion of the area of something.", id=999007)),
        (796, entry("Decimal expansion of Pi.", id=796)),  # in the code
        (8, entry("Decimal expansion of A000796.", id=8)),
    ]
    lines, left_out = rows_for(tool, entries)
    assert dict(lines) == {1: "A000001,1,constant,,,,pi*e\n", 999002: "A999002,1,constant,,,,pi*e\n",
                           3: 'A000003,1,constant,,,,"sum(pi/2^k,1)"\n', 4: "A000004,1,constant,,,,pi\n",
                           8: "A000008,1,constant,,,,pi\n"}, lines
    assert left_out[999005] == "too few known digits" and "doesn't fit" in left_out[999006], left_out
    assert left_out.keys() == {999005, 999006, 999007}, left_out

    with tempfile.TemporaryDirectory() as folder:
        tables = Path(folder) / "tables"
        tables.mkdir()
        other = "A000009,0,formula,,,,2*n\n"
        old = "A000005,1,constant,,,,e\n"
        (tables / "000.csv").write_text(csv_line(COLUMNS) + old + other, encoding="utf-8", newline="\n")
        write_table(tables, lines, stays=lambda row: row["kind"] != "constant")
        written = (tables / "000.csv").read_text(encoding="utf-8").splitlines(True)[1:]
        assert written == [line for id, line in sorted(lines) if id < 1000] + [other], written
        result = subprocess.run([seqcalc, "--data", folder, "A000001", "1..40"], capture_output=True, text=True)
        assert "".join(result.stdout.split()[1::2]) == PI_E, result


def main():
    tool, seqcalc = (str(Path(path).resolve()) for path in sys.argv[1:3])
    test_names()
    test_bases()
    test_formulas()
    test_series()
    test_equations()
    test_fit(tool)
    test_rows(tool, seqcalc)
    print("constants tests passed")


if __name__ == "__main__":
    main()
