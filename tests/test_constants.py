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

import constants  # noqa: E402
import multiplicative  # noqa: E402
from constants import fit, rows_for, with_start  # noqa: E402
from oeis_constants import suggestions  # noqa: E402
from recurrences import COLUMNS, csv_line, write_table  # noqa: E402

# The entries here are made up, so they have no b-files. Without this, the tests would need reference/.
multiplicative.longer_list = lambda *_: None
SHIFTED = 999008  # except for this one: its b-file starts at n = 2, and the entry at n = 1
constants.read_bfile = lambda id, most: [(n + 2, int(digit)) for n, digit in enumerate(PI[:most])] if id == SHIFTED else None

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
        "Decimal expansion of zeta(Pi).": "zeta(pi)",
        "Decimal expansion of A123456/2.": None,
        "Decimal expansion of 123456789012345678901/Pi.": "(123*10^18+456789012345678901)/pi",
        "Decimal expansion of t^2 + 1, where t is the constant A058265.": "phi^2+1",
        "Decimal expansion of 2*K/Pi, where K is the constant (A058265).": "2*phi/pi",
        "Decimal expansion of 2*K/Pi, where K is the constant A123456.": None,
        "Decimal expansion of 1 + log(gamma), where gamma is Euler's constant A001620.": "1+log(gamma)",
        "Decimal expansion of arccos(-1/r), where r = (1+sqrt(5))/2 (the golden ratio).": "arccos(-1/((1+sqrt(5))/2))",
        "Decimal expansion of 4*K/Pi, where K is the Landau-Ramanujan constant.":
            "4*(product(1/sqrt(1-1/prime(k,3,4)^2),1)/sqrt(2))/pi",
        "Decimal expansion of 6*K/Pi^2, a constant related to squarefree sums of two squares, where K is Catalan's constant.":
            "6*catalan/pi^2",
        "Decimal expansion of 3*K, a constant related to an asymptotic count.": "3*catalan",
        "Decimal expansion of L'(1,chi_{-8})/L(1,chi_{-8}) negated, where chi_{-8} is a character.": "L(-8,1,1)/L(-8,1,0)",
        "Decimal expansion of L(2, chi_5).": "L(5,2,0)",
        "Decimal expansion of L(3, chi3), where chi3 is the non-principal character modulo 3.": "L(-3,3,0)",
        "Decimal expansion of Catalan's constant L(2, chi4).": "L(-4,2,0)",
        "Continued fraction expansion of Pi^2.": None,
        "Engel expansion of Pi^2.": None,
        "Numbers k such that k*Pi is near an integer.": None,
    }.items():
        assert next(iter(found(name, known={58265: "phi"})), None) == expected, (name, found(name), expected)
    # a formula that starts with the name of the constant
    for formula, expected in [("A(6) = exp(-zeta'(-6)).", "exp(-zeta(-6,1,1))"),
                              ("log(A(7)) = (1/8)*HarmonicNumber(7)*Bernoulli(8) - RiemannZeta'(-7).",
                               "1/8*363/140*(-1/30)-zeta(-7,1,1)")]:
        assert suggestions(entry("Decimal expansion of the constant A(6).", formula), {})[1][:1] == [expected], formula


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
    assert found(name, "Equals 2*A123456.") == []
    assert found(name, "Equals 2*A123456.", known={123456: "pi+1"}) == ["2*(pi+1)"]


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
        "Sum 1/p^2 over primes == 2 (mod 3).": "sum(1/prime(k,2,3)^2,1)",
        "Product_{primes p == 1 (mod 4)} 1/(1-1/p^2).": "product(1/(1-1/prime(k,1,4)^2),1)",
        "Sum_{p prime, p == 3 (mod 4)} 1/p^2.": "sum(1/prime(k,3,4)^2,1)",
        "Product_{p == 2 (mod 3), p prime} (1 - p^(-2))^(-1/2).": "product(1/sqrt(1-1/prime(k,2,3)^2),1)",
        "Sum_{p in A002145} 1/p^6.": "sum(1/prime(k,3,4)^6,1)",
        "Sum_{k>=1} 1/A002144(k)^3.": "sum(1/prime(k,1,4)^3,1)",
        "Product_{primes p == 5, 7 (mod 12)} 1/(1 - 1/p^2).":
            "product(1/(1-1/prime(k,5,12)^2),1)*product(1/(1-1/prime(k,7,12)^2),1)",
        "Sum_{p prime, p == 2 (mod 4)} 1/p^2.": None,  # only 2
        "Sum_{p prime, p == 1 (mod 101)} 1/p^2.": None,  # too many classes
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


def test_code():
    """Mathematica (%t) and PARI (%o) lines of an entry"""
    for kind, line, expected in [
            ("t", "RealDigits[Zeta'[3], 10, 100][[1]]", "zeta(3,1,1)"),
            ("t", "RealDigits[N[Sum[1/(Prime[k]^2), {k, 1, Infinity}], 100]][[1]] (* _A. Author_, Jan 01 2020 *)",
             "sum(1/prime(k)^2,1)"),
            ("t", "RealDigits[-StieltjesGamma[1], 10, 105][[1]]", "-stieltjes(1)"),
            ("t", "RealDigits[N[PolyLog[2, 1/3], 100]][[1]]", "sum((1/3)^k/k^2,1)"),
            ("o", "(PARI) zeta'(2)", "pi^2/6*(gamma+log(2*pi)-12*log(glaisher))"),
            ("o", "(PARI) lfun(-4, 3)", "L(-4,3)"),
            ("o", "(PARI) zetahurwitz(2, 1/3, 1)", "zeta(2,1/3,1)"),
            ("o", "(PARI) suminf(k=1, 1/(k^2+1))", "sum(1/(k^2+1),1)"),
            ("o", "(PARI) prodeulerrat(1-1/p^2)", "product(1-1/prime(k)^2,1)"),
            ("t", "Exp[N[(BernoulliB[6]/4)*(Zeta[7]/Zeta[6]), 200]]", "exp(1/42/4*zeta(7)/(1/945*pi^6))"),
            ("t", "RealDigits[HarmonicNumber[7]*BernoulliB[8]/8, 10, 50][[1]]", "363/140*(-1/30)/8"),
            ("o", "(PARI) bernfrac(12)/12", "-691/2730/12"),
            ("t", "RealDigits[With[{e = EulerGamma, g = StieltjesGamma}, 1 + e - 2 g[1] - Log[4 Pi]], 10, 110][[1]]",
             "1+gamma-2*stieltjes(1)-log(4*pi)"),
            ("t", "lambda[2] = Pi^2/8 + EulerGamma; RealDigits[lambda[2], 10, 102] // First", "pi^2/8+gamma"),
            ("t", "First[RealDigits[EulerGamma - 2*(LogGamma[1/4] - LogGamma[3/4]), 10, 100]]",
             "gamma-2*(log(Gamma(1/4))-log(Gamma(3/4)))"),
            ("t", "RealDigits[x /. FindRoot[Zeta'[x] == 0, {x, -5}, WorkingPrecision -> 110]][[1]]", "solve(zeta(x,1,1)-0,-5)"),
            ("t", "rho = x /. FindRoot[Zeta[x] == 2, {x, 2}]; RealDigits[-1/Zeta'[rho], 10, 100] // First",
             "-1/zeta(solve(zeta(x)-2,2),1,1)"),
            ("o", "(PARI) zeta'(solve(x=1.5, 2, zeta(x)-x))", "zeta(solve(zeta(x)-x-0,1.75),1,1)"),
            ("o", "(Magma) SetDefaultRealField(RealField(100)); Pi;", None)]:
        text = entry("Decimal expansion of a constant.").replace("%O A999999", f"%{kind} A999999 {line}\n%O A999999")
        readings = suggestions(text, {})[1]
        # with a name, as rho = ...; f[rho], the expression with it comes after that of the name
        assert (expected in readings if "; " in line and expected else next(iter(readings), None) == expected), (line, readings)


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


def test_functions_of_roots(tool):
    """An equation inside of an expression, whose start can't come from the digits"""
    name = "Decimal expansion of an angle."
    formula = "Equals 2*arccos(c), where c is the largest root of 4*x^3 - 3*x - 1/2."
    assert found(name, formula)[0] == "2*arccos(solve(4*x^3-3*x-1/2,?))"
    third = "6981317007977318307694763073954450853"  # c = cos(Pi/9), and the others are cos(5 Pi/9) and cos(7 Pi/9)
    assert fit(tool, [(1, 0, list(map(int, third)), 10, found(name, formula))]) == [
        ["fits", "0", "2*arccos(solve(4*x^3-3*x-1/2,0.94))"]]
    assert fit(tool, [(1, 0, [3, 3] + list(map(int, third)), 10, found(name, formula))])[0][0] == "wrong"
    assert with_start("1+2*solve(x^2-2,?)", "-(1+2*solve(x^2-2,-1.4))*10") == "1+2*solve(x^2-2,-1.4)"


def test_special_functions(tool):
    values = {  # from mpmath
        "erf(1/2)": (0, "520499877813046537682746653891964528"),
        "erfc(sqrt(2))": (-1, "455002638963584144005652743330668749"),
        "erfi(1/3)": (0, "390533904393396573948616184215548520"),
        "Ei(1)": (1, "189511781635593675546652093433163426"),
        "-Ei(-1)": (0, "219383934395520273677163775460121649"),
        "li(2)": (1, "104516378011749278484458888919461313"),
        "E1(Pi)": (-1, "109063008992739526354701113478775539"),
        "SinIntegral(Pi)": (1, "185193705198246617036105337015799136"),
        "Ci(1)": (0, "337403922900968134662646203889150769"),
        "Shi(1)": (1, "105725087537572851457184235489587795"),
        "Chi(1)": (0, "837866940980208240894678579435756309"),
        "BesselI(1,2)": (1, "159063685463732906338225442499966624"),
        "BesselJ(0,1)": (0, "765197686557966551449717526102663220"),
        "BesselI(0, sqrt(2))": (1, "156608292975635053729238691269277178"),
        "LambertW(1)": (0, "567143290409783872999968662210355549"),
        "LambertW(-1/3)": (0, "619061286735945112152326994020922233"),
        "LambertW(-1, -1/4)": (1, "215329236411034964916909915009298137"),
        "LambertW(100)": (1, "338563014029005018488824436452972686"),
        "AGM(1,sqrt(2))": (1, "119814023473559220743992249228032387"),
        "AGM(1,10)": (1, "425040709493227486172816431837313486"),
        "EllipticK(1/2)": (1, "185407467730137191843385034719526004"),
        "EllipticE(-1)": (1, "191009889451385600895238104108572164"),
        "K(1/3)": (1, "161738673562473242657900624910024152"),
        "polylog(3,1/2)": (0, "537213193608040200940623225594965826"),
        "Li_2(-1/3)": (0, "309033126487808472317033009392816704"),
        "zeta(3,1/4)": (2, "646638699687684601666689835894219949"),
        "Psi(1/3)": (1, "313203378002080632299641907428726885"),
        "Psi(-3/8)": (1, "121395790209010009945588505464328937"),
        "Psi(7/2)": (1, "110315664064524318722569033366791109"),
        "PolyGamma(1,2/5)": (1, "727535659052959743753702754900995663"),
        "PolyGamma(2,1/6)": (3, "433592142630315565131315419194739767"),
        "2F1(1,1/4;5/4;-1/4)": (0, "955933837005570345158722563395815429"),
        "3F2(1/2,1/2,3/2; 1,2; x) at x = 1/4": (1, "105337959641476007603489294391637715"),
        "hypergeom([1/3,2/3],[3/2],1/4)": (1, "104188906600158209311029976061588877"),
        "hypergeom([1/6,5/6],[1],1/2)": (1, "109843069683986206894293516160869882"),
        "hypergeom([],[1,2],2)": (1, "217616051844796688362836509166110708"),
        "Gamma(5/2)*erf(1)/Pi": (0, "356582257072247722092645646512876462"),
        "zeta(5/2)": (1, "134148725725091717975676969334861213"),
        "-zeta'(3)": (0, "198126242885636853330681821503285796"),
        "zeta''(2)": (1, "198928023429890102342085868742151638"),
        "-Zeta(1/2, 1/3)": (0, "118083327934221719094454170794102733"),
        "-StieltjesGamma(1)": (-1, "728158454836767248605863758749013191"),
        "-StieltjesGamma(1, 1/2)": (1, "135345968080494151770868716917806440"),
        "DirichletBeta(3)": (0, "968946146259369380483634845846918600"),
        "DirichletEta(1/2)": (0, "604898643421630370247265914235955499"),
        "BarnesG(1/2)": (0, "603244281209446206191429224534702079"),
        "-zetahurwitz(1/2, 1/3, 1)": (1, "213199508553675204288720350827087290"),
        "lfun(5, 2)": (0, "706211403259740969931003175762564027"),
    }
    questions = [(1, offset, list(map(int, digits)), 10, found(f"Decimal expansion of {name}."))
                 for name, (offset, digits) in values.items()]
    for name, question, answer in zip(values, questions, fit(tool, questions)):
        assert answer[0] == "fits", (name, question[-1], answer)
    for name in ("BesselJ(1/2,1)", "EllipticK(2)", "LambertW(-1)", "Psi(Pi)", "Li_2(3)", "hypergeom([1/5],[2/7],1/2)", "erf(1,2,3)"):
        assert not any("sum(" in text or "solve(" in text for text in found(f"Decimal expansion of {name}.")), name


def test_calculus(tool):
    for name, offset, digits in (
            ("maximum of (cos(x))^2+(sin(4x))^2", 1, "18583307"), ("the least x > 0 that gives the absolute minimum of f(x)+f(2x), "
             "where f(x)=sin(x)-cos(x)", 1, "58127321691378844454928718300"), ("maximum value of x - x^2", 0, "25"),
            ("shortest distance from x axis through (1,8) to y axis", 2, "1118033988749894848204586834365638117"),
            ("x-intercept of the shortest segment from the x axis through (3,0+4) to the line y=x/2", 0, None),
            ("shortest length, (A), of segment from side AB through incenter to side AC in right triangle ABC with sidelengths "
             "(a,b,c)=(5,12,13)", 1, "40792156108742278640225792872"),
            ("shortest length, (B), of segment from side BC through incenter to side BA in right triangle ABC with sidelengths "
             "(a,b,c)=(2,5,sqrt(29))", 1, "1950125706520658825338557607820143"),
            ("xo, where P=(xo,yo) is the point nearest O=(0,0) in which a line y=mx meets the curve y=1+cos(x) orthogonally",
             1, "12488014367215508560475125020128"),
            ("the solution s of s/c = Pi/2, where s = arclength and c = chord length on the unit circle", 1, PI)):
        expressions = found(f"Decimal expansion of {name}.")
        if digits is None:
            assert expressions == [], name
        elif len(digits) > 15:
            answer = fit(tool, [(1, offset, list(map(int, digits)), 10, expressions)])[0]
            assert answer[0] == "fits", (name, expressions, answer)
        else:
            assert expressions, name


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
        (SHIFTED, entry("Decimal expansion of Pi.", id=SHIFTED)),
        (796, entry("Decimal expansion of Pi.", id=796)),  # in the code
        (8, entry("Decimal expansion of A000796.", id=8)),
    ]
    lines, left_out = rows_for(tool, entries)
    assert dict(lines) == {1: "A000001,1,constant,,,,pi*e\n", 999002: "A999002,1,constant,,,,pi*e\n",
                           3: 'A000003,1,constant,,,,"sum(pi/2^k,1)"\n', 4: "A000004,1,constant,,,,pi\n",
                           8: "A000008,1,constant,,,,pi\n"}, lines
    assert left_out[999005] == "too few known digits" and "doesn't fit" in left_out[999006], left_out
    assert left_out[SHIFTED] == "the b-file starts at another n than the entry", left_out
    assert left_out.keys() == {999005, 999006, 999007, SHIFTED}, left_out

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
    test_code()
    test_equations()
    test_functions_of_roots(tool)
    test_special_functions(tool)
    test_calculus(tool)
    test_fit(tool)
    test_rows(tool, seqcalc)
    print("constants tests passed")


if __name__ == "__main__":
    main()
