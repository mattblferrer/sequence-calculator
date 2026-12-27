"""Reads expressions for constants from OEIS entries, and writes them as src/native/constants.hpp wants them.

suggestions(text, known) gives those that an entry states as a fact: in its name, such as "Decimal expansion of
2*Pi/sqrt(3).", or in a formula, such as "Equals 1 + Gamma(1/4)/Pi." An equation such as "least x > 0 satisfying x^2 =
2*cos(x)" becomes solve(x^2-2*cos(x),?), and "Sum_{k>=1} 1/k!" becomes sum(1/factorial(k),1). The program fit_constants then checks which of them gives the digits, and
puts a number near the solution where the question mark is. special_functions.py has functions such as erf(x), and calculus.py
maxima, minima and shortest segments.

formula_trees.py reads a formula. Here are the names of constants and functions, and the words that entries use for them.
What none of them knows is left out.
"""

import re
from fractions import Fraction
from itertools import chain
from math import comb, factorial, prod

from calculus import extremes, perpendiculars, segments
from formula_trees import CONSTANTS, Unreadable, constant, names_in, polynomial, read_whole, replaced
from oeis_code import trees_in
from oeis_formulas import split_lines
from special_functions import special_function

MOST_SUGGESTIONS = 12  # for one sequence
TOO_LONG = 1500       # characters of an expression
LARGEST_NUMBER = 10 ** 18  # the calculator reads numbers with up to 18 digits

NAMES = {
    "Pi": "pi", "pi": "pi", "PI": "pi", "e": "e", "E": "e", "gamma": "gamma", "Gamma": "gamma", "EulerGamma": "gamma", "Euler": "gamma",
    "phi": "phi", "Phi": "phi", "PHI": "phi", "GoldenRatio": "phi", "tau": "phi", "G": "catalan", "Catalan": "catalan", "K": "catalan", "C": "catalan",
    "A": "glaisher", "Glaisher": "glaisher", "Khinchin": "khinchin", "KhinchinConstant": "khinchin",
}
# Landau and Ramanujan: K = 2^(-1/2) times the product of (1 - 1/p^2)^(-1/2) over the primes p = 3 (mod 4)
NAMES["LandauRamanujan"] = "(product(1/sqrt(1-1/prime(k,3,4)^2),1)/sqrt(2))"

NAMED_SEQUENCES = {796: "pi", 1113: "e", 1620: "gamma", 1622: "phi", 2210: "khinchin", 6752: "catalan", 74962: "glaisher"}
SAME = {"ln": "log", "Log": "log", "Ln": "log", "asin": "arcsin", "acos": "arccos", "atan": "arctan", "asinh": "arcsinh",
        "acosh": "arccosh", "atanh": "arctanh", "acot": "arccot", "asec": "arcsec", "acsc": "arccsc", "cotan": "cot",
        "cosec": "csc", "tg": "tan", "ctg": "cot", "arsinh": "arcsinh", "arcosh": "arccosh", "artanh": "arctanh",
        "argsinh": "arcsinh", "argcosh": "arccosh", "argtanh": "arctanh", "acoth": "arccoth", "arcoth": "arccoth",
        "acsch": "arccsch", "asech": "arcsech", "arcsch": "arccsch", "arsech": "arcsech", "gamma": "Gamma",
        "GAMMA": "Gamma", "Zeta": "zeta", "Cos": "cos", "Sin": "sin", "Tan": "tan", "Cot": "cot", "Sec": "sec", "Csc": "csc",
        "Exp": "exp", "Sqrt": "sqrt", "ArcSin": "arcsin", "ArcCos": "arccos", "ArcTan": "arctan", "ArcSec": "arcsec",
        "ArcCsc": "arccsc", "ArcCot": "arccot", "Arcsin": "arcsin", "Arccos": "arccos", "Arctan": "arctan",
        "ArcSinh": "arcsinh", "ArcCosh": "arccosh", "ArcTanh": "arctanh", "Sinh": "sinh", "Cosh": "cosh", "Tanh": "tanh",
        "zeta_": "zeta", "C": "binomial", "Binomial": "binomial"}
DIRECT = {"exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh", "arcsin", "arccos", "arctan", "arcsinh", "arccosh",
          "arctanh"}
ONE_OVER = {"sec": "cos", "csc": "sin", "cot": "tan", "sech": "cosh", "csch": "sinh", "coth": "tanh"}
OF_ONE_OVER = {"arcsec": "arccos", "arccsc": "arcsin", "arccot": "arctan", "arcsech": "arccosh", "arccsch": "arcsinh",
               "arccoth": "arctanh"}

ONE = "number", 1


# ---- from trees to expressions ----
#
# An expression is (text, rank): 0 for sums, 1 for products and a minus sign, 2 for powers, and 3 for all that needs no
# brackets anywhere

def bracketed(expression, rank):
    text, its_rank = expression
    return text if its_rank >= rank else f"({text})"


def whole(n):
    if abs(n) >= LARGEST_NUMBER:
        if abs(n) >= LARGEST_NUMBER ** 3:
            raise Unreadable("a large number")
        high, low = divmod(abs(n), LARGEST_NUMBER)
        return minus(whole(-n)) if n < 0 else (f"{bracketed(whole(high), 2)}*10^18+{low}", 0)
    return (str(n), 3) if n >= 0 else (str(n), 1)


def fraction(value):
    if value.denominator == 1:
        return whole(value.numerator)
    if max(abs(value.numerator), value.denominator) >= LARGEST_NUMBER:
        raise Unreadable("a large number")
    return f"{value.numerator}/{value.denominator}", 1


def minus(a):
    return f"-{bracketed(a, 2)}", 1


def plus(a, b, sign="+"):
    text = bracketed(b, 1)
    return f"{a[0]}{sign}" + (f"({text})" if text.startswith("-") else text), 0


def times(a, b):
    if "1" in (a[0], b[0]):
        return b if a[0] == "1" else a
    text = bracketed(b, 1)  # a * b / c is the same as a * (b / c)
    return f"{bracketed(a, 1)}*" + (f"({text})" if text.startswith("-") else text), 1


def over(a, b):
    return (a if b[0] == "1" else (f"{bracketed(a, 1)}/{bracketed(b, 2)}", 1))


def call(name, *arguments):
    return f"{name}({','.join(text for text, _ in arguments)})", 3


def rational_power(base, exponent):
    """For a fraction as the exponent, with a root, which is a lot faster than a logarithm"""
    if exponent < 0:
        return over(whole(1), rational_power(base, -exponent))
    top, bottom = exponent.numerator, exponent.denominator
    if max(top, bottom) > 1000:
        raise Unreadable("a large exponent")
    if bottom > 1:
        base = call("sqrt", base) if bottom == 2 else call("cbrt", base) if bottom == 3 else call("root", base, whole(bottom))
    return whole(1) if top == 0 else base if top == 1 else (f"{bracketed(base, 3)}^{top}", 2)


def gamma_at(x):
    """Gamma(x) for a fraction, from Gamma(x + 1) = x Gamma(x), and the calculator does those between 0 and 1"""
    if x.denominator == 1:
        if not 1 <= x <= 19:
            raise Unreadable("Gamma of that number")
        return whole(factorial(int(x) - 1))
    if abs(x) > 12:
        raise Unreadable("a large argument of Gamma")
    factor, at = Fraction(1), x
    while at > 1:
        at -= 1
        factor *= at
    while at < 0:
        factor /= at
        at += 1
    value = call("sqrt", ("pi", 3)) if at == Fraction(1, 2) else call("Gamma", fraction(at))
    return value if factor == 1 else times(fraction(factor), value)


def bernoulli(n):
    numbers = [Fraction(1)]
    for m in range(1, n + 1):
        numbers.append(-sum(comb(m + 1, k) * numbers[k] for k in range(m)) / (m + 1))
    return numbers[n]


def zeta_at(s):
    if s == 1 or not -50 <= s <= 100 or s.denominator > 1000:
        raise Unreadable("zeta of that number")
    if s.denominator != 1:
        return call("zeta", fraction(s))
    s = int(s)
    if s <= 0:
        return fraction(Fraction(-1, 2) if s == 0 else -bernoulli(1 - s) / (1 - s))
    if s == 3:
        return "zeta3", 3
    if s % 2 == 0 and s <= 16:  # Euler: zeta(2k) = (2 pi)^(2k) |B(2k)| / (2 (2k)!)
        factor = abs(bernoulli(s)) * 2 ** (s - 1) / factorial(s)
        if factor.denominator < LARGEST_NUMBER:
            return times(fraction(factor), (f"pi^{s}", 2))
    return call("zeta", whole(s))


def derivative_of_zeta(m, s, a):
    """The m-th derivative of zeta(s,a) in s"""
    arguments = [s]
    if a or m:
        arguments.append(a or whole(1))
    if m:
        arguments.append(whole(m))
    return call("zeta", *arguments)


def zeta_slope_at(s):
    """zeta'(s), from Glaisher's constant A: log(A) = 1/12 - zeta'(-1), and see "glaisher" in constants.cpp for s = 2"""
    if s == 2:
        return "pi^2/6*(gamma+log(2*pi)-12*log(glaisher))", 1
    if s == -1:
        return "1/12-log(glaisher)", 0
    if s == 0:
        return "-log(2*pi)/2", 1
    if s == 1 or not -50 <= s <= 100 or s.denominator > 1000:
        raise Unreadable("the slope of zeta")
    return derivative_of_zeta(1, fraction(s), None)


# Functions of the index of a sum, with the names in the calculator. Some names have several meanings, and fit_constants finds
# out if this is the right one.
OF_INDEX = {"Fibonacci": "Fibonacci", "fibonacci": "Fibonacci", "F": "Fibonacci", "Fib": "Fibonacci", "fib": "Fibonacci",
            "A000045": "Fibonacci", "Lucas": "Lucas", "LucasL": "Lucas", "L": "Lucas", "A000032": "Lucas", "prime": "prime",
            "Prime": "prime", "p": "prime", "A000040": "prime", "mu": "mu", "MoebiusMu": "mu", "moebius": "mu", "A008683": "mu",
            "phi": "totient", "EulerPhi": "totient", "eulerphi": "totient", "A000010": "totient", "tau": "tau", "d": "tau",
            "A000005": "tau", "sigma": "sigma", "A000203": "sigma", "A000142": "factorial", "zeta": "zeta", "Zeta": "zeta",
            "pi": "primepi", "Pi": "primepi", "PrimePi": "primepi", "primepi": "primepi", "A000720": "primepi",
            "lambda": "lambda", "A008836": "lambda", "H": "harmonic", "HarmonicNumber": "harmonic", "harmonic": "harmonic"}


def double_factorial(tree, index):
    """n!! for n = 2 k + b"""
    b, a = polynomial(tree, index) if len(polynomial(tree, index) or ()) == 2 else (0, 0)
    if a != 2 or b.denominator != 1:
        raise Unreadable("a double factorial")
    half = "+", ("name", index), ("number", (b + 1) // 2)  # m, for (2 m)!! or (2 m - 1)!!
    even = "*", ("^", ("number", 2), half), ("factorial", half)
    return even if b % 2 == 0 else ("/", ("factorial", ("*", ("number", 2), half)), even)


# The sequences of the primes p = a (mod q) that entries use, as (a, q)
PRIME_CLASSES = {"A002144": (1, 4), "A002145": (3, 4), "A002476": (1, 6), "A007528": (5, 6), "A003627": (2, 3)}

ELLIPTIC = {"K": "EllipticK", "E": "EllipticE", "EllipticK": "EllipticK", "EllipticE": "EllipticE"}


class Writer:
    index = None  # of the sum that this is in
    modulus = None  # if K(x) and E(x) are elliptic integrals: True if x is the modulus, and False if it is its square

    def __init__(self, names, known, unknown=None):
        self.names, self.known = names, known  # what letters stand for, as trees, and {A-number: expression}
        self.unknown = unknown  # the letter that an equation is for

    def write(self, tree):
        if (value := constant(tree)) is not None:
            return fraction(value)
        kind = tree[0]
        if kind == "name":
            return self.name(tree[1])
        if kind == "negative":
            return minus(self.write(tree[1]))
        if kind == "+":
            return plus(self.write(tree[1]), self.write(tree[2]))
        if kind == "-":
            a, b = self.write(tree[1]), self.write(tree[2])
            return plus(a, (bracketed(b, 1), 1), "-")
        if kind == "*":
            return times(self.write(tree[1]), self.write(tree[2]))
        if kind == "/":
            return over(self.write(tree[1]), self.write(tree[2]))
        if kind == "^":
            return self.power(tree[1], tree[2])
        if kind == "factorial":
            return call("factorial", self.write(tree[1])) if self.has_index(tree[1]) else gamma_at(self.number(tree[1]) + 1)
        if kind == "call":
            return self.call(tree[1], tree[2])
        if kind in ("sum", "product"):
            return self.series(*tree)
        if kind == "solve":
            return self.solve(*tree[1:])
        if kind == "expression":  # one that is written already
            return tree[1], 3
        raise Unreadable("something else")

    def has_index(self, tree):
        return self.index is not None and self.index in names_in(tree)

    def series(self, kind, index, first, last, term):
        """An infinite sum or product"""
        start = first and constant(first)
        if last is not None or start is None or start.denominator != 1 or not 0 <= start < 1000:
            raise Unreadable(f"a {kind} with other bounds")
        if self.has_index(term):
            raise Unreadable("a sum in a sum")
        inside = self.inside(without=index)
        inside.index = index
        text, _ = inside.write(term)
        return f"{kind}({text},{start})", 3

    def solve(self, equation, unknown, start):
        if self.unknown is not None or self.index is not None:
            raise Unreadable("an equation in a sum or in another equation")
        return f"solve({self.inside(unknown=unknown).write(equation)[0]},{start})", 3

    def inside(self, without=None, unknown=None):
        """A writer for a part of the expression, that doesn't know one of the letters"""
        names = {name: tree for name, tree in self.names.items() if name not in (without, unknown)}
        writer = Writer(names, self.known, unknown or self.unknown)
        writer.modulus = self.modulus
        return writer

    def of_index(self, name, arguments):
        """A function of the index of a sum, or None"""
        if name in ("binomial", "Binomial", "C") and len(arguments) == 2:
            n, k = arguments
            return self.write(("/", ("factorial", n), ("*", ("factorial", k), ("factorial", ("-", n, k)))))
        if len(arguments) == 2 and name in ("H", "HarmonicNumber", "sigma"):
            return call(OF_INDEX[name], self.write(arguments[0]), self.write(arguments[1]))
        if match := re.fullmatch(r"sigma_(\d+)", name):
            return call("sigma", self.write(arguments[0]), whole(int(match[1])))
        if name == "prime" and len(arguments) == 3:  # the k-th prime p = a (mod q), from formula_trees.py
            return call("prime", *map(self.write, arguments))
        if len(arguments) != 1:
            return None
        if name in PRIME_CLASSES:  # the k-th prime of a class
            return call("prime", self.write(arguments[0]), *map(whole, PRIME_CLASSES[name]))
        if name == "double_factorial":
            return self.write(double_factorial(arguments[0], self.index))
        if name in ("Gamma", "GAMMA"):
            return self.write(("factorial", ("-", arguments[0], ("number", 1))))
        return call(OF_INDEX[name], self.write(arguments[0])) if name in OF_INDEX else None

    def number(self, tree):
        value = constant(tree)
        if value is None:
            raise Unreadable("a function that is only known for fractions")
        return value

    def name(self, name):
        if name == self.index:
            return "k", 3
        if name == self.unknown:
            return "x", 3
        if name in self.names:
            return self.inside(without=name).write(self.names[name])
        if name in NAMES:
            return NAMES[name], 3
        if re.fullmatch(r"A\d{6}", name):
            if expression := NAMED_SEQUENCES.get(int(name[1:])) or self.known.get(int(name[1:])):
                return expression, 3 if re.fullmatch(r"\w+(\([^()]*\))?", expression) else 0
            raise Unreadable("another sequence")
        raise Unreadable(f"the name {name}")

    def power(self, base, exponent):
        value = constant(exponent)
        if base in (("name", "e"), ("name", "E")) and value is None:
            return call("exp", self.write(exponent))
        if value is not None:
            return rational_power(self.write(base), value)
        return f"{bracketed(self.write(base), 3)}^{bracketed(self.write(exponent), 3)}", 2

    def exact_number(self, name, arguments):
        """Bernoulli numbers B(n) and harmonic numbers H(n) or H(n, r) as fractions, or None"""
        values = [constant(x) for x in arguments]
        if any(value is None or value.denominator != 1 for value in values):
            return None
        n, r = int(values[0]), int(values[1]) if len(values) == 2 else 1
        if name in ("BernoulliB", "Bernoulli", "bernfrac") and len(values) == 1 and 0 <= n <= 500:
            return fraction(bernoulli(n))
        if name in ("HarmonicNumber", "Harmonic") and len(values) in (1, 2) and 0 <= n <= 5000 and 1 <= r <= 20:
            return fraction(sum((Fraction(1, k ** r) for k in range(1, n + 1)), start=Fraction(0)))
        return None

    def zeta_function(self, name, arguments):
        """zeta(s), zeta(s, a), their derivatives in s, and others that come from them; or None"""
        values = [constant(x) for x in arguments]
        written = lambda i: fraction(values[i]) if values[i] is not None else self.write(arguments[i])
        if match := re.fullmatch(r"(?:zeta|Zeta|RiemannZeta|HurwitzZeta|zetahurwitz)('*)", name):
            m = len(match[1])
            if name == "zetahurwitz" and len(arguments) == 3 and values[2] is not None:
                m = int(values[2])
            if len(arguments) == 1 and m <= 1 and values[0] is not None:
                return zeta_slope_at(values[0]) if m else zeta_at(values[0])
            if len(arguments) == 1:
                return derivative_of_zeta(m, written(0), None)
            if m == 0 and values[1] is not None and values[0] is not None and values[0].denominator == 1 and values[0] > 1:
                return None  # a sum of fractions is faster
            return derivative_of_zeta(m, written(0), written(1))
        if match := re.fullmatch(r"(?:StieltjesGamma|Stieltjes|stieltjes)(?:_(\d+))?|gamma_(\d+)", name):
            index = match[1] or match[2]
            return call("stieltjes", *([whole(int(index))] if index else []), *map(written, range(len(arguments))))
        if name in ("lfun", "KroneckerL") and len(arguments) in (2, 3) and values[0] is not None:
            return call("L", *map(written, range(len(arguments))))
        if name in ("DirichletBeta", "beta", "Beta") and len(arguments) == 1:
            return call("L", whole(-4), written(0))
        if name in ("DirichletEta", "eta") and len(arguments) == 1:
            return self.write(("*", ("-", ("number", 1), ("^", ("number", 2), ("-", ("number", 1), arguments[0]))),
                               ("call", "zeta", arguments)))
        if name in ("BarnesG", "LogBarnesG", "G") and len(arguments) == 1 and values[0] is not None and 0 < values[0] < 20:
            return self.barnes(values[0], name == "LogBarnesG")
        return None

    def barnes(self, z, logarithm):
        """Adamchik: log G(1 + z) = z log(Gamma(z)) + zeta'(-1) - zeta'(-1, z), and G(1 + z) = Gamma(z) G(z)"""
        factors = []
        while z > 1:
            z -= 1
            factors.append(gamma_at(z))
        value = whole(0) if z == 1 else (f"({fraction(z - 1)[0]})*log({gamma_at(z)[0]})+1/12-log(glaisher)-zeta(-1,{fraction(z)[0]},1)", 0)
        if logarithm:
            for factor in factors:
                value = plus(value, call("log", factor))
            return value
        result = call("exp", value) if z != 1 else whole(1)
        for factor in factors:
            result = times(result, factor)
        return result

    def call(self, name, arguments):
        if any(map(self.has_index, arguments)):
            sequence = self.names.get(name, ("",))
            of_index = self.of_index(name, arguments) if name not in self.names else None
            if sequence[0] == "name":  # mu(k), where mu is the sequence A008683
                of_index = self.of_index(sequence[1], arguments) or self.of_index(name, arguments)
            if of_index:
                return of_index
        if self.modulus is not None and name in ELLIPTIC and len(arguments) == 1:
            m = ("^", arguments[0], ("number", 2)) if self.modulus else arguments[0]
            return self.write(special_function(ELLIPTIC[name], [m]))
        if name == self.index or name == self.unknown or name in self.names or name in CONSTANTS - {"gamma"} or name in ("phi", "Phi", "tau"):  # e(1+x) is a product
            if len(arguments) == 1:
                return times(self.name(name), (bracketed(self.write(arguments[0]), 2), 3))
        name = SAME.get(name, name)
        if name == "binomial" and len(arguments) == 2:
            n, k = map(self.number, arguments)
            if k.denominator == 1 and 0 <= k <= 100:
                return fraction(prod(((n - i) / (i + 1) for i in range(int(k))), start=Fraction(1)))
            raise Unreadable("a binomial coefficient")
        if match := re.fullmatch(r"[Ll]og_?(\d+)", name):
            return over(call("log", self.write(arguments[0])), call("log", whole(int(match[1]))))
        if (value := self.exact_number(name, arguments)) is not None:
            return value
        if name == "root" and len(arguments) == 3 and arguments[1][0] == "name":  # from oeis_code.py
            start = constant(arguments[2])
            if start is None or abs(start) > 10 ** 6:
                raise Unreadable("an equation without a number to start at")
            return self.solve(arguments[0], arguments[1][1], f"{float(start):.12g}")
        if (value := self.zeta_function(name, arguments)) is not None:
            return value
        if (as_sum := special_function(name, arguments)) is not None:
            return self.write(as_sum)
        if len(arguments) != 1:
            raise Unreadable(f"the function {name} of {len(arguments)}")
        x = arguments[0]
        if name == "Gamma":
            return gamma_at(self.number(x))
        if name == "zeta":
            return zeta_at(self.number(x))
        if name in ("primezeta", "P") and (s := self.number(x)).denominator == 1 and 2 <= s <= 100:
            return f"sum(1/prime(k)^{s},1)", 3
        if name == "sqrt":
            return rational_power(self.write(x), Fraction(1, 2))
        if name in ("cbrt", "cuberoot"):
            return rational_power(self.write(x), Fraction(1, 3))
        if name == "exp" and (value := constant(x)) is not None:
            return rational_power(("e", 3), value) if max(abs(value.numerator), value.denominator) <= 100 else call(
                "exp", fraction(value))
        if name in DIRECT:
            return call(name, self.write(x))
        if name in ONE_OVER:
            return over(whole(1), call(ONE_OVER[name], self.write(x)))
        if name in OF_ONE_OVER:
            return call(OF_ONE_OVER[name], over(whole(1), self.write(x)))
        if name in ("lgamma", "lngamma", "LogGamma"):
            return call("log", gamma_at(self.number(x)))
        raise Unreadable(f"the function {name}")


# ---- from words to formulas ----

BASES = {"decimal": 10, "binary": 2, "ternary": 3, "quaternary": 4, "octal": 8, "hexadecimal": 16, "duodecimal": 12}
START = re.compile(r"(?:(?P<base>decimal|binary|ternary|quaternary|octal|hexadecimal|duodecimal|base[- ](?P<number>\d+)) "
                   r"(?:expansion|representation|digits?|approximation)s? (?:of|for|to)|expansion of|"
                   r"digits of(?: the)?(?: decimal expansion of)?) +", re.IGNORECASE)
IN_BASE = re.compile(r",? (?:in|to) base[- ](\d+)\b")
OTHER_KIND = re.compile(r"continued fraction|engel|pierce|egyptian|\bruns?\b|positions?\b", re.IGNORECASE)
ROOTS = {"square": 2, "cube": 3, "cubic": 3, "third": 3, "fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8,
         "ninth": 9, "tenth": 10, "eleventh": 11, "twelfth": 12}
VALUE = r"((?:\w+ *)?\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\)(?:\^\d+)?|[A-Za-z0-9]+(?:/\d+)?(?!\w)(?! *\())"
WORDS = [(re.compile(pattern, re.IGNORECASE), written) for pattern, written in [
    (r"\bEuler(?:-Mascheroni)?(?:'s)? constant(?: \(or Euler-Mascheroni constant\))?(?:,? \(?gamma\)?)?", "gamma"),
    (r"(\(1 ?\+ ?sqrt\(5\)\)/2)(?: is|,| =)? \(?(?:the )?golden (?:ratio|mean|section|number)(?:,? \(?A001622\)?)?\)?", r"\1"),
    (r"\b(?:the )?golden (?:ratio|mean|section|number)(?:,? \(?(?:phi|tau)\)?)?(?:,? =? ?\(1 ?\+ ?sqrt\(5\)\)/2)?", "phi"),
    (r"\bCatalan's constant,? (?=L\(2, ?chi)", ""),  # Catalan's constant L(2, chi4) is one constant with two names
    (r"\bCatalan's constant(?:,? \(?G\)?)?", "Catalan"),
    (r"\b(?:the )?Landau-Ramanujan constant(?:,? \(?(?:K|A064533)\)?)?", "LandauRamanujan"),
    (r"\b(?:the )?Glaisher(?:-Kinkelin)?(?:'s)? constant(?:,? \(?A\)?)?", "Glaisher"),
    (r"\bKhin?tchin(?:e)?'s constant|\bKhinchin's constant", "Khinchin"),
    (r"\bApery's constant|\bApéry's constant", "zeta(3)"),
    # L(1, chi_{-4}) and its derivative L'(1, chi_{-4}), for the character kronecker(-4, .)
    (r"\bL('*)\((\d+(?:/\d+)?), ?chi_\{?(-?\d+)\}?\)", lambda m: f"lfun({m[3]},{m[2]},{len(m[1])})"),
    # chi3 and chi4, without a _, are the only characters mod 3 and mod 4 that aren't 1 everywhere
    (r"\bL('*)\((\d+(?:/\d+)?), ?chi([34])\)", lambda m: f"lfun(-{m[3]},{m[2]},{len(m[1])})"),
    (rf"\b(?:the )?({'|'.join(ROOTS)}|\d+(?:st|nd|rd|th)) root of {VALUE}",
     lambda m: f"({m[2]})^(1/{ROOTS.get(m[1].lower()) or int(re.match(r'[0-9]+', m[1])[0])})"),
    (rf"\b(?:the )?(?:base[- ]10 (?:logarithm|log) of|common logarithm of|logarithm to(?: the)? base 10 of) {VALUE}", r"(log(\1)/log(10))"),
    (rf"\b(?:the )?(?:base[- ]2 (?:logarithm|log) of|logarithm to(?: the)? base 2 of) {VALUE}", r"(log(\1)/log(2))"),
    (rf"\b(?:the )?(?:natural )?log(?:arithm)? of {VALUE}(?! to)", r"log(\1)"),
    (r"\b(\d+(?:/\d+)?|\([^()]*\)) degrees?\b", r"((\1)*Pi/180)"),
    *[(rf"\b(?:the )?{word} of(?: an? angle of)? {VALUE}", rf"{function}(\1)") for word, function in [
        ("(?:hyperbolic sine|sinh)", "sinh"), ("(?:hyperbolic cosine|cosh)", "cosh"),
        ("(?:hyperbolic tangent|tanh)", "tanh"), ("(?:hyperbolic secant|sech)", "sech"),
        ("(?:hyperbolic cosecant|csch)", "csch"), ("(?:hyperbolic cotangent|coth)", "coth"),
        ("(?:arc|inverse )(?:sine|sin)", "arcsin"), ("(?:arc|inverse )(?:cosine|cos)", "arccos"),
        ("(?:arc|inverse )(?:tangent|tan)", "arctan"), ("cosine", "cos"), ("sine", "sin"), ("cotangent", "cot"),
        ("tangent", "tan"), ("cosecant", "csc"), ("secant", "sec")]],
    (rf"\b(?:the )?(?:reciprocal|inverse) of {VALUE}", r"(1/(\1))"),
    (rf"\b(?:the )?square of {VALUE}", r"(\1)^2"),
    (rf"\b(?:the )?cube of {VALUE}", r"(\1)^3"),
    (rf"\b(\w+|\([^()]*\)) times (?=\w|\()", r"\1*"),
    (r"(?<=[\w)]) divided by (?=\w|\()", "/"), (r"(?<=[\w)]) minus (?=\w|\()", " - "), (r"(?<=[\w)]) plus (?=\w|\()", " + "),
    (rf"\b(\w+|\([^()]*\)) squared\b", r"\1^2"), (rf"\b(\w+|\([^()]*\)) cubed\b", r"\1^3"),
    (r"\b(cos|sin|tan|cot|sec|csc)\^(\d)\(([^()]*(?:\([^()]*\)[^()]*)*)\)", r"\1(\3)^\2"),
    (r"\b[Ll]og_(\d+) +\(", r"log_\1("), (r"\b[Ll]og_(\d+) (\d+)\b", r"log_\1(\2)"), (r"\b[Ll]og_\{(\d+)\} *\(", r"log_\1("),
    (r"\b(zeta|Gamma) (?=\(\d)", r"\1"),
]]
def of_class(match):
    a, q = PRIME_CLASSES.get(match[1], (None, None))
    return f"_{{p prime, p == {a} (mod {q})}}" if a else match[0]


# All ways to write a set of primes become {p prime}, {p prime >= 5} or {p prime, p == 1, 3 (mod 8)}
CLASS = r"(?:==|=|≡|is congruent to|congruent to) ?(\d+(?: ?,? ?(?:and |or )?\d+)*) ?\(? ?mod(?:ulo)? ?(\d+) ?\)?"
PRIMES = [(re.compile(pattern, re.IGNORECASE), written) for pattern, written in [
    (r"_ ?[({] ?(?:primes? p|p ?,? ?(?:is )?(?:an? )?primes?) ?,? ?(?:p ?)?" + CLASS + r" ?[)}]", r"_{p prime, p == \1 (mod \2)}"),
    (r"_ ?[({] ?p ?" + CLASS + r" ?,? ?(?:p ?)?(?:is )?(?:an? )?primes? ?[)}]", r"_{p prime, p == \1 (mod \2)}"),
    (r"_ ?[({] ?p ?(?:in|∈) ?(A\d{6}) ?[)}]", of_class),
    (r"^(.*?)\bsum (?:of )?([^_{}]*?\bp\b[^_{}]*?),? over (?:all |the )*primes(?: p)? ?" + CLASS, r"\1Sum_{p prime, p == \3 (mod \4)} (\2)"),
    (r"_ ?[({] ?(?:all )?primes? ?p ?((?:>=|>) ?\d+)? ?[)}]", r"_{p prime \1}"),
    (r"_ ?[({] ?p ?(?:=|:|is|in)? ?(?:an? |the )?primes? ?,? ?p? ?((?:>=|>) ?\d+)? ?[)}]", r"_{p prime \1}"),
    (r"_ ?[({] ?(?:p odd primes?|odd primes? p) ?[)}]", "_{p prime > 2}"),
    (r"_ ?(?:\{p\}|p\b)(?=.* over (?:all |the )*primes\b)", "_{p prime}"),
    (r"^(.*?)\bsum (?:of )?([^_{}]*?\bp\b[^_{}]*?),? over (?:all |the )*primes(?: p)?(?: ?= ?[0-9, .]+)?[. ]*$", r"\1Sum_{p prime} (\2)"),
    (r"\b(?:the )?prime zeta function at (\d+)", r"primezeta(\1)"),
]]
FILLER = re.compile(r"^(?:(?:the|a|this|that|constant|number|numbers|value|real|positive|negative|irrational|transcendental|"
                    r"generalized|hypergeometric|function|limit|ratio|quantity|expression|equals?|is|:|=|c|x|r)(?: of(?= )|,|:)? +)+(?=\S)", re.IGNORECASE)
NAMED = re.compile(r'^.*?(?:\bconstant|")(?:,|:| =)? +(?=[\w(])')  # Buffon's constant 2/Pi
WHERE = re.compile(r"\b(?:where|with|and|for|here|if|case|at)\b *", re.IGNORECASE)
DEFINITION = re.compile(r"\b([A-Za-z]\w*) *= *")
# t is the constant A058265, and t is the largest root of
A_NUMBER = re.compile(r"\b([A-Za-z]\w*) (?:is|=|denotes)(?= )(?:(?! is | are | and | where )[^;])*?\b(A\d{6})\b")
A_ROOT = re.compile(r"\b([A-Za-z]\w*) (?:is|=)(?: -?[\d.]+| \(A\d{6}\)| is)*(?: an?| the)?(?: [\w-]+)*? "
                    r"(?=(?:root|zero|solution)s? )")
# K is the Landau-Ramanujan constant, after in_symbols has written it as LandauRamanujan
A_CONSTANT = re.compile(r"\b([A-Za-z]\w*) (?:is|=|denotes)(?: the)? (LandauRamanujan|Catalan|Glaisher|Khinchin)\b")
SIGNED = re.compile(r"\s*(-|\[|\() *_[A-Z][^_]*_.*$")
EQUALS = re.compile(r"^ *(?:This (?:constant |number |sequence )?|(?:The )?(?:constant|number|value) (?:is )?|a |c |x |C |A\d{6} )?"
                    r"(?:Equals|equals|is equal to|equal to|also equals|=|is)(?: to)?:? +|^ *(?:Also|Or),? (?:equals?|=) +|"
                    r"^ *(?:Closed form|Exact value|Explicit(?: formula| form)?)(?: is)?:? +|^ *[A-Za-z]\w* = +|"
                    r"^ *(?:log ?\()?[A-Z]\w*\(\d+\)\)? = +")  # A(6) = or log(A(7)) =, for the constant A(6)


NO_BRACKETS = re.compile(r"(Product_\{[^{}]*\}) *(1 ?[-+][^=]*?)[ .]*")  # Product_{k>=0} 1-1/2^k, for all of it


# These comments say what the constant is, as a formula does.
OWN_COMMENT = re.compile(r"^%C( A\d+ (?:The minimal polynomial of this|This constant (?:equals|is the)|(?:Also )?[Ee]quals) )", re.MULTILINE)


def in_symbols(text):
    text = re.sub(r",? *[(\[]negated[)\]]|, negated|(?<=[\w)}]) negated\b", "", re.sub(r"\s+", " ", text))  # the digits have no sign
    for pattern, written in PRIMES:
        text = pattern.sub(written, text)
    for _ in range(3):  # square root of the golden ratio
        before = text
        for pattern, written in WORDS:
            text = pattern.sub(written, text)
        if text == before:
            break
    return text


def definitions_in(line, unknown=()):
    """{name: tree} for "where phi = (1+sqrt(5))/2 and k = 7" """
    found = {}
    where = WHERE.search(line)
    for match in DEFINITION.finditer(line, where.end()) if where else ():
        if match[1] not in found and match[1] not in unknown and match[1] not in ("Pi", "e", "pi"):
            try:
                found[match[1]] = read_whole(line[match.end():])[0]
            except (Unreadable, RecursionError):
                pass
    for match in A_ROOT.finditer(line, where.end()) if where else ():
        if match[1] not in found and match[1] not in ("Pi", "pi"):
            for expression, _ in equations(line[match.end():], {}, {}):
                if expression:
                    found[match[1]] = "expression", expression
                break
    for match in A_NUMBER.finditer(line, where.end()) if where else ():
        if match[1] not in found and match[1] not in ("Pi", "e", "pi"):
            found[match[1]] = "name", match[2]
    for match in A_CONSTANT.finditer(line, where.end()) if where else ():
        if match[1] not in found and match[1] not in ("Pi", "e", "pi"):
            found[match[1]] = "name", match[2]
    return {name: tree for name, tree in found.items() if replaced(tree, ("name", name), ONE) == tree}


def sides(text):
    """The trees between equal signs. One that can't be read ends it, but not if another one follows."""
    while text:
        try:
            tree, rest = read_whole(text)
            yield tree
            following = re.match(r"\s*=(?!=)", rest)
            text = rest[following.end():] if following else ""
        except (Unreadable, RecursionError) as problem:
            yield str(problem) or "too many brackets"
            following = re.search(r"(?<![<>=!{\w]) = (?!=)", text)
            text = text[following.end():] if following else ""


# ---- equations ----

EQUATION = re.compile(
    r"\b(?:satisf(?:ying|ies|y)|having|such that|(?:roots?|zeros?|solutions?|root \w|solution \w|zero \w)(?: \w+)?(?: [<>=] ?[\w/.*-]+| in \([^()]*\))? (?:of|to|for)|"
    r"fixed point of|minimal polynomial(?: of [^:=]{1,40}?)?(?: is|:| =)|solves|defined by|given by|where|equations?)"
    r"(?: (?:the|this|its|an?(?! *[-=*/^+])|cubic|quartic|quintic|sextic|septic|polynomial|equation|transcendental|function|identity|"
    r"trigonometric|algebraic|irreducible|minimal|following|is|real|positive|negative|unique|smallest|largest))*:? +"
    r"(?:[-\w/.*]+ <=? \w <=? [-\w/.*]+ and )?", re.IGNORECASE)
# Problems as equations: an arc s of the unit circle and its chord c, the segments that a chord cuts off, and lines that are
# perpendicular to y = sin(x)
PROBLEMS = [(re.compile(pattern), written) for pattern, written in [
    (r"solution s of s/c = (.*?), where s = arclength and c = chord length.*", r"solution of x/(2*sin(x/2)) = \1"),
    (r"solution c of s/c = (.*?), where s = arclength and c = chord length.*", r"solution of 2*arcsin(x/2)/x = \1"),
    (r"arclength on the unit circle such that the corresponding chord separates the interior into segments having (\S+) = "
     r"ratio of segment areas.*", r"solution of (2*Pi-x+sin(x))/(x-sin(x)) = \1"),
    (r"number u such that the line normal to the graph of y = sin x at \(u, sin u\) passes through \((.*?),0\).*",
     r"solution of x-\1+sin(x)*cos(x) = 0"),
    (r"fixed points? of the (sin|tan)hc function", r"solution of \1h(x)/x = x"),
]]


def unknown_in(tree, names):
    """The letter that an equation is for: the only one that isn't known, or x"""
    letters = {name for name in names_in(tree) if len(name) == 1 and name not in names}
    strangers = {name for name in letters if name not in NAMES and name not in CONSTANTS}
    for found in (strangers, letters & {"x"}, letters - {"e", "E"}):
        if len(found) == 1:
            return found.pop()
    raise Unreadable("no equation for one letter")


def equations(line, names, known):
    """Expressions such as solve(x^2-2,?), or what is wrong"""
    for pattern, written in PROBLEMS:
        line = pattern.sub(written, line)
    for match in EQUATION.finditer(line):
        try:
            tree, rest = read_whole(line[match.end():])
            if equals := re.match(r"\s*=(?!=)", rest):
                other, rest = read_whole(rest[equals.end():])
                tree = tree if other == ("number", 0) else ("-", tree, other)
            unknown = unknown_in(tree, names)
            if match[0].lower().startswith("fixed point"):
                tree = "-", tree, ("name", unknown)
            text, _ = Writer(names, known, unknown).write(tree)
            if not re.search(r"\bx\b", text) or text == "x":
                raise Unreadable(f"an equation without {unknown}")
            yield f"solve({text},?)", None
        except (Unreadable, RecursionError, ZeroDivisionError) as problem:
            yield None, f"an equation, {problem}"


def lines_of(text):
    """(base, [the parts of the entry that can say what the constant is], [the name and formulas]), or None if it isn't
    about digits"""
    # What a constant is used for says nothing about its value, even if that is a conjecture. A "where" after it does.
    text = re.sub(r"^(%N .*?), a constant related to .*?(, where .*)?$", lambda m: m[1] + (m[2] or "."), text, flags=re.MULTILINE)
    text = OWN_COMMENT.sub(r"%F\1", text)
    facts, _, _ = split_lines(text)
    if not facts:
        return None
    name, others = facts[0], facts[1:]
    start = START.search(name)
    if not re.search(rf"^%N A\d+ {re.escape(name[:20])}", text, re.MULTILINE) or OTHER_KIND.search(name[:40]):
        return None
    base = 10
    if start:
        base = int(start["number"]) if start["number"] else BASES.get((start["base"] or "decimal").lower(), 10)
        if match := IN_BASE.search(name):
            base, name = int(match[1]), name[:match.start()] + name[match.end():]
        name = name[start.end():]
    says_digits = start and start.start() < 40
    is_constant = says_digits or re.search(r"^%K A\d+ .*\bcons\b", text, re.MULTILINE)
    lines, all_lines = [name] if says_digits else [], [name, *others] if is_constant else []
    if start and (inside := re.search(r"(?:[,;:]| i\.e\.,?| that is,?| or| namely| \() *(?:i\.e\.,? *|or |namely |equal to |= *)?(?=\S+)", name)):
        lines.append(name[inside.end():])
    for line in others:
        if match := EQUALS.match(line):
            lines.append(line[match.end():])
    return base, lines, all_lines


def euler_product(c):
    """product(1-1/c^k,1), from the pentagonal number theorem"""
    return f"(1+sum((-1)^k*({c}^k+1)/{c}^(k*(3*k+1)/2),1))"


# Infinite sums and products whose terms get as small as 1/c^k, with others that are equal, but whose terms get as small as
# 1/c^(k^2). So 10,000 digits need about 150 terms instead of 20,000. The first is by Clausen: both count the divisors of n.
FASTER = [(re.compile(pattern), written) for pattern, written in [
    (r"sum\((\d+)/\((\d+)\^k-1\),1\)", lambda m: f"sum({m[1]}*({m[2]}^k+1)/(({m[2]}^k-1)*{m[2]}^(k^2)),1)"),
    (r"sum\((tau)\(k\)/(\d+)\^k,1\)", lambda m: f"sum(({m[2]}^k+1)/(({m[2]}^k-1)*{m[2]}^(k^2)),1)"),
    (r"product\(1-1/(\d+)\^k,1\)", lambda m: euler_product(m[1])),
    (r"product\(1/\(1-1/(\d+)\^k\),1\)", lambda m: f"(1/{euler_product(m[1])})"),
    # 1 + x = (1 - x^2) / (1 - x), and for k = 0 it is 2
    (r"product\(1\+1/(\d+)\^k,([01])\)", lambda m: f"({2 - int(m[2])}*{euler_product(int(m[1]) ** 2)}/{euler_product(m[1])})"),
]]


def faster(expression):
    for pattern, written in FASTER:
        expression = pattern.sub(written, expression)
    return expression


def has_series(expression):
    return re.search(r"\b(sum|product)\(", expression) is not None


def suggestions(text, known):
    """(base, [expressions], why there are no more)"""
    base, lines, all_lines = lines_of(text) or (10, [], [])
    found, problems = expressions_in(lines, all_lines if base == 10 else [], known)
    if lines or all_lines:
        for tree, names in trees_in(text):
            for expression, problem in with_functions(tree, names, known):
                if problem or len(expression) > TOO_LONG:
                    problems.append(problem or "a long expression")
                elif expression not in found and not re.fullmatch(r"-?\d+(/\d+)?|\w+", expression):
                    found.append(expression)
    found.sort(key=has_series)  # the slowest ones last
    return base, found[:MOST_SUGGESTIONS], problems


def with_functions(tree, names, known):
    """The ways to read K(x) and E(x), and then everything else"""
    elliptic = names_in(tree) & set(ELLIPTIC)
    for modulus in ([True, False] if elliptic else []) + [None]:
        writer = Writer(names, known)
        writer.modulus = modulus
        try:
            yield faster(writer.write(tree)[0]), None
        except (Unreadable, RecursionError, ZeroDivisionError) as problem:
            yield None, str(problem) or "it is too deep"


def expressions_in(lines, with_equations, known):
    """([expressions], why there are no more), from lines that say what a constant is, and others that can have an equation
    for it"""
    found, problems = [], []
    of_all = definitions_in(in_symbols(SIGNED.sub("", lines[0]))) if lines else {}  # those in the name
    for line in lines:
        line = in_symbols(SIGNED.sub("", line))
        names = of_all | definitions_in(line)
        starts = [line]
        if FILLER.match(line):
            starts.append(FILLER.sub("", line))
        if NAMED.match(line):
            starts.append(NAMED.sub("", line))
        if match := NO_BRACKETS.fullmatch(line):
            starts = [f"{match[1]} ({match[2]})"]
        for start in starts:
            for tree in sides(start.strip()):
                if isinstance(tree, str):
                    problems.append(tree)
                    continue
                if tree[0] == "call" and tree[1] in ("abs", "Abs") and len(tree[2]) == 1:  # the digits have no sign
                    tree = tree[2][0]
                for expression, problem in with_functions(tree, names, known):
                    if problem or len(expression) > TOO_LONG:
                        problems.append(problem or "a long expression")
                    elif expression not in found and not re.fullmatch(r"-?\d+", expression):
                        found.append(expression)
    for line in with_equations:
        line = in_symbols(SIGNED.sub("", line))
        for tree in chain(extremes(line), perpendiculars(line), segments(line, definitions_in(line))):
            for expression, problem in with_functions(tree, definitions_in(line), known):
                if problem or len(expression) > TOO_LONG:
                    problems.append(f"calculus, {problem or 'a long expression'}")
                elif expression not in found:
                    found.append(expression)
        for expression, problem in equations(line, definitions_in(line), known):
            if problem:
                problems.append(problem)
            elif expression not in found and len(expression) <= TOO_LONG:
                found.append(expression)
    return found, problems
