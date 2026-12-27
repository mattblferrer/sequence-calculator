"""Special functions as sums that src/native/constants.hpp knows, such as erf(x) = 2/sqrt(Pi) * Sum_{k>=0} (-1)^k
x^(2k+1) / (k! (2k+1)). For oeis_constants.py.

special_function(name, arguments) gets the arguments as trees of formula_trees.py, and gives a tree, or None if it doesn't
know the name. Next to the kinds of formula_trees.py, there is
  ("solve", tree, "x", "0.567")   the x near 0.567 where the tree is 0
"""

import math
from fractions import Fraction

from formula_trees import Unreadable, constant, parts_of

INDEX = "the index"  # not a name in any formula
K = "name", INDEX
PI, GAMMA = ("name", "Pi"), ("name", "gamma")
VALUES = {"Pi": math.pi, "pi": math.pi, "e": math.e, "E": math.e, "gamma": 0.5772156649015329, "phi": (1 + math.sqrt(5)) / 2}
FUNCTIONS = {name: getattr(math, name) for name in ("sqrt", "exp", "log", "sin", "cos", "tan", "sinh", "cosh", "tanh")}


def number(n):
    n = Fraction(n)
    if n < 0:
        return "negative", number(-n)
    return ("number", n.numerator) if n.denominator == 1 else ("/", ("number", n.numerator), ("number", n.denominator))


def tree(kind, first, *others):
    """tree("*", 2, PI, x) for 2 * Pi * x, with whole numbers and fractions as they are"""
    result = first if isinstance(first, tuple) else number(first)
    for other in others:
        result = kind, result, other if isinstance(other, tuple) else number(other)
    return result


def times(*factors):
    return tree("*", *factors)


def plus(*terms):
    return tree("+", *terms)


def over(a, b):
    return tree("/", a, b)


def power(a, b):
    return tree("^", a, b)


def call(name, x):
    return "call", name, [x if isinstance(x, tuple) else number(x)]


def fact(x):
    return "factorial", x if isinstance(x, tuple) else number(x)


def series(term, start=0):
    return "sum", INDEX, number(start), None, term


def about(x):
    """The value of a tree as a float, or None if it has something that isn't known here"""
    if (value := constant(x)) is not None:
        return float(value)
    parts = [about(part) for part in parts_of(x)]
    if x[0] == "name":
        return VALUES.get(x[1])
    if None in parts:
        return None
    try:
        match x[0]:
            case "negative":
                return -parts[0]
            case "+":
                return parts[0] + parts[1]
            case "-":
                return parts[0] - parts[1]
            case "*":
                return parts[0] * parts[1]
            case "/":
                return parts[0] / parts[1]
            case "^":
                value = parts[0] ** parts[1]
                return None if isinstance(value, complex) else value
            case "call" if x[1] in FUNCTIONS and len(parts) == 1:
                return FUNCTIONS[x[1]](parts[0])
    except (ValueError, OverflowError, ZeroDivisionError):
        pass
    return None


def value_of(x):
    if (value := about(x)) is None:
        raise Unreadable("a function of a number that isn't known")
    return value


def negated(x):
    return x[1] if x[0] == "negative" else ("negative", x)


def powers(x, exponent=K):
    """x^k. The calculator only takes a negative number to a power that depends on k if it is -1."""
    value = about(x)
    if value == 1 and constant(x) is not None:
        return number(1)
    if value is not None and value < 0:
        return times(power(-1, exponent), power(negated(x), exponent))
    return power(x, exponent)


def whole(x, least=0):
    value = constant(x)
    if value is None or value.denominator != 1 or not least <= value <= 50:
        raise Unreadable("a function that is only known for some numbers")
    return int(value)


# ---- the functions ----

def error_function(x, alternating=True):
    signs = [power(-1, K)] if alternating else []
    term = over(times(*signs, power(power(x, 2), K)), times(fact(K), plus(times(2, K), 1)))
    return times(over(2, call("sqrt", PI)), x, series(term))


def exponential_integral(x):
    """Ei(x) = gamma + log|x| + Sum_{k>=1} x^k / (k k!)"""
    size = negated(x) if value_of(x) < 0 else x
    return plus(GAMMA, call("log", size), series(over(powers(x), times(K, fact(K))), 1))


def sine_integral(x, alternating=True):
    signs, odd = [power(-1, K)] if alternating else [], plus(times(2, K), 1)
    return times(x, series(over(times(*signs, power(power(x, 2), K)), times(odd, fact(odd)))))


def cosine_integral(x, alternating=True):
    signs, even = [power(-1, K)] if alternating else [], times(2, K)
    return plus(GAMMA, call("log", x), series(over(times(*signs, power(power(x, 2), K)), times(even, fact(even))), 1))


def bessel(order, x, alternating):
    n, signs = whole(order), [power(-1, K)] if alternating else []
    term = over(times(*signs, powers(over(power(x, 2), 4))), times(fact(K), fact(plus(K, n) if n else K)))
    return times(power(over(x, 2), n), series(term)) if n else series(term)


def lambert(x, branch=0):
    """W(x) is the w with w e^w = x."""
    value = value_of(x)
    if value < -1 / math.e + 1e-6 or branch not in (0, -1) or (branch and value >= 0):
        raise Unreadable("Lambert's W of that number")
    if branch == 0:
        w = math.log1p(value) if value > -0.3 else -0.6
    else:
        w = min(-1.5, math.log(-value) - math.log(-math.log(-value)))
    for _ in range(100):
        w -= (w * math.exp(w) - value) / (math.exp(w) * (w + 1))
    if not math.isfinite(w) or w == 0:
        raise Unreadable("Lambert's W of that number")
    unknown = "name", "x"
    return "solve", ("-", times(unknown, call("exp", unknown)), x), "x", f"{w:.6f}"


def elliptic(m, second_kind=False):
    """K or E for the parameter m = k^2, from its power series. A negative m becomes one between 0 and 1."""
    value = value_of(m)
    if value >= 1:
        raise Unreadable("an elliptic integral of that number")
    if value < 0:
        rest = plus(1, negated(m))  # 1 - m
        inside = elliptic(over(negated(m), rest), second_kind)
        return times(call("sqrt", rest), inside) if second_kind else over(inside, call("sqrt", rest))
    binomials = over(fact(times(2, K)), power(fact(K), 2))
    term = times(over(power(binomials, 2), power(16, K)), power(m, K))
    return times(over(PI, 2), series(over(term, tree("-", 1, times(2, K))) if second_kind else term))


def agm(a, b):
    """Gauss: AGM(a, b) = Pi/4 (a + b) / K(k) with k = (a - b) / (a + b)"""
    k = over(tree("-", a, b), plus(a, b))
    return over(times(over(PI, 4), plus(a, b)), elliptic(power(k, 2)))


def polylogarithm(s, x):
    n, value = whole(s, 1), about(x)
    if value is not None and not -1 <= value < 1:
        raise Unreadable("a polylogarithm of that number")
    return series(over(powers(x), power(K, n)), 1)


def hurwitz(s, a):
    """zeta(s, p/q) = q^s Sum_{k>=0} 1/(q k + p)^s"""
    n, value = whole(s, 2), constant(a)
    if value is None:
        return "call", "zeta", [s, a]
    if value <= 0:
        raise Unreadable("a function that is only known for positive numbers")
    p, q = value.numerator, value.denominator
    return times(q ** n, series(over(1, power(plus(times(q, K), p), n))))


def digamma(x):
    """psi(p/q), from Gauss's theorem"""
    value = constant(x)
    if value is None or 0 < value <= 20 and value.denominator > 24:
        return "negative", ("call", "stieltjes", [number(0), x])
    if not 0 < abs(value) <= 20 or value.denominator > 24:
        raise Unreadable("the digamma function of that number")
    if value.denominator == 1 and value < 0:
        raise Unreadable("the digamma function of that number")
    added = Fraction(0)  # psi(x + 1) = psi(x) + 1/x
    while value > 1:
        value -= 1
        added += 1 / value
    while value < 0:
        added -= 1 / value
        value += 1
    p, q = value.numerator, value.denominator
    result = negated(GAMMA)
    if q > 1:
        result = tree("-", result, call("log", 2 * q))
        if 2 * p != q:
            result = tree("-", result, times(over(PI, 2), call("cot", times(Fraction(p, q), PI))))
        for n in range(1, (q - 1) // 2 + 1):
            result = plus(result, times(2, call("cos", times(Fraction(2 * n * p % (2 * q), q), PI)),
                                        call("log", call("sin", times(Fraction(n, q), PI)))))
    return plus(result, added) if added else result


def polygamma(order, x):
    n = whole(order)
    return digamma(x) if n == 0 else times((-1) ** (n + 1) * math.factorial(n), hurwitz(number(n + 1), x))


def rising(a):
    """(a)_k = a (a + 1) ... (a + k - 1) for a > 0 that is a whole number or a half"""
    if a.denominator == 1 and 0 < a <= 20:
        n = int(a) - 1
        return over(fact(plus(K, n)), math.factorial(n)) if n else fact(K)
    if a.denominator == 2 and 0 < a <= 20:  # (1/2)_m = (2m)! / (4^m m!), and (n + 1/2)_k = (1/2)_(n+k) / (1/2)_n
        n = int(a - Fraction(1, 2))
        m = plus(K, n) if n else K
        first = math.prod((Fraction(2 * i + 1, 2) for i in range(n)), start=Fraction(1))
        return over(fact(times(2, m)), times(first, power(4, m), fact(m)))
    raise Unreadable("a hypergeometric function with other numbers")


# (1/3)_k (2/3)_k = (3k)! / (27^k k!), and so on, from Gauss's multiplication theorem
PAIRS = {(Fraction(1, 3), Fraction(2, 3)): over(fact(times(3, K)), times(power(27, K), fact(K))),
         (Fraction(1, 4), Fraction(3, 4)): over(fact(times(4, K)), times(power(64, K), fact(times(2, K)))),
         (Fraction(1, 6), Fraction(5, 6)): over(times(fact(times(6, K)), fact(K)),
                                                times(power(432, K), fact(times(3, K)), fact(times(2, K))))}


def hypergeometric(arguments):
    if len(arguments) != 3 or any(part[0] != "list" for part in arguments[:2]):
        raise Unreadable("a hypergeometric function with other numbers")
    tops, bottoms = ([constant(part) for part in arguments[i][1]] for i in range(2))
    x = arguments[2]
    if None in tops + bottoms or not all(value > 0 for value in tops + bottoms):
        raise Unreadable("a hypergeometric function with other numbers")
    bottoms.append(Fraction(1))  # for k!
    above, below = [], []
    for a in list(tops):  # (a)_k / (a + n)_k = a (a + 1) ... (a + n - 1) / ((a + k) ... (a + k + n - 1))
        partner = min((b for b in bottoms if (b - a).denominator == 1 and 0 <= b - a <= 6), default=None)
        if partner is not None:
            tops.remove(a)
            bottoms.remove(partner)
            for i in range(int(partner - a)):
                above.append(number(a + i))
                below.append(plus(K, a + i))
    for values, product in ((tops, above), (bottoms, below)):
        for (a, b), pair in PAIRS.items():
            while a in values and b in values:
                values.remove(a)
                values.remove(b)
                product.append(pair)
        product.extend(rising(value) for value in values)
    top = times(*above, powers(x)) if above else powers(x)
    return series(over(top, times(*below)) if below else top)


KNOWN = {
    "erf": error_function, "erfi": lambda x: error_function(x, False), "erfc": lambda x: tree("-", 1, error_function(x)),
    "Ei": exponential_integral, "li": lambda x: exponential_integral(call("log", x)),
    "E1": lambda x: negated(exponential_integral(negated(x))),
    "Si": sine_integral, "Shi": lambda x: sine_integral(x, False),
    "Ci": cosine_integral, "Chi": lambda x: cosine_integral(x, False),
    "BesselI": lambda n, x: bessel(n, x, False), "BesselJ": lambda n, x: bessel(n, x, True),
    "W": lambert, "agm": agm, "polylog": polylogarithm, "hurwitz": hurwitz, "digamma": digamma, "polygamma": polygamma,
    "EllipticK": elliptic, "EllipticE": lambda m: elliptic(m, True),
    "hypergeom": lambda *arguments: hypergeometric(arguments),
}
SAME = {"Erf": "erf", "Erfc": "erfc", "Erfi": "erfi", "ExpIntegralEi": "Ei", "Li": "li", "LogIntegral": "li", "E_1": "E1",
        "SinIntegral": "Si", "sinIntegral": "Si", "CosIntegral": "Ci", "cosIntegral": "Ci",
        "SinhIntegral": "Shi", "CoshIntegral": "Chi",
        "LambertW": "W", "LambertW_0": "W", "W_0": "W", "ProductLog": "W", "AGM": "agm", "PolyLog": "polylog",
        "psi": "digamma", "Psi": "digamma", "PolyGamma": "polygamma", "Polygamma": "polygamma", "HurwitzZeta": "hurwitz",
        "zetahurwitz": "hurwitz"}


def special_function(name, arguments):
    name = SAME.get(name, name)
    if name.startswith("Li_") and name[3:].isdigit():
        name, arguments = "polylog", [("number", int(name[3:])), *arguments]
    if name == "polygamma" and len(arguments) == 1 or name == "digamma" and len(arguments) == 2:
        name = "digamma" if len(arguments) == 1 else "polygamma"
    if name == "psi'" or name == "Psi'":
        name, arguments = "polygamma", [("number", 1), *arguments]
    if name == "li" and len(arguments) == 2:  # Li(2, x) for the dilogarithm
        name = "polylog"
    if name == "zeta" and len(arguments) == 2:
        name = "hurwitz"
    if name == "W" and len(arguments) == 2:  # LambertW(-1, x)
        return lambert(arguments[1], int(constant(arguments[0]) or 0))
    if name not in KNOWN:
        return None
    try:
        return KNOWN[name](*arguments)
    except TypeError:
        raise Unreadable(f"the function {name} of {len(arguments)}") from None
