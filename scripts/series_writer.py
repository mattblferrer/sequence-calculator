"""Writes the trees of formula_trees.py in the language of the calculator, see src/native/generating_functions.hpp.

It knows the names of functions, and what an entry says about its other names. Anything else is an Unreadable error.
"""

import re
from fractions import Fraction

from formula_trees import (CONSTANTS, Unreadable, constant, names_in, parts_of, polynomial, replaced, times, tree_of,
                           value_at)

# These are also found with capital letters, as in Arctanh(x).
SAME = {name: name for name in ("exp", "log", "sqrt", "sin", "cos", "tan", "sinh", "cosh", "tanh", "arcsin", "arctan",
                                "arcsinh", "arctanh", "lambertw", "integral", "derivative")} | {
    "ln": "log", "asin": "arcsin", "atan": "arctan", "asinh": "arcsinh", "atanh": "arctanh", "arsinh": "arcsinh",
    "artanh": "arctanh"}
ONE_OVER = {"sec": "cos", "csc": "sin", "cosec": "sin", "cot": "tan", "cotan": "tan", "sech": "cosh", "csch": "sinh",
            "cosech": "sinh", "coth": "tanh", "cotanh": "tanh"}
REVERSION = {"Series_Reversion", "Reversion", "reversion", "serreverse", "Revert", "SeriesReversion"}
# functions of a whole number
OF_NUMBERS = {"binomial": "binomial", "C": "binomial", "Fibonacci": "F", "fibonacci": "F", "F": "F", "Lucas": "L",
              "floor": "floor",
              "sigma": "A000203", "phi": "A000010", "mu": "A008683", "moebius": "A008683", "tau": "A000005",
              "d": "A000005", "omega": "A001221", "bigomega": "A001222", "Catalan": "A000108", "Bell": "A000110",
              "prime": "A000040"}
# Theta functions of y, as Ramanujan's f(a, b)
RAMANUJAN = {"phi": "theta({y},{y})", "psi": "theta({y},{b}^3)", "f": "theta({y},-{b}^2)",
             "chi": "theta({y},{y})/theta({y},-{b}^2)"}  # b is y in brackets, if it needs them
# Eisenstein series: 1 - 2k/B_k times the sum of n^(k-1) y^n / (1 - y^n), where B_k is a Bernoulli number
EISENSTEIN = {f"E_{k}": f"1{factor}*sum(n=1,n{f'^{k - 1}' * (k > 2)}*{{b}}^n/(1-{{b}}^n))" for k, factor in {
    2: "-24", 4: "+240", 6: "-504", 8: "+480", 10: "-264", 12: "+65520/691", 14: "-24", 16: "+16320/3617",
    18: "-28728/43867", 20: "+13200/174611", 22: "-552/77683", 24: "+131040/236364091"}.items()}
# Other modular forms, as x^e times a series: the cusp form Delta, and Klein's j = E_4^3 / Delta
MODULAR = {"Delta": (1, "eta({b})^24"), "j": (-1, f"({EISENSTEIN['E_4']})^3/eta({{b}})^24")}

# How tightly the last operator of a text binds
SUM_OR_SIGN, PRODUCT, POWER, SINGLE = range(4)


def binding(text):
    depth, least = 0, SINGLE
    for c in text:
        depth += (c == "(") - (c == ")")
        if depth == 0:
            least = min(least, SUM_OR_SIGN if c in "+-" else PRODUCT if c in "*/" else POWER if c in "^!" else SINGLE)
    return least


def bracketed(text, least=SINGLE):
    """The text, in brackets if it doesn't bind that tightly"""
    return text if binding(text) >= least else f"({text})"


class Writer:
    """Writes a tree. The result is (e, text), for x^e times the text. e is 0 almost always, but q^(-1/3) or eta(q^2)
    have a power of x that isn't in the calculator's language, and it often cancels, or says which term is first."""

    def __init__(self, variables="x", ramanujan=False, unknown=None, definitions=None, start=None, term=None,
                 modular=False, low=False, numbers=None):
        self.variables, self.ramanujan, self.unknown = variables, ramanujan, unknown
        self.definitions, self.start = definitions or {}, start
        self.numbers = numbers or {}  # functions of a whole number with a name of their own: {"p": "A000040"}
        self.low = low          # can the series start with x^-1 or so? Then f(x)/x keeps the power of x apart
        self.modular = modular  # are Delta and j modular forms, and not something else?
        self.term = term    # the name of the n in a(n) = [x^n] (1+x)^n, which is N in the language
        self.indices = {}   # the name of an index in the entry: n or k in the language
        self.x = "x"        # what the variable stands for: something else inside of G(x^2)
        self.inside = []    # the definitions that are being written
        self.has_unknown = False  # did the unknown series come up?
        self.recursive = False    # did the definition that is being written come up in itself?

    # ---- helpers ----

    @staticmethod
    def flat(value):
        """The same as text only."""
        exponent, text = value
        if exponent == 0:
            return text
        if exponent.denominator != 1:
            raise Unreadable("a fractional power of x")
        power = "x" if abs(exponent) == 1 else f"x^{abs(exponent)}"
        if text == "1" and exponent > 0:
            return power
        text = bracketed(text, PRODUCT)
        return f"{power}*{text}" if exponent > 0 else f"{text}/{power}"

    def text(self, tree):
        return self.flat(self.write(tree))

    def is_variable(self, tree):
        return tree[0] == "name" and tree[1] in self.variables and tree[1] not in self.indices

    def has_variable(self, tree):
        if tree[0] == "series" or self.is_variable(tree):
            return True
        if tree[0] in ("name", "call"):
            name = tree[1].rstrip("'")
            if name == self.unknown or name in self.definitions or name in EISENSTEIN or self.is_modular(name):
                return True
            if tree[0] == "name" and re.fullmatch(r"A\d{6}", name):
                return True
        return any(map(self.has_variable, parts_of(tree)))

    # ---- each kind ----

    def write(self, tree):
        kind = tree[0]
        if kind == "number":
            return Fraction(0), str(tree[1])
        if kind == "name" and self.is_modular(tree[1]):
            return self.modular_form(tree[1], ("name", self.variables[0]))
        if kind == "name" and self.is_defined(tree[1]):
            return self.defined(tree[1], self.x)
        if kind == "name":
            return Fraction(0), self.name(tree[1])
        if kind == "negative":
            exponent, text = self.write(tree[1])
            return exponent, f"-{bracketed(text, PRODUCT)}"
        if kind == "factorial":
            if self.has_variable(tree[1]):
                raise Unreadable("a factorial of x")
            return Fraction(0), f"{bracketed(self.text(tree[1]))}!"
        if kind in ("+", "-"):
            return self.sum(kind, tree[1], tree[2])
        if kind in ("*", "/"):
            return self.product(kind, tree[1], tree[2])
        if kind == "^":
            return self.power(tree[1], tree[2])
        if kind in ("sum", "product"):
            return Fraction(0), self.large_operator(*tree)
        if kind == "series":
            return Fraction(0), self.sequence(tree[1], tree[2])
        if kind == "list":
            raise Unreadable("a list")
        return self.call(tree[1], tree[2])

    def is_defined(self, name):
        return name in self.definitions and name not in self.indices and name not in self.variables and (
            name != self.unknown)

    def is_modular(self, name):
        return self.modular and name in MODULAR and name not in self.indices and name not in self.definitions

    def modular_form(self, name, tree):
        exponent, text = MODULAR[name]
        return exponent * self.monomial(tree), text.format(b=bracketed(self.text(tree)))

    def at_x(self, text):
        """The series with self.x in place of x"""
        return text if self.x == "x" else f"compose({text},{self.x})"

    def sequence(self, number, kind="O"):
        """Its generating function, or with E the exponential one"""
        name = f"A{number:06}"
        return self.at_x(name if kind == "O" else exponential(name))

    def name(self, name):
        if name in self.indices:
            return self.indices[name]
        if name in self.variables:
            return self.x
        if name == self.unknown:
            return self.of_unknown(self.x)
        if name == self.term:
            return "N"
        if re.fullmatch(r"A\d{6}", name):
            return self.sequence(int(name[1:]))
        if name in EISENSTEIN:
            return EISENSTEIN[name].format(b=bracketed(self.x))
        if name.rstrip("'") in EISENSTEIN and self.x == "x":  # the derivatives E_4' and E_4''
            return self.series_at(self.name(name.rstrip("'")), "x", name.count("'"))
        raise Unreadable(f"the name {name}")

    def sum(self, sign, a, b):
        (first, left), (second, right) = self.write(a), self.write(b)
        least = min(first, second)
        if (first - second).denominator != 1:
            raise Unreadable("a sum of different fractional powers")
        left, right = self.flat((first - least, left)), self.flat((second - least, right))
        return least, f"{left}{sign}{bracketed(right, PRODUCT)}"

    def product(self, sign, a, b):
        (first, left), (second, right) = self.write(a), self.write(b)
        if sign == "/" and (constant(a) is not None or self.low) and self.x == "x":  # 1/x and 2/x^3 have no series
            if self.is_variable(b):
                return first - 1, left
            if b[0] == "^" and self.is_variable(b[1]) and (exponent := constant(b[2])) is not None:
                return first - exponent, left
        if sign == "*" and left == "1":
            return first + second, right
        if sign == "/" and right == "1":
            return first - second, left
        left, right = bracketed(left, PRODUCT), bracketed(right, PRODUCT if sign == "*" else POWER)
        return first + second if sign == "*" else first - second, f"{left}{sign}{right}"

    def power(self, base, exponent):
        value = constant(exponent)
        if value is not None and self.is_variable(base) and self.x == "x" and (value < 0 or value.denominator != 1):
            return value, "1"
        below, text = self.write(base)
        if value is not None and value.denominator != 1 and below.denominator == 1:  # a root of f(x)/x
            below, text = Fraction(0), self.flat((below, text))
        if value is None:
            if below != 0:
                raise Unreadable("a power of a power of x")
            return Fraction(0), f"{bracketed(text)}^{bracketed(self.text(exponent))}"
        return below * value, text if value == 1 else f"{bracketed(text)}^{bracketed(str(value))}"

    def large_operator(self, kind, index, first, last, term):
        if first is None:  # n = 0, 1, 2, ... and n = -1, -2, ...
            below = replaced(term, ("name", index), ("negative", ("name", index)))
            up, down = self.without_negative_powers(term, index, 0), self.without_negative_powers(below, index, 1)
            sign = "+" if kind == "sum" else "*"
            return (f"{self.large_operator(kind, index, ('number', 0), None, up)}{sign}"
                    f"{self.large_operator(kind, index, ('number', 1), None, down)}")
        if kind == "product" and last is None and term[0] in ("*", "/"):
            # Product_{n>=1} (1-x^n)^6 * E_4(x): what has no n in it comes after the product
            inside, after = without_index(term, index)
            if self.has_variable(after) and inside != ("number", 1):
                exponent, text = self.product("*", (kind, index, first, last, inside), after)
                return self.flat((exponent, text))
        if last == "primes":
            raise Unreadable("a sum over the primes in a number")
        inside, after = common_factor((kind, index, first, last, term))
        if after != ("number", 1):
            return self.flat(self.product("*", inside, after))
        letter = self.free_letter("n" if last is None else "d" if last == "divisors" else "k")
        if (number := constant(first)) is not None:
            first = "number", number  # 1 for 0+1
        start = self.text(first)
        bounds = f"{letter}={start}" if last is None else f"{letter}|{start}" if last == "divisors" else (
            f"{letter}={start},{self.text(last)}")
        before, self.indices = self.indices, self.indices | {index: letter}
        try:
            return f"{kind}({bounds},{self.text(term)})"
        finally:
            self.indices = before

    def free_letter(self, wanted):
        for letter in wanted + "nkmjid":
            if letter not in self.indices.values():
                return letter
        raise Unreadable("too many sums inside each other")

    # ---- negative powers of x, in sums over all whole numbers ----

    def without_negative_powers(self, tree, index, first):
        """The same as x^v times a tree without negative powers of x, for all values of the index from first on"""
        try:
            exponent, rest = self.leading_power(tree, index, first)
        except Unreadable:
            return tree
        if exponent == [0]:
            return rest
        if value_at(exponent, first) < 0 or exponent[-1] < 0:
            return "/", rest, self.power_of_x([-c for c in exponent], index)
        return self.times_power(exponent, index, rest)

    def times_power(self, exponent, index, rest):  # 3*x, but x*(1+x)
        power = self.power_of_x(exponent, index)
        return product_of(power, rest) if self.has_variable(rest) else product_of(rest, power)

    def power_of_x(self, exponent, index):
        x = "name", self.variables[0]
        return ("number", 1) if exponent == [0] else x if exponent == [1] else ("^", x, tree_of(exponent, index))

    def leading_power(self, tree, index, first):
        """(v, rest), where the tree is x^v times the rest, and v is a polynomial in the index. 1 - x^(-n) has v = -n
        and the rest x^n - 1."""
        kind, one, none = tree[0], ("number", 1), [Fraction(0)]
        if self.is_variable(tree):
            return [Fraction(1)], one
        if not self.has_variable(tree):
            return none, tree
        if kind == "negative":
            exponent, rest = self.leading_power(tree[1], index, first)
            return exponent, ("negative", rest)
        if kind == "^":
            exponent, rest = self.leading_power(tree[1], index, first)
            power = polynomial(tree[2], index)
            if power is None:
                if exponent != [0]:
                    raise Unreadable("a power of a power of x")
                return none, tree
            return times(exponent, power), one if rest == one else ("^", rest, tree_of(power, index))
        if kind not in ("+", "-", "*", "/"):
            return none, tree
        (a, left), (b, right) = (self.leading_power(part, index, first) for part in tree[1:])
        difference = polynomial(("-", tree_of(a, index), tree_of(b, index)), index)
        if kind == "/":
            return difference, left if right == one else ("/", left, right)
        if kind == "*":
            return polynomial(("+", tree_of(a, index), tree_of(b, index)), index), product_of(left, right)
        signs = {(value > 0) - (value < 0) for value in (value_at(difference, n) for n in range(first, first + 40))}
        if {1, -1} <= signs:
            raise Unreadable("a sum where either power of x can be the lowest")
        if 1 in signs:
            return b, (kind, self.times_power(difference, index, left), right)
        return a, (kind, left, self.times_power([-c for c in difference], index, right))

    # ---- functions ----

    def call(self, name, arguments):
        only, zero = arguments[0], Fraction(0)
        plain = name.rstrip("'")
        if self.unknown and plain == self.unknown and len(arguments) == 1:
            return zero, self.of_unknown(self.text(only), name.count("'"))
        if name in self.numbers and len(arguments) == 1 and not self.has_variable(only):
            return zero, f"{self.numbers[name]}({self.text(only)})"
        if plain in self.definitions and len(arguments) == 1:
            return self.defined(plain, self.text(only), name.count("'"))
        if name in self.indices or name in self.variables or name in CONSTANTS or name == self.term:  # x(1+x)
            if len(arguments) != 1:
                raise Unreadable("a product with a comma")
            return self.product("*", ("name", name), only)
        if name == "double_factorial":
            return zero, self.double_factorial(only)
        if any(map(self.has_variable, arguments)):
            return self.series_function(name, arguments)
        if re.fullmatch(r"A\d{6}", name) and len(arguments) == 1:
            return zero, f"{name}({self.text(only)})"
        if name in OF_NUMBERS and len(arguments) == (2 if OF_NUMBERS[name] == "binomial" else 1):
            return zero, f"{OF_NUMBERS[name]}({','.join(map(self.text, arguments))})"
        if name == "sigma" and len(arguments) == 2 and constant(arguments[1]) in (0, 1, 2, 3, 4, 5):
            power = int(constant(arguments[1]))
            number = {0: "A000005", 1: "A000203"}.get(power, f"A{1155 + power:06}")
            return zero, f"{number}({self.text(only)})"
        if name == "sigma" and len(arguments) == 2:
            return zero, self.text(("sum", "d", only, "divisors", ("^", ("name", "d"), arguments[1])))
        if name == "mod" and len(arguments) == 2:
            return zero, f"({'%'.join(bracketed(self.text(argument), POWER) for argument in arguments)})"
        if match := re.fullmatch(r"sigma_(\d+)", name):
            return zero, self.text(("sum", "d", only, "divisors", ("^", ("name", "d"), ("number", int(match[1])))))
        if name.lower() == "sqrt":
            return zero, f"sqrt({self.text(only)})"
        if name in ("exp", "log"):
            raise Unreadable("a number that isn't a fraction")
        raise Unreadable(f"the function {name}")

    def double_factorial(self, tree):  # (2m)!! = 2^m m! and (2m-1)!! = (2m)! / (2^m m!)
        for index in names_in(tree) or {None}:
            found = polynomial(tree, index)
            if found is None or len(found) > 2 or any(c.denominator != 1 for c in found):
                continue
            if len(found) == 2 and found[1] % 2:  # sometimes odd
                continue
            odd = found[0] % 2
            half = tree_of([(c + (odd if i == 0 else 0)) / 2 for i, c in enumerate(found)], index)
            even = "*", ("^", ("number", 2), half), ("factorial", half)
            return self.text(("/", ("factorial", ("+", tree, ("number", 1))), even) if odd else even)
        raise Unreadable("a double factorial")

    def series_function(self, name, arguments):
        only, plain = arguments[-1], name.rstrip("'")
        zero = Fraction(0)
        if self.ramanujan and name == "f" and len(arguments) == 2:
            return zero, f"theta({self.text(arguments[0])},{self.text(only)})"
        if name in SERIES_WITH_NUMBERS:
            function, count = SERIES_WITH_NUMBERS[name]
            if len(arguments) != count:
                raise Unreadable(f"the function {name}")
            return self.write(function(*arguments))
        if name.startswith("theta_") and len(arguments) == 2 and constant(arguments[0]) == 0:
            arguments = [only]
        if len(arguments) != 1:
            raise Unreadable(f"the function {name}")
        if re.fullmatch(r"A\d{6}", name):
            y = self.text(only)
            return zero, name if y == "x" else f"compose({name},{y})"
        if name == "eta":
            exponent = self.monomial(only)
            return exponent / 24, f"eta({self.text(only)})"
        if name.startswith("theta_") and self.variables == "z":  # q = exp(pi i z), so theta_3(4z) is theta_3(q^4)
            factor = 1 if self.is_variable(only) else constant(only[1]) if only[0] == "*" else None
            if factor is None or only[0] == "*" and not self.is_variable(only[2]):
                raise Unreadable("a theta function of something else")
            only = "^", ("name", "z"), ("number", int(factor))
        if name == "theta_2":
            y = bracketed(self.text(only))
            return self.monomial(only) / 4, f"2*theta({y}^2,{y}^6)"
        if name in ("theta_3", "theta_4"):
            y = self.text(only) if name == "theta_3" else f"-{bracketed(self.text(only))}"
            return zero, f"theta({y},{y})"
        if self.ramanujan and name in RAMANUJAN:
            return zero, RAMANUJAN[name].format(y=self.text(only), b=bracketed(self.text(only)))
        if name in EISENSTEIN:
            return zero, EISENSTEIN[name].format(b=bracketed(self.text(only)))
        if self.is_modular(name):
            return self.modular_form(name, only)
        if plain in EISENSTEIN and self.is_variable(only):
            return zero, self.name(name)
        if name in REVERSION or name.lower() in ("integral", "derivative"):
            before, self.x = self.x, "x"
            try:
                text = f"{'reverse' if name in REVERSION else name.lower()}({self.text(only)})"
            finally:
                self.x = before
            return zero, self.at_x(text)
        name = name.lower()
        if name in SAME:
            return zero, f"{SAME[name]}({self.text(only)})"
        if name in ("arccosh", "acosh"):  # of a series that starts with 1
            return zero, f"2*arcsinh(sqrt(({self.text(only)}-1)/2))"
        if name in ONE_OVER:
            y = self.text(only)
            if ONE_OVER[name] in ("cos", "cosh"):
                return zero, f"1/{ONE_OVER[name]}({y})"
            factors = polynomial(only, self.variables[0]) or []
            if self.x != "x" or len(factors) != 2 or factors[0]:
                raise Unreadable(f"{name} of something that isn't a multiple of x")
            return Fraction(-1), f"x/{ONE_OVER[name]}({y})"  # these start with 1/y
        raise Unreadable(f"the function {name}")

    def monomial(self, tree):
        """The k of x^k or 2 x^k"""
        if self.x != "x":
            raise Unreadable("eta inside of another function")
        if self.is_variable(tree):
            return Fraction(1)
        if tree[0] == "^" and self.is_variable(tree[1]) and (value := constant(tree[2])) is not None:
            return value
        raise Unreadable("eta of something that isn't a power of x")

    # ---- the unknown A(x), and series with a name of their own ----

    def of_unknown(self, y, derivatives=0):
        self.has_unknown = True
        return self.series_at("A", y, derivatives)

    @staticmethod
    def series_at(series, y, derivatives=0):
        for _ in range(derivatives):
            series = f"derivative({series})"
        return series if y == "x" else f"A({y})" if series == "A" else f"compose({series},{y})"

    def defined(self, name, y, derivatives=0):
        """G(y), where the entry says what G(x) is. If that has a G(x) in it again, it is an equation to solve. A power
        of x stays apart, so that 1/G + G works for G = x + ..., which starts with 1/x."""
        if name in self.inside:
            if name != self.inside[-1]:
                raise Unreadable("two series that are defined by each other")
            self.recursive = True
            return Fraction(0), self.series_at("A", y, derivatives)
        body = self.definitions[name]
        if y != "x" and not derivatives and not self.uses_function(body, name):
            try:
                return self.definition(name, body, y)  # often shorter
            except Unreadable:
                pass
        found = self.definition(name, body, "x")
        if y == "x" and not derivatives:
            return found
        return Fraction(0), self.series_at(self.flat(found), y, derivatives)

    def definition(self, name, body, x):
        before = self.x, self.has_unknown, self.indices
        self.x, self.has_unknown, self.indices, self.recursive = x, False, {}, False
        self.inside.append(name)
        try:
            found = self.write(body)
            if not self.recursive:
                return found
            text = self.flat(found)
            if self.has_unknown:  # inside of solve, A means something else
                raise Unreadable("an unknown series in the equation of another one")
            return Fraction(0), f"solve(A={text},{self.start})"
        finally:
            self.inside.pop()
            self.recursive = False
            self.x, self.has_unknown, self.indices = before[0], before[1] or self.has_unknown, before[2]

    def uses_function(self, tree, name):
        return any(known.rstrip("'") == name for known in names_in(tree))


def exponential(name):
    return f"sum(n=0,{name}(n)*x^n/n!)"


def without_index(tree, index):
    """(a, b), where the tree is a times b and b doesn't have the index in it"""
    one = "number", 1
    if index not in names_in(tree):
        return one, tree
    if tree[0] not in ("*", "/"):
        return tree, one
    (a, b), (c, d) = (without_index(part, index) for part in tree[1:])
    if tree[0] == "*":
        return product_of(a, c), product_of(b, d)
    return tuple(over if below == one else ("/", over, below) for over, below in ((a, c), (b, d)))


def has_infinite(tree):
    """Is there an infinite sum or product in it?"""
    return tree[0] in ("sum", "product") and tree[3] is None or any(map(has_infinite, parts_of(tree)))


def common_factor(tree):
    """(sum, factor) for a sum without an end, where the factor has an infinite sum or product in it that is the same in
    each term, so that it is only calculated once: Sum_{n>=1} x^n/(1-x^n) / Product_{k>=1} (1-x^k)"""
    one = "number", 1
    kind, index, first, last, term = tree
    if kind != "sum" or last is not None or first is None:
        return tree, one
    if term[0] == "sum":
        term = product_of(*common_factor(term))
    inside, after = without_index(term, index)
    return ((*tree[:4], inside), after) if inside != one and has_infinite(after) else (tree, one)


def product_of(a, b):
    one = "number", 1
    return b if a == one else a if b == one else ("*", a, b)


# ---- functions of a number and x, as trees ----

def power_series_of(coefficient, first, exponent, y):
    """The sum of coefficient * y^exponent, for n = first, first + 1, ..."""
    return "sum", "n_", ("number", first), None, ("*", coefficient, ("^", y, exponent))


def square_of(tree):
    """y^2, also for a y with a square root in it that cancels"""
    if tree[0] == "call" and tree[1].lower() == "sqrt":
        return tree[2][0]
    if tree[0] in ("*", "/"):
        return tree[0], square_of(tree[1]), square_of(tree[2])
    if tree[0] == "negative":
        return square_of(tree[1])
    return "^", tree, ("number", 2)


def bessel(sign):
    def series(order, y):  # the sum of (+-1)^n (y / 2)^(2 n + order) / (n! (n + order)!)
        number, n = constant(order), ("name", "n_")
        if number is None or number.denominator != 1:
            raise Unreadable("a Bessel function of another order")
        order = "number", abs(int(number))
        below = "*", ("factorial", n), ("factorial", ("+", n, order) if number else n)
        square = "/", ("*", ("number", sign), square_of(y)), ("number", 4)
        tree = power_series_of(("/", ("number", 1), below), 0, n, square)
        return product_of(("^", ("/", y, ("number", 2)), order) if number else ("number", 1), tree)
    return series


def rising(a):
    """a (a + 1) ... (a + n - 1)"""
    if constant(a) == 1:
        return "factorial", ("name", "n_")
    last = "-", ("name", "n_"), ("number", 1)
    return "product", "k_", ("number", 0), last, ("+", a, ("name", "k_"))


def hypergeometric(above, below, y):
    if above[0] != "list" or below[0] != "list":
        raise Unreadable("a hypergeometric function without lists")
    top, bottom = ("number", 1), ("factorial", ("name", "n_"))
    for a in above[1]:
        if constant(a) == 1 and bottom == ("factorial", ("name", "n_")):
            bottom = "number", 1  # 1 (1 + 1) ... n is the n! below
        else:
            top = product_of(top, rising(a))
    for b in below[1]:
        bottom = product_of(bottom, rising(b))
    return power_series_of(("/", top, bottom), 0, ("name", "n_"), y)


def agm(a, b):  # a / 2F1(1/2, 1/2; 1; 1 - (b/a)^2), where the coefficients of 2F1 are binomial(2n, n)^2 / 16^n
    n = "name", "n_"
    middle = "^", ("call", "binomial", [("*", ("number", 2), n), n]), ("number", 2)
    y = "-", ("number", 1), ("^", ("/", b, a), ("number", 2))
    return "/", a, power_series_of(middle, 0, n, ("/", y, ("number", 16)))


def polylogarithm(order, y):
    n = "name", "n_"
    return power_series_of(("^", n, ("negative", order)), 1, n, y)


SERIES_WITH_NUMBERS = {  # and how many arguments they have
    "BesselI": (bessel(1), 2), "BesselJ": (bessel(-1), 2), "hypergeom": (hypergeometric, 3), "AGM": (agm, 2),
    "agm": (agm, 2), "polylog": (polylogarithm, 2), "PolyLog": (polylogarithm, 2)}
