"""Reads generating functions from OEIS entries, and writes them as src/native/generating_functions.hpp wants them.

suggestions(text, terms, offset) gives those that an entry states as a fact, such as "1 1 0 exp(x)*tan(x)" for the name
"Expansion of e.g.f. exp(x)*tan(x)." The program fit_series then checks which of them gives the terms.

The entries are data, and never run as code. A Reader turns a formula into a tree, and only knows numbers, operators and
the functions listed here. A Writer turns the tree into text for the calculator, which has its own strict reader. What
either doesn't know is an Unreadable error, and that formula is left out.
"""

import re
from fractions import Fraction

from oeis_formulas import split_lines

MOST_SUGGESTIONS = 16  # for one sequence


class Unreadable(Exception):
    pass


# ---- from text to a tree ----
#
# A tree is a tuple:
#   ("number", 5), ("name", "x"), ("+", a, b) and the same for - * / ^, ("negative", a), ("factorial", a)
#   ("call", "exp", [trees])
#   ("sum" or "product", index, first, last, tree), with last = None for an infinite one, and also first = None if it is
#   over all whole numbers

TOKEN = re.compile(r"\s*(\d+|Series_Reversion|[A-Za-z][A-Za-z0-9]*(?:_\d+)?'*|_|>=|<=|\.\.\.|\.\.|[-+*/^(),!=<>{}])")
BRACKETS = str.maketrans("[]", "()")
SUM = {"Sum": "sum", "sum": "sum", "Product": "product", "product": "product", "Prod": "product", "Prod_": "product"}
INFINITE = {"oo", "infinity", "inf", "Infinity", "infty"}
CONSTANTS = {"Pi", "pi", "E", "e", "gamma", "infinity", "oo", "I", "i"}
# After a formula. Otherwise what comes next could be a part of it that the reader doesn't know.
END = re.compile(r"\s*($|\.(?!\.)|[;,:=~]|- _|\((?!\d)|(in|where|with|for|is|and|or|if|when|about|satisf\w+|such|due|at"
                 r"|by|from|odd|even|to|then|the|see|as|cf|are|has|also)\b)", re.IGNORECASE)


class Reader:
    """Reads as much as it can from the start of a text."""

    def __init__(self, text):
        self.text = text.translate(BRACKETS).replace("**", "^")
        self.at = 0

    def peek(self):
        match = TOKEN.match(self.text, self.at)
        return match[1] if match else ""

    def take(self):
        match = TOKEN.match(self.text, self.at)
        if not match:
            raise Unreadable("the text ends too early")
        self.at = match.end()
        return match[1]

    def accept(self, token):
        if self.peek() != token:
            return False
        self.take()
        return True

    def expect(self, token):
        if not self.accept(token):
            raise Unreadable(f"no {token}")

    def expression(self):
        tree = self.product()
        while self.peek() in ("+", "-"):
            tree = (self.take(), tree, self.product())
        return tree

    def starts_value(self):  # for products without a sign, such as 2x or (1-x)(1+x)
        token = self.peek()
        if token == "(":
            return True
        return token[:1].isalpha() and (token in SUM or len(token) == 1 or self.is_call(token))

    def is_call(self, token):
        after = TOKEN.match(self.text, self.at).end()
        return re.match(r"\s*[(_]", self.text[after:]) is not None

    def product(self):
        tree = self.signed()
        while True:
            if self.peek() in ("*", "/"):
                tree = (self.take(), tree, self.signed())
            elif self.starts_value():
                before = self.at
                try:
                    tree = "*", tree, self.power()
                except Unreadable:  # a remark, such as (even powers only)
                    self.at = before
                    return tree
            else:
                return tree

    def signed(self):
        if self.accept("-"):
            return "negative", self.signed()
        self.accept("+")
        return self.power()

    def power(self):
        tree = self.single()
        while self.accept("!"):
            if self.peek() == "!":
                raise Unreadable("a double factorial")
            tree = "factorial", tree
        return ("^", tree, self.signed()) if self.accept("^") else tree

    def single(self):
        token = self.take()
        if token.isdigit():
            if self.text[self.at:self.at + 2].strip()[:1] == "." and re.match(r"\.\d", self.text[self.at:]):
                raise Unreadable("a decimal number")
            return "number", int(token)
        if token == "(":
            tree = self.expression()
            self.expect(")")
            return tree
        if token in SUM:
            return self.large_operator(SUM[token])
        if token in ("Integral", "integral", "Integral_", "INTEGRAL"):
            return self.integral()
        if not token[0].isalpha():
            raise Unreadable(f"a {token}")
        if self.peek() == "(":
            arguments = self.arguments()
            return "call", token, arguments
        return "name", token

    def arguments(self):
        self.expect("(")
        found = [self.expression()]
        while self.accept(","):
            found.append(self.expression())
        self.expect(")")
        return found

    def large_operator(self, kind):  # Sum_{n>=1}, Sum_{k=0..n}, Product_{k>0}
        self.expect("_")
        close = {"{": "}", "(": ")"}.get(self.take())
        if not close:
            raise Unreadable("a sum without bounds")
        index, relation = self.take(), self.take()
        if not index.isalpha():
            raise Unreadable("a sum without an index")
        if self.accept("-"):
            if self.take() not in INFINITE or relation != "=":
                raise Unreadable("bounds of a sum")
            self.expect("..")
            self.accept("+")
            if self.take() not in INFINITE:
                raise Unreadable("bounds of a sum")
            self.expect(close)
            return kind, index, None, None, self.term()  # over all whole numbers
        first, last = self.expression(), None
        if relation == ">":
            first = "+", first, ("number", 1)
        elif relation == "=":
            self.expect("..")
            if self.peek() in INFINITE:
                self.take()
            else:
                last = self.expression()
        elif relation != ">=":
            raise Unreadable("bounds of a sum")
        self.expect(close)
        return kind, index, first, last, self.term()

    def term(self):  # what a sum is about: up to the next + or -
        return self.product()

    def integral(self):  # Integral 1 + A(x) dx
        tree = self.signed()
        while not self.accept("dx"):
            if self.peek() in ("*", "/"):
                tree = (self.take(), tree, self.signed())
            elif self.peek() in ("+", "-"):
                tree = self.take(), tree, self.integral_term()
            elif self.starts_value():
                tree = "*", tree, self.power()
            else:
                raise Unreadable("an integral without dx")
        return "call", "integral", [tree]

    def integral_term(self):
        tree = self.signed()
        while self.peek() in ("*", "/") or self.peek() != "dx" and self.starts_value():
            sign = self.take() if self.peek() in ("*", "/") else "*"
            tree = sign, tree, self.signed()
        return tree


def read(text):
    """(the tree, the text after it)"""
    reader = Reader(text)
    tree = reader.expression()
    return tree, reader.text[reader.at:]


def read_whole(text):
    tree, rest = read(text)
    if not END.match(rest):
        raise Unreadable(f"what comes after it: {rest[:20]}")
    return tree, rest


# ---- from a tree to the language of the calculator ----

SAME = {"exp": "exp", "log": "log", "ln": "log", "sqrt": "sqrt", "sin": "sin", "cos": "cos", "tan": "tan",
        "sinh": "sinh", "cosh": "cosh", "tanh": "tanh", "arcsin": "arcsin", "arctan": "arctan", "arcsinh": "arcsinh",
        "arctanh": "arctanh", "asin": "arcsin", "atan": "arctan", "asinh": "arcsinh", "atanh": "arctanh",
        "arsinh": "arcsinh", "artanh": "arctanh", "LambertW": "lambertw", "integral": "integral", "Exp": "exp",
        "Log": "log", "Sqrt": "sqrt", "Sin": "sin", "Cos": "cos", "Tan": "tan"}
ONE_OVER = {"sec": "cos", "csc": "sin", "cot": "tan", "sech": "cosh", "csch": "sinh", "coth": "tanh"}
REVERSION = {"Series_Reversion", "Reversion", "reversion", "serreverse", "Revert", "SeriesReversion"}
# functions of a whole number
OF_NUMBERS = {"binomial": "binomial", "C": "binomial", "Fibonacci": "F", "fibonacci": "F", "Lucas": "L",
              "floor": "floor",
              "sigma": "A000203", "phi": "A000010", "mu": "A008683", "moebius": "A008683", "tau": "A000005",
              "d": "A000005", "omega": "A001221", "bigomega": "A001222", "Catalan": "A000108", "Bell": "A000110",
              "prime": "A000040"}
# Theta functions of y, as Ramanujan's f(a, b)
RAMANUJAN = {"phi": "theta({y},{y})", "psi": "theta({y},{b}^3)", "f": "theta({y},-{b}^2)",
             "chi": "theta({y},{y})/theta({y},-{b}^2)"}  # b is y in brackets, if it needs them
EISENSTEIN = {"E_2": "1-24*sum(n=1,n*{b}^n/(1-{b}^n))", "E_4": "1+240*sum(n=1,n^3*{b}^n/(1-{b}^n))",
              "E_6": "1-504*sum(n=1,n^5*{b}^n/(1-{b}^n))"}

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
    have a power of x that isn't in the calculator's language, and it often cancels, or only says which term is first."""

    def __init__(self, variables="x", ramanujan=False, unknown=None, definitions=None, start=None):
        self.variables, self.ramanujan, self.unknown = variables, ramanujan, unknown
        self.definitions, self.start = definitions or {}, start
        self.indices = {}   # the name of an index in the entry: n or k in the language
        self.x = "x"        # what the variable stands for: something else inside of G(x^2)
        self.inside = []    # the definitions that are being written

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
        text = bracketed(text, PRODUCT)
        return f"{power}*{text}" if exponent > 0 else f"{text}/{power}"

    def text(self, tree):
        return self.flat(self.write(tree))

    def is_variable(self, tree):
        return tree[0] == "name" and tree[1] in self.variables and tree[1] not in self.indices

    def has_variable(self, tree):
        if self.is_variable(tree) or tree[0] in ("name", "call") and (
                tree[1].rstrip("'") == self.unknown or tree[1] in self.definitions or tree[1] in EISENSTEIN):
            return True
        parts = tree[2] if tree[0] == "call" else tree[1:]
        return any(isinstance(part, tuple) and self.has_variable(part) for part in parts)

    @staticmethod
    def constant(tree):
        """The number that a tree without letters stands for, or None."""
        kind = tree[0]
        if kind == "number":
            return Fraction(tree[1])
        if kind == "negative":
            value = Writer.constant(tree[1])
            return None if value is None else -value
        if kind in ("+", "-", "*", "/"):
            a, b = Writer.constant(tree[1]), Writer.constant(tree[2])
            if a is None or b is None or kind == "/" and b == 0:
                return None
            return a + b if kind == "+" else a - b if kind == "-" else a * b if kind == "*" else a / b
        return None

    # ---- each kind ----

    def write(self, tree):
        kind = tree[0]
        if kind == "number":
            return Fraction(0), str(tree[1])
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
        return self.call(tree[1], tree[2])

    def name(self, name):
        if name in self.indices:
            return self.indices[name]
        if name in self.variables:
            return self.x
        if name == self.unknown:
            return self.of_unknown(self.x)
        if name in self.definitions:
            return self.defined(name, self.x)
        if name in EISENSTEIN:
            return EISENSTEIN[name].format(b=bracketed(self.x))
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
        if sign == "/" and self.constant(a) is not None and self.x == "x":  # 1/x and 2/x^3 have no series of their own
            if self.is_variable(b):
                return first - 1, left
            if b[0] == "^" and self.is_variable(b[1]) and (exponent := self.constant(b[2])) is not None:
                return first - exponent, left
        if sign == "*" and left == "1":
            return first + second, right
        if sign == "/" and right == "1":
            return first - second, left
        left, right = bracketed(left, PRODUCT), bracketed(right, PRODUCT if sign == "*" else POWER)
        return first + second if sign == "*" else first - second, f"{left}{sign}{right}"

    def power(self, base, exponent):
        value = self.constant(exponent)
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
        """The language has one infinite sum with n, and in it a finite one with k."""
        letter = "n" if last is None else "k"
        if first is None:  # n = 0, 1, 2, ... and n = -1, -2, ...
            up = kind, index, ("number", 0), None, term
            down = kind, index, ("number", 1), None, self.negated(term, index)
            sign = "+" if kind == "sum" else "*"
            return f"{self.large_operator(*up)}{sign}{self.large_operator(*down)}"
        if letter in self.indices.values() or index in self.indices:
            if self.uses(term, {name for name, known in self.indices.items() if known == letter} - {index}):
                raise Unreadable("sums of the same kind inside each other")
        if (number := self.constant(first)) is not None:
            first = "number", number  # 1 for 0+1
        start = self.text(first) if last is None else f"{self.text(first)},{self.text(last)}"
        before, self.indices = self.indices, {
            name: known for name, known in self.indices.items() if known != letter} | {index: letter}
        try:
            return f"{kind}({letter}={start},{self.text(term)})"
        finally:
            self.indices = before

    def negated(self, tree, index):
        """The same with -n in place of n."""
        if tree == ("name", index):
            return "negative", tree
        if tree[0] == "call":
            return "call", tree[1], [self.negated(part, index) for part in tree[2]]
        return tree[:1] + tuple(self.negated(part, index) if isinstance(part, tuple) else part for part in tree[1:])

    def uses(self, tree, names):
        if tree[0] == "name":
            return tree[1] in names
        parts = tree[2] if tree[0] == "call" else tree[1:]
        return any(isinstance(part, tuple) and self.uses(part, names) for part in parts)

    # ---- functions ----

    def call(self, name, arguments):
        only = arguments[0]
        if name in self.indices or name in self.variables or name in CONSTANTS:  # x(1+x) is a product
            if len(arguments) != 1:
                raise Unreadable("a product with a comma")
            return self.product("*", ("name", name), only)
        if name == self.unknown and len(arguments) == 1:
            return Fraction(0), self.of_unknown(self.text(only))
        if self.unknown and name.rstrip("'") == self.unknown and self.text(only) == "x":
            return Fraction(0), "derivative(" * name.count("'") + "A" + ")" * name.count("'")
        if name in self.definitions and len(arguments) == 1:
            return Fraction(0), self.defined(name, self.text(only))
        if self.has_variable(only):
            return self.series_function(name, arguments)
        if re.fullmatch(r"A\d{6}", name) and len(arguments) == 1:
            return Fraction(0), f"{name}({self.text(only)})"
        if name in OF_NUMBERS and len(arguments) == (2 if OF_NUMBERS[name] == "binomial" else 1):
            return Fraction(0), f"{OF_NUMBERS[name]}({','.join(map(self.text, arguments))})"
        if name == "sigma" and len(arguments) == 2 and self.constant(arguments[1]) in (2, 3, 4, 5):
            return Fraction(0), f"A{1155 + int(self.constant(arguments[1])):06}({self.text(only)})"
        if name in ("exp", "sqrt"):
            raise Unreadable("a number that isn't a fraction")
        raise Unreadable(f"the function {name}")

    def series_function(self, name, arguments):
        only = arguments[0]
        zero = Fraction(0)
        if self.ramanujan and name == "f" and len(arguments) == 2:
            return zero, f"theta({self.text(only)},{self.text(arguments[1])})"
        if len(arguments) != 1:
            raise Unreadable(f"the function {name}")
        if name == "eta":
            exponent = self.monomial(only)
            return exponent / 24, f"eta({self.text(only)})"
        if name.startswith("theta_") and self.variables == "z":  # q = exp(pi i z), so theta_3(4z) is theta_3(q^4)
            factor = 1 if self.is_variable(only) else self.constant(only[1]) if only[0] == "*" else None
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
        if name in SAME:
            if name == "integral" and self.x != "x":
                raise Unreadable("an integral inside of another function")
            return zero, f"{SAME[name]}({self.text(only)})"
        if name in ONE_OVER:
            if ONE_OVER[name] in ("cos", "cosh"):
                return zero, f"1/{ONE_OVER[name]}({self.text(only)})"
            y = self.text(only)  # these start with 1/y
            if only != ("name", "x"):
                raise Unreadable(f"{name} of something that isn't x")
            return Fraction(-1), f"x/{ONE_OVER[name]}({y})"
        if name in REVERSION:
            if self.x != "x":
                raise Unreadable("a reversion inside of another function")
            return zero, f"reverse({self.text(only)})"
        raise Unreadable(f"the function {name}")

    def monomial(self, tree):
        """The k of x^k or 2 x^k"""
        if self.x != "x":
            raise Unreadable("eta inside of another function")
        if self.is_variable(tree):
            return Fraction(1)
        if tree[0] == "^" and self.is_variable(tree[1]) and (value := self.constant(tree[2])) is not None:
            return value
        raise Unreadable("eta of something that isn't a power of x")

    # ---- the unknown A(x), and series with a name of their own ----

    def of_unknown(self, y):
        if self.inside:
            raise Unreadable("a definition with the unknown series in it")
        return "A" if y == "x" else f"A({y})"

    def defined(self, name, y):
        """G(y), where the entry says what G(x) is. If that has a G(x) in it again, it is an equation to solve."""
        if name in self.inside:
            if name != self.inside[-1] or y != self.x:
                raise Unreadable("a definition with G(x^2) or similar in it")
            return "A"
        body, before = self.definitions[name], self.x
        self.x = y
        self.inside.append(name)
        try:
            recursive = self.uses_function(body, name)
            if recursive and re.search(r"\bA\b", y):  # that A would become the one of this equation
                raise Unreadable("an unknown series in the equation of another one")
            text = self.text(body)
            return f"solve(A={text},{self.start})" if recursive else text
        finally:
            self.inside.pop()
            self.x = before

    def uses_function(self, tree, name):
        if tree[0] in ("name", "call") and tree[1].rstrip("'") == name:
            return True
        parts = tree[2] if tree[0] == "call" else tree[1:]
        return any(isinstance(part, tuple) and self.uses_function(part, name) for part in parts)


# ---- which formulas an entry has ----

SIGNED = re.compile(r"\s*(-|\[|\() *_[A-Z][^_]*_.*$")
# The start of a line: what kind of generating function, or what it says about A(x)
GF = r"(?P<kind>(?:l\. *|e\. *|o\. *)?g\. ?f\b\.?|(?:exponential |ordinary )?generating function)"
START = [
    re.compile(rf"(?:Expansion of |Coefficients (?:in|of) (?:the )?(?:power series |q-)?(?:expansion of )?)(?:the )?"
               rf"(?:{GF}(?:,? *[A-Z]\([a-z]\) *(?:satisfying|satisfies|=))?)?:?\s*", re.IGNORECASE),
    re.compile(rf"(?:The )?{GF}(?:,? *[A-Z]\([a-z]\))?(?: = Sum_\{{n>=\d\}} *a\(n\) *\*? *x\^n(?: */ *n!?)?)?,? *"
               r"(?:satisfies|satisfying|is|defined by)?(?: the)?(?: functional)?(?: equation)?:? *=? *(?:\(\w+\) *)?",
               re.IGNORECASE),
    re.compile(r"(?:\(\w+(?:\.\w)?\) *|_ *|\. *)?(?=[A-Z]\([a-z]\) *=)(?P<kind>)"),
    re.compile(r"a\(n\) *= *(?P<kind>(?:n! *\*? *)?)\[[a-z]\^n\] *"),
    re.compile(r"(?=(?:arc)?(?:sin|cos|tan|sec|csc|cot|sinh|cosh|tanh|sech|csch|coth|exp|log)\()(?P<kind>)"),
]
# Series that entries only name by their number: the coefficients of G = 1 + x*G^m
FUSS_CATALAN = {"A000108": 2, "A001764": 3, "A002293": 4, "A002294": 5, "A002295": 6, "A002296": 7, "A007556": 8}
NAMED = re.compile(r"\b([A-Za-z])(?:\([a-z]\))? *(?:is|=|denotes)? *(?:the )?(?:o\. ?)?g\. ?f\.,? *(?:of|for)? *"
                   r"\(?(A\d{6})\b")
OLD_PRODUCT = re.compile(r"\bProduct *\(?_?\{?(?=\()(.*?)\)?[;,] *([a-z]) *= *(\d+) *\.\. *(?:infinity|oo|inf)\b\)?",
                         re.IGNORECASE)
# The coefficients of x^n in f(x)^n are those of x*R'(x)/R(x), where R is the reversion of x/f(x) (Lagrange)
DIAGONAL = re.compile(r"(?:a\(n\) *(?:=|is the) *)?(?:the )?"
                      r"(?:\[x\^n\]|coefficient of x\^n in(?: the)?(?: expansion of)?) *", re.IGNORECASE)
WHERE = re.compile(r"\b(?:where|with|and|such that|if|when)\b *", re.IGNORECASE)
DEFINITION = re.compile(r"\b([A-Za-z])(?:\(([a-z])\))? *= *")
VARIABLE = re.compile(r"\bin powers? of ([a-z])\b")
TOO_MUCH = 400  # characters of a formula


def variable_of(line):
    if match := VARIABLE.search(line):
        return match[1]
    if match := re.search(r"\b[A-Z]\(([a-z])\)", line):
        return match[1]
    letters = set(re.findall(r"(?<![A-Za-z_])([xqzt])(?![A-Za-z_])", line))
    return next((letter for letter in "xqzt" if letter in letters), "x")


def definitions_in(line, unknown):
    """{name: tree} for "where C(x) = 1 + x*C(x)^2 is the g.f. of ..." """
    found = {}
    for match in NAMED.finditer(line):
        if match[2] in FUSS_CATALAN and match[1] != unknown:
            found[match[1]] = read(f"1+x*{match[1]}(x)^{FUSS_CATALAN[match[2]]}")[0]
    where = WHERE.search(line)
    if not where:
        return found
    for match in DEFINITION.finditer(line, where.end()):
        name = match[1]
        if name in found or name == unknown or name in "xqzt":
            continue
        try:
            found[name] = read_whole(line[match.end():])[0]
        except Unreadable:
            pass
    return found


def readings(line):
    """(kind, the formula and what follows) for everything in a line that could be a generating function"""
    line = re.sub(r"\bd/dx *([A-Z])\(x\)", r"\1'(x)", SIGNED.sub("", line))
    line = OLD_PRODUCT.sub(r"Product_{\2>=\3} (\1)", line)
    for pattern in START:
        if match := pattern.match(line):
            yield (match["kind"] or "").lower(), line[match.end():]
    # in the middle of a line, such as "Number of trees with n nodes. G.f.: ..."
    for match in re.finditer(rf"(?<=[.;:] ){GF}:? *(?:[A-Z]\([a-z]\))? *(?:satisfies|=)?:? *", line, re.IGNORECASE):
        yield match["kind"].lower(), line[match.end():]


def sides(formula):
    """The trees between the equal signs: [A(x), 1+x*A(x)^2]"""
    found = []
    while True:
        try:
            tree, rest = read(formula)
        except Unreadable:  # such as the first terms, in "A(x) = 1/(1-x) = 1 + x + ..."
            if found:
                return found
            raise
        if re.match(r"\s*=(?!=)", rest):
            found.append(tree)
            formula = rest.lstrip()[1:]
            continue
        if END.match(rest):
            found.append(tree)
        elif not found:
            raise Unreadable(f"what comes after it: {rest[:20]}")
        return found


def derivative_of(tree, unknown):
    return tree == ("call", unknown + "'", [("name", "x")])


def is_other(tree, unknown):
    """Has it A of something else, or a power of A?"""
    if tree[0] == "call" and tree[1] == unknown and tree[2][0][0] != "name" or tree[0] == "^":
        return True
    parts = tree[2] if tree[0] == "call" else tree[1:]
    return any(isinstance(part, tuple) and is_other(part, unknown) for part in parts)


def is_unknown(tree, unknown, variable):
    return tree == ("name", unknown) or tree == ("call", unknown, [("name", variable)])


def diagonal(line):
    """For "a(n) = [x^n] f(x)^n" and "coefficient of x^n in the expansion of f(x)^(2*n)", as text, or None"""
    match = DIAGONAL.match(line)
    if not match:
        return None
    n = "name", "n"
    try:
        tree, _ = read_whole(line[match.end():TOO_MUCH])
        writer = Writer()
        if tree[0] != "^":
            return None
        base, exponent = bracketed(writer.text(tree[1])), tree[2]
        if exponent == ("+", n, ("number", 1)):
            return f"derivative(reverse(x/{base}))"
        if exponent == n:
            times = Fraction(1)
        elif exponent[0] != "*" or exponent[2] != n or (times := writer.constant(exponent[1])) is None:
            return None
        base = f"reverse(x/{base})" if times == 1 else f"reverse(x/{base}^{bracketed(str(times))})"
        return f"x*derivative({base})/{base}"
    except (Unreadable, RecursionError):
        return None


def find_unknown(line, formula, trees, variable):
    """The name of the series that the formula is an equation for, or None if it isn't an equation"""
    names = re.search(r"\b([A-Z])\([a-z]\)", formula)
    if not names:
        return None
    if any(is_unknown(tree, names[1], variable) for tree in trees):
        return names[1]
    # Otherwise it can also be a series that the line explains further on, as in "C(x)^2, where C(x) = ..."
    return None if len(trees) == 1 or names[1] in definitions_in(line, None) else names[1]


def possible_starts(line, unknown, trees, terms, offset):
    """What the unknown series could start with, the most likely first"""
    if known := re.search(rf"\b{unknown}\(0\) *= *(\d+)", line):
        starts = [int(known[1])]
    else:
        starts = [terms[0], 0, 1] if offset == 0 else [0, 1, terms[0]]
    starts = [bracketed(str(start)) for start in dict.fromkeys(starts)]
    if any(is_other(tree, unknown) for tree in trees):  # for A(A(x)) or a power of A, A'(0) has to be known too
        first = terms[1 - offset] if offset in (0, 1) and len(terms) > 1 else 1
        slope = "x" if first == 1 else f"{bracketed(str(first))}*x"
        starts.insert(1, f"{terms[0]}+{slope}" if offset == 0 and terms[0] else slope)
    return starts


def equations(trees, unknown, variable, starts, writer_for):
    """solve(...) for each two sides that are next to each other"""
    def uses_unknown(tree):
        return Writer(variable).uses_function(tree, unknown)

    for left, right in zip(trees, trees[1:]):
        if is_unknown(right, unknown, variable):
            left, right = right, left
        if not uses_unknown(right) and (not uses_unknown(left) or is_unknown(left, unknown, variable)):
            continue  # there is no equation to solve
        for start in starts:
            writer = writer_for(start, unknown)
            try:
                if derivative_of(left, unknown) and variable == "x":
                    yield f"solve(A={start}+integral({writer.text(right)}),{start})"
                else:
                    yield f"solve({writer.text(left)}={writer.text(right)},{start})"
            except (Unreadable, RecursionError):
                break


def written(line, formula, terms, offset):
    """The formula in the language of the calculator, as [(e, text)] for x^e times the text. Several if it isn't clear
    what an unknown series starts with."""
    formula = formula[:TOO_MUCH]
    try:
        trees = sides(formula)
    except (Unreadable, RecursionError):
        return
    variable = variable_of(line)
    ramanujan = "ramanujan" in line.lower() or re.search(r"\b(phi|psi|chi)\(-?[xq]", line) is not None
    unknown = find_unknown(line, formula, trees, variable)
    definitions = definitions_in(line, unknown)

    def writer_for(start, name=None):
        return Writer(variable, ramanujan, name, definitions, start)

    named = unknown and any(is_unknown(tree, unknown, variable) for tree in trees)
    if len(trees) == 1 or named or not unknown:  # the sides without the unknown series say what it is
        for tree in trees:
            if unknown and Writer(variable).uses_function(tree, unknown):
                continue
            for start in ("1", "0") if definitions else ("1",):
                try:
                    yield writer_for(start).write(tree)
                except (Unreadable, RecursionError):
                    break
    if unknown:
        starts = possible_starts(line, unknown, trees, terms, offset)
        for text in equations(trees, unknown, variable, starts, writer_for):
            yield Fraction(0), text


def suggestion(kind, exponent, text, factorials):
    """a(n) belongs to x^(n + shift) of the text. fit_series tries other coefficients if this doesn't fit."""
    if kind.startswith("l"):  # a(n) x^n / n
        if exponent != 0:
            raise Unreadable("a logarithmic one with a power of x")
        return f"0 1 0 x*derivative({text})"
    if exponent.denominator == 1 and (exponent > 0 or exponent < 0 and factorials):
        exponent, text = Fraction(0), Writer.flat((exponent, text))
    return f"{factorials} 1 {-exponent if exponent.denominator == 1 else 0} {text}"


def suggestions(text, terms, offset):
    """All generating functions that an entry states as a fact, the name first. text: the entry in the OEIS format."""
    facts, _, _ = split_lines(text)
    exponential_name = any(re.search(r"\be\. ?g\. ?f\.|exponential", line[11:], re.IGNORECASE)
                           for line in text.splitlines() if line.startswith("%N"))
    found = {}
    for line in facts:
        if "dirichlet" in line.lower():
            continue
        if made := diagonal(SIGNED.sub("", line)):
            found.setdefault(f"0 1 0 {made}")
        for kind, formula in readings(line):
            factorials = 1 if kind.startswith(("e", "n!")) or not kind and (
                exponential_name or re.search(r"\d!", line)) else 0
            for exponent, written_text in written(line, formula, terms, offset):
                try:
                    found.setdefault(suggestion(kind, exponent, written_text, factorials))
                except Unreadable:
                    pass
                if len(found) >= MOST_SUGGESTIONS:
                    return list(found)
    return [known for known in found if re.search(r"x|A", known.split(" ", 3)[3])]
