"""Reads formulas as people write them in OEIS entries, such as "(1 - 2x)/Product_{k>=1} (1 - x^k)", into trees.

It only knows numbers, operators, brackets, names, and sums and products. Whether a name such as sinh makes sense is up
to series_writer.py. The formulas are data, and never run as code. Anything else is an Unreadable error.
"""

import re
from fractions import Fraction
from math import gcd


class Unreadable(Exception):
    pass


# ---- from text to a tree ----
#
# A tree is a tuple:
#   ("number", 5), ("name", "x"), ("+", a, b) and the same for - * / ^, ("negative", a), ("factorial", a)
#   ("call", "exp", [trees])
#   ("sum" or "product", index, first, last, tree), with last = None for an infinite one, and also first = None if it is
#   over all whole numbers

#   ("sum" or "product", index, number, "divisors", tree), over the divisors of a number
#   ("sum" or "product", index, number, "primes", tree), over the primes that divide a number
#   ("list", [trees]), only as the argument of a function
#   ("series", 108, "g"), the generating function of A000108, or with "e" its exponential one

TOKEN = re.compile(r"\s*(\d+|Series_Reversion|[A-Za-z][A-Za-z0-9]*(?:_\d+)?'*|_|>=|<=|\.\.\.|\.\.|[-+*/^(),;|!=<>{}])")
BRACKETS = str.maketrans("[]", "()")
# other ways to write the same
REWRITE = [
    (re.compile(r"\*\*"), "^"),
    (re.compile(r"\^\{([^{}]*)\}"), r"^(\1)"),  # x^{i+j}
    (re.compile(r"\b(Sum|Product|Prod|sum|product) +(?=[_{]*\{)"), r"\1_"),  # product {k >= 1}
    (re.compile(r"\b\d?_?\d*F\d?_?\d*(?= *\( *[\[(\d])|\b\d+F\d+(?= *\()|"
                r"\b[Hh]ypergeom(?:etric)?(?:\w*F\w*|PFQ)?(?= *\()"), "hypergeom"),
    (re.compile(r"\bBessel_?([IJ])_?\{?(\d+)\}? *\("), r"Bessel\1(\2,"),
    (re.compile(r"\bBessel_([IJ])(?= *\()"), r"Bessel\1"),
    (re.compile(r"\b([IJ])_(\d+) *\("), r"Bessel\1(\2,"),
    (re.compile(r"\bE('+)_(\d+)"), r"E_\2\1"),
    (re.compile(r"\bsigma_([a-z]|\([^()]*\))\(([^()]*)\)"), r"sigma(\2,\1)"),
    (re.compile(r"\)\.(?=[a-z]+\()"), ")*"),  # tan(x).exp(x)
    (re.compile(r"\btheta([234])(?= *\()"), r"theta_\1"),
    (re.compile(r"\b[eE]\. ?g\. ?f\.?,? *(?:of|for) *(?:sequence )?(?:\((A\d{6})\)|(A\d{6})\b)"), r"EGF\1\2"),
    (re.compile(r"\b(?:[oO]\. ?)?[gG]\. ?f\.?,? *(?:of|for) *(?:sequence )?(?:\((A\d{6})\)|(A\d{6})\b)"), r"OGF\1\2"),
]
SUM = {"Sum": "sum", "sum": "sum", "Product": "product", "product": "product", "Prod": "product", "prod": "product",
       "PRODUCT": "product"}
LONG = "PRODUCT"  # everything up to the end of the bracket is in it: Product_{k=1..n} (n+1-k) + k*x
INFINITE = {"oo", "infinity", "inf", "Infinity", "infty"}
PLAIN_FUNCTIONS = {"sin", "cos", "tan", "sec", "csc", "cot", "sinh", "cosh", "tanh", "exp", "log"}  # as in sin 2x
CONSTANTS = {"Pi", "pi", "E", "e", "gamma", "infinity", "oo", "I", "i"}
# After a formula. Otherwise what comes next could be a part of it that the reader doesn't know.
END = re.compile(r"\s*($|\.(?!\.)|[;,:=~]|- _|\((?!\d)|(in|where|with|for|is|and|or|if|when|about|satisf\w+|such|due|at"
                 r"|by|from|odd|even|to|then|the|see|as|cf|are|has|also)\b)", re.IGNORECASE)


class Reader:
    """Reads as much as it can from the start of a text."""

    def __init__(self, text):
        text = text.translate(BRACKETS)
        for pattern, replacement in REWRITE:
            text = pattern.sub(replacement, text)
        self.text = text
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
        terms = [tree]
        while self.peek() in ("+", "-"):
            sign = self.take()
            if self.peek() == "...":
                if sign == "-":
                    raise Unreadable("a ...")
                return self.sum_with_dots(terms)
            term = self.product()
            tree = sign, tree, term
            terms.append(term if sign == "+" else ("negative", term))
        return tree

    def sum_with_dots(self, terms):  # A(x) + A(x^2)/2 + A(x^3)/3 + ..., or with + (k+1)*x^k after it
        self.take()
        last = self.product() if self.accept("+") else None
        return with_dots("+", terms, last)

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
            if self.peek() == "..." and tree[0] == "*" or re.match(r"\s*\*\s*\.\.\.", self.text[self.at:]):
                tree = self.dots(tree)
            elif self.peek() in ("*", "/"):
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

    def dots(self, tree):  # (1+q)(1+q^3)...(1+q^(2n-1)), or without an end
        self.accept("*")
        self.take()
        self.accept("*")
        last = self.power() if self.starts_value() else None
        return with_dots("*", factors_of(tree), last)

    def signed(self):
        if self.accept("-"):
            return "negative", self.signed()
        self.accept("+")
        return self.power()

    def power(self):
        tree = self.single()
        while self.accept("!"):
            tree = ("call", "double_factorial", [tree]) if self.accept("!") else ("factorial", tree)
        return ("^", tree, self.signed()) if self.accept("^") else tree

    def single(self):
        token = self.take()
        if token.isdigit():
            if self.text[self.at:self.at + 2].strip()[:1] == "." and re.match(r"\.\d", self.text[self.at:]):
                raise Unreadable("a decimal number")
            return "number", int(token)
        if token == "(":
            tree = self.expression()
            if self.peek() == ";":
                return self.pochhammer(tree)
            self.expect(")")
            return tree
        if token == "d" and self.text[self.at:self.at + 3] == "/dx":  # d/dx x*A(x)
            self.at += 3
            return "call", "derivative", [self.product()]
        if re.fullmatch(r"[OE]GFA\d{6}", token):
            if self.peek() == "(":
                raise Unreadable("a remark after a sequence")
            return "series", int(token[4:]), token[0]
        if token in SUM:
            return self.large_operator(SUM[token], token == LONG)
        if token in ("Integral", "integral", "Integral_", "INTEGRAL"):
            return self.integral()
        if not token[0].isalpha():
            raise Unreadable(f"a {token}")
        if self.peek() == "(":
            arguments = self.arguments(token == "hypergeom")
            return "call", token, arguments
        if token in PLAIN_FUNCTIONS and re.match(r"\s*(\d+ *\*? *)?[a-z]\b", self.text[self.at:]):  # sin 2x
            argument = self.power()
            if argument[0] == "number":
                self.accept("*")
                argument = "*", argument, self.power()
            return "call", token, [argument]
        return "name", token

    def arguments(self, lists=False):  # with lists, as in hypergeom([1/2,1/2],[1],x) and 2F1(1/2,1/2;1;x)
        self.expect("(")
        groups, found = [], [self.argument(lists)]
        while self.peek() in (",", ";"):
            if self.take() == ";":
                groups.append(("list", found))
                found = []
            found.append(self.argument(lists))
        self.expect(")")
        return groups + found

    def argument(self, lists):
        before = self.at
        if lists and self.accept("("):
            try:
                found = [] if self.peek() == ")" else [self.expression()]
                while self.accept(","):
                    found.append(self.expression())
                self.expect(")")
                if self.peek() in (",", ";"):
                    return "list", found
            except Unreadable:
                pass
            self.at = before
        return self.expression()

    def pochhammer(self, first):  # after (a in (a; q)_n, the product of 1 - a q^k for k = 0, ..., n - 1
        self.take()
        base = self.expression()
        self.expect(")")
        self.expect("_")
        bracket = {"{": "}", "(": ")"}.get(self.peek())
        if bracket:
            self.take()
        count = None if self.peek() in INFINITE and self.take() else self.expression() if bracket else self.single()
        if bracket:
            self.expect(bracket)
        last = count and ("-", count, ("number", 1))
        factor = "-", ("number", 1), ("*", first, ("^", base, ("name", "k")))
        return "product", "k", ("number", 0), last, factor

    def large_operator(self, kind, long=False):  # Sum_{n>=1}, Sum_{k=0..n}, Product_{k>0}
        if self.peek() == "(":
            return self.operator_as_function(kind)
        self.expect("_")
        close = {"{": "}", "(": ")"}.get(self.take())
        if not close:
            raise Unreadable("a sum without bounds")
        index, relation = self.take(), self.take()
        if index.isalpha() and relation in ("|", "divides"):
            number = self.expression()
            only_primes = index == "p"  # nobody uses this letter for all divisors
            if self.accept(","):
                self.expect(index)
                self.accept("is")
                self.expect("prime")
                only_primes = True
            self.expect(close)
            return kind, index, number, "primes" if only_primes else "divisors", self.term()
        if index == "p" and relation == "prime" and re.match(r"\s*, *(?!p\b)[a-z] *(>=|>|=)", self.text[self.at:]):
            return self.over_powers_of_primes(kind, close)
        if index.isalpha() and relation == "in" and re.fullmatch(r"A\d{6}", self.peek()):  # the terms of a sequence
            name = self.take()
            self.expect(close)
            term = without_calls(self.term(), index)
            return kind, "k_", ("number", 1), None, replaced(term, ("name", index), ("call", name, [("name", "k_")]))
        if index == "p" and relation == "prime":  # the k-th prime for k = 1, 2, 3, ..., or from a number on
            first = 1
            if self.peek() == ",":
                before = self.at
                self.take()
                if self.take() == "p" and self.take() in ("|", "divides"):  # p prime, p|n
                    number = self.expression()
                    self.expect(close)
                    return kind, index, number, "primes", self.term()
                self.at = before
            if self.peek() in (">=", ">"):
                relation, least = self.take(), self.take()
                if not re.fullmatch(r"\d{1,3}", least):
                    raise Unreadable("bounds of a sum")
                least = int(least) + (relation == ">")
                first += sum(all(n % d for d in range(2, n)) for n in range(2, least))
            classes = self.prime_classes() if self.accept(",") else [None]
            self.expect(close)
            term = without_calls(self.term(), "p")
            trees = []
            for which in classes:  # a sum or product for each class
                prime = "call", "prime", [("name", "k"), *[("number", n) for n in which or ()]]
                trees.append((kind, "k", ("number", first if which is None else 1), None, replaced(term, ("name", "p"), prime)))
            tree = trees[0]
            for other in trees[1:]:
                tree = "+" if kind == "sum" else "*", tree, other
            return tree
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
        together = []  # Sum_{i,k>0}: the same bounds for both
        while relation == "," and len(together) < 3:
            together.append(index)
            index, relation = self.take(), self.take()
            if not index.isalpha():
                raise Unreadable("bounds of a sum")
        first, last = self.bounds(relation)
        others = [(name, first, last) for name in together]
        while self.accept(","):  # Sum_{i>=1, j>=1}
            other, relation = self.take(), self.take()
            if not other.isalpha() or relation == "|":
                raise Unreadable("bounds of a sum")
            others.append((other, *self.bounds(relation)))
        self.expect(close)
        tree = self.expression() if long else self.term()
        for other in reversed(others):
            tree = kind, *other, tree
        return kind, index, first, last, tree

    def over_powers_of_primes(self, kind, close):
        """Sum_{p prime, k>=2} x^(p^k), after "p prime" """
        self.expect(",")
        other, relation = self.take(), self.take()
        bounds = self.bounds(relation)
        self.expect(close)
        term = replaced(without_calls(self.term(), "p"), ("name", "p"), ("call", "prime", [("name", "k_")]))
        return kind, "k_", ("number", 1), None, (kind, other, *bounds, term)

    def prime_classes(self):
        """[(a, q)] after "p prime," in "p prime, p == 1, 3 (mod 8)" """
        self.expect("p")
        self.expect("=")
        self.accept("=")
        residues = [self.take()]
        while self.accept(","):
            residues.append(self.take())
        bracket = self.accept("(")
        if self.take() != "mod":
            raise Unreadable("a class of primes")
        modulus = self.take()
        if bracket:
            self.expect(")")
        if not all(map(str.isdigit, [*residues, modulus])) or not 3 <= int(modulus) <= 100:
            raise Unreadable("a class of primes")
        q = int(modulus)
        found = sorted({int(a) % q for a in residues})
        if any(gcd(a, q) != 1 for a in found):
            raise Unreadable("a class of primes")
        return [(a, q) for a in found]

    def bounds(self, relation):
        """(first, last) after "n =", "n >=" or "n >" """
        first, last = self.expression(), None
        if relation == ">":
            first = "+", first, ("number", 1)
        elif relation == "=":
            self.expect("..")
            self.accept("+")
            if self.peek() in INFINITE:
                self.take()
            else:
                last = self.expression()
        elif relation != ">=":
            raise Unreadable("bounds of a sum")
        return first, last

    def operator_as_function(self, kind):
        """sum(k=0, n, x^k) or sum(k>=0, x^k), and the other way around, as in sum(x^k, k=0..n)"""
        before = self.at
        self.take()
        index = self.peek()
        if index.isalpha():
            self.take()
            if self.peek() in ("=", ">=", ">"):
                relation, first, last = self.take(), self.expression(), None
                if relation == ">":
                    first = "+", first, ("number", 1)
                if relation == "=" and self.accept(".."):
                    last = None if self.peek() in INFINITE and self.take() else self.expression()
                elif relation == "=":
                    self.expect(",")
                    last = None if self.peek() in INFINITE and self.take() else self.expression()
                self.expect(",")
                tree = self.expression()
                self.expect(")")
                return kind, index, first, last, tree
        self.at = before + 1 + (len(self.text[before:]) - len(self.text[before:].lstrip()))
        tree = self.expression()
        if self.peek() not in (",", ";"):
            raise Unreadable("a sum without bounds")
        self.take()
        index, relation = self.take(), self.take()
        if not index.isalpha():
            raise Unreadable("a sum without an index")
        first, last = self.bounds(relation)
        self.expect(")")
        return kind, index, first, last, tree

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


# ---- helpers for trees ----

def parts_of(tree):
    """The trees inside of a tree"""
    if tree[0] == "call":
        return tree[2]
    if tree[0] == "list":
        return tree[1]
    return [part for part in tree[1:] if isinstance(part, tuple)]


def with_parts(tree, change):
    """The same tree, with each part changed"""
    if tree[0] == "call":
        return "call", tree[1], [change(part) for part in tree[2]]
    if tree[0] == "list":
        return "list", [change(part) for part in tree[1]]
    return tree[:1] + tuple(change(part) if isinstance(part, tuple) else part for part in tree[1:])


def replaced(tree, old, new):
    return new if tree == old else with_parts(tree, lambda part: replaced(part, old, new))


def without_calls(tree, name):
    """p(p + 2) is a product if p is a number."""
    if tree[0] == "call" and tree[1] == name and len(tree[2]) == 1:
        tree = "*", ("name", name), tree[2][0]
    return with_parts(tree, lambda part: without_calls(part, name))


def names_in(tree):
    if tree[0] == "name":
        return {tree[1]}
    return set().union({tree[1]} if tree[0] == "call" else set(), *map(names_in, parts_of(tree)))


def constant(tree):
    """The number that a tree without letters stands for, or None."""
    return value[0] if (value := polynomial(tree, None)) is not None and len(value) == 1 else None


def trimmed(coefficients):
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def polynomial(tree, index):
    """The coefficients of 1, n, n^2, ... if a tree is a polynomial in the index, or None. Without one: a number."""
    kind = tree[0]
    if kind == "number":
        return [Fraction(tree[1])]
    if kind == "name":
        return [Fraction(0), Fraction(1)] if index is not None and tree[1] == index else None
    if kind not in ("negative", "+", "-", "*", "/", "^", "call"):
        return None
    if kind == "call":  # n(n+1) is a product
        if tree[1] != index or index is None or len(tree[2]) != 1:
            return None
        return polynomial(("*", ("name", index), tree[2][0]), index)
    a = polynomial(tree[1], index)
    if a is None:
        return None
    if kind == "negative":
        return [-c for c in a]
    b = polynomial(tree[2], index)
    if b is None:
        return None
    if kind in ("+", "-"):
        sign, length = 1 if kind == "+" else -1, max(len(a), len(b))
        a, b = a + [Fraction(0)] * (length - len(a)), b + [Fraction(0)] * (length - len(b))
        return trimmed([x + sign * y for x, y in zip(a, b)])
    if kind == "/":
        return [c / b[0] for c in a] if len(b) == 1 and b[0] != 0 else None
    if kind == "^":
        if len(b) != 1 or b[0].denominator != 1 or not 0 <= b[0] <= 9:
            return None
        result = [Fraction(1)]
        for _ in range(int(b[0])):
            result = times(result, a)
        return result
    return times(a, b)


def times(a, b):
    result = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i + j] += x * y
    return trimmed(result)


def value_at(coefficients, n):
    return sum(c * n ** i for i, c in enumerate(coefficients))


def tree_of(coefficients, index):
    """A polynomial as a tree, with its highest power first"""
    tree = None
    for i in reversed(range(len(coefficients))):
        c = coefficients[i]
        if c == 0:
            continue
        power = ("name", index) if i == 1 else ("^", ("name", index), ("number", i))
        size = ("number", abs(c.numerator))
        term = size if i == 0 else power if abs(c.numerator) == 1 else ("*", size, power)
        if c.denominator != 1:
            term = "/", term, ("number", c.denominator)
        tree = ("negative", term) if tree is None and c < 0 else term if tree is None else ("+-"[c < 0], tree, term)
    return tree or ("number", 0)


def factors_of(tree):
    return factors_of(tree[1]) + [tree[2]] if tree[0] == "*" else [tree]


def normal(tree):
    """The same tree with every polynomial in it written in one way, so that 1+q^1 and 1+q are equal"""
    for index in sorted(names_in(tree)):
        if (found := polynomial(tree, index)) is not None:
            return tree_of(found, index)
    if (number := constant(tree)) is not None:
        return tree_of([number], "")
    tree = with_parts(tree, normal)
    if tree[0] == "*" and tree[1] == ("number", 1):
        return tree[2]
    return tree[1] if tree[0] in ("^", "*", "/") and tree[2] == ("number", 1) else tree


def with_dots(sign, given, last):
    """For the factors or terms before a "...", and the one after it, or None if it goes on forever"""
    if last and names_in(last) - {"q", "x", "t", "z"}:
        try:
            return product_with_dots(given, last) if sign == "*" else sum_up_to(given, last)
        except Unreadable:
            pass
    kind = "product" if sign == "*" else "sum"
    for start in range(min(3, len(given) - 1)):  # there can be others before it
        rest = given[start:]
        if len(rest) < (2 if last else 3):
            break
        found = in_common(rest[0], rest[1])
        if found is None or any(normal(replaced(found, INDEX, ("number", i))) != normal(part)
                                for i, part in enumerate(rest)):
            continue
        end = None
        if last:
            end = next((("number", i) for i in range(len(rest), MOST_WITH_DOTS)
                        if normal(replaced(found, INDEX, ("number", i))) == normal(last)), None)
            if not end:
                continue
        tree = kind, "k", ("number", 0), end, replaced(found, INDEX, ("name", "k"))
        for part in reversed(given[:start]):
            tree = sign, part, tree
        return tree
    raise Unreadable("a ...")


INDEX = "name", "index"
MOST_WITH_DOTS = 200


def in_common(first, second):
    """The tree that is the first one for index = 0 and the second one for index = 1, where every number in it goes up
    or down by the same in each step: 1-x^(index+2) for 1-x^2 and 1-x^3. None if they differ in another way."""
    if first == second:
        return first
    if first[0] == second[0] == "number":
        step = second[1] - first[1]
        change = "*", ("number", abs(step)), INDEX
        return "+" if step > 0 else "-", first, change
    if second[0] == "^" and first == second[1]:  # x and x^2
        first = "^", first, ("number", 1)
    if second[0] in ("*", "/") and first[0] != second[0]:  # x and 2*x, or A(x) and A(x^2)/2
        number = 1 if second[0] == "*" else 2
        first = ("*", ("number", 1), first) if number == 1 else ("/", first, ("number", 1))
    parts, others = parts_of(first), parts_of(second)
    if first[0] != second[0] or len(parts) != len(others) or first[0] in ("name", "sum", "product", "series") or (
            first[0] == "call" and first[1] != second[1]):
        return None
    common = [in_common(a, b) for a, b in zip(parts, others)]
    if None in common:
        return None
    return ("call", first[1], common) if first[0] == "call" else (
        "list", common) if first[0] == "list" else (first[0], *common)


def sum_up_to(given, last):  # 1 + 2x + 3x^2 + ... + (k+1)*x^k
    for index in sorted(names_in(last) - {"q", "x", "t", "z"}):
        for first in (0, 1):
            if all(normal(replaced(last, ("name", index), ("number", first + i))) == normal(term)
                   for i, term in enumerate(given)):
                return "sum", "j", ("number", first), ("name", index), replaced(last, ("name", index), ("name", "j"))
    raise Unreadable("a ...")


def product_with_dots(given, last):
    """For (1+q)(1+q^3)...(1+q^(2n-1)): the first factors and the last one, which says what they have in common"""
    for index in sorted(names_in(last) - {"q", "x", "t", "z"}):
        for first in (0, 1, 2):
            wanted = [normal(replaced(last, ("name", index), ("number", first + i))) for i in range(len(given))]
            for start in range(min(2, len(given) - 1)):  # there can be another factor before it
                if [normal(factor) for factor in given[start:]] == wanted[:len(given) - start]:
                    # the last one is for n itself
                    tree = ("product", "k", ("number", first), ("name", index),
                            replaced(last, ("name", index), ("name", "k")))
                    for factor in reversed(given[:start]):
                        tree = "*", factor, tree
                    return tree
    raise Unreadable("a ...")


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
