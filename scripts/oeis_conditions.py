"""Reads conditions on k from the Mathematica programs in OEIS entries, such as

  Select[Range[100], EulerPhi[#] == EulerPhi[# + 2] &]          as nth(k=1,n,A000010(k)=A000010(k+2))
  Do[If[DivisorSigma[1, n] > 3 n, Print[n]], {n, 1000}]         as nth(k=1,n,A000203(k)>3*k)

A Parser turns the text of a program into a tree, and a Converter turns that into the tree that oeis_pari.py makes for the same
program in PARI. The Translator there does the rest. The programs are data, and never run. Anything that isn't known here is an
Unreadable error, so that it gives no condition instead of a wrong one.

Trees of the Parser: ("number", 5), ("name", "x"), ("text", ...), ("slot", 1) for #1, ("call", function, [arguments]), ("list", [items]),
("part", x, [places]), ("binary", sign, a, b), ("negative", a), ("not", a), ("factorial", a), ("function", [names], body),
("compare", [a, sign, b, sign, c]), ("assign", a, b), ("sequence", [statements]), ("rule", a, b), ("pattern", name or None, condition or None)
"""

import re

from formula_trees import Unreadable
from oeis_code import COMMENT, SIGNATURE, mathematica, programs
from oeis_pari import ONE, TWO, ZERO, Column, Translator, Vector, compare, written

TOO_LONG = 3000  # characters of a program

# ---- from the text to a tree ----

TOKEN = re.compile(r'\s*(\d+(?:\.\d*)?|[A-Za-z$][A-Za-z0-9$]*|"[^"]*"|#\d*|===|=!=|@@@|:=|==|!=|<=|>=|&&|\|\||//|/@|/;|/\.|@@|\+\+|\+=|\*=|->|:>'
                   r"|;;|\[\[|[-+*/^!&=<>\[\](){},;@?_|.])")
COMPARISONS = {"==": "==", "===": "==", "!=": "!=", "=!=": "!=", "<": "<", "<=": "<=", ">": ">", ">=": ">="}
STARTS_FACTOR = re.compile(r"[A-Za-z$0-9#({]")


def lines_of(program):
    """The statements of a program. A line goes on inside brackets, after an operator, or if the next one is indented."""
    program = SIGNATURE.sub("", COMMENT.sub(" ", program))
    program = re.sub(r"\\\[(Equal|LessEqual|GreaterEqual|NotEqual|And|Or)\]",
                     lambda m: {"Equal": "==", "LessEqual": "<=", "GreaterEqual": ">=", "NotEqual": "!=", "And": "&&", "Or": "||"}[m[1]], program)
    program = re.sub(r"\[ +\[", "[[", program)
    program = program.replace("≤", "<=").replace("≥", ">=").replace("≠", "!=")
    program = re.sub(r"([-+*/=&|,@<>])\s*\n\s*", r"\1 ", re.sub(r"\n\s+", " ", program.replace("\\\n", "")))
    found, depth, start = [], 0, 0
    for i, letter in enumerate(program):
        depth += (letter in "([{") - (letter in ")]}")
        if letter in "\n;" and depth <= 0 and ";;" not in program[max(i - 1, 0):i + 2]:
            found.append(program[start:i])
            start, depth = i + 1, 0
    return [line.strip() for line in [*found, program[start:]] if line.strip()]


class Parser:
    def __init__(self, text):
        self.tokens, at, text = [], 0, text.rstrip()
        self.inside = 0  # how many brackets [[ are open
        while at < len(text):
            match = TOKEN.match(text, at)
            if not match:
                raise Unreadable(f"the text {text[at:at + 10]}")
            self.tokens.append(match[1])
            at = match.end()
        self.at, self.functions = 0, 0

    def peek(self, ahead=0):
        return self.tokens[self.at + ahead] if self.at + ahead < len(self.tokens) else ""

    def take(self):
        if not self.peek():
            raise Unreadable("the program ends too early")
        self.at += 1
        return self.tokens[self.at - 1]

    def accept(self, *tokens):
        return self.take() if self.peek() and self.peek() in tokens else None

    def expect(self, token):
        if not self.accept(token):
            raise Unreadable(f"no {token}")

    def whole(self):
        tree = self.sequence()
        if self.peek():
            raise Unreadable(f"a {self.peek()}")
        return tree

    def sequence(self):
        found = [self.assignment()]
        while self.accept(";"):
            if self.peek() in ("", ")", "]", ",", "}"):
                break
            found.append(self.assignment())
        return found[0] if len(found) == 1 else ("sequence", found)

    def assignment(self):
        left = self.applied_after()
        if self.accept("=", ":="):
            return "assign", left, self.assignment()
        if sign := self.accept("+=", "*="):
            return "assign", left, ("binary", sign[0], left, self.assignment())
        return left

    def applied_after(self):  # x // f
        tree = self.pure_function()
        while self.accept("//"):
            tree = "call", self.pure_function(), [tree]
        return tree

    def pure_function(self):  # #^2 + 1 &
        tree = self.rule()
        while self.accept("&"):
            self.functions += 1
            tree = self.with_names(tree)
            if self.accept("@"):
                tree = "call", tree, [self.prefixed()]
            elif self.accept("["):
                tree = "call", tree, self.until("]")
            else:
                tree = self.mapping(tree)
        return tree

    def with_names(self, body):
        slots = set()

        def change(tree):
            if isinstance(tree, list):
                return [change(part) for part in tree]
            if not isinstance(tree, tuple):
                return tree
            if tree[0] == "slot":
                slots.add(tree[1])
                return "name", f"slot{tree[1]}of{self.functions}"
            return tuple(change(part) if isinstance(part, (tuple, list)) else part for part in tree)
        body = change(body)
        return "function", [f"slot{i + 1}of{self.functions}" for i in range(max(slots, default=1))], body

    def rule(self):
        left = self.condition()
        if self.accept("->", ":>"):
            return "rule", left, self.condition()
        if self.peek() == "/.":
            raise Unreadable("a replacement")
        return left

    def condition(self):  # n_ /; n > 1
        left = self.either()
        if self.accept("/;"):
            if left[0] != "pattern":
                raise Unreadable("a condition")
            return "pattern", left[1], self.either()
        return left

    def either(self):
        left = self.both()
        while self.accept("||"):
            left = "binary", "||", left, self.both()
        return left

    def both(self):
        left = self.negation()
        while self.accept("&&"):
            left = "binary", "&&", left, self.negation()
        return left

    def negation(self):
        return ("not", self.negation()) if self.accept("!") else self.comparison()

    def comparison(self):
        chain = [self.sum()]
        while sign := self.accept(*COMPARISONS):
            chain += [COMPARISONS[sign], self.sum()]
        return chain[0] if len(chain) == 1 else ("compare", chain)

    def sum(self):
        left = self.product()
        while sign := self.accept("+", "-"):
            left = "binary", sign, left, self.product()
        return left

    def product(self):
        left = self.signed()
        while True:
            if sign := self.accept("*", "/"):
                left = "binary", sign, left, self.signed()
            elif STARTS_FACTOR.match(self.peek()):  # a space multiplies
                left = "binary", "*", left, self.power()
            else:
                return left

    def signed(self):
        if self.accept("-"):
            return "negative", self.signed()
        return self.signed() if self.accept("+") else self.power()

    def power(self):
        base = self.with_factorial()
        return ("binary", "^", base, self.signed()) if self.accept("^") else base

    def with_factorial(self):
        tree = self.mapped()
        while self.peek() == "!" and not STARTS_FACTOR.match(self.peek(1)):
            self.take()
            if self.peek() == "!":
                raise Unreadable("a double factorial")
            tree = "factorial", tree
        return tree

    def mapped(self):  # these go from right to left
        return self.mapping(self.prefixed())

    def mapping(self, left):
        if sign := self.accept("/@", "@@", "@@@"):
            return "call", ("name", {"/@": "Map", "@@": "Apply", "@@@": "MapApply"}[sign]), [left, self.mapped()]
        return left

    def prefixed(self):  # f @ x
        left = self.postfix()
        return ("call", left, [self.prefixed()]) if self.accept("@") else left

    def postfix(self):
        tree = self.single()
        while True:
            if self.accept("[["):
                places = [self.place()]
                while self.accept(","):
                    places.append(self.place())
                self.expect("]")
                self.expect("]")
                tree = "part", tree, places
            elif self.accept("["):
                tree = "call", tree, self.until("]")
            elif self.peek() == "++":
                raise Unreadable("a value that counts")
            else:
                return tree

    def place(self):
        if self.accept(";;"):
            if self.peek() in (",", "]"):
                return "name", "All"
            raise Unreadable("a part of a list")
        tree = self.assignment()
        if self.peek() == ";;":
            raise Unreadable("a part of a list")
        return tree

    def until(self, end):
        items = []
        if self.accept(end):
            return items
        while True:
            items.append(self.sequence())
            if self.accept(end):
                return items
            self.expect(",")

    def single(self):
        token = self.take()
        if token[0].isdigit():
            if not token.rstrip(".").isdigit():
                raise Unreadable("a decimal number")
            return "number", int(token.rstrip("."))
        if token[0] == '"':
            return "text", token[1:-1]
        if token[0] == "#":
            return "slot", int(token[1:] or 1)
        if token == "(":
            tree = self.sequence()
            self.expect(")")
            return tree
        if token == "{":
            return "list", self.until("}")
        if token == "_" or token[0].isalpha() and self.peek() == "_":
            name = None if token == "_" else token
            if name:
                self.take()
            if self.peek() == "_" or self.peek() == ".":
                raise Unreadable("another kind of pattern")
            if self.accept("?"):  # _?PrimeQ, and n_?EvenQ
                test = self.postfix()
                name = name or "tested"
                return "pattern", name, ("call", test, [("name", name)])
            if self.peek()[:1].isalpha():
                self.take()  # n_Integer
            return "pattern", name, None
        if token[0].isalpha():
            return "name", token
        raise Unreadable(f"a {token}")


# ---- from there to the trees of oeis_pari.py ----

SAME = {  # functions that only have another name there
    "EulerPhi": "eulerphi", "PrimeNu": "omega", "PrimeOmega": "bigomega", "MoebiusMu": "moebius", "PrimeQ": "isprime", "Divisors": "divisors",
    "SquareFreeQ": "issquarefree", "FactorInteger": "factor", "GCD": "gcd", "LCM": "lcm", "Prime": "prime", "PrimePi": "primepi", "Abs": "abs",
    "Sign": "sign", "Ceiling": "ceil", "Round": "round", "Sqrt": "sqrt", "Numerator": "numerator", "Denominator": "denominator",
    "Binomial": "binomial", "BitXor": "bitxor", "BitOr": "bitor", "BitAnd": "bitand", "Fibonacci": "fibonacci", "PartitionsP": "numbpart",
    "Factorial": "factorial", "CarmichaelLambda": "A002322", "Sort": "vecsort",
}
AROUND = {"Flatten", "Union", "Sort", "DeleteDuplicates", "Reap", "N", "First", "Quiet", "Parallelize", "Evaluate", "Timing"}  # of a list that is the sequence
ONCE = {"Union", "DeleteDuplicates"}
SCOPES = {"Module", "With", "Block"}


def call(name, *arguments):
    return "call", name, list(arguments)


def own(name):  # so that nothing is mistaken for a function of PARI
    return f"my_{name}"


def truth(x):
    return "binary", "!=", x, ZERO


class Converter:
    def __init__(self):
        self.new_names = 0
        self.assigned = {}  # {name: function} of f = Function[...] and f[n_] := ...

    def new_name(self):
        self.new_names += 1
        return f"new{self.new_names}"

    def is_name(self, tree, *names):
        return tree[0] == "name" and tree[1] in names and tree[1] not in self.assigned

    def is_call(self, tree, *names):
        return tree[0] == "call" and self.is_name(tree[1], *names)

    def function(self, tree, how_many=1):
        """A closure of PARI for the name of a function or a pure one"""
        if tree[0] == "function":
            names = tree[1] + [self.new_name() for _ in range(how_many - len(tree[1]))]
            return "closure", [own(name) for name in names], self.of(tree[2])
        if self.is_call(tree, "Function") and len(tree[2]) == 2:
            names = tree[2][0][1] if tree[2][0][0] == "list" else [tree[2][0]]
            if any(name[0] != "name" for name in names):
                raise Unreadable("a function")
            return "closure", [own(name[1]) for name in names], self.of(tree[2][1])
        names = [self.new_name() for _ in range(how_many)]
        return "closure", [own(name) for name in names], self.of(("call", tree, [("name", name) for name in names]))

    def test(self, tree):
        """A closure for a pattern such as _?PrimeQ, or for being equal to something"""
        if tree[0] == "pattern":
            if tree[2] is None:
                raise Unreadable("a pattern for anything")
            return "closure", [own(tree[1])], self.of(tree[2])
        name = own(self.new_name())
        return "closure", [name], ("binary", "==", ("name", name), self.of(tree))

    def how_many(self, numbers, test, wanted=True):
        """How many of a list fit, as a sum"""
        name = own(self.new_name())
        value = call(None, ("name", name))
        value = "closure_call", test, value[2]
        fits = truth(value) if wanted else ("not", value)
        return call("vecsum", call("apply", ("closure", [name], fits), numbers))

    def over(self, bounds, body, total):
        """A Sum, Product or Table with bounds such as {i, 1, n}"""
        if bounds[0] != "list" or not 2 <= len(bounds[1]) <= 3 or bounds[1][0][0] != "name":
            raise Unreadable("other bounds")
        name, *ends = bounds[1]
        inside = self.of(body)
        if len(ends) == 1 and (self.is_call(ends[0], "Divisors", "Range", "Select") or ends[0][0] == "list"):
            numbers = "set", inside, own(name[1]), self.of(ends[0]), None
            return numbers if total is None else call({"sum": "vecsum", "prod": "vecprod"}[total], numbers)
        first, last = (ONE, self.of(ends[0])) if len(ends) == 1 else map(self.of, ends)
        if total is None:
            return "set", inside, own(name[1]), ("range", first, last), None
        return call(total, ("assign", ("name", own(name[1])), first), last, inside)

    def of(self, tree):
        kind = tree[0]
        if kind == "number":
            return tree
        if kind == "name":
            if tree[1] in ("True", "False"):
                return "number", int(tree[1] == "True")
            return "name", own(tree[1])
        if kind in ("negative", "not", "factorial"):
            return kind, self.of(tree[1])
        if kind == "binary":
            return kind, tree[1], self.of(tree[2]), self.of(tree[3])
        if kind == "compare" and len(tree[1]) == 3 and tree[1][1] in ("==", "!=") and self.is_call(tree[1][0], *ONCE) and tree[1][2][0] == "list":
            same = self.same_set(tree[1][0][2][0], tree[1][2][1])
            return same if tree[1][1] == "==" else ("not", same)
        if kind == "compare":
            sides = [self.of(side) for side in tree[1][::2]]
            result = None
            for sign, a, b in zip(tree[1][1::2], sides, sides[1:]):
                part = "binary", sign, a, b
                result = part if result is None else ("binary", "&&", result, part)
            return result
        if kind == "list":
            return "list", [self.of(item) for item in tree[1]]
        if kind == "sequence":
            return "sequence", [self.of(item) for item in tree[1]]
        if kind == "assign":
            if tree[1][0] != "name":
                raise Unreadable("a change of something else")
            return "assign", ("name", own(tree[1][1])), self.of(tree[2])
        if kind == "function":
            return self.function(tree)
        if kind == "part":
            return self.part(tree[1], tree[2])
        if kind == "call":
            return self.call(tree[1], tree[2])
        raise Unreadable(f"a {kind}")

    def same_set(self, numbers, items):
        """Union[Last /@ FactorInteger[n]] == {1, 2}: all are one of these, and each of these is there"""
        if not items:
            raise Unreadable("a comparison with an empty list")
        numbers, items = self.of(numbers), [self.of(item) for item in items]
        name = own(self.new_name())
        is_one = None
        for item in items:
            same = "binary", "==", ("name", name), item
            is_one = same if is_one is None else ("binary", "||", is_one, same)
        result = self.none_or_some(numbers, ("closure", [name], is_one), True)
        for item in items:
            result = "binary", "&&", result, self.none_or_some(numbers, ("closure", [name], ("binary", "==", ("name", name), item)), False)
        return result

    # ---- parts of lists ----

    def part(self, whole, places):
        while whole[0] == "part" and len(whole[2]) == 1 and len(places) == 1:  # x[[1]][[2]]
            if self.is_name(whole[2][0], "All"):
                raise Unreadable("a part of a list")
            whole, places = whole[1], [whole[2][0], places[0]]
        if self.is_call(whole, "First", "Last") and len(whole[2]) == 1 and len(places) == 1:  # Last[FactorInteger[n]][[1]]
            places = [ONE if whole[1][1] == "First" else ("negative", ONE), places[0]]
            whole = whole[2][0]
        if self.is_call(whole, "Transpose") and len(whole[2]) == 1:
            places = [places[1] if len(places) == 2 else ("name", "All"), places[0]]
            whole = whole[2][0]
        if len(places) > 2:
            raise Unreadable("a part of a list of lists")
        table = self.of(whole)
        row = self.row(places[0], table)
        if len(places) == 1:
            if row is None:
                return table
            return "index", table, [row]
        which = {ONE: ONE, TWO: TWO, ("negative", ONE): TWO, ("negative", TWO): ONE}.get(places[1] if isinstance(places[1][1], (int, tuple)) else None)
        if which is None:
            raise Unreadable("a column")
        return "index", table, [row, which]

    def row(self, place, table):
        if self.is_name(place, "All"):
            return None
        if place[0] == "negative" and place[1][0] == "number":
            last = "length", ("transposed", table)
            return last if place[1] == ONE else ("binary", "-", last, ("number", place[1][1] - 1))
        return self.of(place)

    # ---- calls ----

    def call(self, function, x):
        if function[0] == "function" or self.is_call(function, "Function"):
            return "closure_call", self.function(function, len(x)), [self.of(argument) for argument in x]
        if function[0] != "name":
            raise Unreadable("a function of a function")
        name = function[1]
        if name in self.assigned:
            return call(own(name), *map(self.of, x))
        if name in SAME and x:
            return call(SAME[name], *map(self.of, x))
        if found := getattr(self, f"of_{name}", None):
            try:
                return found(*x)
            except TypeError as error:
                raise Unreadable(f"other arguments of {name}") from error
        if name[0].islower() or re.fullmatch(r"A\d{6}", name):  # A000005[n] can be a native sequence
            return call(name if name[0] == "A" else own(name), *map(self.of, x))
        raise Unreadable(f"the function {name}")

    def of_DivisorSigma(self, k, n):
        if k == ("negative", ONE):
            return "binary", "/", call("sigma", self.of(n)), self.of(n)
        return call("numdiv", self.of(n)) if k == ZERO else call("sigma", self.of(n)) if k == ONE else call("sigma", self.of(n), self.of(k))

    def of_CompositeQ(self, n):
        n = self.of(n)
        return "binary", "&&", ("binary", ">", n, ONE), ("not", call("isprime", n))

    def of_PrimePowerQ(self, n):
        return truth(call("isprimepower", self.of(n)))

    def of_LiouvilleLambda(self, n):
        return "binary", "^", ("negative", ONE), call("bigomega", self.of(n))

    def of_LucasL(self, n):
        n = self.of(n)
        return "binary", "+", call("fibonacci", ("binary", "-", n, ONE)), call("fibonacci", ("binary", "+", n, ONE))

    def of_IntegerExponent(self, n, p):
        return call("valuation", self.of(n), self.of(p))

    def of_NextPrime(self, n, step=ONE):
        if step == ONE:
            return call("nextprime", ("binary", "+", call("floor", self.of(n)), ONE))
        if step == ("negative", ONE):
            return call("precprime", ("binary", "-", call("ceil", self.of(n)), ONE))
        raise Unreadable("a prime further away")

    def of_Mod(self, a, b):
        return "binary", "%", self.of(a), self.of(b)

    def of_Divisible(self, a, b):
        return "binary", "==", self.of_Mod(a, b), ZERO

    def of_CoprimeQ(self, a, b):
        return "binary", "==", call("gcd", self.of(a), self.of(b)), ONE

    def of_EvenQ(self, n):
        return "binary", "==", ("binary", "%", self.of(n), TWO), ZERO

    def of_OddQ(self, n):
        return "binary", "==", ("binary", "%", self.of(n), TWO), ONE

    def of_IntegerQ(self, x):
        if self.is_call(x, "Sqrt") and len(x[2]) == 1:
            return call("issquare", self.of(x[2][0]))
        root = x[3] if x[:2] == ("binary", "^") else None
        if root and root[:3] == ("binary", "/", ONE) and root[3][0] == "number":
            return call("issquare", self.of(x[2])) if root[3] == TWO else call("ispower", self.of(x[2]), root[3])
        if self.is_call(x, "Surd") and len(x[2]) == 2:
            return call("ispower", *map(self.of, x[2]))
        if self.is_call(x, "CubeRoot"):
            return call("ispower", self.of(x[2][0]), ("number", 3))
        if x[:2] == ("binary", "/"):  # exactly, also for large numbers
            return "binary", "==", ("binary", "%", self.of(x[2]), self.of(x[3])), ZERO
        return "binary", "==", call("denominator", self.of(x)), ONE

    def of_Power(self, a, b):
        return "binary", "^", self.of(a), self.of(b)

    def of_Times(self, *x):
        return self.of_chain("*", x)

    def of_Plus(self, *x):
        return self.of_chain("+", x)

    def of_Quotient(self, a, b):
        return "binary", "\\", self.of(a), self.of(b)

    def of_Floor(self, x):
        return call("floor", self.of(x))

    def of_Log(self, x, of_base=None):
        if of_base is None:
            return call("log", self.of(x))
        return "binary", "/", call("log", self.of(of_base)), call("log", self.of(x))

    def of_Boole(self, x):
        return truth(self.of(x))

    def of_If(self, condition, yes, no=ZERO):
        return call("if", self.of(condition), self.of(yes), self.of(no))

    def of_Which(self, *x):
        if len(x) % 2:
            raise Unreadable("a Which")
        result = ZERO
        for condition, value in reversed(list(zip(x[::2], x[1::2]))):
            result = call("if", self.of(condition), self.of(value), result)
        return result

    def of_And(self, *x):
        return self.of_chain("&&", x)

    def of_Or(self, *x):
        return self.of_chain("||", x)

    def of_chain(self, sign, x):
        result = self.of(x[0])
        for part in x[1:]:
            result = "binary", sign, result, self.of(part)
        return result

    def of_Not(self, x):
        return "not", self.of(x)

    def scope(self, names, body):
        if names[0] != "list":
            raise Unreadable("a Module")
        first = []
        for item in names[1]:
            if item[0] == "assign" and item[1][0] == "name" and item[2][0] in ("function",):
                raise Unreadable("a function in a Module")
            first.append(self.of(item) if item[0] == "assign" else ("assign", self.of(item), ZERO))
        body = self.of(body)
        return "sequence", [*first, *(body[1] if body[0] == "sequence" else [body])]

    of_Module = of_With = of_Block = scope

    # ---- lists ----

    def of_Length(self, x):
        if self.is_call(x, *ONCE):
            raise Unreadable("how many different ones there are")
        return "length", ("transposed", self.of(x))  # a table of factors has one row for each prime

    def of_Total(self, x, _=None):
        return call("vecsum", self.of(x))

    def of_Max(self, *x):
        return call("vecmax", self.of(x[0])) if len(x) == 1 else call("max", *map(self.of, x))

    def of_Min(self, *x):
        return call("vecmin", self.of(x[0])) if len(x) == 1 else call("min", *map(self.of, x))

    def of_First(self, x):
        return self.part(x, [ONE])

    def of_Last(self, x):
        return self.part(x, [("negative", ONE)])

    def of_Rest(self, x):
        if not self.is_call(x, "Divisors"):
            raise Unreadable("the rest of a list")
        name = own(self.new_name())
        return call("select", ("closure", [name], ("binary", ">", ("name", name), ONE)), self.of(x))

    def of_Most(self, x):
        if not self.is_call(x, "Divisors"):
            raise Unreadable("the rest of a list")
        name = own(self.new_name())
        return call("select", ("closure", [name], ("binary", "<", ("name", name), self.of(x[2][0]))), self.of(x))

    def of_Range(self, first, last=None):
        return "range", *((ONE, self.of(first)) if last is None else (self.of(first), self.of(last)))

    def of_Map(self, function, x):
        if self.is_name(function, "First", "Last"):  # First /@ FactorInteger[n]
            return self.part(x, [("name", "All"), ONE if function[1] == "First" else TWO])
        return call("apply", self.function(function), self.of(x))

    def of_MapApply(self, function, x):  # Times @@@ FactorInteger[n]
        a, b, row = (own(self.new_name()) for _ in range(3))
        inside = "closure_call", self.function(function, 2), [("index", ("name", row), [ONE]), ("index", ("name", row), [TWO])]
        return call("apply", ("closure", [row], inside), self.of(x))

    def of_Apply(self, function, x):
        if self.is_name(function, "Plus", "Times", "Max", "Min", "GCD", "LCM"):
            return call({"Plus": "vecsum", "Times": "vecprod", "Max": "vecmax", "Min": "vecmin", "GCD": "gcd", "LCM": "lcm"}[function[1]], self.of(x))
        if self.is_name(function, "Equal", "SameQ"):  # only lists of primes or exponents have a largest and a smallest one
            return "binary", "==", call("vecmax", self.of(x)), call("vecmin", self.of(x))
        if self.is_name(function, "And", "Or"):
            name = own(self.new_name())
            same = "closure", [name], ("name", name)
            return self.none_or_some(self.of(x), same, function[1] == "And")
        raise Unreadable("a function of a list")

    def none_or_some(self, numbers, test, all_of_them):
        if all_of_them:
            return "binary", "==", self.how_many(numbers, test, False), ZERO
        return "binary", ">", self.how_many(numbers, test), ZERO

    def of_AllTrue(self, x, test):
        return self.none_or_some(self.of(x), self.function(test), True)

    def of_AnyTrue(self, x, test):
        return self.none_or_some(self.of(x), self.function(test), False)

    def of_NoneTrue(self, x, test):
        return "not", self.of_AnyTrue(x, test)

    def of_MemberQ(self, x, value):
        return self.none_or_some(self.of(x), self.test(value), False)

    def of_FreeQ(self, x, value):
        return "not", self.of_MemberQ(x, value)

    def of_Count(self, x, value):
        return self.how_many(self.of(x), self.test(value))

    def of_Select(self, x, test):
        return call("select", self.function(test), self.of(x))

    def of_Cases(self, x, test):
        return call("select", self.test(test), self.of(x))

    def of_Table(self, body, bounds):
        return self.over(bounds, body, None)

    def of_Sum(self, body, bounds):
        return self.over(bounds, body, "sum")

    def of_Product(self, body, bounds):
        return self.over(bounds, body, "prod")

    def of_DivisorSum(self, n, function, test=None):
        divisors = call("divisors", self.of(n))
        if test is not None:
            divisors = call("select", self.function(test), divisors)
        return call("vecsum", call("apply", self.function(function), divisors))

    # ---- digits ----

    def of_IntegerDigits(self, n, base=("number", 10)):
        return call("digits", self.of(n), self.of(base))

    def of_IntegerLength(self, n, base=("number", 10)):
        return "length", self.of_IntegerDigits(n, base)

    def of_DigitSum(self, n, base=("number", 10)):
        return call("vecsum", self.of_IntegerDigits(n, base))

    def of_DigitCount(self, n, base, digit):
        return self.how_many(self.of_IntegerDigits(n, base), self.test(digit))

    def of_IntegerReverse(self, n):
        return call("A004086", self.of(n))

    def of_PalindromeQ(self, n):
        return "binary", "==", self.of(n), self.of_IntegerReverse(n)

    def of_FromDigits(self, x):
        if self.is_call(x, "Reverse") and self.is_call(x[2][0], "IntegerDigits") and len(x[2][0][2]) == 1:
            return self.of_IntegerReverse(x[2][0][2][0])
        raise Unreadable("a number from other digits")


# ---- what a program is about ----

LISTABLE = {"eulerphi", "omega", "bigomega", "moebius", "isprime", "issquarefree", "prime", "primepi", "abs", "sign", "floor", "numdiv", "sigma"}


class MathematicaTranslator(Translator):
    """It also knows how to call a function that has no name"""

    def value(self, tree, known):
        if tree[0] == "closure_call":
            return self.applied(self.function_value(tree[1], known), *[self.value(x, known) for x in tree[2]])
        return super().value(tree, known)

    def binary(self, tree, known):  # Last /@ FactorInteger[n] + 1 adds 1 to each
        _, sign, left, right = tree
        if sign in ("+", "-", "*", "/", "^", "%"):
            a, b = self.value(left, known), self.value(right, known)
            one, other = known | {"one": a, "other": b}, (("name", "one"), ("name", "other"))
            if isinstance(a, (Column, Vector)) and isinstance(b, tuple):
                return self.changed(lambda x: super(MathematicaTranslator, self).binary((_, sign, *other), one | {"one": x}), a)
            if isinstance(b, (Column, Vector)) and isinstance(a, tuple):
                return self.changed(lambda x: super(MathematicaTranslator, self).binary((_, sign, *other), one | {"other": x}), b)
        return super().binary(tree, known)

    def call_by_name(self, name, arguments):  # PrimeQ[Divisors[n]] tests each
        if len(arguments) == 1 and isinstance(arguments[0], (Column, Vector)) and (name in LISTABLE or re.fullmatch(r"A\d{6}", name)):
            return self.changed(lambda x: self.call_by_name(name, [x]), arguments[0])
        return super().call_by_name(name, arguments)


class Search:
    """Where the numbers come from, and what they have to fulfill. "source" is a function of the place n, if they aren't all
    numbers from "first" on. "also" are numbers that the program puts in front."""

    def __init__(self, name, first, condition, source=None, also=()):
        self.name, self.first, self.condition, self.source, self.also = name, first, condition, source, also


class Reader:
    def __init__(self, text, native):
        self.native, self.converter = native, Converter()
        self.functions, self.known, statements = {}, [], []
        for line in lines_of(text):
            try:
                statements.append(Parser(line).whole())
            except (Unreadable, RecursionError):
                continue
        self.statements = [part for statement in statements for part in (statement[1] if statement[0] == "sequence" else [statement])]
        self.statements = self.with_constants(self.statements)
        for tree in self.statements:
            if name := self.defined(tree):
                self.converter.assigned[name] = True
        for tree in self.statements:
            self.define(tree)

    @staticmethod
    def with_constants(statements):
        """The numbers in place of names such as q = 6, if these are never changed"""
        targets = [tree[1][1] for tree in statements if tree[0] == "assign" and tree[1][0] == "name"]
        constants = {tree[1][1]: tree[2] for tree in statements
                     if tree[0] == "assign" and tree[1][0] == "name" and tree[2][0] == "number" and targets.count(tree[1][1]) == 1}

        def change(tree):
            if isinstance(tree, list):
                return [change(part) for part in tree]
            if not isinstance(tree, tuple):
                return tree
            if tree[0] == "name":
                return constants.get(tree[1], tree)
            return tuple(change(part) if isinstance(part, (tuple, list)) else part for part in tree)
        return [tree if tree[0] == "assign" and tree[1][0] == "name" and tree[1][1] in constants else change(tree) for tree in statements]

    @staticmethod
    def defined(tree):
        if tree[0] != "assign":
            return None
        if tree[1][0] == "call" and tree[1][1][0] == "name" and all(part[0] == "pattern" and part[1] for part in tree[1][2]):
            return tree[1][1][1]
        return tree[1][1] if tree[1][0] == "name" and tree[2][0] == "function" else None

    def define(self, tree):
        name = self.defined(tree)
        if not name:
            return
        try:
            if tree[1][0] == "call":
                if any(part[2] is not None and part[2][:1] != ("call",) for part in tree[1][2]):
                    return
                body = tree[2]
                while body[0] == "assign":  # f[n_] := f[n] = ...
                    body = body[2]
                names, body = [own(part[1]) for part in tree[1][2]], self.converter.of(body)
            else:
                _, names, body = self.converter.function(tree[2])
            self.functions[own(name)] = [(part, None) for part in names], body
        except (Unreadable, RecursionError):
            pass

    def searches(self):
        for tree in self.statements:
            if self.defined(tree):
                continue
            while tree[0] == "assign" and tree[1][0] == "name":  # s = Select[...]
                tree = tree[2]
            try:
                yield from self.in_statement(tree)
            except (Unreadable, RecursionError):
                continue

    def in_statement(self, tree):
        is_call = self.converter.is_call
        if is_call(tree, *AROUND) and tree[2]:
            yield from self.in_statement(tree[2][0])
        elif tree[0] == "part":
            yield from self.in_statement(tree[1])
        elif is_call(tree, "Join", "Prepend") and len(tree[2]) == 2:
            first, other = tree[2] if tree[1][1] == "Join" else (("list", [tree[2][1]]), tree[2][0])
            if first[0] == "list" and all(item[0] == "number" for item in first[1]):
                for search in self.in_statement(other):
                    search.also = tuple(item[1] for item in first[1])
                    yield search
        elif is_call(tree, *SCOPES) and len(tree[2]) == 2 and tree[2][1][0] == "call":
            yield from self.in_statement(tree[2][1])
        elif is_call(tree, "Select") and len(tree[2]) in (2, 3):
            _, names, body = self.converter.function(tree[2][1])
            yield self.from_numbers(tree[2][0], names[0], body)
        elif is_call(tree, "Cases") and len(tree[2]) == 2:
            _, names, body = self.converter.test(tree[2][1])
            yield self.from_numbers(tree[2][0], names[0], body)
        elif is_call(tree, "Do") and len(tree[2]) == 2:
            yield self.from_loop(*tree[2])
        elif is_call(tree, "Position") and len(tree[2]) == 2 and is_call(tree[2][0], "Table", "Array"):
            yield self.from_places(*tree[2])

    def from_numbers(self, source, name, condition):
        """Select[Range[100], ...], also with Prime[Range[100]] or Range[100]^2 in place of the range"""
        converter = self.converter
        if converter.is_call(source, "Range"):
            first, steps = self.bounds(source[2])
            return Search(name, first, self.with_steps(name, first, steps, condition))
        if converter.is_call(source, "Prime") and converter.is_call(source[2][0], "Range"):
            return Search(name, TWO, ("binary", "&&", call("isprime", ("name", name)), condition))
        if converter.is_call(source, "Map") and converter.is_name(source[2][0], "Prime"):
            return Search(name, TWO, ("binary", "&&", call("isprime", ("name", name)), condition))
        if converter.is_call(source, "Table") and len(source[2]) == 2 and source[2][1][0] == "list" and source[2][1][1][0][0] == "name":
            letter, *ends = source[2][1][1]
            first, steps = self.bounds(ends)
            if steps == 1:
                return Search(name, first, condition, ("closure", [own(letter[1])], converter.of(source[2][0])))
        ranges = []

        def change(tree):
            if isinstance(tree, list):
                return [change(part) for part in tree]
            if not isinstance(tree, tuple):
                return tree
            if converter.is_call(tree, "Range"):
                ranges.append(tree)
                return "name", "place"
            return tuple(change(part) if isinstance(part, (tuple, list)) else part for part in tree)
        value = change(source)
        if len(ranges) != 1 or value[0] == "call" and value[1][1] not in ("Fibonacci", "Prime", "LucasL"):
            raise Unreadable("numbers from somewhere else")
        first, steps = self.bounds(ranges[0][2])
        if steps != 1:
            raise Unreadable("numbers from somewhere else")
        return Search(name, first, condition, ("closure", [own("place")], converter.of(value)))

    @staticmethod
    def with_steps(name, first, steps, condition):
        if steps == 1:
            return condition
        fits = "binary", "==", ("binary", "%", ("name", name), ("number", steps)), ("number", first[1] % steps)
        return "binary", "&&", fits, condition

    @staticmethod
    def bounds(arguments):
        """The first number, and the steps, of Range[a, b, c]"""
        first = arguments[0] if len(arguments) > 1 else ONE
        steps = arguments[2] if len(arguments) > 2 else ONE
        if first[0] != "number" or steps[0] != "number" or steps[1] < 1:
            raise Unreadable("a range with other bounds")
        return first, steps[1]

    def from_loop(self, body, bounds):
        """Do[If[..., Print[n]], {n, 1, 100}]"""
        if bounds[0] != "list" or len(bounds[1]) < 2 or bounds[1][0][0] != "name":
            raise Unreadable("a loop with other bounds")
        letter = bounds[1][0]
        first, steps = self.bounds(bounds[1][1:])
        before = list(body[1]) if body[0] == "sequence" else [body]
        last = before.pop()
        if any(statement[0] != "assign" for statement in before):
            raise Unreadable("a loop that does more")
        if not self.converter.is_call(last, "If") or len(last[2]) != 2:
            raise Unreadable("a loop without a condition")
        condition, then = last[2]
        prints = self.converter.is_call(then, "Print", "Sow") and then[2] == [letter]
        if not prints and not (self.converter.is_call(then, "AppendTo") and len(then[2]) == 2 and then[2][1] == letter):
            raise Unreadable("a loop that prints something else")
        name = own(letter[1])
        condition = "sequence", [*map(self.converter.of, before), self.converter.of(condition)]
        return Search(name, first, self.with_steps(name, first, steps, condition))

    def from_places(self, numbers, value):
        """Position[Table[f[n], {n, 100}], 1]"""
        test = self.converter.test(value)
        if numbers[1][1] == "Array":
            function = self.converter.function(numbers[2][0])
            return Search(function[1][0], ONE, ("closure_call", test, [function[2]]))
        if len(numbers[2]) != 2 or numbers[2][1][0] != "list" or numbers[2][1][1][0][0] != "name":
            raise Unreadable("another table")
        letter, *ends = numbers[2][1][1]
        first, steps = self.bounds(ends)
        if first != ONE or steps != 1:
            raise Unreadable("a table that starts later")
        return Search(own(letter[1]), ONE, ("closure_call", test, [self.converter.of(numbers[2][0])]))

    def formula(self, search, change):
        translator = MathematicaTranslator(self.functions, set(), self.native)
        index = translator.new_index()
        k = "name", f"i{index}"
        condition = translator.number(search.condition, {search.name: k})
        for number in search.also:
            condition = "call", "or", [compare("=", k, ("number", number)), condition]
        first = min([search.first, *(("number", number) for number in search.also)])
        text = written(change(("nth", index, ZERO if search.source else first, ("name", "n"), condition)))
        if not search.source:
            return text, None
        value = translator.applied(translator.function_value(search.source, {}), ("name", "n"))
        return text, f"{search.first[1]} {written(value)}"


def conditions(text, native, change=lambda tree: tree):
    """[(nth(k=1,n,...), None)] for the Mathematica programs of an entry, or with the first place and a formula in n in place of
    None, such as "1 n^2", if only its values are tested. native: says if a sequence is native, given its number, change: as in
    oeis_pari.suggestions"""
    found = {}
    for translate, program in programs(text):
        if translate is not mathematica or len(program) > TOO_LONG:
            continue
        reader = Reader(program, native)
        for search in reader.searches():
            try:
                found.setdefault(reader.formula(search, change))
            except (Unreadable, RecursionError):
                continue
    return list(found)
