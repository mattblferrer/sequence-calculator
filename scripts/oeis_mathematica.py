"""Reads formulas for a(n) from the Mathematica programs in OEIS entries, such as

  a[n_] := Sum[LCM[k, n], {k, 1, n}]; Array[a, 50]              as sum(k=1,n,k*n/gcd(k,n))
  Select[Range[1000], CoprimeQ[#, EulerPhi[#]] &]               as nth(k=1,n,gcd(k,A000010(k))=1)

suggestions(text, id) writes them in the language of src/native/formulas.cpp, and fit_formula checks which one gives the
terms. The programs are data, and never run. A Reader turns one into a tree of the same kind as the Parser of oeis_pari.py,
with the functions of PARI, and the Translator from there does the rest. It only knows the functions below, and anything else
is an Unreadable error.

Mathematica has a few things that PARI doesn't, which MathematicaTranslator adds:
  - functions of a list give a list, as in EulerPhi[Range[9]] or 2*Range[9]
  - a list can be the whole program: its n-th element is a(n), which element_of finds
  - a program can add to the list of the terms so far, as in Do[..., AppendTo[a, k], {n, 9}] or Nest[Append[#, ...] &, {1}, 9].
    That gives a recurrence, where the list has a(offset), ..., a(n-1)
FactorInteger[1] is {{1, 1}}, but here 1 has no prime factors. fit_formula notices if that matters.
"""

import re
from dataclasses import replace

from formula_trees import Unreadable
from oeis_code import mathematica, programs
from oeis_pari import (N, ONE, TOO_LONG, TWO, ZERO, Closure, Column, Factored, Program, Translator, Vector, binary, both, call,
                       compare, from_first_term, substituted)

COMMENT = re.compile(r"\(\*.*?\*\)", re.DOTALL)
SIGNED_BY = re.compile(r"\s*[-(]*\s*_[A-Z][^_\n]*_,?[^\n]*$", re.MULTILINE)  # - _Harvey P. Dale_, Jan 01 2020
TOKEN = re.compile(r'\s*(\d+(?:\.\d*)?|\.\d+|[A-Za-z$][\w$]*?(?=_)|[A-Za-z$][A-Za-z0-9$]*|"[^"]*"|_+|##\d*|#\d*|'
                   r"@@@|@\*|@@|@|/@|//|/;|/\.|===|=!=|==|:=|:>|->|!=|<=|>=|&&|\|\||\+\+|--|\+=|-=|\*=|;;|<>|"
                   r"[-+*/^!=<>&|\[\](){},;?~.:'≤≥≠])")

# ---- from the text to a tree ----

# how strongly an operator binds, and what is on its right. Those with the same number go from left to right
ASSIGN, PURE, CONDITION, OR, AND, NOT, COMPARE, SPAN, SUM, PRODUCT, POWER, APPLY, PREFIX = range(1, 14)
COMPARISONS = {"==": "==", "===": "==", "!=": "!=", "=!=": "!=", "≠": "!=", "<": "<", "<=": "<=", "≤": "<=", ">": ">", ">=": ">=", "≥": ">="}
STARTS_OPERAND = re.compile(r"[A-Za-z$\d#({\"]")
CONTINUES = re.compile(r"\s|[-+*/^&|=,\])}@]|;;")  # a line that starts like this goes on with the one before
UNFINISHED = re.compile(r"([-+*/^&|=<>,@~]|:=|->)\s*$")


def lines_of(program):
    """The lines of a program, with those that belong together in one"""
    program = SIGNED_BY.sub("", COMMENT.sub("", program))
    found, depth = [], 0
    for line in program.split("\n"):
        if found and (depth > 0 or CONTINUES.match(line) or UNFINISHED.search(found[-1])) and line.strip():
            found[-1] += " " + line
        else:
            found.append(line)
            depth = 0
        depth += sum((letter in "([{") - (letter in ")]}") for letter in line)
    return [line for line in found if line.strip()]


class Parser:
    """The trees have only these kinds: ("number", 5), ("name", "x"), ("text", "x"), ("blank", name), ("slot", 1), and
    ("of", head, [arguments]) for everything else, such as ("of", ("name", "Plus"), [a, b]) for a + b"""

    def __init__(self, text):
        self.tokens, at = [], 0
        text = text.rstrip()
        while at < len(text):
            match = TOKEN.match(text, at)
            if not match:
                raise Unreadable(f"the text {text[at:at + 10]}")
            self.tokens.append(match[1])
            at = match.end()
        self.at = 0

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

    def program(self):
        tree = self.sequence()
        if self.peek():
            raise Unreadable(f"a {self.peek()}")
        return tree

    def sequence(self):
        found = []
        while True:
            while self.accept(";"):
                pass
            if self.peek() in ("", ")", "]", "}", ","):
                break
            found.append(self.expression(ASSIGN))
            if self.peek() != ";":
                break
        return found[0] if len(found) == 1 else of("CompoundExpression", *found)

    def arguments(self, end):
        found = []
        if self.accept(end):
            return found
        while True:
            found.append(self.sequence())
            if self.accept(end):
                return found
            self.expect(",")

    def expression(self, least):
        left = self.prefix()
        while True:
            token = self.peek()
            if token in ("=", ":=", "+=", "-=", "*=") and least <= ASSIGN:
                self.take()
                right = self.expression(ASSIGN)
                left = of("Set", left, right if token in ("=", ":=") else of({"+=": "Plus", "-=": "Subtract", "*=": "Times"}[token], left, right))
            elif token == "//" and least <= ASSIGN:
                self.take()
                left = "of", self.expression(PURE), [left]
            elif token == "&" and least <= PURE:
                self.take()
                left = of("Function", left)
                if self.peek() == "[" and self.peek(1) != "[":  # #^2 &[3]
                    self.take()
                    left = "of", left, self.arguments("]")
                elif self.accept("@"):
                    left = "of", left, [self.expression(APPLY)]
            elif token in ("/;", "->", ":>", "/.") and least <= CONDITION:
                self.take()
                left = of({"/;": "Condition", "/.": "ReplaceAll"}.get(token, "Rule"), left, self.expression(CONDITION + 1))
            elif token == "||" and least <= OR:
                self.take()
                left = of("Or", left, self.expression(OR + 1))
            elif token == "&&" and least <= AND:
                self.take()
                left = of("And", left, self.expression(AND + 1))
            elif token in COMPARISONS and least <= COMPARE:
                parts = [left]
                signs = []
                while self.peek() in COMPARISONS:  # a < b < c
                    signs.append(self.take())
                    parts.append(self.expression(COMPARE + 1))
                compared = [of(COMPARISONS[sign], *parts[i:i + 2]) for i, sign in enumerate(signs)]
                left = compared[0] if len(compared) == 1 else of("And", *compared)
            elif token == ";;" and least <= SPAN:
                self.take()
                left = of("Span", left, None if self.peek() in ("]", ",") else self.expression(SPAN + 1))
            elif token in ("+", "-") and least <= SUM:
                self.take()
                left = of("Plus" if token == "+" else "Subtract", left, self.expression(SUM + 1))
            elif token in ("*", "/") and least <= PRODUCT:
                self.take()
                left = of("Times" if token == "*" else "Divide", left, self.expression(PRODUCT + 1))
            elif token == "^" and least <= POWER:
                self.take()
                left = of("Power", left, self.expression(POWER if self.peek() != "-" else PRODUCT + 1))
            elif token in ("@@", "@@@", "/@") and least <= APPLY:
                self.take()
                left = of({"@@": "Apply", "@@@": "MapApply", "/@": "Map"}[token], left, self.expression(APPLY))
            elif token == "~" and least <= APPLY:  # a~f~b
                self.take()
                head = self.prefix()
                self.expect("~")
                left = "of", head, [left, self.prefix()]
            elif STARTS_OPERAND.match(token) and least <= PRODUCT:  # 2 n
                left = of("Times", left, self.expression(PRODUCT + 1))
            else:
                return left

    def prefix(self):
        if self.accept("-"):
            return of("Minus", self.expression(PRODUCT + 1))
        if self.accept("+"):
            return self.expression(PRODUCT + 1)
        if self.accept("!"):
            return of("Not", self.expression(NOT + 1))
        if token := self.accept("++", "--"):
            return self.stepped(self.prefix(), token, before=True)
        if self.accept(";;"):
            return of("Span", ("number", 1), None if self.peek() in ("]", ",") else self.expression(SPAN + 1))
        tree = self.postfix()
        if self.accept("@"):
            return "of", tree, [self.prefix()]
        return tree

    @staticmethod
    def stepped(name, token, before=False):
        return of("Set", name, of("Plus" if token == "++" else "Subtract", name, ("number", 1)))

    def postfix(self):
        tree = self.single()
        while True:
            if self.peek() == "[" and self.peek(1) == "[":
                self.take(), self.take()
                places = self.arguments("]")
                self.expect("]")
                tree = of("Part", tree, *places)
            elif self.accept("["):
                tree = "of", tree, self.arguments("]")
            elif self.peek() == "!" and self.peek(1) != "=":
                self.take()
                tree = of("Factorial", tree)
            elif token := self.accept("++", "--"):
                tree = self.stepped(tree, token)
            elif self.accept("?"):  # n_?PrimeQ
                tree = of("PatternTest", tree, self.postfix())
            elif self.peek() == "@*":
                raise Unreadable("a composition")
            else:
                return tree

    def single(self):
        token = self.take()
        if token[0].isdigit() or token[0] == "." and len(token) > 1:
            if not re.fullmatch(r"\d+\.?", token):
                raise Unreadable("a decimal number")
            return "number", int(token.rstrip("."))
        if token[0] == '"':
            return "text", token
        if token[0] == "#":
            if token.startswith("##"):
                raise Unreadable("a sequence of slots")
            return "slot", int(token[1:] or 1)
        if token[0] == "_":
            return self.blank(None, token)
        if token == "(":
            tree = self.sequence()
            self.expect(")")
            return tree
        if token == "{":
            return of("List", *self.arguments("}"))
        if not re.match(r"[A-Za-z$]", token):
            raise Unreadable(f"a {token}")
        if self.peek().startswith("_"):
            return self.blank(token, self.take())
        return "name", token

    def blank(self, name, underscores):
        if len(underscores) > 1:
            raise Unreadable("a pattern for several")
        if self.peek() in ("Integer", "List"):
            self.take()
        return "blank", name


def of(name, *arguments):
    return "of", ("name", name), list(arguments)


# ---- to the trees of oeis_pari.py ----

# those with the same arguments
SAME = {
    "EulerPhi": "eulerphi", "PrimeNu": "omega", "PrimeOmega": "bigomega", "MoebiusMu": "moebius", "Prime": "prime",
    "PrimePi": "primepi", "PrimeQ": "isprime", "SquareFreeQ": "issquarefree", "Floor": "floor", "Ceiling": "ceil", "Round": "round",
    "IntegerPart": "floor", "Sqrt": "sqrt", "Abs": "abs", "Sign": "sign", "Numerator": "numerator", "Denominator": "denominator",
    "Binomial": "binomial", "Fibonacci": "fibonacci", "Factorial": "factorial", "BitXor": "bitxor", "BitOr": "bitor", "BitAnd": "bitand",
    "Divisors": "divisors", "FactorInteger": "factor", "PartitionsP": "numbpart", "PrimePowerQ": "isprimepower", "StirlingS1": "stirling",
    "Log": "log", "Exp": "exp", "Length": "length", "Total": "vecsum", "PrevPrime": "precprime", "Tr": "vecsum",
    "Cyclotomic": "polcyclo", "PhiInverse": "invphi", "invphi": "invphi", "phiinv": "invphi",
}
SEQUENCES = {"CarmichaelLambda": 2322, "LucasL": 32, "CatalanNumber": 108, "PartitionsQ": 9, "BellB": 110, "LiouvilleLambda": 8836}
LISTABLE = {"eulerphi", "omega", "bigomega", "moebius", "prime", "primepi", "isprime", "issquarefree", "floor", "ceil", "round", "sqrt",
            "abs", "sign", "numerator", "denominator", "binomial", "fibonacci", "factorial", "gcd", "lcm", "sigma", "numdiv", "nextprime",
            "bitxor", "bitor", "bitand", "numbpart", "isprimepower", "valuation", "sumdigits", "hammingweight"}
UNCHANGED = {"Flatten", "Union", "Sort", "DeleteDuplicates", "N", "Simplify", "FullSimplify", "Evaluate", "Identity", "Expand",
             "Together", "Compile", "Quiet", "Column"}
FOLDS = {"Plus": "vecsum", "Times": "vecprod", "Max": "vecmax", "Min": "vecmin", "GCD": "gcd", "LCM": "lcm"}
SIGNS_OF_FOLDS = {"vecsum": "+", "vecprod": "*", "vecmax": "max", "vecmin": "min", "gcd": "gcd", "lcm": "lcm"}


def function(name, *arguments):
    return "call", name, list(arguments)


def length_of(tree):
    return "length", tree


def without(condition):
    return "not", condition


class Reader:
    """From the trees of Mathematica to those of PARI"""

    def __init__(self, defined=()):
        self.numbers = 0
        self.defined = set(defined)  # the names of the functions that the program defines

    def new_name(self):
        self.numbers += 1
        return f"@{self.numbers}"

    def read(self, tree):
        kind = tree[0]
        if kind in ("number", "text"):
            return tree
        if kind == "name":
            constants = {"True": ONE, "False": ZERO, "Null": ("sequence", []), "Infinity": ("name", "oo"), "Pi": ("name", "Pi")}
            return constants.get(tree[1], tree)
        if kind == "slot":
            return "name", f"#{tree[1]}"
        if kind == "blank":
            raise Unreadable("a pattern")
        head, arguments = tree[1:]
        if head[0] != "name":
            if head[:2] == ("of", ("name", "Function")):  # (#^2 &)[3]
                return self.applied(head, *map(self.read, arguments))
            raise Unreadable("a function that is calculated")
        name = head[1]
        if name in self.defined:
            return function(name, *map(self.read, arguments))
        if method := getattr(self, f"read_{name}", None):
            return method(*arguments)
        if name in OPERATORS:
            return self.operator(OPERATORS[name], arguments)
        if name in COMPARISONS:
            for one, other in (arguments, arguments[::-1]):
                if one == of("List"):  # == {}
                    return "binary", name, length_of(self.read(other)), ZERO
            return ("binary", name, *map(self.read, arguments))
        if name in UNCHANGED and arguments:
            return self.read(arguments[0])
        if name in SAME:
            return function(SAME[name], *map(self.read, arguments))
        if name in SEQUENCES and len(arguments) == 1:
            return function(f"A{SEQUENCES[name]:06}", self.read(arguments[0]))
        return function(name, *map(self.read, arguments))

    def operator(self, sign, arguments):
        if not arguments:
            raise Unreadable("an operator with nothing")
        total = self.read(arguments[0])
        for argument in arguments[1:]:
            total = "binary", sign, total, self.read(argument)
        return total

    # ---- functions as values ----

    def applied(self, f, *arguments):
        """f(arguments), where f is a tree of Mathematica and the arguments are of PARI"""
        if f[0] == "name":  # through a definition with names, so that Plus and the like work
            names = [self.new_name() for _ in arguments]
            if f[1] in ("List", "Identity") and len(names) == 1 and f[1] == "Identity":
                return arguments[0]
            body = self.read(("of", f, [("name", name) for name in names]))
            return replaced_names(body, dict(zip(names, arguments)))
        names, body = self.pure(f)
        if len(names) > len(arguments):
            raise Unreadable("a function with other arguments")
        return replaced_names(body, dict(zip(names, arguments)))

    def pure(self, f):
        """([names], body) of a function such as #^2 & or Function[n, n^2]"""
        if f[:2] != ("of", ("name", "Function")):
            if f[0] == "of":  # GCD[#, 6] == 1 without &, or an operator form such as GreaterThan[3]
                raise Unreadable("another kind of function")
            raise Unreadable("something that isn't a function")
        if len(f[2]) == 1:
            inside = self.read(f[2][0])
            names = [self.new_name() for _ in range(most_slots(f[2][0]))]
            return names, replaced_names(inside, {f"#{i + 1}": ("name", name) for i, name in enumerate(names)})
        names = f[2][0][2] if f[2][0][0] == "of" else [f[2][0]]
        if any(name[0] != "name" for name in names):
            raise Unreadable("a function of something else")
        return [name[1] for name in names], self.read(f[2][1])

    def closure(self, f, how_many=1):
        names = [self.new_name() for _ in range(how_many)]
        return "closure", names, self.applied(f, *[("name", name) for name in names])

    # ---- lists ----

    def bounds(self, iterator):
        """(name, first, last, step), or (name, list, None, None), of {k, 1, n}"""
        if iterator[:2] != ("of", ("name", "List")):  # Table[x, n], n times
            return self.new_name(), ONE, self.read(iterator), None
        parts = iterator[2]
        if len(parts) == 1:
            return self.new_name(), ONE, self.read(parts[0]), None
        if parts[0][0] != "name" or len(parts) > 4:
            raise Unreadable("an iterator")
        name = parts[0][1]
        if len(parts) == 2:
            if parts[1][:2] == ("of", ("name", "List")) or is_list(parts[1]):
                return name, self.read(parts[1]), None, None
            return name, ONE, self.read(parts[1]), None
        step = self.read(parts[3]) if len(parts) == 4 else None
        return name, self.read(parts[1]), self.read(parts[2]), None if step == ONE else step

    def elements(self, iterator):
        """(name, the list that it goes through, with "x" for each number, x with its step)"""
        name, first, last, step = self.bounds(iterator)
        if last is None:
            return name, first, None
        if step is None:
            return name, ("range", first, last), None
        length = ("binary", "\\", ("binary", "-", last, first), step)
        return name, ("range", ZERO, length), lambda own: ("binary", "+", first, ("binary", "*", step, own))

    def read_Table(self, body, *iterators):
        if not iterators:
            raise Unreadable("a table")
        result = self.read(body)
        if len(iterators) > 1:
            raise Unreadable("a table with several indices")
        name, source, place = self.elements(iterators[0])
        if place:
            result = replaced_names(result, {name: place(("name", name))})
        return "set", result, name, source, None

    read_ParallelTable = read_Table

    def read_Array(self, f, count, first=("number", 1)):
        name = self.new_name()
        first = self.read(first)
        last = "binary", "-", ("binary", "+", self.read(count), first), ONE
        return "set", self.applied(f, ("name", name)), name, ("range", first, last), None

    def read_Range(self, first, last=None, step=None):
        if last is None:
            return "range", ONE, self.read(first)
        if step is None:
            return "range", self.read(first), self.read(last)
        name = self.new_name()
        return self.read_Table(("name", name), of("List", ("name", name), first, last, step))

    def read_Map(self, f, items):
        return function("apply", self.closure(f), self.read(items))

    read_ParallelMap = read_Map

    def read_MapApply(self, f, items):
        """f @@@ {{a, b}, {c, d}} has f[a, b] and f[c, d]"""
        name = self.new_name()
        if f[0] == "name" and f[1] in FOLDS:
            return function("apply", ("closure", [name], function(FOLDS[f[1]], ("name", name))), self.read(items))
        how_many = max(2, most_slots(f[2][0])) if f[:2] == ("of", ("name", "Function")) and len(f[2]) == 1 else 2
        pair = [("index", ("name", name), [("number", place + 1)]) for place in range(how_many)]
        return function("apply", ("closure", [name], self.applied(f, *pair)), self.read(items))

    def read_Apply(self, f, items, *others):
        if others:
            if others[0] == of("List", ("number", 1)):
                return self.read_MapApply(f, items)
            raise Unreadable("another kind of Apply")
        if f[0] == "name" and f[1] in FOLDS:
            return function(FOLDS[f[1]], self.read(items))
        if f[0] == "name" and f[1] in ("And", "Or"):
            wrong = self.how_many(items, lambda x: without(x) if f[1] == "And" else x)
            return ("binary", "==", wrong, ZERO) if f[1] == "And" else ("binary", ">", wrong, ZERO)
        if items[:2] == ("of", ("name", "List")):
            return self.applied(f, *map(self.read, items[2]))
        raise Unreadable("another kind of Apply")

    def how_many(self, items, condition):
        name = self.new_name()
        return length_of(function("select", ("closure", [name], condition(("name", name))), self.read(items)))

    def read_Select(self, items, f, most=None):
        return function("select", self.closure(f), self.read(items))

    def read_Count(self, items, pattern):
        if not is_pattern(pattern):
            return function("@count", self.read(items), self.read(pattern))
        return self.how_many(items, lambda x: self.matches(pattern, x))

    def read_Cases(self, items, pattern):
        name = self.new_name()
        return function("select", ("closure", [name], self.matches(pattern, ("name", name))), self.read(items))

    def matches(self, pattern, value):
        """The condition for a value to match a pattern, such as 3, _?PrimeQ or x_ /; x > 3"""
        if pattern[0] == "blank":
            return ONE
        if pattern[:2] == ("of", ("name", "PatternTest")):
            return both_of(self.matches(pattern[2][0], value), self.applied(pattern[2][1], value))
        if pattern[:2] == ("of", ("name", "Condition")) and pattern[2][0][0] == "blank":
            return replaced_names(self.read(pattern[2][1]), {pattern[2][0][1]: value})
        return "binary", "==", value, self.read(pattern)

    def read_MemberQ(self, items, pattern):
        if not is_pattern(pattern):
            return function("@member", self.read(items), self.read(pattern))
        return "binary", ">", self.how_many(items, lambda x: self.matches(pattern, x)), ZERO

    def read_FreeQ(self, items, pattern):
        return without(self.read_MemberQ(items, pattern))

    def read_AllTrue(self, items, f):
        return "binary", "==", self.how_many(items, lambda x: without(self.applied(f, x))), ZERO

    def read_AnyTrue(self, items, f):
        return "binary", ">", self.how_many(items, lambda x: self.applied(f, x)), ZERO

    def read_NoneTrue(self, items, f):
        return without(self.read_AnyTrue(items, f))

    def read_Partition(self, items, size, step=None):
        if step != ("number", 1) or size[0] != "number" or not 1 <= size[1] <= 9:
            raise Unreadable("another kind of Partition")
        return function("@neighbors", self.read(items), size)

    def read_FoldList(self, f, *arguments):
        if not 1 <= len(arguments) <= 2:
            raise Unreadable("another kind of FoldList")
        if f[0] != "name" or f[1] not in FOLDS:
            if len(arguments) == 1:
                raise Unreadable("another kind of FoldList")
            return function("@folded", self.closure(f, 2), self.read(arguments[1]))
        total = function("@accumulated", self.read(arguments[-1]), ("text", FOLDS[f[1]]))
        if len(arguments) == 1:
            return total
        first = self.read(arguments[0])
        if first not in (ZERO, ONE):
            raise Unreadable("another start of a FoldList")
        return function("@joined", ("list", [first]), total)

    def read_Fold(self, f, start, items):
        return function("@built", self.closure(f, 2), self.read(start), self.read(items))

    def read_Nest(self, f, start, count):
        return function("@built", self.closure(f), self.read(start))

    def read_NestList(self, f, start, count):
        return function("@nested", self.closure(f))

    def read_Append(self, items, value):
        return function("@appended", self.read(items), self.read(value))

    def read_Take(self, items, count):
        if count[0] == "of":
            raise Unreadable("another kind of Take")
        return function("@first", self.read(items), self.read(count))

    def read_Part(self, items, *places):
        if len(places) == 1 and places[0][:2] == ("of", ("name", "Span")) and places[0][2][0] == ("number", 1) and places[0][2][1] \
                and places[0][2][1][0] != "of":
            return self.read_Take(items, places[0][2][1])
        tree, found = self.read(items), []
        for place in places:
            if place == ("name", "All") or place == of("Span", ("number", 1), None):
                found.append(None)
            elif place[:2] == ("of", ("name", "Minus")) and place[2][0][0] == "number":
                back = place[2][0][1]
                if len(places) == 2 and place is places[1]:
                    found.append(("number", 3 - back))  # a pair with a prime and its exponent
                else:
                    whole = tree if len(places) == 1 else ("transposed", tree)
                    found.append(length_of(whole) if back == 1 else ("binary", "-", length_of(whole), ("number", back - 1)))
            else:
                found.append(self.read(place))
        return "index", tree, found

    def read_First(self, items):
        return "index", self.read(items), [ONE]

    def read_Last(self, items):
        tree = self.read(items)
        return "index", tree, [length_of(tree)]

    def read_Rest(self, items):
        return function("@later", self.read(items), ONE)

    def read_Drop(self, items, count):
        if count[0] != "number":
            raise Unreadable("another kind of Drop")
        return function("@later", self.read(items), count)

    def read_Most(self, items):
        return function("@without_last", self.read(items))

    def read_Join(self, *lists):
        return function("@joined", *map(self.read, lists))

    def read_Prepend(self, items, first):
        return function("@joined", ("list", [self.read(first)]), self.read(items))

    def read_Accumulate(self, items):
        return function("@accumulated", self.read(items), ("text", "vecsum"))

    def read_Differences(self, items):
        return function("@differences", self.read(items))

    def read_List(self, *items):
        return "list", list(map(self.read, items))

    def read_Position(self, items, pattern):
        name = self.new_name()
        return function("@places", ("closure", [name], self.matches(pattern, ("name", name))), self.read(items))

    def read_Intersection(self, *lists):
        return function("setintersect", *map(self.read, lists))

    # ---- sums ----

    def read_Sum(self, body, *iterators, name="vecsum"):
        result = self.read(body)
        for iterator in reversed(iterators):
            letter, source, place = self.elements(iterator)
            if place:
                result = replaced_names(result, {letter: place(("name", letter))})
            if source[0] == "range":
                result = function("sum" if name == "vecsum" else "prod", ("assign", ("name", letter), source[1]), source[2], result)
            else:
                result = function(name, ("set", result, letter, source, None))
        return result

    def read_Product(self, body, *iterators):
        return self.read_Sum(body, *iterators, name="vecprod")

    def read_DivisorSum(self, number, f, condition=None):
        name = self.new_name()
        own = "name", name
        body = self.applied(f, own)
        if condition:
            body = function("if", self.applied(condition, own), body, ZERO)
        return function("sumdiv", self.read(number), own, body)

    # ---- numbers ----

    def folded(self, name, arguments):
        read = list(map(self.read, arguments))
        return read[0] if len(read) == 1 and name in ("gcd", "lcm") and not is_list(arguments[0]) else function(name, *read)

    def read_GCD(self, *arguments):
        return self.folded("gcd", arguments)

    def read_LCM(self, *arguments):
        return self.folded("lcm", arguments)

    def read_Max(self, *arguments):
        return function("@most", *map(self.read, arguments))

    def read_Min(self, *arguments):
        return function("@least", *map(self.read, arguments))

    def read_Minus(self, number):
        return "negative", self.read(number)

    def read_Mod(self, number, modulus, first=None):
        tree = "binary", "%", self.read(number), self.read(modulus)
        if first is None:
            return tree
        first = self.read(first)
        return "binary", "+", ("binary", "%", ("binary", "-", tree[2], first), tree[3]), first

    def read_Quotient(self, number, divisor):
        return "binary", "\\", self.read(number), self.read(divisor)

    def read_PowerMod(self, base, exponent, modulus):
        return function("lift", ("binary", "^", function("Mod", self.read(base), self.read(modulus)), self.read(exponent)))

    def read_MultiplicativeOrder(self, base, modulus):
        return function("znorder", function("Mod", self.read(base), self.read(modulus)))

    def read_PrimitiveRoot(self, modulus):
        return function("lift", function("znprimroot", self.read(modulus)))

    def read_DivisorSigma(self, power, number):
        number, power = self.read(number), self.read(power)
        return function("numdiv", number) if power == ZERO else function("sigma", number) if power == ONE else function("sigma", number, power)

    def read_NextPrime(self, number, step=("number", 1)):
        if step == of("Minus", ("number", 1)):
            return function("precprime", ("binary", "-", self.read(number), ONE))
        if step != ("number", 1):
            raise Unreadable("another kind of NextPrime")
        return function("nextprime", ("binary", "+", self.read(number), ONE))

    def read_CoprimeQ(self, *numbers):
        if len(numbers) < 2:
            raise Unreadable("another kind of CoprimeQ")
        numbers, result = list(map(self.read, numbers)), None
        for i, a in enumerate(numbers):
            for b in numbers[i + 1:]:
                coprime = "binary", "==", function("gcd", a, b), ONE
                result = coprime if result is None else ("binary", "&&", result, coprime)
        return result

    def read_Divisible(self, number, divisor):
        return "binary", "==", ("binary", "%", self.read(number), self.read(divisor)), ZERO

    def read_EvenQ(self, number):
        return self.read_Divisible(number, ("number", 2))

    def read_OddQ(self, number):
        return "binary", "==", ("binary", "%", self.read(number), TWO), ONE

    def read_IntegerQ(self, number):
        tree = self.read(number)
        if tree[:2] == ("call", "sqrt"):
            return function("issquare", tree[2][0])
        return "binary", "==", function("denominator", tree), ONE

    def read_CompositeQ(self, number):
        tree = self.read(number)
        return "binary", "&&", ("binary", ">", tree, ONE), without(function("isprime", tree))

    def read_Power(self, base, exponent):
        if exponent == of("Divide", ("number", 1), ("number", 2)):
            return function("sqrt", self.read(base))
        return "binary", "^", self.read(base), self.read(exponent)

    def read_HarmonicNumber(self, number, power=("number", 1)):
        name = self.new_name()
        term = "binary", "/", ONE, ("binary", "^", ("name", name), self.read(power))
        return function("sum", ("assign", ("name", name), ONE), self.read(number), term)

    def read_IntegerExponent(self, number, base=("number", 10)):
        return function("valuation", self.read(number), self.read(base))

    def read_IntegerDigits(self, number, base=("number", 10)):
        return function("digits", self.read(number), self.read(base))

    def read_DigitCount(self, number, base, digit):
        return self.how_many(of("IntegerDigits", number, base), lambda x: ("binary", "==", x, self.read(digit)))

    def read_StirlingS2(self, n, k):
        return function("stirling", self.read(n), self.read(k), TWO)

    def read_KroneckerDelta(self, a, b=("number", 0)):
        return "binary", "==", self.read(a), self.read(b)

    def read_Factorial2(self, number):
        raise Unreadable("a double factorial")

    # ---- conditions ----

    def read_Not(self, condition):
        return without(self.read(condition))

    def read_Nand(self, *conditions):
        return without(self.operator("&&", conditions))

    def read_Nor(self, *conditions):
        return without(self.operator("||", conditions))

    def read_Boole(self, condition):
        return function("if", self.read(condition), ONE, ZERO)

    def read_TrueQ(self, condition):
        return self.read(condition)

    def read_If(self, *arguments):
        return function("if", *map(self.read, arguments[:3]))

    def read_Which(self, *arguments):
        if len(arguments) % 2:
            raise Unreadable("a Which")
        result = "sequence", []
        for i in range(len(arguments) - 2, -1, -2):
            result = function("if", self.read(arguments[i]), self.read(arguments[i + 1]), result)
        return result

    # ---- programs ----

    def read_CompoundExpression(self, *statements):
        return "sequence", list(map(self.read, statements))

    def read_Set(self, target, value):
        if target[0] == "of" and target[1][0] == "name" and target[1] != ("name", "Part"):  # a[n] = ..., which is remembered
            return self.read(value)
        if target[:2] == ("of", ("name", "List")):  # {p, e} = {1, 2}
            if value[:2] != ("of", ("name", "List")) or len(value[2]) != len(target[2]):
                raise Unreadable("names for a list")
            return "sequence", [self.read_Set(*pair) for pair in zip(target[2], value[2])]
        if target[0] != "name":
            raise Unreadable("a change of something else")
        return "assign", target, self.read(value)

    def read_Module(self, names, *body):
        if names[:2] != ("of", ("name", "List")) or len(body) != 1:
            raise Unreadable("a Module")
        return "sequence", [function("my", *map(self.read, names[2])), self.read(body[0])]

    read_Block = read_With = read_DynamicModule = read_Module

    def read_While(self, condition, body=None):
        return function("while", self.read(condition), self.read(body) if body else ("sequence", []))

    def read_NestWhile(self, step, start, condition):
        """NestWhile[# + 1 &, n, ! PrimeQ[#] &]"""
        name = self.new_name()
        own = "name", name
        changed = self.applied(step, own)
        return "sequence", [function("my", ("assign", own, self.read(start))),
                            function("while", self.applied(condition, own), ("assign", own, changed)), own]

    def read_For(self, start, condition, step, body=None):
        """For[k = 1, k <= n, k++, ...] is a loop up to n, and one without a body searches"""
        before, step = self.read(start), self.read(step)
        if body is None:
            return "sequence", [before, function("while", self.read(condition), step)]
        condition = self.read(condition)
        if before[0] != "assign" or step != ("assign", before[1], ("binary", "+", before[1], ONE)) or condition[0] != "binary" \
                or condition[1] not in ("<", "<=") or condition[2] != before[1]:
            raise Unreadable("another kind of For")
        last = condition[3] if condition[1] == "<=" else ("binary", "-", condition[3], ONE)
        return function("for", before, last, self.read(body))

    def read_Do(self, body, *iterators):
        result = self.read(body)
        for iterator in reversed(iterators):
            name, source, place = self.elements(iterator)
            if place:
                result = replaced_names(result, {name: place(("name", name))})
            if source[0] == "range":
                result = function("for", ("assign", ("name", name), source[1]), source[2], result)
            elif source[:2] == ("call", "divisors"):
                result = function("fordiv", source[2][0], ("name", name), result)
            else:
                raise Unreadable("a loop over a list")
        return result

    def read_Print(self, value):
        return function("print", self.read(value))

    def read_AppendTo(self, items, value):
        return function("print", self.read(value), items)

    def read_Return(self, value):
        return function("return", self.read(value))

    def read_Function(self, *arguments):
        return self.closure(of("Function", *arguments))

    def definition(self, tree):
        """(name, the conditions and names of its arguments, body) for f[n_] := ..., or nothing"""
        if tree[:2] != ("of", ("name", "Set")):
            return None
        target, value = tree[2]
        condition = None
        if target[:2] == ("of", ("name", "Condition")):
            target, condition = target[2]
        if value[:2] == ("of", ("name", "Condition")):
            value, condition = value[2]
        if target[0] == "name" and value[:2] == ("of", ("name", "Function")):  # f = #^2 &
            how_many = most_slots(value[2][0]) if len(value[2]) == 1 else 1
            return target[1], [(("blank", f"#{i + 1}")) for i in range(how_many)], value[2][0] if len(value[2]) == 1 else None, None
        if target[0] != "of" or target[1][0] != "name" or target[1][1] == "Part" or target[1][1] == "List":
            return None
        return target[1][1], target[2], value, condition


OPERATORS = {"Plus": "+", "Subtract": "-", "Times": "*", "Divide": "/", "And": "&&", "Or": "||"}
GIVE_LISTS = {"Range", "Divisors", "Select", "Table", "Map", "FactorInteger", "Part", "IntegerDigits", "Array", "List", "Union", "Join", "Rest",
              "Most", "Complement", "Intersection", "MapApply", "Flatten"}


def is_list(tree):
    """Does it look like a list? For {k, n} and {d, Divisors[n]}, which mean other things"""
    if tree[0] != "of" or tree[1][0] != "name":
        return False
    if tree[1][1] == "Part":
        return ("name", "All") in tree[2] or any(place[:2] == ("of", ("name", "Span")) for place in tree[2][1:])
    return tree[1][1] in GIVE_LISTS or tree[1][1] in LISTABLE_NAMES and any(map(is_list, tree[2]))


LISTABLE_NAMES = {name for name, other in SAME.items() if other in LISTABLE} | {"Plus", "Times", "Subtract", "Divide", "Power", "GCD", "LCM"}


def is_pattern(tree):
    return tree[0] == "blank" or tree[:2] in (("of", ("name", "PatternTest")), ("of", ("name", "Condition")))


def both_of(a, b):
    return b if a in (None, ONE) else a if b == ONE else ("binary", "&&", a, b)


def most_slots(tree):
    """The largest m so that #m is in it, but not in a function inside"""
    if isinstance(tree, list):
        return max(map(most_slots, tree), default=0)
    if not isinstance(tree, tuple) or tree[:2] == ("of", ("name", "Function")) and len(tree[2]) == 1:
        return 0
    if tree[0] == "slot":
        return tree[1]
    return max(map(most_slots, tree[1:]), default=0)


def replaced_names(tree, meanings):
    """The tree of PARI with others in place of some names"""
    if isinstance(tree, list):
        return [replaced_names(part, meanings) for part in tree]
    if not isinstance(tree, tuple):
        return tree
    if tree[0] == "name":
        return meanings.get(tree[1], tree)
    return tuple(replaced_names(part, meanings) for part in tree)


# ---- what is different in Mathematica ----

class MathematicaTranslator(Translator):
    offset = 1  # of the sequence

    def terms(self):
        """The list of a(offset), ..., a(n-1)"""
        index = self.new_index()
        return Column(("range", whole_number(self.offset), binary("-", N, ONE)), index, call("a", ("name", f"i{index}")))

    def are_terms(self, value):
        return isinstance(value, Column) and value.condition is None and value.body == call("a", ("name", f"i{value.index}")) \
            and value.source == ("range", whole_number(self.offset), binary("-", N, ONE))

    def length(self, value):
        if isinstance(value, Column) and value.source[0] == "range" and value.condition is None:
            return binary("+", binary("-", value.source[2], value.source[1]), ONE)
        return super().length(value)

    def equal_to(self, items, value):
        """How many elements of a list are the value"""
        value = self.number_of(value)
        if self.are_terms(items):
            return call("count", value)
        if isinstance(items, Vector):
            return self.reduced("+", self.changed(lambda x: compare("=", self.number_of(x), value), items))
        return self.reduced("+", replace(self.selected(lambda x: compare("=", x, value), items), body=ONE))

    def added(self, items, value):
        """a(n), where the list of terms gets another one"""
        if not self.are_terms(items) or not isinstance(value, tuple):
            raise Unreadable("an element after another list")
        return Term(value)

    def binary(self, tree, known):
        sign = tree[1]
        if sign in ("+", "-", "*", "/", "^", "%", "\\"):
            a, b = self.value(tree[2], known), self.value(tree[3], known)
            if isinstance(a, (Column, Vector)) != isinstance(b, (Column, Vector)):  # each element of a list
                is_left = isinstance(a, (Column, Vector))
                return self.changed(lambda x: self.of_values(sign, x, b) if is_left else self.of_values(sign, a, x), a if is_left else b)
            return self.of_values(sign, a, b)
        return super().binary(tree, known)

    def of_values(self, sign, a, b):
        if isinstance(a, Column) and isinstance(b, Column):  # element by element
            if a.source != b.source or a.condition is not None or b.condition is not None:
                raise Unreadable("arithmetic with two other lists")
            names = {f"{letter}{b.index}": ("name", f"{letter}{a.index}") for letter in "iper"}
            return replace(a, body=self.of_values(sign, a.body, substituted(b.body, names)), sorted=False)
        return super().binary(("binary", sign, ("name", "a"), ("name", "b")), {"a": a, "b": b})

    def value(self, tree, known):
        if tree[0] == "negative":
            inside = super().value(tree[1], known)
            if isinstance(inside, Column):
                return self.changed(lambda x: ("negative", x), inside)
        if tree[0] == "text":
            return tree
        return super().value(tree, known)

    def changed(self, function, value):
        if isinstance(value, Joined):
            return Joined([function(item) for item in value.first], self.changed(function, value.column))
        if isinstance(value, Later):
            return Later(self.changed(function, value.column), value.without)
        return super().changed(function, value)

    def call_by_name(self, name, arguments):
        lists = [i for i, argument in enumerate(arguments) if isinstance(argument, (Column, Joined, Later))]
        if name in LISTABLE and len(lists) == 1 and (len(arguments) > 1 or name not in ("gcd", "lcm")):
            place = lists[0]
            return self.changed(lambda x: self.call_by_name(name, [*arguments[:place], x, *arguments[place + 1:]]), arguments[place])
        if name in ("@most", "@least"):
            sign = "max" if name == "@most" else "min"
            if len(arguments) == 1 and not isinstance(arguments[0], tuple):
                return self.reduced(sign, arguments[0])
            return self.arithmetic(sign, list(map(self.number_of, arguments))) if len(arguments) > 1 else self.number_of(arguments[0])
        if name == "@count":
            return self.equal_to(*arguments)
        if name == "@member":
            if self.are_terms(arguments[0]):
                return call("used", self.number_of(arguments[1]))
            return compare(">", self.equal_to(*arguments), ZERO)
        if name == "@appended":
            return self.added(*arguments)
        if name == "@nested":
            return Term(self.number_of(self.applied(arguments[0], call("a", binary("-", N, ONE)))))
        if name == "@folded":  # the first element is the start
            rank = binary("-", N, whole_number(self.offset))
            return Term(self.number_of(self.applied(arguments[0], call("a", binary("-", N, ONE)), element_of(self, arguments[1], rank))))
        if name == "@built":
            if not isinstance(arguments[1], Vector):
                raise Unreadable("a number of steps")
            rank = binary("+", binary("-", N, whole_number(self.offset)), ONE)
            others = [element_of(self, items, binary("-", rank, ("number", len(arguments[1].items)))) for items in arguments[2:]]
            term = self.applied(arguments[0], self.terms(), *others)
            if not isinstance(term, Term):
                raise Unreadable("a number of steps")
            return term
        if name == "@joined" and self.are_terms(arguments[0]) and len(arguments) == 2 and isinstance(arguments[1], Vector) \
                and len(arguments[1].items) == 1:
            return self.added(arguments[0], arguments[1].items[0])
        if name == "@joined":
            *first, last = arguments
            if all(isinstance(part, Vector) for part in first):
                return Joined([item for part in first for item in part.items], last)
            raise Unreadable("lists after each other")
        if name in ("@later", "@without_last", "@accumulated", "@differences", "@places", "@neighbors", "@first"):
            return self.other_list(name, arguments)
        return super().call_by_name(name, arguments)

    def other_list(self, name, arguments):
        column = arguments[-1] if name == "@places" else arguments[0]
        if isinstance(column, Joined) and name == "@later" and arguments[1] == ("number", len(column.first)):
            return column.column
        if isinstance(column, Factored) or not isinstance(column, Column):
            raise Unreadable("a part of something else")
        source, own = column.source, ("name", f"i{column.index}")
        if name == "@later" and source[0] == "divisors" and column.condition is None and arguments[1] == ONE:
            if column.body != own:
                raise Unreadable("the later ones of another list")
            return self.selected(lambda x: compare(">", x, ONE), column)
        if name == "@without_last" and source[0] == "divisors" and column.condition is None and column.body == own:
            return self.selected(lambda x: compare("<", x, source[1]), column)
        if source[0] != "range":
            raise Unreadable("another part of a list")
        if name == "@without_last" and column.condition is None:
            return Column(("range", source[1], binary("-", source[2], ONE)), column.index, column.body)
        if name == "@later":
            return Later(column, arguments[1])
        if column.condition is not None:
            raise Unreadable("a list from a part of another one")
        if name == "@places":
            place = binary("+", binary("-", own, source[1]), ONE)
            return Column(source, column.index, place, self.applied(arguments[0], column.body))
        index = self.new_index()
        if name == "@accumulated":
            inside = Column(("range", source[1], own), index, substituted(column.body, {own[1]: ("name", f"i{index}")}))
            total = self.reduced(SIGNS_OF_FOLDS[arguments[1][1]], inside)
            return Column(source, column.index, total)
        if name == "@first":
            return Column(("range", source[1], binary("-", binary("+", source[1], arguments[1]), ONE)), column.index, column.body)
        if name == "@neighbors":
            several = [substituted(column.body, {own[1]: binary("+", own, ("number", i))}) for i in range(arguments[1][1])]
            return Column(("range", source[1], binary("-", source[2], ("number", len(several) - 1))), column.index, Vector(several))
        after = substituted(column.body, {own[1]: binary("+", own, ONE)})
        return Column(("range", source[1], binary("-", source[2], ONE)), column.index, binary("-", after, column.body))

    def element(self, column, place):
        """Also First[Select[Range[...], ...]]"""
        if isinstance(column, Column) and column.source[0] == "range" and column.condition is not None:
            if place != ONE:
                own = f"i{column.index}"
                return substituted(column.body, {own: ("nth", column.index, column.source[1], place, column.condition)})
            return substituted(column.body, {f"i{column.index}": ("least", column.index, column.source[1], column.condition)})
        return super().element(column, place)


class Joined:
    """A list with a few elements before it"""

    def __init__(self, first, column):
        self.first, self.column = first, column


class Term:
    """A list of which only the term a(n) is known, from those before it"""

    def __init__(self, tree):
        self.tree = tree


class Later:
    """A list without its first elements"""

    def __init__(self, column, without):
        self.column, self.without = column, without


def whole_number(value):
    return ("number", value) if value >= 0 else ("negative", ("number", -value))


def element_of(translator, value, rank):
    """The element of a list with this rank"""
    if isinstance(value, Term):
        return value.tree
    if isinstance(value, Joined):
        return element_of(translator, value.column, binary("-", rank, ("number", len(value.first))))
    if isinstance(value, Later):
        return element_of(translator, value.column, binary("+", rank, value.without))
    return Program.listed(translator, value, rank)


class MathematicaProgram(Program):
    def __init__(self, text, own_names, native, offset=1):
        self.functions, self.statements = {}, []
        self.offset = offset
        self.own_names, self.native, self.own = own_names, native, []
        self.names = {}  # {name: what it stands for}, such as for nn = 100
        trees = []
        for line in lines_of(text):
            try:
                tree = Parser(line).program()
            except (Unreadable, RecursionError):
                continue
            for part in tree[2] if tree[:2] == ("of", ("name", "CompoundExpression")) else [tree]:
                trees += two_statements(part)
        definitions, reader = {}, Reader()
        for tree in trees:
            if tree[0] == "of" and (found := reader.definition(tree)):
                definitions.setdefault(found[0], []).append(found[1:])
        reader.defined = set(definitions)
        for name, clauses in definitions.items():
            try:
                self.functions[name] = self.defined(reader, clauses)
                self.own.append(name)
            except (Unreadable, RecursionError):
                self.functions.pop(name, None)
                continue
        for tree in trees:
            if tree[0] == "of" and reader.definition(tree):
                continue
            try:
                statement = reader.read(tree)
                self.statements.append(statement)
                if statement[0] == "assign" and statement[1][0] == "name":
                    self.names[statement[1][1]] = statement[2]
            except (Unreadable, RecursionError, TypeError):  # a TypeError is about other arguments than a function has
                continue

    def new_translator(self):
        translator = MathematicaTranslator(self.functions, self.own_names, self.native)
        translator.offset = self.offset
        return translator

    @staticmethod
    def defined(reader, clauses):
        """([(parameter, None)], body) of a function from all lines about it, such as a[1] = 1; a[n_] := ..."""
        how_many = len(clauses[-1][0])
        if any(len(parameters) != how_many for parameters, _, _ in clauses):
            raise Unreadable("a function with other arguments")
        names = [reader.new_name() for _ in range(how_many)]
        own = [("name", name) for name in names]
        cases = []
        for parameters, body, condition in clauses:
            if body is None:
                raise Unreadable("another kind of function")
            meanings, wanted = {}, None
            for parameter, name in zip(parameters, own):
                pattern = parameter[2][0] if parameter[:2] in (("of", ("name", "PatternTest")), ("of", ("name", "Condition"))) else parameter
                if pattern[0] == "blank":
                    meanings[pattern[1]] = name
                if parameter[0] != "blank":
                    wanted = both_of(wanted, reader.matches(parameter, name))
            try:
                read = replaced_names(reader.read(body), meanings)
                if condition:
                    wanted = both_of(wanted, replaced_names(reader.read(condition), meanings))
            except TypeError as error:
                raise Unreadable("a function with other arguments") from error
            cases.append((wanted, read))
        cases.sort(key=lambda case: case[0] is None)  # Mathematica also tries special ones first
        result = "sequence", []
        for wanted, body in reversed(cases):
            result = body if wanted is None else function("if", wanted, body, result)
        return [(name, None) for name in names], result

    def next_term(self, translator, loop, known):
        """a(n) from a = {1, 2}; Do[...; AppendTo[a, k], {n, 3, 99}], where a is the list of terms"""
        known = self.with_names(translator) | known
        body = [loop[2][-1]]
        while body and body[-1][0] == "sequence":
            body = [*body[:-1], *body[-1][1]]
        if not body or body[-1][:2] != ("call", "print") or len(body[-1][2]) != 2:
            raise Unreadable("a loop that doesn't add to a list")
        value, name = body[-1][2]
        start = known.get(name[1]) if name[0] == "name" else None
        if not isinstance(start, Vector) or not start.items:
            raise Unreadable("a list without a start")
        known[name[1]] = translator.terms()
        if loop[1] == "for":
            rank = binary("+", binary("-", N, whole_number(translator.offset)), ONE)
            before = binary("-", rank, ("number", len(start.items) + 1))
            known[loop[2][0][1][1]] = binary("+", before, translator.number(loop[2][0][2], known))
        translator.run([*body[:-1], ("sequence", [])], known)
        term = translator.number(value, known)
        if "a" not in functions_in(term):
            raise Unreadable("a list that doesn't need its terms")
        return term

    def with_names(self, translator):
        """The values of the names. Those that can't be read are left out."""
        known = {}
        for name, tree in self.names.items():
            try:
                known[name] = translator.value(tree, dict(known))
            except (Unreadable, RecursionError):
                continue
        return known

    def printed(self, tree, rank, known):
        if tree[0] == "sequence":
            for part in tree[1]:
                yield from self.printed(part, rank, known)
            return
        if tree[:2] in (("call", "for"), ("call", "while")):
            yield self.translated(lambda t: self.next_term(t, tree, known))
        if tree[:2] == ("call", "for"):
            yield self.translated(lambda t: self.from_loop(t, "for", tree[2], rank, self.with_names(t) | known, []))
        elif tree[0] in ("call", "set", "index", "binary", "negative"):
            yield self.translated(lambda t: element_of(t, t.value(tree, self.with_names(t) | known), rank))


def functions_in(tree):
    """The names of the functions in a formula. "a" also stands for those about all earlier terms"""
    if not isinstance(tree, (tuple, list)):
        return set()
    own = {"a" if tree[1] in ("used", "count") else tree[1]} if tree[:1] == ("call",) else set()
    return own.union(*map(functions_in, tree))


def two_statements(tree):
    """f[x_] := x^2 Table[f[n], {n, 9}] on one line looks like a product, but is a definition and a table"""
    if tree[:2] == ("of", ("name", "Set")) and tree[2][1][:2] == ("of", ("name", "Times")):
        first, second = tree[2][1][2]
        if second[0] == "of" and second[1] in (("name", "Table"), ("name", "Do"), ("name", "Select")):
            return [of("Set", tree[2][0], first), second]
    return [tree]


def suggestions(text, id, native):
    """The formulas for a(n) from the Mathematica programs of an entry. text: the entry in the OEIS format, native: says if a
    sequence is native, given its number"""
    blocks = [program for translate, program in programs(text) if translate is mathematica]
    offset = next((int(re.match(r"-?\d+", line[11:])[0]) for line in text.splitlines() if line.startswith("%O")), 0)
    own_names = {"a", f"A{id:06}", f"a{id:06}", f"A{id}"}
    found = {}
    for block in blocks:
        if len(block) > TOO_LONG:
            continue
        for formula in MathematicaProgram(block, own_names, native, offset).formulas(offset):
            if formula and formula != "a(n)":
                found.setdefault(formula)
                if later := from_first_term(formula, text):
                    found.setdefault(later)
    return list(found)
