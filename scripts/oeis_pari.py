"""Reads formulas for a(n) from the PARI programs in OEIS entries, such as

  a(n) = my(f = factor(n)); sum(i = 1, #f~, f[i, 1] * f[i, 2]);       as sumprimes(n,p*e)
  isok(k) = omega(k) == 2;                                            as nth(k=1,n,A001221(k)=2)

suggestions(text, id) writes them in the language of src/native/formulas.cpp, and fit_formula checks which one gives the
terms. The programs are data, and never run. A Parser turns one into a tree, and a Translator goes through that tree with
letters in place of numbers, so that it ends with a formula. It only knows the functions and loops below, and anything else
is an Unreadable error.

A value in the Translator is a tree that Writer can write, or one of the classes Column, Factored, Closure, Vector and Modular:
  ("number", 5), ("name", "n"), (sign, a, b) for + - * / ^ % and the comparisons, ("negative", a), ("factorial", a)
  ("call", name, [trees])                        a function of the language, or a term of a native sequence
  (kind, index, first, last, tree)               for the kinds sum, product, maxof, minof, gcdof and lcmof
  (kind, index, number, tree)                    for sumdiv and proddiv, the others over divisors, and those over the
                                                 numbers with a totient, such as sumtotient
  (kind, index, number, base, tree)              for sumdigits and proddigits
  (kind, index, number, tree)                    for sumprimes, prodprimes and the like. The index "7" stands for
                                                 the names p7, e7 and r7: a prime, its exponent and its rank
  (kind, index, first, condition) and ("nth", index, first, rank, condition)      for the kinds least and greatest
"""

import re
from collections import Counter
from dataclasses import dataclass, field, replace
from itertools import count

from formula_trees import Unreadable
from oeis_code import pari, programs

TOO_LONG = 3000   # characters of a program
TOO_MUCH = 400    # characters of a formula
MOST_STEPS = 3000  # of the Translator, for one formula
LARGEST_LIST = 12  # elements of a list that is written out

# ---- from the text to a tree ----

TOKEN = re.compile(r'\s*(\d+(?:\.\d+)?(?:[eE]\d+)?|[A-Za-z]\w*|"[^"]*"|<-|->|\.\.|===|==|!=|<>|<=|>=|<<=?|>>=?|&&|\|\||\+\+|--|\\/=?'
                   r"|[-+*/%\\^]=|[-+*/%\\^~!#<>=\[\](),;|&'.@:])")
COMMENT = re.compile(r"/\*.*?\*/|\\\\.*?$", re.DOTALL | re.MULTILINE)
OPPOSITES = {"=": "<>", "<>": "=", "<": ">=", ">=": "<", ">": "<=", "<=": ">"}
COMPARISONS = {"==": "=", "===": "=", "!=": "<>", "<>": "<>", "<": "<", "<=": "<=", ">": ">", ">=": ">="}
CHANGES = ("+=", "-=", "*=", "/=", "%=", "\\=", "^=", ">>=", "<<=", "\\/=")


def lines_of(program):
    """The statements of a program that end with a line. Inside brackets, a line goes on."""
    program = COMMENT.sub("", program)
    found, depth, start = [], 0, 0
    for i, letter in enumerate(program):
        depth += (letter in "([{") - (letter in ")]}")
        if letter == "\n" and depth <= 0:
            found.append(program[start:i])
            start, depth = i + 1, 0
    return [line.replace("{", " ").replace("}", " ").strip() for line in [*found, program[start:]] if line.strip()]


class Parser:
    """The syntax trees have other kinds than the formulas, such as ("binary", "+", a, b) and ("index", a, [i, j])"""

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
        return self.take() if self.peek() in tokens and self.peek() else None

    def expect(self, token):
        if not self.accept(token):
            raise Unreadable(f"no {token}")

    def line(self):
        """("define", name, [parameters], body), or a sequence"""
        definition = self.definition()
        if definition:
            return definition
        tree = self.sequence()
        if self.peek():
            raise Unreadable(f"a {self.peek()}")
        return tree

    def definition(self):
        start = self.at
        name = self.peek()
        if name[:1].isalpha() and self.peek(1) == "(":
            self.at += 2
            names = []
            while self.peek()[:1].isalpha():
                names.append(self.take())
                default = self.assignment() if self.accept("=") else None
                names[-1] = names[-1], default
                if not self.accept(","):
                    break
            if self.accept(")") and self.accept("="):
                body = self.sequence()
                if self.peek():
                    raise Unreadable(f"a {self.peek()}")
                return "define", name, names, body
        self.at = start
        return None

    def sequence(self):
        found = []
        while True:
            while self.accept(";"):
                pass
            if self.peek() in ("", ")", "]", ","):
                return found[0] if len(found) == 1 else ("sequence", found)
            found.append(self.assignment())
            if self.peek() != ";":
                return found[0] if len(found) == 1 else ("sequence", found)

    def assignment(self):
        if self.peek()[:1].isalpha() and self.peek(1) == "->":
            names = [self.take()]
            self.take()
            return "closure", names, self.sequence()
        if self.peek() == "(":
            start = self.at
            self.take()
            names = []
            while self.peek()[:1].isalpha():
                names.append(self.take())
                if not self.accept(","):
                    break
            if self.accept(")") and self.accept("->"):
                return "closure", names, self.sequence()
            self.at = start
        left = self.either()
        if self.accept("="):
            return "assign", left, self.assignment()
        if change := self.accept(*CHANGES):
            return "assign", left, ("binary", change[:-1], left, self.assignment())
        if change := self.accept("++", "--"):
            return "assign", left, ("binary", change[0], left, ("number", 1))
        return left

    def chain(self, operators, operand):
        left = operand()
        while sign := self.accept(*operators):
            left = "binary", sign, left, operand()
        return left

    def either(self):
        return self.chain(("||", "|") if not self.in_set else ("||",), self.both)

    in_set = False

    def both(self):
        return self.chain(("&&", "&"), self.comparison)

    def comparison(self):
        return self.chain(tuple(COMPARISONS), self.sum)

    def sum(self):
        return self.chain(("+", "-"), self.product)

    def product(self):
        return self.chain(("*", "/", "\\", "\\/", "%", ">>", "<<"), self.signed)

    def signed(self):
        if self.accept("-"):
            return "negative", self.signed()
        if self.accept("+"):
            return self.signed()
        if self.accept("!"):
            return "not", self.signed()
        return self.power()

    def power(self):
        base = self.with_length()
        return ("binary", "^", base, self.signed()) if self.accept("^") else base

    def with_length(self):
        return ("length", self.with_length()) if self.accept("#") else self.postfix()

    def postfix(self):
        tree = self.single()
        while True:
            if self.peek() == "[":
                self.take()
                places = [None if self.peek() in (",", "]") else self.either()]
                while self.accept(","):
                    places.append(None if self.peek() == "]" else self.either())
                self.expect("]")
                tree = "index", tree, places
            elif self.accept("~"):
                tree = "transposed", tree
            elif self.accept("!"):
                tree = "factorial", tree
            else:
                return tree

    def single(self):
        token = self.take()
        if token == "&":  # a name that the function changes, as in mapisdefined(memo, n, &v)
            token = self.take()
        if token[0].isdigit():
            if re.fullmatch(r"\d+", token):
                return "number", int(token)
            if match := re.fullmatch(r"(\d+)[eE](\d{1,2})", token):
                return "number", int(match[1]) * 10 ** int(match[2])
            raise Unreadable("a decimal number")
        if token[0] == '"':
            return "text", token
        if token == "(":
            before, self.in_set = self.in_set, False
            tree = self.sequence()
            self.in_set = before
            self.expect(")")
            return tree
        if token == "[":
            return self.list()
        if not token[0].isalpha():
            raise Unreadable(f"a {token}")
        if self.peek() != "(":
            return "name", token
        self.take()
        before, self.in_set = self.in_set, False
        arguments = [self.sequence()]
        while True:
            while self.peek()[:1] == '"':  # print1(n", ")
                self.take()
            if not self.accept(","):
                break
            arguments.append(self.sequence())
        self.in_set = before
        self.expect(")")
        return "call", token, arguments

    def list(self):
        """[1, 2, 3], [1..n] or [f(x) | x <- v, condition(x)]"""
        if self.accept("]"):
            return "list", []
        before, self.in_set = self.in_set, True
        items = [self.assignment()]
        self.in_set = before
        if self.accept(".."):
            last = self.assignment()
            self.expect("]")
            return "range", items[0], last
        if self.accept("|"):
            name = self.take()
            self.expect("<-")
            source = self.assignment()
            condition = self.assignment() if self.accept(",") else None
            self.expect("]")
            return "set", items[0], name, source, condition
        while self.accept(",", ";"):
            items.append(self.assignment())
        self.expect("]")
        return "list", items


# ---- formulas ----

ZERO, ONE, TWO = ("number", 0), ("number", 1), ("number", 2)
N = "name", "n"
OVER_PRIMES = {"sumprimes", "prodprimes", "maxprimes", "minprimes", "gcdprimes", "lcmprimes"}
WITH_COMMA = {"sumdiv", "proddiv", "maxdiv", "mindiv", "gcddiv", "lcmdiv", "sumtotient", "maxtotient", "mintotient", "sumdigits",
              "proddigits"}  # these have their index before a comma, and the others before an =
WITH_INDEX = {"sum", "product", "maxof", "minof", "gcdof", "lcmof", "least", "greatest", "nth"} | WITH_COMMA | OVER_PRIMES


def call(name, *arguments):
    return "call", name, list(arguments)


def compare(sign, a, b):
    return sign, a, b


def parts_of(tree):
    if tree[0] == "call":
        return tree[2]
    return [part for part in tree[1:] if isinstance(part, tuple)]


def with_parts(tree, change):
    if tree[0] == "call":
        return "call", tree[1], [change(part) for part in tree[2]]
    return tree[:1] + tuple(change(part) if isinstance(part, tuple) else part for part in tree[1:])


def substituted(tree, meanings):
    """The tree with others in place of some names"""
    if tree[0] == "name":
        return meanings.get(tree[1], tree)
    return with_parts(tree, lambda part: substituted(part, meanings))


def names_in(tree):
    return {tree[1]} if tree[0] == "name" else set().union(*map(names_in, parts_of(tree)))


def either_of(condition, yes, no):
    if condition[0] == "number":
        return yes if condition[1] else no
    return yes if yes == no else call("if", condition, yes, no)


def both(a, b):
    return b if a in (None, ONE) else a if b in (None, ONE) else call("and", a, b)


def without_step(condition):
    """(the condition without the ++ or -- in it, that step)"""
    steps = []

    def changed(tree):
        if isinstance(tree, list):
            return list(map(changed, tree))
        if not isinstance(tree, tuple):
            return tree
        if tree[0] == "assign":
            steps.append(tree)
            return tree[1]
        return tuple(map(changed, tree))
    condition = changed(condition)
    if len(steps) != 1:
        raise Unreadable("another kind of while")
    return condition, steps[0]


def negated(condition):
    """The opposite, with one for used(k) first, where formulas.cpp can skip many numbers at once"""
    if condition[0] in OPPOSITES:
        return OPPOSITES[condition[0]], *condition[1:]
    if condition[:2] == ("call", "not"):
        return condition[2][0]
    if condition[:2] in (("call", "or"), ("call", "and")):
        a, b = map(negated, condition[2])
        if b[:2] == ("call", "not") and b[2][0][:2] == ("call", "used"):
            a, b = b, a
        return call("and" if condition[1] == "or" else "or", a, b)
    return call("not", condition)


def whole_part(tree):
    """The end of a sum up to n/2 is floor(n/2)"""
    def is_fraction(part):
        return part[0] == "/" or part[:2] == ("call", "sqrt") or part[0] in ("+", "-", "*", "negative") and any(map(is_fraction, parts_of(part)))
    return call("floor", tree) if is_fraction(tree) else tree


def assigned_in(tree):
    """The names that get a value somewhere in a program"""
    if isinstance(tree, (list, tuple)):
        own = {tree[1][1]} if tree[:1] == ("assign",) and tree[1][0] == "name" else set()
        return own.union(*map(assigned_in, tree))
    return set()


def binary(sign, a, b):
    if a[0] == b[0] == "number":  # so that the lengths of lists can be compared
        x, y = a[1], b[1]
        if sign in ("+", "-", "*"):
            value = x + y if sign == "+" else x - y if sign == "-" else x * y
            return ("number", value) if value >= 0 else ("negative", ("number", -value))
        if sign in COMPARISONS.values():
            return "number", int({"=": x == y, "<>": x != y, "<": x < y, "<=": x <= y, ">": x > y, ">=": x >= y}[sign])
    if sign in ("+", "-") and b[0] == "number" and a[0] in ("+", "-") and a[2][0] == "number":  # n + 1 - 1
        total = (a[2][1] if a[0] == "+" else -a[2][1]) + (b[1] if sign == "+" else -b[1])
        return a[1] if not total else ("+" if total > 0 else "-", a[1], ("number", abs(total)))
    if sign in ("+", "-") and b == ZERO or sign in ("*", "/", "^") and b == ONE:
        return a
    if sign == "+" and a == ZERO or sign == "*" and a == ONE:
        return b
    if sign == "*" and ZERO in (a, b):
        return ZERO
    return sign, a, b


def constant_prime(tree):
    return tree[0] == "number" and tree[1] > 1 and all(tree[1] % d for d in range(2, tree[1]) if d * d <= tree[1])


@dataclass
class Column:
    """A list with an element for each prime that divides a number, each prime divisor, or each number in a range. "source" is
    ("primes", number), ("divisors", number), ("range", first, last), ("digits", number, base) or ("totients", number) for the k
    with phi(k) = number. "index" is as in the trees, and the elements without the condition are left out."""
    source: tuple
    index: str
    body: tuple
    condition: tuple = None
    sorted: bool = False


@dataclass
class Factored:
    """factor(number), where the primes and exponents may have been changed since"""
    number: tuple
    index: str
    prime: tuple
    exponent: tuple
    turned: bool = False  # factor(number)~, with a column for each prime

    def is_changed(self):
        return self.prime != ("name", f"p{self.index}") or self.exponent != ("name", f"e{self.index}")


@dataclass
class Closure:
    names: list
    body: tuple


@dataclass
class Vector:
    items: list


@dataclass
class Modular:
    """Mod(number, modulus)"""
    number: tuple
    modulus: tuple

    def lifted(self):
        return self.number if self.number[0] == "%" and self.number[2] == self.modulus else ("%", self.number, self.modulus)


@dataclass
class Poison:
    """A value that is only known after a loop"""


@dataclass
class Loop:
    """What is known in the middle of a loop"""
    source: tuple
    index: str
    condition: tuple = None  # which rounds there are
    guard: tuple = None      # where in the round
    totals: dict = None  # {name: [(sign, tree)]}
    exits: list = None   # [(condition, value)] of return(...)
    settings: dict = field(default_factory=dict)  # {name: [(condition, value)]} of values such as a flag, the same in every round
    breaks: list = field(default_factory=list)    # the conditions of break
    used: set = field(default_factory=set)        # the names of values that start over in every round


REDUCTIONS = {"primes": {"+": "sumprimes", "*": "prodprimes", "max": "maxprimes", "min": "minprimes", "gcd": "gcdprimes",
                         "lcm": "lcmprimes"},
              "divisors": {"+": "sumdiv", "*": "proddiv", "max": "maxdiv", "min": "mindiv", "gcd": "gcddiv", "lcm": "lcmdiv"},
              "digits": {"+": "sumdigits", "*": "proddigits"},
              "totients": {"+": "sumtotient", "max": "maxtotient", "min": "mintotient"},
              "range": {"+": "sum", "*": "product", "max": "maxof", "min": "minof", "gcd": "gcdof", "lcm": "lcmof"}}
LOOPS = ("for", "fordiv", "forprime", "forstep")


class Translator:
    def __init__(self, functions, own_names, native):
        self.functions = functions  # {name: ([(parameter, default)], body)}
        self.own_names = own_names  # what the entry calls its own sequence
        self.native = native        # is a sequence native, given its number?
        self.numbers = count(1)
        self.loops = {}             # {index: what the loop goes over}
        self.steps = 0
        self.inside = []            # the functions that are being replaced by their definitions

    # ---- programs ----

    def function(self, name, arguments):
        """The value of a function from the program"""
        names, body = self.functions[name]
        if name in self.inside or len(self.inside) > 6:
            raise Unreadable("a recursion")
        if len(arguments) > len(names):
            raise Unreadable("too many arguments")
        self.inside.append(name)
        try:
            known = {}
            for i, (parameter, default) in enumerate(names):
                known[parameter] = arguments[i] if i < len(arguments) else self.value(default, known) if default else ZERO
            return self.run([body], known)
        finally:
            self.inside.pop()

    def run(self, statements, known, loop=None):
        """The value of the last statement, or of the return that comes first"""
        value = ZERO
        for i, statement in enumerate(statements):
            self.steps += 1
            if self.steps > MOST_STEPS:
                raise Unreadable("a program that is too long")
            rest = statements[i + 1:]
            if statement[0] == "sequence":
                return self.run([*statement[1], *rest], known, loop) if statement[1] or rest else value
            if statement[0] == "call" and statement[1] == "return":
                return self.value(statement[2][0], known)
            if statement[0] == "call" and statement[1] == "if" and self.changes_something(statement, bool(rest)):
                condition, yes, no = (statement[2] + [("sequence", [])] * 2)[:3]
                condition = self.number(condition, known)
                if condition[0] == "number":  # only one of them can happen
                    return self.run([yes if condition[1] else no, *rest], known)
                return self.choice(condition, self.run([yes, *rest], dict(known)), self.run([no, *rest], dict(known)))
            if statement[0] == "call" and statement[1] in ("while", "until"):
                self.search_loop(statement, known)
                continue
            if statement[0] == "call" and statement[1] in LOOPS:
                exits = self.loop(statement, known)
                if exits:
                    others = self.run(rest, known)
                    for happens, result in reversed(exits):
                        others = self.choice(happens, result, others)
                    return others
                value = ZERO
                continue
            value = self.value(statement, known)
        return value

    @staticmethod
    def changes_something(statement, has_rest):
        """Does an if have a return or an assignment in it? Otherwise it is an expression."""
        def found(tree):
            if isinstance(tree, list):
                return any(map(found, tree))
            if not isinstance(tree, tuple):
                return False
            return tree[0] in ("assign", "sequence") and bool(tree[1]) or tree[:2] in (("call", "return"), ("call", "my")) or any(map(found, tree[1:]))
        return found(statement[2][1:])

    def choice(self, condition, yes, no):
        if isinstance(yes, tuple) and isinstance(no, tuple):
            return either_of(condition, yes, no)
        raise Unreadable("a choice between lists")

    def search_loop(self, statement, known):
        """while(condition, k++) and until(condition, k++), also with k-- or k += 2: k is then the first number without the
        condition, or with it"""
        kind, (condition, *others) = statement[1:]
        change = others[0] if others else ("sequence", [])
        if change == ("sequence", []) and kind == "while":  # while(!isprime(k++), ) also has its condition after the first step
            condition, change = without_step(condition)
            kind = "while, after a step"
        if change[0] == "sequence" and len(change[1]) == 1:
            change = change[1][0]
        if change[0] != "assign" or change[1][0] != "name" or change[2][0] != "binary" or change[2][1] not in ("+", "-") \
                or change[2][2] != change[1]:
            raise Unreadable("another kind of while")
        name, sign, step = change[1][1], change[2][1], self.number(change[2][3], known)
        start, index = self.number(change[1], known), self.new_index()
        if kind != "while":  # until has its condition after the first step
            start = binary(sign, start, step)
        own = "name", f"i{index}"
        place = own if step == ONE else binary(sign, start, binary("*", step, own))
        stop = self.number(condition, {**known, name: place})
        stop = stop if kind == "until" else negated(stop)
        if step == ONE:
            known[name] = "least" if sign == "+" else "greatest", index, start, stop
        else:
            known[name] = binary(sign, start, binary("*", step, ("least", index, ZERO, stop)))

    def new_index(self):
        return str(next(self.numbers))

    def over(self, first, last):
        """(source, the first place, how many are left out at the end) of a loop from first to last. One up to #f goes over
        the primes, or the divisors"""
        shift, end = 0, last
        if last[0] == "-" and last[2][0] == "number":
            shift, end = last[2][1], last[1]
        if end[0] == "sumprimes" and end[3] == ONE and first[0] == "number" and first[1] >= 1:
            return ("primes", end[2]), first[1], shift
        if end[:2] == ("sumdiv", "0") and end[3] == ONE and first in (ONE, TWO) and shift in (0, 1):
            return ("divisors", end[2]), first[1], shift
        return ("range", first, whole_part(last)), None, 0

    def start(self, first, last, name, known):
        """(source, index, condition), and adds the name to the known ones"""
        source, low, shift = self.over(first, last)
        index = self.new_index()
        self.loops[index] = source
        if source[0] == "range":
            known[name] = "name", f"i{index}"
            return source, index, None
        if source[0] == "divisors":  # their places aren't in the language, only the divisors themselves
            known[name], own = ("name", f"q{index}"), ("name", f"i{index}")
            condition = compare(">", own, ONE) if low == 2 else None
            return source, index, both(condition, compare("<", own, source[1])) if shift else condition
        known[name] = rank = "name", f"r{index}"
        condition = compare(">=", rank, ("number", low)) if low > 1 else None
        if shift:
            condition = both(condition, compare("<=", rank, last))
        return source, index, condition

    def loop(self, statement, known):
        """Changes the known values as the loop does. Returns the ways to leave it early: [(condition, value)]"""
        kind, arguments = statement[1], statement[2]
        inside = dict(known)
        condition = None
        if kind == "fordiv":
            if len(arguments) != 3 or arguments[1][0] != "name":
                raise Unreadable("a loop")
            index = self.new_index()
            source, body = ("divisors", self.number_of(self.value(arguments[0], known))), arguments[2]
            inside[arguments[1][1]] = "name", f"i{index}"
        else:
            if len(arguments) != 3 + (kind == "forstep") or arguments[0][0] != "assign" or arguments[0][1][0] != "name":
                raise Unreadable("a loop")
            name, first = arguments[0][1][1], self.number(arguments[0][2], known)
            endless = arguments[1] in (("name", "oo"), ("sequence", []))
            last, body = ONE if endless else self.number(arguments[1], known), arguments[-1]
            if kind == "forstep":
                step = self.number(arguments[2], known)
                if endless or step[0] not in ("number", "negative") or step == ZERO:
                    raise Unreadable("a loop with other steps")
                index, up = self.new_index(), step[0] == "number"
                length, step = binary("-", last, first) if up else binary("-", first, last), step if up else step[1]
                source = "range", ZERO, length if step == ONE else call("floor", ("/", length, step))
                inside[name] = binary("+" if up else "-", first, binary("*", step, ("name", f"i{index}")))
            else:
                source, index, condition = self.start(first, last, name, inside)
            if kind == "forprime":
                condition = both(condition, call("isprime", inside[name]))
        loop = Loop(source, index, None, condition, {}, [])
        for name in assigned_in(body) & set(known):  # they have no value at the start of a round, except the one of the round before
            inside[name] = Poison()
        self.repeat([body], inside, known, loop)
        for name, value in inside.items():  # what f[i, 1] = ... changed
            if name in known and isinstance(value, Factored) and value != known[name]:
                known[name] = value
        for name, changes in loop.totals.items():
            if len({sign for sign, _ in changes}) != 1:
                raise Unreadable("a loop with two kinds of totals")
            for sign, tree in changes:
                neutral = ONE if sign in ("*", "lcm") else ZERO
                total = self.reduced(sign, Column(source, index, tree, None))
                if known.get(name) is None or not isinstance(known[name], tuple):
                    raise Unreadable("a total without a start")
                known[name] = call(sign, known[name], total) if sign in ("max", "min") else \
                    self.arithmetic(sign, [known[name], total]) if sign in ("gcd", "lcm") and known[name] != neutral else \
                    total if known[name] == neutral else (sign, known[name], total)
        self.apply_settings(loop, known)
        for name in loop.used:
            if name in loop.totals or name in loop.settings:
                raise Unreadable("a value that changes in a loop")
            known[name] = Poison()
        own = {f"{letter}{index}" for letter in "iperq"}
        exits = []
        endless = kind != "fordiv" and endless
        if endless and (loop.totals or len(loop.exits) != 1):
            raise Unreadable("a loop without an end")
        for happens, value in loop.exits:
            if not isinstance(value, tuple):
                raise Unreadable("a list from the middle of a loop")
            if names_in(value) & own or endless:
                exits.append(self.first_exit(source, index, happens, value, endless, len(loop.exits)))
                continue
            exits.append((compare(">", self.reduced("+", Column(source, index, happens, None)), ZERO), value))
        if len({repr(value) for _, value in exits}) > 1:
            raise Unreadable("two ways to leave a loop")
        return exits

    def apply_settings(self, loop, known):
        """After for(i = 1, #e, if(e[i] > 2, is = 0; break)), "is" is 0 if that happened in any round"""
        conditions = [condition for changes in loop.settings.values() for condition, _ in changes]
        if loop.breaks and (loop.totals or loop.exits or any(condition not in conditions for condition in loop.breaks)):
            raise Unreadable("a break")
        for name, changes in loop.settings.items():
            if name in loop.totals or len({repr(value) for _, value in changes}) > 1 or not isinstance(known.get(name), tuple):
                raise Unreadable("a value that changes in a loop")
            for condition, value in changes:
                happens = compare(">", self.reduced("+", Column(loop.source, loop.index, condition, loop.condition)), ZERO)
                known[name] = either_of(happens, value, known[name])

    def first_exit(self, source, index, happens, value, endless, how_many):
        """(condition, value) for the first round of a loop in which it returns something about this round"""
        if how_many != 1 or source[0] not in ("range", "divisors"):
            raise Unreadable("a value from the middle of a loop")
        start = source[1] if source[0] == "range" else ONE
        inside = happens if source[0] == "range" else both(compare("=", binary("%", source[1], ("name", f"i{index}")), ZERO), happens)
        found = substituted(value, {f"i{index}": ("least", index, start, inside)})
        if endless:
            return ONE, found
        return compare(">", self.reduced("+", Column(source, index, happens, None)), ZERO), found

    def repeat(self, statements, known, outside, loop):
        """One round of a loop, which only adds to totals, changes f[i, 1], or leaves the loop"""
        for statement in statements:
            self.steps += 1
            if statement[0] == "sequence":
                self.repeat(statement[1], known, outside, loop)
            elif statement[0] == "call" and statement[1] == "if":
                condition, yes, no = (statement[2] + [("sequence", [])] * 2)[:3]
                condition, guard = self.number(condition, known), loop.guard
                before = dict(known)
                loop.guard = both(guard, condition)
                self.repeat([yes], known, outside, loop)
                loop.guard = both(guard, call("not", condition))
                other = dict(before)
                self.repeat([no], other, outside, loop)
                loop.guard = guard
                for name, value in other.items():
                    known[name] = self.merged(condition, known.get(name), value)
            elif statement[0] == "call" and statement[1] == "return":
                loop.exits.append((loop.guard or ONE, self.value(statement[2][0], known)))
            elif statement[0] == "assign":
                self.assign_in_loop(statement, known, outside, loop)
            elif statement[0] == "call" and statement[1] == "my":
                self.value(statement, known)
            elif statement == ("name", "break"):
                loop.breaks.append(loop.guard or ONE)
            else:
                raise Unreadable("a loop with something else in it")

    def merged(self, condition, yes, no):
        if yes == no:
            return yes
        if isinstance(yes, Factored) and isinstance(no, Factored) and (yes.number, yes.index) == (no.number, no.index):
            return replace(yes, prime=either_of(condition, yes.prime, no.prime), exponent=either_of(condition, yes.exponent, no.exponent))
        if isinstance(yes, tuple) and isinstance(no, tuple):
            return either_of(condition, yes, no)
        return Poison()

    def assign_in_loop(self, statement, known, outside, loop):
        target, value = statement[1:]
        if target[0] == "index":  # f[i, 1] = ...
            table = known.get(target[1][1]) if target[1][0] == "name" else None
            if not isinstance(table, Factored) or loop.source != ("primes", table.number) or len(target[2]) != 2:
                raise Unreadable("a change of a list")
            row, which = target[2]
            if table.turned:
                row, which = which, row
            if row is None or which is None or self.value(row, known) != ("name", f"r{loop.index}") or which not in (ONE, TWO):
                raise Unreadable("a change of another place")
            if loop.exits:
                raise Unreadable("a change after a return")
            table = self.renamed(table, loop.index)
            new = self.number(value, known)
            known[target[1][1]] = replace(table, prime=new) if which == ONE else replace(table, exponent=new)
            return
        if target[0] != "name":
            raise Unreadable("a change of something else")
        name = target[1]
        if name not in outside:  # only used inside
            known[name] = self.value(value, known)
            return
        known[name] = Poison()
        if value[0] == "call" and value[1] in ("max", "min", "gcd", "lcm") and len(value[2]) == 2 and target in value[2]:
            sign, other = value[1], value[2][value[2][0] == target]
        elif value[0] == "binary" and value[1] in ("+", "*") and target in value[2:]:
            sign, other = value[1], value[3] if value[2] == target else value[2]
        elif value[0] == "binary" and value[1] == "-" and value[2] == target:
            sign, other = "+", ("negative", value[3])
        else:
            tree = self.number(value, known)
            if names_in(tree) & {f"{letter}{loop.index}" for letter in "iperq"}:  # it is only used in this round
                known[name] = tree
                loop.used.add(name)
                return
            loop.settings.setdefault(name, []).append((loop.guard or ONE, tree))
            return
        tree = self.number(other, known)
        if loop.guard is not None:
            tree = either_of(loop.guard, tree, ONE if sign in ("*", "lcm") else ZERO) if sign != "min" else self.fail("a smallest value")
        loop.totals.setdefault(name, []).append((sign, tree))

    @staticmethod
    def fail(what):
        raise Unreadable(what)

    @staticmethod
    def renamed(table, index):
        names = {f"{letter}{table.index}": ("name", f"{letter}{index}") for letter in "per"}
        return replace(table, index=index, prime=substituted(table.prime, names), exponent=substituted(table.exponent, names))

    # ---- lists ----

    def reduced(self, sign, column):
        """The sum, product, largest or smallest of a list"""
        if isinstance(column, Vector):
            if not column.items or not all(isinstance(item, tuple) for item in column.items):
                raise Unreadable("a list of lists")
            if sign in ("gcd", "lcm"):
                return self.arithmetic(sign, column.items) if len(column.items) > 1 else call("abs", column.items[0])
            total = column.items[0]
            for item in column.items[1:]:
                total = call(sign, total, item) if sign in ("max", "min") else binary(sign, total, item)
            return total
        if not isinstance(column, Column):
            raise Unreadable("a total of something that isn't a list")
        kind = REDUCTIONS[column.source[0]].get(sign)
        body = column.body
        if column.condition is not None:
            if sign == "min":
                raise Unreadable("the smallest of a part")
            body = either_of(column.condition, body, ONE if sign in ("*", "lcm") else ZERO)
        if kind is None:  # the largest of the divisors
            raise Unreadable("the largest of these")
        return (kind, column.index, *column.source[1:], body)

    def length(self, value):
        if isinstance(value, Vector):
            return "number", len(value.items)
        if isinstance(value, Factored):
            return self.how_many(("primes", value.number)) if value.turned else TWO
        if isinstance(value, Column):
            if value.source[0] in ("primes", "divisors") and value.condition is None:
                return self.how_many(value.source)
            return self.reduced("+", replace(value, body=ONE))
        raise Unreadable("the length of something else")

    @staticmethod
    def how_many(source):
        """The number of primes or divisors, always with the same index, so that these can be compared"""
        return "sumprimes" if source[0] == "primes" else "sumdiv", "0", source[1], ONE

    def column(self, table, which):
        body = {ONE: table.prime, TWO: table.exponent}.get(which)
        if body is None:
            raise Unreadable("a column")
        return Column(("primes", table.number), table.index, body, sorted=not table.is_changed() and which == ONE)

    def element(self, column, place):
        if isinstance(column, Vector):
            if place[0] == "number" and 1 <= place[1] <= len(column.items):
                return column.items[place[1] - 1]
            raise Unreadable("a place in a list")
        if not isinstance(column, Column) or column.condition is not None:
            raise Unreadable("a place in something else")
        if column.source[0] == "range":
            meaning = binary("-", binary("+", place, column.source[1]), ONE)
            return substituted(column.body, {f"i{column.index}": meaning})
        if place[0] == "name" and place[1][0] == "q" and self.loops.get(place[1][1:]) == column.source:
            return substituted(column.body, {f"i{column.index}": ("name", f"i{place[1][1:]}")})
        if column.source[0] != "primes":
            if column.source[0] == "divisors" and column.body == ("name", f"i{column.index}"):
                if place == ONE:
                    return ONE
                if place == TWO:
                    return "minprimes", self.new_index(), column.source[1], self.prime_name()
            raise Unreadable("a place in a list of divisors")
        if place[0] == "name" and place[1][0] == "r":  # in a loop over the same primes
            index = place[1][1:]
            if self.loops.get(index) != column.source:
                raise Unreadable("a loop over other primes")
            return substituted(column.body, {f"{letter}{column.index}": ("name", f"{letter}{index}") for letter in "per"})
        own = "name", f"r{column.index}"
        if own[1] in names_in(place) or any(name[0] in "per" and name[1:].isdigit() for name in names_in(place)):
            raise Unreadable("a place next to another one")
        if column.sorted and place in (ONE, self.length(column)):
            return "minprimes" if place == ONE else "maxprimes", column.index, column.source[1], column.body
        return "sumprimes", column.index, column.source[1], either_of(compare("=", own, place), column.body, ZERO)

    def prime_name(self):
        return "name", f"p{self.last_index()}"

    def last_index(self):
        number = next(self.numbers)
        self.numbers = count(number)
        return str(number - 1)

    def applied(self, function, *arguments):
        if isinstance(function, Closure):
            return self.run([function.body], {**function.known, **dict(zip(function.names, arguments))})
        return self.call_by_name(function, list(arguments))

    def function_value(self, tree, known):
        """A closure, or the name of a function"""
        if tree[0] == "closure":
            closure = Closure(tree[1], tree[2])
            closure.known = dict(known)
            return closure
        if tree[0] == "name":
            return known[tree[1]] if isinstance(known.get(tree[1]), Closure) else tree[1]
        raise Unreadable("something that isn't a function")

    def compared_lists(self, a, b):
        """For f[, 2] == [1, 2]~, also if it is sorted. One of them is written out."""
        if isinstance(a, Vector):
            a, b = b, a
        if isinstance(a, Vector) and isinstance(b, Vector):
            if len(a.items) != len(b.items):
                return ZERO
            result = ONE
            for x, y in zip(a.items, b.items):
                result = both(result, binary("=", x, y))
            return result
        if not isinstance(a, Column) or not isinstance(b, Vector) or a.source[0] != "primes" or a.condition is not None:
            raise Unreadable("a comparison of lists")
        if any(not isinstance(item, tuple) or item[0] != "number" for item in b.items) or len(b.items) > LARGEST_LIST:
            raise Unreadable("a comparison with another list")
        result = compare("=", self.length(a), self.length(b))
        if a.sorted and a.body[0] == "name" and a.body[1][0] == "e":  # vecsort(f[, 2])
            for item, times in Counter(b.items).items():
                result = both(result, compare("=", self.reduced("+", replace(a, body=compare("=", a.body, item))), ("number", times)))
            return result
        for i, item in enumerate(b.items):
            result = both(result, compare("=", self.element(a, ("number", i + 1)), item))
        return result

    # ---- expressions ----

    def number_of(self, value):
        """The number that a value stands for. PARI also takes factor(n) in place of n."""
        if isinstance(value, Factored):
            return self.multiplied(value) if value.is_changed() else value.number
        if not isinstance(value, tuple):
            raise Unreadable("something that isn't a number")
        return value

    @staticmethod
    def multiplied(table):
        return "prodprimes", table.index, table.number, binary("^", table.prime, table.exponent)

    def number(self, tree, known):
        value = self.value(tree, known)
        if not isinstance(value, tuple):
            raise Unreadable("a list where a number should be")
        return value

    def value(self, tree, known):
        self.steps += 1
        if self.steps > MOST_STEPS:
            raise Unreadable("a program that is too long")
        kind = tree[0]
        if kind == "number":
            return tree
        if kind == "name":
            if tree[1] not in known:
                raise Unreadable(f"the name {tree[1]}")
            if isinstance(known[tree[1]], Poison):
                raise Unreadable("a value from the middle of a loop")
            return known[tree[1]]
        if kind == "sequence":
            return self.run(tree[1], known)
        if kind == "negative":
            inside = self.number(tree[1], known)
            return inside if inside == ZERO else ("negative", inside)
        if kind == "not":
            return call("not", self.number(tree[1], known))
        if kind == "factorial":
            return "factorial", self.number(tree[1], known)
        if kind == "transposed":
            value = self.value(tree[1], known)
            return replace(value, turned=not value.turned) if isinstance(value, Factored) else value
        if kind == "length":
            return self.length(self.value(tree[1], known))
        if kind == "list":
            return Vector([self.value(item, known) for item in tree[1]])
        if kind == "range":
            index = self.new_index()
            return Column(("range", self.number(tree[1], known), whole_part(self.number(tree[2], known))), index, ("name", f"i{index}"))
        if kind == "set":
            _, item, name, source, condition = tree
            column = self.value(source, known)
            if condition:
                column = self.selected(lambda x: self.value(condition, {**known, name: x}), column)
            return self.changed(lambda x: self.value(item, {**known, name: x}), column)
        if kind == "index":
            if tree[1][:2] == ("call", "znstar") and tree[2] == [ONE]:
                return self.value(("call", "eulerphi", tree[1][2]), known)
            return self.place(self.value(tree[1], known), tree[2], known)
        if kind == "binary":
            return self.binary(tree, known)
        if kind == "assign":
            value = self.value(tree[2], known)
            if tree[1][0] == "index":
                self.change_place(tree[1], value, known)
            elif tree[1][0] == "name":
                known[tree[1][1]] = value
            elif tree[1][0] == "length" and tree[1][1][0] == "name":  # #f = factor(n)~
                known[tree[1][1][1]] = value
                return self.length(value)
            else:
                raise Unreadable("a change of something else")
            return value
        if kind == "closure":
            return self.function_value(tree, known)
        if kind == "call":
            return self.call(tree[1], tree[2], known)
        raise Unreadable(f"a {kind}")

    def change_place(self, target, value, known):
        """f[1, 2] = 0, or f[#f~, 1] = 1"""
        table = known.get(target[1][1]) if target[1][0] == "name" else None
        if not isinstance(table, Factored) or table.turned or len(target[2]) != 2 or None in target[2] or not isinstance(value, tuple):
            raise Unreadable("a change of a list")
        row, which = self.number(target[2][0], known), target[2][1]
        if which not in (ONE, TWO) or row[0] != "number" and row != self.how_many(("primes", table.number)):
            raise Unreadable("a change of another place")
        here = compare("=", ("name", f"r{table.index}"), row)
        known[target[1][1]] = replace(table, prime=either_of(here, value, table.prime)) if which == ONE else \
            replace(table, exponent=either_of(here, value, table.exponent))

    def place(self, value, places, known):
        if isinstance(value, Factored):
            if len(places) != 2:
                raise Unreadable("a row of factors")
            row, which = places[::-1] if value.turned else places
            if which is None:
                raise Unreadable("a row of factors")
            column = self.column(value, self.value(which, known))
            return column if row is None else self.element(column, self.number(row, known))
        if len(places) != 1 or places[0] is None:
            raise Unreadable("a part of a list")
        return self.element(value, self.number(places[0], known))

    def binary(self, tree, known):
        _, sign, left, right = tree
        a = self.value(left, known)
        if sign in ("&&", "&", "||", "|"):
            return call("and" if sign[0] == "&" else "or", self.number_of(a), self.number(right, known))
        b = self.value(right, known)
        if isinstance(a, Modular) or isinstance(b, Modular):
            return self.modular(sign, a, b)
        if not isinstance(a, tuple) or not isinstance(b, tuple):
            if sign in ("==", "!=", "<>", "==="):
                result = self.compared_lists(a, b)
                return result if sign[0] == "=" else call("not", result)
            if sign == "*" and isinstance(a, Column) and isinstance(b, Column):  # f[, 1]~ * f[, 2]
                if a.source != b.source or a.index != b.index or a.condition or b.condition:
                    raise Unreadable("a product of lists")
                return self.reduced("+", replace(a, body=binary("*", a.body, b.body)))
            raise Unreadable("arithmetic with lists")
        if sign in COMPARISONS:
            if sign[0] in "<>" and sign != "<>":  # k <= sqrt(n) as k^2 <= n, which is exact
                if b[:2] == ("call", "sqrt"):
                    a, b = binary("^", a, TWO), b[2][0]
                elif a[:2] == ("call", "sqrt"):
                    a, b = a[2][0], binary("^", b, TWO)
            return binary(COMPARISONS[sign], a, b)
        if sign == "\\":
            return call("floor", ("/", a, b))
        if sign == "\\/":
            return call("floor", ("+", ("/", a, b), ("/", ONE, TWO)))
        if sign == ">>":
            return call("floor", ("/", a, ("^", TWO, b)))
        if sign == "<<":
            return "*", a, ("^", TWO, b)
        return binary(sign, a, b)

    def modular(self, sign, a, b):
        """Mod(2, n)^k and the like"""
        modulus = a.modulus if isinstance(a, Modular) else b.modulus
        if isinstance(a, Modular) and isinstance(b, Modular) and a.modulus != b.modulus:
            raise Unreadable("two moduli")
        if sign == "^":
            if isinstance(b, Modular):
                raise Unreadable("a power")
            if b[0] == "negative":
                return self.modular("^", self.inverse(a), b[1])
            return Modular(("%", binary("^", a.number, self.number_of(b)), modulus), modulus)
        if sign == "/":
            return self.modular("*", a, self.inverse(b if isinstance(b, Modular) else Modular(self.number_of(b), modulus)))
        x, y = (part.number if isinstance(part, Modular) else self.number_of(part) for part in (a, b))
        if sign in ("==", "===", "!=", "<>"):
            if not isinstance(a, Modular) or not isinstance(b, Modular):  # one of them is a number, such as 1
                x, y = (part.number if isinstance(part, Modular) else part for part in (a, b))
            return compare("=" if sign[0] == "=" else "<>", ("%", binary("-", x, y), modulus), ZERO)
        if sign not in ("+", "-", "*"):
            raise Unreadable("arithmetic with a Mod")
        return Modular(binary(sign, x, y), modulus)

    def inverse(self, a):
        """1/x is x^(phi(m) - 1)"""
        coprime = compare("=", call("gcd", a.number, a.modulus), ONE)
        power = "%", ("^", a.number, binary("-", self.arithmetic("eulerphi", [a.modulus]), ONE)), a.modulus
        return Modular(either_of(coprime, power, ("/", ONE, ZERO)), a.modulus)  # an error, as in PARI

    def changed(self, function, value):
        if isinstance(value, Vector):
            return Vector([function(item) for item in value.items])
        if isinstance(value, Factored):  # f <- factor(n)~ has f[1] and f[2]
            value = Column(("primes", value.number), value.index, Vector([value.prime, value.exponent]))
        if not isinstance(value, Column):
            raise Unreadable("a function of something that isn't a list")
        body = function(value.body)
        if not isinstance(body, tuple):
            raise Unreadable("a list of lists")
        return replace(value, body=body, sorted=False)

    def selected(self, function, value):
        if isinstance(value, Factored):
            value = Column(("primes", value.number), value.index, Vector([value.prime, value.exponent]))
        if not isinstance(value, Column):
            raise Unreadable("a part of something else")
        condition = function(value.body)
        if not isinstance(condition, tuple):
            raise Unreadable("a condition that isn't a number")
        return replace(value, condition=both(value.condition, condition), sorted=False)

    def call(self, name, arguments, known):
        if name == "my" or name == "local":
            for part in arguments:
                if part[0] == "assign" and part[1][0] == "name":
                    known[part[1][1]] = self.value(part[2], known)
                elif part[0] == "name":
                    known[part[1]] = ZERO
                elif part[0] == "assign" and part[1][0] == "list":  # my([P, E] = factor(n)~)
                    table = self.value(part[2], known)
                    if not isinstance(table, Factored) or len(part[1][1]) != 2 or any(item[0] != "name" for item in part[1][1]):
                        raise Unreadable("names for a list")
                    for item, which in zip(part[1][1], (ONE, TWO)):
                        known[item[1]] = self.column(table, which)
                else:
                    raise Unreadable("a my")
            return ZERO
        if name == "mapisdefined":  # what is remembered can always be calculated instead
            return ZERO
        if name == "mapput":
            return ZERO
        if name == "if":
            condition, yes, no = (arguments + [("sequence", [])] * 2)[:3]
            condition = self.number(condition, known)
            if condition[0] == "number":
                return self.value(yes if condition[1] else no, known)
            return self.choice(condition, self.value(yes, dict(known)), self.value(no, dict(known)))
        if name == "lcm" and len(arguments) == 1 and arguments[0][0] == "index" and arguments[0][1][:2] == ("call", "znstar") \
                and arguments[0][2] == [TWO]:  # the orders of the cycles
            return call("A002322", self.number(arguments[0][1][2][0], known))
        if name in ("sum", "prod", "vector", "sumdiv", "sumdivmult", "vecmax", "vecmin", "apply", "select", "vecsum", "vecprod"):
            return self.over_list(name, arguments, known)
        if isinstance(known.get(name), Closure):
            return self.applied(known[name], *[self.value(argument, known) for argument in arguments])
        return self.call_by_name(name, [self.value(argument, known) for argument in arguments])

    def over_list(self, name, arguments, known):
        inside = dict(known)
        if name in ("sum", "prod", "vector"):
            if name == "vector":
                if len(arguments) != 3 or arguments[1][0] != "name":
                    raise Unreadable("a vector")
                letter, first, last = arguments[1][1], ONE, self.number(arguments[0], known)
            else:
                if len(arguments) < 3 or arguments[0][0] != "assign" or arguments[0][1][0] != "name":
                    raise Unreadable("a sum without an index")
                letter, first = arguments[0][1][1], self.number(arguments[0][2], known)
                last = self.number(arguments[1], known)
                if len(arguments) > 3 and arguments[3] != ("number", int(name == "prod")):
                    raise Unreadable("a sum with a start")
                inside = dict(known)  # with the f of #f = factor(n)~
            source, index, condition = self.start(first, last, letter, inside)
            column = Column(source, index, self.number(arguments[2], inside), condition)
            return column if name == "vector" else self.reduced("+" if name == "sum" else "*", column)
        if name in ("sumdiv", "sumdivmult"):
            if len(arguments) != 3 or arguments[1][0] != "name":
                raise Unreadable("a sum over divisors")
            index = self.new_index()
            inside[arguments[1][1]] = "name", f"i{index}"
            number = self.number_of(self.value(arguments[0], known))
            return "sumdiv", index, number, self.number(arguments[2], inside)
        if name in ("apply", "select"):
            if len(arguments) != 2:
                raise Unreadable("another kind of select")
            function = self.function_value(arguments[0], known)
            column = self.value(arguments[1], known)
            change = lambda x: self.applied(function, x)
            return self.changed(change, column) if name == "apply" else self.selected(change, column)
        if len(arguments) != 1:
            raise Unreadable("a place of the largest value")
        return self.reduced({"vecmax": "max", "vecmin": "min", "vecsum": "+", "vecprod": "*"}[name], self.value(arguments[0], known))

    # ---- the functions of PARI ----

    def primes(self, kind, number, body):
        """A sum or the like over the primes in a number. body: a function of the prime, its exponent and its rank"""
        index = self.new_index()
        return kind, index, number, body(*(("name", f"{letter}{index}") for letter in "per"))

    def call_by_name(self, name, arguments):
        if match := re.fullmatch(r"A(\d{5,6})", name):
            id = int(match[1])
            if len(arguments) == 1 and name in self.own_names:
                return call("a", self.number_of(arguments[0]))
            if len(arguments) == 1 and self.native(id):
                return call(f"A{id:06}", self.number_of(arguments[0]))
        elif name in self.own_names and len(arguments) == 1 and (name in self.inside or name not in self.functions):
            return call("a", self.number_of(arguments[0]))
        if name in self.functions:
            return self.function(name, arguments)
        if name in ("factor", "factorint") and len(arguments) == 1:
            index = self.new_index()
            return Factored(self.number_of(arguments[0]), index, ("name", f"p{index}"), ("name", f"e{index}"))
        if name == "factorback" and len(arguments) == 1:
            if isinstance(arguments[0], Factored):
                return self.multiplied(arguments[0])
            return self.reduced("*", arguments[0])
        if name == "factorback" and all(isinstance(argument, Column) for argument in arguments) and len(arguments) == 2:
            primes, exponents = arguments
            if primes.source != exponents.source or primes.index != exponents.index or primes.condition or exponents.condition:
                raise Unreadable("factors from two numbers")
            return self.reduced("*", replace(primes, body=binary("^", primes.body, exponents.body)))
        if name in ("lcm", "gcd") and len(arguments) == 1:
            whole = arguments[0]
            if name == "lcm" and isinstance(whole, Column) and whole.source[:2] == ("range", ONE) and whole.condition is None \
                    and whole.body == ("name", f"i{whole.index}"):
                return call("A003418", whole.source[2])
            return self.reduced(name, whole)
        if name == "content" and len(arguments) == 1:
            return self.reduced("gcd", arguments[0])
        if name == "Mod" and len(arguments) == 2:
            number = arguments[0].number if isinstance(arguments[0], Modular) else self.number_of(arguments[0])
            return Modular(number, self.number_of(arguments[1]))
        if name in ("lift", "centerlift", "znorder") and isinstance(arguments[0], Modular):
            own = arguments[0]
            if name == "centerlift":
                raise Unreadable("a centerlift")
            return own.lifted() if name == "lift" else call("order", own.number, own.modulus)
        if name == "znprimroot" and len(arguments) == 1:
            modulus, index = self.number_of(arguments[0]), self.new_index()
            own = "name", f"i{index}"
            most = self.arithmetic("eulerphi", [modulus])
            condition = both(compare("=", call("gcd", own, modulus), ONE), compare("=", call("order", own, modulus), most))
            return Modular(("least", index, ONE, condition), modulus)
        if name in ("invphi", "invphitau") and len(arguments) == 1:  # from the script that many entries link to
            index = self.new_index()
            return Column(("totients", self.number_of(arguments[0])), index, ("name", f"i{index}"))
        if name in OF_TOTIENTS and len(arguments) == 1:
            kind, body = OF_TOTIENTS[name]
            index = self.new_index()
            total = kind, index, self.number_of(arguments[0]), body or ("name", f"i{index}")
            return compare(">", total, ZERO) if name == "istotient" else total
        if name == "norml2" and len(arguments) == 1 and isinstance(arguments[0], Column):
            return self.reduced("+", replace(arguments[0], body=("^", arguments[0].body, TWO)))
        if name == "divisors" and len(arguments) == 1:
            index = self.new_index()
            return Column(("divisors", self.number_of(arguments[0])), index, ("name", f"i{index}"))
        if name in ("digits", "binary") and arguments:
            index = self.new_index()
            base = TWO if name == "binary" else self.number_of(arguments[1]) if len(arguments) > 1 else ("number", 10)
            return Column(("digits", self.number_of(arguments[0]), base), index, ("name", f"i{index}"))
        if name == "matsize" and len(arguments) == 1:
            if not isinstance(arguments[0], Factored):
                raise Unreadable("the size of something else")
            sizes = [self.how_many(("primes", arguments[0].number)), TWO]
            return Vector(sizes[::-1] if arguments[0].turned else sizes)
        if name in ("length",) and len(arguments) == 1:
            return self.length(arguments[0])
        if name == "vecsort" and len(arguments) == 1 and isinstance(arguments[0], Column):
            return replace(arguments[0], sorted=True)
        if name == "setintersect" and all(isinstance(part, Column) and part.source[0] == "divisors" and part.condition is None
                                          and part.body == ("name", f"i{part.index}") for part in arguments):
            return self.call_by_name("divisors", [self.arithmetic("gcd", [part.source[1] for part in arguments])])
        if name in ("Vec", "Col") and len(arguments) == 1:
            return arguments[0]
        return self.arithmetic(name, [self.number_of(argument) for argument in arguments])

    def arithmetic(self, name, x):
        """A function with numbers for its arguments"""
        if len(x) == 1:
            n = x[0]
            simple = n[0] == "name"  # a sequence can use a list of its terms, but not the parts of a product
            if name in SAME_NUMBER and simple:
                return call(SAME_NUMBER[name], n)
            if name in FROM_PRIMES:
                kind, body = FROM_PRIMES[name]
                return self.primes(kind, n, body)
            if name == "issquarefree":
                return compare("<=", self.primes("maxprimes", n, lambda p, e, r: e), ONE)
            if name == "isprimepower":  # its exponent, or 0
                return either_of(compare("=", self.primes("sumprimes", n, lambda p, e, r: ONE), ONE),
                                 self.primes("sumprimes", n, lambda p, e, r: e), ZERO)
            if name == "ispowerful":
                return compare("<>", self.primes("minprimes", n, lambda p, e, r: e), ONE)
            if name == "ispower":  # the largest m so that n is an m-th power, or 0
                index = self.new_index()
                most, own = self.primes("maxprimes", n, lambda p, e, r: e), ("name", f"i{index}")
                return either_of(compare("<", most, TWO), ZERO, ("maxof", index, TWO, most, either_of(self.is_power(n, own), own, ZERO)))
            if name == "nextprime":
                return self.search("least", n)
            if name == "precprime":
                return either_of(compare("<", n, TWO), ZERO, self.search("greatest", n))
            if name == "issquare":
                return compare("=", ("^", call("floor", call("sqrt", n)), TWO), n)
            if name == "sqr":
                return "^", n, TWO
            if name in ("factorial", "fibonacci", "sumdigits", "hammingweight", "sqrtint", "istriangular"):
                return {"factorial": lambda: ("factorial", n), "fibonacci": lambda: call("F", n),
                        "sumdigits": lambda: call("digitsum", n, ("number", 10)), "hammingweight": lambda: call("digitsum", n, TWO),
                        "sqrtint": lambda: call("floor", call("sqrt", n))}.get(name, lambda: self.fail("a number"))()
            if name == "primepi" and (n[0] == "/" or n[:2] == ("call", "sqrt")):  # it takes any real number
                n = call("floor", n)
            if name in ONE_ARGUMENT:
                return call(ONE_ARGUMENT[name], n)
        if len(x) == 2:
            a, b = x
            if name == "valuation" and (constant_prime(b) or b[0] == "name" and b[1][0] == "p"
                                        or b[0] in ("minprimes", "maxprimes") and b[3] == ("name", f"p{b[1]}")
                                        or b[:2] == ("call", "A000040")):
                if b[0] == "name":
                    raise Unreadable("a prime inside of a sum over primes")
                return self.primes("sumprimes", a, lambda p, e, r: either_of(compare("=", p, b), e, ZERO))
            if name in ("ispower", "ispowerful"):
                return self.is_power(a, b) if name == "ispower" else self.fail("another kind of powerful number")
            if name == "sigma":
                if b == ZERO:
                    return self.arithmetic("numdiv", [a])
                index = self.new_index()
                return "sumdiv", index, a, binary("^", ("name", f"i{index}"), b)
            if name == "sumdigits":
                return call("digitsum", a, b)
            if name == "sqrtnint":
                return call("floor", call("root", a, b))
            if name == "logint":
                index = self.new_index()
                return "-", ("sumdigits", index, a, b, ONE), ONE
            if name in TWO_ARGUMENTS:
                return call(TWO_ARGUMENTS[name], a, b)
            if name == "lcm":
                return "/", ("*", a, b), call("gcd", a, b)
            if name == "polcyclo":  # for a number b, from x^n - 1 = the product of these over the divisors of n
                index = self.new_index()
                own = "name", f"i{index}"
                return "proddiv", index, a, ("^", binary("-", ("^", b, own), ONE), self.arithmetic("moebius", [("/", a, own)]))
            if name == "stirling":
                return self.arithmetic("stirling", [a, b, ONE])
        if name == "stirling" and len(x) == 3 and x[2] in (ONE, TWO):
            if x[2] == TWO:
                return call("stirling2", *x[:2])
            return "*", ("^", ("negative", ONE), binary("-", *x[:2])), call("stirling1", *x[:2])
        if name in ("max", "min", "gcd", "lcm") and len(x) > 2:
            return self.arithmetic(name, [x[0], self.arithmetic(name, x[1:])])
        raise Unreadable(f"the function {name}")

    def is_power(self, n, exponent):
        return compare("=", self.primes("sumprimes", n, lambda p, e, r: compare("<>", ("%", e, exponent), ZERO)), ZERO)

    def search(self, kind, start):
        index = self.new_index()
        return kind, index, start, call("isprime", ("name", f"i{index}"))


def over_p(function):
    return lambda p, e, r: function(p, e)


SAME_NUMBER = {"omega": "A001221", "bigomega": "A001222", "numdiv": "A000005", "eulerphi": "A000010", "sigma": "A000203",
               "moebius": "A008683", "core": "A007913", "issquarefree": "A008966"}
FROM_PRIMES = {
    "omega": ("sumprimes", over_p(lambda p, e: ONE)),
    "bigomega": ("sumprimes", over_p(lambda p, e: e)),
    "numdiv": ("prodprimes", over_p(lambda p, e: ("+", e, ONE))),
    "eulerphi": ("prodprimes", over_p(lambda p, e: ("*", ("-", p, ONE), ("^", p, ("-", e, ONE))))),
    "sigma": ("prodprimes", over_p(lambda p, e: ("/", ("-", ("^", p, ("+", e, ONE)), ONE), ("-", p, ONE)))),
    "moebius": ("prodprimes", over_p(lambda p, e: either_of(compare("=", e, ONE), ("negative", ONE), ZERO))),
    "core": ("prodprimes", over_p(lambda p, e: ("^", p, ("%", e, TWO)))),
}
OF_TOTIENTS = {"istotient": ("sumtotient", ONE), "invphiNum": ("sumtotient", ONE), "invphiMax": ("maxtotient", None),
               "invphiMin": ("mintotient", None)}
ONE_ARGUMENT = {"isprime": "isprime", "ispseudoprime": "isprime", "prime": "A000040", "primepi": "A000720", "abs": "abs",
                "sign": "sign", "floor": "floor", "ceil": "ceiling", "round": "round", "sqrt": "sqrt", "numerator": "numerator",
                "denominator": "denominator", "truncate": "floor", "numbpart": "A000041", "exp": "exp", "log": "log"}
TWO_ARGUMENTS = {"gcd": "gcd", "max": "max", "min": "min", "binomial": "binomial", "bitxor": "xor", "bitor": "bitor",
                 "bitand": "bitand"}


# ---- from a tree to the language ----

RANKS = {"or": 0, "=": 1, "+": 2, "-": 2, "*": 3, "/": 3, "%": 3, "negative": 3, "^": 4, "factorial": 5}
SIGNS = {"=", "<>", "<", "<=", ">", ">="}
LETTERS = "kjmi"


class Writer:
    def __init__(self):
        self.letters = {}  # {index: its letter}
        self.primes = None  # the index whose p, e and r can be used

    def write(self, tree, least=0):
        """The text, in brackets if what it does binds less than "least" """
        kind = tree[0]
        rank = 1 if kind in SIGNS else RANKS.get(kind, 6)
        text = self.text(tree)
        return f"({text})" if rank < least else text

    def text(self, tree):
        kind = tree[0]
        if kind == "number":
            return str(tree[1])
        if kind == "name":
            return self.name(tree[1])
        if kind == "negative":
            return f"-{self.write(tree[1], 4)}"
        if kind == "factorial":
            return f"{self.write(tree[1], 6)}!"
        if kind in SIGNS:
            return f"{self.write(tree[1], 2)}{kind}{self.write(tree[2], 2)}"
        if kind in ("+", "-"):
            return f"{self.write(tree[1], 2)}{kind}{self.write(tree[2], 3) if tree[2][0] != 'negative' else self.write(tree[2], 4)}"
        if kind in ("*", "/", "%"):
            return f"{self.write(tree[1], 3)}{kind}{self.write(tree[2], 4)}"
        if kind == "^":
            return f"{self.write(tree[1], 5)}^{self.write(tree[2], 5)}"
        if kind == "call":
            return f"{tree[1]}({','.join(map(self.write, tree[2]))})"
        if kind in OVER_PRIMES:
            _, index, number, body = tree
            number, before = self.write(number, 2), self.primes
            self.primes = index
            try:
                return f"{kind}({number},{self.write(body)})"
            finally:
                self.primes = before
        if kind in WITH_INDEX:
            return self.with_index(kind, tree[1], tree[2:-1], tree[-1])
        raise Unreadable(f"a {kind}")

    def with_index(self, kind, index, others, body):
        others = [self.write(other, 2) for other in others]
        free = [letter for letter in LETTERS if letter not in self.letters.values()]
        if not free:
            raise Unreadable("too many sums inside each other")
        before, self.letters = self.letters, self.letters | {index: free[0]}
        try:
            return f"{kind}({free[0]}{',' if kind in WITH_COMMA else '='}{','.join(others)},{self.write(body)})"
        finally:
            self.letters = before

    def name(self, name):
        if name == "n":
            return name
        letter, index = name[0], name[1:]
        if letter == "i" and index in self.letters:
            return self.letters[index]
        if letter in "per" and index == self.primes:
            return letter
        raise Unreadable("a name from another loop")


def written(tree):
    if not isinstance(tree, tuple):
        raise Unreadable("a list")
    text = Writer().write(tree)
    if len(text) > TOO_MUCH or not re.search(r"(?<![A-Za-z])n(?![A-Za-z])", text):
        raise Unreadable("a formula that is too long, or without n")
    return text


# ---- what a program is about ----

PRINTING_LOOPS = ("for", "forprime", "forcomposite", "forstep")
LIST_NAME = re.compile(r"is_?(?:ok|A\d+|\w*)$|ok$|(?-i:\w*Q$)", re.IGNORECASE)


class Program:
    change = staticmethod(lambda tree: tree)  # what to do with the tree of a formula before it is written

    def __init__(self, text, own_names, native, others=None, change=None):
        self.functions, self.statements = dict(others or {}), []
        if change: self.change = change
        self.own_names, self.native = own_names, native
        self.own = []  # the names of the functions that this program defines
        for line in lines_of(text):
            try:
                tree = Parser(line).line()
            except (Unreadable, RecursionError):
                continue
            if tree[0] == "define":
                self.functions[tree[1]] = tree[2], tree[3]
                self.own.append(tree[1])
            else:
                self.statements.append(tree)
                self.define_inside(tree)

    def define_inside(self, tree):
        """apply({A000005(n) = numdiv(n)}, [1..99]) defines a function too, and so does f = n -> n^2"""
        if isinstance(tree, list):
            for part in tree:
                self.define_inside(part)
        if not isinstance(tree, tuple):
            return
        if tree[0] == "assign" and tree[1][0] == "call" and all(part[0] == "name" for part in tree[1][2]):
            name, names, body = tree[1][1], [part[1] for part in tree[1][2]], tree[2]
        elif tree[0] == "assign" and tree[1][0] == "name" and tree[2][0] == "closure":
            name, names, body = tree[1][1], *tree[2][1:]
        else:
            for part in tree[1:]:
                self.define_inside(part)
            return
        self.functions[name] = [(parameter, None) for parameter in names], body
        self.own.append(name)

    def new_translator(self):
        return Translator(self.functions, self.own_names, self.native)

    def translated(self, read):
        """What read(a Translator) gives, as text. None if it can't be read"""
        translator = self.new_translator()
        try:
            return written(self.change(read(translator)))
        except (Unreadable, RecursionError):
            return None

    def formulas(self, offset):
        rank = binary("+", N, ("number", 1 - offset)) if offset <= 1 else ("-", N, ("number", offset - 1))
        for name in self.own:
            if len([1 for _, default in self.functions[name][0] if default is None]) != 1:
                continue
            if name in self.own_names:
                yield self.translated(lambda t: t.function(name, [N]))
            elif LIST_NAME.match(name):
                yield self.translated(lambda t: self.ranked(t, ONE, rank, lambda k: t.function(name, [k])))
            else:  # lista(nn) = for(n = 1, nn, print1(f(n), ", "))
                names, body = self.functions[name]
                yield from self.printed(body, rank, {parameter: N for parameter, _ in names})
        for statement in self.statements:
            yield from self.printed(statement, rank, {})

    @staticmethod
    def ranked(translator, first, rank, condition):
        index = translator.new_index()
        return "nth", index, first, rank, translator.number_of(condition(("name", f"i{index}")))

    def printed(self, tree, rank, known):
        """From for(n = 1, 100, print1(f(n), ", ")) or for(n = 1, 100, if(isok(n), print1(n, ", "))), and from vector and select"""
        before = []
        while tree[0] == "sequence" and tree[1]:  # {my(e); for(k = 1, 100, ...)}
            *first, tree = tree[1]
            before += first
        if tree[0] != "call" or not all(first[0] == "assign" or first[:2] == ("call", "my") for first in before):
            return
        name, arguments = tree[1:]
        if name == "vector" and len(arguments) == 3 and arguments[1][0] == "name":
            letter = arguments[1][1]
            yield self.translated(lambda t: t.number(arguments[2], {**known, letter: rank}))
        if name in ("select", "apply") and len(arguments) == 2:
            yield self.translated(lambda t: self.listed(t, t.value(tree, dict(known)), rank))
        if name in PRINTING_LOOPS and len(arguments) >= 3 and arguments[0][0] == "assign" and arguments[0][1][0] == "name":
            yield self.translated(lambda t: self.from_loop(t, name, arguments, rank, known, before))

    @staticmethod
    def listed(translator, column, rank):
        """The element of a list with this rank"""
        if not isinstance(column, Column) or column.source[0] != "range" or not isinstance(column.body, tuple):
            raise Unreadable("another kind of list")
        first, own = column.source[1], f"i{column.index}"
        if column.condition is None:
            return substituted(column.body, {own: binary("-", binary("+", rank, first), ONE)})
        return substituted(column.body, {own: ("nth", column.index, first, rank, column.condition)})

    def from_loop(self, translator, kind, arguments, rank, known, before):
        known = dict(known)
        for statement in before:
            translator.value(statement, known)
        letter, first = arguments[0][1][1], translator.number(arguments[0][2], known)
        index = translator.new_index()
        own = "name", f"i{index}"
        outside = set(known)
        known[letter] = own
        condition = {"forprime": call("isprime", own), "forcomposite": both(compare(">", own, ONE), call("not", call("isprime", own)))}.get(kind)
        if kind == "forstep":
            if len(arguments) != 4 or arguments[2][0] != "number":
                raise Unreadable("a loop with other steps")
            condition = compare("=", ("%", binary("-", own, first), arguments[2]), ZERO)
        statements = [arguments[-1]]
        while True:
            statement = statements[0]
            if statement[0] == "sequence":
                statements = [*statement[1], *statements[1:]]
                if not statements:
                    raise Unreadable("a loop that prints nothing")
            elif len(statements) > 1:
                statements.pop(0)
                left_out = self.skipped_if(translator, statement, known)
                if left_out:
                    condition = both(condition, call("not", left_out))
                elif statement[0] == "assign" and statement[1][0] == "name" and statement[1][1] in outside - {letter} \
                        and statement[2][0] == "binary" and statement[1] in statement[2][2:]:
                    if condition is not None:
                        raise Unreadable("a total over some of the numbers")
                    known[statement[1][1]] = self.total_so_far(translator, statement, known, index, first)
                elif statement[0] == "assign" or statement[:2] == ("call", "my"):
                    translator.value(statement, known)
                elif statement[:2] in (("call", "while"), ("call", "until")):
                    translator.search_loop(statement, known)
                elif statement[0] != "call" or statement[1] not in LOOPS or translator.loop(statement, known):
                    raise Unreadable("a loop that does more")
            elif statement[:2] == ("call", "if") and len(statement[2]) == 2:
                condition = both(condition, translator.number(statement[2][0], known))
                statements = [statement[2][1]]
            elif statement[0] == "binary" and statement[1] in ("&&", "&", "||", "|"):  # isok(n) && print1(n, ", ")
                left = translator.number(statement[2], known)
                condition = both(condition, left if statement[1][0] == "&" else call("not", left))
                statements = [statement[3]]
            else:
                break
        if statement[0] != "call" or statement[1] not in ("print1", "print", "write") or not statement[2]:
            raise Unreadable("a loop that prints nothing")
        printed = statement[2][-1 if statement[1] == "write" else 0]
        column = Column(("range", first, ONE), index, translator.number(printed, known), condition)
        return self.listed(translator, column, rank)

    @staticmethod
    def skipped_if(translator, statement, known):
        """The condition of if(isprime(n), next) and isprime(n) && next"""
        if statement[:2] == ("call", "if") and len(statement[2]) == 2 and statement[2][1] == ("name", "next"):
            return translator.number(statement[2][0], known)
        if statement[0] == "binary" and statement[3] == ("name", "next") and statement[1] in ("&&", "||"):
            condition = translator.number(statement[2], known)
            return condition if statement[1] == "&&" else call("not", condition)
        return None

    @staticmethod
    def total_so_far(translator, statement, known, index, first):
        """s after s += f(n) in the round for n"""
        target, value = statement[1:]
        if value[0] != "binary" or value[1] not in ("+", "*") or target not in value[2:]:
            raise Unreadable("a value from the round before")
        start = known[target[1]]
        other = translator.number(value[3] if value[2] == target else value[2], {**known, target[1]: Poison()})
        round_index = translator.new_index()
        total = translator.reduced(value[1], Column(("range", first, ("name", f"i{index}")), round_index,
                                                    substituted(other, {f"i{index}": ("name", f"i{round_index}")})))
        return binary(value[1], start, total)


def from_first_term(formula, text):
    """A list that starts with its first published term. Many programs also find smaller numbers, such as 1, that the name of
    the sequence leaves out, or fail for them."""
    start, term = re.match(r"nth\(k=(\d+),", formula), re.search(r"^%S A\d+ (\d+)", text, re.MULTILINE)
    if start and term and int(term[1]) > int(start[1]):
        return f"nth(k={term[1]},{formula[start.end():]}"
    return None


def suggestions(text, id, native, change=None):
    """The formulas for a(n) from the PARI programs of an entry. text: the entry in the OEIS format, native: says if a
    sequence is native, given its number, change: what to do with the tree of a formula before it is written"""
    blocks = [program for translate, program in programs(text) if translate is pari and len(program) <= TOO_LONG]
    offset = next((int(re.match(r"-?\d+", line[11:])[0]) for line in text.splitlines() if line.startswith("%O")), 0)
    own_names = {"a", f"A{id:06}", f"a{id:06}", f"A{id}"}
    others, found = {}, {}
    for block in blocks:
        others = Program(block, own_names, native, others).functions
    for block in blocks:
        for formula in Program(block, own_names, native, others, change).formulas(offset):
            if formula and formula != "a(n)":
                found.setdefault(formula)
                if later := from_first_term(formula, text):
                    found.setdefault(later)
    return list(found)
