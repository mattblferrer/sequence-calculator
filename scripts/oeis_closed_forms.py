"""Reads formulas for a(n) from OEIS entries, and writes them as src/native/formulas.cpp wants them.

suggestions(text) gives those that an entry states as a fact, such as "2^(2^n)" for the name "a(n) = 2^(2^n)." The
program fit_formula then checks which of them gives the terms. With recurrences=True, they can also have earlier terms,
such as "n*a(n-1)+1" for "a(n+1) = (n+1)*a(n) + 1".

The entries are data, and never run as code. The Reader of formula_trees.py turns a formula into a tree, and only knows
numbers, operators and the functions it lists. The Writer here turns the tree into text for the calculator, which has
its own strict reader. What either doesn't know is an Unreadable error, and that formula is left out.
"""

import re
from fractions import Fraction
from math import factorial

import formula_trees
from formula_trees import END, Unreadable, constant, parts_of, polynomial, replaced, tree_of, with_parts, without_calls
from oeis_formulas import split_lines
from oeis_series import functions_of_numbers
from series_writer import PRODUCT, POWER, bracketed

MOST_SUGGESTIONS = 16  # for one sequence
MOST_WITH_RECURRENCES = 32
TOO_MUCH = 400         # characters of a formula


class Reader(formula_trees.Reader):
    """Also reads x mod m and |x|. It leaves out the rewriting for generating functions, where F(2) isn't Fibonacci(2)."""

    def __init__(self, text):
        self.text = text.translate(formula_trees.BRACKETS)  # as long as before, which definitions_in needs
        self.at = 0

    def expression(self):
        """Also x mod m, as ("%", x, m): all of what is before"""
        tree = super().expression()
        while self.accept("mod"):
            tree = "%", tree, self.product()
        return tree

    def single(self):
        """Also |x|, as abs(x)"""
        if self.accept("|"):
            tree = self.expression()
            self.expect("|")
            return "call", "abs", [tree]
        return super().single()


def read_whole(text):
    reader = Reader(text)
    tree = reader.expression()
    rest = reader.text[reader.at:]
    if not END.match(rest):
        raise Unreadable(f"what comes after it: {rest[:20]}")
    return tree, rest


def sides(text):
    """The trees between the equal signs of "a(n) = X = Y", as far as they can be read"""
    found = []
    while True:
        reader = Reader(text)
        try:
            tree = reader.expression()
        except (Unreadable, RecursionError):
            return found
        rest = reader.text[reader.at:]
        if re.match(r"\s*=(?!=)", rest):
            found.append(tree)
            text = rest.lstrip()[1:]
            continue
        if END.match(rest):
            found.append(tree)
        return found


# ---- from a tree to the language of the calculator ----

SAME = {"floor": "floor", "Floor": "floor", "ceiling": "ceiling", "ceil": "ceiling", "Ceiling": "ceiling",
        "round": "round", "Round": "round", "abs": "abs", "Abs": "abs", "sign": "sign", "sgn": "sign",
        "signum": "sign", "sqrt": "sqrt", "Sqrt": "sqrt", "exp": "exp",
        "Exp": "exp", "log": "log", "ln": "log", "Log": "log", "sin": "sin", "cos": "cos", "tan": "tan",
        "sinh": "sinh", "cosh": "cosh", "Fibonacci": "F", "fibonacci": "F", "F": "F", "Lucas": "L", "L": "L"}
TWO = {"binomial": "binomial", "Binomial": "binomial", "C": "binomial", "Stirling2": "stirling2",
       "stirling2": "stirling2", "S2": "stirling2"}
SIGNED_STIRLING = {"Stirling1", "stirling1", "s"}  # with the signs (-1)^(n-k)
# functions of a whole number that are native sequences
SEQUENCES = {"prime": "A000040", "Prime": "A000040", "sigma": "A000203", "phi": "A000010", "EulerPhi": "A000010",
             "totient": "A000010", "mu": "A008683", "moebius": "A008683", "Moebius": "A008683", "MoebiusMu": "A008683",
             "tau": "A000005", "d": "A000005", "numdiv": "A000005", "DivisorSigma0": "A000005", "omega": "A001221",
             "Omega": "A001222",
             "PrimeNu": "A001221", "bigomega": "A001222", "PrimeOmega": "A001222", "Catalan": "A000108",
             "CatalanNumber": "A000108", "Bell": "A000110", "pi": "A000720", "PrimePi": "A000720",
             "lpf": "A020639", "gpf": "A006530", "rad": "A007947", "core": "A007913",
             "sopf": "A008472", "sopfr": "A001414", "CarmichaelLambda": "A002322", "usigma": "A034448",
             "pod": "A007955", "issquarefree": "A008966", "isprime": "A010051"}
CONSTANTS = {"Pi": "pi", "pi": "pi", "e": "exp(1)", "E": "exp(1)"}
LETTERS = "kj"  # the indices of sums in the language


class Writer:
    """Writes a tree, with n for the index of the sequence."""

    def __init__(self, definitions=None, unsigned=False, recurrences=False):
        self.indices = {}  # the name of an index in the entry: k or j in the language
        self.definitions = definitions or {}  # for "where p = prime(n)"
        self.inside = set()
        self.unsigned = unsigned  # are Stirling numbers of the first kind without their signs?
        self.recurrences = recurrences  # can there be earlier terms, such as a(n-1)?

    def text(self, tree):
        kind = tree[0]
        if kind == "number":
            return str(tree[1])
        if kind == "name":
            return self.name(tree[1])
        if kind == "negative":
            return f"-{bracketed(self.text(tree[1]), PRODUCT)}"
        if kind == "factorial":
            return f"{bracketed(self.text(tree[1]))}!"
        if kind in ("+", "-"):
            return f"{self.text(tree[1])}{kind}{bracketed(self.text(tree[2]), PRODUCT)}"
        if kind == "%":
            return f"{bracketed(self.text(tree[1]), POWER)}%{bracketed(self.text(tree[2]), POWER)}"
        if kind == "/" and (ratio := self.gamma_ratio(tree[1], tree[2])) is not None:
            return ratio
        if kind in ("*", "/"):
            right = bracketed(self.text(tree[2]), PRODUCT if kind == "*" else POWER)
            return f"{bracketed(self.text(tree[1]), PRODUCT)}{kind}{right}"
        if kind == "^":
            return self.power(tree[1], tree[2])
        if kind in ("sum", "product"):
            return self.over_divisors(*tree) if tree[3] == "divisors" else self.over_primes(*tree) if tree[3] == "primes" else \
                self.large_operator(*tree)
        if kind == "call":
            return self.call(tree[1], tree[2])
        raise Unreadable(f"a {kind}")

    def name(self, name):
        if name in self.indices:
            return self.indices[name]
        if name == "n":
            return "n"
        if name in self.definitions and name not in self.inside:
            self.inside.add(name)
            try:
                return bracketed(self.text(self.definitions[name]))
            finally:
                self.inside.discard(name)
        if name in CONSTANTS:
            return CONSTANTS[name]
        # "ns" for n*s, if each letter is known
        if len(name) > 1 and name.isalpha() and all(letter == "n" or letter in self.indices or
                                                     letter in self.definitions for letter in name):
            return "*".join(bracketed(self.name(letter), PRODUCT) for letter in name)
        raise Unreadable(f"the name {name}")

    def power(self, base, exponent):
        if base == ("name", "e") and "e" not in self.definitions:
            return f"exp({self.text(exponent)})"
        value = constant(exponent)
        below = bracketed(self.text(base))
        if value is not None and value.denominator != 1:  # a root, such as 2^(2/3)
            root = f"sqrt({self.text(base)})" if value.denominator == 2 else \
                f"root({self.text(base)},{value.denominator})"
            return root if value.numerator == 1 else f"{root}^{bracketed(str(value.numerator))}"
        return f"{below}^{bracketed(self.text(exponent))}"

    def gamma_ratio(self, top, bottom):
        """Gamma(x+c)/Gamma(c) = c (c+1) ... (c+x-1), for a constant c and a whole x >= 0. None if it isn't that."""
        if not (top[0] == bottom[0] == "call" and top[1] in GAMMA and bottom[1] in GAMMA):
            return None
        rest, shift = split_constant(top[2][0])
        if (c := constant(bottom[2][0])) is None or shift != c or rest is None:
            return None
        letter, _ = self.with_index("_", lambda: "")
        return f"product({letter}=0,{self.text(rest)}-1,{letter}+{bracketed(str(c), PRODUCT)})"

    def gamma(self, argument):
        """Gamma(x+m) = (x+m-1)! and Gamma(x+m+1/2) = sqrt(pi) (2y)!/(4^y y!) with y = x+m, for whole numbers m"""
        rest, shift = split_constant(argument)
        if rest is None and shift.denominator == 1 and shift >= 1:
            return str(factorial(shift - 1))
        written = "0" if rest is None else self.text(rest)
        if shift.denominator == 1:
            return f"{bracketed(plus(written, shift - 1))}!"
        if shift.denominator == 2:
            y = bracketed(plus(written, shift - Fraction(1, 2)))
            return f"(sqrt(pi)*(2*{y})!/(4^{y}*{y}!))"
        raise Unreadable("Gamma of a fraction other than a half")

    def letter(self, index):
        """k, or j inside a sum over k"""
        used = {known for name, known in self.indices.items() if name != index}
        free = [letter for letter in LETTERS if letter not in used]
        if not free:
            raise Unreadable("sums three deep")
        return free[0]

    def with_index(self, index, write):
        letter = self.letter(index)
        before = self.indices
        self.indices = {name: known for name, known in self.indices.items() if name != index} | {index: letter}
        try:
            return letter, write()
        finally:
            self.indices = before

    def large_operator(self, kind, index, first, last, term):
        if first is None or last is None:
            raise Unreadable("an infinite sum")
        bounds = f"{self.text(first)},{self.text(last)}"
        letter, body = self.with_index(index, lambda: self.text(term))
        return f"{kind}({letter}={bounds},{body})"

    def over_divisors(self, kind, index, number, _, term):
        of = self.text(number)
        letter, body = self.with_index(index, lambda: self.text(term))
        name = "sumdiv" if kind == "sum" else "proddiv"
        return f"{name}({letter},{of},{body})"

    def over_primes(self, kind, index, number, _, term):
        of, before = self.text(number), self.indices
        if "p" in before.values():
            raise Unreadable("a sum over primes in another one")
        self.indices = before | {index: "p"}
        try:
            return f"{'sum' if kind == 'sum' else 'prod'}primes({of},{self.text(term)})"
        finally:
            self.indices = before

    def call(self, name, arguments):
        texts = lambda: [self.text(argument) for argument in arguments]
        if name == "double_factorial":  # m (m - 2) (m - 4) ... down to 1 or 2, and 1 for m = 0 or -1
            m = bracketed(self.text(arguments[0]))
            letter, _ = self.with_index("_", lambda: "")
            return f"product({letter}=0,floor(({m}-1)/2),{m}-2*{letter})"
        if name in self.indices or name == "n" or name in CONSTANTS:  # n(n+1) is a product
            if len(arguments) != 1:
                raise Unreadable("a product with a comma")
            return f"{bracketed(self.name(name), PRODUCT)}*{bracketed(self.text(arguments[0]), PRODUCT)}"
        if name == "a" and self.recurrences and len(arguments) == 1:
            return f"a({self.text(arguments[0])})"
        if re.fullmatch(r"A\d{6}", name) and len(arguments) == 1:
            return f"{name}({self.text(arguments[0])})"
        if name in SAME and len(arguments) == 1:
            return f"{SAME[name]}({self.text(arguments[0])})"
        if name in TWO and len(arguments) == 2:
            return f"{TWO[name]}({','.join(texts())})"
        if name in SIGNED_STIRLING and len(arguments) == 2:
            top, bottom = texts()
            if self.unsigned:
                return f"stirling1({top},{bottom})"
            return f"(-1)^({top}-{bracketed(bottom, PRODUCT)})*stirling1({top},{bottom})"
        if name in ("sigma", "DivisorSigma") and len(arguments) == 2:  # sigma(n, k) or DivisorSigma(k, n)
            power, of = (arguments[1], arguments[0]) if name == "sigma" else arguments
            if (value := constant(power)) is None or value.denominator != 1 or value < 0:
                raise Unreadable("a sum of divisors to a power that isn't a whole number")
            letter, _ = self.with_index("_", lambda: "")
            return f"sumdiv({letter},{self.text(of)},{letter}^{value})"
        if name in ("gcd", "GCD", "Gcd") and len(arguments) > 1:
            first, *others = texts()
            for other in others:
                first = f"gcd({first},{other})"
            return first
        if name in CONDITIONS and len(arguments) == 2:
            left, right = (bracketed(text, PRODUCT) for text in texts())
            return f"({left}{CONDITIONS[name]}{right})"
        if name in SEQUENCES and len(arguments) == 1:
            return f"{SEQUENCES[name]}({self.text(arguments[0])})"
        if name in GAMMA and len(arguments) == 1:
            return self.gamma(arguments[0])
        if name in ("Bernoulli", "bernoulli", "B") and len(arguments) == 1:
            of = self.text(arguments[0])
            return f"(A027641({of})/A027642({of}))"
        if name in ("H", "Harmonic", "HarmonicNumber") and len(arguments) == 1:
            of = self.text(arguments[0])
            return f"(A001008({of})/A002805({of}))"
        raise Unreadable(f"the function {name}")


GAMMA = {"Gamma", "GAMMA", "gamma"}


def plus(text, value):
    """text + value, written short"""
    return text if value == 0 else f"{text}+{value}" if value > 0 else f"{text}-{-value}"


def split_constant(tree):
    """(x, c) for a tree x + c with a constant c, and (None, c) for a constant"""
    if (value := constant(tree)) is not None:
        return None, value
    if tree[0] in ("+", "-") and (value := constant(tree[2])) is not None:
        return tree[1], value if tree[0] == "+" else -value
    if tree[0] == "+" and (value := constant(tree[1])) is not None:
        return tree[2], value
    return tree, Fraction(0)


# ---- which formulas an entry has ----

SIGNED = re.compile(r"\s*(-|\[|\() *_[A-Z][^_]*_.*$")  # the signature after a formula
A_OF_N = re.compile(r"\ba\(n\) *= *")
SHIFTED_A_OF_N = re.compile(r"\ba\( *n *(?:([-+]) *(\d{1,3}) *)?\) *= *")
A_OF_N_IN_WORDS = re.compile(r"(?:a\(n\)\s*=\s*|a\(n\)\s+is\s+)?")
IN_WORDS = [  # the start of a name, and what it is in the language
    (re.compile(r"(?:the )?(?:nearest integer to|integer nearest(?: to)?) ", re.IGNORECASE), "round"),
    (re.compile(r"(?:the )?(?:integer part|floor) of ", re.IGNORECASE), "floor"),
    (re.compile(r"(?:the )?ceiling of ", re.IGNORECASE), "ceiling"),
]
WHERE = re.compile(r"\b(?:where|with)\s+([a-zA-Z])\s*=\s*")
DEFINITION = re.compile(r"(?:\s*(?:where|with|,|;|and)\s*)+([a-zA-Z])\s*=\s*")  # each of a list
MODULO = re.compile(r"\s+(?:reduced )?mod(?:ulo)?\s+", re.IGNORECASE)
GOLDEN = re.compile(r"(?:the )?golden ratio(?: phi)?(?: *= *\(1 *\+ *sqrt\(5\)\) */ *2)?", re.IGNORECASE)
FLOOR_BRACKETS = re.compile(r"\[ *\] *(?:=|denotes|is) *(?:the )?floor", re.IGNORECASE)
FORMULA_AT_END = re.compile(r"(?<=[\s:])(?=[(\d]|[A-Za-z]+\(|n\b)")  # where a formula can start in a name


ELLIPSIS = re.compile(r"([^\s+=]+) *\+ *([^\s+=]+) *\+ *(?:\.\.\.|\.\.) *\+ *([^\s+=,;.]+)")


def ellipsis_sums(line):
    """f(1)+f(2)+...+f(n) as Sum_{k=1..n} f(k), if the three terms differ only there"""
    def as_sum(match):
        first, second, last = match.groups()
        for at in (i for i, c in enumerate(first) if c == "1"):
            if first[at - 1:at].isalnum() or first[at + 1:at + 2].isalnum():
                continue
            before, after = first[:at], first[at + 1:]
            if before + "2" + after == second and before + "n" + after == last:
                return f"Sum_{{k=1..n}} ({before}k{after})"
        return match[0]
    return ELLIPSIS.sub(as_sum, line)


def definitions_in(line):
    """{letter: tree} for "where p = prime(n)", also for lists such as "where r=sqrt(2), s=sqrt(3), and t=sqrt(5)" """
    found = {}
    for match in WHERE.finditer(line):
        at = match.start()
        while definition := DEFINITION.match(line, at):
            try:
                tree, rest = read_whole(line[definition.end():definition.end() + TOO_MUCH])
            except (Unreadable, RecursionError):
                break
            if definition[1] not in "nkj":
                found.setdefault(definition[1], tree)
            at = definition.end() + len(line[definition.end():definition.end() + TOO_MUCH]) - len(rest)
    return found


def in_order(tree):
    """The same tree, with a(n-2) instead of a(n-1-1)"""
    if tree[0] == "call" and tree[1] == "a" and len(tree[2]) == 1 and (index := polynomial(tree[2][0], "n")):
        return "call", "a", [tree_of(index, "n")]
    return with_parts(tree, in_order)


def shifted(tree, by):
    """The formula for a(n), given the one for a(n+by)"""
    if by:
        change = ("-" if by > 0 else "+", ("name", "n"), ("number", abs(by)))
        tree = replaced(without_calls(tree, "n"), ("name", "n"), change)
    return in_order(tree)


# ---- equations with several terms, such as n*a(n) - (2*n-1)*a(n-1) = 0 ----

def distance(tree):
    """c for a tree a(n+c), or None"""
    if tree[0] == "call" and tree[1] == "a" and len(tree[2]) == 1 and (index := polynomial(tree[2][0], "n")):
        if len(index) == 2 and index[1] == 1 and index[0].denominator == 1:
            return int(index[0])
    return None


def distances(tree):
    if (found := distance(tree)) is not None:
        return {found}
    return set().union(*map(distances, parts_of(tree)))


def combined(sign, a, b):
    """a + b or a - b, where None is 0"""
    if b is None:
        return a
    if a is None:
        return b if sign == "+" else ("negative", b)
    return sign, a, b


def multiplied(a, b):
    return b if a == ("number", 1) else a if b == ("number", 1) else ("*", a, b)


def negated(tree):
    """-tree, without a minus sign in front if possible"""
    if tree[0] == "negative":
        return tree[1]
    if tree[0] == "-":
        return "-", tree[2], tree[1]
    if tree[0] == "+":
        return "-", negated(tree[1]), tree[2]
    if tree[0] in ("*", "/") and tree[1][0] in ("negative", "*", "/", "-"):
        return tree[0], negated(tree[1]), tree[2]
    return "negative", tree


def linear_in(tree, wanted):
    """(p, q) for a tree p*a(n+wanted) + q, where None is 0. Unreadable if it isn't one."""
    if distance(tree) == wanted:
        return ("number", 1), None
    if wanted not in distances(tree):
        return None, tree
    kind = tree[0]
    if kind == "negative":
        return tuple(combined("-", None, part) for part in linear_in(tree[1], wanted))
    if kind in ("+", "-"):
        a, b = linear_in(tree[1], wanted), linear_in(tree[2], wanted)
        return combined(kind, a[0], b[0]), combined(kind, a[1], b[1])
    if kind == "*":
        (p, q), (r, s) = linear_in(tree[1], wanted), linear_in(tree[2], wanted)
        if p is None or r is None:
            p, q, other = (p, q, s) if r is None else (r, s, q)
            return tuple(part and multiplied(other, part) for part in (p, q))
    if kind == "/" and wanted not in distances(tree[2]):
        return tuple(part and ("/", part, tree[2]) for part in linear_in(tree[1], wanted))
    raise Unreadable("an equation that isn't linear in the last term")


def solved(left, right):
    """The formula for a(n) from an equation, by its term that is furthest on"""
    found = distances(left) | distances(right)
    if not found:
        raise Unreadable("an equation without terms")
    zero = ("number", 0)
    whole = left if right == zero else right if left == zero else ("-", left, right)
    p, q = linear_in(whole, max(found))
    if p is None or q is None:
        raise Unreadable("an equation without a solution")
    p, value = (p[1], q) if p[0] == "negative" else (p, negated(q))
    return shifted(value if p == ("number", 1) else ("/", value, p), max(found))


EQUATION_START = re.compile(r"^|[:;.,] +|\b(?:recurrence|equation|satisfies|have|and)\b:? *")


def equations_in(line):
    """The formulas for a(n) from the equations in a line"""
    end = 0
    for match in EQUATION_START.finditer(line):
        if match.end() < end or "a(" not in line[match.end():]:
            continue
        reader = Reader(line[match.end():match.end() + TOO_MUCH])
        try:
            left = reader.expression()
            reader.expect("=")
            right = reader.expression()
        except (Unreadable, RecursionError):
            continue
        if not END.match(reader.text, reader.at):
            continue
        end = match.end() + reader.at
        try:
            yield solved(without_calls(left, "n"), without_calls(right, "n"))
        except Unreadable:
            continue


def formulas_in(line, is_name, recurrences=False):
    """The trees of everything in a line that could be a formula for a(n), with how to wrap it"""
    line = SIGNED.sub("", line)
    for match in (SHIFTED_A_OF_N if recurrences else A_OF_N).finditer(line):
        if match.start() > 0 and line[match.start() - 1] in "[{":  # "[x^n]" and other notation before it
            continue
        if recurrences and line[:match.start()].rstrip()[-1:] in tuple("+-*/^"):  # the end of an equation, see below
            continue
        by = int(match[1] + match[2]) if recurrences and match[2] else 0
        for tree in sides(line[match.end():match.end() + TOO_MUCH]):
            yield shifted(tree, by) if recurrences else tree, None
    if recurrences:
        for tree in equations_in(line):
            yield tree, None
    if is_name:
        for pattern, function in IN_WORDS:
            if match := pattern.match(line) or pattern.match(line, A_OF_N_IN_WORDS.match(line).end()):
                for tree in sides(line[match.end():match.end() + TOO_MUCH]):
                    yield tree, function
        for tree in sides(line[:TOO_MUCH]):  # a name such as "2^(2^n)."
            yield tree, None
        # or a formula at the end of a name, as in "Binomial coefficients binomial(5n,n)."
        for match in FORMULA_AT_END.finditer(line):
            try:
                tree, rest = read_whole(line[match.start():match.start() + TOO_MUCH])
            except (Unreadable, RecursionError):
                continue
            if rest.strip() in ("", "."):
                yield tree, None
                return


USES_N = re.compile(r"(?<![A-Za-z])n(?![A-Za-z])")


def suggestions(text, recurrences=False):
    """All formulas for a(n) that an entry states as a fact, the name first. text: the entry in the OEIS format."""
    most = MOST_WITH_RECURRENCES if recurrences else MOST_SUGGESTIONS
    facts, _, _ = split_lines(text)
    names = {line[11:] for line in text.splitlines() if line.startswith("%N")}
    found = {}
    for line in facts:
        is_name = line in names
        for line in ways_to_read(line):
            unsigned = re.search(r"\bunsigned\b", line, re.IGNORECASE) is not None
            writer = Writer(definitions_in(line), unsigned, recurrences)
            for tree, function in formulas_in(line, is_name, recurrences):
                try:
                    written = writer.text(tree)
                except (Unreadable, RecursionError):
                    continue
                if not USES_N.search(written) and tree[0] != "number":
                    continue
                found.setdefault(f"{function}({written})" if function else written)
                if len(found) >= most:
                    return list(found)
    return list(found)


ROOT_NAMES = {"square": 2, "cube": 3, "fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8, "ninth": 9,
              "tenth": 10}
POWERS_OF_ROOT = re.compile(r"^Powers of (?:the )?(\w+) root of (\d+),? (rounded to (?:the )?nearest integer|rounded down"
                            r"|rounded up)", re.IGNORECASE)
ROUNDED = {"rounded down": "floor", "rounded up": "ceiling"}


def powers_of_root(match):
    """'Powers of cube root of 2 rounded to nearest integer' as a formula"""
    root = ROOT_NAMES.get(match[1].lower()) or (int(match[1][:-2]) if re.fullmatch(r"\d+(?:st|nd|rd|th)", match[1]) else 0)
    if not root:
        return match[0]
    return f"a(n) = {ROUNDED.get(match[3].lower(), 'round')}((({match[2]})^(1/{root}))^n)"


RELATION = re.compile(r"(<=|>=|<>|!=|==|=|<|>)")
IVERSON = {"=": "isequal", "==": "isequal", "<": "isless", "<=": "isatmost"}
CONDITIONS = {"isequal": "=", "isless": "<", "isatmost": "<="}


def iverson_brackets(line):
    """[A = B], which is 1 if that is true and 0 if not, as isequal(A,B). [A = B = C] is a product of two."""
    def as_product(match):
        parts = RELATION.split(match[1])
        if len(parts) < 3 or len(parts) % 2 == 0:
            return match[0]
        conditions = []
        for left, relation, right in zip(parts[::2], parts[1::2], parts[2::2]):
            if relation in (">", ">="):
                left, relation, right = right, relation.replace(">", "<"), left
            if relation not in IVERSON:
                return match[0]
            conditions.append(f"{IVERSON[relation]}({left.strip()},{right.strip()})")
        return f"({'*'.join(conditions)})"
    return re.sub(r"\[([^\[\]]*)\]", as_product, line)


def ways_to_read(line):
    """The line with some notation written out. Old entries often use [x] for floor(x), so that is a second way to read
    it, unless the line says so."""
    line = line.replace("**", "^")
    if "Iverson" in line:
        named = iverson_brackets(line)
        for name, number in functions_of_numbers(line).items():  # [c(i) = 1], where c = A010051
            named = re.sub(rf"\b{name}\((?=[^)])", f"{number}(", named)
        return [named]
    line = ellipsis_sums(MODULO.sub(" mod ", GOLDEN.sub("(1+sqrt(5))/2", POWERS_OF_ROOT.sub(powers_of_root, line))))
    with_floor = FLOOR_BRACKETS.sub("", line).replace("[", "floor(").replace("]", ")")
    if FLOOR_BRACKETS.search(line):
        return [ellipsis_sums(with_floor)]
    if "[" in line and not re.search(r"\[[a-z]\^", line):  # not [x^n] for a coefficient
        return [line, ellipsis_sums(with_floor)]
    return [line]
