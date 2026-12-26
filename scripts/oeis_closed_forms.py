"""Reads formulas for a(n) from OEIS entries, and writes them as src/native/formulas.cpp wants them.

suggestions(text) gives those that an entry states as a fact, such as "2^(2^n)" for the name "a(n) = 2^(2^n)." The
program fit_formula then checks which of them gives the terms.

The entries are data, and never run as code. The Reader of oeis_series.py turns a formula into a tree, and only knows
numbers, operators and the functions it lists. The Writer here turns the tree into text for the calculator, which has
its own strict reader. What either doesn't know is an Unreadable error, and that formula is left out.
"""

import re
from fractions import Fraction

import oeis_series
from oeis_formulas import split_lines
from oeis_series import Unreadable, bracketed, PRODUCT, POWER

MOST_SUGGESTIONS = 16  # for one sequence
TOO_MUCH = 400         # characters of a formula

# The same tokens as oeis_series.py, and | for the divisors of a number, as in Sum_{d|n}
TOKEN = re.compile(oeis_series.TOKEN.pattern.replace("[-+*/^(),!=<>{}]", "[-+*/^(),!=<>{}|]"))


class Reader(oeis_series.Reader):
    """Also reads Sum_{d|n} and Product_{d|n}, as ("sumdiv" or "proddiv", index, number, tree)."""

    def peek(self):
        match = TOKEN.match(self.text, self.at)
        return match[1] if match else ""

    def take(self):
        match = TOKEN.match(self.text, self.at)
        if not match:
            raise Unreadable("the text ends too early")
        self.at = match.end()
        return match[1]

    def is_call(self, token):
        after = TOKEN.match(self.text, self.at).end()
        return re.match(r"\s*[(_]", self.text[after:]) is not None

    def single(self):
        """Also |x|, as abs(x)"""
        if self.accept("|"):
            tree = self.expression()
            self.expect("|")
            return "call", "abs", [tree]
        return super().single()

    def power(self, base=None):
        """Also n!!, as ("double factorial", tree)"""
        tree = self.single()
        while self.accept("!"):
            if self.accept("!"):
                tree = "double factorial", tree
            else:
                tree = "factorial", tree
        return ("^", tree, self.signed()) if self.accept("^") else tree

    def large_operator(self, kind):
        start = self.at
        self.expect("_")
        close = {"{": "}", "(": ")"}.get(self.take())
        index = self.take()
        if close and index.isalpha() and self.accept("|"):
            number = self.expression()
            self.expect(close)
            return {"sum": "sumdiv", "product": "proddiv"}[kind], index, number, self.term()
        self.at = start
        return super().large_operator(kind)


def read_whole(text):
    reader = Reader(text)
    tree = reader.expression()
    rest = reader.text[reader.at:]
    if not oeis_series.END.match(rest):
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
        if oeis_series.END.match(rest):
            found.append(tree)
        return found


# ---- from a tree to the language of the calculator ----

SAME = {"floor": "floor", "Floor": "floor", "ceiling": "ceiling", "ceil": "ceiling", "Ceiling": "ceiling",
        "round": "round", "Round": "round", "abs": "abs", "Abs": "abs", "sqrt": "sqrt", "Sqrt": "sqrt", "exp": "exp",
        "Exp": "exp", "log": "log", "ln": "log", "Log": "log", "sin": "sin", "cos": "cos", "tan": "tan",
        "sinh": "sinh", "cosh": "cosh", "Fibonacci": "F", "fibonacci": "F", "F": "F", "Lucas": "L", "L": "L"}
TWO = {"binomial": "binomial", "Binomial": "binomial", "C": "binomial", "Stirling2": "stirling2",
       "stirling2": "stirling2", "S2": "stirling2"}
SIGNED_STIRLING = {"Stirling1", "stirling1", "s"}  # with the signs (-1)^(n-k)
# functions of a whole number that are native sequences
SEQUENCES = {"prime": "A000040", "Prime": "A000040", "sigma": "A000203", "phi": "A000010", "EulerPhi": "A000010",
             "totient": "A000010", "mu": "A008683", "moebius": "A008683", "Moebius": "A008683", "MoebiusMu": "A008683",
             "tau": "A000005", "d": "A000005", "numdiv": "A000005", "DivisorSigma0": "A000005", "omega": "A001221",
             "bigomega": "A001222", "Catalan": "A000108", "Bell": "A000110", "pi": "A000720", "PrimePi": "A000720",
             "lpf": "A020639", "gpf": "A006530", "rad": "A007947", "core": "A007913"}
CONSTANTS = {"Pi": "pi", "pi": "pi", "e": "exp(1)", "E": "exp(1)"}
LETTERS = "kj"  # the indices of sums in the language


class Writer:
    """Writes a tree, with n for the index of the sequence."""

    def __init__(self, definitions=None, unsigned=False):
        self.indices = {}  # the name of an index in the entry: k or j in the language
        self.definitions = definitions or {}  # for "where p = prime(n)"
        self.inside = set()
        self.unsigned = unsigned  # are Stirling numbers of the first kind without their signs?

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
        if kind == "double factorial":  # m (m - 2) (m - 4) ... down to 1 or 2, and 1 for m = 0 or -1
            m = bracketed(self.text(tree[1]))
            letter, _ = self.with_index("_", lambda: "")
            return f"product({letter}=0,floor(({m}-1)/2),{m}-2*{letter})"
        if kind in ("+", "-"):
            return f"{self.text(tree[1])}{kind}{bracketed(self.text(tree[2]), PRODUCT)}"
        if kind in ("*", "/"):
            right = bracketed(self.text(tree[2]), PRODUCT if kind == "*" else POWER)
            return f"{bracketed(self.text(tree[1]), PRODUCT)}{kind}{right}"
        if kind == "^":
            return self.power(tree[1], tree[2])
        if kind in ("sum", "product"):
            return self.large_operator(*tree)
        if kind in ("sumdiv", "proddiv"):
            return self.over_divisors(*tree)
        return self.call(tree[1], tree[2])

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
        value = oeis_series.Writer.constant(exponent)
        below = bracketed(self.text(base))
        if value is not None and value.denominator != 1:  # a root, such as 2^(2/3)
            root = f"sqrt({self.text(base)})" if value.denominator == 2 else \
                f"root({self.text(base)},{value.denominator})"
            return root if value.numerator == 1 else f"{root}^{bracketed(str(value.numerator))}"
        return f"{below}^{bracketed(self.text(exponent))}"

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

    def over_divisors(self, kind, index, number, term):
        of = self.text(number)
        letter, body = self.with_index(index, lambda: self.text(term))
        return f"{kind}({letter},{of},{body})"

    def call(self, name, arguments):
        texts = lambda: [self.text(argument) for argument in arguments]
        if name in self.indices or name == "n" or name in CONSTANTS:  # n(n+1) is a product
            if len(arguments) != 1:
                raise Unreadable("a product with a comma")
            return f"{bracketed(self.name(name), PRODUCT)}*{bracketed(self.text(arguments[0]), PRODUCT)}"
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
            if (value := oeis_series.Writer.constant(power)) is None or value.denominator != 1 or value < 0:
                raise Unreadable("a sum of divisors to a power that isn't a whole number")
            letter, _ = self.with_index("_", lambda: "")
            return f"sumdiv({letter},{self.text(of)},{letter}^{value})"
        if name in SEQUENCES and len(arguments) == 1:
            return f"{SEQUENCES[name]}({self.text(arguments[0])})"
        if name in ("Bernoulli", "bernoulli", "B") and len(arguments) == 1:
            of = self.text(arguments[0])
            return f"(A027641({of})/A027642({of}))"
        if name in ("H", "Harmonic", "HarmonicNumber") and len(arguments) == 1:
            of = self.text(arguments[0])
            return f"(A001008({of})/A002805({of}))"
        raise Unreadable(f"the function {name}")


# ---- which formulas an entry has ----

SIGNED = re.compile(r"\s*(-|\[|\() *_[A-Z][^_]*_.*$")  # the signature after a formula
A_OF_N = re.compile(r"\ba\(n\) *= *")
IN_WORDS = [  # the start of a name, and what it is in the language
    (re.compile(r"(?:the )?nearest integer to ", re.IGNORECASE), "round"),
    (re.compile(r"(?:the )?(?:integer part|floor) of ", re.IGNORECASE), "floor"),
    (re.compile(r"(?:the )?ceiling of ", re.IGNORECASE), "ceiling"),
]
WHERE = re.compile(r"\b(?:where|with)\s+([a-zA-Z])\s*=\s*")
DEFINITION = re.compile(r"(?:\s*(?:where|with|,|;|and)\s*)+([a-zA-Z])\s*=\s*")  # each of a list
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
            pattern = first[:at] + "{}" + first[at + 1:]
            if pattern.format("2") == second and pattern.format("n") == last:
                return f"Sum_{{k=1..n}} ({pattern.format('k')})"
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


def formulas_in(line, is_name):
    """The trees of everything in a line that could be a formula for a(n), with how to wrap it"""
    line = SIGNED.sub("", line)
    for match in A_OF_N.finditer(line):
        if match.start() > 0 and line[match.start() - 1] in "[{":  # "[x^n]" and other notation before it
            continue
        for tree in sides(line[match.end():match.end() + TOO_MUCH]):
            yield tree, None
    if is_name:
        for pattern, function in IN_WORDS:
            if match := pattern.match(line):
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


def suggestions(text):
    """All formulas for a(n) that an entry states as a fact, the name first. text: the entry in the OEIS format."""
    facts, _, _ = split_lines(text)
    names = {line[11:] for line in text.splitlines() if line.startswith("%N")}
    found = {}
    for line in facts:
        is_name = line in names
        line = GOLDEN.sub("(1+sqrt(5))/2", line)
        if FLOOR_BRACKETS.search(line):  # [x] for floor(x)
            line = line.replace("[]", "").replace("[", "floor(").replace("]", ")")
        line = ellipsis_sums(line)
        writer = Writer(definitions_in(line), unsigned=re.search(r"\bunsigned\b", line, re.IGNORECASE) is not None)
        for tree, function in formulas_in(line, is_name):
            try:
                written = writer.text(tree)
            except (Unreadable, RecursionError):
                continue
            if not USES_N.search(written) and tree[0] != "number":
                continue
            found.setdefault(f"{function}({written})" if function else written)
            if len(found) >= MOST_SUGGESTIONS:
                return list(found)
    return list(found)
