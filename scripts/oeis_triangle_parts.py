"""Reads from OEIS entries which part of a triangle or array a sequence is, and writes that as a formula with its entries, as
src/native/formulas.cpp wants them. Parts(others).suggestions(id, text) gives the formulas for lines such as

  - "Column 3 of triangle A060058", "Row 2 of array A083064", "Main diagonal of A082231" and "Central terms of A131910",
  - "Row sums of A014622", also alternating or of the squares, "Antidiagonal sums of A124642" and "Row products of A093911",
  - "a(n) = Sum_{k=0..n-1} T(n,k)*T(n,k+1), T given by A026736", and formulas with entries such as A092422(n+1,2).

What n and k count from is often only said in the other entry, or nowhere. So this tries the usual ways, and compares each
with the published terms of both sequences first. Only what agrees goes to the program fit_formula, which then calculates all
known terms. others: {A-number: (offset, layout)} of the native sequences, from fit_triangle --layouts. For one that is native
without a layout, the usual ones are tried, and its entries become terms, such as A027113(n*(n+1)/2+k).
"""

import math
import re
from fractions import Fraction

import oeis_closed_forms
import oeis_triangles
from formula_trees import Unreadable, names_in, parts_of, replaced, with_parts
from oeis_formulas import split_lines
from oeis_triangle_relations import regular
from series_writer import PRODUCT, bracketed

MOST_SOURCES = 3        # in one line
MOST_SUGGESTIONS = 3    # for one sequence
CERTAIN = 10            # with as many equal terms, no other suggestions are needed. Each takes fit_formula a while
MOST_COMPARED = 40      # terms
MOST_KNOWN = 6000       # terms of the other sequence
ENOUGH = 3              # terms that both sequences know, if the line says only in words what it is
ENOUGH_FOR_FORMULA = 2
MOST_WRONG = 2          # terms at the start that may differ, see fit_formula
LONGEST_SUM = 400       # when comparing
USUAL = ("rows 0 0 n", "rows 1 1 n", "up 0 0", "down 0 0")
N, K = ("name", "n"), ("name", "k")


class Unknown(Exception):
    """An entry that isn't in the published terms"""


# ---- trees, as in formula_trees.py. An entry is ("entry", source, n, k) ----

def number(value):
    return ("number", value) if value >= 0 else ("negative", ("number", -value))


def plus(tree, by):
    """tree + by, written short"""
    if tree[0] == "number":
        return number(tree[1] + by)
    if tree[0] in "+-" and tree[2][0] == "number":
        return plus(tree[1], by + (tree[2][1] if tree[0] == "+" else -tree[2][1]))
    return tree if by == 0 else ("+", tree, ("number", by)) if by > 0 else ("-", tree, ("number", -by))


def minus(a, b):
    """a - b, written short, also for n+k - k"""
    if b[0] == "number":
        return plus(a, -b[1])
    if a == b:
        return number(0)
    if a[0] in "+-" and a[2][0] == "number":
        return plus(minus(a[1], b), a[2][1] if a[0] == "+" else -a[2][1])
    if b[0] in "+-" and b[2][0] == "number":
        return plus(minus(a, b[1]), -b[2][1] if b[0] == "+" else b[2][1])
    if a[0] == "+" and b in a[1:]:
        return a[2] if b == a[1] else a[1]
    if b[0] == "-" and b[1] == a:
        return b[2]
    return "-", a, b


def times(factor, tree):
    return tree if factor == 1 else ("*", ("number", factor), tree)


def moved(tree, by):
    """The tree with n+by in place of n, and n instead of n+1-1"""
    if tree == N:
        return plus(N, by)
    tree = with_parts(tree, lambda part: moved(part, by))
    return plus(tree[1], tree[2][1] if tree[0] == "+" else -tree[2][1]) if tree[0] in "+-" and tree[2][0] == "number" else tree


def half(tree):
    return "call", "floor", [("/", tree, ("number", 2))]


def signed(tree, exponent):
    return "*", ("^", ("negative", ("number", 1)), exponent), tree


def value_of(tree, names):
    """The value for these names. Unknown if an entry isn't known, and Unreadable for what isn't needed here"""
    kind = tree[0]
    if kind == "number":
        return tree[1]
    if kind == "name":
        if tree[1] not in names:
            raise Unreadable(f"the name {tree[1]}")
        return names[tree[1]]
    if kind == "entry":
        return tree[1].at(value_of(tree[2], names), value_of(tree[3], names))
    if kind == "negative":
        return -value_of(tree[1], names)
    if kind in ("sum", "product", "maxof", "minof") and isinstance(tree[3], tuple) and tree[2]:
        first, last = math.ceil(value_of(tree[2], names)), math.floor(value_of(tree[3], names))
        if last - first > LONGEST_SUM:
            raise Unknown
        values = [value_of(tree[4], names | {tree[1]: i}) for i in range(first, last + 1)]
        if kind in ("maxof", "minof"):
            if not values:
                raise Unknown
            return max(values) if kind == "maxof" else min(values)
        return sum(values) if kind == "sum" else math.prod(values)
    if kind == "compare":
        a, b = value_of(tree[2], names), value_of(tree[3], names)
        return int(a == b if tree[1] == "=" else a != b)
    if kind == "call" and tree[1] in ("floor", "ceiling", "sqrt", "abs") and len(tree[2]) == 1:
        x = value_of(tree[2][0], names)
        if tree[1] == "sqrt":
            if x < 0:
                raise Unknown
            return math.isqrt(x) if x == int(x) and math.isqrt(int(x)) ** 2 == x else math.sqrt(x)
        return {"floor": math.floor, "ceiling": math.ceil, "abs": abs}[tree[1]](x)
    if kind == "call" and tree[1] in ("binomial", "C") and len(tree[2]) == 2:
        n, k = (value_of(part, names) for part in tree[2])
        return math.comb(n, k) if 0 <= k <= n else 0
    if kind == "call" and tree[1] == "gcd":
        return math.gcd(*(value_of(part, names) for part in tree[2]))
    if kind == "factorial":
        x = value_of(tree[1], names)
        if not 0 <= x <= 200:
            raise Unknown
        return math.factorial(x)
    if kind in ("+", "-", "*", "/", "^", "%"):
        a, b = value_of(tree[1], names), value_of(tree[2], names)
        if kind == "+":
            return a + b
        if kind == "-":
            return a - b
        if kind == "*":
            return a * b
        if kind == "%" and b:
            return a % b
        if kind == "/" and b:
            quotient = Fraction(a) / Fraction(b)
            return int(quotient) if quotient.denominator == 1 else quotient
        if kind == "^" and abs(b) <= 500 and (a or b >= 0):
            return (Fraction(a) ** b if b < 0 else a ** b) if isinstance(b, int) else a ** float(b)
        raise Unknown
    raise Unreadable(f"a {kind}")


class Writer(oeis_closed_forms.Writer):
    def text(self, tree):
        if tree[0] == "entry":
            return tree[1].entry(tree[2], tree[3], self)
        if tree[0] in ("maxof", "minof"):
            return self.large_operator(*tree)
        if tree[0] == "compare":
            return f"({bracketed(self.text(tree[2]), PRODUCT)}{tree[1]}{bracketed(self.text(tree[3]), PRODUCT)})"
        return super().text(tree)


# ---- the other sequence ----

class Source:
    """A triangle or array: where its entries are, and what is known about them"""

    def __init__(self, id, offset, layout, terms, native=None):
        """native: the layout in the calculator, if it is another one. An array may be there as the triangle of its
        antidiagonals. "" is for a sequence without a layout."""
        words = layout.split()
        self.name, self.offset, self.terms = f"A{id:06}", offset, terms
        self.native = None if native is None else ("", 0, 0) if native == "" else regular(native)
        self.way, self.first_row = words[0], int(words[1])
        self.places = {}
        if self.way == "rows":
            self.from_, self.to = (oeis_triangles.read_value(word) for word in words[2:4])
            n = self.first_row
            while len(self.places) < len(terms) and n < self.first_row + len(terms) + 5:
                for k in range(self.first(n), self.last(n) + 1):
                    self.places[n, k] = len(self.places)
                n += 1
            self.first_column = self.first(self.first_row)
        else:
            self.first_column = int(words[2])
            diagonal = 0
            while len(self.places) < len(terms):
                for i in range(diagonal + 1):
                    row, column = (i, diagonal - i) if self.way == "down" else (diagonal - i, i)
                    self.places[self.first_row + row, self.first_column + column] = len(self.places)
                diagonal += 1

    def is_array(self):
        return self.way != "rows"

    def first(self, n):
        return int(value_of(self.from_, {"n": n}))

    def last(self, n):
        return int(value_of(self.to, {"n": n}))

    def is_inside(self, n, k):
        if self.is_array():
            return n >= self.first_row and k >= self.first_column
        return n >= self.first_row and self.first(n) <= k <= self.last(n)

    def at(self, n, k):
        if n != int(n) or k != int(k):
            raise Unknown
        place = self.places.get((n, k), len(self.terms))
        if place < len(self.terms):
            return self.terms[place]
        if self.is_inside(n, k):
            raise Unknown
        if self.native and not self.native[0]:  # a formula with its terms doesn't know that the entries outside are 0
            raise Unreadable("an entry outside of the triangle")
        return 0

    def entry(self, n, k, writer):
        if not self.native:
            return f"{self.name}({writer.text(n)},{writer.text(k)})"
        way, first_row, first_column = self.native
        row, column = plus(n, -self.first_row), plus(k, -self.first_column)
        diagonal, place = (joined(row, column), column if self.way == "up" else row) if self.is_array() else (row, column)
        if not way:
            index = "+", ("/", ("*", diagonal, plus(diagonal, 1)), ("number", 2)), place
            return f"{self.name}({writer.text(plus(index, self.offset))})"
        rest = minus(diagonal, place)
        n, k = {"rows": (diagonal, place), "up": (rest, place), "down": (place, rest)}[way]
        return f"{self.name}({writer.text(plus(n, first_row))},{writer.text(plus(k, first_column))})"


def joined(a, b):
    """a + b, where the constants are together"""
    if a[0] == "number":
        return plus(b, a[1])
    if b[0] == "number":
        return plus(a, b[1])
    if b[0] in "+-" and b[2][0] == "number":
        return plus(joined(a, b[1]), b[2][1] if b[0] == "+" else -b[2][1])
    if a[0] in "+-" and a[2][0] == "number":
        return plus(joined(a[1], b), a[2][1] if a[0] == "+" else -a[2][1])
    if a[0] == "-" and a[2] == b:
        return a[1]
    if b[0] == "-" and b[2] == a:
        return b[1]
    return ("*", number(2), a) if a == b else ("+", a, b)


# ---- what a line says ----

ORDINALS = {word: value for value, words in enumerate((
    "first 1st leading", "second 2nd", "third 3rd", "fourth 4th", "fifth 5th", "sixth 6th", "seventh 7th", "eighth 8th",
    "ninth 9th", "tenth 10th", "eleventh 11th", "twelfth 12th", "thirteenth 13th", "fourteenth 14th", "fifteenth 15th"), 1)
    for word in words.split()}
NUMBERS = re.compile(r"(?<![\w^.])-?\d{1,3}(?:st|nd|rd|th)?(?![\w.]\w|\w)|\b(?:" + "|".join(w for w in ORDINALS if w[0].isalpha()) + r")\b")
SCALED = re.compile(r"divided|half|third|fourth|quarter|fifth|sixth|seventh|eighth|ninth|tenth|twice|times|multiplied|scaled|/ ?\d|"
                    r"\bone\b|double")
ONE_ENTRY = re.compile(r"\b(?:T|A\d{6})\((?:[^,()]|\([^()]*\))*,(?:[^()]|\([^()]*\))*\)")
PART = re.compile(r"\b(rows?|columns?|(?:sub|super|anti)?-?diagonals?|central|middle|edges?|borders?|hypotenuse|terms?|entry|entries)\b")
ABOUT_TERMS = re.compile(r"(?:right|left|initial|first|final|last|largest|smallest|leading|end|maxim|minim|least|greatest|central|middle)")
COUNTED = re.compile(r"\bnumber of (nonzero|zero|odd|even|one|0|1)(?:'?s)?\b")
OTHER = re.compile(r"A\d{6}")
T_ENTRY = re.compile(r"\b(?:T|t|A\d{6}|R|M|S|U|V|A|a)\s*\([^()=]*,")
CALL = r"T\(((?:[^,()]|\([^()]*\))*),((?:[^()]|\([^()]*\))*)\)"
DOTS = re.compile(rf"{CALL} *\+ *{CALL} *\+ *(?:{CALL} *\+ *)?\.\.\. *\+ *{CALL}(?:, *(?:where )?m *= *([^,;:]+))?")
IN_BRACES = re.compile(rf"(?:a\(n\) *= *)?(Sum|MAX|Max) ?\{{ ?({CALL}[^{{}}:]*)(.*)")
RANGE = re.compile(r"(\w) *= *(\d+), *(?:\d+, *)?\.\.\., *([^{},;]+)|(\d+) *<= *(\w) *<= *((?:[^,;()]|\([^()]*\))+)")


def with_floors(line):
    return re.sub(r"\[ *([^\[\]]*?) *\]", r"floor(\1)", line)


def as_formulas(line):
    """The formulas with T(n,k) or A123456(n,k) in a line, in the notation of formula_trees.py"""
    line = with_floors(line.strip())
    if match := IN_BRACES.match(line):
        term, rest = match[2], match[5]
        for index, first, last, other_first, other_index, other_last in reversed(RANGE.findall(rest)):
            term = f"Sum_{{{index or other_index}={first or other_first}..{last or other_last}}} {term}"
        return [term]
    line = re.sub(r"^a\(n\) *= *", "", line)
    if match := DOTS.match(line):
        (row, first), (last_row, last), m = match.groups()[:2], match.groups()[6:8], match[9]
        if row == last_row:
            first, last = (re.sub(r"\bm\b", f"({m})", end) if m else end for end in (first, last))
            return [f"Sum_{{k={first}..{last}}} T({row},k)"]
    if not T_ENTRY.search(line):
        return []
    inside = [match[0] for match in ONE_ENTRY.finditer(line)]
    return list(dict.fromkeys([line, *inside[:3]]))


def numbers_in(line):
    """The numbers and ordinals that aren't in A-numbers, and those next to them, because one may count from 0 or 1"""
    found = []
    for match in NUMBERS.finditer(line):
        word = re.sub(r"(st|nd|rd|th)$", "", match[0]) if match[0][0] in "-0123456789" else match[0]
        found.append(ORDINALS.get(match[0]) or int(word))
    return list(dict.fromkeys(found + [x + by for x in found for by in (-1, 1)]))


def shifts(most=3, least=None):
    """0, 1, -1, 2, -2, ..."""
    least = -most if least is None else least
    return sorted(range(least, most + 1), key=lambda by: (abs(by), -by))


def row_ends(source, n):
    """The first and the last k of row n, as trees"""
    return tuple(replaced(end, N, n) for end in (source.from_, source.to))


def over_row(source, n, term, kind="sum"):
    """The sum of term(n, k) over a row, or over an antidiagonal of an array, for which n counts from 0"""
    if source.is_array():
        first, column = source.first_row, plus(K, source.first_column)
        row = plus(minus(n, K), first)
        # the order of the terms, for signs
        return kind, "k", number(0), n, term(row, column)
    return kind, "k", *row_ends(source, n), term(n, K)


def parts_in(line, source):
    """The trees for what the words of a line can mean"""
    words = line.lower()
    where = {match[1] for match in PART.finditer(words)}
    numbers = numbers_in(OTHER.sub(" ", words))
    row, column = source.first_row, source.first_column
    is_sum, is_product = re.search(r"\bsums?\b", words), "product" in words
    diagonals = [word for word in where if "diagonal" in word]
    entry = lambda n, k: ("entry", source, n, k)
    absolute = lambda n, k: ("call", "abs", [entry(n, k)])
    start = 0 if source.is_array() else row  # what over_row counts from

    if is_sum or is_product or re.search(r"largest|\bmax|greatest|smallest|\bmin|least", words):
        kind = "sum" if is_sum else "product" if is_product else "maxof" if re.search(r"largest|\bmax|greatest", words) else "minof"
        terms = [entry]
        if re.search("absolute|unsigned", words):
            terms.append(absolute)
        if "square" in words and is_sum:
            terms.insert(0, lambda n, k: ("^", entry(n, k), ("number", 2)))
        if "alternat" in words or "signed" in words:
            terms = [lambda n, k: signed(entry(n, k), minus(n, k)), lambda n, k: signed(entry(n, k), k)] + terms
        for term in terms:
            for by in shifts():
                n = plus(N, by)
                if not diagonals or source.is_array() or "row" in words or "rows" in words:
                    yield over_row(source, plus(n, start), term, kind)
                if diagonals and not source.is_array():
                    # T(n,0) + T(n-1,1) + ..., as long as it can be in the triangle
                    slope = 1 if (source.from_, source.to) in ((number(0), N), (number(1), N)) else 0
                    last = half(plus(n, column - row)) if slope else n
                    yield kind, "k", number(0), last, term(plus(minus(n, K), row), plus(K, column))
        if "column" in where or "columns" in where:
            return
    if diagonals and not any("anti" in word for word in diagonals):
        stated = [x for x in numbers if abs(x) <= 30]
        steps = [0] if "main" in words else sorted({y for x in stated for y in (x, -x)}, key=abs) if stated else shifts(12)
        for step in [*steps, *(x for x in shifts(3) if x not in steps)]:
            for by in shifts(3 + abs(step)):
                yield entry(plus(N, by), plus(N, by + step))
    if where & {"column", "columns"}:
        for which in numbers or [column, column + 1]:
            for by in shifts(abs(which) + 3):
                yield entry(plus(N, by), number(which))
                if not source.is_array() and re.search("right|diagonal", words):
                    yield entry(plus(N, by), plus(N, by - which))
    if where & {"row", "rows"} and (counted := COUNTED.search(words)):
        for name, test in {
            "odd": lambda n, k: ("%", entry(n, k), number(2)), "even": lambda n, k: ("-", number(1), ("%", entry(n, k), number(2))),
            "nonzero": lambda n, k: ("compare", "<>", entry(n, k), number(0)), "zero": lambda n, k: ("compare", "=", entry(n, k), number(0)),
            "one": lambda n, k: ("compare", "=", entry(n, k), number(1))}.items():
            if name == {"0": "zero", "1": "one"}.get(counted[1], counted[1]):
                yield from (over_row(source, plus(N, by + start), test) for by in shifts())
        return
    if where & {"row", "rows"} and not is_sum:
        for which in numbers or [row]:
            for by in shifts():
                yield entry(number(which), plus(N, by))
    if re.search(r"central|middle", words):
        for by in shifts():
            for step in shifts(2):
                yield entry(plus(times(2, N), by), plus(N, step))
        for by in shifts():
            for step in shifts(2):
                yield entry(plus(N, by), plus(half(N), step))
                yield entry(plus(N, by), plus(half(plus(N, 1)), step))
        for by in shifts(1):
            yield entry(plus(N, by), plus(N, by))
    if ABOUT_TERMS.search(words) and not source.is_array():
        for by in shifts():
            for end in row_ends(source, plus(N, by)):
                yield entry(plus(N, by), end)
            for which in numbers[:3]:
                yield entry(plus(N, by), plus(row_ends(source, plus(N, by))[0], which))
                yield entry(plus(N, by), plus(row_ends(source, plus(N, by))[1], -which))


def with_entries(tree, source, by_row, by_column, name):
    """The tree with the entries of the source in place of T(n,k)"""
    if tree[0] == "call" and tree[1] == name and len(tree[2]) == 2:
        n, k = (with_entries(part, source, by_row, by_column, name) for part in tree[2])
        return "entry", source, plus(n, by_row), plus(k, by_column)
    return with_parts(tree, lambda part: with_entries(part, source, by_row, by_column, name))


def has_entry(tree):
    return tree[0] == "entry" or any(map(has_entry, parts_of(tree)))


def entry_trees(line, source):
    """The formula of a line, with the usual ways to count n and k"""
    if re.search(r"self-convolution of row n", line, re.IGNORECASE):
        if not source.is_array():
            for by in shifts(1):
                last = joined(*row_ends(source, plus(N, by)))
                yield over_row(source, plus(N, by), lambda n, k: ("*", ("entry", source, n, k), ("entry", source, n, minus(last, k))))
        return
    for formula in as_formulas(line):
        try:
            trees = oeis_closed_forms.sides(formula)
        except (Unreadable, RecursionError):
            continue
        name = "T" if re.search(r"\bT\b", OTHER.sub("", formula)) else source.name
        for tree in trees:
            for by_row in shifts(1):
                for by_column in shifts(1):
                    changed = with_entries(tree, source, by_row, by_column, name)
                    if has_entry(changed):
                        yield from (moved(changed, by) for by in shifts(1))


# ---- comparing them with the terms ----

def is_missing(suggestions):
    """Is there only the name of a sequence that isn't native?"""
    return len(suggestions) == 1 and OTHER.fullmatch(suggestions[0]) is not None


class Parts:
    """others: {A-number: (offset, layout)}. terms_of(id): the published terms of a sequence, or None"""

    def __init__(self, others, terms_of):
        self.others, self.terms_of, self.sources = others, terms_of, {}

    def sources_of(self, id):
        if id not in self.sources:
            offset, layout = self.others[id]
            terms = self.terms_of(id) or []
            self.sources[id] = []
            natives = {layout: None} if layout else {}
            if not layout or regular(layout):  # an array can be in the calculator as a triangle, and a triangle as an array
                natives |= {other: layout for other in USUAL if not layout.startswith(other)}
            for view, native in natives.items():
                try:
                    self.sources[id].append(Source(id, offset, view, terms, native))
                except (Unreadable, Unknown, RecursionError, OverflowError):
                    continue
        return self.sources[id]

    def suggestions(self, id, text, offset, terms):
        """The formulas for a sequence. If it needs one that isn't native, that is the only suggestion, so that fit_formula
        gives this as the reason."""
        facts, _, _ = split_lines(text, comments=True)
        found, missing = [], []
        for line in facts:
            names = [int(name[1:]) for name in dict.fromkeys(OTHER.findall(line)) if int(name[1:]) != id][:MOST_SOURCES]
            words = PART.search(line.lower())
            if not names or not (words or T_ENTRY.search(line)) or len(line) > 600:
                continue
            is_name = line is facts[0]
            for name in names:
                if name not in self.others:
                    missing += [f"A{name:06}"] * is_name
                    continue
                for source in self.sources_of(name):
                    for formula, compared in matches(line, source, offset, terms):
                        if compared >= CERTAIN:
                            return [formula]
                        found.append(formula)
                    if len(set(found)) >= MOST_SUGGESTIONS:
                        return list(dict.fromkeys(found))[:MOST_SUGGESTIONS]
        return list(dict.fromkeys(found)) or missing[:1]


def matches(line, source, offset, terms):
    """The formulas for a line that give the known terms, each with how many of these there are"""
    found = []
    for trees, enough in ((entry_trees(line, source), ENOUGH_FOR_FORMULA), (parts_in(line, source), ENOUGH)):
        for tree in trees:
            try:
                if (match := agreeing(tree, line, offset, terms, enough)) is not None:
                    found.append((Writer().text(match[0]), match[1]))
            except (Unreadable, RecursionError, OverflowError, TypeError, ValueError):
                continue
            if len(found) == 2 or found and found[-1][1] >= CERTAIN:
                return found[::-1] if found[-1][1] >= CERTAIN else found
    return found


def agreeing(tree, line, offset, terms, enough):
    """(the tree, how many terms were compared) if it gives the known terms, maybe with another sign, or a factor if the line has
    a word for that. Otherwise None"""
    pairs, wrong = [], 0
    factor = SCALED.search(line.lower())
    for i, term in enumerate(terms[:MOST_COMPARED]):
        try:
            value = value_of(tree, {"n": offset + i})
        except Unknown:
            continue
        pairs.append((offset + i, value, term))
        if abs(value) != abs(term) and not factor:
            if i >= MOST_WRONG:
                return None
            wrong = i + 1
    pairs = pairs[wrong:]
    if len(pairs) < min(enough, len(terms) - wrong) or not any(term for _, _, term in pairs):
        return None
    if all(value == term for _, value, term in pairs):
        return tree, len(pairs)
    if all(value == -term for _, value, term in pairs):
        return ("negative", tree), len(pairs)
    if all(abs(value) == term for _, value, term in pairs):
        return ("call", "abs", [tree]), len(pairs)
    for exponent in (N, plus(N, 1)):
        if all(value * (-1) ** (n + exponent[0].count("+")) == term for n, value, term in pairs):
            return signed(tree, exponent), len(pairs)
    if factor and (first := next(((value, term) for _, value, term in pairs if term), None)):
        ratio = Fraction(first[0]) / first[1]
        if ratio and all(value == ratio * term for _, value, term in pairs):
            tree = "/", tree, number(ratio.numerator)
            return (tree if ratio.denominator == 1 else ("*", tree, number(ratio.denominator))), len(pairs)
    return None
