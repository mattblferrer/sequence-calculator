"""Reads from OEIS entries how a triangle or array is made from others, and writes that as src/native/triangle_formulas.hpp
wants it. suggestions(id, text, others) gives the formulas for lines such as

  - "A007318 * A128179 as infinite lower triangular matrices", also with sums, powers and inverses. A product is a sum over
    entries, sum(m=k,n,binomial(n,m)*A128179(m,k)), and an inverse a recurrence, because X T = Y gives each T(n,k) from
    those above it, and T X = Y from those to the right of it,
  - "Mirror of the triangle A193891" and "Transpose of square array A277898",
  - "First differences of the rows of A276610" and "Partial sums of the columns of A144064",
  - "Unsigned version of A130561", and "A114537 without its first column".

A formula is only tried if the entry has a word for it, and the program fit_triangle checks it against all known terms.
others: {A-number: (offset, layout)} of the native sequences, from fit_triangle --layouts. The layout is "" for one that
isn't a triangle.
"""

import re

from oeis_formulas import split_lines
from oeis_triangles import layouts

MOST_SUGGESTIONS = 60  # for one sequence
MOST_OTHERS = 4        # in one sentence, for relations in words
LONGEST = 1200         # characters of a formula
MOST_LETTERS = "mji"   # for sums in sums


class Unreadable(Exception):
    pass


# ---- the other triangles ----

def moved(index, by):
    """n+1 for n and 1"""
    return f"{index}{by:+d}" if by else index


def columns(layout):
    """(first row, first column, last column) of "rows 0 0 n", as text. Nothing for an array"""
    words = layout.split()
    return (int(words[1]), words[2], words[3]) if words and words[0] == "rows" else None


def regular(layout):
    """("rows", "up" or "down", first row, first column) if its first row has one entry, and each other row one more than the
    one before. This includes antidiagonals, but is nothing for others"""
    words = layout.split()
    if not words:
        return None
    if words[0] != "rows":
        return words[0], int(words[1]), int(words[2])
    last = re.fullmatch(r"n([+-]\d+)?", words[3])
    if not last or not re.fullmatch(r"-?\d+", words[2]):
        return None
    first = int(words[2]) - int(last[1] or 0)  # the row with one entry
    return ("rows", first, int(words[2])) if first - int(words[1]) in (0, 1) else None  # there can be an empty one before


class Matrix:
    """An infinite lower triangular matrix. entry(n, k, letters) is the text for one entry on or below the diagonal, where
    the indices count from "base", and letters are free for sums. A diagonal one has "value" for each index."""

    def __init__(self, entry, value=None):
        self.entry, self.value = entry, value


def factor(text):
    """In brackets if it has a sum outside of them"""
    depth = 0
    for i, c in enumerate(text):
        depth += (c == "(") - (c == ")")
        if depth == 0 and c in "+-" and (i > 0 or c == "-"):
            return f"({text})"
    return text


def times(*texts):
    return "*".join(factor(text) for text in texts if text != "1") or "1"


class Matrices:
    """Reads products such as A007318^2 * (A128179 - A000012)"""

    def __init__(self, others, base):
        self.others, self.base = others, base

    def known(self, id):
        base = self.base
        if id == 7318:
            return Matrix(lambda n, k, _: f"binomial({moved(n, -base)},{moved(k, -base)})")
        if id == 12:
            return Matrix(lambda n, k, _: "1")
        if id == 23531:
            return diagonal(lambda n: "1")
        if id not in self.others:
            raise Unreadable(f"A{id:06} isn't native")
        name, (offset, layout) = f"A{id:06}", self.others[id]
        if not layout:  # a sequence as a diagonal
            return diagonal(lambda n: f"{name}({moved(n, offset - base)})")
        if not (found := regular(layout)):
            raise Unreadable("not a triangle")
        way, row, column = found[0], found[1] - base, found[2] - base
        if way == "rows":
            return Matrix(lambda n, k, _: f"{name}({moved(n, row)},{moved(k, column)})")
        if way == "up":
            return Matrix(lambda n, k, _: f"{name}({moved(f"{n}-{k}", row + base)},{moved(k, column)})")
        return Matrix(lambda n, k, _: f"{name}({moved(k, row)},{moved(f"{n}-{k}", column + base)})")


def diagonal(value):
    return Matrix(lambda n, k, _: f"if({n}={k},{value(n)},0)", value)


def product(x, y):
    if x.value and y.value:
        return diagonal(lambda n: times(x.value(n), y.value(n)))
    if x.value:
        return Matrix(lambda n, k, letters: times(x.value(n), y.entry(n, k, letters)))
    if y.value:
        return Matrix(lambda n, k, letters: times(x.entry(n, k, letters), y.value(k)))

    def entry(n, k, letters):
        if not letters:
            raise Unreadable("sums four deep")
        m, rest = letters[0], letters[1:]
        return f"sum({m}={k},{n},{times(x.entry(n, m, rest), y.entry(m, k, rest))})"
    return Matrix(entry)


def total(x, y, sign):
    if x.value and y.value:
        return diagonal(lambda n: f"{x.value(n)}{sign}{factor(y.value(n))}")
    return Matrix(lambda n, k, letters: f"{x.entry(n, k, letters)}{sign}{factor(y.entry(n, k, letters))}")


def multiple(x, number):
    if x.value:
        return diagonal(lambda n: times(str(number), x.value(n)))
    return Matrix(lambda n, k, letters: times(str(number), x.entry(n, k, letters)))


def power(x, exponent):
    result = x
    for _ in range(exponent - 1):
        result = product(result, x)
    return result


def inverse(x, base, id=None):
    """Those that have a formula of their own"""
    if x.value:
        return diagonal(lambda n: f"1/{factor(x.value(n))}")
    if id == 7318:
        return Matrix(lambda n, k, _: f"(-1)^({n}-{factor(k)})*binomial({moved(n, -base)},{moved(k, -base)})")
    if id == 12:
        return Matrix(lambda n, k, _: f"(({n}={k})-({n}={k}+1))")
    return None


def solved_left(x, y):
    """T for X T = Y"""
    rest = f"sum(m=k,n-1,{times(x.entry('n', 'm', MOST_LETTERS[1:]), 'T(m,k)')})"
    return f"({y.entry('n', 'k', MOST_LETTERS)}-{rest})/{factor(x.entry('n', 'n', MOST_LETTERS))}"


def solved_right(x, y):
    """T for T X = Y"""
    rest = f"sum(m=k+1,n,{times('T(n,m)', x.entry('m', 'k', MOST_LETTERS[1:]))})"
    return f"({y.entry('n', 'k', MOST_LETTERS)}-{rest})/{factor(x.entry('k', 'k', MOST_LETTERS))}"


# ---- matrix products in the text ----

TOKEN = re.compile(r"\s*(A\d{6}|\d+|\^|[-+*().]|I\b|[Ii]dentity(?: matrix)?|[Ii]nverse of|[Tt]riangle|[Mm]atrix)")
NOTE = re.compile(r"\s*\((un)?signed\)|, ?(un)?signed\b")
DIAGONAL_MARK = re.compile(r"(?:\^\(n ?- ?k\))?\s*\*\s*0\^\(n ?- ?k\)")
AFTER = re.compile(r"\s*(?:$|[.,;:=\[]|(?:as|where|when|which|is|with|for|by|in|considered|are|and|read|infinite|\(|the|provided|then|of|or|has|gives|yields)(?!\w))")


class ProductReader:
    """Reads one expression, as ("sum", a, b, sign), ("product", factors), ("power", a, exponent), ("matrix", id), ..."""

    def __init__(self, text):
        self.text, self.at, self.size = text, 0, 0  # size: how many operators and matrices

    def peek(self):
        match = TOKEN.match(self.text, self.at)
        return match[1] if match else ""

    def take(self):
        match = TOKEN.match(self.text, self.at)
        if not match:
            raise Unreadable("the text ends too early")
        self.at = match.end()
        return match[1]

    def expression(self):
        tree = self.factors()
        while self.peek() in ("+", "-") and self.peek():
            before = self.at
            sign = self.take()
            try:
                tree = "sum", tree, self.factors(), sign
            except Unreadable:
                self.at = before
                break
            self.size += 1
        return tree

    def factors(self):
        found = [self.powers()]
        while self.peek() == "*":
            if mark := DIAGONAL_MARK.match(self.text, self.at):
                self.at = mark.end()
                found[-1] = "diagonal", found[-1]
                continue
            self.take()
            found.append(self.powers())
            self.size += 1
        return found[0] if len(found) == 1 else ("product", found)

    def powers(self):
        tree = self.single()
        while self.peek() == "^":
            match = re.compile(r"\s*\^\s*(?:\((-?\d+)\)|(-?\d+))").match(self.text, self.at)
            if not match or abs(int(match[1] or match[2])) not in (1, 2, 3, 4):
                raise Unreadable("a power")
            self.at = match.end()
            tree = "power", tree, int(match[1] or match[2])
            self.size += 1
        return tree

    def single(self):
        word = self.take()
        if word == "(":
            tree = self.expression()
            if self.take() != ")":
                raise Unreadable("a bracket is missing")
        elif word[0] == "A":
            tree = "matrix", int(word[1:])
            if note := NOTE.match(self.text, self.at):
                self.at = note.end()
                tree = ("unsigned" if note[1] or note[2] else "signed"), tree
                self.size += 1
        elif word.isdigit():
            tree = "number", int(word)
        elif word in ("I", "Identity", "identity", "Identity matrix", "identity matrix"):
            tree = "matrix", 23531
        elif word.lower() == "inverse of":
            tree = "power", self.single(), -1
            self.size += 1
        elif word.lower() in ("triangle", "matrix"):
            tree = self.single()
        else:
            raise Unreadable(word)
        return tree


def products_in(line):
    """The trees of the matrix expressions in a line that have more than one matrix"""
    line = line.replace("**", "*").replace("[", "(").replace("]", ")").replace("{", "(").replace("}", ")")
    found, end = [], 0
    for match in re.finditer(r"(?<![\w^*])\(*(?:\d+ ?\* ?)?(?:[Ii]nverse of (?:triangle |matrix )?)?A\d{6}", line):
        if match.start() < end:
            continue
        for start in [match.start() + i for i in range(len(match[0])) if i == 0 or match[0][i - 1] == "("]:
            reader = ProductReader(line)
            reader.at = start
            try:
                tree = reader.expression()
            except (Unreadable, RecursionError):
                continue
            if reader.size and AFTER.match(line, reader.at):
                found.append(tree)
                end = reader.at
                break
    return found


def matrix_of(tree, matrices, sign="n-k"):
    """The Matrix of a tree. sign: what (signed) means"""
    kind = tree[0]
    if kind == "matrix":
        return matrices.known(tree[1])
    if kind in ("signed", "unsigned", "diagonal"):
        x = matrix_of(tree[1], matrices)
        if kind == "diagonal":
            if x.value is None:
                raise Unreadable("the diagonal of a triangle")
            return x
        if x.value:
            return diagonal(lambda n: f"abs({x.value(n)})" if kind == "unsigned" else f"(-1)^{moved_in_brackets(n)}*{factor(x.value(n))}")
        if kind == "unsigned":
            return Matrix(lambda n, k, letters: f"abs({x.entry(n, k, letters)})")
        return Matrix(lambda n, k, letters: f"(-1)^({sign.replace('n', n).replace('k', k)})*{factor(x.entry(n, k, letters))}")
    if kind == "number":  # in a sum, such as 3*A131821 - 2
        return Matrix(lambda n, k, _: str(tree[1]))
    if kind == "sum":
        parts = [matrix_of(part, matrices, sign) for part in tree[1:3]]
        return total(*parts, tree[3])
    if kind == "power":
        if tree[2] > 0:
            return power(matrix_of(tree[1], matrices, sign), tree[2])
        found = inverse(matrix_of(tree[1], matrices, sign), matrices.base, tree[1][1] if tree[1][0] == "matrix" else None)
        if found is None:
            raise Unreadable("an inverse inside of a product")
        return power(found, -tree[2])
    if kind == "product":
        number, result = 1, None
        for part in tree[1]:
            if part[0] == "number":
                number *= part[1]
                continue
            x = matrix_of(part, matrices, sign)
            result = product(result, x) if result else x
        if result is None:
            raise Unreadable("only numbers")
        return result if number == 1 else multiple(result, number)
    raise Unreadable(kind)


def moved_in_brackets(index):
    return index if len(index) == 1 else f"({index})"


def is_inverse(tree):
    return tree[0] == "power" and tree[2] < 0


def formula_of(tree, matrices, sign="n-k"):
    """The formula for T(n,k), which may need other entries"""
    try:
        return matrix_of(tree, matrices, sign).entry("n", "k", MOST_LETTERS)
    except Unreadable:
        factors = tree[1] if tree[0] == "product" else [tree]
        for which, solve in ((0, solved_left), (-1, solved_right)):
            if not is_inverse(factors[which]):
                continue
            x = power(matrix_of(factors[which][1], matrices, sign), -factors[which][2])
            rest = factors[1:] if which == 0 else factors[:-1]
            y = matrix_of(("product", rest), matrices, sign) if rest else diagonal(lambda n: "1")
            return solve(x, y)
        raise


# in words: "matrix inverse of A142458", also if it has no layout here
OF = r"(?:\s+(?:of|to|for|the|this|number|lower|triangular|infinite|matrix|triangle|array|table|square|Riordan|partition|in|given by|\([^()]*\),?))*\s+"
POWERS = [(re.compile(rf"\b(?:[Mm]atrix )?[Ii]nverse(?:s| matrix)?{OF}(A\d{{6}})"), -1),
          (re.compile(rf"\b(?:[Mm]atrix )?[Ss]quared?{OF}(A\d{{6}})"), 2), (re.compile(rf"\b(?:[Mm]atrix )?[Cc]ubed?{OF}(A\d{{6}})"), 3),
          (re.compile(rf"\b(?:4th|[Ff]ourth) (?:matrix )?power{OF}(A\d{{6}})"), 4),
          (re.compile(r"(A\d{6}) squared\b"), 2), (re.compile(r"(A\d{6}) cubed\b"), 3)]


# transforms of each column, or sometimes of each row
TRANSFORMS = [(re.compile(r"\binverse m(?:o|ö|oe)bius trans", re.IGNORECASE), ("matrix", 51731)),
              (re.compile(r"(?<!inverse )\bm(?:o|ö|oe)bius trans", re.IGNORECASE), ("matrix", 54525)),
              (re.compile(r"\binverse binomial trans", re.IGNORECASE), ("power", ("matrix", 7318), -1)),
              (re.compile(r"(?<!inverse )\bbinomial trans", re.IGNORECASE), ("matrix", 7318))]
INVERSE = re.compile(r"\binverse(?! (?:m(?:o|ö|oe)bius|binomial) trans)|\^\(?-1\b", re.IGNORECASE)


def matrix_trees(line, triangles=()):
    """The matrix expressions that a line may be about. triangles: the A-numbers of those that it mentions"""
    trees = products_in(line)
    for id in triangles:
        x = "matrix", id
        if INVERSE.search(line):
            trees += [("power", x, -1), ("power", ("signed", x), -1)]
        for pattern, transform in TRANSFORMS:
            if pattern.search(line) and transform != x:
                trees += [("product", [transform, x]), ("product", [x, transform])]
    for pattern, exponent in POWERS:
        trees += [("power", ("matrix", int(match[1][1:])), exponent) for match in pattern.finditer(line)]
    return trees


# ---- relations in words ----

MIRROR = re.compile(r"mirror|revers|reflect|backward|right.to.left|read from (?:the )?right", re.IGNORECASE)
TRANSPOSE = re.compile(r"transpos|mirror|reflect|other (?:direction|antidiagonal)|(?:up|down)ward|ascending|descending|rising|falling", re.IGNORECASE)
DIFFERENCES = re.compile(r"differences?\b", re.IGNORECASE)
SUMS = re.compile(r"partial (?:row |column )?sums|partial (?:rows|columns)|cumulative|accumulat|running (?:sum|total)|sums? (?:of|over|along|from)", re.IGNORECASE)
SIGNS = re.compile(r"signed|signs?\b|absolute|\babs\b|alternat|negat", re.IGNORECASE)
SHIFTED = re.compile(r"without|remov|delet|omit|suppress|drop|shift|except|missing|extended|prepend|additional|initial|leading|first column|column 0|"
                     r"another version|same as|essentially|version|variant|augment|border", re.IGNORECASE)
PARTS = re.compile(r"\b(even|odd|every other|every second|alternate|bisection)", re.IGNORECASE)
FACTORS = re.compile(r"divid|multipl|\bhalf\b|halved|twice|double|times|reduced|scaled|factorial", re.IGNORECASE)


def mirrored(name, layout):
    first, low, high = columns(layout)
    return f"{layout}|{name}(n,{high}-k)" if low == "0" else f"{layout}|{name}(n,{factor(low)}+{factor(high)}-k)"


def transposed(name, layout):
    """Of an array, for both directions"""
    way, row, column = layout.split()[:3]
    return [f"{other} {column} {row}|{name}(k,n)" for other in ("down", "up")] + [f"{'up' if way == 'down' else 'down'} {row} {column}|{name}(n,k)"]


def related(line, id, layout, is_array=False):
    """The formulas for one other triangle that a line mentions, by the words in it"""
    name, own, found = f"A{id:06}", " ".join(layout.split()[:4 if layout.startswith("rows") else 3]), []
    ranges = columns(own)
    at = f"{name}(n,k)"
    if ranges and (MIRROR.search(line) or TRANSPOSE.search(line)):  # an array is often in the table as a triangle
        found.append(mirrored(name, own))
        if is_array and (shape := regular(own)):  # the other one can be the same array, in the table as a triangle
            found += [f"{way} 0 0|{name}({moved('n+k', shape[1])},{moved('k', shape[2])})" for way in ("down", "up")]
    if not ranges and (TRANSPOSE.search(line) or MIRROR.search(line)):
        found += transposed(name, own)
    if DIFFERENCES.search(line):
        for formula in (f"{name}(n,k+1)-{at}", f"{name}(n+1,k)-{at}", f"{at}-{name}(n,k+1)", f"{at}-{name}(n+1,k)",
                        f"{at}-{name}(n,k-1)", f"{at}-{name}(n-1,k)", f"abs({name}(n,k+1)-{at})", f"abs({name}(n+1,k)-{at})"):
            found += [formula, f"{own}|{formula}"]
    if SUMS.search(line):
        first_row, low, high = ranges or (own.split()[1], own.split()[2], None)
        found += [f"{own}|sum(j={low},k,{name}(n,j))", f"{own}|sum(j={first_row},n,{name}(j,k))", f"sum(j={low},k,{name}(n,j))"]
        if ranges:
            found += [f"{own}|sum(j=k,{high},{name}(n,j))", f"sum(j=k,{high},{name}(n,j))",
                      f"{own}|sum(j={low},{high}+{factor(low)}-k,{name}(n,j))"]
    if SIGNS.search(line):
        found += [f"{own}|{formula}" for formula in (f"abs({at})", f"(-1)^(n-k)*{at}", f"(-1)^k*{at}", f"(-1)^n*{at}", f"-{at}",
                                                     f"(-1)^floor((n-k)/2)*{at}", f"(-1)^floor(k/2)*{at}", f"(-1)^floor((k+1)/2)*{at}")]
        if ranges and MIRROR.search(line):
            text = mirrored(name, own).split("|")[1]
            found += [f"{own}|{formula}" for formula in (f"abs({text})", f"(-1)^(n-k)*{text}", f"(-1)^k*{text}")]
    if SHIFTED.search(line):
        found += [at, f"{name}(n+1,k)", f"{name}(n,k+1)", f"{name}(n+1,k+1)", f"{name}(n-1,k)", f"{name}(n-1,k-1)", f"{name}(n,k-1)"]
        found += [f"|{name}{shift}|k=0?1|n=k?1|k=0?0|n=k?0" for shift in ("(n-1,k-1)", "(n-1,k)", "(n,k)")]
    if PARTS.search(line):
        found += [f"{name}(2*n,k)", f"{name}(2*n+1,k)", f"{name}(n,2*k)", f"{name}(n,2*k+1)", f"{name}(2*n,2*k)", f"{name}(2*n-1,k)",
                  f"{name}(n,2*k-1)", f"{name}(2*n+1,2*k+1)"]
    if FACTORS.search(line):
        found += [f"{own}|{formula}" for formula in (f"2*{at}", f"{at}/2", f"n*{at}", f"k*{at}", f"{at}/n", f"{at}/k", f"(k+1)*{at}",
                                                     f"(n+1)*{at}", f"n!*{at}", f"k!*{at}", f"{at}/k!", f"{at}/n!", f"{at}/(k+1)")]
    return found


SENTENCE = re.compile(r"(?<=[a-z)\d][.;]) (?=[A-Z(])")
# what stays true if the two triangles change places
SYMMETRIC = re.compile(rf"{MIRROR.pattern}|{TRANSPOSE.pattern}|inverse|signed|absolute", re.IGNORECASE)


def sentences(text):
    """Those of the names, comments, formulas and cross-references that state a fact about other sequences"""
    facts, doubts, _ = split_lines(text, comments=True)
    lines = facts + [line[11:] for line in text.splitlines() if line.startswith("%Y") and line[11:] not in doubts]
    return [sentence for line in lines for sentence in SENTENCE.split(line) if re.search(r"A\d{6}", sentence)]


def mentions(entries):
    """{A-number: [(another one, its sentence)]} for sentences that also say something about this one"""
    found = {}
    for id, text in entries:
        for sentence in sentences(text):
            if not SYMMETRIC.search(sentence):
                continue
            for other in {int(number) for number in re.findall(r"A(\d{6})", sentence)} - {id}:
                found.setdefault(other, []).append((id, sentence))
    return found


ALIAS = re.compile(r"(?<![\w(])(?=([A-Za-z]\w?)(?:\([^()]{1,12}\))? *(?:=|:=|is|are|denotes?|the)(?: [^.;=]{0,60}?)?[ (](A\d{6})(?![\d(]))")  # they can overlap


def aliases(text, others):
    """{"E2": ("A201637", 2)} for "where E2 are the Eulerian numbers A201637", with the number of arguments"""
    found = {}
    for sentence in sentences(text):
        for name, id in ALIAS.findall(sentence):
            if int(id[1:]) in others and name not in ("n", "k", "a", "T", "A"):
                found.setdefault(name, (id, 2 if others[int(id[1:])][1] else 1))
    return found


def suggestions(id, text, others, mentioned=()):
    """(layouts, formulas) for an entry. mentioned: what other entries say about this one, see mentions()"""
    ways = layouts(text)
    is_array = bool(ways) and not ways[0].startswith("rows")
    base = 1 if ways and ways[0].startswith("rows 1 1") else 0
    matrices, found = Matrices(others, base), []

    def add_trees(trees):
        for tree in trees:
            for sign in ("n-k", "k", "n") if "'signed'" in repr(tree) else ("n-k",):
                try:
                    found.append(f"rows {base} {base} n|{formula_of(tree, matrices, sign)}")
                except (Unreadable, RecursionError):
                    pass

    for sentence in sentences(text):
        numbers = [int(number) for number in dict.fromkeys(re.findall(r"A(\d{6})", sentence))]
        triangles = [number for number in numbers if number != id and others.get(number, (0, ""))[1]]
        add_trees(matrix_trees(sentence, [number for number in triangles[:MOST_OTHERS] if regular(others[number][1])]))
        for number in triangles[:MOST_OTHERS]:
            found += related(sentence, number, others[number][1], is_array)
    for number, sentence in mentioned:
        if others.get(number, (0, ""))[1] and len(re.findall(r"A\d{6}", sentence)) <= MOST_OTHERS:
            words = " ".join(match[0] for match in SYMMETRIC.finditer(sentence))
            found += related(words, number, others[number][1], is_array)
            if "inverse" in words.lower():
                add_trees([("power", ("matrix", number), -1)])
    fine = [formula for formula in dict.fromkeys(found) if len(formula) <= LONGEST]
    return ways, fine[:MOST_SUGGESTIONS]
