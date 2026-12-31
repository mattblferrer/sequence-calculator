"""Reads generating functions from OEIS entries, and writes them as src/native/generating_functions.hpp wants them.

suggestions(text, terms, offset) gives those that an entry states as a fact, such as "1 1 0 exp(x)*tan(x)" for the name
"Expansion of e.g.f. exp(x)*tan(x)." The program fit_series then checks which of them gives the terms.

formula_trees.py reads a formula, and series_writer.py writes it for the calculator, which has its own strict reader.
Here are the words around the formulas. What none of them knows is left out.
"""

import re
from fractions import Fraction
from itertools import chain
from math import factorial

from formula_trees import (END, LONG, Unreadable, names_in, normal, polynomial, read, read_whole, tree_of,
                           with_parts)
from lattices import theta_series
from oeis_formulas import split_lines
from series_writer import PRODUCT, Writer, bracketed, exponential, product_of

MOST_SUGGESTIONS = 16  # for one sequence

# ---- where a generating function starts ----

SIGNED = re.compile(r"\s*(-|\[|\() *_[A-Z][^_]*_.*$")
# The start of a line: what kind of generating function, or what it says about A(x)
GF = r"(?P<kind>(?:l\. *|e\. *|o\. *)?g\. ?f\b\.?|(?:exponential |ordinary )?generating function)"
START = [
    re.compile(r"(?:(?:Taylor |Maclaurin |power )?(?:series )?Expansion of |"
               r"Coefficients (?:in|of) (?:the )?(?:power series |q-)?(?:expansion of )?)(?:the )?"
               rf"(?:{GF}(?: of)?(?:,? *[A-Z]\([a-z]\) *(?:satisfying|satisfies|=))?)?:?\s*=?\s*", re.IGNORECASE),
    re.compile(rf"(?:The )?{GF}(?:,? *[A-Z]\([a-z]\)|: *[A-Z]\([a-z]\)(?=:? *satisf))?(?: = Sum_\{{n>=\d\}} *a\(n\) *\*? *x\^n(?: */ *n!?)?)?,? *"
               r":?(?: (?=satisf))?(?:satisfies|satisfying|is|defined by)?(?: the\b)?(?: polynomial)?(?: functional)?"
               r"(?: equation)?:? *=? *(?:\(\w+\) *)?",
               re.IGNORECASE),
    re.compile(r"(?:\(\w+(?:\.\w)?\) *|_ *|\. *)?(?=[A-Z]\([a-z]\) *=)(?P<kind>)"),
    re.compile(r"a\(n\) *= *(?P<kind>(?:n! *\*? *)?)\[[a-z]\^n\] *"),
    re.compile(r"(?=-?(?:arc)?(?:sin|cos|tan|sec|csc|cot|sinh|cosh|tanh|sech|csch|coth|exp|log)\()(?P<kind>)",
               re.IGNORECASE),
]
# Series that entries only name by their number: the coefficients of G = 1 + x*G^m
FUSS_CATALAN = {"A000108": 2, "A001764": 3, "A002293": 4, "A002294": 5, "A002295": 6, "A002296": 7, "A007556": 8}
NAMED = re.compile(r"\b([A-Za-z]\w{0,4})(?:\([a-z]?\))? *(?:is|=|denotes|be)? *(?:the )?"
                   r"(?:(?:([eE])|[oO])\. ?)?g\. ?f\.?,? *(?:of|for)? *(?:sequence )?\(?(A\d{6})\b")
SAME_AS = re.compile(r"\b([A-Za-z]\w{0,4})(?:\([a-z]\))? *= *(A\d{6})\b(?![(\w])")  # T27d = A058604
OLD_PRODUCT = re.compile(r"\bProduct *\(?_?\{?(?=\()(.*?)\)?[;,] *([a-z]) *= *(\d+) *\.\. *(?:infinity|oo|inf)\b\)?",
                         re.IGNORECASE)
# The coefficients of x^n in f(x)^n are those of x*R'(x)/R(x), where R is the reversion of x/f(x) (Lagrange)
# Numerators of coefficients in the expansion of f(x)
PART = re.compile(r"(?:a\(n\) *(?:=|is) *)?(?:the )?(numerator|denominator)s?,? *(?:of|in|\()(?: the)?"
                  r"(?: (?:reduced|nonzero))?"
                  r"(?: (?:rational )?(?:coefficients?|terms|numbers)(?: (?:of|in|with))?)?(?: the)?"
                  r"(?: (?:odd|even) powers of x (?:of|in))?(?: the)? *(?!of [a-z]\^)", re.IGNORECASE)
EXPANSION = r"(?:(?:the )?(?:Taylor |Maclaurin |power )?(?:series )?(?:expansion )?(?:of |in )?(?:the )?)?"
COEFFICIENT = re.compile(
    r"(?:a\(n\) *(?:=|is|equals) *)?(?:the )?(?P<factor>(?:[-\d(n][^\[=]*?\*? *)?)(?:the )?(?:times (?:the )?)?"
    r"(?:\[(?P<x>[a-z])(?:\^(?P<at>\([^()]*\)|[^]/]*?))?(?P<divided>/[^]]*!)?\](?: of| in)?|"
    r"(?P<constant>constant term) (?:in|of)) *" + EXPANSION + r"(?:g\. ?f\.:? )?", re.IGNORECASE)
COEFFICIENT_OF = re.compile(r"\bcoefficients? of (?:\[([a-z]\^(?:\([^()]*\)|\w+))\]|"
                            r"([a-z]\^(?:\([^()]*\)|\w+)(?:/(?:\([^()]*\)|\w+)!)?)) (?:in|of)", re.IGNORECASE)
WORDS = {"the", "is", "of", "and", "where", "with", "be", "e", "o", "that", "from", "by", "are"}
WHERE = re.compile(r"\b(?:where|with|and|such that|if|when)\b *", re.IGNORECASE)
DEFINITION = re.compile(r"\b([A-Za-z])(?:\(([a-z])\))? *:?= *")
VARIABLE = re.compile(r"\bin powers? of ([a-z])\b")
MODULAR_FORMS = re.compile(r"\bE_\d|Eisenstein|\bj\b.*(?:modular|invariant|A000521)|Delta\b.*(?:Ramanujan|A000594)")
THETA = re.compile(r"\btheta_([234])\((?:(\d*)z|[qxz](?:\^(\d+))?)\)")  # of 3z, or of q^3
TOO_MUCH = 400  # characters of a formula


def variable_of(line):
    if match := VARIABLE.search(line):
        return match[1]
    letters = set(re.findall(r"(?<![A-Za-z_])([xqzty])(?![A-Za-z_])", line))
    if (match := re.search(r"\b[A-Z]\(([a-z])\)", line)) and (match[1] in letters or not letters):  # not the j of F(j)
        return match[1]
    return next((letter for letter in "xqzty" if letter in letters), "x")


# where p(j) is the j-th prime, where q(k) is the number of partitions of k into distinct parts (A000009)
OF_NUMBER = re.compile(r"(?:\b([A-Za-z]{1,6})\([a-z.]?\)|(?:\bwhere|\band|,) ([A-Za-z]{1,6})) *(?:=|\bis\b|denotes)"
                       r"(?=(?P<what>[^:;]*))")
NUMBERED = re.compile(r"\(?\b(A\d{6})\b(?:\([a-z]\))?\)?")
IN_NUMBER_WORDS = [(re.compile(words), f"A{id:06}") for words, id in [
    (r"^ *(?:the )?\w-th prime(?! power)", 40), (r"^ *(?:the )?partition function(?! into)", 41),
    (r"^ *(?:the )?number of partitions of \w(?: *$|[.,)])", 41), (r"^ *(?:the )?(?:M(?:oe|ö)bius|Moebius) function", 8683),
    (r"^ *(?:the )?Euler totient", 10)]]


def functions_of_numbers(line):
    """{name: A-number} for the functions of a whole number that a line explains, in words or by their number"""
    found = {}
    where = re.search(r"\b(?:where|here)\b", line, re.IGNORECASE)
    for match in OF_NUMBER.finditer(line, where.start() if where else 0):
        name = match[1] or match[2]
        words = re.split(r"\band +(?:[a-zA-Z]+(?:\([a-z.]?\))? *(?:=|is\b)|\[)|, *[a-zA-Z]+(?:\([a-z.]?\))? *(?:=|is\b)",
                         match["what"])[0]
        words = re.split(r",? - _", words)[0]
        numbers = set(NUMBERED.findall(words))
        known = next((id for pattern, id in IN_NUMBER_WORDS if pattern.match(words)), None)
        if len(numbers) == 1 and not re.search(r"g\. ?f\.", words, re.IGNORECASE) and name not in WORDS | {"a"}:
            found[name] = numbers.pop()
        elif known and not numbers:
            found[name] = known
    return found


F_WITH_INDEX = re.compile(r"\bf(?:_([a-z])|\(([a-z])\))(?:\([xq]\))? *(?:=|:=|is) *Product_\{([a-z]) *(?:>= *1|> *0)\} *"
                          r"\(1 *- *([xq])\^\(?(?:\3 *\*? *(?:\1|\2)|(?:\1|\2) *\*? *\3)\)?\)")
Q_POCHHAMMER = re.compile(r"\(a; *q\)_(?:M|n|k|m) as Q\(a, *q, *\w\)")


def written_out(line):
    """The line with the products that some authors have short names for: f_9(x) = Product_{m>=1} (1 - x^(9*m)), and
    Q(a,q,oo) for (a;q)_oo"""
    if match := F_WITH_INDEX.search(line):
        x, before = match[4], line[:match.start()]
        name = r"\bf_(\d+)(?:\([xq]\))?" if match[1] else r"\bf\((\d+)\)"
        return re.sub(name, lambda number: f"(Product_{{m>=1}} (1-{x}^({number[1]}*m)))", before)
    if Q_POCHHAMMER.search(line):
        return re.sub(r"\bQ\(([^(),]+(?:\([^()]*\))?), *([^(),]+), *([^(),]+)\)", r"(\1;\2)_{\3}", line)
    return line


def definitions_in(line, unknown):
    """{name: tree} for "where C(x) = 1 + x*C(x)^2 is the g.f. of ..." """
    found = {}
    for match in NAMED.finditer(line):
        if match[1] == unknown or match[1] in WORDS:
            continue
        if match[3] in FUSS_CATALAN and not match[2]:
            found[match[1]] = read(f"1+x*{match[1]}(x)^{FUSS_CATALAN[match[3]]}")[0]
        else:
            found[match[1]] = "series", int(match[3][1:]), "E" if match[2] else "O"
    for match in SAME_AS.finditer(line):
        if match[1] != unknown:
            found.setdefault(match[1], ("series", int(match[2][1:]), "O"))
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


EISENSTEIN_NAMES = re.compile(r"\bE(\d+)\b|\b([PQR])(?=\()")


def eisenstein_name(match):  # E6, and Ramanujan's P, Q and R
    return f"E_{match[1] or {'P': 2, 'Q': 4, 'R': 6}[match[2]]}"


def readings(line):
    """(kind, the formula and what follows) for everything in a line that could be a generating function"""
    line = SIGNED.sub("", line)
    if "Eisenstein" in line and (changed := EISENSTEIN_NAMES.sub(eisenstein_name, line)) != line:
        yield from readings(changed)
    if (changed := OLD_PRODUCT.sub(r"Product_{\2>=\3} (\1)", line)) != line:
        yield from readings(changed)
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


N = "name", "n"


def linear(tree):
    """(u, v) if a tree is n*u + v, where neither has an n in it, or None"""
    zero = "number", 0

    def scaled(part, other):
        return zero if part == zero else product_of(part, other)

    def combined(kind, left, right):
        if right == zero:
            return left
        return (kind, left, right) if left != zero else right if kind == "+" else ("negative", right)

    if tree == N:
        return ("number", 1), zero
    if "n" not in names_in(tree):
        return zero, tree
    kind = tree[0]
    if kind == "negative":
        found = linear(tree[1])
        return found and tuple(combined("-", zero, part) for part in found)
    if kind in ("+", "-"):
        left, right = linear(tree[1]), linear(tree[2])
        return left and right and tuple(combined(kind, *parts) for parts in zip(left, right))
    if kind == "*":
        for this, other in ((1, 2), (2, 1)):
            if "n" not in names_in(tree[other]):
                found = linear(tree[this])
                return found and tuple(scaled(part, tree[other]) for part in found)
    if kind == "/" and "n" not in names_in(tree[2]):
        found = linear(tree[1])
        return found and tuple(zero if part == zero else ("/", part, tree[2]) for part in found)
    return None


def as_power(tree):
    """(f, g) if a tree is f^n * g, where neither has an n in it, or None"""
    one = "number", 1
    if "n" not in names_in(tree):
        return one, tree
    kind = tree[0]
    if kind == "negative":
        found = as_power(tree[1])
        return found and (found[0], ("negative", found[1]))
    if kind in ("*", "/"):
        left, right = as_power(tree[1]), as_power(tree[2])
        if not left or not right:
            return None
        if kind == "*":
            return product_of(left[0], right[0]), product_of(left[1], right[1])
        return tuple(over if below == one else ("/", over, below) for over, below in zip(left, right))
    if kind == "^":
        if "n" not in names_in(tree[2]):
            found = as_power(tree[1])
            return found and tuple(one if part == one else ("^", part, tree[2]) for part in found)
        exponent = polynomial(tree[2], "n")
        if "n" in names_in(tree[1]) or not exponent or len(exponent) != 2:
            return None
        return tuple(one if c == 0 else tree[1] if c == 1 else ("^", tree[1], tree_of([c], "n"))
                     for c in reversed(exponent))
    if kind == "call" and tree[1] == "exp" and len(tree[2]) == 1:
        found = linear(tree[2][0])
        return found and tuple(one if part == ("number", 0) else ("call", "exp", [part]) for part in found)
    if kind == "product" and tree[1] != "n" and not any(
            isinstance(bound, tuple) and "n" in names_in(bound) for bound in tree[2:4]):
        found = as_power(tree[4])
        return found and tuple(one if part == one else (*tree[:4], part) for part in found)
    return None


def without_n(tree, writer):
    """The generating function of [x^n] f(x)^n g(x), as text, or None if a tree isn't of this kind. By Lagrange's
    formula, it is g(w) x w'/w, where w = x f(w), which is the reversion of x/f(x)."""
    parts = as_power(tree)
    if not parts or parts[0] == ("number", 1):
        return None
    f, g = (writer.text(part) for part in parts)
    w = f"reverse(x/{bracketed(f)})"
    if f == g:
        return f"derivative({w})"
    return f"x*derivative({w})/{w}" + ("" if g == "1" else f"*compose({g},{w})")


def coefficient(line):
    """For "a(n) = n! * [x^(2*n)] f(x)", where n can also be in f(x), as ["factorials step shift text"]"""
    line = SIGNED.sub("", line)
    match = COEFFICIENT.match(line)
    if not match:
        return []
    variable = match["x"] or variable_of(line)
    try:
        at = read_whole(match["at"])[0] if match["at"] else ("number", 0 if match["constant"] else 1)
        factor = read_whole(match["factor"].rstrip(" *"))[0] if match["factor"].strip(" *") else ("number", 1)
        tree, _ = read_whole(line[match.end():match.end() + TOO_MUCH])
        if match["divided"]:  # [x^n/n!]
            factor = product_of(factor, ("factorial", at))
        writer = Writer(variable, "ramanujan" in line.lower(), None, definitions_in(line, None), "1", "n",
                        numbers=functions_of_numbers(line))
        try:
            low, tree = writer.leading_power(tree, "n", 1)
        except Unreadable:
            low = [Fraction(0)]
        wanted = polynomial(("-", at, tree_of(low, "n")), "n")  # [x^m] x^low tree
        if wanted is None or len(wanted) != 2 or wanted[1] < 1 or any(c.denominator != 1 for c in wanted):
            return at_position(at, low, factor, tree, writer) if "n" in names_in(at) else []
        shift, step = map(int, wanted)
        factorials = 0
        if factor == ("factorial", at) and low == [0]:
            factorials, factor = 1, ("number", 1)
        exponent, text = writer.write(tree)
        if exponent.denominator != 1:
            return []
        simple = (step, shift) == (1, 0) and factor == ("number", 1) and without_n(tree, writer)
        if factor != ("number", 1):
            text = f"{bracketed(writer.text(factor), PRODUCT)}*{bracketed(text, PRODUCT)}"
        if exponent and (factorials or "N" in text):
            exponent, text = Fraction(0), Writer.flat((exponent, text))
        return ([f"{factorials} 1 0 {simple}"] if simple else []) + [
            f"{factorials} {step} {shift - int(exponent)} {text}"]
    except (Unreadable, RecursionError):
        return []


def at_position(at, low, factor, tree, writer):
    """[x^(n^2)] f(x) as at(N^2,f), and with (n^2)! before it as an exponential one"""
    if any(c.denominator != 1 for c in low):
        return []
    position = writer.text(at if low == [0] else ("-", at, tree_of(low, "n")))
    factorials = int(factor == ("factorial", at) and low == [0])
    text = writer.text(tree)
    if not factorials and factor != ("number", 1):
        text = f"{bracketed(writer.text(factor), PRODUCT)}*{bracketed(text, PRODUCT)}"
    return [f"{factorials} 1 0 at({position},{text})"]


CONDITION = re.compile(r"(?:\([\w.]+\) *)?(?:0 *= *)?(?=\[[a-z]\^n\])")
ONE_SIDE = re.compile(r"\s*(?:[\[(](?P<x>[a-z])\^n[\])] *)?")  # read() makes round brackets of the others
FROM_N = re.compile(r"\bn *(>=|>) *(\d)\b")


def condition(line, formula, terms, offset, factorials):
    """For "[x^n] A(x)^(n+1) = (n+1)^n for n >= 0", as [zero(...)]. A is found one coefficient after the other,
    after those that the condition isn't about."""
    match = CONDITION.match(formula)
    if not match or offset not in (0, 1):
        return []
    variable = ONE_SIDE.match(formula, match.end())["x"]
    unknown = re.search(rf"\b([A-Z])\({variable}\)", formula)
    if not unknown:
        return []
    sides, rest = [], formula[match.end():match.end() + TOO_MUCH]
    try:
        writer = Writer(variable, False, unknown[1], definitions_in(line, unknown[1]), "1", "n")
        while len(sides) < 2:
            side = ONE_SIDE.match(rest)
            tree, rest = read(rest[side.end():])
            if tree != ("number", 0):
                text = bracketed(writer.text(tree), PRODUCT)
                sides.append(text if side["x"] else f"{text}*x^N")
            if not re.match(r"\s*=", rest):
                break
            rest = rest.lstrip()[1:]
        if not sides or not END.match(rest):
            return []
    except (Unreadable, RecursionError):
        return []
    first = [Fraction(0)] * offset + [Fraction(term, factorial(n) if factorials else 1)
                                      for n, term in enumerate(terms[:4], offset)]
    counts = [1, 2]
    if known := FROM_N.search(rest):
        counts.insert(0, int(known[2]) + (known[1] == ">"))
    made = []
    for count in dict.fromkeys(count for count in counts if 0 < count <= len(first)):
        start = Writer().text(tree_of(first[:count], "x"))
        made.append(f"zero({'-'.join(sides)},{start})")
    return made


# ---- roots and lattices, in words ----

ORDINALS = {"square": 2, "cube": 3, "fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8, "ninth": 9,
            "tenth": 10, "twelfth": 12}
ORDINAL = r"(\d+(?=st|nd|rd|th)|" + "|".join(ORDINALS) + r")(?:st|nd|rd|th)?"
ROOTS = [
    re.compile(rf"(?:coefficients of |expansion of )?(?:the )?(?:power )?series whose {ORDINAL} power (?:is|equals)"
               r"(?: the)? (?P<of>.*)", re.IGNORECASE),
    re.compile(rf"(?:g\.f\.: |coefficients of |expansion of )?(?:the )?{ORDINAL} root of (?:the )?(?:series )?"
               r"(?P<of>.*)", re.IGNORECASE),
]
LATTICE = re.compile(r"(?:expansion of )?(?:the )?(?P<over>reciprocal of (?:the )?)?theta series of (?P<name>.*)",
                     re.IGNORECASE)
EXPLAINED = re.compile(r" *(?:\((?:see|cf\.?)|[(,]? *where |, a power series).*$", re.IGNORECASE)
ITS_NUMBER = re.compile(r"\((?:see |cf\. ?)?(A\d{6})\)")


def named_series(line):
    """The line with a formula in place of the words, as in "Expansion of (theta_3(q)^7+theta_4(q)^7)/2 in powers of q."
    for "Theta series of D_7 lattice". The name of a root says which series it is, or the sequence after "see" does."""
    line, order = SIGNED.sub("", line), 1
    for pattern in ROOTS:
        if match := pattern.match(line):
            word = match[1].lower()
            order, line = ORDINALS.get(word) or int(word), match["of"]
            break
    number, formula = ITS_NUMBER.search(line), None
    if match := LATTICE.match(line):
        formula = theta_series(match["name"])
        if formula and match["over"]:
            formula = f"1/{formula}"
    elif order > 1:
        formula = re.sub(r"^(?:the )?Eisenstein series ", "", EXPLAINED.sub("", line).rstrip(" ."))
    found = [formula] if formula else []
    if order > 1 and number:
        found.append(number[1])
    context = " E_4" if order > 1 else ""  # these are about modular forms
    for formula in found:
        variable = variable_of(formula) if not re.fullmatch(r"A\d{6}", formula) else "q"
        yield f"Expansion of ({formula})^(1/{order}) in powers of {variable}.{context}" if order > 1 else (
            f"Expansion of {formula} in powers of {variable}.")


# ---- sequences made from another one, in words ----

INVERSE_EULER = "sum(n=1,A008683(n)/n*log(compose({},x^n)))"
WITHOUT_START = "{0}-compose({0},0*x)"
# What the entry says, and the generating functions it can mean. {0} and {1} are those of the sequences. Whether they
# start with a(0) or a(1) isn't clear, so there are several.
TRANSFORMS = [
    (r"inverse euler transform", [INVERSE_EULER.format("{0}"), INVERSE_EULER.format("1+x*{0}"),
                                  INVERSE_EULER.format("1+" + WITHOUT_START)]),
    (r"euler transform", ["euler({0})", "euler(x*{0})", f"euler({WITHOUT_START})"]),
    (r"(?:series )?(?:reversion|reverse|revert)(?: transform)?", ["reverse({0})", "reverse(x*{0})"]),
    (r"logarithmic derivative", ["x*derivative({0})/{0}", "derivative(1+x*{0})*x/(1+x*{0})"]),
    (r"(?:convolution|multiplicative) inverse|reciprocal", ["1/{0}", "1/(1+x*{0})"]),
    (r"(?:self-convolution|convolution(?: square)?)(?: square)? of|(?:self-)?convolution square", ["{0}^2"]),
    (r"(?:self-)?convolution (?:cube|third power)|self-convolution cube", ["{0}^3"]),
    (r"(?:self-)?convolution (?:4th|fourth) power", ["{0}^4"]),
    (r"(?:self-)?convolution square[- ]root", ["{0}^(1/2)"]),
    (r"(?:self-)?convolution cube[- ]root", ["{0}^(1/3)"]),
    (r"binomial transform", ["compose({0},x/(1-x))/(1-x)"]),
    (r"inverse binomial transform", ["compose({0},x/(1+x))/(1+x)"]),
    (r"partial sums", ["{0}/(1-x)"]),
    (r"exponentiation", ["E exp({0})", f"E exp({WITHOUT_START})"]),
]
OF_SEQUENCE = (r"(?:,? (?:of|for|with))?(?: the)?(?: [eo]?\.? ?g\. ?f\.? (?:of|for))?(?P<words>[A-Za-z ,'-]*)"
               r"\(?(?P<id>A\d{6})\)?(?P<rest>.*)")
IN_WORDS = [(re.compile(rf"(?:a\(n\) is (?:the )?|the )?(?:{words}){OF_SEQUENCE}", re.IGNORECASE), texts)
            for words, texts in TRANSFORMS]
CONVOLUTION = re.compile(r"(?:the )?convolution (?:product )?of (?:[A-Za-z ,'-]*)\(?(A\d{6})\)? (?:and|with) "
                         r"(?:[A-Za-z ,'-]*)\(?(A\d{6})\)?(?P<rest>.*)", re.IGNORECASE)
REVERSION_OF = re.compile(r"(?:a\(n\) is (?:the )?|the )?(?:power )?(?:series )?"
                          r"(?:reversion|revert transform|inverse) of (?:the )?(?:function )?"
                          r"(?=[^A-Za-z]|[a-z]\b|[a-z]+\()",
                          re.IGNORECASE)
PERIODIC = re.compile(r"euler transform of (?:the )?period[ -](\d+)(?: sequence)?:? *"
                      r"\[([-\d, ]+),? *(?:\.\.\.)?\]", re.IGNORECASE)


def reversion(line):
    """Reversion of y - y^2, and Revert transform of 1 - x, which is the reversion of x (1 - x)"""
    line = SIGNED.sub("", line)
    match = REVERSION_OF.match(line)
    if not match:
        return []
    try:
        text = Writer(variable_of(line)).text(sides(line[match.end():])[0])
    except (Unreadable, RecursionError):
        return []
    return [(0, f"reverse({text})"), (0, f"reverse(x*{bracketed(text, PRODUCT)})")]


def ends(rest):  # and not "Euler transform of A000041 and A000009"
    return END.match(rest) and not re.match(r"\s*(?:and|or|with|by|to|from|then)\b", rest)


INVERSE_EULER_OF = re.compile(r"(?:the )?inverse euler transform of (?:the )?(?P<of>[^.]*)", re.IGNORECASE)
NAMED_SEQUENCES = {"primes": "A000040", "prime numbers": "A000040", "bell numbers": "A000110", "n!": "A000142"}
NAMED_FORMULAS = {"odd primes": "prime(n+1)"}


def inverse_euler_of(line):
    """For a formula such as n^n, or a name such as Bell numbers"""
    match = INVERSE_EULER_OF.match(line)
    if not match:
        return []
    words = re.split(r" = A\d{6}|[,(]? *A\d{6}", match["of"])[0].strip()
    if name := NAMED_SEQUENCES.get(words.lower()):
        return in_words(f"Inverse Euler transform of {name}")
    try:
        tree, _ = read_whole(NAMED_FORMULAS.get(words.lower(), words))
        if "n" not in names_in(tree):
            return []
        return [(0, INVERSE_EULER.format("1+" + Writer().text(("sum", "n", ("number", 1), None,
                                                               ("*", tree, ("^", ("name", "x"), N))))))]
    except (Unreadable, RecursionError):
        return []


def in_words(line):
    """The generating functions for "Euler transform of A000081", as [(factorials, text)]"""
    line = SIGNED.sub("", line)
    if found := inverse_euler_of(line):
        return found
    if match := PERIODIC.match(line):
        numbers = [int(number) for number in match[2].replace(" ", "").strip(",").split(",")]
        if len(numbers) == int(match[1]):
            terms = "".join(f"{number:+}*x^{i}" for i, number in enumerate(numbers, 1) if number).lstrip("+")
            return [(0, f"euler(({terms})/(1-x^{len(numbers)}))")]
    if (match := CONVOLUTION.match(line)) and ends(match["rest"]):
        return [(0, f"{match[1]}*{match[2]}")]
    for pattern, texts in IN_WORDS:
        if (match := pattern.match(line)) and ends(match["rest"]) and "inverse" not in match["words"]:
            name = match["id"]
            return [(1, text[2:].format(exponential(name))) if text.startswith("E ") else (0, text.format(name))
                    for text in texts]
    return []


def find_unknown(line, formula, trees, variable):
    """The name of the series that the formula is an equation for, or None if it isn't an equation"""
    names = re.search(r"\b([A-Z])'*\([a-z]\)", formula)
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
    modular = MODULAR_FORMS.search(line) is not None
    unknown = find_unknown(line, formula, trees, variable)
    definitions, numbers = definitions_in(line, unknown), functions_of_numbers(line)

    def writer_for(start, name=None):
        return Writer(variable, ramanujan, name, definitions, start, modular=modular, low=offset < 0, numbers=numbers)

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


def with_theta_functions(line):
    """The line, and other ways to write the theta functions in it: theta_3 alone is theta_3(q). theta_2(q) starts with
    q^(1/4), so sums with it often only have whole powers in q^4: theta_3(z)*theta_3(13z)+theta_2(z)*theta_2(13z), with
    q = exp(pi i z), is written with theta_3(q^4), theta_3(q^52) and so on. fit_series finds which coefficients to
    take."""
    yield line
    if not re.search(r"\btheta_[234]", line):
        return
    letter = "z" if re.search(r"theta_[234]\(\d*z", line) else "q"
    named = re.sub(r"Jacobi theta (constant|function) ", "", line)
    named = re.sub(r"\btheta_([234])\b(?! *\()", rf"theta_\1({letter})", named)
    if named != line:
        yield named
    rest = THETA.sub("", named)
    if "theta_2" in named and not re.search(r"theta_[234]", rest):
        formula = re.split(r",? in powers? of", named)[0]
        if not re.search(r"(?<![A-Za-z])[qxz](?![A-Za-z])", THETA.sub("", formula)):
            yield THETA.sub(lambda match: f"theta_{match[1]}(q^{4 * int(match[2] or match[3] or 1)})", formula)


def of_line(line, exponential_name, terms, offset):
    """The suggestions for one line, one after the other"""
    for other in named_series(line):
        yield from of_line(other, False, terms, offset)
    yield from coefficient(COEFFICIENT_OF.sub(lambda match: f"[{match[1] or match[2]}]", line))
    try:
        yield from remainders(line, terms, offset)
    except (Unreadable, RecursionError):
        pass
    for factorials, text in in_words(line) + reversion(line):
        yield f"{factorials} 1 0 {text}"
    for text in condition(line, line, terms, offset, exponential_name):  # with no "G.f." before it
        yield f"{int(exponential_name)} 1 0 {text}"
    for kind, formula in readings(line):
        factorials = 1 if kind.startswith(("e", "n!")) or not kind and (
            exponential_name or re.search(r"\d!", line)) else 0
        for text in condition(line, formula, terms, offset, factorials):
            yield f"{factorials} 1 0 {text}"
        for exponent, text in written(line, formula, terms, offset):
            try:
                yield suggestion(kind, exponent, text, factorials)
            except Unreadable:
                pass


OF_SOME_POWERS = re.compile(r"\.? *\((?:odd|even|nonzero|only)[^()]*(?:powers|terms|coefficients|only)[^()]*\)|"
                            r" power series\.?$")
LONG_PRODUCT = re.compile(r"\bProduct_(?=\{[^}]*\} *(?:[^\s(]|\([^()]*\)[^()]*[-+]))")


def long_products(line):
    """Product_{k=1..n} (n+1-k) + k*x can also be the product of all of (n+1-k) + k*x."""
    if (changed := LONG_PRODUCT.sub(LONG + "_", line)) != line:
        yield changed


REMAINDERS = re.compile(r"(?P<of>.*?),? *\(?\b(?:reduced )?mod(?:ulo)? (?P<by>\d+)\b", re.IGNORECASE)
SHIFT_REGISTER = re.compile(r"A binary m-sequence: expansion of reciprocal of (?P<of>[-+x^\d ]+)", re.IGNORECASE)


def remainders(line, terms, offset):
    """For "expansion of 1/(1+x+x^4) mod 2", and for the binary m-sequences, which start with many zeros"""
    if match := SHIFT_REGISTER.match(line):
        tree, _ = read_whole(match["of"].strip())
        degree = max(int(number) for number in re.findall(r"\^(\d+)", match["of"]))
        yield f"0 1 0 mod(x^{degree - 1}/({Writer().text(tree)}),2)"
    elif (match := REMAINDERS.match(line)) and re.match(r"(?:g\. ?f|expansion|coefficients)", line, re.IGNORECASE):
        for made in of_line(match["of"], False, terms, offset):
            factorials, step, shift, formula = made.split(" ", 3)
            if "N" not in formula and "mod(" not in formula:
                yield f"{factorials} {step} {shift} mod({formula},{match['by']})"


DIRICHLET = re.compile(r"Dirichlet g\. ?f\.(?: of a\(n\))?:? *=? *(?=Product_)", re.IGNORECASE)


def of_index(tree, index):
    """The tree with x for index^(-s), so also with index*x for index^(1-s) and x for 1/index^s"""
    def power(part):  # x^a index^b as (a, tree), for index^(b - a s)
        if part[0] != "^" or part[1] != ("name", index) or not (found := polynomial(part[2], "s")) or len(found) != 2:
            return None
        rest = ("^", part[1], tree_of(found[:1], "s")) if found[0] else ("number", 1)
        return -found[1], rest

    if tree[0] == "/" and (found := power(tree[2])):
        exponent, other = found
        top = product_of(of_index(tree[1], index), normal(("^", ("name", "x"), tree_of([-exponent], "s"))))
        return top if other == ("number", 1) else ("/", top, other)
    if found := power(tree):
        exponent, other = found
        return product_of(other, normal(("^", ("name", "x"), tree_of([exponent], "s"))))
    return with_parts(tree, lambda part: of_index(part, index))


def dirichlet_product(line):
    """For "Dirichlet g.f.: Product_{k>=2} 1/(1 - k^(-s))" """
    if not (match := DIRICHLET.match(line)):
        return
    try:
        tree, _ = read_whole(line[match.end():])
        if tree[0] != "product" or tree[2] != ("number", 2) or tree[3] is not None:
            return
        body = of_index(tree[4], tree[1])
        if "s" in names_in(body):
            return
        writer = Writer()
        writer.indices[tree[1]] = "n"
        yield f"0 1 0 dirichlet(n=2,{writer.text(body)})"
    except (Unreadable, RecursionError):
        return


def suggestions(text, terms, offset):
    """All generating functions that an entry states as a fact, the name first. text: the entry in the OEIS format."""
    facts, _, _ = split_lines(text)
    exponential_name = any(re.search(r"\be\. ?g\. ?f\.|exponential", line[11:], re.IGNORECASE)
                           for line in text.splitlines() if line.startswith("%N"))
    found = {}
    for line in facts:
        if "dirichlet" in line.lower():
            for made in dirichlet_product(line):
                found.setdefault(made)
            continue
        line = written_out(OF_SOME_POWERS.sub("", line))
        part = PART.match(line)
        if part:  # what comes after it is written in the same ways as for whole numbers
            line = line[part.end():]
            if not re.match(r"[\[\d(n]|expansion|taylor|maclaurin|power|series|[^ ]*g\. ?f|coefficient", line,
                            re.IGNORECASE):
                line = "Expansion of " + line
        for made in chain.from_iterable(of_line(written_so, exponential_name, terms, offset)
                                        for written_so in chain(with_theta_functions(line), long_products(line))):
            factorials, step, shift, formula = made.split(" ", 3)
            if part:
                made = f"{factorials} {step} {shift} {part[1].lower()}({formula})"
            if re.search(r"x|A", formula):
                found.setdefault(made)
                low = -int(step) * offset - int(shift)
                if offset < 0 < low and not part:  # it can start with x^-1 or so, and not only the numbering
                    formula = Writer.flat((Fraction(low), formula))
                    found.setdefault(f"{factorials} {step} {int(shift) + low} {formula}")
            if len(found) >= MOST_SUGGESTIONS:
                return list(found)
    return list(found)
