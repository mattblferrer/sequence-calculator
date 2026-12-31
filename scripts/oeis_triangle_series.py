"""Reads generating functions in one variable for the rows or columns of triangles and arrays from OEIS entries, and writes
them as src/native/triangle_formulas.hpp wants them.

suggestions(text) gives those that an entry states. They come from
  - Riordan arrays (g, f), where column k has the generating function g f^k, or g f^k/k! for exponential ones. Also their
    inverses, and the calls of RiordanArray in programs,
  - names, formulas and comments, such as "G.f. of column k: x^k/(1-x)^(k+1)", "T(n,k) = [x^k] (1+x)^n" and "coefficients of
    the polynomials p(n,x) = (1+x)^n",
  - programs that take coefficients, such as CoefficientList[(1+x)^n, x] and polcoeff((1+x)^n, k).
What a line is about, such as the rows or the columns, is often only said in words. So this tries all ways that make
sense, and the program fit_triangle checks which of them gives the terms.

A polynomial such as Sum_{k=0..n} binomial(n,k)*x^k also gives a formula for T(n,k), which is quicker than the series.

The entries are data, and never run as code, see oeis_triangles.py.
"""

import re

import oeis_triangles
from formula_trees import (BRACKETS, END, Unreadable, constant, factors_of, names_in, parts_of, polynomial, read, replaced, tree_of,
                           with_parts)
from oeis_code import cleaned, end_of, parts, with_calls
from oeis_formulas import split_lines
from oeis_series import SIGNED, definitions_in
from oeis_triangles import LONGEST, programs_of, read_value
from power_series import in_tables, put_in
from series_writer import Writer

MOST_SUGGESTIONS = 80  # for one sequence. fit_triangle calculates each only once for all layouts
TOO_MUCH = 400   # characters of a formula
MOST_STARTS = 12  # places in a line where a formula can start
VARIABLES = "xztqyuvw"
INDICES = {"n", "k", "m", "j", "r", "i", "s", "d", "c", "p", "l", "N", "K"}
NOT_NAMES = {"e", "E", "Pi", "pi", "I", "oo"}
NUMBER = "number"
ONE = NUMBER, 1
BY_COLUMNS, BY_ROWS = "n", "k"  # the exponent of x


# ---- trees ----

def times(*factors):
    tree = ONE
    for factor in factors:
        tree = factor if tree == ONE else tree if factor == ONE else ("*", tree, factor)
    return tree


def power(base, exponent):
    return "^", base, exponent


def free_names(tree, bound=frozenset()):
    """The names in a tree that aren't an index of a sum in it. Those of functions have a ( at the end"""
    if tree[0] == "name":
        return set() if tree[1] in bound or tree[1] in NOT_NAMES else {tree[1]}
    if tree[0] == "list":
        return set().union(*(free_names(part, bound) for part in tree[1]))
    if tree[0] in ("sum", "product"):
        outside = [part for part in tree[2:4] if isinstance(part, tuple)]
        return free_names(tree[4], bound | {tree[1]}).union(*(free_names(part, bound) for part in outside))
    found = {tree[1] + "("} if tree[0] == "call" else set()
    return found.union(*(free_names(part, bound) for part in parts_of(tree)))


def changed(tree, change):
    """The tree, where change(part) can replace each part, from the inside out"""
    tree = with_parts(tree, lambda part: changed(part, change))
    return change(tree) or tree


def name(letter):
    return "name", letter


def series_sum(first, last, term):
    return "sum", "j_", first, last, term


def halves(n):
    return "call", "floor", [("/", n, (NUMBER, 2))]


def chebyshev(kind):
    def polynomial_of(n, x):
        """T(n,x), which is wrong for n = 0, or U(n,x)"""
        j = name("j_")
        left = "-", n, j
        sign, twice = power(("negative", ONE), j), power(times((NUMBER, 2), x), ("-", n, times((NUMBER, 2), j)))
        term = times(sign, ("call", "binomial", [left, j]), twice)
        if kind == "T":
            term = "/", times(n, term), times((NUMBER, 2), left)
        return series_sum((NUMBER, 0), halves(n), term)
    return polynomial_of


def hermite(n, x):
    j = name("j_")
    rest = "-", n, times((NUMBER, 2), j)
    below = times(("factorial", j), ("factorial", rest))
    term = times(("/", power(("negative", ONE), j), below), power(times((NUMBER, 2), x), rest))
    return times(("factorial", n), series_sum((NUMBER, 0), halves(n), term))


def laguerre(n, *more):
    *order, x = more
    j = name("j_")
    above = ("+", n, order[0]) if order else n
    term = "/", times(power(("negative", ONE), j), ("call", "binomial", [above, ("-", n, j)]), power(x, j)), ("factorial", j)
    return series_sum((NUMBER, 0), n, term)


def legendre(n, x):  # the sum of binomial(n,j) binomial(n+j,j) ((x-1)/2)^j
    j = name("j_")
    middle = "/", ("-", x, ONE), (NUMBER, 2)
    return series_sum((NUMBER, 0), n, times(("call", "binomial", [n, j]), ("call", "binomial", [("+", n, j), j]), power(middle, j)))


def polylogarithm(order, x):
    j = name("j_")
    return "sum", "j_", ONE, None, times(power(j, ("negative", order)), power(x, j))


def lerch(x, order, start):
    j = name("j_")
    return "sum", "j_", (NUMBER, 0), None, times(power(("+", j, start), ("negative", order)), power(x, j))


def hypergeometric(above, below, x):
    """A sum up to n if there is a -n or (1-n)/2 above, and nothing otherwise, because then series_writer.py knows it"""
    for a in above[1]:
        for letter in free_names(a) & INDICES:
            steps = polynomial(a, letter)
            if steps and len(steps) == 2 and steps[1] < 0:
                j = name("j_")
                top, bottom = times(*(rising(b, j) for b in above[1])), times(("factorial", j), *(rising(b, j) for b in below[1]))
                return series_sum((NUMBER, 0), name(letter), times(("/", top, bottom), power(x, j)))
    return None


def rising(a, count):
    return "product", "i_", (NUMBER, 0), ("-", count, ONE), ("+", a, name("i_"))


def pochhammer(a, q, *count):
    """The product of 1 - a q^i for i = 0 to count - 1"""
    last = ("-", count[0], ONE) if count else None
    return "product", "i_", (NUMBER, 0), last, ("-", ONE, times(a, power(q, name("i_"))))


def gaussian_binomial(n, k, q):
    i = name("i_")
    above, below = ("-", ONE, power(q, ("+", ("-", n, k), i))), ("-", ONE, power(q, i))
    return "product", "i_", ONE, k, ("/", above, below)


def binomial(n, k):
    """binomial(-n,k) as (-1)^k binomial(n+k-1,k). Nothing for others"""
    if n[0] != "negative":
        return None
    return times(power(("negative", ONE), k), ("call", "binomial", [("-", ("+", n[1], k), ONE), k]))


KNOWN = {("QPochhammer", 3): pochhammer, ("QPochhammer", 2): pochhammer, ("QBinomial", 3): gaussian_binomial, ("hypergeom", 3): hypergeometric,
         ("binomial", 2): binomial, ("ChebyshevT", 2): chebyshev("T"), ("ChebyshevU", 2): chebyshev("U"), ("HermiteH", 2): hermite, ("LaguerreL", 2): laguerre,
         ("LaguerreL", 3): laguerre, ("LegendreP", 2): legendre, ("PolyLog", 2): polylogarithm, ("polylog", 2): polylogarithm,
         ("LerchPhi", 3): lerch, ("polchebyshev", 2): chebyshev("T"), ("Hermite", 2): hermite, ("Laguerre", 2): laguerre,
         ("Laguerre", 3): laguerre, ("Legendre", 2): legendre}


RENAMED = {"Binomial": "binomial", "Floor": "floor", "Factorial": "factorial", "Prime": "prime", "Lucas": "Lucas", "EulerPhi": "phi"}


def with_known_functions(tree):
    """The tree with only what series_writer.py knows"""
    def change(part):
        if part[0] == "product" and part[4][0] in ("*", "/") and part[1] not in names_in(part[4][2]) \
                and part[4][2][0] == "product":
            # Product_{i=1..k} (1-x^i) * Product_{j>=1} (1-x^j) are two products
            return part[4][0], change((*part[:4], part[4][1])) or (*part[:4], part[4][1]), part[4][2]
        if part[0] == "%":
            return "call", "mod", [part[1], part[2]]
        if part[0] == "call" and part[1] in RENAMED:
            part = "call", RENAMED[part[1]], part[2]
            return change(part) or part
        if part[0] == "call" and (part[1], len(part[2])) in KNOWN:
            return KNOWN[part[1], len(part[2])](*part[2])
        return None
    return changed(tree, change)


def without_conditions(tree):
    """What holds in general. The conditions are almost always about the first terms, and those may be different"""
    def change(part):
        if part[0] == "call" and part[1] == "if" and len(part[2]) == 3:
            condition, yes, no = part[2]
            return no if condition[0] == "compare" and condition[1] in ("=", "<", "<=") else yes
        return None

    def left(part):
        return part[0] == "compare" or any(map(left, parts_of(part)))
    tree = changed(tree, change)
    if left(tree):
        raise Unreadable("a condition")
    return tree


def inlined(tree, functions, depth=4):
    """The tree with the bodies of the functions in it. functions: {name: [Clause]}"""
    def change(part):
        if part[0] not in ("call", "name"):
            return None
        arguments = part[2] if part[0] == "call" else []
        for clause in functions.get(part[1], ()):
            if len(clause.args) != len(arguments) or not oeis_triangles.is_general(clause):
                continue
            body = clause.body
            # by way of names that nothing else has, so that p(x, n) can be called as p(n, x)
            for i, argument in enumerate(clause.args):
                body = replaced(body, argument, name(f"@{i}"))
            for i, argument in enumerate(arguments):
                body = replaced(body, name(f"@{i}"), argument)
            return inlined(body, {other: found for other, found in functions.items() if other != part[1]}, depth - 1)
        return None
    if depth == 0:
        raise Unreadable("functions that use too many others")
    return changed(tree, change)


# ---- from a tree to the language of the calculator ----

class Series:
    """A generating function in x, with at most one other letter in it, for the rows or columns"""

    def __init__(self, tree, variable, letter, definitions):
        self.variable, self.letter = variable, letter
        self.tree, self.definitions = tree, definitions

    def text(self, *more):
        """The series times more factors, with N for the letter"""
        tree = times(*more, self.tree)
        return Writer(self.variable, term=self.letter, definitions=self.definitions, start="1").text(tree)

    def x_to_the(self, exponent):
        return power(name(self.variable), exponent)


def series_of(tree, definitions):
    """A Series, or an Unreadable error if there are other letters than x and one index in it"""
    tree = without_conditions(with_known_functions(tree))
    names = {found for found in free_names(tree) if found[-1] != "(" and found not in definitions}
    variables = [letter for letter in VARIABLES if letter in names]
    others = names - set(variables[:1])
    if any(found[-1] != "(" and re.fullmatch(r"A\d{6}", found) for found in others):
        others = {found for found in others if not re.fullmatch(r"A\d{6}", found)}
    if not variables:
        if any(found in definitions for found in free_names(tree)):  # C^k, where C is a series in x
            variables = ["x"]
        else:
            raise Unreadable("no variable")
    if len(others) > 1 or not others <= INDICES:
        raise Unreadable("other letters")
    return Series(tree, variables[0], next(iter(others), "@N"), definitions)


def ways(series, by=None):
    """The formulas for T(n,k) that this can stand for. by: BY_COLUMNS or BY_ROWS if the entry says so"""
    n = name(series.letter)
    plain = series.text()
    shifted = series.text(series.x_to_the(n))
    columns = [f"[x^n]{plain}", f"n![x^n]{plain}", f"n![x^n]({plain})/N!", f"[x^n]{shifted}", f"n![x^n]({shifted})/N!", f"n![x^n]{shifted}"]
    rows = [f"[x^k]{plain}", f"[x^(n-k),N=n]{plain}", f"k![x^k]{plain}", f"[x^(2*k),N=n]{plain}", f"[x^(n-2*k),N=n]{plain}",
            f"[x^(2*k+1),N=n]{plain}", f"(2*k)![x^(2*k),N=n]{plain}"]
    # an array can have its rows and columns the other way around
    return columns + rows[:3] if by == BY_COLUMNS else rows + columns[:3]


def written(*arguments, by=None):
    try:
        return ways(series_of(*arguments), by)
    except (Unreadable, RecursionError, ZeroDivisionError):
        return []


def direct(tree, variable, letter):
    """The formulas for T(n,k) that a sum of c(n,k) x^k gives"""
    outside, term = [], tree
    while term[0] in ("*", "/") and variable not in names_in(term[1 if term[0] == "/" else 2]) | names_in(term[2]):
        outside.append((term[0], term[2]))
        term = term[1]
    while term[0] == "*" and term[2][0] == "sum" and variable not in names_in(term[1]):
        outside.append(("*", term[1]))
        term = term[2]
    if term[0] != "sum" or term[3] is None or term[3] in ("divisors", "primes") or term[1] == letter:
        return
    index, body = term[1], term[4]
    inside, exponent = [], None
    below = ONE
    if body[0] == "/" and variable not in names_in(body[2]):
        body, below = body[1], body[2]
    for factor in factors_of(body):
        if variable not in names_in(factor):
            inside.append(factor)
        elif exponent is None and factor == name(variable):
            exponent = ONE
        elif exponent is None and factor[0] == "^" and factor[1] == name(variable) and variable not in names_in(factor[2]):
            exponent = factor[2]
        else:
            return
    steps = exponent and polynomial(exponent, index)
    if not steps or len(steps) != 2 or abs(steps[1]) != 1 or steps[0].denominator != 1:
        # exponents such as n-j
        if exponent and exponent[0] == "-" and exponent[1] == name(letter) and exponent[2] == name(index):
            place = "-", name(letter), name("k")
        else:
            return
    else:
        place = ("-", name("k"), (NUMBER, int(steps[0]))) if steps[1] == 1 else ("-", (NUMBER, int(steps[0])), name("k"))
    if letter != "n" and "k" in (letter, index) and index != "k":
        return
    tree = times(*inside)
    if below != ONE:
        tree = "/", tree, below
    for sign, factor in outside:
        tree = sign, tree, factor
    tree = replaced(tree, name(letter), name("@n"))
    tree = replaced(tree, name(index), place if letter == "n" else replaced(place, name(letter), name("n")))
    tree = replaced(tree, name("@n"), name("n"))
    for reversed_row in (False, True):
        result = replaced(tree, name("k"), ("-", name("n"), name("k"))) if reversed_row else tree
        text = oeis_triangles.Writer({"n": "n", "k": "k"}, "@", {}).plain(result)
        if len(text) <= LONGEST:
            yield text


def almost_riordan(first, g, f, definitions, exponential):
    """The array (a | g, f): the first column has the generating function a, and the others are (g, f) one row further down"""
    writers = [Writer("x", definitions=definitions, start="1") for _ in range(3)]
    try:
        a, g, f = (writer.text(tree) for writer, tree in zip(writers, (first, g, f)))
    except (Unreadable, RecursionError, ZeroDivisionError):
        return []
    if exponential:
        return [f"|(n-1)![x^(n-1),N=k-1]({g})*({f})^N/N!|k=0?n![x^n,N=0]{a}"]
    return [f"|[x^(n-1),N=k-1]({g})*({f})^N|k=0?[x^n,N=0]{a}"]


def double_riordan(g, first, second, definitions):
    """The columns are g, g f1, g f1 f2, g f1^2 f2, ..."""
    odd, even = ("call", "floor", [("/", ("+", name("k"), ONE), (NUMBER, 2))]), halves(name("k"))
    return written(times(g, power(first, odd), power(second, even)), definitions, by=BY_COLUMNS)[:1]


def riordan(g, f, definitions, exponential, inverse=False):
    """The formulas for the array (g, f)"""
    found = []
    for variable in "xztquy":
        if variable in free_names(g) | free_names(f):
            break
    else:
        variable = "x"
    try:
        writer = Writer(variable, definitions=definitions, start="1")
        column = f"({writer.text(g)})*({Writer(variable, definitions=definitions, start="1").text(f)})^N"
        if inverse:
            above, below = (Writer(variable, definitions=definitions, start="1").text(tree) for tree in (g, f))
            column = f"compose(1/({above}),reverse({below}))*reverse({below})^N"
    except (Unreadable, RecursionError, ZeroDivisionError):
        return []
    plain, with_factorials = f"[x^n]{column}", f"n![x^n]{column}/N!"
    found += [with_factorials, plain] if exponential else [plain, with_factorials]
    return found


# ---- the text of an entry ----

CATALAN = "series", 108, "O"
USUAL = {"c": CATALAN, "C": CATALAN, "M": ("series", 1006, "O")}  # if an entry doesn't say what they are
LOOSELY_NAMED = re.compile(r"\b([A-Za-z])(?:\(([a-z])\))? *(?:is|=|denotes|being|:=)? *(?:the )?(?:([eE])|[oO])?\.? ?[gG]\. ?f\.?[^.;:]{0,60}?\b(A\d{6})\b")
RIORDAN = re.compile(r"(?P<before>(?:\w+ ){0,4})Riordan[- ](?:array|matrix|triangle|group element)s?\b(?P<between>[^(\[]{0,40}?)(?=[(\[])", re.IGNORECASE)
SQUARE = re.compile(r"\bRiordan square (?:\([^()]*\) )?of (?:the )?(?:[^(:=]{0,40}?: *)?(?=\S)", re.IGNORECASE)
COEFFICIENT = re.compile(r"\[ *([a-z]) *\^ *(\([^()\[\]]*(?:\([^()]*\)[^()\[\]]*)*\)|\{[^{}]*\}|[\w*]+(?:\^\d)?(?: *[-+] *\w+)?) *\] *(?:of |in )?(?:the )?(?:expansion of )?(?:e\.g\.f\. |g\.f\. )?:?")
IN_WORDS = re.compile(r"\bcoefficients? of ([a-z])\^(\([^()]*\)|\w+)(?:/(?:\([^()]*\)|\w+)!)? (?:in|of) (?:the )?"
                      r"(?:(?:power |Taylor |Maclaurin )?(?:series )?(?:expansion )?(?:of |in )?)?(?:the )?(?:polynomial )?(?:[A-Za-z]\w*\([^()]*\) *= *)?")
ABOUT = re.compile(r"g\. ?f|generating function|expan|coefficient|polynomial|column|row|diagonal", re.IGNORECASE)
START = re.compile(r"[:=] *(?=[-(\[\w])|\b(?:of|is|are|by|in|has|with|to|for|polynomials?|expansion|function|g\.f\.|G\.f\.|E\.g\.f\.|e\.g\.f\.) +(?=[-(\[\w])")
FORMULA = re.compile(r"[\^()*/+]")
FUNCTION = re.compile(r"\b([A-Za-z]\w*)\(([a-zA-Z]), *([a-zA-Z])\) *:?= *")


def tidy(text):
    text = SIGNED.sub("", text)
    return re.sub(r"\bC_?\((\w+), *(\w+)\)", r"binomial(\1,\2)", text.replace("**", "^"))


def named_series(lines):
    """{name: tree} for the series that an entry names anywhere, such as c(x) for the g.f. of A000108"""
    found = {}
    for line in lines:
        if "." not in line:
            continue
        for match in LOOSELY_NAMED.finditer(line):
            if match[1] not in INDICES | set(VARIABLES) or match[1] == "c" and match[2]:
                found.setdefault(match[1], ("series", int(match[4][1:]), "E" if match[3] else "O"))
    return found


def definitions_of(line, usual):
    try:
        own = definitions_in(line, None)
    except (Unreadable, RecursionError, IndexError, ValueError):
        own = {}
    return usual | {name: tree for name, tree in own.items() if name not in INDICES - {"c"} | set(VARIABLES)}


def expression_at(text):
    """The tree at the start of a text, if a formula ends there"""
    text = text[:TOO_MUCH]
    tree, rest = read(text)
    if not END.match(rest) and not re.match(r"\s*[)\]]|\s+[a-z]{2,}", rest):
        raise Unreadable("what comes after it")
    return tree


def almost_pair_at(text):
    """The trees a, g and f of "(a | g, f)" """
    first, *others = parts(text[1:end_of(text, 0) - 1], "|,")
    if len(others) != 2 or "|" not in text:
        raise Unreadable("not an almost-Riordan array")
    return [expression_at(piece) for piece in (first, *others)]


def pair_at(text):
    """The trees g and f of "(g, f)" at the start of a text, or g, f1 and f2 of "(g; f1, f2)" """
    inside = text[1:end_of(text, 0) - 1]
    pieces = parts(inside, ",;")
    if len(pieces) not in (2, 3) or len(pieces) == 3 and ";" not in inside or max(map(len, pieces)) > TOO_MUCH:
        raise Unreadable("not a pair")
    trees = []
    for piece in pieces:
        while True:  # g(x) = 1/(1-x)
            tree, rest = read(piece)
            if match := re.match(r"\s*=\s*", rest):
                piece = rest[match.end():]
                continue
            if rest.strip():
                raise Unreadable("what comes after it")
            break
        trees.append(tree)
    return trees


def functions_in(lines):
    """{name: [Clause]} for functions such as P(k,x) = Product_{i=1..k} (1+x^i), which other formulas can use"""
    found = {}
    for line in lines:
        for match in FUNCTION.finditer(line):
            if not {match[2], match[3]} & set(VARIABLES) or match[1] in found:
                continue
            try:
                body = expression_at(line[match.end():])
            except (Unreadable, RecursionError):
                continue
            if match[1] + "(" not in free_names(body):
                found[match[1]] = [oeis_triangles.Clause(match[1], [name(match[2]), name(match[3])], None, body)]
    return found


def riordan_arrays(line, definitions):
    found = []
    for match in RIORDAN.finditer(line):
        if "lmost" in line[max(0, match.start("before") - 10):match.end()]:
            try:
                found += almost_riordan(*almost_pair_at(line[match.end():]), definitions, "xponential" in line)
            except (Unreadable, RecursionError):
                pass
            continue
        try:
            g, f, *second = pair_at(line[match.end():])
        except (Unreadable, RecursionError):
            continue
        if second:
            found += double_riordan(g, f, *second, definitions)
            continue
        around = line[max(0, match.start() - 40):match.end()].lower()
        exponential = "exponential" in around or "e.g.f" in line.lower()
        if "invers" in around:
            found += riordan(g, f, definitions, exponential, inverse=True)
        found += riordan(g, f, definitions, exponential)
    for match in SQUARE.finditer(line):
        try:
            found += square(expression_at(line[match.end():]), definitions, "exponential" in line.lower())
        except (Unreadable, RecursionError):
            continue
    return found


def square(g, definitions, exponential):
    """Luschny's Riordan square of g is the array (g, g - g(0)), where g(0) = 1"""
    return riordan(g, ("-", g, ONE), definitions, exponential)


def coefficients(line, definitions, functions):
    """T(n,k) = [x^k] (1+x)^n, also with a factor before it and other exponents"""
    found = []
    for pattern in (COEFFICIENT, IN_WORDS):
        for match in pattern.finditer(line):
            try:
                exponent = read_value(match[2].translate(BRACKETS))
                tree = without_conditions(with_known_functions(inlined(expression_at(line[match.end():]), functions)))
            except (Unreadable, RecursionError):
                continue
            head = re.search(r"\b[A-Za-z]\w*\((\w), *(\w)\) *= *([^=]*)$", line[:match.start()])
            n, k = (head[1], head[2]) if head else ("n", "k")
            factor = ONE
            if head and head[3].strip():
                try:
                    factor = read_value(re.sub(r"\*? *$", "", head[3].strip()))
                except (Unreadable, RecursionError):
                    continue
            found += at_exponent(tree, match[1], exponent, factor, n, k, definitions)
    return found


def at_exponent(tree, variable, exponent, factor, n, k, definitions):
    """factor [x^exponent] tree, where the names in it can be n and k"""
    names = (free_names(tree) | free_names(factor)) & {n, k}
    if len(names) == 2:  # one of them only in the factor: exponent! takes that away
        rest = [part for part in factors_of(factor) if part != ("factorial", exponent)]
        names = (free_names(tree) | free_names(times(*rest)) | (set())) & {n, k}
    if len(names) == 2:
        return []
    letter = next(iter(names), None)
    if letter is None:  # one series for all, or it isn't in it
        letter = n if free_names(exponent) == {k} else k
    has_factorial, others = False, []
    pieces, below = (factor[1], factor[2]) if factor[0] == "/" else (factor, ONE)
    for part in factors_of(pieces):
        if part == ("factorial", exponent) and not has_factorial:
            has_factorial = True
        else:
            others.append(part)
    if variable in free_names(factor) or variable in (n, k):
        return []
    outside = times(*others) if below == ONE else ("/", times(*others), below)
    if not free_names(outside) <= {letter}:
        return []
    writer = oeis_triangles.Writer({n: "n", k: "k"}, "@", {})
    try:
        place, line = writer.plain(exponent), {n: "n", k: "k"}[letter]
        text = Writer(variable, term=letter, definitions=definitions, start="1").text(times(outside, tree))
    except (Unreadable, RecursionError, ZeroDivisionError):
        return []
    place = place if re.fullmatch(r"\w+", place) else f"({place})"
    return [f"{f'{place}!' * has_factorial}[x^{place},N={line}]{text}", *([] if has_factorial else [f"{place}![x^{place},N={line}]{text}"])]


def anywhere(line, definitions, functions):
    """The formulas in x and an index that a line has somewhere"""
    if not ABOUT.search(line) or not FORMULA.search(line):
        return []
    found = []
    lower = line.lower()
    column, row = "column" in lower or "diagonal" in lower, "row" in lower or "polynomial" in lower
    by = BY_COLUMNS if column and not row else BY_ROWS if row and not column else None
    for match in list(START.finditer(line))[:MOST_STARTS]:
        try:
            tree = expression_at(line[match.end():])
            if tree[0] in ("name", NUMBER, "call") and not (tree[0] == "call" and names_in(tree) & set(VARIABLES)):
                continue
            found += both(inlined(tree, functions), definitions, by)
        except (Unreadable, RecursionError):
            continue
    return found


def both(tree, definitions, by=None):
    """The formulas for T(n,k) and the series for a tree in x and an index"""
    found = []
    tree = without_conditions(with_known_functions(tree))
    try:
        series = series_of(tree, definitions)
        if series.letter == "@N":
            return []  # the same for all rows
        found += direct(tree, series.variable, series.letter)
    except (Unreadable, RecursionError, ZeroDivisionError):
        pass
    return found + written(tree, definitions, by=by)


# ---- programs ----

def options(name, a):
    """What the programs have in common for series and polynomials: only what they are about"""
    if name in ("Series", "Normal", "Expand", "Factor", "Simplify", "FullSimplify", "Together", "ExpandAll", "FunctionExpand", "Collect",
                "PowerExpand", "Cancel", "Apart", "expand", "simplify", "factor", "series", "normal", "sort", "collect", "Pol", "Ser", "convert",
                "taylor", "truncate", "Evaluate", "TrigToExp", "ComplexExpand", "PiecewiseExpand", "rationalize", "combine", "ExpToTrig") and a:
        return f"({a[0]})"
    if name in ("O", "bigO"):
        return "(0)"
    return None


def mathematica(name, a):
    if name == "HypergeometricPFQ" and len(a) == 3:
        return f"hypergeom([{a[0].strip()[1:-1]}],[{a[1].strip()[1:-1]}],{a[2]})"
    if name == "Hypergeometric2F1" and len(a) == 4:
        return f"hypergeom([{a[0]},{a[1]}],[{a[2]}],{a[3]})"
    if name == "Hypergeometric1F1" and len(a) == 3:
        return f"hypergeom([{a[0]}],[{a[1]}],{a[2]})"
    if name in ("ArcSin", "ArcTan", "ArcSinh", "ArcTanh"):
        return f"{name.lower()}({a[0]})"
    if name == "ProductLog" and len(a) == 1:
        return f"lambertw({a[0]})"
    if name == "InverseSeries" and a:
        return f"serreverse({a[0]})"
    if name == "D" and len(a) == 2 and a[1].strip() == "x":
        return f"derivative({a[0]})"
    if name in ("Exp", "Sin", "Cos", "Tan", "Sinh", "Cosh", "Tanh", "Sqrt", "Sec", "Sech", "Csc", "Cot", "Coth", "Csch"):
        return f"{name.lower()}({','.join(a)})"
    return options(name, a) or oeis_triangles.mathematica(name, a)


def pari(name, a):
    if name in ("serreverse",) and a:
        return f"serreverse({a[0]})"
    if name == "deriv" and a:
        return f"derivative({a[0]})"
    if name == "intformal" and a:
        return f"integral({a[0]})"
    if name == "polylog" and len(a) == 2:
        return f"polylog({a[0]},{a[1]})"
    if name in ("asin", "atan", "asinh", "atanh", "lambertw", "exp", "log", "sqrt") and a:
        return f"{name}({a[0]})"
    if name in ("sum", "prod") and len(a) == 3 and "=" in a[0]:
        return f"({name.capitalize() if name == 'sum' else 'Product'}_{{{a[0]}..{a[1]}}} ({a[2]}))"
    if name == "polchebyshev" and len(a) in (1, 2, 3):
        kind = a[1].strip() if len(a) > 1 else "1"
        return f"Chebyshev{'U' if kind == '2' else 'T'}({a[0]},{a[2] if len(a) == 3 else 'x'})"
    if name in ("pollegendre", "polhermite") and a:
        return f"{'LegendreP' if name == 'pollegendre' else 'HermiteH'}({a[0]},{a[1] if len(a) > 1 else 'x'})"
    return options(name, a) or oeis_triangles.pari(name, a)


def maple(name, a):
    if name in ("sum", "add", "Sum", "product", "mul", "Product") and len(a) == 2 and "=" in a[1]:
        index, _, bounds = a[1].partition("=")
        first, _, last = bounds.partition("..")
        if last.strip() in ("infinity", "Infinity"):
            last = "oo"
        return f"({'Product' if name[0] in 'mpP' else 'Sum'}_{{{index}={first}..{last}}} ({a[0]}))"
    if name == "LambertW":
        return f"lambertw({a[0]})"
    if name in ("orthopoly", "RootOf"):
        raise Unreadable(name)
    return options(name, a) or oeis_triangles.maple(name, a)


LANGUAGES = {oeis_triangles.mathematica_clauses: mathematica, oeis_triangles.pari_clauses: pari, oeis_triangles.maple_clauses: maple}
COEFFICIENT_NAMES = {"Coefficient", "SeriesCoefficient", "polcoeff", "polcoef", "coeff", "coeftayl"}
PLACE = "zCoefficient"  # a name for a coefficient in a program, with a number after it
LISTS = re.compile(r"\b(CoefficientList|Vecrev|Vec|PolynomialCoefficients|coeffs|CoefficientArrays)\s*(?=[\[(])")
SINGLE = re.compile(r"\b(Coefficient|SeriesCoefficient|polcoeff|polcoef|coeff|coeftayl)\s*(?=[\[(])")
ARRAYS = re.compile(r"\b(RiordanArray|riordan_array|RiordanSquare)\s*(?=[\[(])")


def readable(text, translate):
    text = re.sub(r"\bO\s*\(\s*[a-z]\s*(?:\^\s*(?:\([^()]*\)|\w+))?\s*\)|O\[\w+\]\^(?:\([^()]*\)|\w+)", "0", text)
    text = re.sub(r"'([a-z])\b", r"\1", text)
    text = re.sub(r"\bInfinity\b", "oo", text)
    text = re.sub(r"(?<![\w.])(\w+)\s*//\s*(?:Simplify|Expand)", r"\1", text)
    return read_value(with_calls(cleaned(text), translate))


LOCALS = re.compile(r"\b(?:local|my)\s*(?=\()")
ASSIGNMENT = re.compile(r"\s*([A-Za-z]\w*)\s*=(?!=)\s*(.+)$", re.DOTALL)


def without_locals(program):
    """A PARI program where "my(A = 1/(1-x)); polcoeff(A^k, n)" is just the last part, with the others put in"""
    lines = []
    for line in parts(re.sub(r"\n\s+", " ", program), "\n"):
        while match := LOCALS.search(line):
            try:
                end = end_of(line, match.end())
            except Unreadable:
                break
            values = {}
            rest = line[end:].lstrip(" ;")
            pieces = parts(line[match.end() + 1:end - 1])
            while found := re.match(r"\s*([A-Za-z]\w*\s*=(?!=)[^;]*);", rest):  # A = ... after it
                pieces.append(found[1])
                rest = rest[found.end():]
            for piece in pieces:
                if assigned := ASSIGNMENT.match(piece):
                    values[assigned[1]] = with_values(assigned[2], values)
            line = line[:match.start()] + with_values(rest, values)
            if len(line) > oeis_triangles.LARGEST:
                break
        lines.append(line)
    return "\n".join(lines)


def with_values(text, values):
    return re.sub(r"(?<![\w'])[A-Za-z]\w*(?![\w(])", lambda match: f"({values[match[0]]})" if match[0] in values else match[0], text)


def clauses_of(program, translate, reads):
    """{name: [Clause]} for the functions of a program, read with what is known about series"""
    functions = {}
    for clause in reads(program, translate):
        functions.setdefault(clause.name, []).append(clause)
    return functions


def of_coefficient(function, arguments, factor, indices, translate, functions):
    """The formulas for factor * polcoeff(tree, exponent) and so on. indices: the names of n and k, or None to guess them"""
    tree, *more = arguments
    if inner := SINGLE.match(tree.strip()):
        raise Unreadable(f"{inner[1]} of a series in two variables")
    tree = inlined(readable(tree, translate), functions)
    if function == "SeriesCoefficient":
        exponent = parts(more[0].strip()[1:-1])[2]
    else:
        exponent = more[-1] if function in ("Coefficient", "coeff", "coeftayl") else more[0]
    exponent = readable(exponent, translate)
    tree = without_conditions(with_known_functions(tree))
    variable = next(letter for letter in VARIABLES if letter in free_names(tree))
    found = [] if indices else both(tree, {})
    indices = indices or sorted((free_names(tree) | free_names(exponent)) & INDICES, key="nmrijkpdcslNK".index)
    return found + (at_exponent(tree, variable, exponent, factor, *indices, {}) if len(indices) == 2 else [])


def coefficients_in_definitions(program, translate, reads, functions):
    """Definitions such as T(n,k) = n!/k! * polcoeff(exp(x)^k, n), with everything around the coefficient"""
    kept, found = [], []

    def change(function, arguments):
        if function in COEFFICIENT_NAMES:
            kept.append((function, arguments))
            return f"{PLACE}{len(kept) - 1}"
        return translate(function, arguments)

    # the text of the arguments is translated already
    for clause in reads(program, change):
        if len(clause.args) != 2 or not oeis_triangles.is_general(clause):
            continue
        body = without_conditions(clause.body)
        places = [part for part in free_names(body) if part.startswith(PLACE)]
        if len(places) != 1:
            continue
        try:
            function, arguments = kept[int(places[0][len(PLACE):])]
            factor = replaced(body, name(places[0]), ONE)
            if polynomial(replaced(body, name(places[0]), (NUMBER, 0)), None) != [0]:
                continue  # there is something added to it
            found += of_coefficient(function, arguments, factor, [argument[1] for argument in clause.args], lambda *_: None, functions)
        except (Unreadable, RecursionError, IndexError, ValueError, StopIteration, ZeroDivisionError):
            continue
    return found


def series_in(program, translate, functions):
    found = []
    program = re.sub(r"\n\s*", " ", program)
    if translate is mathematica:
        program = re.sub(r"(?<=[\w)\]!])[ \t]+(?=[A-Za-z0-9(])", "*", program)

    def arguments_at(match):
        return parts(program[match.end() + 1:end_of(program, match.end()) - 1])

    for match in LISTS.finditer(program):
        try:
            tree = inlined(readable(arguments_at(match)[0], translate), functions)
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue
        found += both(tree, {}, BY_ROWS)
    for match in SINGLE.finditer(program):
        try:
            found += of_coefficient(match[1], arguments_at(match), ONE, None, translate, functions)
        except (Unreadable, RecursionError, IndexError, ValueError, StopIteration):
            continue
    for match in ARRAYS.finditer(program):
        try:
            g, *more = arguments_at(match)
            trees = [readable(re.sub(r"#1?", "(x)", text.strip().rstrip("&")), translate) for text in ([g] if "Square" in match[1] else [g, more[0]])]
            trees = [inlined(tree, functions) for tree in trees]
            exponential = more[-1:] != [] and more[-1].strip() in ("True", "true", "exp=True")
            found += square(trees[0], {}, exponential) if len(trees) == 1 else riordan(*trees, {}, exponential)
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue
    return found


def sage_programs(text):
    """Lines of Sage programs with a Riordan array, which are the same in each language"""
    return "\n".join(line[11:] for line in text.splitlines() if line[:2] in ("%o", "%p") and "iordan" in line)


# ---- everything together ----

def suggestions(text):
    """(layouts, formulas) for an entry in the OEIS format"""
    if oeis_triangles.NOT_PROVED.search(text):
        return [], []
    facts = [tidy(line) for line in split_lines(text, comments=True)[0]]
    usual = USUAL | named_series(facts)
    functions = functions_in(facts)
    arrays, stated, others = [], [], []
    for line in facts:
        definitions = definitions_of(line, usual)
        arrays += riordan_arrays(line, definitions)
        stated += coefficients(line, definitions, functions)
        others += anywhere(line, definitions, functions)
    programs = []
    for reads, program in programs_of(text):
        translate = LANGUAGES[reads]
        try:
            if translate is pari:
                program = without_locals(program)
            functions = clauses_of(program, translate, reads)
            programs += coefficients_in_definitions(program, translate, reads, functions)
            programs += series_in(program, translate, functions)
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue
    if sage := sage_programs(text):
        programs += series_in(sage, pari, {})
    found = [made for made in dict.fromkeys(arrays + stated + programs + others) if len(made) <= LONGEST]
    if re.search(r"^%K .*\bfrac\b", text, re.MULTILINE):
        found = [other for made in found for other in fraction_parts(made, text)]
    return oeis_triangles.layouts(text), with_borders(with_other_sequences(found[:MOST_SUGGESTIONS]), text)


# What the first row or column of most arrays is if the generating function doesn't hold for it
USUAL_BORDERS = ["k=0?if(n=0,1,0)", "k=0?1", "k=0?0", "n=0?if(k=0,1,0)", "n=0?1", "n=0?0"]


def with_borders(found, text):
    """The same with the values that the entry states for T(n,0) and so on. fit_triangle only takes one if it has to"""
    borders = []
    for line in split_lines(text)[0]:
        for clause in oeis_triangles.text_clauses(tidy(line)):
            if len(clause.args) != 2:
                continue
            try:
                conditions, value = oeis_triangles.written_clause(clause, {}, False)
            except (Unreadable, RecursionError):
                continue
            if len(conditions) == 1 and re.match(r"[nk]=", conditions[0]) and "T(" not in value:
                borders.append(f"{conditions[0]}?{value}")
    borders = "|".join(dict.fromkeys([*borders[:6], *USUAL_BORDERS]))
    return [f"|{made}|{borders}" if "[x^" in made and made[0] != "|" else made for made in found]


def fraction_parts(made, text):
    title = next((line for line in text.splitlines() if line.startswith("%N")), "").lower()
    part = "denominator" if "denominator" in title else "numerator"
    if made[0] == "|":  # it has more than one series in it
        return [re.sub(r"(\[x\^[^]]*\])([^|]*)", rf"\1{part}(\2)", made)]
    prefix, _, series = made.partition("]")
    if "[x^" not in prefix:
        return [f"{part}({made})"]
    return [f"{prefix}]{part}({series})"]


def with_other_sequences(found):
    """The same, with the generating functions of sequences in tables put in, because fit_triangle doesn't have these tables"""
    ids = {int(id) for made in found for id in re.findall(r"A(\d{6})", made)}
    series = in_tables(ids) if ids else {}
    return [other for made in found if (other := put_in(made, series))]
