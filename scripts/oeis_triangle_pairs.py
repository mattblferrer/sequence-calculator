"""Reads generating functions in two variables for triangles and arrays from OEIS entries, and recurrences for polynomials
whose coefficients are the rows. It writes them as src/native/triangle_formulas.hpp wants them.

suggestions(text) gives those that an entry states. They come from
  - names, formulas and comments, such as "G.f.: 1/(1-x-x*y)" and "G = G(t,z) satisfies G = 1 + z*G + t*z^2*G^2",
  - programs that expand a series in two variables, such as CoefficientList[Series[1/(1-x-x*y), {x,0,9}], {x,y}],
  - recurrences with constant coefficients, such as "u(n,x) = u(n-1,x) + v(n-1,x), v(n,x) = x*u(n-1,x) + 1". Their
    generating function is a fraction, which follows from the linear equations,
  - other linear ones, such as "p(n,x) = x*p(n-1,x) + n*p(n-2,x)", also with derivatives. They give one for T(n,k).
Which variable belongs to n, and whether there are factorials, is often only said in words. So this tries all ways that make
sense, and the program fit_triangle checks which of them gives the terms.

The entries are data, and never run as code, see oeis_triangles.py.
"""

import re
from itertools import permutations

import oeis_triangle_series as in_one
import oeis_triangles
from formula_trees import END, Unreadable, constant, factors_of, names_in, parts_of, polynomial, read, replaced, with_parts
from oeis_code import end_of, parts
from oeis_formulas import split_lines
from oeis_triangle_series import (NUMBER, ONE, changed, definitions_of, free_names, functions_in, inlined, name,
                                  named_series, power, tidy, times, with_known_functions, without_conditions)
from oeis_triangles import LONGEST, programs_of
from series_writer import Writer

MOST_SUGGESTIONS = 360  # for one sequence. fit_triangle calculates each series only once for all of its formulas
MOST_STARTS = 14        # places in a line where a formula can start
TOO_MUCH = 600          # characters of a formula
LETTERS = "xyztuvwqsrpabXYZ"  # what the variables are called
ZERO = NUMBER, 0


def plus(a, b, sign="+"):
    return a if b == ZERO else b if a == ZERO and sign == "+" else ("negative", b) if a == ZERO else (sign, a, b)


def step(letter, exponent):
    """letter^exponent for a number"""
    return ONE if exponent == 0 else letter if exponent == 1 else power(letter, (NUMBER, exponent))


def product(*factors):
    return ZERO if ZERO in factors else times(*factors)


# ---- from a tree to the language of the calculator ----

class PairWriter(Writer):
    """Writes a series in x and y, where y counts as a number"""

    def __init__(self, first, second, **more):
        super().__init__(first, term=second, **more)

    def name(self, letter):
        if letter == self.term and letter not in self.indices:
            return "y"
        return super().name(letter)


class Pair:
    """A generating function in two variables. If it is an equation, "unknown" is the name of the series in it"""

    def __init__(self, tree, definitions, unknown=None, starts=("1",)):
        self.tree, self.definitions, self.unknown, self.starts = tree, definitions, unknown, starts

    def letters(self):
        """The two variables, or an Unreadable error if there are others"""
        found, waiting, seen = set(), [self.tree], set()
        while waiting:
            for letter in free_names(waiting.pop()):
                if letter == self.unknown or letter.rstrip("(") in seen or re.fullmatch(r"A\d{6}\(?", letter):
                    continue
                if letter.rstrip("(") in self.definitions:
                    seen.add(letter.rstrip("("))
                    waiting.append(self.definitions[letter.rstrip("(")])
                elif letter[-1] != "(":
                    found.add(letter)
        if len(found) != 2 or not all(len(letter) == 1 and letter in LETTERS for letter in found):
            raise Unreadable("not two variables")
        return sorted(found)

    def text(self, first, second, change=None, factor=ONE):
        """The series with x for the first letter and y for the second one. change can say what goes in place of a letter"""
        tree, definitions = self.tree, self.definitions
        if change:
            letter, value = change
            mark = "@changed"  # because the value has the letter in it
            put = lambda part: replaced(replaced(part, name(letter), name(mark)), name(mark), value)  # noqa: E731
            tree, definitions = put(tree), {key: put(part) for key, part in definitions.items()}
        for start in self.starts:
            writer = PairWriter(first, second, definitions=definitions, start=start, unknown=self.unknown)
            if self.unknown:
                left, right = tree[2], tree[3]
                series = f"solve({writer.text(left)}={writer.text(right)},{start})"
                yield series if factor == ONE else f"{PairWriter(first, second).text(factor)}*{series}"
            else:
                yield writer.text(times(factor, tree))


# T(n,k) belongs to x^n y^k, or something else. With % for the series
PLAIN = ["[x^n*y^k]%", "n![x^n*y^k]%", "[x^n*y^(n-k)]%", "n![x^n*y^(n-k)]%", "[x^(2*n)*y^k]%", "[x^(2*n+1)*y^k]%", "[x^(n+1)*y^k]%",
         "[x^(n-1)*y^k]%", "(2*n)![x^(2*n)*y^k]%", "(2*n+1)![x^(2*n+1)*y^k]%", "n!*k![x^n*y^k]%", "n!/k![x^n*y^k]%", "(n+1)![x^(n+1)*y^k]%",
         "[x^n*y^(2*k)]%", "n![x^n*y^(2*k)]%", "[x^n*y^(n-2*k)]%", "n![x^n*y^(n-2*k)]%", "[x^(3*n)*y^k]%", "(3*n)![x^(3*n)*y^k]%",
         "(4*n)![x^(4*n)*y^k]%", "[x^(2*n)*y^(2*k)]%", "(2*n)![x^(2*n)*y^(2*k)]%", "(2*n+1)![x^(2*n+1)*y^(2*k+1)]%", "n!*n![x^n*y^k]%"]
# The same if T(n,k) belongs to x^(n+k) y^k, because x y stands for y. That is for arrays, and for roots of series that start
# with a y. Also Sum T(n,k) x^(n-k) y^k
WITH_SUM = ["[x^(n+k)*y^k]%", "n!*k![x^(n+k)*y^k]%", "n![x^(n+k)*y^k]%", "k![x^(n+k)*y^k]%", "[x^n*y^k]%", "n![x^n*y^k]%",
            "(n-k)!*k![x^n*y^k]%", "(n+k)![x^(n+k)*y^k]%", "(n-k)![x^n*y^k]%", "k![x^n*y^k]%"]
# x y stands for x, for series that have x/y in them
WITH_FRACTIONS = ["[x^n*y^k]%", "n![x^n*y^k]%", "[x^n*y^(n+k)]%", "n![x^n*y^(n+k)]%"]


def ways(pair):
    """The formulas for T(n,k) that this can stand for"""
    try:
        letters = pair.letters()
    except (Unreadable, RecursionError):
        return []
    found = []
    likely = sorted(permutations(letters), key=lambda pair: ("zx".find(pair[0]) < 0, pair[0] in "ty"))
    for first, second in likely:
        both = times(name(first), name(second))
        for change, patterns in ((None, PLAIN), ((second, both), WITH_SUM), ((first, both), WITH_FRACTIONS)):
            try:
                texts = list(pair.text(first, second, change))
                if patterns is WITH_FRACTIONS and not any(has_fraction(made) for made in pair.text(first, second)):
                    continue
            except (Unreadable, RecursionError, ZeroDivisionError):
                continue
            if patterns is PLAIN and any("log(" in text for text in texts):
                patterns = [*patterns, "n!/(n-1)![x^n*y^k]%", "k!/(k-1)![x^n*y^k]%"]  # those of a logarithm are often c/n
            found += [pattern.replace("%", text) for text in texts for pattern in patterns]
    return found


def has_fraction(text):
    return "/y" in text or "/(" in text and "y" in text


def exact(pair, first, second, exponents, factor, n, k):
    """factor [first^a second^b] of the series, where the exponents and the factor have n and k in them"""
    writer = oeis_triangles.Writer({n: "n", k: "k"}, "@", {})
    above, below, inside = [], [], ONE
    pieces = [(above, part) for part in factors_of(factor[1] if factor[0] == "/" else factor)]
    pieces += [(below, part) for part in (factors_of(factor[2]) if factor[0] == "/" else [])]
    shifts = {exponents[0]: name(first), exponents[1]: name(second)}
    for side, part in pieces:
        if part[0] == "factorial":
            text = writer.plain(part[1])
            side.append((text if text in ("n", "k") else f"({text})") + "!")
        elif constant(part) is not None:
            inside = times(inside, part) if side is above else ("/", inside, part)
        elif part[0] == "^" and constant(part[1]) is not None and part[2] in shifts:  # 2^n x^n is (2x)^n
            letter = shifts[part[2]]
            value = part[1] if side is above else ("/", ONE, part[1])
            pair = Pair(replaced(replaced(pair.tree, letter, name("@")), name("@"), times(value, letter)), pair.definitions)
        else:
            raise Unreadable("a factor before a series")
    places = [writer.plain(exponent) for exponent in exponents]
    places = [place if re.fullmatch(r"\w+", place) else f"({place})" for place in places]
    before = "*".join(above or ["0!"] * bool(below)) + "".join(f"/{part}" for part in below)
    found = [f"{before}[x^{places[0]}*y^{places[1]}]{text}" for text in pair.text(first, second, factor=inside)]
    # the coefficients of the powers of x aren't always polynomials in y
    both = times(name(second), name(first))
    total = f"({places[0]}+{places[1]})"
    return found + [f"{before}[x^{total}*y^{places[1]}]{text}" for text in pair.text(first, second, (second, both), inside)]


# ---- the text of an entry ----

VARIABLE_WORD = re.compile(r"(?<![A-Za-z_^\\])(/ *)?([abcxyztuvwqs]{1,3}[A-Z]|[xyztuvwqs]{2,4})(?![A-Za-z_])(\^\d+)?")


def with_products(line):
    """The same with t*z*A^2 for tzA^2, and 1/(t*z) for 1/tz"""
    def change(match):
        divided, word, exponent = match[1] or "", match[2], match[3] or ""
        product = "*".join(word) + exponent
        return f"/({product})" if divided and line[match.end():match.end() + 1] != "(" else divided + product
    return VARIABLE_WORD.sub(change, line)


PAIR_OF_VARIABLES = re.compile(r"\b([A-Za-z]\w?)\( *([a-zA-Z]) *, *([a-zA-Z]) *\)")
ABOUT = re.compile(r"g\. ?f\b|generating function|satisf|expansion|series|Sum_|\b[A-Z]\w?\( ?[a-z] ?, ?[a-z] ?\) *=", re.IGNORECASE)
START = re.compile(r"[:=] *(?=[-(\[\w])|\b(?:of|is|are|by|in|has|with|to|for|expansion|function|satisfies|satisfy|equation|where|and|"
                   r"g\.f\.|G\.f\.|E\.g\.f\.|e\.g\.f\.|O\.g\.f\.|o\.g\.f\.|gf|GF) +(?=[-(\[\w])|^ *(?=[-(\[\w])")
EQUALS = re.compile(r"\s*=(?!=)\s*")


def sides_at(text):
    """The trees between the equal signs at the start of a text"""
    found = []
    text = text[:TOO_MUCH]
    while True:
        try:
            tree, rest = read(text)
        except (Unreadable, RecursionError):
            return found
        if match := EQUALS.match(rest):
            found.append(tree)
            text = rest[match.end():]
            continue
        if END.match(rest) or re.match(r"\s*[)\]]|\s+[a-z]{2,}", rest):
            found.append(tree)
        return found


def with_bare_products(tree, letters):
    """t*(1+t)^2 for t(1+t)^2, which reads like the square of a function"""
    def change(part):
        if part[0] == "^" and part[1][0] == "call" and part[1][1] in letters and len(part[1][2]) == 1:
            return ("*", name(part[1][1]), with_bare_products(("^", part[1][2][0], part[2]), letters))
        return None
    return changed(tree, change)


def with_unknown(tree, letter, variables):
    """The tree with the name of a series instead of G(t,z), and G(u) for G(t,u). Unreadable for others, such as G(t^2,z^2)"""
    def change(part):
        if part[0] == "^" and part[1][0] == "call" and part[1][1] == letter and len(part[1][2]) == 1 \
                and part[1][2][0] not in map(name, variables):
            return with_unknown(with_bare_products(part, letter), letter, variables)
        if part[0] != "call" or part[1] != letter:
            return None
        if len(part[2]) == 1:  # G(1-z), a product, or G(z), where t is left out
            return name(letter) if part[2][0] in map(name, variables) else ("*", name(letter), part[2][0])
        if part[2] in ([name(a) for a in variables], [name(a) for a in reversed(variables)]):
            return name(letter)
        raise Unreadable("the series at another place")
    return changed(tree, change)


def pairs_at(text, definitions, functions):
    """Each generating function in two variables that the start of a text gives, also by an equation"""
    trees = [with_bare_products(tree, set("xyztuvwq") - set(functions)) for tree in sides_at(text)]
    heads = [match for match in PAIR_OF_VARIABLES.finditer(text[:TOO_MUCH])]
    for i, tree in enumerate(trees):
        try:
            if tree[0] in ("name", NUMBER):
                raise Unreadable("no series")
            plain = without_conditions(with_known_functions(inlined(tree, functions)))
            pair = Pair(plain, definitions)
            pair.letters()
            yield pair
        except (Unreadable, RecursionError):
            pass
        if i == 0:
            continue
        # an equation: all names of one letter that could be the unknown series
        left, right = trees[i - 1], tree
        names = {found.rstrip("(") for side in (left, right) for found in free_names(side)}
        for letter in sorted(names - set(LETTERS.lower()) - set(definitions)):
            if not re.fullmatch(r"[A-Za-z]", letter) or letter in "eEI":
                continue
            variables = next(([match[2], match[3]] for match in heads if match[1] == letter), None)
            if not variables:
                variables = sorted(names & set(LETTERS.lower()))[:2]
            try:
                both = [with_known_functions(with_unknown(side, letter, variables)) for side in (left, right)]
                if both[0] == name(letter) and letter not in free_names(both[1]) or both[1] == both[0]:
                    continue
                pair = Pair(("compare", "=", *both), definitions, letter, ("1", "0"))
                pair.letters()
                yield pair
            except (Unreadable, RecursionError):
                continue


INDEX_FUNCTION = re.compile(r"\b([a-z])\(([ijkmn])\) *= *")
PRIMES = re.compile(r"\b([a-z])\(([ijkmn])\) (?:is|=|denotes) (?:the )?\2-th prime\b")


def index_functions(line):
    """{name: [Clause]} for "where h(i) = i*(i+1)/2" """
    found = {}
    for match in PRIMES.finditer(line):
        found[match[1]] = [oeis_triangles.Clause(match[1], [name(match[2])], None, ("call", "prime", [name(match[2])]))]
    for match in INDEX_FUNCTION.finditer(line):
        for body in sides_at(line[match.end():])[:1]:
            if match[1] not in found and free_names(body) <= {match[2]}:
                found[match[1]] = [oeis_triangles.Clause(match[1], [name(match[2])], None, body)]
    return found


def without_named(definitions, line):
    """The definitions without the names that the line uses for its variables, or for the series itself"""
    used = {letter for match in PAIR_OF_VARIABLES.finditer(line) for letter in match.groups()}
    return {key: tree for key, tree in definitions.items() if key not in used and key not in "xyztuvw"}


def in_text(facts, usual, functions):
    found = []
    joined = [*facts, *(f"{a} {b}" for a, b in zip(facts, facts[1:]) if re.match(r"\s*(?:where|with|and)\b", b))]
    for line in joined:
        if not ABOUT.search(line):
            continue
        line = with_products(line)
        definitions = without_named(definitions_of(line, usual), line)
        for match in list(START.finditer(line))[:MOST_STARTS]:
            for pair in pairs_at(line[match.end():], definitions, functions | index_functions(line)):
                found += ways(pair)
    return found


# ---- programs ----

EXPANSIONS = re.compile(r"\b(Series|SeriesCoefficient|series|taylor|mtaylor|coeftayl|polcoeff|polcoef|Vec|Vecrev|Ser|serlaplace|"
                        r"CoefficientList)\s*(?=[\[(])")
ASSIGNED = re.compile(r"(?:^|[;:,\n({\[])\s*([A-Za-z]\w*)\s*(?:\[[^\[\]]*\]|\([\w\s,]*\))?\s*:?=(?!=)\s*")
EXPONENTS = {"Coefficient", "polcoeff", "polcoef", "coeff", "coeftayl"}
PLACE = "zPair"  # a name for a coefficient in a program, with a number after it


def assigned_in(program):
    """{name: text} for the values that a program gives to names"""
    values = {}
    for match in ASSIGNED.finditer(program):
        value = parts(program[match.end():] + ";", ";:,\n)]}")[0]
        if 1 < len(value) < TOO_MUCH and value != match[1]:
            values.setdefault(match[1], value)
    return values


def with_assigned(text, values, depth=5):
    """The text with the values of the names in it, also inside of them"""
    for _ in range(depth):
        def change(match):
            return f"({values[match[0]]})" if match[0] in values else match[0]
        new = re.sub(r"(?<![\w'])[A-Za-z]\w*(?!\w)(?!\s*[(\[])", change, text)
        new = re.sub(r"(?<![\w'])([A-Za-z]\w*)\s*[(\[]\s*\w+\s*(?:,\s*\w+\s*)?[)\]]",
                     lambda match: f"({values[match[1]]})" if match[1] in values else match[0], new)
        if new == text or len(new) > TOO_MUCH * 4:
            break
        text = new
    return text


def pair_of(text, translate, functions):
    tree = in_one.readable(with_products(text), translate)
    return Pair(without_zeros(without_conditions(with_known_functions(inlined(tree, functions)))), {})


def without_zeros(tree):
    """x for x + x*0, which is what is left of x + x*O(x^n)"""
    tree = with_parts(tree, without_zeros)
    if tree[0] == "*" and ZERO in tree[1:]:
        return ZERO
    if tree[0] == "+" and ZERO in tree[1:]:
        return tree[1] if tree[2] == ZERO else tree[2]
    return tree[1] if tree[0] == "-" and tree[2] == ZERO else tree


def in_programs(program, translate, functions):
    """The ways to read what a program expands"""
    found = []
    program = re.sub(r"\n\s*", " ", program) if translate is not in_one.pari else program
    if translate is in_one.mathematica:
        program = re.sub(r"(?<=[\w)\]!])[ \t]+(?=[A-Za-z0-9(])", "*", program)
    values = assigned_in(program)
    for match in EXPANSIONS.finditer(program):
        try:
            inside = parts(program[match.end() + 1:end_of(program, match.end()) - 1])[0]
            if EXPANSIONS.match(inside.strip()):
                continue  # the inner one comes next
            found += ways(pair_of(with_assigned(inside, values), translate, functions))
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue
    return found


def simplified(tree):
    """The tree without factors 1"""
    return changed(tree, lambda part: times(part[1], part[2]) if part[0] == "*" else None)


def coefficients_in_definitions(program, translate, reads, functions):
    """Definitions such as T(n,k) = n!*polcoeff(polcoeff(exp(y*(exp(x)-1)), n, x), k, y)"""
    kept, found = [], []

    def change(function, arguments):
        if function == "SeriesCoefficient" and len(arguments) == 3:  # [f, {x, 0, n}, {y, 0, k}]
            bounds = [parts(argument.strip()[1:-1]) for argument in arguments[1:]]
            kept.append((arguments[0], [(bound[0], bound[2]) for bound in bounds]))
        elif function in EXPONENTS | {"SeriesCoefficient"} and len(arguments) >= 2:
            letter, exponent = None, arguments[1]
            if function in ("Coefficient", "coeff", "coeftayl") and len(arguments) == 3:
                letter, exponent = arguments[1], arguments[2]
            elif function == "SeriesCoefficient":
                letter, _, exponent = parts(arguments[1].strip()[1:-1])
            elif len(arguments) == 3:
                letter = arguments[2]
            inner = re.fullmatch(rf"\(*{PLACE}(\d+)\)*", arguments[0].strip())
            text, places = kept[int(inner[1])] if inner else (arguments[0], [])
            kept.append((text, [*places, (letter, exponent)]))
        else:
            return translate(function, arguments)
        return f"{PLACE}{len(kept) - 1}"

    for clause in reads(program, change):
        if len(clause.args) != 2 or not oeis_triangles.is_general(clause):
            continue
        try:
            body = without_conditions(clause.body)
            names = [part for part in free_names(body) if part.startswith(PLACE)]
            if len(names) != 1:
                continue
            text, places = kept[int(names[0][len(PLACE):])]
            if len(places) != 2:
                continue
            pair = pair_of(text, lambda *_: None, functions)
            letters = pair.letters()
            given = [letter and letter.strip() for letter, _ in places]
            if given[0] is None:
                given[0] = next(letter for letter in "xyz" if letter in letters and letter != given[1])
            if given[1] is None:
                given[1] = next(letter for letter in letters if letter != given[0])
            exponents = [in_one.readable(exponent, translate) for _, exponent in places]
            factor = simplified(replaced(body, name(names[0]), ONE))
            found += exact(pair, *given, exponents, factor, *(argument[1] for argument in clause.args))
        except (Unreadable, RecursionError, IndexError, ValueError, StopIteration, ZeroDivisionError):
            continue
    return found


# ---- recurrences for polynomials ----

class Term:
    """factor * p(n - back, x), or its derivative. With another series p, for those that are defined together"""

    def __init__(self, factor, series, back, derivatives):
        self.factor, self.series, self.back, self.derivatives = factor, series, back, derivatives


def terms_of(tree, sign=1):
    """The terms of a sum, with brackets multiplied out where there is a p in them. [(sign, factors, divisors)]"""
    if tree[0] in ("+", "-"):
        return terms_of(tree[1], sign) + terms_of(tree[2], sign if tree[0] == "+" else -sign)
    if tree[0] == "negative":
        return terms_of(tree[1], -sign)
    if tree[0] == "*":
        return [(a * b, left + right, below + under) for a, left, below in terms_of(tree[1], sign) for b, right, under in terms_of(tree[2])]
    if tree[0] == "/":
        return [(a, left, [*below, tree[2]]) for a, left, below in terms_of(tree[1], sign)]
    return [(sign, [tree], [])]


def linear_terms(body, names, n, x):
    """([Term], what has no p in it as a tree) for the right side of p(n,x) = ... Unreadable if it isn't linear"""
    found, rest = [], ZERO
    for sign, factors, divisors in terms_of(body):
        calls = [factor for factor in factors if factor[0] in ("call", "name") and factor[1].rstrip("'") in names]
        others = [factor for factor in factors if factor not in calls]
        factor = times(*others)
        for divisor in divisors:
            factor = "/", factor, divisor
        if sign < 0:
            factor = "negative", factor
        if any(set(names) & {found.rstrip("('") for found in free_names(part)} for part in [*others, *divisors]):
            raise Unreadable("a recurrence that isn't linear")
        if not calls:
            rest = factor if rest == ZERO else ("+", rest, factor)
            continue
        if len(calls) != 1 or calls[0][0] != "call":
            raise Unreadable("a recurrence that isn't linear")
        _, series, arguments = calls[0]
        places = [argument for argument in arguments if argument != name(x)]
        if len(places) != 1 or len(arguments) > 2:
            raise Unreadable("a polynomial at another place")
        back = polynomial(("-", name(n), places[0]), n)
        if back is None or len(back) > 1 or back[0].denominator != 1 or back[0] < 1:
            raise Unreadable("a polynomial that comes later")
        found.append(Term(factor, series.rstrip("'"), int(back[0]), series.count("'")))
    if not found:
        raise Unreadable("no recurrence")
    return found, rest


def entries_from(terms, rest, own, n, x, last=None):
    """The recurrence for T(n,k) that p(n,x) = ... gives, where p(n,x) is the sum of T(n,k) x^k, or of T(n,k) x^(n-last-k)"""
    writer = oeis_triangles.Writer({n: "n", "@k": "k"}, "@", {})
    k = name("@k") if last is None else ("-", ("-", name(n), (NUMBER, last)), name("@k"))
    pieces = []
    for term in terms:
        if term.series != own:
            raise Unreadable("more than one series")
        for exponent, factor in powers_in(term.factor, x):
            # x^a p^(d) has (k-a+d) (k-a+d-1) ... T(n-b,k-a+d) for x^k
            place = plus(plus(k, exponent, "-"), (NUMBER, term.derivatives))
            falling = [plus(place, (NUMBER, i), "-") if i else place for i in range(term.derivatives)]
            if last is not None:  # x^k is at n-last-k there, and at n-b-last-k in the earlier row
                place = "-", ("-", ("-", name(n), (NUMBER, term.back)), (NUMBER, last)), place
            entry = f"T(n-{term.back},{shifted(place, n, writer)})"
            before = times(factor, *falling)
            written = writer.plain(before)
            pieces.append(entry if before == ONE else f"{written}*{entry}" if re.fullmatch(r"\w+", written) else f"({written})*{entry}")
    for exponent, factor in powers_in(rest, x) if rest != ZERO else []:
        pieces.append(f"if({shifted(k, n, writer)}={shifted(exponent, n, writer)},{writer.plain(factor)},0)")
    text = "+".join(pieces)
    if not pieces or len(text) > LONGEST:
        raise Unreadable("too long")
    return text


def shifted(tree, n, writer):
    """k-2 for (n-1)-((n-(k))+1), so that the calculator sees how far back it goes"""
    at = [polynomial(replaced(replaced(tree, name("@k"), (NUMBER, a)), name(n), (NUMBER, b)), None)
          for a, b in ((0, 0), (1, 0), (0, 1), (2, 3))]
    if all(value and value[0].denominator == 1 for value in at):
        start, by_k, by_n = int(at[0][0]), int(at[1][0] - at[0][0]), int(at[2][0] - at[0][0])
        if at[3][0] == start + 2 * by_k + 3 * by_n and (by_k, by_n) in ((1, 0), (0, 0), (0, 1)):
            letter = "k" if by_k else "n" if by_n else ""
            return f"{letter}{start:+d}" if letter and start else letter or str(start)
    return writer.plain(tree)


def powers_in(tree, x):
    """[(exponent, factor)] for a sum of powers of x with other letters in the coefficients, and in the exponents"""
    found = {}  # {how the exponent is written: (exponent, factor)}, because calls in trees have lists in them
    for sign, factors, divisors in expanded(tree, x):
        exponent, others = ZERO, []
        for factor in factors:
            if factor == name(x):
                exponent = plus(exponent, ONE)
            elif x not in names_in(factor):
                others.append(factor)
            elif factor[0] == "^" and factor[1] == name(x) and x not in names_in(factor[2]):
                exponent = plus(exponent, factor[2])
            else:
                raise Unreadable("a factor that isn't a polynomial")
        if any(x in names_in(divisor) for divisor in divisors):
            raise Unreadable("a polynomial below a fraction")
        if (number := constant(exponent)) is not None:
            exponent = NUMBER, int(number)
        part = times(*others)
        for divisor in divisors:
            part = "/", part, divisor
        if sign < 0:
            part = "negative", part
        written = repr(exponent)
        found[written] = exponent, ("+", found[written][1], part) if written in found else part
    return list(found.values())


def expanded(tree, x):
    """terms_of, also with (1+x)^3 and x^2 multiplied out"""
    def change(part):
        if part[0] == "^" and x in names_in(part[1]):
            exponent = constant(part[2])
            if exponent is None and part[1] == name(x):
                return None
            if exponent is None or exponent.denominator != 1 or not 0 <= exponent <= 12:
                raise Unreadable("a power that isn't a number")
            return times(*[part[1]] * int(exponent))
        return None
    found = terms_of(changed(tree, change))
    if len(found) > 200:
        raise Unreadable("a polynomial that is too long")
    return found


def fraction_from(series, own, starts, n, x):
    """The generating function of p(n,x) for recurrences with constant coefficients: {name: ([Term], rest)}. starts has
    (index, tree) for the first polynomials of each series"""
    names = sorted(series, key=lambda letter: letter != own)
    if len(names) > 2 or n == "z":
        raise Unreadable("too many series")
    first = min(index for letter in names for index in starts[letter])
    z = name("@z")
    matrix, right = {}, {}
    for letter in names:
        terms, rest = series[letter]
        given = starts[letter]
        count = 0
        while first + count in given:
            count += 1
        reach = max(term.back for terms, _ in series.values() for term in terms)
        if not count or any(term.derivatives or n in names_in(term.factor) for term in terms) or count < reach:
            raise Unreadable("a recurrence that has n in it, or no start")
        known = {i: given[first + i] for i in range(count)}
        # P = sum of z^i p(first+i). For i >= count, p is what the recurrence says
        total = ZERO
        for i, tree in known.items():
            total = plus(total, product(tree, step(z, i)))
        for term in terms:  # what the recurrence would add for i < count
            for i in range(term.back, count):
                before = starts[term.series].get(first + i - term.back)
                if before is None:
                    raise Unreadable("no start")
                total = plus(total, product(term.factor, before, step(z, i)), "-")
        if rest != ZERO:
            total = plus(total, geometric(rest, n, first, count, z))
        right[letter] = total
        for term in terms:
            place = letter, term.series
            matrix[place] = plus(matrix.get(place, ZERO), product(term.factor, step(z, term.back)))

    def entry(row, column):  # of the matrix 1 - M
        inside = matrix.get((row, column), ZERO)
        return plus(ONE if row == column else ZERO, inside, "-")
    if len(names) == 1:
        tree = "/", right[own], entry(own, own)
    else:  # Cramer's rule
        a, b = names
        top = plus(product(right[a], entry(b, b)), product(right[b], entry(a, b)), "-")
        tree = "/", top, plus(product(entry(a, a), entry(b, b)), product(entry(a, b), entry(b, a)), "-")
    return times(step(z, first), tree)


def geometric(rest, n, first, count, z):
    """The sum of rest z^i for i = count, count+1, ..., where rest can have c^n in it"""
    total = ZERO
    for sign, factors, divisors in terms_of(rest):
        ratio, constant_part = ONE, []
        for factor in factors:
            if n not in names_in(factor):
                constant_part.append(factor)
                continue
            steps = polynomial(factor[2], n) if factor[0] == "^" and n not in names_in(factor[1]) else None
            if not steps or len(steps) != 2 or steps[1].denominator != 1 or steps[1] < 1:
                raise Unreadable("a rest that isn't a power")
            ratio = times(ratio, step(factor[1], int(steps[1])))
            least = steps[1] * (first + count) + steps[0]
            if least.denominator != 1 or least < 0:
                raise Unreadable("a rest that isn't a power")
            constant_part.append(step(factor[1], int(least)))
        if any(n in names_in(divisor) for divisor in divisors):
            raise Unreadable("a rest that isn't a power")
        tree = "/", product(*constant_part, step(z, count)), ("-", ONE, times(ratio, z))
        for divisor in divisors:
            tree = "/", tree, divisor
        total = plus(total, tree, "+" if sign > 0 else "-")
    return total


def x_of(clause, n):
    """The variable of the polynomials in p(n,x) = ... or p(n) = ..."""
    for argument in clause.args:
        if argument[0] == "name" and argument[1] != n:
            return argument[1]
    letters = [letter for letter in "xtyzqsuvw" if letter in names_in(clause.body)]
    if not letters:
        raise Unreadable("no variable")
    return letters[0]


def of_recurrences(clauses):
    """The formulas from the recurrences for polynomials among the clauses of an entry or a program"""
    found, by_name = [], {}
    clauses = [clause for clause in clauses if clause.name and 1 <= len(clause.args) <= 2]
    for clause in clauses:
        by_name.setdefault((clause.name, len(clause.args)), []).append(clause)
    general = {}
    for (letter, count), those in by_name.items():
        for clause in those:
            n = next((argument[1] for argument in clause.args if argument[0] == "name" and argument[1] in ("n", "m", "k", "i", "j")), None)
            if n and letter != n and any(uses(clause.body, other) for other, size in by_name if size == count):
                general.setdefault((letter, count), []).append((clause, n))
    names = [letter for letter, _ in general]
    for (letter, count), those in general.items():
        for clause, n in those[:3]:
            try:
                x = x_of(clause, n)
                body = without_conditions(with_known_functions(renamed(clause.body)))
                terms, rest = linear_terms(body, names, n, x)
            except (Unreadable, RecursionError):
                continue
            for last in (None, 0, 1):  # the rows can also start with the highest power
                try:
                    found.append(entries_from(terms, rest, letter, n, x, last))
                except (Unreadable, RecursionError, ZeroDivisionError):
                    pass
            try:
                together = {letter: (terms, rest)}
                for other in {term.series for term in terms} - {letter}:
                    second, _ = general[other, count][0]
                    together[other] = linear_terms(without_conditions(with_known_functions(second.body)), names, n, x)
                starts = {other: starts_of(by_name[other, count], n, x) for other in together}
                tree = fraction_from(together, letter, starts, n, x)
                pair = Pair(replaced(replaced(tree, name(x), name("y")), name("@z"), name("x")), {})
                for text in pair.text("x", "y"):
                    if len(text) <= LONGEST:
                        found += [f"[x^n*y^k]{text}", f"[x^n*y^(n-k)]{text}", f"[x^(n+1)*y^k]{text}", f"[x^(n-1)*y^k]{text}"]
            except (Unreadable, RecursionError, ZeroDivisionError, KeyError, ValueError):
                continue
    return found


def renamed(tree):
    """D(p(n-1,x),x) as p'(n-1,x)"""
    def change(part):
        if part[0] == "call" and part[1] in ("D", "diff", "deriv", "derivative", "d_dx") and part[2][0][0] == "call":
            inner = part[2][0]
            return "call", inner[1] + "'", inner[2]
        return None
    return changed(tree, change)


def uses(tree, letter):
    return tree[0] == "call" and tree[1].rstrip("'") == letter or any(uses(part, letter) for part in parts_of(tree))


def starts_of(clauses, n, x):
    """{0: tree} for p(0,x) = ..."""
    found = {}
    for clause in clauses:
        numbers = [constant(argument) for argument in clause.args if constant(argument) is not None]
        if len(numbers) == 1 and numbers[0].denominator == 1 and not free_names(clause.body) - {x}:
            found.setdefault(int(numbers[0]), clause.body)
    return found


def clauses_in_text(facts):
    clauses = []
    for line in facts:
        line = re.sub(r"(?<![\w)])(\d)([a-z])\b", r"\1*\2", line)
        line = re.sub(r"(?<![A-Za-z])x(?=[a-zA-Z]\()", "x*", line)  # xu(n-1,x)
        clauses += list(oeis_triangles.text_clauses(line))
        for match in re.finditer(r"\b([A-Za-z]\w?)\((\d+)(?:, ?([a-z]))?\) *= *", line):
            for part in sides_at(line[match.end():])[:1]:
                more = [name(match[3])] if match[3] else []
                clauses.append(oeis_triangles.Clause(match[1], [(NUMBER, int(match[2])), *more], None, part))
        for match in re.finditer(r"\b([A-Za-z]\w?)\((n), ?([a-z])\) *= *|\b([A-Za-z]\w?)\((n)\) *= *", line):
            for part in sides_at(line[match.end():])[:1]:
                letter, more = match[1] or match[4], [name(match[3])] if match[3] else []
                clauses.append(oeis_triangles.Clause(letter, [name("n"), *more], None, part))
    return clauses


# ---- everything together ----

def suggestions(text):
    """(layouts, formulas) for an entry in the OEIS format"""
    if oeis_triangles.NOT_PROVED.search(text):
        return [], []
    facts = [tidy(line) for line in split_lines(text, comments=True)[0]]
    usual = in_one.USUAL | named_series(facts)
    functions = functions_in(facts)
    stated = in_text(facts, usual, functions)
    recurrences = of_recurrences(clauses_in_text(facts))
    programs, exact_ones = [], []
    for reads, program in programs_of(text):
        translate = in_one.LANGUAGES[reads]
        try:
            if translate is in_one.pari:
                program = in_one.without_locals(program)
            clauses = list(reads(program, translate))
            recurrences += of_recurrences(clauses)
            known = {}
            for clause in clauses:
                known.setdefault(clause.name, []).append(clause)
            exact_ones += coefficients_in_definitions(program, translate, reads, known)
            programs += in_programs(program, translate, {})
        except (Unreadable, RecursionError, IndexError, ValueError):
            continue
    found = [made for made in dict.fromkeys(exact_ones + recurrences + stated + programs) if len(made) <= LONGEST]
    return oeis_triangles.layouts(text), in_one.with_other_sequences(found[:MOST_SUGGESTIONS])
