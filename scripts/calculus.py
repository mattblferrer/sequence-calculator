"""Constants that calculus gives, for oeis_constants.py: maxima and minima, the shortest segment through a point, and where a
line from the origin meets a curve at a right angle.

Each function gets a text, and gives trees of formula_trees.py and special_functions.py. An equation in them has "?" as its
start, which fit_constants replaces, or a number near the solution.
"""

import math
import re

from formula_trees import Unreadable, names_in, parts_of, read, read_whole, replaced, with_parts
from special_functions import about, call, number, over, plus, power, times, tree

X = "name", "x"


def minus(a, b):
    return tree("-", a, b)


def square(x):
    return power(x, 2)


def root(x):
    return call("sqrt", x)


SLOPES = {  # of the functions with one argument
    "sin": lambda x: call("cos", x), "cos": lambda x: ("negative", call("sin", x)),
    "tan": lambda x: over(1, square(call("cos", x))), "cot": lambda x: over(-1, square(call("sin", x))),
    "sec": lambda x: over(call("sin", x), square(call("cos", x))),
    "csc": lambda x: over(times(-1, call("cos", x)), square(call("sin", x))),
    "exp": lambda x: call("exp", x), "log": lambda x: over(1, x), "ln": lambda x: over(1, x),
    "sqrt": lambda x: over(1, times(2, root(x))),
    "sinh": lambda x: call("cosh", x), "cosh": lambda x: call("sinh", x), "tanh": lambda x: over(1, square(call("cosh", x))),
    "arcsin": lambda x: over(1, root(minus(1, square(x)))), "arccos": lambda x: over(-1, root(minus(1, square(x)))),
    "arctan": lambda x: over(1, plus(1, square(x))),
}


def derivative(f, x):
    """f' as a tree, where x is the name of the variable"""
    if x not in names_in(f):
        return number(0)
    kind, parts = f[0], parts_of(f)
    if kind == "name":
        return number(1)
    if kind == "call" and f[1] in SLOPES and len(parts) == 1:
        return product(SLOPES[f[1]](parts[0]), derivative(parts[0], x))
    if kind not in ("negative", "+", "-", "*", "/", "^"):
        raise Unreadable("the slope of a function that isn't known")
    slopes = [derivative(part, x) for part in parts]
    if kind == "negative":
        return "negative", slopes[0]
    if kind in ("+", "-"):
        return total(kind, *slopes)
    a, b = parts
    if kind == "*":
        return total("+", product(slopes[0], b), product(a, slopes[1]))
    if kind == "/":
        return total("-", product(slopes[0], over(1, b)), product(slopes[1], over(a, square(b))))
    if x not in names_in(b):
        return product(product(b, power(a, minus(b, 1))), slopes[0])
    # (a^b)' = a^b (b log(a))'
    return product(f, derivative(times(b, call("log", a)), x))


ZERO, ONE = number(0), number(1)


def product(a, b):
    return ZERO if ZERO in (a, b) else b if a == ONE else a if b == ONE else times(a, b)


def total(sign, a, b):
    return a if b == ZERO else (b if sign == "+" else ("negative", b)) if a == ZERO else tree(sign, a, b)


# ---- maxima and minima ----

EXTREME = re.compile(r"\b(?:(?:maxim|minim)(?:um|al)(?: value)? of|(?:maxim|minim)i[sz]es)"
                     r"(?: (?:the|function|expression|an?))* +(?:\w+\((?P<variable>\w)\) ?=(?!=) ?)?(?=[\w(])", re.IGNORECASE)
FUNCTION = re.compile(r"\b([a-z])\(([a-z])\) ?=(?!=) ?")


def with_function(f, name, variable, body):
    """f with every name(argument) written out"""
    f = with_parts(f, lambda part: with_function(part, name, variable, body))
    if f[0] == "call" and f[1] == name and len(f[2]) == 1:
        return replaced(body, ("name", variable), f[2][0])
    return f


def extremes(line):
    """Where a function has its maximum or minimum, and its value there"""
    for match in EXTREME.finditer(line):
        try:
            f = read_whole(line[match.end():])[0]
            for function in FUNCTION.finditer(line, match.end()):
                f = with_function(f, function[1], function[2], read_whole(line[function.end():])[0])
            letters = {name for name in names_in(f) if len(name) == 1 and name not in ("e", "E")}
            x = match["variable"] or (letters.pop() if len(letters) == 1 else "x")
            place = "solve", derivative(f, x), x, "?"
            yield place
            yield replaced(f, ("name", x), place)
        except (Unreadable, RecursionError):
            pass


# ---- a line through the origin that is perpendicular to a curve ----

PERPENDICULAR = re.compile(r"\bcurve y ?= ?(?=\S.*\borthogonally)")


def perpendiculars(line):
    """For the point (x, f(x)) where the tangent is perpendicular to the line from (0, 0): its x, its y, the slope f(x)/x of
    that line, and its length"""
    if match := PERPENDICULAR.search(line):
        try:
            f = read(line[match.end():])[0]
            x = "solve", total("+", X, product(f, derivative(f, "x"))), "x", "?"
        except (Unreadable, RecursionError):
            return
        y = replaced(f, X, x)
        yield from (x, y, over(y, x), root(plus(square(x), square(y))))


# ---- the shortest segment through a point between the two sides of an angle ----

U = "name", "u"


def shortest(sine, cosine, to_first, to_second):
    """(its length, the cotangent of its angle with the first side), for a point with these distances from the sides of an
    angle that has this sine and cosine.

    If the segment makes the angle t with the first side, and u = cot(t), then its parts up to the point are to_first / sin(t)
    and to_second / sin(t + angle), so the length is sqrt(1 + u^2) (to_first + to_second / (sine u + cosine)).
    """
    second = times(sine, U) if cosine == ZERO else plus(times(sine, U), cosine)  # sin(t + angle) / sin(t)
    if sine == ONE:
        second = replaced(second, times(sine, U), U)
    length = times(root(plus(1, square(U))), plus(to_first, over(to_second, second)))
    # its slope is 0, times sqrt(1 + u^2) second^2
    equation = minus(times(U, plus(times(to_first, square(second)), times(to_second, second))),
                     times(plus(1, square(U)), product(to_second, sine)))
    s, c, p, q = (about(value) for value in (sine, cosine, to_first, to_second))
    if None in (s, c, p, q) or not (s > 0 and p > 0 and q > 0):
        raise Unreadable("a segment with numbers that aren't known")

    def at(angle):
        return p / math.sin(angle) + q / math.sin(angle + math.atan2(s, c))

    low, high = 1e-9, math.pi - math.atan2(s, c) - 1e-9  # it has one minimum
    for _ in range(200):
        a, b = low + (high - low) / 3, high - (high - low) / 3
        low, high = (low, b) if at(a) < at(b) else (a, high)
    u = "solve", equation, "u", f"{1 / math.tan(low):.6f}"
    return replaced(length, U, u), u


def numbers(text, names):
    """[a, b, c] from "3,4,5" """
    found = read(f"list({text})")[0][2]
    for name, value in names.items():
        found = [replaced(part, ("name", name), value) for part in found]
    return found


AXIS = re.compile(r"\bfrom (?:the )?(?:positive )?x axis through \((?P<point>.*?)\) to "
                  r"(?:(?:the )?y axis|the line y ?= ?(?P<slope>\d*)\*?x(?P<half>/2)?\b)")
TRIANGLES = [re.compile(pattern) for pattern in (
    r"\(a,b,c\) ?= ?\((.*?)\)(?=\.|,? (?:where|and)\b|$)", r"\bof (?:the |an? )?(\S+,\S+,\S+) right triangle",
    r"\bsidelengths ([^ (]+,[^ ]+,[^ ]+?)\.?$")]


def segments(line, names):
    """The shortest segment through a point from the x axis to a line, or through the centroid or incenter from side to side
    of a right triangle, and "Philo sums", the sum of these three divided by a + b + c"""
    try:
        if match := AXIS.search(line):
            x, y = numbers(match["point"], names)
            sine, cosine, distance = number(1), number(0), x
            if match["slope"] is not None:
                m = over(match["slope"] and int(match["slope"]) or 1, 2 if match["half"] else 1)
                size = root(plus(1, square(m)))
                sine, cosine, distance = over(m, size), over(1, size), over(minus(times(m, x), y), size)
            length, u = shortest(sine, cosine, y, distance)
            yield from (length, plus(x, times(u, y)))
        center = re.search(r"centroid|incenter", line)
        if center and (match := next(filter(None, (pattern.search(line) for pattern in TRIANGLES)), None)):
            a, b, c = numbers(match[1], names)
            around = plus(a, b, c)
            if center[0] == "incenter":
                to_a = to_b = to_c = over(times(a, b), around)
            else:  # a third of the height
                to_a, to_b, to_c = over(b, 3), over(a, 3), over(times(a, b), times(3, c))
            lengths = [shortest(over(a, c), over(b, c), to_b, to_c)[0], shortest(over(b, c), over(a, c), to_a, to_c)[0],
                       shortest(number(1), number(0), to_a, to_b)[0]]
            yield from (over(plus(*lengths), around), *lengths) if "Philo" in line else lengths
    except (Unreadable, RecursionError, ValueError, TypeError):
        pass
