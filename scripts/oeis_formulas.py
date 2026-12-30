"""Reads formulas from OEIS entries, and how sure the OEIS is about them. For recurrences.py.

A linear recurrence is used if the OEIS lists it as a fact. If the entry only conjectures it, best_row looks for another
way to compute the sequence, in this order:

1. The entry confirms the conjecture, as in "conjectured (correctly) by ...". Then the recurrence is fine after all.
2. A formula for a(n) that is stated as a fact. src/native/formulas.cpp evaluates it.
3. A generating function or recurrence that is stated as a fact, but only if the conjecture is of the other kind. A
   claim that one line calls a conjecture isn't a fact because another line leaves that out. In the name of the
   sequence it is the definition, so there it always counts.

Whatever is chosen has to give all known terms: those in the entry and in the b-file. If there is nothing, the
recurrence is used as "unproven".

The entries are data, and never run as code: tokens_of only lets numbers, operators and the names listed here through.
"""

import re
from fractions import Fraction
from math import comb

SPARE = 5  # how many terms a formula has to give correctly, at the very least


def enough(given, terms):
    """Is a formula tested well enough, if this many of the known terms are given and it gives all others?

    Some start late: the sums of at most 8 cubes are all numbers except 23 and 239. But if one only fits the end of a
    long list, that can be luck, so it has to give at least as many terms as come before, beyond the first 100."""
    return len(terms) - given >= max(SPARE, given if given > 100 else 0)

DOUBT = re.compile(r"\b(conjectur|empiric|apparent|appears|seems|suggest)", re.IGNORECASE)
CONFIRMED = re.compile(r"\b(correct|correctly|verified|proof|proofs|prove|proved|proven|proves|confirms?|confirmed|true"
                       r"|follows?( \w+)? from)\b", re.IGNORECASE)
DENIED = re.compile(r"\b(wrong|incorrect|false|disproved|unproven|not (yet )?(\w+ )?"
                    r"(correct|true|proven|proved|verified)|if (correct|true)|no proof|counterexample"
                    r"|appears? to (be|hold) (correct|true))\b", re.IGNORECASE)
# Checking many terms isn't a proof, and neither is what follows from the conjecture.
ONLY_EVIDENCE = re.compile(r"probably|more terms|at least (until|up to|for)|up to n|b-file|by extension|comput"
                           r"|first [\d,]+ terms|checked"
                           r"|(derived|deduced|follows?|\() ?from (the )?(above |conjectured |empirical )*"
                           r"(o?\.?g\.f|conjecture|recurrence|formula)", re.IGNORECASE)
KINDS = {
    "recurrence": re.compile(r"a\(n\) *= *[^;.]*a\(n *- *\d+\)|recurrence|signature", re.IGNORECASE),
    "series": re.compile(r"\bg\. ?f\.|generating function", re.IGNORECASE),
}
HAVE_PROOF = re.compile(r"\b(I|we) (now )?have a proof\b|[\[(]proved\b", re.IGNORECASE)
# These say which conjecture they mean only if the entry has no other one.
RIGHT = r"(all |both |indeed )?(correct|true|proven|proved|confirmed|verified)"
THE_CONJECTURE = re.compile(rf"\b(the|these|this|both|\S+'s) conjectures?( by \S+)? (is|are|was|were) {RIGHT}\b"
                            rf"|^\W*conjectures? (is |are |was |were )?{RIGHT}\b"
                            rf"|^\W*(the |these |both |all )?(formulas?|recurrence|gf) (is |are |was |were )?{RIGHT}\b"
                            r"|\b(confirms?|proves?|proving) (the|\S+'s?) (conjectures?|gf|recurrence)\b"
                            r"|^Conjectures? (from|by) .*(verified|proved|confirmed) by ", re.IGNORECASE)
# As in "it would not be difficult to prove that ...". Lowercase only, because May is also a month.
HYPOTHETICAL = re.compile(r"\b(would|should|could|might|may|presumably|hopefully|to prove that|remains to"
                          r"|[Ii]f the (conjectured|empirical)|[Cc]an (any|some)one)\b")
AS_A_TOOL = re.compile(r"\b(from|using|via) the g\. ?f\.", re.IGNORECASE)  # "[Proved from the g.f.]"
ABOUT_ANY_FORMULA = re.compile(r"above|empirical|formula", re.IGNORECASE)


# ---- which lines are conjectures ----

def split_lines(text, comments=False):
    """(facts, doubts, notes): the lines with names and formulas, and also comments if asked, that state something, those
    that conjecture it, and all lines that say more about a conjecture."""
    facts, doubts, notes, in_block = [], [], [], False
    for line in text.splitlines():
        if line[:2] not in ("%N", "%C", "%F", "%H"):
            continue
        body = line[11:]
        doubt = bool(DOUBT.search(body))
        if "(Start)" in body:  # "Conjectures from ...: (Start)" goes for all lines up to "(End)"
            in_block = doubt
        if CONFIRMED.search(body) or DENIED.search(body):
            notes.append(line)
        if doubt or in_block:
            # titles of papers have these words too, so of the links, only the one with the signature counts
            if line[1] != "H" or "signature" in body:
                doubts.append(body)
        elif line[1] == "N" or line[1] in ("FC" if comments else "F") and not ONLY_EVIDENCE.search(body):
            facts.append(body)
        if "(End)" in body:
            in_block = False
    return facts, doubts, notes


def conjectured_kinds(doubts):
    return {kind for kind, pattern in KINDS.items() if any(pattern.search(line) for line in doubts)}


def is_confirmed(doubts, notes):
    """Does a line say that the conjecture is right? One that denies it counts more."""
    confirmed = False
    said = {line[11:] for line in notes}
    only_formulas = all(any(pattern.search(line) for pattern in KINDS.values()) or line in said
                        or re.search(r"\ba\(n\) *=", line)
                        or "(Start)" in line or line.strip() == "(End)" for line in doubts)
    for line in notes:
        body = AS_A_TOOL.sub("", line[11:])
        about = any(pattern.search(body) for pattern in KINDS.values())
        if line[1] != "H":
            about = about or ABOUT_ANY_FORMULA.search(body)
        if about and DENIED.search(body):
            return False
        # "[Proved ...]" is about what comes before it
        if (proof := HAVE_PROOF.search(body)) and any(p.search(body[:proof.start()]) for p in KINDS.values()):
            confirmed = True
        if ONLY_EVIDENCE.search(body):
            continue
        body = re.sub(r"\bg\. ?f\.", "gf", body, flags=re.IGNORECASE)  # its dots don't end a sentence
        body = ". ".join(sentence for sentence in body.split(". ") if not HYPOTHETICAL.search(sentence))
        confirmed = confirmed or bool(about and DOUBT.search(body) and CONFIRMED.search(body))
        confirmed = confirmed or bool(only_formulas and THE_CONJECTURE.search(body))
        confirmed = confirmed or bool(re.search(r"\babove\b[^.:;]{0,60}\b(is|are|was|were)\b[^.]{0,20}"
                                                r"\b(correct|true|proven|proved|verified|confirmed)\b", body))
    return confirmed


# ---- reading an expression ----

TOKEN = re.compile(r"\s*(\d+|Fibonacci|Lucas|floor|binomial|A000045|A000032|mod\b|[FLCnxz]\b|[-+*/^(),])")
NAMES = {"Fibonacci": "F", "A000045": "F", "Lucas": "L", "A000032": "L", "C": "binomial", "mod": "%"}
FUNCTIONS = {"F", "L", "floor", "binomial"}
END = re.compile(r"\s*($|[.;=\[]|, |- _|for\b|if n\b|with\b|where\b|\((?!\d|n))", re.IGNORECASE)


def tokens_of(text, variables):
    """The longest start of the text that can be an expression, and the text after it."""
    tokens, at, depth = [], 0, 0
    best = (None, text)
    while match := TOKEN.match(text, at):
        token = NAMES.get(match[1], match[1])
        if token in set("nxz") - set(variables) or token in FUNCTIONS and "n" not in variables:
            break
        ends_value = bool(tokens) and (tokens[-1].isdigit() or tokens[-1] in (")", "n", "x", "z"))
        if token in FUNCTIONS and not text[match.end():].lstrip().startswith("("):
            break
        if ends_value and (token.isdigit() or token in FUNCTIONS or token in ("(", "n", "x", "z")):
            if token == "(" and tokens[-1] in ("n", "x", "z") and "n" in variables:
                break  # "n (see ...)"
            tokens.append("*")  # 2x and (1-x)(1-2x)
        depth += (token == "(") - (token == ")")
        if depth < 0:
            break
        tokens.append(token)
        at = match.end()
        if depth == 0 and (token.isdigit() or token in (")", "n", "x", "z")) and END.match(text, at):
            best = (list(tokens), text[at:])
    return best


class Value(Fraction):
    """A fraction for the formulas in n. Unlike with Fraction, a power is a fraction or an error, but never a float."""

    def __pow__(self, exponent):
        if Fraction(exponent).denominator != 1 or abs(exponent) > 5000:
            raise ArithmeticError("not a power that a formula of a slowly growing sequence would have")
        return Value(Fraction(self) ** int(exponent))

    def __mod__(self, other):
        return Value(Fraction(self) % Fraction(other))


for name_ in ("__add__", "__radd__", "__sub__", "__rsub__", "__mul__", "__rmul__", "__truediv__", "__neg__"):
    setattr(Value, name_, (lambda operation: lambda *x: Value(operation(*x)))(getattr(Fraction, name_)))


def whole(x):
    if Fraction(x).denominator != 1:
        raise ArithmeticError("not a whole number")
    return int(x)


def fibonacci_like(a, b):
    def value(x):
        n = whole(x)
        if abs(n) > 5000:
            raise ArithmeticError("too far")
        first, second = a, b
        for _ in range(abs(n)):
            first, second = (second, first + second) if n > 0 else (second - first, first)
        return Value(first)
    return value


def binomial(n, k):
    n, k = whole(n), whole(k)
    return Value(comb(n, k) if 0 <= k <= n else 0)


def evaluator(formula):
    """a(n) as a Python function, for a formula as in web/data/tables."""
    pieces = []
    for piece in formula.split("|"):
        if not re.fullmatch(r"(\d+|floor|binomial|[FLn%]|[-+*/^(),])+", piece):
            raise ValueError(f"unexpected text in the formula {piece}")
        source = re.sub(r"\d+", r"Value(\g<0>)", piece).replace("^", "**")
        pieces.append(compile(source, "formula", "eval"))
    names = {"__builtins__": {}, "Value": Value, "F": fibonacci_like(0, 1), "L": fibonacci_like(2, 1),
             "floor": lambda x: Value(Fraction(x).__floor__()), "binomial": binomial}
    return lambda n: whole(eval(pieces[n % len(pieces)], names, {"n": Value(n)}))


# ---- formulas for a(n) ----

def holds_from(rest, offset):
    """The first n that a formula is meant for, from the words after it."""
    match = re.match(r"[^.;=]{0,12}\bn *(>=|>) *(-?\d+)", rest)
    return max(offset, int(match[2]) + (match[1] == ">")) if match else offset


def gives(value, terms, offset, start):
    if not enough(start - offset, terms):
        return False
    try:
        return all(value(n) == terms[n - offset] for n in range(start, offset + len(terms)))
    except (ArithmeticError, ValueError, TypeError):  # a TypeError is a wrong number of arguments
        return False


def find_formula(facts, terms, offset):
    """(first n, formula) of one that gives all terms from there on, or None."""
    for line in facts:
        for match in re.finditer(r"\ba\(n\) *(?==)", line):
            for part in re.finditer(r"= *", line[match.end():]):
                tokens, rest = tokens_of(line[match.end() + part.end():], "n")
                if not tokens:  # a(n) = A000217(n) = n*(n+1)/2 has something readable further on
                    continue
                formula, start = "".join(tokens), holds_from(rest, offset)
                try:
                    if gives(evaluator(formula), terms, offset, start):
                        return start, formula
                except (SyntaxError, ValueError):
                    pass
    return None


# ---- generating functions and recurrences ----

class Quotient:
    """A quotient of two polynomials in x, as lists of coefficients."""

    def __init__(self, top, bottom=(1,)):
        self.top, self.bottom = list(top), list(bottom)

    @staticmethod
    def product(a, b):
        result = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                result[i + j] += x * y
        return result

    @staticmethod
    def sum(a, b, sign=1):
        size = max(len(a), len(b))
        return [x + sign * y for x, y in zip(a + [0] * (size - len(a)), b + [0] * (size - len(b)))]

    def __add__(self, other, sign=1):
        return Quotient(self.sum(self.product(self.top, other.bottom), self.product(other.top, self.bottom), sign),
                        self.product(self.bottom, other.bottom))

    def __sub__(self, other):
        return self.__add__(other, -1)

    def __neg__(self):
        return Quotient([-c for c in self.top], self.bottom)

    def __mul__(self, other):
        return Quotient(self.product(self.top, other.top), self.product(self.bottom, other.bottom))

    def __truediv__(self, other):
        return Quotient(self.product(self.top, other.bottom), self.product(self.bottom, other.top))

    def __pow__(self, exponent):
        if any(exponent.top[1:]) or exponent.bottom != [1] or not 0 <= exponent.top[0] <= 200:
            raise ArithmeticError("not a power with a small number")
        result = Quotient([1])
        for _ in range(exponent.top[0]):
            result = result * self
        return result


def trimmed(polynomial):
    while polynomial and polynomial[-1] == 0:
        polynomial = polynomial[:-1]
    return polynomial


def recurrence_of(quotient):
    """(coefficients, the power of x from which on they hold), or None"""
    top, bottom = trimmed(quotient.top), trimmed(quotient.bottom)
    while top and bottom and top[0] == bottom[0] == 0:
        top, bottom = top[1:], bottom[1:]
    if len(bottom) < 2 or abs(bottom[0]) != 1:
        return None
    return [-c * bottom[0] for c in bottom[1:]], len(top)


def terms_needed(coefficients, terms):
    """How many of the first terms have to be given, so that the recurrence gives all the others."""
    k = len(coefficients)
    for i in range(len(terms) - 1, k - 1, -1):
        if terms[i] != sum(c * terms[i - j] for j, c in enumerate(coefficients, 1)):
            return i + 1
    return k


def series_terms(quotient, count):
    """The first coefficients of the power series; the constant term of the denominator is 1 or -1."""
    top, bottom, result = quotient.top, quotient.bottom, []
    for i in range(count):
        earlier = sum(bottom[j] * result[i - j] for j in range(1, min(i, len(bottom) - 1) + 1))
        result.append(((top[i] if i < len(top) else 0) - earlier) * bottom[0])
    return result


def find_series(facts, terms, offset):
    """(coefficients, number of first terms) of a rational generating function that gives all terms, or None."""
    for line in facts:
        for match in re.finditer(r"\bG\. ?f\.:? *(?:A\(x\) *)?=? *|^Expansion of (?:g\.f\.:? *)?", line, re.IGNORECASE):
            if re.search(r"(e\.|l\.|dirichlet |exponential )$", line[:match.start()], re.IGNORECASE):
                continue
            tokens, _ = tokens_of(line[match.end():], "xz")
            if not tokens:
                continue
            source = re.sub(r"\b\d+\b", r"Quotient([\g<0>])", "".join(tokens)).replace("^", "**").replace("z", "x")
            try:
                quotient = eval(source, {"__builtins__": {}, "Quotient": Quotient, "x": Quotient([0, 1])})
            except (ArithmeticError, SyntaxError, TypeError):
                continue
            found = recurrence_of(quotient)
            if not found or quotient.bottom[0] not in (1, -1):
                continue
            coefficients, start = found
            for shift in {max(offset, 0), 0}:  # x^n goes with a(n), or x^0 with the first term
                if series_terms(quotient, shift + len(terms))[shift:] == terms:
                    given = max(start - shift, len(coefficients))
                    if enough(given, terms):
                        return coefficients, given
    return None


def find_recurrence(facts, terms, offset):
    """The same for a recurrence, such as a(n) = 2*a(n-1) - a(n-3)."""
    term = r"([-+]?) *(\d*) *\*? *a\(n *- *(\d+)\)"
    for line in facts:
        for match in re.finditer(rf"\ba\(n\) *= *((?:{term} *)+)", line):
            rest = line[match.end():]
            parts = re.findall(term, match[1])
            if not END.match(rest) or max(int(j) for _, _, j in parts) > 200:
                continue
            coefficients = [0] * max(int(j) for _, _, j in parts)
            for sign, number, j in parts:
                coefficients[int(j) - 1] += int(sign + (number or "1"))
            given = max(terms_needed(coefficients, terms), holds_from(rest, offset) - offset)
            if enough(given, terms):
                return coefficients, given
    return None


# ---- the choice ----

def numbers(values):
    return " ".join(map(str, values))


# The columns of web/data/tables after the offset: kind, status, coefficients, first terms, formula

def recurrence_row(status, coefficients, first):
    return "recurrence", status, numbers(coefficients), numbers(first), ""


def formula_row(first, formula):
    return "formula", "", "", numbers(first), formula


def best_row(text, coefficients, terms, offset):
    """(why, the row in web/data/tables after the offset). coefficients: the recurrence of the entry, which fits."""
    given = terms_needed(coefficients, terms)
    listed = recurrence_row("proven", coefficients, terms[:given])
    facts, doubts, notes = split_lines(text)
    name = [line[11:] for line in text.splitlines() if line.startswith("%N") and line[11:] in facts]
    conjectured = conjectured_kinds(doubts)
    if not conjectured:
        return "listed as a fact", listed
    if is_confirmed(doubts, notes):
        return "conjecture confirmed", listed
    if found := find_formula(facts, terms, offset):
        start, formula = found
        return "another formula", formula_row(terms[:start - offset], formula)
    for kind, find in (("series", find_series), ("recurrence", find_recurrence)):
        if found := find(name if kind in conjectured else facts, terms, offset):
            return f"another {kind}", recurrence_row("proven", found[0], terms[:found[1]])
    return "unproven", recurrence_row("unproven", coefficients, terms[:given])
