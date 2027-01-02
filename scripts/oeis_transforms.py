"""Reads how a sequence is made from others in its OEIS entry, and writes that as src/native/transforms.cpp wants it.

suggestions(text) gives what an entry states as a fact: transforms in words, such as sums(A000203) for "Partial sums of
A000203", and formulas with terms of others, such as "a(n) = A000203(n) - n". The program fit_formula then checks which of
them gives the terms.

The entries are data, and never run as code: each pattern below stands for one transform, and only numbers and A-numbers
are copied.
"""

import re

import oeis_closed_forms
import oeis_mathematica
import oeis_pari
import oeis_pari_lists
from oeis_formulas import split_lines

WORDS = {"first": 1, "second": 2, "third": 3, "fourth": 4, "fifth": 5, "sixth": 6, "seventh": 7, "eighth": 8, "1st": 1,
         "2nd": 2, "3rd": 3, "4th": 4, "5th": 5, "6th": 6, "7th": 7, "8th": 8, "bi": 2, "tri": 3, "quadri": 4, "penta": 5}
ORDER = r"(first|second|third|fourth|fifth|sixth|seventh|eighth|[1-8](?:st|nd|rd|th))"
OF = r" (?:of|for) (?:the )?(?:terms of |sequence )?"
A = r"(A\d{6})"


def number(word):
    return WORDS.get(word.lower()) or int(word)


# A sequence, or its Dirichlet inverse, with what it is in brackets: "A349348 (Dirichlet inverse of A252463)"
B = r"((?:the )?(?:Dirichlet inverse of (?:the )?)?A\d{6})(?:\(\w\))?(?: \([^()]*\))?"
MOEBIUS = r"M(?:oe|ö|o)bius"
NAMED = r"(?:the )?(?:[^(),;.:]+ \()?(A\d{6})\)?"  # also "cototient (A051953)"


# "Number of divisors of A175050(n)" is a function of the terms
FUNCTIONS = [(re.compile(rf"(?:the )?(?:{words}) (?:of|in|dividing) (?:the )?(?:[a-z ]+ \(?)?{A}\b(?!\((?!n\)))", re.IGNORECASE), id)
             for words, id in [
    (r"number of (?:positive )?divisors", "A000005"), (r"sum of (?:the )?(?:positive )?divisors|sigma", "A000203"),
    (r"number of distinct prime (?:factors|divisors)|number of primes", "A001221"),
    (r"number of prime (?:factors|divisors)", "A001222"),
    (r"(?:sum of )?(?:the )?distinct prime factors", "A008472"), (r"sum of (?:the )?prime factors", "A001414"),
    (r"(?:greatest|largest|greater|larger) prime (?:factor|divisor)", "A006530"),
    (r"(?:smallest|least|lesser|smaller) prime (?:factor|divisor)", "A020639"),
    (r"(?:Euler )?(?:phi|totient)(?: function)?", "A000010"), (r"M(?:oe|ö|o)bius(?: function)?", "A008683"),
    (r"(?:squarefree kernel|radical)", "A007947")]]
COMPOSED = re.compile(r"\b(A\d{6})\((A\d{6})\)")  # also "indexed by prime signatures: A050370(A025487)"


def functions_in(line):
    line = START.sub("", line.strip(), count=1)
    found = [f"{id}({match[1]}(n))" for pattern, id in FUNCTIONS if (match := pattern.match(line))]
    return found + [f"{outer}({inner}(n))" for outer, inner in COMPOSED.findall(line)]


def factor(text):
    id = text[-7:]
    return f"inverse_dirichlet({id})" if "inverse" in text.lower() else id


def sections(text, k):
    return [f"every({text},{k},{start})" for start in range(k)]


# (what the line says, what that means). A line has to match as a whole, except for a remark after it.
PATTERNS = [(re.compile(pattern, re.IGNORECASE), meaning) for pattern, meaning in [
    (rf"(?:sequence of )?partial sums{OF}{A}", lambda m: [f"sums({m[1]})"]),
    (rf"partial products{OF}{A}", lambda m: [f"products({m[1]})"]),
    (rf"(?:sequence of )?differences{OF}{A}", lambda m: [f"differences({m[1]},1)"]),
    (rf"{ORDER} differences?{OF}{A}", lambda m: [f"differences({m[2]},{number(m[1])})"]),
    (rf"(?:convolution|convolve)(?: of)? {A} with itself", lambda m: [f"convolution({m[1]},{m[1]})"]),
    (rf"self-convolution{OF}{A}", lambda m: [f"convolution({m[1]},{m[1]})"]),
    (rf"convolution of (?:sequences )?{A} (?:and|with) {A}", lambda m: [f"convolution({m[1]},{m[2]})"]),
    (rf"convolution inverse{OF}{A}", lambda m: [f"inverse_convolution({m[1]})"]),
    (rf"(bi|tri|quadri|penta)section{OF}{A}", lambda m: sections(m[2], number(m[1]))),
    (rf"boustrophedon transform{OF}{A}", lambda m: [f"boustrophedon({m[1]})"]),
    (rf"binomial transform{OF}{A}", lambda m: [f"binomial_transform({m[1]})"]),
    (rf"inverse binomial transform{OF}{A}", lambda m: [f"inverse_binomial_transform({m[1]})"]),
    (rf"second binomial transform{OF}{A}", lambda m: [f"binomial_transform(binomial_transform({m[1]}))"]),
    (rf"(?:position|index) of (?:the )?n-th (-?\d+)(?:'?s)? in (?:the )?(?:[^()]+ (?:at|in|of) )?{A}", lambda m: [f"positions({m[2]},{m[1]})"]),
    (rf"(?:positions|indices) of (-?\d+)(?:'?s)? in \{{{A}\(n\)\s*:\s*n\s*>\s*0\}}", lambda m: [f"positions({m[2]},{m[1]})"]),
    (rf"(?:positions|indices) of (-?\d+)(?:'?s)? (?:in|on) (?:the )?(?:[^()]+ (?:at|in|of|defined in) )?{A}", lambda m: [f"positions({m[2]},{m[1]})"]),
    (rf"(?:numbers|integers|indices) (\w)(?: such that| for which|:) {A}\((\w)\) = (-?\d+)",
     lambda m: [f"positions({m[2]},{m[4]})"] * (m[1] == m[3])),
    (rf"(?:positions|indices) of zeros in (?:the )?(?:[^()]+ (?:at|in|of) )?{A}", lambda m: [f"positions({m[1]},0)"]),
    (rf"(?:positions|indices) of ones in (?:the )?(?:[^()]+ (?:at|in|of) )?{A}", lambda m: [f"positions({m[1]},1)"]),
    (rf"(?:positions|indices) of (odd|even) (?:terms|numbers|entries) in {A}",
     lambda m: [f"positions(modulo({m[2]},2),{int(m[1].lower() == 'odd')})"]),
    (rf"(?:positions|indices) of multiples of (\d+) in {A}", lambda m: [f"positions(modulo({m[2]},{m[1]}),0)"]),
    (rf"(?:positions|indices) of (?:numbers|terms) in {A} (?:that end|ending) in (\d)",
     lambda m: [f"positions(modulo({m[1]},10),{m[2]})"]),
    (rf"(?:positions|indices) of prime(?: terms| numbers|s)? in {A}", lambda m: [f"prime_positions({m[1]})"]),
    (rf"(?:numbers|integers|indices) (\w)(?: such that| for which|:) {A}\((\w)\) is prime",
     lambda m: [f"prime_positions({m[2]})"] * (m[1] == m[3])),
    (rf"\(# 1'?s\)\s*-\s*\(# 0'?s\) in (?:the )?first n terms of {A}",
     lambda m: [f"sums(terms({s},if({m[1]}(n)=1,1,if({m[1]}(n)=0,-1,0))))" for s in (0, 1)]),
    (rf"(?:(?:index|position) of (?:the )?)?first occurrence of n in {A}",
     lambda m: [f"first_positions({m[1]},0)", f"first_positions({m[1]},1)"]),
    (rf"(?:least|smallest) (\w) such that {A}\((\w)\) = n",
     lambda m: [f"first_positions({m[2]},0)", f"first_positions({m[2]},1)"] * (m[1] == m[3])),
    (rf"(?:position|index) of n in {A}",
     lambda m: [f"inverse({m[1]})", f"first_positions({m[1]},0)", f"first_positions({m[1]},1)"]),
    (rf"record(?:s|s transform| values| high values| highs| maxima)? (?:in|of) {A}", lambda m: [f"records({m[1]})"]),
    (rf"(?:positions of records?(?: values)? in|where (?:new )?records?(?: values)? occur in|indices of (?:new )?records?(?: values)? (?:in|of)) {A}",
     lambda m: [f"record_positions({m[1]})"]),
    (rf"(?:complement{OF}|(?:numbers|positive integers|nonnegative integers) (?:missing from|not in|not appearing in) ){A}",
     lambda m: [f"missing_from({m[1]},{first})" for first in (1, 0)]),
    (rf"(?:run lengths|lengths? of runs) (?:in|of) {A}", lambda m: [f"run_lengths({m[1]})"]),
    (rf"(?:run )?length of (?:the )?n-th run of (?:the )?(?:digit )?(-?\d+)'?s? in {A}",
     lambda m: [f"run_lengths_of({m[2]},{m[1]})"]),
    (rf"fixed points{OF}{A}", lambda m: [f"fixed_points({m[1]})"]),
    (rf"(?:numbers|integers|indices) (\w)(?: such that| for which|:) {A}\((\w)\) = (\w)",
     lambda m: [f"fixed_points({m[2]})"] * (m[1] == m[3] == m[4])),
    (rf"inverse (?:permutation )?(?:of|to) (?:the )?(?:permutation )?{A}", lambda m: [f"inverse({m[1]})"]),
    (rf"Dirichlet (?:self-convolution of {A}|convolution of {A} with itself)", lambda m: [f"dirichlet({m[1] or m[2]},{m[1] or m[2]})"]),
    (rf"Dirichlet convolution of (?:sequences )?{B} (?:and|with) {B}", lambda m: [f"dirichlet({factor(m[1])},{factor(m[2])})"]),
    (rf"Dirichlet inverse of {NAMED}", lambda m: [f"inverse_dirichlet({m[1]})"]),
    (rf"sum of {NAMED}(?:\(n\))? and its Dirichlet inverse", lambda m: [f"plus({m[1]},inverse_dirichlet({m[1]}))"]),
    (rf"parity{OF}(?:the )?{B}", lambda m: [f"modulo({factor(m[1])},2)"]),
    (rf"{MOEBIUS} transform{OF}{A}",
     # if the other one has a term 0, it can also be the one that counts as the first
     lambda m: [f"moebius_transform({m[1]})", f"moebius_transform(terms(1,{m[1]}(n-1)))"]),
    (rf"inverse {MOEBIUS} transform{OF}{A}", lambda m: [f"dirichlet({m[1]},terms(1,1))"]),
    (rf"difference between {A} and its {MOEBIUS} transform", lambda m: [f"minus({m[1]},moebius_transform({m[1]}))"]),
    (rf"(numerator|denominator)s of (?:the |a )?(?:rational[- ]valued )?sequence whose Dirichlet convolution with itself "
     rf"yields (?:[^()]*?[ (])?{A}\)?",
     lambda m: [f"dirichlet_root{'_denominators' * (m[1].lower() == 'denominator')}({m[2]})"]),
    (rf"ordinal transform of {NAMED}", lambda m: [f"ordinal({m[1]})"]),
    (rf"restricted growth sequence(?: transform)? of {NAMED}", lambda m: [f"restricted_growth({m[1]})"]),
    (rf"number of values of k, 1 <= k <= n, with {A}\(k\) = {A}\(n\)", lambda m: [f"ordinal({m[1]})"] * (m[1] == m[2])),
]]
REMARK = re.compile(r"(?:\(\w\))?(?:\s*[.;,:]| =|\s+\(|\s+-\s+_|\s*$)")  # where what the line says can end
START = re.compile(r"^(?:a\(n\)\s*(?:=|is|are)\s*(?:the )?)?", re.IGNORECASE)


def is_number(text):
    return re.fullmatch(r"-?\d+", text) is not None


def transforms_in(line):
    line = START.sub("", line.strip(), count=1)
    for pattern, meaning in PATTERNS:
        match = pattern.match(line)
        if match and REMARK.match(line, match.end()):
            return meaning(match)
    return []


# ---- sequences that only say which terms are equal ----

SAME = re.compile(r"a\(i\) = a\(j\) => (.*)")
SAME_BEFORE = re.compile(r"number of (?:values of )?k, 1 <= k <= n, (?:with|such that) f\(k\) = f\(n\)", re.IGNORECASE)
OF_VALUES = re.compile(r"restricted growth sequence transform of (?:the )?(?:ordered )?(?:pair |triplet |triple |quadruple |function )?"
                       r"(?:f\(n\) = )?(\[.*?\]|A\d{6}\(.*)", re.IGNORECASE)
NESTED = re.compile(r"A\d{6}\((?:A\d{6}\(|[-+*0-9n()])*\)")  # such as A046523(A122111(n)) or A046523(2*n+1)
EXCEPTION = re.compile(r"\bf\((\d+)\) = -?\d+\b")
DEFINITION = re.compile(r"\bf\(n\) = (\[.*?\]|A\d{6}\(.*?)(?=,? (?:for|with|where|when|except|if)\b|[;.,] |[;.,]?$)")


KNOWN_NAMES = {"sigma": "A000203", "phi": "A000010", "omega": "A001221", "bigomega": "A001222"}


def split_values(text):
    """[A000005(n), phi(n)] as a list with A-numbers, or None if there is something else in it"""
    text = re.sub(r"\b(\w+)(?=\()", lambda match: KNOWN_NAMES.get(match[1], match[1]), text)
    values = [value.strip() for value in re.split(r",(?![^()]*\))", text.strip().removeprefix("[").removesuffix("]"))]
    balanced = lambda value: value.count("(") == value.count(")")
    return values if all(NESTED.fullmatch(value) and balanced(value) for value in values) else None


def values_of_f(line):
    """What f(n) is in "where f(n) = [A046523(n), A000010(n)] for n > 1, with f(1) = 0", as formulas"""
    definitions = DEFINITION.findall(line)
    values = split_values(definitions[0]) if len(definitions) == 1 else None
    if not values:
        return None
    for n in dict.fromkeys(EXCEPTION.findall(line)):  # there, f isn't a list, so it is only the same as itself
        values = [f"n={n}", *(f"if(n={n},0,{value})" if not value.startswith("n=") else value for value in values)]
    return values


def equal_values(line):
    """The formulas in n that have to be the same for two n with the same term, or None"""
    if match := SAME.search(line):
        conditions = re.split(r",? for all\b|,? where\b|\.$", match[1])[0]
        values = []
        for condition in re.split(r",? and |, ", conditions):
            left, sign, right = condition.partition(" = ")
            if not sign or left.replace("(i)", "(j)") != right.strip():
                return None
            if left == "f(i)":
                return values_of_f(line)
            values.append(re.sub(r"\bi\b", "n", left.strip()))
        return split_values(", ".join(values))
    if match := OF_VALUES.search(line):
        return split_values(match[1] if match[1][0] == "[" else re.split(r"[,;.] |[,;.]?$| \(", match[1])[0])
    return None


def restricted_growth(line, offset):
    ordinal = SAME_BEFORE.search(line)  # "Number of values of k, 1 <= k <= n, with f(k) = f(n), where f(n) = [A001222(n), A061395(n)]"
    values = values_of_f(line) if ordinal else equal_values(line)
    if not values:
        return []
    numbers = f"restricted_growth({','.join(f'terms({offset},{value})' for value in values)})".replace(" ", "")
    return [f"ordinal({numbers})" if ordinal else numbers]


def from_programs(text, id, native):
    """What the PARI and Mathematica programs say. If a sequence isn't native, it can be defined in the program."""
    readers = oeis_pari_lists, oeis_pari, oeis_mathematica
    return [found for known in (native, lambda other: other != id) for reader in readers
            for found in reader.suggestions(text, id, known)]


def suggestions(text):
    """All transforms and formulas for the sequence that an entry states as a fact. text: the entry in the OEIS format."""
    facts, _, _ = split_lines(text)
    offset = next((int(re.match(r"-?\d+", line[11:])[0]) for line in text.splitlines() if line.startswith("%O")), 0)
    found = {}
    for line in facts:
        found.update(dict.fromkeys(transforms_in(line) + restricted_growth(line, offset) + functions_in(line)))
    formulas = oeis_closed_forms.suggestions(text)
    found.update(dict.fromkeys(formula for formula in formulas if not is_number(formula)))
    return list(found)
