"""Reads names of OEIS entries about numbers with a property, such as "Numbers k such that phi(k) = phi(k+2).", and turns
them into searches in the language of src/native/number_table.cpp, such as "numbers 1; if A000010(k)=A000010(k+2)". For
number_searches.py. The PARI and Mathematica programs of an entry give more of them, through oeis_pari.py and
oeis_conditions.py.

A name can give several searches if it leaves something open, such as whether k starts at 0 or 1. They are in the order in
which they should be tried. What a name really means shows when all published terms are compared.
"""

import re

import oeis_conditions
import oeis_pari
from import_oeis import read_entry
from oeis_code import end_of, parts

# What entries call them, and what formulas.cpp does
FUNCTIONS = {
    "phi": "A000010(", "sigma": "A000203(", "tau": "A000005(", "d": "A000005(", "omega": "A001221(", "bigomega": "A001222(",
    "gcd": "gcd(", "GCD": "gcd(", "floor": "floor(", "sqrt": "sqrt(", "digsum": "digitsum10(", "sopfr": "A001414(", "rad": "A007947(",
    "psi": "A001615(", "usigma": "A034448(", "uphi": "A047994(", "lambda": "A002322(", "mu": "A008683(", "sopf": "A008472(",
    "Omega": "A001222(", "gpf": "A006530(", "Gpf": "A006530(", "lpf": "A020639(", "spf": "A020639(", "pi": "A000720(", "core": "A007913(",
    "ud": "A034444(", "reversal": "A004086(",
}
TOKEN = re.compile(r"\s*(\d+|[A-Za-z_]+\d*|<=|>=|<>|!=|==|[-+*/^(),=<>%])")
SMALL_NUMBERS = {word: value for value, word in enumerate(
    "zero one two three four five six seven eight nine ten eleven twelve".split())}
POWERS = {"squares": 2, "cubes": 3, "third powers": 3, "fourth powers": 4, "fifth powers": 5, "sixth powers": 6, "seventh powers": 7,
          "eighth powers": 8, "ninth powers": 9, "tenth powers": 10, "biquadrates": 4}
POLYGONAL = {"triangular numbers": "n*(n+1)/2", "tetrahedral numbers": "n*(n+1)*(n+2)/6", "pentagonal numbers": "n*(3*n-1)/2"}


def formula(text, variable, functions=FUNCTIONS, constants={}):
    """The formula in the way that formulas.cpp reads it, with k for the variable and * between all factors, or None if there
    is anything in it that isn't known here. constants: what names in capitals stand for"""
    result, at, text = [], 0, text.strip()
    calls, before_is_value = [], False  # which open brackets belong to digitsum10, and whether a factor just ended
    if re.search(r"[-+*/^]\s*[+*/^)]|\+\s*-", text):  # such as +-, which stands for two formulas
        return None
    while at < len(text):
        match = TOKEN.match(text, at)
        if not match:
            return None
        token, at = match[1], match.end()
        is_call = (token in functions or re.fullmatch(r"A\d{6}", token)) and text[at:at + 1] == "("
        if (token[0].isalnum() or token == "(") and before_is_value:
            result.append("*")
        if is_call:
            at += 1
            result.append(functions.get(token, f"{token}(").replace("digitsum10", "digitsum"))
            calls.append(token == "digsum")
            before_is_value = False
        elif token == "(":
            result.append("(")
            calls.append(False)
            before_is_value = False
        elif token == ")":
            if not calls:
                return None
            result.append(",10)" if calls.pop() else ")")
            before_is_value = True
        elif token in constants:
            result.append(constants[token])
            before_is_value = True
        elif token[0].isalpha():
            if token != variable:
                return None
            result.append("k")
            before_is_value = True
        else:
            result.append({"!=": "<>", "==": "="}.get(token, token))
            before_is_value = token.isdigit()
    return None if calls or not result else "".join(result)


def count(word):
    """2 for "2" or "two", or None"""
    return int(word) if word.isdigit() else SMALL_NUMBERS.get(word.lower())


# ---- conditions ----

def about_primes(text, variable):
    """k^2+1 is prime, or 6*k-1 and 6*k+1 are (both) prime"""
    match = re.fullmatch(r"(.+?) (?:is|are)(?: both| all| each| also| a| twin)* primes?(?: numbers?)?", text)
    if not match:
        return None
    both = re.fullmatch(r"(.+?)\s*(?:\+-|\+/-|±)\s*(\d+)", match[1])
    if both:
        base = formula(both[1], variable)
        return [f"prime {base}-{both[2]}", f"prime {base}+{both[2]}"] if base else None
    formulas = [formula(item, variable) for item in re.split(r",? and |, ", re.sub(r"^both ", "", match[1]))]
    return None if None in formulas else [f"prime {item}" for item in formulas]


def about_squares(text, variable):
    match = re.fullmatch(r"(.+?) is (?:a|a perfect) square", text)
    found = match and formula(match[1], variable)
    return [f"if A010052({found})"] if found else None


def relation(text, variable):
    """phi(k) = phi(k+2), or sigma(k) > 3*k"""
    if not re.search("[=<>]", text):
        return None
    found = formula(text, variable)
    signs = re.findall(r"<=|>=|<>|[=<>]", found or "")
    if len(signs) == 1:
        return [f"if {found}"]
    parts = re.split(r"<=|>=|<>|[=<>]", found or "")
    # a = b = c
    return [f"if {parts[i]}{sign}{parts[i + 1]}" for i, sign in enumerate(signs)] if len(signs) in (2, 3) else None


# What is said about one number, as conditions on x
PROPERTIES = {
    "primes?": "prime {}", "composite": "composite {}", "semiprimes?": "if A001222({})=2", "squarefree": "if A008966({})",
    "(?:nonsquarefree|not squarefree)": "if A008683({})=0", "squares?": "if A010052({})", "perfect squares?": "if A010052({})",
    "abundant": "if A000203({0})>2*({0})", "deficient": "if A000203({0})<2*({0})", "perfect": "if A000203({0})=2*({0})", "odd": "if ({})%2=1",
    "even": "if ({})%2=0", "prime powers?": "if A001221({})=1", "(?:palindromes?|palindromic)": "if A004086({0})={0}", "powerful": "if A051904({})<>1",
    "triangular": "if A010052(8*({})+1)", "cubefree": "if A051903({})<3", "refactorable": "if ({0})%A000005({0})=0",
}
COUNTS = {"distinct prime factors": "A001221", "distinct prime divisors": "A001221", "divisors": "A000005", "prime divisors": "A001221",
          "prime factors": "A001222", "prime factors (counted with multiplicity)": "A001222", "prime factors, counted with multiplicity": "A001222",
          "prime factors counted with multiplicity": "A001222", "unitary divisors": "A034444"}
IN_WORDS = {  # what stands for a function, and the function
    r"(?:the )?number of divisors of": "tau", r"(?:the )?sum of (?:the |all )?divisors of": "sigma", r"(?:the )?(?:largest|greatest) prime (?:factor|divisor) of": "gpf",
    r"(?:the )?(?:smallest|least) prime (?:factor|divisor) of": "lpf", r"(?:the )?number of distinct prime (?:factors|divisors) of": "omega",
    r"(?:the )?sum of (?:the )?distinct prime (?:factors|divisors) of": "sopf", r"(?:the )?sum of (?:the )?(?:decimal )?digits of": "digsum",
}


def bracketed(text):
    """In brackets, unless it is a number, k, or one function such as A000203(k+1)"""
    single = re.fullmatch(r"\w+", text) or re.fullmatch(r"\w+\(.*\)", text) and end_of(text, text.index("(")) == len(text)
    return text if single else f"({text})"


def filled(condition, *texts):
    return re.sub(r"\((\w+)\)(?=[%*])|(?<=[%*])\((\w+)\)", lambda m: m[1] or m[2], condition.format(*texts))


def items(text, variable):
    """[k, k+1] for "k and k+1", or "k, k + 1" """
    found = [formula(item, variable) for item in re.split(r",? and |, ?", re.sub(r"^both ", "", text)) if item]
    return None if None in found else found


def about_properties(text, variable):
    """k and k+1 are both abundant, or k is the product of ..."""
    for words, condition in PROPERTIES.items():
        match = re.fullmatch(rf"(.+?) (?:is|are)(?: both| all| each| also| a| an)* {words}(?: numbers?)?", text)
        found = match and items(match[1], variable)
        if found:
            return [filled(condition, item) for item in found]
    return None


def about_counts(text, variable):
    """k and k+1 have the same number of divisors, or k has exactly 3 distinct prime factors"""
    match = re.fullmatch(r"(.+?) (?:have|has)(?: both| all| each)* (?:(exactly) )?(the same number of|\w+) (.+)", text)
    if not match or match[4] not in COUNTS:
        return None
    found, name = items(match[1], variable), COUNTS[match[4]]
    if not found:
        return None
    if match[3] == "the same number of":
        return [f"if {name}({a})={name}({b})" for a, b in zip(found, found[1:])] or None
    number = count(match[3])
    return None if number is None else [f"if {name}({item})={number}" for item in found]


def about_divisibility(text, variable):
    """phi(k) divides sigma(k), sigma(k) is divisible by 4, k | 2^k - 2 and phi(k) == 2 (mod 4)"""
    match = re.fullmatch(r"(.+?) (?:is )?(?:==|congruent to) (.+?) \(?mod(?:ulo)? ([^()]+(?:\(.*\))?)\)?", text)
    if match:
        a, b, m = (formula(part, variable) for part in match.groups())
        return ([f"if {bracketed(a)}%{bracketed(m)}={b}" if b.isdigit() and m.isdigit() and int(b) < int(m) or b == "0" else
                 f"if ({a}-{bracketed(b)})%{bracketed(m)}=0"] if a and b and m else None)
    for pattern, swapped in ((r"(.+?) (?:divides|\||is a divisor of) (.+)", False), (r"(.+?) is (?:divisible by|a multiple of) (.+)", True)):
        match = re.fullmatch(pattern, text)
        if match:
            a, b = (formula(part, variable) for part in match.groups()[::-1 if swapped else 1])
            return [f"if {bracketed(b)}%{bracketed(a)}=0"] if a and b else None
    match = re.fullmatch(r"(.+?) (?:is|are) (?:relatively prime|coprime)(?: to (.+))?", text)
    found = match and items(match[1] + (f", {match[2]}" if match[2] else ""), variable)
    return [f"if gcd({found[0]},{found[1]})=1"] if found and len(found) == 2 else None


def in_symbols(text):
    """tau(k) for "the number of divisors of k" """
    for words, function in IN_WORDS.items():
        text = re.sub(rf"{words} (\w+(?:\^\d+|\([^()]*\))?)", lambda match: f"{function}({match[1]})", text)
    return text


def statement(text, variable):
    """The conditions in a statement about a number, or None"""
    text = in_symbols(text)
    for read in (about_primes, about_squares, relation, about_properties, about_counts, about_divisibility):
        if found := read(text, variable):
            return found
    parts = [statement(part, variable) for part in text.split(" and ", 1)] if " and " in text else [None]
    return None if None in parts else sum(parts, [])


def kinds_of_numbers(text):
    """The conditions in "Odd squarefree", in front of "numbers k such that", or None"""
    found = []
    for word in text.lower().split():
        condition = next((condition for words, condition in PROPERTIES.items() if re.fullmatch(words, word)), None)
        if condition is None:
            return None
        found.append(filled(condition, "k"))
    return found


def by_factors(name):
    """Numbers with exactly 3 distinct prime factors, Products of 4 distinct primes, and Abundant numbers that are squarefree"""
    match = re.fullmatch(r"(?:Numbers|Integers) (?:with|having|that have) (.+)", name)
    found = match and about_counts(f"k has {match[1]}", "k")
    match = re.fullmatch(r"(?:Numbers that are (?:the |a )?p|P)roducts? of (?:exactly )?(\w+) distinct primes", name)
    if match and count(match[1]):
        found = ["if A008966(k)", f"if A001221(k)={count(match[1])}"]
    match = re.fullmatch(r"([A-Z]\w+(?: \w+)?) numbers (?:that|which) are(?: also)? (?:not )?(\w+(?: \w+)?)(?: numbers)?", name)
    if match and " not " not in name:
        kinds = [kinds_of_numbers(part.removesuffix("s") if part == "squares" else part) for part in match.groups()]
        found = None if None in kinds else sum(kinds, [])
    return [f"numbers {first}; " + "; ".join(found) for first in (1, 0, 2)] if found else []


def such_that(name):
    match = re.fullmatch(r"(?:(?:Positive|Nonnegative|Natural) (?:integers|numbers)|([A-Z][a-z]+(?: \w+)?) (?:numbers|integers)|Integers|Numbers|Composites?"
                         r"|Semiprimes) ([a-zA-Z])(?: > \d+)? (?:such that|for which) (.+)", name)
    if not match:
        return []
    kinds = kinds_of_numbers(match[1]) if match[1] else ["composite k"] if name[0] == "C" else ["if A001222(k)=2"] if name[0] == "S" else []
    conditions = statement(match[3], match[2])
    if conditions is None or kinds is None:
        return []
    conditions = sorted(kinds + conditions, key=lambda condition: not condition.startswith("if"))
    return [f"numbers {first}; " + "; ".join(conditions) for first in (1, 0, 2)]


# ---- sums ----

def ways(text):
    """The least and the most ways for the end of a name, such as "in exactly 3 ways". None if it is something else"""
    if not text:
        return "1 -"
    match = re.fullmatch(r"in (exactly |at least |more than )?(\w+)( or more)?(?: different| distinct)? ways?", text)
    number = match and count(match[2])
    if number is None or (match[3] and match[1]):
        return None
    if match[1] == "more than ":
        return f"{number + 1} -"
    return f"{number} -" if match[3] or match[1] == "at least " else f"{number} {number}"


def sums(name):
    match = re.fullmatch(r"(?:Numbers|Positive integers|Integers) that are (?:the |a )?sums? of (\w+) ((?:nonzero |positive |nonnegative |distinct "
                         r"|different )*)(\w+(?: powers| numbers)?|\d+(?:th|rd|nd) powers)(?: (in .+))?", name)
    if not match:
        return []
    number, how_many = count(match[1]), ways(match[4])
    power = re.fullmatch(r"(\d+)\w\w powers", match[3])
    exponent = int(power[1]) if power else POWERS.get(match[3])
    term = f"n^{exponent}" if exponent else POLYGONAL.get(match[3])
    if number is None or number < 2 or how_many is None or term is None:
        return []
    kinds = ["distinct"] if re.search("distinct|different", match[2]) else ["any"]
    firsts = [1] if re.search("nonzero|positive", match[2]) else [0] if "nonnegative" in match[2] else [1, 0]
    return [f"sums {number} {kind} {how_many} {first} {term}" for kind in kinds for first in firsts]


# ---- digits and names of numbers ----

def digits(name):
    base = r"(?:(?: in|'s) (?:their |its )?(?:base|decimal)[- ]?(\d*)(?: representation| expansion)?)?"
    match = re.fullmatch(r"Numbers (?:that|which) (?:contain|have) only (?:the )?digits (\d(?:(?:, | and | or |, and )\d)+)" + base, name)
    if match:
        return [f"digits {match[2] or 10} {' '.join(re.findall(r'[0-9]', match[1]))}"]
    match = re.fullmatch(r"Numbers (?:that|which) contain (?:a|an|the digit|at least one) (\d)(?:'s)?" + base, name)
    return [f"anydigit {match[2] or 10} {match[1]}"] if match else []


def names_of_numbers(name):
    match = re.fullmatch(r"Numbers beginning with (?:the )?letter '(\w)' in English", name)
    if match:
        return [f"numbers {first}; spelled begins {match[1]}" for first in (0, 1)]
    return [f"numbers {first}; spelled begins aeiou" for first in (0, 1)] if name == "Numbers beginning with a vowel in English" else []


KINDS = (such_that, by_factors, sums, digits, names_of_numbers)


def searches(name):
    """The searches for a name, the most likely one first. Empty if it says something else, or something that isn't known"""
    name = re.sub(r"\s+", " ", name).strip().rstrip(".")
    name = re.sub(r",? where (?:phi|sigma|tau|omega|bigomega|d|psi|lambda|mu|core|pi|gpf|lpf|A\d{6})(?:\([a-z]\))? (?:is|=|denotes) [^,;]+$", "", name)
    return list(dict.fromkeys(search for kind in KINDS for search in kind(name)))


# ---- programs ----

ZERO, ONE = ("number", 0), ("number", 1)
SIGNS = {"=": "<>", "<>": "=", "<": ">=", "<=": ">", ">": "<=", ">=": "<"}  # and their opposites
# Functions that a program defines by the primes and exponents of a number, with x for the prime and y for its exponent
BY_PRIMES = {
    ("sumprimes", ONE): "A001221",
    ("sumprimes", "y"): "A001222",
    ("prodprimes", ("+", "y", ONE)): "A000005",
    ("prodprimes", ("*", ("-", "x", ONE), ("^", "x", ("-", "y", ONE)))): "A000010",
    ("prodprimes", ("/", ("-", ("^", "x", ("+", "y", ONE)), ONE), ("-", "x", ONE))): "A000203",
}


def is_condition(tree):
    return tree[0] in SIGNS or tree[0] == "call" and tree[1] in ("and", "or", "not", "isprime", "A008966")


def opposite(tree):
    if tree[0] in SIGNS:
        return SIGNS[tree[0]], *tree[1:]
    return tree[2][0] if tree[:2] == ("call", "not") and is_condition(tree[2][0]) else ("call", "not", [tree])


def addends(tree):
    return addends(tree[1]) + addends(tree[2]) if tree[0] == "+" else [tree]


def joined(name, trees):
    result = trees[0]
    for tree in trees[1:]:
        result = "call", name, [result, tree]
    return result


def has_large_parts(tree):
    """Is it n! or 2^n, or a product of these? Then its primes come from those of its parts"""
    if tree[0] == "factorial" or tree[0] == "^" and tree[2][0] != "number" or tree[:2] in (("call", "binomial"), ("call", "F")):
        return True
    return any(map(has_large_parts, oeis_pari.parts_of(tree)))


def simplified(tree):
    """The same with fewer steps, and in the way that column_formulas.cpp calculates fastest"""
    tree = oeis_pari.with_parts(tree, simplified)
    kind = tree[0]
    if kind in ("sumprimes", "prodprimes") and not has_large_parts(tree[2]):
        names = {f"p{tree[1]}": "x", f"e{tree[1]}": "y"}

        def renamed(part):
            return names.get(part[1], part) if part[0] == "name" else tuple(renamed(x) if isinstance(x, tuple) else x for x in part)
        if "call" not in repr(tree[3]) and (name := BY_PRIMES.get((kind, renamed(tree[3])))):
            return "call", name, [tree[2]]
    if kind == "sumdigits" and tree[4] == ("name", f"i{tree[1]}"):
        return "call", "digitsum", [tree[2], tree[3]]
    if tree[:2] == ("call", "if") and tree[2][1:] == [ONE, ZERO] and is_condition(tree[2][0]):
        return tree[2][0]
    if tree[:2] == ("call", "not"):
        return opposite(tree[2][0])
    if kind in ("=", "<>", ">") and tree[2] == ZERO and all(map(is_condition, parts := addends(tree[1]))):
        return joined("and", [opposite(part) for part in parts]) if kind == "=" else joined("or", parts)
    if kind == "=" and tree[2] == ZERO and tree[1][0] == "sumprimes" and re.fullmatch(r"\('<>', \('%', \('name', 'e\d+'\), .*\), \('number', 0\)\)", repr(tree[1][3])) \
            and tree[1][2][0] != "name":  # oeis_pari.py writes ispower(x, 3) as this, but 0 has no prime factors
        return "call", "or", [("=", tree[1][2], ZERO), tree]
    if kind == "nth" and tree[-1][:2] == ("call", "if") and tree[-1][2][2] == ZERO:  # if(c, x, 0) is true if both are
        return *tree[:-1], ("call", "and", tree[-1][2][:2])
    return tree


def conditions_of(formula):
    """["if k%2=1", "prime k+2"] for "and(k%2=1,isprime(k+2))". Primes last, because they take the longest."""
    match = re.fullmatch(r"(and|isprime)\((.*)\)", formula)
    if not match or end_of(formula, len(match[1])) < len(formula):
        return [f"if {formula}"]
    if match[1] == "isprime":
        return [f"prime {match[2]}"]
    found = [condition for part in parts(match[2]) for condition in conditions_of(part)]
    return sorted(dict.fromkeys(found), key=lambda condition: condition.startswith("prime"))


def from_programs(text, id, native):
    """The searches in the PARI and Mathematica programs of an entry"""
    found = [(formula, None) for formula in oeis_pari.suggestions(text, id, native, simplified)]
    found += oeis_conditions.conditions(text, native, simplified)
    first_term = re.search(r"^%S A\d+ (\d+)", text, re.MULTILINE)
    for formula, values in found:
        match = re.fullmatch(r"nth\(k=(\d+),(n[-+\d]*),(.*)\)", formula)
        if not match or re.search(r"(?<![A-Za-z])n(?![A-Za-z])", match[3]) or re.search(r"(?<![A-Za-z\d])a\(", match[3]):
            continue
        if not re.search(r"(?<![A-Za-z])k(?![A-Za-z])", match[3]):
            continue
        conditions = "; ".join(conditions_of(match[3]))
        if values:
            yield f"values {values}; {conditions}"
            continue
        # Many programs leave out that k = 1 isn't meant, or only start at 1 if 0 is
        for first in dict.fromkeys([match[1], *([first_term[1]] if first_term else [])]):
            yield f"numbers {first}; {conditions}"


# Remainders of 2^k and the like would calculate the whole power, so they only get to a small k (P9.6.16)
LARGE_REMAINDER = re.compile(r"\bif (?=[^;]*%)[^;]*\^(?:k|\([^()]*(?:\([^()]*\)[^()]*)*\bk\b)")


# A program that looks for k among the first 1,000 squares is only right as far as these go
UP_TO_A_NUMBER = re.compile(r"\b(?:sum|product|maxof|minof)\([kjmi]=[^,()]*(?:\([^()]*\)[^,()]*)*,\d{2,},")


def searches_in_entry(text, id, native):
    """All searches for an entry in the OEIS format, those from its name first"""
    found = dict.fromkeys([*searches(read_entry(text)["name"]), *from_programs(text, id, native)])
    return [search for search in found if all(native(int(other)) for other in re.findall(r"A(\d{6})\(", search))
            and not LARGE_REMAINDER.search(search) and not UP_TO_A_NUMBER.search(search)]
