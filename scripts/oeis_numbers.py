"""Reads names of OEIS entries about numbers with a property, such as "Numbers k such that phi(k) = phi(k+2).", and turns
them into searches in the language of src/native/number_table.cpp, such as "numbers 1; if A000010(k)=A000010(k+2)". For
number_searches.py.

A name can give several searches if it leaves something open, such as whether k starts at 0 or 1. They are in the order in
which they should be tried. What a name really means shows when all published terms are compared.
"""

import re

# What entries call them, and what formulas.cpp does
FUNCTIONS = {
    "phi": "A000010(", "sigma": "A000203(", "tau": "A000005(", "d": "A000005(", "omega": "A001221(", "bigomega": "A001222(",
    "gcd": "gcd(", "GCD": "gcd(", "floor": "floor(", "sqrt": "sqrt(", "digsum": "digitsum10(", "sopfr": "A001414(", "rad": "A007947(",
    "psi": "A001615(", "usigma": "A034448(", "uphi": "A047994(",
}
TOKEN = re.compile(r"\s*(\d+|[A-Za-z_]+\d*|<=|>=|<>|!=|==|[-+*/^(),=<>%])")
SMALL_NUMBERS = {word: value for value, word in enumerate(
    "zero one two three four five six seven eight nine ten eleven twelve".split())}
POWERS = {"squares": 2, "cubes": 3, "third powers": 3, "fourth powers": 4, "fifth powers": 5, "sixth powers": 6, "seventh powers": 7,
          "eighth powers": 8, "ninth powers": 9, "tenth powers": 10, "biquadrates": 4}
POLYGONAL = {"triangular numbers": "n*(n+1)/2", "tetrahedral numbers": "n*(n+1)*(n+2)/6", "pentagonal numbers": "n*(3*n-1)/2"}


def formula(text, variable):
    """The formula in the way that formulas.cpp reads it, with k for the variable and * between all factors, or None if there
    is anything in it that isn't known here"""
    result, at, text = [], 0, text.strip()
    calls, before_is_value = [], False  # which open brackets belong to digitsum10, and whether a factor just ended
    if re.search(r"[-+*/^]\s*[+*/^)]|\+\s*-", text):  # such as +-, which stands for two formulas
        return None
    while at < len(text):
        match = TOKEN.match(text, at)
        if not match:
            return None
        token, at = match[1], match.end()
        is_call = token in FUNCTIONS and text[at:at + 1] == "("
        if (token[0].isalnum() or token == "(") and before_is_value:
            result.append("*")
        if is_call:
            at += 1
            result.append(FUNCTIONS[token].replace("digitsum10", "digitsum"))
            calls.append(FUNCTIONS[token] == "digitsum10(")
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


def such_that(name):
    match = re.fullmatch(r"(?:Positive integers|Nonnegative integers|Integers|Numbers|Natural numbers) ([a-zA-Z])(?: > \d+)? such that (.+)",
                         name)
    if not match:
        return []
    variable, text = match[1], match[2]
    conditions = None
    for read in (about_primes, about_squares, relation):
        conditions = conditions or read(text, variable)
    if not conditions and " and " in text:
        parts = [next(filter(None, (read(part, variable) for read in (about_primes, about_squares, relation))), None)
                 for part in text.split(" and ")]
        conditions = None if None in parts else sum(parts, [])
    return [f"numbers {first}; " + "; ".join(conditions) for first in (1, 0, 2)] if conditions else []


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


KINDS = (such_that, sums, digits, names_of_numbers)


def searches(name):
    """The searches for a name, the most likely one first. Empty if it says something else, or something that isn't known"""
    name = re.sub(r"\s+", " ", name).strip().rstrip(".")
    name = re.sub(r",? where (?:phi|sigma|tau|omega|bigomega|d)(?:\([a-z]\))? (?:is|=|denotes) [^,;]+$", "", name)
    return list(dict.fromkeys(search for kind in KINDS for search in kind(name)))
