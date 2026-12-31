"""Reads names of OEIS entries about the least or the largest number with a property, such as "Least k such that k*2^n+1
is prime.", and turns them into searches in the language of src/native/value_table.cpp, such as
"least k >= 1; prime k*2^n+1". For values.py.

A name can give several searches if it leaves something open, such as whether k starts at 0 or 1. They are in the order in
which they should be tried. What a name really means shows when all published terms are compared.
"""

import re

from oeis_primes import formula

LEAST = r"(?:Least|Smallest|Minimal|The least|The smallest|a\(n\) is the (?:least|smallest)|a\(n\) = (?:least|smallest))"
GREATEST = r"(?:Largest|Greatest|Maximal|The largest|The greatest|a\(n\) is the (?:largest|greatest))"
WHAT = r"(?:positive integer|nonnegative integer|natural number|integer|number|value)"


def in_n_and(text, variable):
    """The formula in n and the variable, with k for the variable, or None"""
    found = formula(text, ["n", variable])
    if found is None:
        return None
    return re.sub(rf"\b{variable}\b", "k", found) if variable != "k" else found


def starts(name, variable):
    """Where the search for k starts: what the name says, such as "k > n", or else 1 and then 0"""
    if match := re.search(rf"\b{variable} ?(>=|>) ?(\d+|n)\b", name):
        start = match[2] if match[1] == ">=" else ("n+1" if match[2] == "n" else str(int(match[2]) + 1))
        return [start]
    if re.search(r"\bnonnegative\b", name):
        return ["0"]
    return ["1", "0"]


def is_prime_names(name):
    """Least k such that k*2^n + 1 is prime. / Smallest prime p such that p + 2n is prime."""
    match = re.fullmatch(rf"{LEAST} (?:{WHAT} |prime )?([a-z])(?: ?>=? ?(?:\d+|n))? (?:such that|for which|with) (.+?) (?:is|are) (?:also )?(?:a )?primes?", name)
    if not match:
        return
    variable, condition = match[1], match[2]
    if variable == "n":
        return
    parts = [in_n_and(part, variable) for part in re.split(r",? and |, ", condition)]
    if not all(parts):
        return
    conditions = "".join(f"; prime {part}" for part in parts)
    if re.match(rf"{LEAST} prime", name):
        yield f"least prime k >= 2{conditions}"
        return
    for start in starts(name, variable):
        yield f"least k >= {start}{conditions}"


def first_value(name):
    """Least k such that A000005(k) = n. / Smallest number with exactly n divisors."""
    match = re.fullmatch(rf"{LEAST} (?:{WHAT} )?([a-z]) (?:such that|for which|with) (A\d{{6}})\(\1\) ?= ?n", name)
    if match:
        for start in starts(name, match[1]):
            yield f"first {match[2]}(k) from {start}"
    words = {"divisors": "A000005", "distinct prime factors": "A001221", "prime factors": "A001222"}
    if match := re.fullmatch(rf"{LEAST} (?:{WHAT} )?with (?:exactly )?n ({'|'.join(words)})", name):
        yield f"first {words[match[1]]}(k) from 1"


def nearest_prime(name):
    """Smallest prime > n. / Largest prime <= n. / Smallest prime >= 2^n."""
    if match := re.fullmatch(rf"{LEAST} prime (>=|>) (.+)", name):
        if inside := formula(match[2], ["n"]):
            yield f"least prime k >= {inside}" + ("+1" if match[1] == ">" else "")
    if match := re.fullmatch(rf"{GREATEST} prime (<=|<) (.+)", name):
        if inside := formula(match[2], ["n"]):
            yield f"greatest prime k <= {inside}" + ("-1" if match[1] == "<" else "")


KINDS = (is_prime_names, first_value, nearest_prime)


def searches(name):
    """The searches for this name, the most likely one first."""
    name = re.sub(r"\s+", " ", name).strip().rstrip(".")
    name = re.sub(r",? or 0 if (?:no such|there is no).*$", "", name)
    return list(dict.fromkeys(search for kind in KINDS for search in kind(name)))
