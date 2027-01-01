"""Reads searches for primes from the PARI and Mathematica programs of OEIS entries, for primes.py.

The readers for formulas already turn such a program into a formula with nth, for the n-th number with a property:

  Select[Table[k!+k+1, {k, 99}], PrimeQ]                nth(k=1,n,isprime(k!+k+1))!+nth(k=1,n,isprime(k!+k+1))+1
  forprime(p=2, 999, if(isprime(2*p+1), print1(p)))     nth(k=2,n,and(isprime(k),isprime(2*k+1)))

This turns these into the language of src/native/prime_table.cpp, which goes through the numbers once for all terms:

  values 1 k!+k+1
  primes; prime 2*p+1
"""

import re

import oeis_mathematica
import oeis_pari
from oeis_code import end_of
from oeis_numbers import LARGE_REMAINDER, UP_TO_A_NUMBER, conditions_of, simplified

K = re.compile(r"(?<![A-Za-z\d])k(?![A-Za-z\d(])")
NTH = re.compile(r"(?<![A-Za-z])nth\(k=(\d+),n(?:[-+]\d+)?,")
OWN_LETTER = re.compile(r"(?<![A-Za-z])n(?![A-Za-z(])|(?<![A-Za-z\d])a\(")  # n or a(...), so the numbers aren't independent
PRIME_K = "A000040(k)"


def split(formula):
    """(first k, conditions, term) for a formula about one nth(k=...), or None"""
    match = NTH.search(formula)
    if not match:
        return None
    end = end_of(formula, match.start() + 3)
    whole, condition = formula[match.start():end], formula[match.end():end - 1]
    rest = formula.replace(whole, "@")
    if K.search(rest):  # a k of its own, such as least(k=@+1,...)
        if re.search(r"(?<![A-Za-z\d])i(?![A-Za-z\d])", rest):
            return None
        rest = K.sub("i", rest)
    term = rest.replace("@", "k")
    if "nth(" in term + condition or OWN_LETTER.search(condition) or OWN_LETTER.search(term) or not K.search(condition):
        return None
    return int(match[1]), conditions_of(condition), term


def search(first, conditions, term):
    """The line for prime_table.cpp, or None"""
    by_place = PRIME_K in term + " ".join(conditions)  # k is the place of a prime
    if by_place and "prime k" not in conditions:
        start, rename = [f"if k>={first}"] if first > 1 else [], lambda text: text.replace(PRIME_K, "p")
        parts, source = conditions, "primes"
    elif "prime k" in conditions:
        start, rename = [f"if p>={first}"] if first > 2 else [], lambda text: K.sub("p", text)
        parts, source = [part for part in conditions if part != "prime k"], "primes"
    elif f"prime {term}" in conditions:
        start, rename, source = [], str, f"values {first} {term}"
        parts = [part for part in conditions if part != f"prime {term}"]
        term = None
    else:
        start, rename, parts, source = [], str, conditions, f"numbers {first}"
    found = [source, *start, *map(rename, parts)]
    if term and (given := rename(term)) != ("p" if source == "primes" else "k"):
        found.append(f"give {given}")
    return "; ".join(found)


def searches(text, id, native):
    """The searches for an entry in the OEIS format. native: says if a sequence is in the C++ code, given its number"""
    found, formulas = {}, []
    for read in (lambda: oeis_pari.suggestions(text, id, native, simplified), lambda: oeis_mathematica.suggestions(text, id, native)):
        try:
            formulas += read()
        except TypeError:  # a list where the reader expects a number, as in A079260
            continue
    for formula in formulas:
        if not (parts := split(formula)):
            continue
        line = search(*parts)
        if all(native(int(other)) for other in re.findall(r"A(\d{6})\(", line)) and not LARGE_REMAINDER.search(line) \
                and not UP_TO_A_NUMBER.search(line):
            found.setdefault(line)
    # Programs often start where a function in them, such as prime(k-1), isn't defined
    for line in list(found):
        if match := re.match(r"values (\d+) (?=.*A\d{6}\()", line):
            found.setdefault(f"values {int(match[1]) + 1} {line[match.end():]}")
        elif re.search(r"A000040\(k-1\)", line) and "if k>=" not in line:
            found.setdefault(line.replace("primes;", "primes; if k>=2;", 1))
    return list(found)
