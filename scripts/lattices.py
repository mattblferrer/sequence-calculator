"""The theta series of lattices that OEIS entries only name, such as "Theta series of D_19 lattice".

theta_series(name) gives a formula as an entry would write it, for formula_trees.py. The formulas are from J. H. Conway
and N. J. A. Sloane, Sphere Packings, Lattices and Groups, 3rd edition: chapter 4 for D_n, its dual D_n* and D_n+, and
chapters 7 and 16 for even unimodular lattices. They are in powers of q^(4 norm) for D_n* and D_n+, of q^(norm / 2) for
even unimodular lattices, and of q^norm for the others. fit_series finds which of the coefficients the entry has.
"""

import re
from fractions import Fraction

E_4 = "(1+240*Sum_{n>=1} n^3*q^n/(1-q^n))"
DELTA = "(q*Product_{n>=1} (1-q^n)^24)"  # the cusp form of weight 12
HEXAGONAL = "(theta_3(q)*theta_3(q^3)+theta_2(q)*theta_2(q^3))"
LARGEST = 100  # dimension
E_8 = E_4.replace("q", "(q^2)")  # in powers of q^norm, for a sum with another lattice


def d_n(n, kind=""):
    """The whole points whose sum is even, for kind "*" the dual lattice, and for "+" both halves of it that D_n+ has"""
    if kind == "":
        return f"((theta_3(q)^{n}+theta_4(q)^{n})/2)"
    if kind == "*":
        return f"(theta_2(q^4)^{n}+theta_3(q^4)^{n})"
    return f"((theta_2(q^4)^{n}+theta_3(q^4)^{n}+theta_4(q^4)^{n})/2)"


def coxeter_number(root_system):
    """That of every part of A_17 E_7, or None if they differ, which no Niemeier lattice has"""
    numbers, rank = set(), 0
    for letter, n, copies in re.findall(r"([ADE])_?\{?(\d+)\}?(?:\^\{?(\d+)\}?)?", root_system):
        n = int(n)
        number = {"A": n + 1, "D": 2 * n - 2}.get(letter) or {6: 12, 7: 18, 8: 30}.get(n)
        numbers.add(number)
        rank += n * int(copies or 1)
    return numbers.pop() if rank == 24 and len(numbers) == 1 else None


def niemeier(coxeter):
    """An even unimodular lattice of dimension 24 has 24 h vectors of norm 2, and E_4^3 has 720."""
    return f"({E_4}^3+({24 * coxeter - 720})*{DELTA})"


def times(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(len(a))]


def power(a, exponent):
    result = [1] + [0] * (len(a) - 1)
    for _ in range(exponent):
        result = times(result, a)
    return result


def extremal(dimension):
    """The combination of E_4^(d/8 - 3 k) Delta^k that is 1 + 0 q + ... + 0 q^m, for the largest m that can be."""
    if dimension % 8 or not 0 < dimension <= LARGEST:
        return None
    size = dimension // 24 + 1
    e_4 = [1] + [240 * sum(d ** 3 for d in range(1, n + 1) if n % d == 0) for n in range(1, size)]
    product = [1] + [0] * (size - 1)
    for n in range(1, size):
        for _ in range(24):
            product = [c - (product[k - n] if k >= n else 0) for k, c in enumerate(product)]
    left, parts = [1] + [0] * (size - 1), []
    for k in range(size):
        exponent = dimension // 8 - 3 * k
        form = ([0] * k + times(power(e_4, exponent), power(product, k)))[:size]
        factor = Fraction(left[k], form[k])
        left = [c - factor * f for c, f in zip(left, form)]
        if factor:
            powers = [f"{E_4}^{exponent}"] * (exponent > 0) + [f"{DELTA}^{k}"] * (k > 0)
            parts.append("*".join([f"({factor})", *powers]))
    return f"({'+'.join(parts)})"


PREFIX = re.compile(r"^(?:the |a |an )?(?:\d+-dimensional )?(?:even |odd )?(?:unimodular )?(?:lattice )?(?:of type )?",
                    re.IGNORECASE)


def lattice(name):
    """The formula for one lattice, or None"""
    name = PREFIX.sub("", name.strip(" ."))
    name = re.sub(r"[ -]*(?:lattice|packing)$", "", name)
    plain = name.lower()
    known = {"e_8": E_4, "e8": E_4, "leech": niemeier(0), "hexagonal": HEXAGONAL, "a_2": HEXAGONAL, "a2": HEXAGONAL,
             "planar hexagonal": HEXAGONAL, "f.c.c.": d_n(3), "face-centered cubic": d_n(3), "b.c.c.": d_n(3, "*"),
             "z": "theta_3(q)", "cubic": "theta_3(q)^3", "square": "theta_3(q)^2"}
    if plain in known:
        return known[plain]
    match = re.fullmatch(r"\{?D(\*?)_?\{?(\d+)\}*(?:\^?\{?([*+])\}?)?", name)
    if match and 3 <= int(match[2]) <= LARGEST:
        return d_n(int(match[2]), match[1] or match[3] or "")
    if match := re.fullmatch(r"Z\^(\d+)", name):
        return f"theta_3(q)^{match[1]}"
    return None


NIEMEIER = re.compile(r"Niemeier lattice of type ([ADE_0-9^{} ]+?)(?:[.,;)]|$)")
EXTREMAL = re.compile(r"extremal even unimodular lattice (?:in|of) dimension (\d+)")
COPIES = re.compile(r"direct sum of (\d+) copies of (?:the )?(.+?)(?: lattice)?(?: \(.*)?\.?$")


def theta_series(name):
    """For what comes after "Theta series of", a formula in brackets, or None if the lattice isn't known"""
    if match := NIEMEIER.search(name):
        coxeter = coxeter_number(match[1])
        return coxeter and niemeier(coxeter)
    if match := EXTREMAL.search(name):
        return extremal(int(match[1]))
    if match := COPIES.search(name):
        one = lattice(match[2])
        return one and f"({one}^{match[1]})"
    name = PREFIX.sub("", name.strip())
    name = re.sub(r" *\((?:see|cf\.?|A\d{6}|with|the|other|dimension)\b.*$| in powers of .*$|, where .*$", "",
                  name.strip(" ."))
    if match := re.fullmatch(r"([^ ]+) ?\+ ?([^ ]+)", name):
        parts = [E_8 if part == "E_8" else lattice(part) for part in match.groups()]
        return f"({parts[0]}*{parts[1]})" if all(parts) else None
    return lattice(name)
