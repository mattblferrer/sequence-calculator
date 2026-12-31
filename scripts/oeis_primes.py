"""Reads names of OEIS entries about primes, such as "Primes p such that 2*p+1 is also prime.", and turns them into searches
in the language of src/native/prime_table.cpp, such as "primes; prime 2*p+1". For primes.py.

A name can give several searches if it leaves something open, such as whether k starts at 0 or 1. They are in the order in
which they should be tried. What a name really means shows when all published terms are compared.
"""

import ast
import re
from fractions import Fraction
from math import gcd, lcm

NUMBER = r"-?\d+"
LIST = rf"\{{?((?:{NUMBER}|,|\s|and|or)+?)\}}?"


def numbers(text):
    return [int(number) for number in re.findall(NUMBER, text)]


# ---- formulas ----

def formula(text, variables):
    """The formula in the way that formulas.cpp reads it, with * between all factors, or None if there is anything else in it
    than numbers, + - * / ^ ( ) and these variables, which are one letter each."""
    text = text.replace("**", "^").replace(" ", "")
    if not text or re.search(rf"[^0-9+\-*/^(){''.join(variables)}]", text):
        return None
    text = re.sub(r"(?<=[0-9a-zA-Z)])(?=[a-zA-Z(])", "*", text)
    text = re.sub(r"(?<=[a-zA-Z)])(?=[0-9])", "*", text)
    return text if value(text, dict.fromkeys(variables, 3)) is not None else None


def value(text, variables):
    """The value of a formula, or None if it has none, or if it is far too large. Names are downloaded data, so this only
    calculates what it knows, and never runs them."""
    def calculate(node):
        match node:
            case ast.Constant(value=int(number)):
                return Fraction(number)
            case ast.Name(id=name) if name in variables:
                return Fraction(variables[name])
            case ast.UnaryOp(op=ast.USub(), operand=inside):
                return -calculate(inside)
            case ast.BinOp(left=left, op=op, right=right):
                a, b = calculate(left), calculate(right)
                match op:
                    case ast.Add():
                        return a + b
                    case ast.Sub():
                        return a - b
                    case ast.Mult():
                        return a * b
                    case ast.Div():
                        return a / b
                    case ast.Pow() if b.denominator == 1 and abs(b) <= 200 and abs(a) < 10**100:
                        return a ** int(b)
        raise ValueError("this isn't a formula, or it is too large")

    try:
        return calculate(ast.parse(text.replace("^", "**"), mode="eval").body)
    except (SyntaxError, ValueError, ZeroDivisionError):
        return None


def polynomial(text, variable, most=12):
    """The coefficients of a polynomial, the constant one first, or None. From the values at 0, 1, 2, ... by differences."""
    if re.search(rf"\^\(?[^0-9]|/[^0-9]|/\d+\^", text):
        return None
    values = [value(text, {variable: x}) for x in range(most + 3)]
    if None in values:
        return None
    result, basis, factorial = [Fraction(0)] * len(values), [Fraction(1)], 1
    for i in range(len(values)):  # Newton: the sum of (difference i) x (x - 1) ... (x - i + 1) / i!
        factorial *= max(i, 1)
        for j, coefficient in enumerate(basis):
            result[j] += values[0] * coefficient / factorial
        values = [after - before for before, after in zip(values, values[1:])]
        basis = [(basis[j - 1] if j else 0) - i * (basis[j] if j < len(basis) else 0) for j in range(len(basis) + 1)]
    while result and result[-1] == 0:
        result.pop()
    return result if len(result) <= most + 1 else None


def form(text, x, y):
    """(d, [c0, c1, ...]) if the formula is (c0 x^e + c1 x^(e-1) y + ... + ce y^e) / d, or None"""
    with_1 = polynomial(text.replace(y, "1"), x)
    if not with_1 or len(with_1) < 3:
        return None
    degree = len(with_1) - 1
    if with_y := polynomial(text.replace(x, "1"), y):
        degree = max(degree, len(with_y) - 1)
    coefficients = with_1 + [Fraction(0)] * (degree + 1 - len(with_1))
    for a, b in ((2, 3), (5, 2), (1, 4), (3, 7), (4, 1)):
        if value(text, {x: a, y: b}) != sum(c * a**i * b**(degree - i) for i, c in enumerate(coefficients)):
            return None
    d = lcm(*(c.denominator for c in coefficients))
    return d, [int(c * d) for c in reversed(coefficients)]


# ---- kinds of names ----

def residues(name):
    """Primes congruent to {1, 3} mod 8."""
    match = re.fullmatch(rf"Primes (?:p )?(?:that are |which are )?(?:congruent to|==|=) *(\+-|\+/-)? *{LIST},? *\(?mod(?:ulo)? *(\d+)\)?", name, re.I)
    if not match:
        return
    m = int(match[3])
    found = numbers(match[2])
    if match[1]:
        found += [-number for number in found]
    yield f"primes; mod {m} " + " ".join(map(str, sorted({number % m for number in found})))


def kronecker(a, n):
    result = 1
    while n % 2 == 0:
        if a % 2 == 0:
            return 0
        n //= 2
        result = -result if a % 8 in (3, 5) else result
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            result = -result if n % 8 in (3, 5) else result
        a, n = n, a
        result = -result if a % 4 == n % 4 == 3 else result
        a %= n
    return result if n == 1 else 0


def discriminant(d):
    """The discriminant of Q(sqrt d), for a squarefree d. The primes with (D/p) = -1 are inert there."""
    return d if d % 4 == 1 else 4 * d


def squares(name):
    """Primes p such that 7 is not a square mod p. / Inert rational primes in Q(sqrt(3))."""
    if match := re.search(rf"\b({NUMBER}) is (not )?a square mod p", name):
        # some entries leave out 2, or mean the Legendre symbol, which is 0 if p divides the number
        by_symbol = f"symbol {match[1]} {-1 if match[2] else 1}"
        for condition in (f"{'nopower' if match[2] else 'power'} 2 {match[1]}", by_symbol):
            yield f"primes; {condition}"
            yield f"primes; mod 2 1; {condition}"
    if match := re.fullmatch(rf"(?:Inert )?rational primes (in|that decompose in) (?:the (?:quadratic )?field )?Q\(sqrt ?\(?({NUMBER})\)?\)(?:,.*)?", name, re.I):
        yield f"primes; symbol {discriminant(int(match[2]))} {-1 if match[1] == 'in' else 1}"
    if match := re.fullmatch(r"Primes that are (not )?squares mod (\d+)", name):
        m, wanted = int(match[2]), not match[1]
        found = {x * x % m for x in range(m)}
        for least in (0, 1):  # with 0 mod m or not
            yield f"primes; mod {m} " + " ".join(str(r) for r in range(least, m) if (r in found) == wanted)
    if match := re.fullmatch(rf"Primes p that have Kronecker symbol \(p\|(\d+)\) = ({NUMBER})", name):
        m, wanted = int(match[1]), int(match[2])
        period = 4 * m if m % 2 == 0 else m
        found = [r for r in range(1, period + 1) if kronecker(r, m) == wanted]
        yield f"primes; mod {period} " + " ".join(str(r % period) for r in found)


def powers(name):
    """Primes p such that x^5 = 2 has no solution mod p."""
    if match := re.fullmatch(rf"Primes p such that x\^(\d+) ==? ({NUMBER}) has (a|no) solution mod p", name):
        yield f"primes; {'nopower' if match[3] == 'no' else 'power'} {match[1]} {match[2]}"
    if match := re.fullmatch(rf"Primes p such that the congruence (\d+)\^x ==? (\d+) \(mod p\) is solvable", name):
        yield f"primes; reaches {match[1]} {match[2]}"


def orders(name):
    """Primes with primitive root 2. / Primes with 3 as smallest primitive root."""
    if match := re.fullmatch(r"(?:.*: )?Primes with primitive root (-?\d+)", name, re.I) or \
            re.fullmatch(r"Primes for which (-?\d+) is a primitive root", name, re.I):
        yield f"primes; order {match[1]} 1"
    if match := re.fullmatch(r"Primes with (\d+) as (?:the )?smallest (?:positive )?primitive root", name, re.I):
        yield f"primes; root {match[1]}"
    if match := re.fullmatch(rf"Primes p such that the multiplicative order of ({NUMBER}) modulo p is \(p-1\)/(\d+)", name):
        yield f"primes; order {match[1]} {match[2]}"


def written(name):
    """Primes written in base 4. / Primes multiplied by 4."""
    if match := re.fullmatch(r"Primes (?:written )?in (?:base (\d+)|(binary|ternary))", name):
        base = int(match[1] or {"binary": 2, "ternary": 3}[match[2]])
        if base < 10:
            yield f"primes; give rebase(p,{base},10)"
    if match := re.fullmatch(r"Primes multiplied by (\d+)", name):
        yield f"primes; give {match[1]}*p"


def made(name):
    """Divisible only by primes congruent to 1 mod 3."""
    if match := re.fullmatch(rf"(?:Numbers that are )?divisible only by primes congruent to {LIST} mod (\d+)", name, re.I):
        yield f"made {match[2]} " + " ".join(map(str, numbers(match[1])))


def digits(name):
    """Primes having only {1, 4, 7} as digits."""
    only = (re.fullmatch(r"Primes having only \{([\d, ]+)\} as digits", name)
            or re.fullmatch(r"Primes (?:that contain|consisting only of|with only) (?:the )?digits (\d) and (\d)(?: only)?", name))
    if only:
        yield "digits 10 " + " ".join(sorted({digit for group in only.groups() for digit in re.findall(r"\d", group)}))
    if match := re.fullmatch(r"Primes without \{([\d, ]+)\} as digits", name):
        yield "digits 10 " + " ".join(digit for digit in "0123456789" if digit not in match[1])
    if match := re.fullmatch(r"Primes (?:with|whose) (?:digit sum|sum of digits)(?: is| equal to| =)? ?(\d+)", name):
        yield f"primes; if digitsum(p,10)={match[1]}"


def members(name):
    """Primes in A002113."""
    if match := re.fullmatch(r"Primes (?:in|occurring in|arising in) (A\d{6})(?: ?\(.*\))?", name):
        yield f"terms {match[1]}"
    if match := re.fullmatch(r"(?:Indices|Positions) of primes (?:occurring )?in (A\d{6})(?: ?\(.*\))?", name):
        yield f"terms {match[1]}; give k"


def both_signs(text):
    """28*p +- 3 stands for two formulas"""
    if len(re.findall(r"\+-|\+/-", text)) != 1:
        return [text]
    return [re.sub(r"\+-|\+/-", sign, text) for sign in "-+"]


def also_prime(name):
    """Primes p such that 2*p+1 and 4*p+3 are also prime."""
    match = re.fullmatch(r"(?:Primes|Prime numbers) ([a-z]) (?:such that|for which) (?:both )?(.+?) (?:is|are)(?: all| both)?(?: also)?(?: a)? primes?", name)
    if match:
        parts = [formula(part, [match[1]]) for some in re.split(r",? and |, ", match[2]) for part in both_signs(some)]
        if all(parts):
            yield "primes" + "".join(f"; prime {re.sub(match[1], 'p', part)}" for part in parts)
    # Primes that remain prime through 3 iterations of function f(x) = 2x + 1.
    match = re.fullmatch(r"Primes (?:p such that p |that )?remains? prime through (\d+) iterations of (?:the )?function f\(x\) = (.+)", name)
    if match and (step := formula(match[2], ["x"])):
        search, at = "primes", "p"
        for _ in range(int(match[1])):
            at = step.replace("x", f"({at})")
            if (short := polynomial(at, "p")) and len(short) == 2:
                at = f"{short[1]}*p{'+' if short[0] > 0 else ''}{short[0]}" if short[0] else f"{short[1]}*p"
            search += f"; prime {at}"
        yield search


def gaps(name):
    """Primes p such that the differences between the 5 consecutive primes starting with p are (6,4,2,4)."""
    if match := re.fullmatch(r"Primes p such that the differences between the \d+ consecutive primes starting with p are \(([\d, ]+)\)", name):
        yield "primes; gaps " + " ".join(map(str, numbers(match[1])))


def of_form(name):
    """Primes of the form k^2 + 1. / Primes of the form 4*k + 3. / Primes of the form x^4 + y^4, x > 0, y > 0."""
    match = re.fullmatch(r"(?:.*: )?(?:Primes|Prime numbers) of (?:the )?form (?:p = )?(.+)", name, re.I)
    if not match:
        return
    text, _, rest = match[1].partition(",")
    for word in (" with ", " where "):
        if not rest:
            text, _, rest = text.partition(word)
    used = sorted(set(re.findall(r"[a-z]", text)))
    if len(used) == 1 and (inside := formula(text, used)):
        in_k = inside.replace(used[0], "k")
        if re.fullmatch(rf" ?(?:where |with |for )?(?:{used[0]} (?:is |= )?(?:a |also |also a )?prime|prime {used[0]})(?: number)?", rest):
            in_p = inside.replace(used[0], "p")
            yield f"primes; prime {in_p}; give {in_p}"
            return
        coefficients = polynomial(in_k, "k")
        if coefficients and len(coefficients) == 2:
            b, a = coefficients
            if a.denominator == b.denominator == 1 and a > 1:
                yield f"primes; mod {a} {b % a}"
            return
        # start where it increases, and is above 1
        values = [value(in_k, {"k": x}) for x in range(12)]
        start = next((x for x in range(10) if None not in values[x:] and values[x] > 1
                      and all(a < b for a, b in zip(values[x:], values[x + 1:]))), None)
        if start is not None:
            yield f"values {start} {in_k}"
            yield f"values {start + 1} {in_k}"
    elif len(used) == 2 and (inside := formula(text, used)):
        if found := form(inside, *used):
            d, coefficients = found
            shape = f"{d} " + " ".join(map(str, coefficients))
            where = ["nonneg", "pos", "all"] if "nonneg" in rest or ">" in rest else ["all", "nonneg", "pos"]
            for choice in where:
                yield f"form {choice} {shape}"


KINDS = (residues, squares, powers, orders, written, made, digits, members, also_prime, gaps, of_form)


def searches(name):
    """The searches for this name, the most likely one first."""
    name = re.sub(r"\s+", " ", name).strip().rstrip(".")
    # Primes p == 7, 19, 23 (mod 40) such that (p-1)/2 is also prime: a condition for each half of the name
    if match := re.fullmatch(r"(Primes p (?:==|congruent to) .+? \(?mod \d+\)?) such that (.+)", name):
        halves = [searches(match[1]), searches(f"Primes p such that {match[2]}")]
        if all(halves):
            return [first + second.removeprefix("primes") for first in halves[0] for second in halves[1] if second.startswith("primes;")]
    return list(dict.fromkeys(search for kind in KINDS for search in kind(name)))
