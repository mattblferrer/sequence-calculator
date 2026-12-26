"""Compares the formulas of scripts/multiplicative_by_hand.py that were derived by hand, and aren't in the OEIS entry,
with a direct count from the definition, for more numbers than the entries have. Also A357975, whose b-file is wrong.

usage: test_multiplicative_by_hand.py path/to/fit_multiplicative
"""

import subprocess
import sys
from collections import Counter
from itertools import product
from math import gcd, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "scripts"))

from multiplicative_by_hand import BY_HAND, DERIVED, MODULE_DISCRIMINANTS  # noqa: E402

LONG, SHORT = 300, 72  # how many terms, depending on the time it takes


def values(n, f):
    """How often f(x) has each value mod n"""
    return Counter(f(x) % n for x in range(n))


def pairs(n, f, g, total):
    """The number of x and y mod n with f(x) + g(y) = total"""
    second = values(n, g)
    return sum(count * second[(total - a) % n] for a, count in values(n, f).items())


def products(n):
    """How many (b, c) mod n have each product"""
    return Counter(b * c % n for b in range(n) for c in range(n))


def matrices(n, trace_condition, value):
    """The number of 2 X 2 matrices (a b; c d) with b * condition = c * condition = 0, a^2 + bc = value(a) and
    d^2 + bc = value(d), where the condition is a function of a + d"""
    by_condition = {}
    total = 0
    for a, d in product(range(n), repeat=2):
        t = trace_condition(a + d) % n
        if (value(a) - a * a - value(d) + d * d) % n:
            continue
        step = n // gcd(t, n)  # b and c are multiples of it
        if step not in by_condition:
            by_condition[step] = Counter(b * c % n for b in range(0, n, step) for c in range(0, n, step))
        total += by_condition[step][(value(a) - a * a) % n]
    return total


def quaternions(n, squares, condition, value):
    """The number of a+bi+cj+dk whose square a^2 + s1 b^2 + s2 c^2 + s3 d^2 + 2a (bi+cj+dk) is value(a) and has
    condition(a) times bi+cj+dk = 0"""
    total = 0
    for a in range(n):
        step = n // gcd(condition(a) % n, n)
        sums = Counter({0: 1})
        for sign in squares:
            following = Counter()
            for x in range(0, n, step):
                for old, count in sums.items():
                    following[(old + sign * x * x) % n] += count
            sums = following
        total += sums[(value(a) - a * a) % n]
    return total


def cubes_and_square(n):  # x^3 + y^3 = z^2
    cubes, squares = values(n, lambda x: x**3), values(n, lambda z: z * z)
    return sum(c * d * squares[(a + b) % n] for a, c in cubes.items() for b, d in cubes.items())


def sums_of_three_squares(n):
    squares = set(values(n, lambda x: x * x))
    two = {(a + b) % n for a in squares for b in squares}
    return len({(a + b) % n for a in two for b in squares})


def phi(n):
    return sum(gcd(k, n) == 1 for k in range(1, n + 1))


def totient_of_unit_group(n):
    """The product of phi(k) over the cyclic groups in the group of units mod n, each a factor of the next. The number of
    elements with d x = 0 in it is the product of gcd(d, k), so the number of k that a prime power divides follows."""
    units = [u for u in range(1, n + 1) if gcd(u, n) == 1]
    result = 1
    for q in (q for q in range(2, len(units) + 1) if all(q % d for d in range(2, q))):
        if len(units) % q:
            continue
        orders, d, before = [], q, 1  # how many cyclic groups of q^1 or more, q^2 or more, ...
        while True:
            count = sum(pow(u, d, n) == 1 % n for u in units)
            if count == before:
                break
            ratio, groups = count // before, 0
            while ratio > 1:
                ratio, groups = ratio // q, groups + 1
            orders.append(groups)
            before, d = count, d * q
        result *= (q - 1) ** orders[0] * q ** sum(orders[1:])
    return result


def remainders_of_safe_primes(n):  # p = 2q + 1 > 2n + 1, by looking at many
    return len({p % n for p in SAFE_PRIMES if p > 2 * n + 1})


def primes_up_to(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, int(n**0.5) + 1):
        if sieve[p]:
            sieve[p * p::p] = bytes(len(range(p * p, n + 1, p)))
    return sieve


SIEVE = primes_up_to(400000)
SAFE_PRIMES = [p for p in range(5, len(SIEVE)) if SIEVE[p] and SIEVE[p // 2]]


def kronecker_table(discriminant, count):
    """(d / n) for n = 0 to count, from its values at primes: (d / p) = 1 if d is a square mod p"""
    def at_prime(p):
        if discriminant % p == 0:
            return 0
        if p == 2:
            return 1 if discriminant % 8 in (1, 7) else -1
        return 1 if pow(discriminant % p, (p - 1) // 2, p) == 1 else -1
    table = [0, 1] + [0] * (count - 1)
    for n in range(2, count + 1):
        p = next(p for p in range(2, n + 1) if n % p == 0)
        table[n] = at_prime(p) * table[n // p]
    return table


def module_counts(discriminant, count):
    """The product of the zeta function of the quadratic field at s, 2s, 3s, ...: a module over its ring of integers is
    a sum of quotients, which gives a chain of ideals"""
    symbol = kronecker_table(discriminant, count)
    ideals = [0] + [sum(symbol[d] for d in range(1, n + 1) if n % d == 0) for n in range(1, count + 1)]
    result = [0, 1] + [0] * (count - 1)
    k = 1
    while 2**k <= count:
        following = [0] * (count + 1)
        for m in range(1, count + 1):
            i = 1
            while m * i**k <= count:
                following[m * i**k] += result[m] * ideals[i]
                i += 1
        result, k = following, k + 1
    return result[1:]


def count_up_to(count, f):
    return [f(n) for n in range(1, count + 1)]


CURVES = {  # {A-number: (f, g, total)} for the number of solutions of f(x) + g(y) = total mod n
    60457: (lambda x: x * x - x**3, lambda y: y * y + y, 0),
    87412: (lambda x: x**3, lambda y: y**3, 1),
    98513: (lambda x: -x**3 - x, lambda y: y * y, 1),
    182158: (lambda x: x * x + x, lambda y: y * y + y, 1),
    276270: (lambda x: x**3, lambda y: y * y, -1),
}


def expected_terms():
    """{A-number: terms from n = 1 on}"""
    terms = {}
    for id, k in {52273: 4, 52274: 5, 52275: 6, 85310: 7, 85311: 8, 85312: 9, 85313: 10, 85314: 11, 228849: 12}.items():
        terms[id] = count_up_to(LONG, lambda n: len({pow(x, k, n) for x in range(n)}))
    for id, k in {293482: 5, 293483: 6, 293484: 7}.items():
        terms[id] = count_up_to(LONG, lambda n: len({pow(x, k, n) for x in range(1, n + 1) if gcd(x, n) == 1}))
    for id, (f, g, total) in CURVES.items():
        terms[id] = count_up_to(1000, lambda n: pairs(n, f, g, total))
    terms[226756] = count_up_to(SHORT, lambda n: matrices(n, lambda t: t - 1, lambda a: a))  # X^2 = X
    terms[87785] = count_up_to(SHORT, lambda n: matrices(n, lambda t: t, lambda a: -1))  # X^2 = -1
    terms[227628] = count_up_to(SHORT, lambda n: quaternions(n, (-1, -1, -1), lambda a: 2 * a - 1, lambda a: a))
    terms[227867] = count_up_to(SHORT, lambda n: quaternions(n, (-1, -1, -1), lambda a: 2 * a, lambda a: 1))
    terms[236553] = count_up_to(SHORT, lambda n: quaternions(n, (1, 1, -1), lambda a: 2 * a, lambda a: 1))
    terms[227553] = count_up_to(SHORT, lambda n: sum(
        pairs(n, lambda x: x * x, lambda y: -y * y, 1 + z * z) for z in range(n)))
    terms[261928] = count_up_to(200, lambda n: len({(x * y % n, (x + y) % n) for x in range(n) for y in range(x + 1)}))
    terms[155919] = count_up_to(LONG, sums_of_three_squares)
    terms[398964] = count_up_to(343, cubes_and_square)
    terms[327790] = count_up_to(LONG, totient_of_unit_group)
    terms[184997] = count_up_to(150, remainders_of_safe_primes)
    for id, polynomial in {289460: lambda x: x * x + x + 1, 290309: lambda x: x**4 + x**3 + x * x + x + 1}.items():
        terms[id] = count_up_to(LONG, lambda n: sum(gcd(x, n) == 1 == gcd(polynomial(x), n) for x in range(1, n + 1)))
    for id, discriminant in MODULE_DISCRIMINANTS.items():
        terms[id] = module_counts(discriminant, 2000)
    return terms


def half_prime_indices(largest):
    """A357975 from its definition, for n = 1 to largest: each prime(k) that divides n becomes prime(floor(k/2)), or 1"""
    primes = [n for n in range(2, largest + 1) if all(n % d for d in range(2, isqrt(n) + 1))]
    terms = [1] * (largest + 1)
    for k, p in enumerate(primes, 1):
        for power in (p**e for e in range(1, largest.bit_length()) if p**e <= largest):
            for n in range(power, largest + 1, power):
                terms[n] *= primes[k // 2 - 1] if k > 1 else 1
    return terms[1:]


def main():
    lines = []
    terms = expected_terms()
    assert terms.keys() == DERIVED, "each derived formula needs a direct count, and only those are marked"
    lists = [(id, 1, found) for id, found in terms.items()]
    # Larger prime powers. For A398964, the formula in the entry is wrong at 7^4.
    lists += [(398964, n, [cubes_and_square(n)]) for n in (2**10, 3**6, 5**4, 7**4, 11**3)]
    lists += [(id, n, [pairs(n, f, g, total)]) for id, (f, g, total) in CURVES.items()
              for n in (2**13, 3**8, 5**5, 7**4, 11**3, 31**2, 31**3)]
    lists.append((357975, 1, half_prime_indices(3000)))  # its b-file is wrong from n = 233 on (D23)
    for id, start, found in lists:
        assert len(BY_HAND[id]) == 2, f"A{id:06} has coefficients"
        lines.append(f"A{id:06}\t{start}\t{' '.join(map(str, found))}\t||{BY_HAND[id][0]}\n")
    result = subprocess.run([sys.argv[1]], input="".join(lines), check=True, capture_output=True, text=True)
    answers = result.stdout.splitlines()
    assert len(answers) == len(lines)
    wrong = [answer for answer in answers if answer.split("\t")[1] != "fits"]
    assert not wrong, "\n".join(wrong)
    print(f"{len(terms)} formulas agree with a direct count")


if __name__ == "__main__":
    main()
