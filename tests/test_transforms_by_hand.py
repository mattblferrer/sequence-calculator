"""Compares every formula and transform of scripts/transforms_by_hand.py with a direct calculation of the sequence, for more
terms than the entry has. Also the sequences of src/native/transform_functions.cpp and similar ones that need fractions.
The others in C++ are in test_transforms.cpp. The calculations here go another way: they count, or use another recurrence or series.

usage: python test_transforms_by_hand.py path/to/seqcalc
"""

import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import cache
from itertools import accumulate
from math import comb, factorial, gcd, isqrt, lcm, pi, prod
from pathlib import Path

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

from recurrences import csv_line, write_table  # noqa: E402
from transforms_by_hand import BY_HAND  # noqa: E402

COUNT = 60  # terms
SECONDS = "300"  # for one sequence. In the sanitizer build on a busy computer, A001467 can take more than the usual 10


# ---- help ----

def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


PRIMES = [n for n in range(2, 3000) if is_prime(n)]


def moebius(n):
    factors = [p for p in PRIMES if n % p == 0]
    return 0 if any(n % (p * p) == 0 for p in factors) else (-1) ** len(factors)


def differences(terms, times):
    for _ in range(times):
        terms = [b - a for a, b in zip(terms, terms[1:])]
    return terms


def convolution(a, b):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(min(len(a), len(b)))]


def inverse(series):
    """1 / a power series, with fractions"""
    result = [Fraction(1) / series[0]]
    for n in range(1, len(series)):
        result.append(-sum(series[k] * result[n - k] for k in range(1, n + 1)) * result[0])
    return result


@cache
def bernoulli(n):
    if n == 0:
        return Fraction(1)
    return -sum(comb(n + 1, k) * bernoulli(k) for k in range(n)) / (n + 1)


def catalan(n):
    return comb(2 * n, n) // (n + 1)


def fibonacci(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


@cache
def bell(n):
    return 1 if n == 0 else sum(comb(n - 1, k) * bell(k) for k in range(n))


@cache
def zigzag(n):  # up-down permutations, A000111
    return 1 if n < 2 else sum(comb(n - 1, k) * zigzag(k) * zigzag(n - 1 - k) for k in range(n)) // 2


# ---- the transforms, from their sums ----

def binomial_transform(b):
    return [sum(comb(n, k) * b[k] for k in range(n + 1)) for n in range(len(b))]


def boustrophedon(b):
    return [sum(comb(n, k) * b[k] * zigzag(n - k) for k in range(n + 1)) for n in range(len(b))]


def of(b):  # b: a function of n = 0, 1, 2, ...
    return lambda count: boustrophedon([b(n) for n in range(count)])


def after_1(b):  # with a 1 in front of it
    return of(lambda n: b(n - 1) if n else 1)


def shifted(transform, start):
    """The sequence that starts like this and is its own transform without the first terms"""
    def terms(count):
        a = list(start)
        while len(a) < count:
            a.append(transform(a)[len(a) - len(start)])
        return a
    return terms


# ---- the others ----

def hits(circle, stay, first):
    """Permutations of n with exactly "stay" of the i at i or i + 1, where n + 1 is 1 on a circle, and nowhere in a row.
    The ways to choose k places that don't get in each other's way are the k-matchings of a circle or a row."""
    @cache
    def in_a_row(points, k):
        if k == 0:
            return 1
        return 0 if points < 2 * k else in_a_row(points - 1, k) + in_a_row(points - 2, k - 1)

    def ways(n, k):
        if circle:  # the edge between the first and the last point is used, or not
            return in_a_row(2 * n, k) + (in_a_row(2 * n - 2, k - 1) if k else 0)
        return in_a_row(2 * n, k)

    def term(n):
        return sum((-1) ** (k - stay) * comb(k, stay) * ways(n, k) * factorial(n - k) for k in range(stay, n + 1))
    return lambda count: [term(n) for n in range(first, first + count)]


def menage_sums(count):
    b = [1, -1] + hits(True, 0, 2)(count)
    return [1, 1] + [b[n + 1] + b[n] + b[n - 1] for n in range(2, count)]


def record_circles(value):
    def terms(_):
        size, circles = 250000, [0] * 250000
        for x in range(-500, 501):
            for y in range(-500, 501):
                if x * x + y * y < size:
                    circles[x * x + y * y] += 1
        found, record = [], 1  # for m = 0, which isn't in the sequence
        for m, points in enumerate(accumulate(circles)):
            if abs(points - pi * m) > record:
                record = abs(points - pi * m)
                found.append(value(points, m))
        assert len(found) > 70
        return found
    return terms


def orbits(n, turn_over):
    """Rows of 2n colors on a circle, up to turning it, swapping the colors, and maybe turning it over, by Burnside's lemma"""
    if n == 0:
        return 1
    size, total, maps = 2 * n, 0, []
    for shift in range(size):
        maps.append([(i + shift) % size for i in range(size)])
        if turn_over:
            maps.append([(shift - i) % size for i in range(size)])
    for places in maps:
        lengths, seen = [], set()
        for start in range(size):
            length, i = 0, start
            while i not in seen:
                seen.add(i)
                i, length = places[i], length + 1
            if length:
                lengths.append(length)
        total += 2 ** len(lengths) * (1 + all(length % 2 == 0 for length in lengths))  # with the colors swapped too
    return total // (2 * len(maps))


def genocchi_medians(count):
    """A005439, from Seidel's triangle: sums from the right and from the left in turn"""
    row, found = [1], []
    while len(found) < count:
        from_right = list(accumulate(reversed(row)))[::-1]
        found.append(from_right[0])
        row = list(accumulate(from_right))
        row.append(row[-1])
    return found


def reciprocals(power):
    """(n+1)!^p times the sum of all products of p numbers from 1, 1/2, ..., 1/(n+1), with repeats"""
    def terms(count):
        found, sums = [], [Fraction(1)] + [Fraction(0)] * power
        for m in range(1, count + 2):
            for degree in range(1, power + 1):
                sums[degree] += sums[degree - 1] / m
            found.append(sums[power] * factorial(m) ** power)
        return found[1:]
    return terms


def eulerian(k):
    def terms(count):
        row, found = [0, 1], []  # n = 1
        for n in range(2, k + count + 1):
            found += [row[k]] if n > k else []
            row = [0] + [j * (row[j] if j < n else 0) + (n - j + 1) * row[j - 1] for j in range(1, n + 1)]
        return found[:count]
    return terms


def swapping_classes(variables):
    """Functions of some switches, up to their order and turning any of them around (A000616)"""
    from itertools import permutations
    left, count = set(range(2 ** 2 ** variables)), 0
    maps = [[sum((point >> order[i] & 1) << i for i in range(variables)) ^ turned for point in range(2 ** variables)]
            for order in permutations(range(variables)) for turned in range(2 ** variables)]
    while left:
        function = next(iter(left))
        left -= {sum((function >> places[point] & 1) << point for point in range(2 ** variables)) for places in maps}
        count += 1
    return count


def rows_without_00(n):
    """Circles of n zeros and ones without 00 next to each other, that look different after every turn, up to turns"""
    count = 0
    for bits in range(2 ** n):
        turned = [(bits >> i | bits << (n - i)) & (2 ** n - 1) for i in range(n)]
        count += len(set(turned)) == n and bits | turned[1 % n] == 2 ** n - 1
    return count // n


def golomb(count):
    a = [0, 1]
    while len(a) <= count:
        a.append(1 + a[len(a) - a[a[-1]]])
    return a[1:]


def legendre(back):
    def terms(count):
        before, now, found = [Fraction(1)], [Fraction(0), Fraction(1)], []
        for m in range(1, count + 2 * back):
            up = [Fraction(0)] + now
            before, now = now, [((2 * m + 1) * up[i] - m * (before[i] if i < len(before) else 0)) / (m + 1)
                                for i in range(m + 2)]
            if m + 1 >= 2 * back:
                multiple = lcm(*(c.denominator for c in now))
                found.append(abs(now[m + 1 - 2 * back] * multiple))
        return found
    return terms


def odd_squares(count):
    """The coefficient of x^2 in (x + 1^2) (x + 3^2) ... with n + 2 factors"""
    p, found = [1, 0, 0], []
    for i in range(count + 2):
        square = (2 * i + 1) ** 2
        p = [p[0] * square, p[1] * square + p[0], p[2] * square + p[1]]
        found.append(p[2])
    return found[1:count + 1]


def at_a_half(n):
    """2^n times the Bernoulli polynomial of n at 1/2"""
    return sum(comb(n, k) * bernoulli(k) * 2 ** k for k in range(n + 1))


def logarithmic(count):  # x / log(1 + x)
    return inverse([Fraction((-1) ** k, k + 1) for k in range(count)])


def adams(count):  # -x / ((1 - x) log(1 - x))
    return list(accumulate(inverse([Fraction(1, k + 1) for k in range(count)])))


def odd_prime_sums(count):
    a = [1]
    while len(a) < count:
        a.append(sum(a[len(a) - p] for p in PRIMES[1:] if p <= len(a)))
    return a


def wythoff_swaps(count):
    a, places = {0: 0}, 0
    for n in range(count):
        if n not in a:
            places += 1
            a[n], a[n + places] = n + places, n
    return [a[n] for n in range(count)]


def numerators(terms):
    return [Fraction(term).numerator for term in terms]


def denominators(terms):
    return [Fraction(term).denominator for term in terms]


def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def irreducible(n):  # A001037
    return sum(moebius(n // d) * 2 ** d for d in range(1, n + 1) if n % d == 0) // n


# {A-number: (offset, first terms in the row, how to calculate the first "count" terms)}. For some, that takes too long for
# as many, so they give fewer.
DIRECT = {
    36: (1, "", record_circles(lambda points, m: round(points - pi * m))),
    38: (0, "", lambda count: [2] + [0] * (count - 1)),
    116: (0, "1", lambda count: [orbits(n, False) for n in range(32)]),
    117: (0, "", lambda count: [orbits(n, True) for n in range(32)]),
    270: (0, "1 1", menage_sums),
    323: (1, "", record_circles(lambda points, m: points)),
    366: (1, "", lambda count: [a // 2 ** n for n, a in enumerate(genocchi_medians(count))]),
    367: (0, "", lambda count: numerators(bernoulli(2 * n) for n in range(count))),
    385: (1, "", lambda count: convolution([sigma(n) for n in range(1, count + 1)], [sigma(n) for n in range(1, count + 1)])),
    618: (0, "2", lambda count: [2] + differences([swapping_classes(n) for n in range(5)], 1)),
    660: (0, "", after_1(lambda n: n + 1)),
    661: (0, "", shifted(boustrophedon, [1, 0])),
    667: (0, "", of(lambda n: 1)),
    674: (0, "", after_1(lambda n: 2)),
    687: (0, "", after_1(fibonacci)),
    697: (0, "", after_1(lambda n: (n + 1) ** 2)),
    708: (0, "", lambda count: [zigzag(n + 1) - 2 * zigzag(n) for n in range(count)]),
    718: (0, "", after_1(lambda n: comb(n + 2, 2))),
    732: (0, "", after_1(lambda n: PRIMES[n])),
    734: (0, "", after_1(lambda n: 2 ** n)),
    736: (0, "", after_1(catalan)),
    737: (0, "", of(lambda n: n + 1)),
    738: (0, "", of(fibonacci)),
    744: (0, "", of(lambda n: fibonacci(n + 1))),
    745: (0, "", of(lambda n: (n + 1) ** 2)),
    746: (0, "", of(lambda n: comb(n + 2, 2))),
    752: (0, "", of(lambda n: 2 ** n)),
    753: (0, "", of(catalan)),
    754: (0, "", of(lambda n: 2 * n + 1)),
    756: (0, "", of(lambda n: int(n < 2))),
    764: (0, "", of(bell)),
    779: (1, "", lambda count: [2 * prod(range(1, 2 * n, 2)) - prod(range(2, 2 * n, 2)) for n in range(1, count + 1)]),
    994: (0, "", shifted(binomial_transform, [1, 0])),
    995: (0, "", shifted(binomial_transform, [0, 1])),
    996: (0, "", shifted(binomial_transform, [1, 0, 0])),
    1036: (1, "", lambda count: list(accumulate([1] + [irreducible(n) for n in range(2, count + 1)]))),
    1067: (1, "", lambda count: numerators(bernoulli(2 * n) / (2 * n) for n in range(1, count + 1))),
    1461: (1, "", lambda count: list(accumulate(rows_without_00(n) for n in range(1, 17)))),
    1463: (1, "", lambda count: list(accumulate(golomb(2000)))),
    1825: (0, "1 35 1974", odd_squares),
    1850: (0, "1 3", lambda count: [sum(comb(n, k) * comb(n + k, k) for k in range(n + 1)) for n in range(count)]),
    1896: (0, "", lambda count: numerators(at_a_half(2 * n) for n in range(count))),
    1897: (0, "", lambda count: denominators(at_a_half(2 * n) for n in range(count))),
    2125: (0, "", lambda count: convolution(odd_prime_sums(count), odd_prime_sums(count))),
    2206: (-1, "", lambda count: numerators(logarithmic(count))),
    2207: (-1, "", lambda count: denominators(logarithmic(count))),
    2208: (0, "", lambda count: numerators(adams(count))),
    2209: (0, "", lambda count: denominators(adams(count))),
    2251: (0, "0", lambda count: wythoff_swaps(3000)),
}
DIRECT |= {id: (offset, "", hits(circle, stay, offset)) for id, circle, stay, offset in [
    (159, True, 3, 3), (181, True, 4, 4), (185, True, 5, 5), (222, False, 2, 0), (386, False, 3, 0), (450, False, 4, 4)]}
DIRECT |= {id: (1, "", reciprocals(power)) for id, power in [(424, 2), (1236, 3), (1237, 4), (1238, 5)]}
DIRECT |= {id: (k, "", eulerian(k)) for id, k in [(505, 5), (514, 6), (1243, 7), (1244, 8)]}
DIRECT |= {id: (0, "", lambda count, times=times: differences([factorial(n) for n in range(count + times)], times))
           for id, times in [(1564, 2), (1565, 3), (1688, 4), (1689, 5)]}
DIRECT |= {id: (0, "", legendre(back)) for id, back in [(1800, 1), (1801, 2), (1802, 3)]}


# ---- sequences in C++ that need fractions ----

def power(series, exponent):
    result = [Fraction(1)] + [Fraction(0)] * (len(series) - 1)
    for _ in range(exponent):
        result = convolution(result, series)
    return result


def bernoulli_polynomial_denominators(count):
    """B(s)(x) / s! is the coefficient of t^s in exp(x log(t / (exp(t) - 1)))."""
    f = [bernoulli(k) / factorial(k) for k in range(count)]
    slope = convolution([k * f[k] for k in range(1, count)], inverse(f))
    log = [Fraction(0)] + [slope[k - 1] / k for k in range(1, count)]
    powers = [power(log, 0)]
    for _ in range(1, count):
        powers.append(convolution(powers[-1], log))
    return [lcm(*((powers[j][s] * factorial(s) / factorial(j)).denominator for j in range(s + 1))) for s in range(count)]


def cosech_constant(n):
    """The constant term of (cosech(x) / 2)^(2n), as Istvan Mezo says in A002195"""
    ratio = inverse([Fraction(1, factorial(2 * k + 1)) for k in range(n + 1)])  # x / sinh(x), in powers of x^2
    return power(ratio, 2 * n)[n] / 4 ** n


def arcsine_terms(count):
    """The coefficients of 1/x - 1/(sqrt(x) arcsin(sqrt(x))), as Vladeta Jovovic says in A002197. These here are for 4x."""
    arcsine = [Fraction(comb(2 * k, k), 4 ** k * (2 * k + 1)) for k in range(count + 1)]
    return [-term / 4 ** (n + 1) for n, term in enumerate(inverse(arcsine)[1:])]


@cache
def cotesian(n):
    """The weights of the Newton-Cotes rule for n + 1 points, divided by n"""
    weights = []
    for k in range(n + 1):
        p = [Fraction(1)]
        for j in range(n + 1):
            if j != k:  # times (x - j) / (k - j)
                p = [(a - j * b) / (k - j) for a, b in zip([Fraction(0)] + p, p + [Fraction(0)])]
        weights.append(sum(c * Fraction(n) ** i / (i + 1) for i, c in enumerate(p)))
    return weights


def cotesian_numerators(k, first):
    def term(n):
        weights = cotesian(n)
        return weights[k] * lcm(*(weight.denominator for weight in weights)) if k <= n else 0
    return lambda count: [term(n) for n in range(first, 25)]


def signed_fractions_of_pi(_):
    places = 10 ** 9000
    arctan = lambda x: sum((-1) ** k * places // ((2 * k + 1) * x ** (2 * k + 1)) for k in range(6500 if x == 5 else 2000))
    left, found = Fraction(4 * (4 * arctan(5) - arctan(239)), places), []
    for _ in range(14):
        found.append(max(round(1 / left), 1) if left > 0 else round(1 / left))
        left -= Fraction(1, found[-1])
        left = Fraction(round(left * places), places)
    return found


IN_CPP = {
    1467: (0, signed_fractions_of_pi),
    1898: (0, lambda count: bernoulli_polynomial_denominators(36)),
    2177: (1, cotesian_numerators(0, 1)),
    2178: (1, cotesian_numerators(1, 1)),
    2179: (2, cotesian_numerators(2, 1)),  # its offset is one too large
    2195: (0, lambda count: numerators(cosech_constant(n) for n in range(24))),
    2196: (0, lambda count: denominators(cosech_constant(n) for n in range(24))),
    2197: (0, lambda count: numerators(arcsine_terms(105))),
    2198: (0, lambda count: denominators(arcsine_terms(105))),
}


def main():
    seqcalc = str(Path(sys.argv[1]).resolve())
    with tempfile.TemporaryDirectory() as folder:
        tables = Path(folder) / "tables"
        shutil.copytree(ROOT / "web" / "data" / "tables", tables)

        def terms(id, first, last):
            command = [seqcalc, f"A{id:06}", f"{first}..{last}", "--data", folder, "--time", SECONDS]
            result = subprocess.run(command, capture_output=True, text=True)
            assert result.returncode == 0, (id, result.stderr)
            return [int(line.split()[1]) for line in result.stdout.splitlines()]

        # The direct calculation starts at n = 2 there, where the circle doesn't go through the same place twice.
        direct = DIRECT | {33: (1, "", lambda count: terms(33, 1, 1) + hits(True, 2, 2)(count - 1))}
        # Turned around: these times the other sequence have to give 1, 0, 0, ..., and the convolution with itself
        direct[2039] = 0, "", lambda count: numerators(inverse(terms(143348, 1, count)))
        direct[2122] = 0, "", lambda count: convolution(terms(2121, 0, count - 1), terms(2121, 0, count - 1))
        assert set(direct) == set(BY_HAND), set(direct) ^ set(BY_HAND)
        rows = [(id, csv_line([f"A{id:06}", offset, "transform", "", 100000, first, BY_HAND[id]]))
                for id, (offset, first, _) in direct.items()]
        write_table(tables, rows, stays=lambda row: int(row["sequence"][1:]) not in direct)
        direct |= {id: (offset, "", calculate) for id, (offset, calculate) in IN_CPP.items()}
        for id, (offset, _, calculate) in sorted(direct.items()):
            expected = [int(term) for term in calculate(COUNT)]
            found = terms(id, offset, offset + len(expected) - 1)
            wrong = [offset + i for i, (a, b) in enumerate(zip(found, expected, strict=True)) if a != b]
            assert not wrong, f"A{id:06}: {found[:8]} instead of {expected[:8]}, first at n = {wrong[0]}"


if __name__ == "__main__":
    main()
    print("ok")
