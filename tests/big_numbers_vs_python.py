"""Checks the big number code against Python's integers on random inputs.

usage: python big_numbers_vs_python.py path/to/math_tool [seed]
"""

import math
import random
import subprocess
import sys

sys.set_int_max_str_digits(0)


def divide(a, b):  # truncates toward zero, unlike Python's //
    q = abs(a) // abs(b)
    return -q if (a < 0) != (b < 0) else q


def is_root(r, a, k):  # checking a root is much faster than finding it
    if k >= a.bit_length():
        return r == min(a, 1)
    return r >= 0 and r**k <= a < (r + 1) ** k


def logarithm(a, b):
    e, power = 0, b
    while power <= a:
        e, power = e + 1, power * b
    return e


def digit_sum(a, b):
    total = 0
    while a:
        a, digit = divmod(a, b)
        total += digit
    return total


def remove_factor(a, b):  # (how often b goes into a, what is left)
    count = 0
    while a % b == 0:
        a, count = a // b, count + 1
    return count, a


REFERENCE = {
    "add": lambda a, b: a + b,
    "sub": lambda a, b: a - b,
    "mul": lambda a, b: a * b,
    "div": divide,
    "mod": lambda a, b: a - b * divide(a, b),
    "gcd": math.gcd,
    "pow": lambda a, b: a**b,
    "log": logarithm,
    "binomial": math.comb,
    "range": lambda a, count: math.prod(range(a, a + count)),
    "and": lambda a, b: a & b,
    "or": lambda a, b: a | b,
    "xor": lambda a, b: a ^ b,
    "digit_sum": digit_sum,
    "times": lambda a, b: remove_factor(a, b)[0],
    "without": lambda a, b: remove_factor(a, b)[1],
    "size": lambda a, b: len(str(abs(a))) if a else 0,
}


def number(rng, digits):
    """A random integer of up to that many digits, often next to a power of 2 or 10, where carries happen."""
    kind = rng.randrange(6)
    if kind == 0:
        value = 2 ** rng.randrange(int(digits * 3.3) + 1) + rng.randrange(-2, 3)
    elif kind == 1:
        value = 10 ** rng.randrange(digits + 1) + rng.randrange(-2, 3)
    else:
        value = rng.randrange(10 ** rng.randrange(1, digits + 1))
    return value if rng.randrange(2) else -value


def make_cases(rng):
    for digits, count in ((3, 300), (20, 800), (60, 300), (700, 60), (5000, 6), (40000, 1)):
        for _ in range(count):
            a, b = number(rng, digits), number(rng, rng.choice((digits, max(1, digits // 2), 12)))
            c = rng.choice((2, 3, 10, 16, 1000, 10**9 + 7, 2**62, 10**20 + 1))
            for name in ("add", "sub", "mul", "and", "or", "xor", "size"):
                yield name, a, b
            if b:
                yield "div", a, b
                yield "mod", a, b
                yield "div", a * b + rng.randrange(-1, 2), b
            if digits <= 5000:
                yield "gcd", a * c, b * c
                yield "gcd", a * c, a // 7 * c + 1  # nearly a small fraction
                yield "digit_sum", abs(a), c
                yield "log", abs(a) + 1, c
                if a:
                    yield "times", a * c ** rng.randrange(20), c
                    yield "without", a * c ** rng.randrange(20), c
            k = rng.choice((2, 2, 3, 5, 17, 100))
            yield "root", abs(a), k
            if digits <= 700:
                exact = abs(a) ** k
                for near in (exact - 1, exact, exact + 1):
                    if near >= 0:
                        yield "root", near, k
                yield "pow", a, k
                n = abs(a) + 1
                yield "binomial", n, rng.randrange(min(n, 150) + 1)
                yield "range", n, rng.randrange(60)
    for digits in (540, 549, 576, 585, 1152, 1161, 4608, 20000, 300000):  # long products, also of the largest digits
        a, nines = rng.randrange(10 ** (digits - 1), 10**digits), 10**digits - 1
        for b in (a, a + 1, nines, rng.randrange(10 ** (digits // 3))):
            yield "mul", a, b
        yield "mul", nines, nines
        yield "div", a * nines + a - 1, a
    for n, k in ((2000, 1000), (5000, 137), (30000, 14000), (10**9, 400), (10**30, 150)):
        yield "binomial", n, k
    yield "range", 1, 20000
    yield "range", 10**25, 301
    yield "pow", 7, 100000
    yield "times", 6**20000, 2
    yield "root", 10**50000 - 1, 777


def main():
    rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 20261225)
    cases = list(make_cases(rng))
    lines = "".join(f"{name} {a} {b}\n" for name, a, b in cases)
    output = subprocess.run([sys.argv[1]], input=lines, capture_output=True, text=True, check=True).stdout.split("\n")
    wrong = 0
    for (name, a, b), actual in zip(cases, output, strict=False):
        if name == "root":
            right, expected = is_root(int(actual), a, b), "the floor of the root"
        else:
            expected = str(REFERENCE[name](a, b))
            right = actual == expected
        if not right:
            wrong += 1
            if wrong <= 10:
                print(f"{name} {str(a)[:80]} {str(b)[:80]}\n  got      {actual[:80]}\n  expected {expected[:80]}")
    if len(output) != len(cases) + 1:
        print(f"expected {len(cases)} results, got {len(output) - 1}")
        wrong += 1
    print(f"{len(cases)} cases, {wrong} wrong")
    return 1 if wrong else 0


if __name__ == "__main__":
    sys.exit(main())
