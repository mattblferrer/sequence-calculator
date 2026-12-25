// Sequences about the digits of n, or about repeating a simple step on it. They work for n of any size.

#include "native/native.hpp"
#include "num/big_math.hpp"

// A000120, number of ones in binary: https://oeis.org/A000120
Num binary_ones(const Num &n, Limits &limits) {
    if (n.is_small()) return __builtin_popcountll(n.small());
    return digit_sum(n.to_big(), 2, limits);
}

// A006577, steps of n -> n / 2 (even) or 3n + 1 (odd) until 1: https://oeis.org/A006577
Num collatz_steps(const Num &n, Limits &limits) {
    ll steps = 0;
    for (Num x = n; x != Num(1); steps++) {
        limits.tick(x.limbs());
        x = x.is_odd() ? x * 3 + 1 : x / 2;
    }
    return steps;
}
