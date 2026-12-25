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

// A010060, Thue-Morse, whether the number of ones in binary is odd: https://oeis.org/A010060
static Num thue_morse(const Num &n, Limits &limits) { return binary_ones(n, limits) % 2; }

// A001285, the same with 1 and 2 instead of 0 and 1: https://oeis.org/A001285
static Num thue_morse_1_2(const Num &n, Limits &limits) { return thue_morse(n, limits) + 1; }

// A070939, length of n in binary: https://oeis.org/A070939
static Num binary_length(const Num &n, Limits &limits) {
    if (n.is_small()) return n.is_zero() ? 1 : 64 - __builtin_clzll(n.small());
    return big_log(n.to_big(), 2, limits) + 1;
}

// A005811, runs of equal digits in binary: https://oeis.org/A005811
// n xor (n / 2) has a one where a digit differs from the one before it, and one for the first digit.
static Num binary_runs(const Num &n, Limits &limits) {
    if (n.is_small()) return __builtin_popcountll(n.small() ^ (n.small() >> 1));
    return digit_sum(bitwise(n.to_big(), (n / 2).to_big(), BitOp::Xor, limits), 2, limits);
}

vector<NativeSequence> digit_functions() {
    return {
        {10060, 0, nullopt, thue_morse, "Converts n to binary: 1 if the number of ones is odd, otherwise 0."},
        {1285, 0, nullopt, thue_morse_1_2, "Converts n to binary: 2 if the number of ones is odd, otherwise 1."},
        {70939, 0, nullopt, binary_length, "The logarithm of n to base 2, rounded down, plus 1."},
        {5811, 0, nullopt, binary_runs,
         "Compares each binary digit of n with the next one, with n xor (n / 2), and counts the changes."},
    };
}
