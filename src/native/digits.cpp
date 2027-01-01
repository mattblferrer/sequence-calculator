// Sequences about the digits of n, or about repeating a simple step on it. They work for n of any size.

#include <cmath>

#include "native/tools.hpp"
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

// A000523, floor(log2(n)): https://oeis.org/A000523
static Num binary_log(const Num &n, Limits &limits) { return binary_length(n, limits) - 1; }

// A023416, zeros in binary: https://oeis.org/A023416
static Num binary_zeros(const Num &n, Limits &limits) { return binary_length(n, limits) - binary_ones(n, limits); }

// A005187, n + floor(n/2) + floor(n/4) + ...: https://oeis.org/A005187
// Legendre: that is 2n minus the number of ones of n.
static Num sum_of_halves(const Num &n, Limits &limits) { return n * 2 - binary_ones(n, limits); }

// A003188, Gray code: https://oeis.org/A003188
static Num gray_code(const Num &n, Limits &limits) {
    if (n.is_small()) return n.small() ^ (n.small() >> 1);
    return bitwise(n.to_big(), (n / 2).to_big(), BitOp::Xor, limits);
}

// A054429, the numbers from 2^k to 2^(k + 1) - 1 in reverse order: https://oeis.org/A054429
static Num reversed_blocks(const Num &n, Limits &limits) {
    return Num(big_pow(2, binary_log(n, limits).small(), limits)) * 3 - 1 - n;
}

// A007953, sum of the decimal digits: https://oeis.org/A007953
static Num decimal_digit_sum(const Num &n, Limits &limits) { return digit_sum(n.to_big(), 10, limits); }

// A055642, number of decimal digits: https://oeis.org/A055642
static Num decimal_length(const Num &n, Limits &) { return n.is_zero() ? 1 : n.digits(); }

// A004086, the decimal digits backward: https://oeis.org/A004086
static Num decimal_reversal(const Num &n, Limits &) {
    string text = n.to_string();
    return Num(string(text.rbegin(), text.rend()));
}

// the digits of n in binary, the lowest first; none for 0
static vector<ll> bits_of(const Num &n, Limits &limits) {
    vector<ll> bits = to_base(n.to_big(), 2, limits);
    while (!bits.empty() && bits.back() == 0) bits.pop_back();
    return bits;
}

// A007088, n written in binary, read as a decimal number: https://oeis.org/A007088
static Num binary_as_decimal(const Num &n, Limits &limits) {
    limits.check_digits((double)binary_length(n, limits).small());
    string text;
    for (ll bit : bits_of(n, limits)) text += char('0' + bit);
    return text.empty() ? Num(0) : Num(string(text.rbegin(), text.rend()));
}

// ---- digits that say which primes to multiply ----

// multiplies primes, after a check that the product isn't too long
static Num checked_product(const vector<ll> &primes, Limits &limits) {
    double digits = 0;
    for (ll p : primes) digits += log10((double)p);
    limits.tick((ll)primes.size());
    limits.check_digits(digits - 1);
    return product_of(primes, limits);
}

// A019565, the product of prime(k + 1) for every one in place k of n in binary: https://oeis.org/A019565
static Num primes_at_ones(const Num &n, Limits &limits) {
    const vector<ll> bits = bits_of(n, limits);
    const Primes primes = first_primes((ll)bits.size(), limits);
    vector<ll> chosen;
    for (size_t k = 0; k < bits.size(); k++)
        if (bits[k]) chosen.push_back(primes[k]);
    return checked_product(chosen, limits);
}

// The product of prime(k + 1) for every one in these digits, where k is the number of zeros below it.
static Num primes_by_zeros(const vector<ll> &bits, Limits &limits) {
    const Primes primes = first_primes((ll)bits.size() + 1, limits);
    vector<ll> chosen;
    size_t zeros = 0;
    for (ll bit : bits) {
        if (bit) chosen.push_back(primes[zeros]);
        else zeros++;
    }
    return checked_product(chosen, limits);
}

// A005940, Doudna sequence: https://oeis.org/A005940
static Num doudna(const Num &n, Limits &limits) { return primes_by_zeros(bits_of(n - 1, limits), limits); }

// A163511: https://oeis.org/A163511, "Formula": a(n) = A005940(1 + A054429(n))
// A054429 changes every binary digit but the first one.
static Num mirrored_doudna(const Num &n, Limits &limits) {
    vector<ll> bits = bits_of(n, limits);
    for (size_t k = 0; k + 1 < bits.size(); k++) bits[k] = 1 - bits[k];
    return primes_by_zeros(bits, limits);
}

// A276086: https://oeis.org/A276086
// In primorial base, n = d1 + d2 2 + d3 2*3 + d4 2*3*5 + ... with each digit below the k-th prime. The result is the
// product of prime(k)^dk.
static Num primorial_base_exp(const Num &n, Limits &limits) {
    BigInt rest = n.to_big();
    vector<ll> chosen;
    for (ll p = 2; !rest.is_zero(); p = next_prime(p)) {
        limits.tick(20 + 2 * (ll)rest.a.size());
        chosen.insert(chosen.end(), rest.mod_small(p), p);
        rest /= p;
    }
    return checked_product(chosen, limits);
}

// A014486, numbers with as many ones as zeros in binary, and never more zeros than ones from the left:
// https://oeis.org/A014486
// There are Catalan(k) of them with 2k digits. It chooses the digits from the left, and a 0 comes before a 1.
static Num balanced_binary(const Num &n, Limits &) {
    static constexpr int MOST = 37;
    using Table = vector<vector<i128>>;
    static const Table WAYS = [] {  // [left][open]: ways to go on with "left" digits, if there are "open" more ones
        Table ways(2 * MOST + 1, vector<i128>(2 * MOST + 2));
        ways[0][0] = 1;
        for (int left = 1; left <= 2 * MOST; left++)
            for (int open = 0; open <= 2 * MOST; open++)
                ways[left][open] = (open ? ways[left - 1][open - 1] : 0) + ways[left - 1][open + 1];
        return ways;
    }();
    i128 place = n.small(), result = 0;
    int k = 0;
    for (; place >= WAYS[2 * k][0]; k++) place -= WAYS[2 * k][0];
    int open = 0;
    for (int left = 2 * k - 1; left >= 0; left--) {
        const i128 with_zero = open ? WAYS[left][open - 1] : 0;
        const bool one = place >= with_zero;
        if (one) place -= with_zero;
        open += one ? 1 : -1;
        result = result * 2 + one;
    }
    return to_num(result);
}

vector<NativeSequence> digit_functions() {
    return {
        {10060, 0, nullopt, thue_morse, "Converts n to binary: 1 if the number of ones is odd, otherwise 0."},
        {1285, 0, nullopt, thue_morse_1_2, "Converts n to binary: 2 if the number of ones is odd, otherwise 1."},
        {70939, 0, nullopt, binary_length, "The logarithm of n to base 2, rounded down, plus 1."},
        {5811, 0, nullopt, binary_runs,
         "Compares each binary digit of n with the next one, with n xor (n / 2), and counts the changes."},
        {523, 1, nullopt, binary_log, "The logarithm of n to base 2, rounded down."},
        {23416, 0, nullopt, binary_zeros, "The length of n in binary, minus the number of ones."},
        {5187, 0, nullopt, sum_of_halves, "2n minus the number of ones of n in binary."},
        {3188, 0, nullopt, gray_code, "n xor (n / 2)."},
        {54429, 1, nullopt, reversed_blocks, "3 * 2^k - 1 - n, where 2^k is the largest power of 2 up to n."},
        {7953, 0, nullopt, decimal_digit_sum, "Adds up the decimal digits of n."},
        {55642, 0, nullopt, decimal_length, "Counts the decimal digits of n."},
        {4086, 0, nullopt, decimal_reversal, "Writes the decimal digits of n backward."},
        {7088, 0, nullopt, binary_as_decimal, "Converts n to binary."},
        {19565, 0, nullopt, primes_at_ones,
         "Converts n to binary, then multiplies the primes that belong to the places with a 1."},
        {5940, 1, nullopt, doudna,
         "Converts n - 1 to binary, then multiplies prime(k + 1) for each 1, where k is the number of zeros after it."},
        {163511, 0, nullopt, mirrored_doudna,
         "Converts n to binary and changes every digit but the first, then multiplies prime(k + 1) for each 1, where k is the "
         "number of zeros after it."},
        {276086, 0, nullopt, primorial_base_exp,
         "Converts n to primorial base, then multiplies the primes, each as often as its digit says."},
        {14486, 0, ANY_64_BIT, balanced_binary,
         "Finds the length from the Catalan numbers, then chooses one binary digit after the other by counting the ways "
         "to go on."},
    };
}
