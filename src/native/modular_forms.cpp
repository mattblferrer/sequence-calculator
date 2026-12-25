// Coefficients of modular forms, from the factorization of n: Ramanujan's tau, and the numbers of vectors of each length
// in the square lattice and D_4. Those that are a plain product over the prime powers of n are in multiplicative.cpp.

#include "native/tools.hpp"
#include "num/big_math.hpp"

// A004011, numbers of vectors of norm 2n in the lattice D_4: https://oeis.org/A004011
// 24 times the sum of the odd divisors (Conway and Sloane, Sphere Packings, Lattices and Groups, chapter 4)
static Num d4_theta(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    return divisor_sum(n.small() >> __builtin_ctzll(n.small()), limits) * 24;  // of the odd part of n
}

// Divisors of the form 4k + 1 minus those of the form 4k + 3, which is A002654.
// Jacobi: four times this is the number of ways to write n as x^2 + y^2, where order and signs matter.
static ll divisors_mod_4(ll n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n, limits)) {
        if (p % 4 == 1) result *= e + 1;
        if (p % 4 == 3 && e % 2 == 1) return 0;
    }
    return result;
}

// A004018: https://oeis.org/A004018
static Num two_squares_ordered(const Num &n, Limits &limits) {
    return n.is_zero() ? 1 : 4 * divisors_mod_4(n.small(), limits);
}

// A000161, the same without order and signs: https://oeis.org/A000161
// Each x^2 + y^2 with 0 < x < y was counted 8 times there. The number of ways is only odd if n is a square or twice a
// square, and then 0^2 + y^2 or x^2 + x^2 was counted 4 times.
static Num two_squares(const Num &n, Limits &limits) {
    return n.is_zero() ? 1 : (divisors_mod_4(n.small(), limits) + 1) / 2;
}

// Ramanujan's tau(p) for a prime p, by Niebur's formula (Illinois J. Math. 19, 1975):
// tau(n) = n^4 sigma(n) - 24 sum of k^2 (35 k^2 - 52 k n + 18 n^2) sigma(k) sigma(n - k) over 0 < k < n
// The parts are too large for 128 bits, but |tau(p)| < 2 p^(11/2) (Deligne) fits for p up to 7,000,000. So it is enough
// to calculate modulo 2^128, which is what u128 does.
static i128 tau_of_prime(ll p, Limits &limits) {
    vector<unsigned> sigma(p);
    for (ll d = 1; d < p; d++) {
        limits.tick(p / d);
        for (ll k = d; k < p; k += d) sigma[k] += (unsigned)d;
    }
    const u128 n = p;
    u128 sum = 0;
    for (ll k = 1; k < p; k++) {
        const u128 i = k;
        sum += i * i * (35 * i * i - 52 * i * n + 18 * n * n) * ((ull)sigma[k] * sigma[p - k]);
    }
    limits.tick(p);
    return (i128)(n * n * n * n * (n + 1) - 24 * sum);
}

// A000594: https://oeis.org/A000594
// Mordell: tau is multiplicative, and tau(p^(e + 1)) = tau(p) tau(p^e) - p^11 tau(p^(e - 1)).
static Num ramanujan_tau(const Num &n, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        const Num of_prime = to_num(tau_of_prime(p, limits)), p_to_11 = big_pow(p, 11, limits);
        Num before = 1, value = of_prime;
        for (int i = 1; i < e; i++) {
            Num next = of_prime * value - p_to_11 * before;
            before = value;
            value = next;
        }
        result = result * value;
    }
    return result;
}

vector<NativeSequence> modular_forms() {
    return {
        {4011, 0, ANY_64_BIT, d4_theta, "24 times the sum of the odd divisors of n, from its factorization."},
        {4018, 0, ANY_64_BIT, two_squares_ordered,
         "Jacobi's theorem: 4 times the divisors 4k + 1 minus the divisors 4k + 3, from the factorization of n."},
        {161, 0, ANY_64_BIT, two_squares,
         "Counts the ways where order and signs matter with Jacobi's theorem, then divides out the symmetries."},
        {594, 1, 7000000, ramanujan_tau,
          "Factors n, finds tau of each prime with Niebur's formula from sums of divisors, and combines them with "
          "Mordell's rules."},
    };
}
