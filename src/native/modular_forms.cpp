// Coefficients of modular forms, from the factorization of n: Ramanujan's tau, and the numbers of vectors of each length
// in the square lattice and D_4. Those that are a plain product over the prime powers of n are in multiplicative.cpp.

#include "native/prime_powers.hpp"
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

// A000925, ordered ways to write n as x^2 + y^2 with x, y >= 0: https://oeis.org/A000925
// Of the 4 A002654(n) ways with signs, each with x, y > 0 has 4 sign changes. Only 0^2 + k^2 and k^2 + 0^2, if n = k^2,
// are 4 ways with signs for 2 here.
static Num two_squares_nonnegative(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    const ll root = isqrt(n.small());
    return divisors_mod_4(n.small(), limits) + (root * root == n.small() ? 1 : 0);
}

static vector<ll> divisors_of(ll n, Limits &limits) {
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n, limits)) {
        const size_t before = divisors.size();
        ll q = 1;
        for (int i = 1; i <= e; i++) {
            q *= p;
            for (size_t j = 0; j < before; j++) divisors.push_back(divisors[j] * q);
        }
    }
    limits.tick((ll)divisors.size());
    return divisors;
}

static int chi_4(ll m) { return m % 2 == 0 ? 0 : m % 4 == 1 ? 1 : -1; }  // the character modulo 4

// The number of ways to write n as a sum of 4, 6 or 8 squares, where order and signs matter. Jacobi's formulas (Hardy
// and Wright, An Introduction to the Theory of Numbers, sections 20.11 and 20.13; Grosswald, Representations of
// Integers as Sums of Squares, chapter 9):
//   r4(n) = 8 sigma(n) - 32 sigma(n / 4)
//   r6(n) = 16 (sum of chi(n / d) d^2) - 4 (sum of chi(d) d^2) over the divisors d of n, with chi(m) = 0, 1, 0, -1 for m
//           = 0, 1, 2, 3 mod 4
//   r8(n) = 16 (-1)^n (sum of (-1)^d d^3)
// A000118: https://oeis.org/A000118
static Num four_squares(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    Num result = divisor_sum(n, limits) * 8;
    if (n.small() % 4 == 0) result = result - divisor_sum(n.small() / 4, limits) * 32;
    return result;
}

// A000141: https://oeis.org/A000141
static Num six_squares(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    BigInt sum;
    for (ll d : divisors_of(n.small(), limits)) {
        const BigInt square = BigInt(d) * d;
        const int weight = 16 * chi_4(n.small() / d) - 4 * chi_4(d);
        if (weight) sum += square * weight;
    }
    return sum;
}

// A000143: https://oeis.org/A000143
static Num eight_squares(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    BigInt sum;
    for (ll d : divisors_of(n.small(), limits)) {
        const BigInt cube = BigInt(d) * d * d;
        if (d % 2) sum -= cube;
        else sum += cube;
    }
    return n.small() % 2 ? -sum * 16 : sum * 16;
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
static Num tau_at(ll p, int e, Limits &limits) {
    const Num of_prime = to_num(tau_of_prime(p, limits)), p_to_11 = big_pow(p, 11, limits);
    Num before = 1, value = of_prime;
    for (int i = 1; i < e; i++) {
        Num next = of_prime * value - p_to_11 * before;
        before = value;
        value = next;
    }
    return value;
}

static Num ramanujan_tau(const Num &n, Limits &limits) { return multiplicative(n.small(), tau_at, limits); }

vector<NativeSequence> modular_forms() {
    vector<NativeSequence> sequences{
        {4011, 0, ANY_64_BIT, d4_theta, "24 times the sum of the odd divisors of n, from its factorization."},
        {4018, 0, ANY_64_BIT, two_squares_ordered,
         "Jacobi's theorem: 4 times the divisors 4k + 1 minus the divisors 4k + 3, from the factorization of n."},
        {161, 0, ANY_64_BIT, two_squares,
         "Counts the ways where order and signs matter with Jacobi's theorem, then divides out the symmetries."},
        {925, 0, ANY_64_BIT, two_squares_nonnegative,
         "Jacobi's theorem for the ways with signs, from the factorization of n, then a quarter of them, and 1 more if n "
         "is a square."},
        {118, 0, ANY_64_BIT, four_squares, "Jacobi's formula: 8 sigma(n) - 32 sigma(n/4), from the factorization of n."},
        {141, 0, ANY_64_BIT, six_squares,
         "Jacobi's formula with the squares of the divisors and the character modulo 4, from the factorization of n."},
        {143, 0, ANY_64_BIT, eight_squares,
         "Jacobi's formula: 16 (-1)^n times the sum of (-1)^d d^3 over the divisors d, from the factorization of n."},
        {594, 1, 7000000, ramanujan_tau,
          "Factors n, finds tau of each prime with Niebur's formula from sums of divisors, and combines them with "
          "Mordell's rules."},
    };
    add_shared_prime_powers(sequences.back(), [] { return tau_at; }, 1, 0, {}, true);
    return sequences;
}
