// More functions that are found from the values at the prime powers of n. The best known ones are in divisors.cpp.

#include "native/tools.hpp"
#include "num/big_math.hpp"

// how often 2 divides n, for n > 0 of any size
static ll twos(const Num &n, Limits &limits) {
    if (n.is_small()) return __builtin_ctzll(n.small());
    BigInt rest = n.to_big();
    return remove_factor(rest, 2, limits);
}

static Num odd_part(const Num &n) { return n.small() >> __builtin_ctzll(n.small()); }

// A000593, sum of the odd divisors, which are the divisors of the odd part: https://oeis.org/A000593
static Num odd_divisor_sum(const Num &n, Limits &limits) { return divisor_sum(odd_part(n), limits); }

// A001227: https://oeis.org/A001227
static Num odd_divisor_count(const Num &n, Limits &limits) { return divisor_count(odd_part(n), limits); }

// A004011, numbers of vectors of norm 2n in the lattice D_4: https://oeis.org/A004011
// 24 times the sum of the odd divisors (Conway and Sloane, Sphere Packings, Lattices and Groups, chapter 4)
static Num d4_theta(const Num &n, Limits &limits) { return n.is_zero() ? Num(1) : odd_divisor_sum(n, limits) * 24; }

// A000688, Abelian groups of order n: https://oeis.org/A000688
// For p^e there is one for each partition of e.
static Num abelian_groups(const Num &n, Limits &limits) {
    static const vector<ll> PARTITIONS = [] {
        vector<ll> ways(64);
        ways[0] = 1;
        for (int part = 1; part < 64; part++)
            for (int sum = part; sum < 64; sum++) ways[sum] += ways[sum - part];
        return ways;
    }();
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result *= PARTITIONS[e];
    return result;
}

// A001511, the ruler function: https://oeis.org/A001511
static Num ruler(const Num &n, Limits &limits) { return twos(n, limits) + 1; }

// A003484, Radon function: https://oeis.org/A003484
// For n = 2^(4a + b) times an odd number, with b < 4, it is 8a + 2^b.
static Num radon(const Num &n, Limits &limits) {
    ll e = twos(n, limits);
    return e / 4 * 8 + (1LL << e % 4);
}

// A001615, Dedekind's psi, n times the product of (1 + 1/p): https://oeis.org/A001615
static Num dedekind_psi(const Num &n, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result = result * power(p, e - 1) * (Num(p) + 1);
    return result;
}

// A002654, divisors of the form 4k + 1 minus those of the form 4k + 3: https://oeis.org/A002654
// Jacobi: four times this is the number of ways to write n as x^2 + y^2, where order and signs matter.
static ll divisors_mod_4(ll n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n, limits)) {
        if (p % 4 == 1) result *= e + 1;
        if (p % 4 == 3 && e % 2 == 1) return 0;
    }
    return result;
}

static Num divisor_excess(const Num &n, Limits &limits) { return divisors_mod_4(n.small(), limits); }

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

vector<NativeSequence> multiplicative_functions() {
    return {
        {593, 1, ANY_64_BIT, odd_divisor_sum,
         "Divides n by 2 as often as possible, then finds the sum of its divisors from its factorization."},
        {1227, 1, ANY_64_BIT, odd_divisor_count,
         "Divides n by 2 as often as possible, then counts its divisors from its factorization."},
        {4011, 0, ANY_64_BIT, d4_theta, "24 times the sum of the odd divisors of n, from its factorization."},
        {688, 1, ANY_64_BIT, abelian_groups,
         "Factors n with Pollard's rho, then multiplies the numbers of partitions of its exponents."},
        {1511, 1, nullopt, ruler, "Counts how often 2 divides n, and adds 1."},
        {3484, 1, nullopt, radon, "8a + 2^b, where 2 divides n exactly 4a + b times and b < 4."},
        {1615, 1, ANY_64_BIT, dedekind_psi,
         "Factors n with Pollard's rho, then multiplies p^(e-1) (p + 1) over its primes."},
        {2654, 1, ANY_64_BIT, divisor_excess,
          "Factors n with Pollard's rho. It is 0 if a prime 4k + 3 has an odd exponent, otherwise the product of "
          "(exponent + 1) over the primes 4k + 1."},
        {4018, 0, ANY_64_BIT, two_squares_ordered,
         "Jacobi's theorem: 4 times the divisors 4k + 1 minus the divisors 4k + 3, from the factorization of n."},
        {161, 0, ANY_64_BIT, two_squares,
         "Counts the ways where order and signs matter with Jacobi's theorem, then divides out the symmetries."},
        {594, 1, 7000000, ramanujan_tau,
          "Factors n, finds tau of each prime with Niebur's formula from sums of divisors, and combines them with "
          "Mordell's rules."},
    };
}
