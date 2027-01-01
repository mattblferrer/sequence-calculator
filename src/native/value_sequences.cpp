// The family VS, least and largest: the sequences that need an algorithm of their own. Most others are a line of text for
// the search in value_table.cpp. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <cmath>
#include <numeric>

#include "native/prime_sieve.hpp"
#include "native/reals.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"
#include "num/ntt.hpp"

namespace {

ll mul_mod(ll a, ll b, ll m) { return (ll)((i128)a * b % m); }

// ---- sums of squares ----

// The primes 5, 13, 17, 29, ... that are 1 mod 4
vector<ll> primes_1_mod_4(size_t count) {
    vector<ll> found;
    for (ll p = 5; found.size() < count; p += 4)
        if (is_prime(p)) found.push_back(p);
    return found;
}

// The number of ways to write m > 0 as x^2 + y^2 with 0 <= x <= y is (d + 1) / 2, rounded down, if all primes 3 mod 4 have
// even exponents in m, and 0 otherwise. Here, d is the product of (e + 1) over the powers p^e of the primes 1 mod 4 in m
// (Jacobi's theorem on r2, see Hardy and Wright, Theorem 278). The factor 2 and the squares of primes 3 mod 4 don't change
// the count, so the least m with a count only has primes 1 mod 4, the smallest ones and with the larger exponents first.

// The least product of q_i^(f_i - 1) over the primes q_i = 1 mod 4 in order, with f_1 >= f_2 >= ... >= 2 and the product of
// the f_i equal to d: it goes through the ways to write d as such a product
BigInt least_with_product(ll d, const vector<ll> &primes, Limits &limits) {
    optional<BigInt> best;
    vector<ll> factors;
    const function<void(ll rest, ll most)> split = [&](ll rest, ll most) {
        limits.tick(10);
        if (rest == 1) {
            BigInt value = 1;
            for (size_t i = 0; i < factors.size(); i++) value = big_mul(value, big_pow(primes[i], factors[i] - 1, limits), limits);
            if (!best || value < *best) best = value;
            return;
        }
        for (ll f = min(rest, most); f >= 2; f--)
            if (rest % f == 0) {
                factors.push_back(f);
                split(rest / f, f);
                factors.pop_back();
            }
    };
    split(d, d);
    return *best;
}

// A000446, the least number that is a sum of 2 squares in exactly n ways, with 0 allowed: https://oeis.org/A000446
// Its formula: the least m with d = 2n - 1 or d = 2n, see above.
Num exactly_two_squares(const Num &n, Limits &limits) {
    if (n == Num(1)) return 0;
    const ll d = 2 * n.small();
    const vector<ll> primes = primes_1_mod_4(64);  // d has fewer prime factors
    limits.check_digits(0.7 * (double)d);  // 5^(d/2 - 1) and 25^(...) have about that many
    const BigInt odd = least_with_product(d - 1, primes, limits), even = least_with_product(d, primes, limits);
    return odd < even ? odd : even;
}

// A000448, the least number that is a sum of 2 squares in at least n ways: https://oeis.org/A000448
// The least m with d >= 2n - 1, see above, from a search over the exponents, which never increase.
Num at_least_two_squares(const Num &n, Limits &limits) {
    if (n == Num(1)) return 0;
    const ll wanted = 2 * n.small() - 1;
    const vector<ll> primes = primes_1_mod_4(64);
    i128 best = 1;
    for (ll d = 1, i = 0; d < wanted; d *= 2, i++) best *= primes[(size_t)i];  // all exponents 1 is enough
    const function<void(size_t i, int most, i128 value, ll d)> search = [&](size_t i, int most, i128 value, ll d) {
        limits.tick(5);
        if (d >= wanted) {
            best = min(best, value);
            return;
        }
        i128 power = value;
        for (int e = 1; e <= most; e++) {
            power *= primes[i];
            if (power >= best) return;
            search(i + 1, e, power, d * (e + 1));
        }
    };
    search(0, 200, 1, 1);
    return to_num(best);
}

// A000451, the least number that is a sum of 3 squares in at least n ways, with 0 allowed: https://oeis.org/A000451
// Counts the ways for all numbers up to a bound, which grows until it is enough.
vector<Num> at_least_three_squares(ll n, Limits &limits) {
    for (ll bound = 1024;; bound *= 2) {
        vector<ll> ways((size_t)bound + 1);
        for (ll x = 0; 3 * x * x <= bound; x++)
            for (ll y = x; x * x + 2 * y * y <= bound; y++) {
                limits.tick(1 + isqrt(bound));
                for (ll z = y; x * x + y * y + z * z <= bound; z++) ways[(size_t)(x * x + y * y + z * z)]++;
            }
        vector<Num> terms;
        ll most = 0;  // the most ways so far
        for (ll m = 0; m <= bound && (ll)terms.size() < n; m++)
            for (; most < ways[(size_t)m] && (ll)terms.size() < n; most++) terms.push_back(m);
        if ((ll)terms.size() == n) return terms;
    }
}

// A002828, the least number of squares that add up to n: https://oeis.org/A002828
// 1 for a square, 2 for a sum of two squares (Fermat: the primes 3 mod 4 have even exponents), 4 for 4^a (8b + 7), and 3
// for all others (Legendre's three-square theorem).
Num fewest_squares(const Num &n, Limits &limits) {
    const ll x = n.small();
    if (x == 0) return 0;
    ll root = (ll)sqrtl((long double)x);  // isqrt only goes to 9e18
    while ((i128)root * root > x) root--;
    while ((i128)(root + 1) * (root + 1) <= x) root++;
    if ((i128)root * root == x) return 1;
    bool two = true;
    for (auto [p, e] : factorize(x, limits)) two &= p % 4 != 3 || e % 2 == 0;
    if (two) return 2;
    ll odd = x;
    while (odd % 4 == 0) odd /= 4;
    return odd % 8 == 7 ? 4 : 3;
}

// A002376 and A002377, the least number of positive cubes or 4th powers that add up to n: https://oeis.org/A002376
// For each m up to n, one more than the least for m - k^e over all k.
template <int E>
vector<Num> fewest_powers(ll n, Limits &limits) {
    vector<ll> powers;
    for (ll k = 1; power(k, E) <= n; k++) powers.push_back(power(k, E));
    vector<int> fewest((size_t)n + 1);
    for (ll m = 1; m <= n; m++) {
        limits.tick((ll)powers.size());
        int least = INT_MAX;
        for (ll p : powers) {
            if (p > m) break;
            least = min(least, fewest[(size_t)(m - p)] + 1);
        }
        fewest[(size_t)m] = least;
    }
    return {fewest.begin() + 1, fewest.end()};
}

// ---- primes ----

// A001172, the least even number that is a sum of two odd primes in exactly n ways: https://oeis.org/A001172
// The number of ways for 2m is half of those with an order, plus 1 if m is an odd prime p, for p + p. Those with an order
// are the coefficients of the square of the sum of x^((p - 1) / 2) over the odd primes p, from a convolution.
vector<Num> goldbach_ways(ll n, Limits &limits) {
    const ll count = n + 1;  // the terms from a(0) on
    for (ll bound = 1 << 16;; bound *= 2) {  // the even numbers up to 2 bound
        if (bound > (1 << 24)) throw EvalError(Failure::TooLarge, "the numbers got too large for this calculation");
        vector<int> odd_primes((size_t)bound);
        for (ll p : primes_up_to(2 * bound, limits))
            if (p > 2 && (p - 1) / 2 < bound) odd_primes[(size_t)((p - 1) / 2)] = 1;
        limits.tick(100 * bound);
        const vector<unsigned> ordered = NTT<998244353>::convolve(odd_primes, odd_primes);
        vector<ll> first((size_t)count, -1);
        first[0] = 0;  // the entry starts with 0, which has no way, like 2 and 4
        ll missing = count - 1;
        for (ll m = 1; m <= bound && missing > 0; m++) {
            const ll with_square = m > 2 && m % 2 && odd_primes[(size_t)((m - 1) / 2)];  // m + m
            const ll ways = ((ll)ordered[(size_t)(m - 1)] + with_square) / 2;
            if (ways < count && first[(size_t)ways] < 0) first[(size_t)ways] = 2 * m, missing--;
        }
        if (missing == 0) return {first.begin(), first.end()};
    }
}

// A001275 and A001276: the least prime p where the product of q / (q - 1) over the primes q from prime(n) to p is above 2,
// and how many primes that are: https://oeis.org/A001275
// It adds up -log(1 - 1/q) in long doubles. Their rounding errors are below 10^-15 all together, so the result is certain if
// the sum is further than 10^-10 from log 2. Otherwise, it calculates the product exactly, or gives up if it is too long.
// The only one that is exactly 2 is 2 / 1.
struct PrimeProducts {
    vector<ll> primes{0};             // from the first one, prime(1) is primes[1]
    vector<long double> sums{0.0L};   // sums[i] for the primes up to prime(i)
    long double correction = 0;      // for Kahan's summation

    void extend(ll count, Limits &limits) {
        for (ll p : first_primes(count, limits))
            if (p > primes.back()) {
                const long double term = -log1pl(-1.0L / (long double)p), y = term - correction, t = sums.back() + y;
                correction = (t - sums.back()) - y;
                primes.push_back(p);
                sums.push_back(t);
            }
    }

    // is the product of q / (q - 1) for prime(i) to prime(j) above 2?
    bool above_2(size_t i, size_t j, Limits &limits) const {
        const long double difference = sums[j] - sums[i - 1] - logl(2.0L);
        if (fabsl(difference) > 1e-10L) return difference > 0;
        if (j - i > 100) throw EvalError(Failure::TooLarge, "the product is too close to 2");
        BigInt top = 1, bottom = 1;
        for (size_t k = i; k <= j; k++) top = top * BigInt(primes[k]), bottom = bottom * BigInt(primes[k] - 1);
        limits.tick(100 * (ll)(j - i + 1));
        return top > bottom * 2;
    }
};

template <bool COUNT>
vector<Num> products_above_2(ll n, Limits &limits) {
    PrimeProducts products;
    vector<Num> terms;
    size_t j = 1;
    for (size_t i = 1; (ll)i <= n; i++) {
        j = max(j, i);  // the end can only move on as the start does
        while (true) {
            if (j + 1 >= products.primes.size()) products.extend(2 * (ll)products.primes.size() + 1000, limits);
            limits.tick(5);
            if (products.above_2(i, j, limits)) break;
            j++;
        }
        terms.push_back(COUNT ? Num((ll)(j - i + 1)) : Num(products.primes[j]));
    }
    return terms;
}

// A002314, the least x > 0 with x^2 = -1 mod p, for the primes p = 1 mod 4 in order: https://oeis.org/A002314
// For a c that isn't a square mod p, c^((p - 1) / 4) is a solution, and p minus it is the other one (Euler's criterion).
vector<Num> square_roots_of_minus_1(ll n, Limits &limits) {
    vector<Num> terms;
    PrimeSieve(5, limits).visit([&](ll p) {
        if (p % 4 != 1) return true;
        limits.tick(500);
        ll c = 2;
        while (pow_mod(c, (p - 1) / 2, p) != p - 1) c++;
        const ll root = pow_mod(c, (p - 1) / 4, p);
        terms.push_back(min(root, p - root));
        return (ll)terms.size() < n;
    });
    return terms;
}

// A002053, the least m where Liouville's sum lambda(1) + ... + lambda(m) is -n: https://oeis.org/A002053
// lambda(k) = (-1)^Omega(k), with the exponents from a sieve in blocks. The sum changes by 1 at each step, so it reaches -n
// for the first time after -(n - 1), and a(0) = 2.
vector<Num> liouville_records(ll n, Limits &limits) {
    vector<Num> terms{2};
    ll sum = 0, most = 0;  // the sum so far, and how far below 0 it has been
    for (ll low = 1, size = 1 << 12; (ll)terms.size() <= n; low += size, size = min(2 * size, 1LL << 20)) {
        vector<char> odd((size_t)size);
        factor_block(low, low + size, [&](ll i, ll, int e) { odd[(size_t)i] ^= e & 1; }, limits);
        for (ll i = 0; i < size && (ll)terms.size() <= n; i++) {
            sum += odd[(size_t)i] ? -1 : 1;
            if (-sum > most) most = -sum, terms.push_back(low + i);
        }
    }
    return terms;
}

// ---- least numbers with a value ----

// k / phi(k) is the product of p / (p - 1) over the primes of k, so at most that over the first ones. That over the 13
// primes up to 41 is below 6.9, and k needs 14 primes to have more, so it is at least 43# > 10^16.
constexpr ll PHI_FACTOR = 7, PHI_RANGE = 10000000000000000;

// A002181 and A002192: the least k with phi(k) = m or sigma(k) = m, for the values m of phi and sigma in increasing order:
// https://oeis.org/A002181. A sieve finds phi(k) or sigma(k) for all k up to a bound. As phi(k) > k / 7 and sigma(k) >= k,
// all k with a value up to V are below 7 V or V, so the values up to V are all known.
template <bool PHI>
vector<Num> least_with_value(ll n, Limits &limits) {
    for (ll values = 1000;; values *= 2) {  // the values that are certain
        const ll bound = PHI ? PHI_FACTOR * values : values;
        static_assert(100000000 < PHI_RANGE);
        if (bound > 100000000) throw EvalError(Failure::TooLarge, "the numbers got too large for this calculation");
        vector<unsigned> value((size_t)bound + 1);  // phi(k) <= k and sigma(k) < 4 k up to 10^8
        if (PHI) {
            iota(value.begin(), value.end(), 0U);
            for (ll p = 2; p <= bound; p++)
                if (value[(size_t)p] == p) {
                    limits.tick(bound / p + 1);
                    for (ll k = p; k <= bound; k += p) value[(size_t)k] -= value[(size_t)k] / p;
                }
        }
        else for (ll d = 1; d <= bound; d++) {
            limits.tick(bound / d + 1);
            for (ll k = d; k <= bound; k += d) value[(size_t)k] += (unsigned)d;
        }
        vector<ll> least((size_t)values + 1, 0);
        for (ll k = bound; k >= 1; k--)
            if ((ll)value[(size_t)k] <= values) least[(size_t)value[(size_t)k]] = k;
        vector<Num> terms;
        for (ll m = 1; m <= values && (ll)terms.size() < n; m++)
            if (least[(size_t)m]) terms.push_back(least[(size_t)m]);
        if ((ll)terms.size() == n) return terms;
    }
}

// ---- recurrences and iterations ----

// A001857 and A002859, Ulam's sequences from 2, 3 and from 1, 3: https://oeis.org/A001857
// Each term is the least number above the last one that is the sum of two different earlier terms in exactly one way. It
// keeps how many ways each sum has, up to 2.
template <int FIRST, int SECOND>
vector<Num> ulam(ll n, Limits &limits) {
    vector<ll> terms{FIRST, SECOND};
    vector<unsigned char> ways(1024);
    const auto add = [&](ll sum) {
        if (sum >= (ll)ways.size()) ways.resize((size_t)(2 * sum));
        if (ways[(size_t)sum] < 2) ways[(size_t)sum]++;
    };
    add(FIRST + SECOND);
    while ((ll)terms.size() < n) {
        ll next = terms.back() + 1;
        while (next < (ll)ways.size() && ways[(size_t)next] != 1) next++;
        if (next >= (ll)ways.size()) throw EvalError(Failure::Internal, "there is no next term");
        limits.tick((ll)terms.size());
        for (ll term : terms) add(term + next);
        terms.push_back(next);
    }
    terms.resize((size_t)n);
    return {terms.begin(), terms.end()};
}

// A002491, Tchoukaillon solitaire: start with n and round up to the next multiple of n - 1, n - 2, ..., 1:
// https://oeis.org/A002491
Num tchoukaillon(const Num &n, Limits &limits) {
    ll x = n.small();
    limits.tick(n.small());
    for (ll k = n.small() - 1; k >= 1; k--) x = (x + k - 1) / k * k;
    return x;
}

// A003066, problimes: a(1) = 2 and a(n+1) = floor(a(n) + 1 / ((1 - 1/a(1)) ... (1 - 1/a(n)))): https://oeis.org/A003066
// The product a(1) ... a(n) / ((a(1) - 1) ... (a(n) - 1)) stays exact.
vector<Num> problimes(ll n, Limits &limits) {
    vector<Num> terms{2};
    BigInt top = 1, bottom = 1;
    while ((ll)terms.size() < n) {
        const ll last = terms.back().small();
        top = top * BigInt(last), bottom = bottom * BigInt(last - 1);
        limits.tick(4 * (ll)top.a.size());
        terms.push_back(Num(top / bottom) + last);
    }
    return terms;
}

// A003102, the largest number divisible by all numbers below its n-th root: https://oeis.org/A003102
// If r^n < N <= (r + 1)^n, these are 1 to r, so N is a multiple of L = lcm(1, ..., r). The largest such N is the largest
// multiple of L up to (r + 1)^n, if it is above r^n. L is at least 2^(r - 1) for r >= 7 (Nair, Amer. Math. Monthly 89,
// 1982), so for larger r there is none once that is above (r + 1)^n. The b-file is wrong for n = 41 and 48, see D39.
Num divisible_below_root(const Num &n, Limits &limits) {
    const ll e = n.small();
    BigInt best = 1, lcm_so_far = 1;
    for (ll r = 1;; r++) {
        lcm_so_far = lcm_so_far / big_gcd(lcm_so_far, BigInt(r), limits) * BigInt(r);
        const BigInt top = big_pow(r + 1, e, limits), bottom = big_pow(r, e, limits);
        limits.tick(10 * (ll)top.a.size());
        const BigInt multiple = top / lcm_so_far * lcm_so_far;
        if (multiple > bottom && multiple > best) best = multiple;
        if (r >= 7 && big_pow(2, r - 1, limits) > top) return best;
    }
}

// ---- harmonic numbers ----

// A002387, the least k where the harmonic number H(k) = 1 + 1/2 + ... + 1/k is above n: https://oeis.org/A002387
// H(k) = log k + gamma + 1/(2k) - 1/(12k^2) + t/(120k^4) with 0 < t < 1 (Euler-Maclaurin, see Graham, Knuth and Patashnik,
// 9.89). With x = e^(n - gamma), log k - (n - gamma) = log(1 + d) for d = (k - x)/x. The k near x - 1/2 decides it: H(k) - n
// is about (k + 1/2 - x) / x. For small k, H(k) is added up exactly.

// -1, 0 or 1 for the sign of H(k) - n, or nothing if more limbs are needed
optional<int> harmonic_side(const BigInt &k, ll n, const Ball &x, const Reals &reals) {
    if (k <= BigInt(1000)) {
        BigInt top = 0, bottom = 1;  // H(k) = top / bottom
        for (ll i = 1; BigInt(i) <= k; i++) top = top * BigInt(i) + bottom, bottom = bottom * BigInt(i);
        const BigInt difference = top - bottom * BigInt(n);
        return difference.sign < 0 ? -1 : difference.is_zero() ? 0 : 1;
    }
    try {
        const Ball big_k = reals.fraction(k, 1), d = reals.divided(reals.minus(big_k, x), x);
        // log(1 + d) = d - d^2/2 + d^3/3 - ..., with a rest below |d|^4 for |d| <= 1/2
        const Ball d2 = reals.times(d, d), d3 = reals.times(d2, d), d4 = reals.times(d2, d2);
        Ball log_part = reals.plus(reals.minus(d, reals.divided(d2, reals.fraction(2, 1))), reals.divided(d3, reals.fraction(3, 1)));
        log_part.radius += d4.center.abs_val() + d4.radius;
        const BigInt k2 = k * k;
        Ball value = reals.plus(log_part, reals.minus(reals.fraction(1, k * BigInt(2)), reals.fraction(1, k2 * BigInt(12))));
        const Ball rest = reals.fraction(1, k2 * k2 * BigInt(120));  // the term with t, from 0 to this
        const BigInt low = value.center - value.radius, high = value.center + value.radius + rest.center + rest.radius;
        if (low.sign > 0 && !low.is_zero()) return 1;
        if (high.sign < 0 && !high.is_zero()) return -1;
        return nullopt;
    }
    catch (const NeedsMorePrecision &) {
        return nullopt;
    }
}

// The least k with H(k) > n for n >= 1, where x = e^(n - gamma), or nothing if more limbs are needed
optional<BigInt> harmonic_above(ll n, const Ball &x, const Reals &reals) {
    const optional<BigInt> guess = reals.floor(reals.plus(x, reals.fraction(1, 2)));  // the conjectured term
    if (!guess) return nullopt;
    BigInt k = max(*guess, BigInt(1));
    for (int step = 0; step < 4; step++) {
        const optional<int> here = harmonic_side(k, n, x, reals), before = harmonic_side(k - BigInt(1), n, x, reals);
        if (!here || !before) return nullopt;
        if (*here <= 0) k += BigInt(1);
        else if (*before > 0) k -= BigInt(1);
        else return k;
    }
    throw EvalError(Failure::Internal, "the search for k didn't end");
}

ll digits_of_exp(ll n) { return (ll)((double)n / log(10.0)) + 2; }
int harmonic_limbs(ll n) { return (int)(2 * digits_of_exp(n) / 9) + 4; }  // H(k) - n is about 1 / e^n

Num harmonic_term(const Num &n, Limits &limits) {
    const ll target = n.small();
    if (target == 0) return 1;
    for (int limbs = harmonic_limbs(target);; limbs *= 2) {
        if (limbs > 8 * (digits_of_exp(target) / 9) + 40)
            throw EvalError(Failure::TooLarge, "H(k) is too close to n to decide");
        try {
            const Reals reals(limbs, limits);
            const Ball x = reals.exp(reals.minus(reals.fraction(BigInt(target), 1), reals.euler_constant()));
            if (const optional<BigInt> k = harmonic_above(target, x, reals)) return *k;
        }
        catch (const NeedsMorePrecision &) {
        }
    }
}

// Multiplies by e for the next x. That also makes the error of x larger, but not compared to x.
vector<Num> harmonic_terms(ll n, Limits &limits) {
    vector<Num> terms{1};
    const Reals reals(harmonic_limbs(n), limits);
    const Ball e = reals.exp(reals.fraction(1, 1));
    Ball x = reals.exp(reals.negative(reals.euler_constant()));
    for (ll i = 1; i <= n; i++) {
        x = reals.times(x, e);
        optional<BigInt> k;
        try {
            k = harmonic_above(i, x, reals);
        }
        catch (const NeedsMorePrecision &) {
        }
        terms.push_back(k ? Num(*k) : harmonic_term(i, limits));
    }
    return terms;
}

// ---- class numbers ----

// A000927, the relative class number h- of Q(zeta_p) for p = prime(n): https://oeis.org/A000927
// h- = 2p times the product of -B(1, chi)/2 over the odd characters chi mod p (Washington, Introduction to Cyclotomic
// Fields, Theorem 4.17), with B(1, chi) = (1/p) times the sum of a chi(a) for a = 1 to p - 1. For a primitive root g, chi is
// given by z = chi(g) with z^m = -1 for m = (p - 1)/2, and the sum is F(z) = sum of c_i z^i over i < m, with
// c_i = 2 (g^i mod p) - p, because g^(i+m) = p - g^i. So the product of the F(z) is the resultant R of x^m + 1 and F, and
// h- = 2p (-1)^m R / (2p)^m. R comes from its values modulo primes near 2^62. By Hadamard's inequality, |R| is at most
// |c|^m, the length of the vector c to the power m.

ll polynomial_resultant(vector<ll> a, vector<ll> b, ll q) {  // the coefficients, lowest first, mod the prime q
    const auto trim = [](vector<ll> &f) { while (!f.empty() && f.back() == 0) f.pop_back(); };
    const auto inverse = [q](ll x) { return pow_mod(x, q - 2, q); };
    ll result = 1;
    while (true) {
        trim(a), trim(b);
        if (b.empty()) return 0;
        const ll da = (ll)a.size() - 1, db = (ll)b.size() - 1;
        if (db == 0) return mul_mod(result, pow_mod(b[0], da, q), q);
        const ll lead_inverse = inverse(b.back());
        for (ll i = da; i >= db; i--) {  // a mod b
            const ll factor = mul_mod(a[(size_t)i], lead_inverse, q);
            if (factor == 0) continue;
            for (ll j = 0; j <= db; j++) a[(size_t)(i - db + j)] = (a[(size_t)(i - db + j)] + q - mul_mod(factor, b[(size_t)j], q)) % q;
        }
        trim(a);
        if (a.empty()) return 0;
        const ll dr = (ll)a.size() - 1;
        // Res(a, b) = (-1)^(da db) Res(b, a), and Res(b, a) = lead(b)^(da - dr) Res(b, a mod b)
        result = mul_mod(result, pow_mod(b.back(), da - dr, q), q);
        if (da * db % 2) result = (q - result) % q;
        swap(a, b);
    }
}

Num relative_class_number(const Num &n, Limits &limits) {
    const ll p = nth_prime(n, limits).small();
    if (p == 2) return 1;
    const ll m = (p - 1) / 2;
    ll g = 2;
    while (order_of(g, p, limits) != p - 1) g++;
    vector<ll> c((size_t)m);
    double squares = 0;
    for (ll i = 0, power = 1; i < m; i++, power = power * g % p) {
        c[(size_t)i] = 2 * power - p;
        squares += (double)(c[(size_t)i] * c[(size_t)i]);
    }
    const double bits = (double)m * 0.5 * log2(squares) + 4;  // with the sign
    BigInt value = 0, modulus = 1;
    for (ll q = (1LL << 62) - 1; (double)modulus.size() * log2(10.0) < bits + 64; q -= 2) {
        if (!is_prime(q)) continue;
        limits.tick(m * m * 4);
        vector<ll> a((size_t)m + 1), f((size_t)m);
        a[0] = 1, a[(size_t)m] = 1;
        for (ll i = 0; i < m; i++) f[(size_t)i] = (c[(size_t)i] % q + q) % q;
        const ll rest = polynomial_resultant(a, f, q);
        // value + modulus t = rest mod q (Garner)
        const ll value_mod = Num(value % BigInt(q)).small(), modulus_mod = Num(modulus % BigInt(q)).small();
        const ll t = mul_mod(((rest - value_mod) % q + q) % q, pow_mod((modulus_mod + q) % q, q - 2, q), q);
        value = value + modulus * BigInt(t);
        modulus = modulus * BigInt(q);
    }
    if (value * BigInt(2) > modulus) value = value - modulus;  // the one nearest to 0
    const BigInt divisor = big_pow(2 * p, m - 1, limits), quotient = value / divisor;
    if (!(value % divisor).is_zero()) throw EvalError(Failure::Internal, "the product isn't a whole number");
    return Num(m % 2 ? -quotient : quotient);
}

// ---- fractions ----

// A001000, the least m such that the Farey fractions of order n are separated by fractions k/m: https://oeis.org/A001000
// Aidagulov proved that it is enough to separate 0, 1/n, 1/(n - 1), ..., 1/2 and 1 (the entry, and Alekseyev's note there).
// k/m is between 1/(h + 1) and 1/h for some k if h (floor(m / (h + 1)) + 1) < m, and between 0 and 1/n if m > n. If m
// works for n, it works for all smaller n, so the terms never decrease.
vector<Num> farey_separators(ll n, Limits &limits) {
    const auto between = [](ll m, ll h) { return h * (m / (h + 1) + 1) < m; };  // is a k/m in (1/(h + 1), 1/h)?
    vector<Num> terms;
    ll m = 2, failed = 1;  // the h that failed last, which is the first one to try again
    for (ll order = 1; order <= n; order++) {
        while (true) {
            if (m > order && (failed >= order || between(m, failed))) {
                limits.tick(order);
                ll h = 1;
                while (h < order && between(m, h)) h++;
                if (h == order) break;
                failed = h;
            }
            m++;
        }
        terms.push_back(m);
    }
    return terms;
}

}  // namespace

vector<NativeSequence> value_sequences() {
    return {
        {.id = 446, .offset = 1, .largest = 5000, .compute = exactly_two_squares,
         .method = "Takes the least product of primes 1 mod 4 to the powers that give 2n - 1 or 2n ways, from Jacobi's "
                   "formula for the number of ways."},
        {448, 1, 100000, at_least_two_squares,
         "Searches over the exponents of the primes 1 mod 4 for the least product with at least 2n - 1 ways, as in Jacobi's "
         "formula."},
        listed(451, 1, 1000, at_least_three_squares, "Counts the ways for all numbers up to a bound, which grows until it is enough."),
        {.id = 927, .offset = 1, .largest = 300, .compute = relative_class_number,
         .method = "Kummer's formula with the Bernoulli numbers B(1, chi): the product over the odd characters is a resultant, "
                   "which comes from its values modulo many primes."},
        listed(1000, 1, 100000, farey_separators,
               "Tries m from the last term on, until m separates 0, 1/n, 1/(n - 1), ..., 1/2 and 1."),
        listed(1172, 0, 20000, goldbach_ways,
               "Counts the ways for all even numbers up to a bound with one convolution of the odd primes."),
        listed(1275, 1, 1000, products_above_2<false>,
               "Adds up -log(1 - 1/q) over the primes from prime(n) on, and multiplies exactly where that is too close to log 2."),
        listed(1276, 1, 1000, products_above_2<true>,
               "Adds up -log(1 - 1/q) over the primes from prime(n) on, and multiplies exactly where that is too close to log 2."),
        listed(1857, 1, 30000, ulam<2, 3>, "Keeps how many ways each sum of two terms has, and takes the next one with one."),
        listed(2053, 0, 100000, liouville_records,
               "Adds up Liouville's lambda, with the exponents from a sieve in blocks, and keeps where the sum is lower than before."),
        listed(2181, 1, 100000, least_with_value<true>,
               "Sieves phi(k) for all k up to 7 times the largest value, and keeps the least k for each value."),
        listed(2192, 1, 100000, least_with_value<false>,
               "Sieves sigma(k) for all k up to the largest value, and keeps the least k for each value."),
        listed(2314, 1, 1000000, square_roots_of_minus_1,
               "For each prime p = 1 mod 4, takes c^((p - 1)/4) for a c that isn't a square mod p."),
        listed(2376, 1, 1000000, fewest_powers<3>, "For each m up to n, one more than the least for m - k^3."),
        listed(2377, 1, 1000000, fewest_powers<4>, "For each m up to n, one more than the least for m - k^4."),
        {.id = 2387, .offset = 0, .largest = 5000, .compute = harmonic_term,
         .method = "Euler-Maclaurin: H(k) - n is about (k + 1/2 - e^(n - gamma)) / e^(n - gamma), with a bound for the rest, in "
                   "exact intervals.",
         .list = harmonic_terms},
        {2491, 1, 100000000, tchoukaillon, "Rounds n up to the next multiple of n - 1, n - 2, ..., 1."},
        {2828, 0, ANY_64_BIT, fewest_squares,
         "Factors n: 1 for a square, 2 if the primes 3 mod 4 have even exponents, 4 for 4^a (8b + 7), and 3 for the others."},
        listed(2859, 1, 30000, ulam<1, 3>, "Keeps how many ways each sum of two terms has, and takes the next one with one."),
        listed(3066, 1, 5000, problimes, "Keeps the product of a(i) / (a(i) - 1) exactly, and adds it to the last term."),
        {3102, 1, 300, divisible_below_root,
         "For each r, the largest multiple of lcm(1, ..., r) up to (r + 1)^n, if it is above r^n."},
    };
}
