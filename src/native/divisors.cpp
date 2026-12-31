// Functions of the prime factorization, with miller_rabin (here is_prime), pollard_rho and factorize adapted from the
// developer's cpp_templates/math. Changed: products use OddModulus, the search has no random numbers, so that it always
// takes the same steps, and it stops at the time limit. multiplicative.cpp uses is_prime and factorize too.

#include <array>
#include <numeric>

#include "native/native.hpp"
#include "native/prime_powers.hpp"
#include "native/tools.hpp"

// Is n prime? Certain for every n that fits in a long long, with these bases (Jim Sinclair, see miller-rabin.appspot.com).
// Below 4759123141, the three bases 2, 7 and 61 are enough (Jaeschke, Math. Comp. 61, 1993).
bool is_prime(ll n) {
    if (n < 2) return false;
    for (ll p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37})
        if (n % p == 0) return n == p;
    if (n < 41 * 41) return true;
    const int s = __builtin_ctzll(n - 1);
    const ll d = (n - 1) >> s;
    const OddModulus mod(n);
    const ll one = mod.to(1), minus_one = n - one;
    static constexpr ll FEW_BASES[] = {2, 7, 61}, ALL_BASES[] = {2, 325, 9375, 28178, 450775, 9780504, 1795265022};
    const bool few = n < 4759123141;
    for (const ll *base = few ? FEW_BASES : ALL_BASES, *end = base + (few ? 3 : 7); base < end; base++) {
        ll x = mod.power(mod.to(*base % n), d);
        if (x == 0 || x == one || x == minus_one) continue;
        bool composite = true;
        for (int i = 1; i < s && composite; i++) {
            x = mod.times(x, x);
            if (x == minus_one) composite = false;
        }
        if (composite) return false;
    }
    return true;
}

ll next_prime(ll n) {
    ll q = max(n + 1, 2LL);
    while (!is_prime(q)) q++;
    return q;
}

ll previous_prime(ll n) {
    ll q = n - 1;
    while (!is_prime(q)) q--;
    return q;
}

// gcd(a, n) for an odd n > 0 and a >= 0, without divisions (Stein's algorithm)
static ll gcd_with_odd(ll a, ll n) {
    if (a == 0) return n;
    ull x = (ull)a >> __builtin_ctzll((ull)a), y = (ull)n;
    while (x != y) {
        const ull difference = x > y ? x - y : y - x;
        y = min(x, y);
        x = difference >> __builtin_ctzll(difference);
    }
    return (ll)y;
}

// a factor of a composite odd n, not 1 or n (Pollard's rho, Brent's variant), about n^(1/4) steps
static ll pollard_rho(ll n, Limits &limits) {
    const OddModulus mod(n);
    for (ll c = 1;; c++) {  // x -> x^2 + c, with x in the form of OddModulus, where a multiple of a factor stays one
        auto step = [&](ll v) {
            const ll next = mod.times(v, v) - (n - c);  // both are at most n, so this fits
            return next < 0 ? next + n : next;
        };
        ll x = 2, y = 2, saved = 2, q = mod.to(1), g = 1;
        for (ll r = 16; g == 1; r *= 2) {  // shorter rounds would need a gcd for only a few steps
            x = y;
            for (ll i = 0; i < r; i++) y = step(y);
            limits.tick(4 * r);
            for (ll k = 0; k < r && g == 1; k += 128) {  // a gcd for up to 128 steps, because it is slow
                const ll steps = min(128LL, r - k);
                saved = y;
                for (ll i = 0; i < steps; i++) {
                    y = step(y);
                    q = mod.times(q, llabs(x - y));
                }
                g = gcd_with_odd(q, n);
                limits.tick(100 + 8 * steps);
            }
        }
        if (g == n) {  // the batch went too far: repeat it one step at a time
            do {
                saved = step(saved);
                g = gcd_with_odd(llabs(x - saved), n);
                limits.tick(100);
            } while (g == 1);
        }
        if (g != n) return g;
    }
}

namespace {

// An odd prime for trial division: x is divisible by it if x times the inverse mod 2^64 is at most "most", which is
// (2^64 - 1) / prime. Then that product is x / prime.
struct TrialPrime {
    ll prime;
    ull inverse, most;
};

constexpr auto TRIAL_PRIMES = [] {  // 3 to 251
    array<TrialPrime, 53> primes{};
    size_t count = 0;
    for (ll n = 3; count < primes.size(); n += 2) {
        bool is_prime = true;
        for (size_t i = 0; i < count; i++) is_prime = is_prime && n % primes[i].prime != 0;
        if (!is_prime) continue;
        ull inverse = (ull)n;
        for (int i = 0; i < 5; i++) inverse *= 2 - (ull)n * inverse;  // each step doubles the number of right bits
        primes[count++] = {n, inverse, ULLONG_MAX / (ull)n};
    }
    return primes;
}();
static_assert(TRIAL_PRIMES.back().prime == 251);

}  // namespace

vector<Factor> factorize(ll n, Limits &limits) {
    vector<Factor> result;
    if (n <= 1) return result;
    if (const int twos = __builtin_ctzll((ull)n)) {
        result.push_back({2, twos});
        n >>= twos;
    }
    ll tried = 1;
    for (const auto &[prime, inverse, most] : TRIAL_PRIMES) {
        if (prime * prime > n) break;
        tried++;
        int exponent = 0;
        for (ull quotient = (ull)n * inverse; quotient <= most; quotient = (ull)n * inverse) n = (ll)quotient, exponent++;
        if (exponent) result.push_back({prime, exponent});
    }
    limits.tick(10 + tried);
    if (n == 1) return result;
    if (n < 257 * 257) {  // 257 is the next prime
        result.push_back({n, 1});
        return result;
    }
    vector<ll> primes, parts{n};
    while (!parts.empty()) {
        const ll part = parts.back();
        parts.pop_back();
        limits.tick(500);
        if (is_prime(part)) {
            primes.push_back(part);
            continue;
        }
        const ll factor = pollard_rho(part, limits);
        parts.push_back(factor);
        parts.push_back(part / factor);
    }
    sort(primes.begin(), primes.end());
    for (ll p : primes) {  // all larger than those from before
        if (result.empty() || result.back().prime != p) result.push_back({p, 0});
        result.back().exponent++;
    }
    return result;
}

ll inverse_mod(ll a, ll m) {
    ll left = m, x = 0, right = a % m, y = 1;  // left = x a and right = y a mod m
    while (right) {
        const ll quotient = left / right;
        left -= quotient * right, x -= quotient * y;
        swap(left, right), swap(x, y);
    }
    return x < 0 ? x + m : x;
}

ll power(ll base, int exponent) {
    ll result = 1;
    while (exponent--) result *= base;
    return result;
}

static constexpr ll LISTED = 1000000;  // after that, a few terms alone are quicker than the list of all terms

// A000005, d(n): https://oeis.org/A000005
Num divisor_count(const Num &n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result *= e + 1;
    return result;
}

// A000203, sigma(n): https://oeis.org/A000203. The result can be larger than 64 bits.
Num divisor_sum(const Num &n, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        Num sum = 1;
        for (int i = 0; i < e; i++) sum = sum * p + 1;
        result = result * sum;
    }
    return result;
}

// sigma_k(n), the sum of the k-th powers of the divisors: https://oeis.org/A001157, "Formula", for k = 2, and the same
// with k in place of 2. It is multiplicative, and sigma_k(p^e) = 1 + p^k + ... + p^(ke).
static Num power_sum_at(ll p, int e, int k) {
    Num step = 1, sum = 1;
    for (int i = 0; i < k; i++) step = step * p;
    for (int i = 0; i < e; i++) sum = sum * step + 1;
    return sum;
}

static Num divisor_power_sum(const Num &n, int k, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result = result * power_sum_at(p, e, k);
    limits.check_digits(result.digits());
    return result;
}

vector<NativeSequence> divisor_power_sums() {
    static const pair<int, int> TABLE[] = {  // {A-number, k}
        {1157, 2},   {1158, 3},   {1159, 4},   {1160, 5},   {13954, 6},  {13955, 7},  {13956, 8},   {13957, 9},  {13958, 10},
        {13959, 11}, {13960, 12}, {13961, 13}, {13962, 14}, {13963, 15}, {13964, 16}, {13965, 17},  {13966, 18}, {13967, 19},
        {13968, 20}, {13969, 21}, {13970, 22}, {13971, 23}, {13972, 24}, {281959, 25}, {362870, 29}};
    vector<NativeSequence> sequences;
    for (auto [id, k] : TABLE) {
        auto compute = [k = k](const Num &n, Limits &limits) { return divisor_power_sum(n, k, limits); };
        sequences.push_back({id, 1, ANY_64_BIT, compute,
                             "Factors n with Pollard's rho, then multiplies 1 + p^k + ... + p^(ke) over its primes, where "
                             "k is the power."});
        sequences.back().list = list_from_prime_powers(
            [k = k](ll p, int e, Limits &) { return power_sum_at(p, e, k); }, multiplies<Num>(), 1);
        sequences.back().list_up_to = LISTED;
    }
    return sequences;
}

// A000010, phi(n): https://oeis.org/A000010
Num euler_phi(const Num &n, Limits &limits) {
    ll result = n.small();
    for (auto [p, e] : factorize(result, limits)) result = result / p * (p - 1);
    return result;
}

// A008683, mu(n): https://oeis.org/A008683
Num moebius(const Num &n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result = e > 1 ? 0 : -result;
    return result;
}

// A001221, omega(n): https://oeis.org/A001221
Num distinct_primes(const Num &n, Limits &limits) { return (ll)factorize(n.small(), limits).size(); }

// A001222, Omega(n): https://oeis.org/A001222
Num prime_factors(const Num &n, Limits &limits) {
    ll result = 0;
    for (auto [p, e] : factorize(n.small(), limits)) result += e;
    return result;
}

// A002322, Carmichael's lambda(n): https://oeis.org/A002322
// lambda(p^e) = p^(e - 1) (p - 1), halved for 8, 16, 32, ...
static ll lambda_at(ll p, int e) {
    const ll phi = power(p, e - 1) * (p - 1);
    return p == 2 && e >= 3 ? phi / 2 : phi;
}

Num carmichael_lambda(const Num &n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result = lcm(result, lambda_at(p, e));  // divides phi(n), so it fits
    return result;
}

// These functions, also with the list of all terms, where each is put together from two earlier ones
vector<NativeSequence> divisor_functions() {
    vector<NativeSequence> sequences{
        {.id = 5, .offset = 1, .largest = ANY_64_BIT, .compute = divisor_count,
         .method = "Factors n with Pollard's rho, then multiplies (exponent + 1) over its primes.",
         .list = list_from_prime_powers([](ll, int e, Limits &) { return e + 1; }, multiplies<Num>(), 1)},
        {.id = 203, .offset = 1, .largest = ANY_64_BIT, .compute = divisor_sum,
         .method = "Factors n with Pollard's rho, then multiplies 1 + p + ... + p^e over its primes.",
         .list = list_from_prime_powers([](ll p, int e, Limits &) { return power_sum_at(p, e, 1); }, multiplies<Num>(), 1)},
        {.id = 10, .offset = 1, .largest = ANY_64_BIT, .compute = euler_phi,
         .method = "Factors n with Pollard's rho, then multiplies p^(e-1) (p - 1) over its primes.",
         .list = list_from_prime_powers([](ll p, int e, Limits &) { return power(p, e - 1) * (p - 1); }, multiplies<Num>(), 1)},
        {.id = 8683, .offset = 1, .largest = ANY_64_BIT, .compute = moebius,
         .method = "Factors n with Pollard's rho: 0 if a prime repeats, otherwise -1 to the number of primes.",
         .list = list_from_prime_powers([](ll, int e, Limits &) { return e == 1 ? -1 : 0; }, multiplies<Num>(), 1)},
        {.id = 1221, .offset = 1, .largest = ANY_64_BIT, .compute = distinct_primes,
         .method = "Factors n with Pollard's rho, then counts the different primes.",
         .list = list_from_prime_powers([](ll, int, Limits &) { return 1; }, plus<Num>(), 0)},
        {.id = 1222, .offset = 1, .largest = ANY_64_BIT, .compute = prime_factors,
         .method = "Factors n with Pollard's rho, then counts the primes with repeats.",
         .list = list_from_prime_powers([](ll, int e, Limits &) { return e; }, plus<Num>(), 0)},
        {.id = 2322, .offset = 1, .largest = ANY_64_BIT, .compute = carmichael_lambda,
         .method = "Factors n with Pollard's rho, then takes the least common multiple of lambda(p^e) over its primes.",
         .list = list_from_prime_powers([](ll p, int e, Limits &) { return lambda_at(p, e); },
                                        [](const Num &a, const Num &b) -> Num { return lcm(a.small(), b.small()); }, 1)},
    };
    for (NativeSequence &sequence : sequences) sequence.list_up_to = LISTED;
    return sequences;
}

ll pow_mod(ll base, ll exponent, ll modulus) {
    i128 result = 1 % modulus, b = base % modulus;
    if (b < 0) b += modulus;
    for (; exponent > 0; exponent /= 2, b = b * b % modulus)
        if (exponent % 2) result = result * b % modulus;
    return (ll)result;
}

ll order_of(ll base, ll m, Limits &limits) {
    if (m == 1) return 1;
    ll order = carmichael_lambda(m, limits).small();  // a multiple of the order
    for (auto [p, e] : factorize(order, limits))
        while (order % p == 0 && pow_mod(base, order / p, m) == 1) order /= p;
    return order;
}
