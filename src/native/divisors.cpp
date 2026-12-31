// Functions of the prime factorization, with miller_rabin (here is_prime), pollard_rho and factorize adapted from the
// developer's cpp_templates/math. Changed: the random numbers have a fixed seed (the code here may not read a clock),
// each thread has its own, and the search stops at the time limit. multiplicative.cpp uses is_prime and factorize too.

#include <numeric>
#include <random>

#include "native/native.hpp"
#include "native/tools.hpp"

static ll mul_mod(ll a, ll b, ll m) { return (ll)((i128)a * b % m); }

// Is n prime? Certain for every n that fits in a long long, with these bases (Jim Sinclair, see miller-rabin.appspot.com).
bool is_prime(ll n) {
    if (n < 2) return false;
    for (ll p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37})
        if (n % p == 0) return n == p;
    if (n < 41 * 41) return true;
    const int s = __builtin_ctzll(n - 1);
    const ll d = (n - 1) >> s;
    const OddModulus mod(n);
    const ll one = mod.to(1), minus_one = n - one;
    for (ll base : {2, 325, 9375, 28178, 450775, 9780504, 1795265022}) {
        ll x = mod.power(mod.to(base % n), d);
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

// a factor of a composite n, not 1 or n (Pollard's rho, Brent's variant), about n^(1/4) steps
static ll pollard_rho(ll n, Limits &limits) {
    if (n % 2 == 0) return 2;
    static thread_local mt19937_64 random(20261225);
    while (true) {
        ll c = (ll)(random() % (ull)(n - 1)) + 1, y = (ll)(random() % (ull)n), x = y, saved = y, q = 1, g = 1;
        auto step = [&](ll v) { return (ll)(((i128)v * v + c) % n); };
        for (ll r = 1; g == 1; r *= 2) {
            x = y;
            for (ll i = 0; i < r; i++) y = step(y);
            limits.tick(20 * r);
            for (ll k = 0; k < r && g == 1; k += 128) {  // a gcd for every 128 steps, because it is slow
                limits.tick(20 * 128);
                saved = y;
                for (ll i = 0; i < min(128LL, r - k); i++) {
                    y = step(y);
                    q = mul_mod(q, llabs(x - y), n);
                }
                g = gcd(q, n);
            }
        }
        if (g == n) {  // the batch went too far: repeat it one step at a time
            do {
                saved = step(saved);
                g = gcd(llabs(x - saved), n);
                limits.tick(40);
            } while (g == 1);
        }
        if (g != n) return g;
    }
}

vector<Factor> factorize(ll n, Limits &limits) {
    vector<ll> primes;
    ll p = 2;
    for (; p < 100 && p * p <= n; p++) {
        for (; n % p == 0; n /= p) primes.push_back(p);
    }
    limits.tick(2 * p);
    vector<ll> parts;
    if (n > 1) parts.push_back(n);
    while (!parts.empty()) {
        ll part = parts.back();
        parts.pop_back();
        limits.tick(500);
        if (is_prime(part)) {
            primes.push_back(part);
            continue;
        }
        ll factor = pollard_rho(part, limits);
        parts.push_back(factor);
        parts.push_back(part / factor);
    }
    sort(primes.begin(), primes.end());
    vector<Factor> result;
    for (ll p : primes) {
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
static Num divisor_power_sum(const Num &n, int k, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        Num step = 1, sum = 1;
        for (int i = 0; i < k; i++) step = step * p;
        for (int i = 0; i < e; i++) sum = sum * step + 1;
        result = result * sum;
    }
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
Num carmichael_lambda(const Num &n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        ll part = power(p, e - 1) * (p - 1);
        if (p == 2 && e >= 3) part /= 2;
        result = lcm(result, part);  // a divisor of phi(n), so it fits
    }
    return result;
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
