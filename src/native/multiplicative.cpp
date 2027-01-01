// The family MU, multiplicative functions: a(mn) = a(m) a(n) whenever m and n are coprime, so a(n) is the product of
// the values a(p^e) at the prime powers p^e of n. One method, multiplicative(), and one table: each row is a sequence,
// with what a(p^e) is. multiplicative_formulas.cpp has those from the tables in web/data. See
// docs/families/05-multiplicative.md.

#include <cmath>
#include <functional>
#include <numeric>

#include "native/native.hpp"
#include "native/prime_powers.hpp"

using i128 = __int128;

Num multiplicative(ll n, PrimePowerValue value, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n, limits)) {
        result = result * value(p, e, limits);
        if (result.is_zero()) break;
        limits.check_digits((double)result.digits());
    }
    return result;
}

// --- Arithmetic for the values at prime powers ---

static Num power(Num base, ll exponent, Limits &limits) {  // exponent >= 0
    if (base.is_zero() || exponent == 0) return exponent == 0 ? 1 : 0;
    limits.check_digits((double)(base.digits() - 1) * (double)exponent);
    Num result = 1;
    for (; exponent > 0; exponent >>= 1) {
        if (exponent & 1) result = result * base;
        if (exponent > 1) base = base * base;
    }
    return result;
}

static Num geometric(const Num &q, int e, Limits &limits) {  // 1 + q + q^2 + ... + q^e
    limits.check_digits((double)q.digits() * e);
    Num sum = 1;
    for (int i = 0; i < e; i++) sum = sum * q + 1;
    return sum;
}

// (q - 1) q^(e - 1)
static Num phi_like(const Num &q, int e, Limits &limits) { return (q - 1) * power(q, e - 1, limits); }

static ll choose(ll n, int k) {  // a small binomial coefficient
    ll result = 1;
    for (int i = 1; i <= k; i++) result = result * (n - k + i) / i;
    return result;
}

static int is_even(int e) { return e % 2 == 0 ? 1 : 0; }

// The values at p^e of a Hecke eigenform: a(p^e) = a(p) a(p^(e-1)) - c a(p^(e-2)), with a(1) = 1. c is p^(w-1)
// times a character, for weight w.
static Num hecke(const Num &at_prime, const Num &c, int e) {
    Num before = 1, now = at_prime;
    for (int i = 1; i < e; i++) {
        Num next = at_prime * now - c * before;
        before = now;
        now = next;
    }
    return now;
}

// --- Primes ---

static ll prime_index(ll p, Limits &limits) { return prime_count(p, limits).small(); }  // k, if p is the k-th prime

// p#, the product of the primes up to p
static Num primorial_up_to(ll p, Limits &limits) {
    limits.check_digits(0.3 * (double)p - 10);  // far below its length, so that a huge p is refused before the count
    return primorial(prime_index(p, limits), limits);
}

static ll mul_mod(ll a, ll b, ll m) { return (ll)((i128)a * b % m); }

static ll pow_mod(ll a, ll b, ll m) {
    ll result = 1 % m;
    for (a %= m; b; b >>= 1, a = mul_mod(a, a, m))
        if (b & 1) result = mul_mod(result, a, m);
    return result;
}

static ll isqrt(ll n) {  // floor(sqrt(n)), n >= 0
    ll r = (ll)sqrtl((long double)n);
    while ((i128)r * r > n) r--;
    while ((i128)(r + 1) * (r + 1) <= n) r++;
    return r;
}

int jacobi(ll a, ll n) {
    a %= n;
    if (a < 0) a += n;
    int result = 1;
    while (a != 0) {
        for (; a % 2 == 0; a /= 2)
            if (n % 8 == 3 || n % 8 == 5) result = -result;
        swap(a, n);
        if (a % 4 == 3 && n % 4 == 3) result = -result;
        a %= n;
    }
    return n == 1 ? result : 0;
}

int kronecker(ll a, ll n) {
    int result = 1;
    for (; n % 2 == 0; n /= 2) {
        if (a % 2 == 0) return 0;
        ll r = (a % 8 + 8) % 8;
        if (r == 3 || r == 5) result = -result;
    }
    return result * jacobi(a, n);
}

// a square root of a modulo an odd prime p, if a is a square there (Tonelli and Shanks)
static ll sqrt_mod(ll a, ll p) {
    a %= p;
    if (a < 0) a += p;
    if (a == 0) return 0;
    ll odd = p - 1;
    int twos = 0;
    for (; odd % 2 == 0; odd /= 2) twos++;
    ll z = 2;
    while (jacobi(z, p) != -1) z++;
    ll c = pow_mod(z, odd, p), t = pow_mod(a, odd, p), root = pow_mod(a, (odd + 1) / 2, p);
    for (int m = twos; t != 1;) {
        int i = 0;
        for (ll t2 = t; t2 != 1; t2 = mul_mod(t2, t2, p)) i++;
        ll b = c;
        for (int j = 0; j < m - i - 1; j++) b = mul_mod(b, b, p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        root = mul_mod(root, b, p);
    }
    return root;
}

pair<ll, ll> cornacchia(ll d, ll p, int m) {
    const ll size = m * p;
    const pair<ll, ll> none = {0, 0};
    if (p == 2 || d % p == 0) {  // too small for the algorithm
        for (ll y = 0; (i128)d * y * y <= size; y++)
            if (ll x = isqrt(size - d * y * y); x * x + d * y * y == size) return {x, y};
        return none;
    }
    if (jacobi(-d % p, p) != 1) return none;
    ll a = p, b = sqrt_mod(-d, p);
    if (m == 4) {
        a = 2 * p;
        if (b % 2 != d % 2) b = p - b;
    }
    while ((i128)b * b > size) {
        ll rest = a % b;
        a = b;
        b = rest;
    }
    ll rest = size - b * b, y = rest % d == 0 ? isqrt(rest / d) : 0;
    if ((i128)d * y * y != rest) return none;
    return {b, y};
}

// 2 Re((x + iy)^8) for p = x^2 + y^2: a(p) of A002607
static Num two_squares_eighth_power(ll p) {
    auto [x, y] = cornacchia(1, p);
    Num re = x, im = y;
    for (int i = 0; i < 3; i++) {  // squared three times
        Num next_re = re * re - im * im;
        im = re * im * 2;
        re = next_re;
    }
    return re * 2;
}

// For odd p, y^2 + (a1 x + a3) y = f is (2y + a1 x + a3)^2 = 4f + (a1 x + a3)^2 = g, which has 1 + (g | p) solutions y.
ll curve_trace(ll p, const Curve &curve, Limits &limits) {
    const auto [a1, a2, a3, a4, a6] = curve;
    ll solutions = 0;
    if (p == 2) {
        for (ll x = 0; x < 2; x++)
            for (ll y = 0; y < 2; y++)
                solutions += (y * y + a1 * x * y + a3 * y - x * x * x - a2 * x * x - a4 * x - a6) % 2 == 0;
        return p - solutions;
    }
    for (ll x = 0; x < p; x++) {  // p and the coefficients are small, so this fits
        ll f = (((x + a2) % p * x + a4) % p * x + a6) % p, side = (a1 * x + a3) % p;
        solutions += 1 + jacobi((4 * f + side * side) % p, p);
        limits.tick(20);
    }
    return p - solutions;
}

// a(p^e) for the L-series of such a curve, with one prime of bad reduction
static Num curve_value(ll p, int e, const Curve &curve, ll bad, Limits &limits) {
    Num at_prime = curve_trace(p, curve, limits);
    if (p == bad) return power(at_prime, e, limits);
    return hecke(at_prime, p, e);
}

// --- Solutions of diagonal equations mod p^e ---

// s_1 x_1^k + ... + s_v x_v^k = t, where each sign s_i is 1 or -1, and t is 0 or 1
struct Diagonal {
    int k;
    vector<int> signs;
    int t;
};

static Num from_128(i128 v) {
    if (v < 0) return Num(0) - from_128(-v);
    string digits;
    do digits += char('0' + (int)(v % 10)); while ((v /= 10) > 0);
    return Num(string(digits.rbegin(), digits.rend()));
}

static i128 power_128(ll base, ll exponent) {
    i128 result = 1;
    for (ll i = 0; i < exponent; i++) result *= base;
    return result;
}

// By listing them: how often each value of x^k mod q comes up, and then one variable after the other. For small q.
static i128 count_directly(ll q, const Diagonal &equation, Limits &limits) {
    vector<ll> often(q);
    for (ll x = 0; x < q; x++) often[pow_mod(x, equation.k, q)]++;
    vector<pair<ll, ll>> powers;  // (value, how often)
    for (ll v = 0; v < q; v++)
        if (often[v]) powers.push_back({v, often[v]});
    vector<i128> ways(q);  // how many choices of the variables so far give each value of the sum
    ways[0] = 1;
    for (int sign : equation.signs) {
        vector<i128> next(q);
        for (ll u = 0; u < q; u++) {
            if (!ways[u]) continue;
            for (auto [v, count] : powers) next[(u + (sign > 0 ? v : q - v)) % q] += ways[u] * count;
            limits.tick((ll)powers.size());
        }
        ways = std::move(next);
    }
    return ways[equation.t % q];
}

static ll primitive_root(ll p, Limits &limits) {
    vector<Factor> factors = factorize(p - 1, limits);
    for (ll g = 2;; g++) {
        bool generates = true;
        for (auto [q, e] : factors) generates = generates && pow_mod(g, (p - 1) / q, p) != 1;
        if (generates) return g;
    }
}

// Mod a prime p that doesn't divide k. The nonzero k-th powers are the d-th powers for d = gcd(k, p - 1), and each comes
// from d values of x. So the number of ways to reach a sum u only depends on the class of u: 0, or u times the d-th
// powers. With g a primitive root, g^i is in class i mod d. Each variable takes one pass over the d-th powers per class.
static i128 count_mod_prime(ll p, const Diagonal &equation, Limits &limits) {
    const ll d = std::gcd((ll)equation.k, p - 1), v = (ll)equation.signs.size();
    if (d == 1) return power_128(p, v - 1);  // x^k takes each value once, so the last variable is fixed by the others
    const ll g = primitive_root(p, limits);
    vector<unsigned char> class_of(p, (unsigned char)d);  // d for 0
    vector<ll> powers;  // the nonzero d-th powers
    for (ll i = 0, u = 1; i < p - 1; i++, u = mul_mod(u, g, p)) {
        class_of[u] = (unsigned char)(i % d);
        if (i % d == 0) powers.push_back(u);
        limits.tick();
    }
    vector<ll> representative(d + 1, 0);  // of each class, and 0 for the class of 0
    for (ll i = 0, u = 1; i < d; i++, u = mul_mod(u, g, p)) representative[i] = u;
    vector<i128> ways(d + 1, 0);  // for each class: with no variables yet, only 0 can be reached
    ways[d] = 1;
    for (int sign : equation.signs) {
        vector<i128> next(d + 1, 0);
        for (ll j = 0; j <= d; j++) {
            const ll u = representative[j];
            i128 sum = ways[class_of[u]];  // x = 0
            for (ll h : powers) sum += ways[class_of[(u + (sign > 0 ? p - h : h)) % p]] * d;  // the sum before was u - s h
            next[j] = sum;
            limits.tick((ll)powers.size());
        }
        ways = next;
    }
    return ways[equation.t == 0 ? d : 0];
}

// The solutions with some x_i not divisible by p have a gradient k s_i x_i^(k-1) with exactly c = valuation(k, p)
// factors p. From p^(2c+1) on, each step to the next power of p multiplies their number by p^(v-1) (Hensel). In the
// others, each x_i is p times a number mod p^(m-1), so they are p^(v(k-1)) times the solutions mod p^(m-k).
static Num count_diagonal(ll p, int e, const Diagonal &equation, Limits &limits) {
    const ll v = (ll)equation.signs.size();
    int c = 0;
    for (int k = equation.k; k % p == 0; k /= (int)p) c++;
    const int start = 2 * c + 1;
    function<Num(int)> count, all_divisible;
    all_divisible = [&](int m) -> Num {  // solutions mod p^m with every x_i divisible by p
        if (equation.t != 0) return 0;
        if (m <= equation.k) return power(p, v * (m - 1), limits);
        return power(p, v * (equation.k - 1), limits) * count(m - equation.k);
    };
    count = [&](int m) -> Num {
        if (m == 0) return 1;
        if (c == 0 && m == 1) return from_128(count_mod_prime(p, equation, limits));
        if (m <= start) return from_128(count_directly(power(p, m, limits).small(), equation, limits));
        return (count(start) - all_divisible(start)) * power(p, (v - 1) * (m - start), limits) + all_divisible(m);
    };
    return count(e);
}

static const Diagonal FERMAT_3 = {3, {1, 1, -1}, 0}, FERMAT_4 = {4, {1, 1, -1}, 0}, FERMAT_5 = {5, {1, 1, -1}, 0},
                      FERMAT_6 = {6, {1, 1, -1}, 0}, FERMAT_7 = {7, {1, 1, -1}, 0}, FERMAT_8 = {8, {1, 1, -1}, 0},
                      FERMAT_9 = {9, {1, 1, -1}, 0}, FERMAT_10 = {10, {1, 1, -1}, 0},
                      THREE_CUBES_1 = {3, {1, 1, 1}, 1}, FOUR_CUBES_1 = {3, {1, 1, 1, 1}, 1},
                      FOUR_CUBES_0 = {3, {1, 1, 1, 1}, 0}, FIVE_SQUARES = {2, {1, 1, 1, 1, -1}, 0};
constexpr ll WITH_DIAGONAL = 10000000;  // so that the counts at primes fit in 128 bits

// --- The table ---

// Each row is one sequence: its A-number, a(p^e) as text for the method, and a(p^e) as a function of the prime p, the
// exponent e >= 1, and the limits.
struct Row {
    int id;
    const char *text;
    PrimePowerValue value;
    ll largest = ANY_64_BIT;
    optional<ll> at_zero = nullopt;  // a(0), for the sequences that start at n = 0
    bool odd = false;  // a(n) = f(2n - 1) for a multiplicative f: the entry leaves out the terms f(2n), which are 0
    bool counted = false;  // counted here from the definition, instead of with a formula from the OEIS
};

#define AT_PRIME_POWER []([[maybe_unused]] ll p, [[maybe_unused]] int e, [[maybe_unused]] Limits &limits) -> Num

constexpr ll WITH_PRIME_COUNT = 10000000000000;  // as for A000720
constexpr ll WITH_NEXT_PRIME = 1000000000000000000;
constexpr ll WITH_PARTITIONS = 2000000;  // pi(2000000) + 1 = 148934, and partitions go up to 150000
constexpr ll WITH_CURVE = LARGEST_FOR_CURVE;

// The values at prime powers are from the entry of each sequence, https://oeis.org/A000026 and so on: from its name if
// that defines it as multiplicative, and otherwise from its Formula section ("Multiplicative with a(p^e) = ...", most
// of them by David W. Wilson), unless the comment says otherwise. The tests compare each with its definition.
static const Row ROWS[] = {
    {26, "p e", AT_PRIME_POWER { return Num(p) * e; }},
    {56, "(p^2 - 1) p^(3e - 2)", AT_PRIME_POWER { return (Num(p) * p - 1) * power(p, 3 * e - 2, limits); }},
    {82, "p^(2e - 1) (p + 1)", AT_PRIME_POWER { return power(p, 2 * e - 1, limits) * (Num(p) + 1); }},
    {86, "1 for 3, 0 for 3^e with e > 1, 2 if p = 1 mod 3, 0 if p = 2 mod 3",
     AT_PRIME_POWER { return p == 3 ? (e == 1 ? 1 : 0) : (p % 3 == 1 ? 2 : 0); }},
    {89, "1 for 2, 0 for 2^e with e > 1, 2 if p = 1 mod 4, 0 if p = 3 mod 4",
     AT_PRIME_POWER { return p == 2 ? (e == 1 ? 1 : 0) : (p % 4 == 1 ? 2 : 0); }},
    {91, "2 for 2^e, 2 for 3, 0 for 3^e with e > 1, 2 if p = 1 mod 3, 0 if p = 2 mod 3",
     AT_PRIME_POWER { return p == 2 ? 2 : p == 3 ? (e == 1 ? 2 : 0) : (p % 3 == 1 ? 2 : 0); }},
    // Michael Somos
    {95, "2 for 2, 0 for 2^e with e > 1, 2 if p = 1 mod 4, 0 if p = 3 mod 4",
     AT_PRIME_POWER { return p == 2 ? (e == 1 ? 2 : 0) : (p % 4 == 1 ? 2 : 0); }},
    // T. D. Noe
    {113, "3 2^floor((e-1)/2) for 2^e with e < 7, 3 2^(e-4) for e >= 7; 4 for 3^e with e < 3, 4 3^(e-2) for e >= 3; "
          "(p + 1) p^(e-1) for p > 3",
     AT_PRIME_POWER {
         if (p == 2) return power(2, e < 7 ? (e - 1) / 2 : e - 4, limits) * 3;
         if (p == 3) return power(3, e < 3 ? 0 : e - 2, limits) * 4;
         return (Num(p) + 1) * power(p, e - 1, limits);
     }},
    {188, "p^floor(e/2)", AT_PRIME_POWER { return power(p, e / 2, limits); }},
    {189, "p^floor(2e/3)", AT_PRIME_POWER { return power(p, 2 * e / 3, limits); }},
    {190, "p^floor(3e/4)", AT_PRIME_POWER { return power(p, 3 * e / 4, limits); }},
    {224, "floor(2^e / 6) + 2 for 2^e, floor(p^(e+1) / (2p + 2)) + 1 for odd p",
     AT_PRIME_POWER {
         if (p == 2) return power(2, e, limits) / 6 + 2;
         return power(p, e + 1, limits) / (Num(p) * 2 + 2) + 1;
     }},
    {265, "1 for 2^e, p^e for odd p", AT_PRIME_POWER { return p == 2 ? 1 : power(p, e, limits); }},
    // Michael Somos
    {377, "1 for 2^e and 3^e, e + 1 if p = 1, 5, 7 or 11 mod 24, "
          "1 or 0 for even or odd e if p = 13, 17, 19 or 23 mod 24",
     AT_PRIME_POWER {
         if (p == 2 || p == 3) return 1;
         ll r = p % 24;
         return r == 1 || r == 5 || r == 7 || r == 11 ? e + 1 : is_even(e);
     },
     ANY_64_BIT, 1},
    {593, "1 for 2^e, 1 + p + ... + p^e for odd p", AT_PRIME_POWER { return p == 2 ? 1 : geometric(p, e, limits); }},
    {688, "the number of partitions of e", AT_PRIME_POWER { return partitions(e, limits); }},
    {1001, "(p^(e+1) - 1) (p^(e+2) - 1) / ((p - 1) (p^2 - 1))",
     AT_PRIME_POWER {
         return (power(p, e + 1, limits) - 1) * (power(p, e + 2, limits) - 1) / ((Num(p) - 1) * (Num(p) * p - 1));
     }},
    {1227, "1 for 2^e, e + 1 for odd p", AT_PRIME_POWER { return p == 2 ? 1 : e + 1; }},
    {1511, "e + 1 for 2^e, 1 for odd p", AT_PRIME_POWER { return p == 2 ? e + 1 : 1; }},
    {1615, "(p + 1) p^(e-1)", AT_PRIME_POWER { return (Num(p) + 1) * power(p, e - 1, limits); }},
    {1616, "p^floor(e/2) + p^floor((e-1)/2)",
     AT_PRIME_POWER { return power(p, e / 2, limits) + power(p, (e - 1) / 2, limits); }},
    {2129, "3 - 2^(e+1) for 2^e, 1 + p + ... + p^e for odd p",
     AT_PRIME_POWER { return p == 2 ? 3 - power(2, e + 1, limits) : geometric(p, e, limits); }},
    {2131, "2^e for 2^e, 1 + p + ... + p^e for odd p",
     AT_PRIME_POWER { return p == 2 ? power(2, e, limits) : geometric(p, e, limits); }},
    {2173, "1 for 2^e, 1 + q + ... + q^e with q = p^2 if p = 1 mod 4 and q = -p^2 if p = 3 mod 4",
     AT_PRIME_POWER {
         if (p == 2) return 1;
         Num square = Num(p) * p;
         return geometric(p % 4 == 1 ? square : -square, e, limits);
     }},
    // Michael Somos, in the PARI program of May 20 2005
    {2324, "1 for 3^e, e + 1 if p = 1 mod 3, 1 or 0 for even or odd e if p = 2 mod 3",
     AT_PRIME_POWER { return p == 3 ? 1 : p % 3 == 1 ? e + 1 : is_even(e); }},
    // Michael Somos
    {2325, "1 for 2^e, e + 1 if p = 1 or 3 mod 8, 1 or 0 for even or odd e if p = 5 or 7 mod 8",
     AT_PRIME_POWER { return p == 2 ? 1 : p % 8 == 1 || p % 8 == 3 ? e + 1 : is_even(e); }},
    // Michael Somos
    {2408, "-8^e for 2^e, 1 + p^3 + ... + p^(3e) for odd p",
     AT_PRIME_POWER { return p == 2 ? -power(8, e, limits) : geometric(power(p, 3, limits), e, limits); },
     ANY_64_BIT, 0},
    {2472, "2^(e-1) for 2^e, (p - 2) p^(e-1) for odd p",
     AT_PRIME_POWER { return p == 2 ? power(2, e - 1, limits) : (Num(p) - 2) * power(p, e - 1, limits); }},
    // Michael Somos
    {2607, "16^e for 2^e, p^(4e) or 0 for even or odd e if p = 3 mod 4, and if p = 1 mod 4: "
           "a(p^e) = a(p) a(p^(e-1)) - p^8 a(p^(e-2)), with a(p) = 2 Re((x + iy)^8) for p = x^2 + y^2",
     AT_PRIME_POWER {
         if (p == 2) return power(16, e, limits);
         if (p % 4 == 3) return e % 2 ? 0 : power(p, 4 * e, limits);
         return hecke(two_squares_eighth_power(p), power(p, 8, limits), e);
     }},
    {2618, "(p - 1) p^(2e-1)", AT_PRIME_POWER { return (Num(p) - 1) * power(p, 2 * e - 1, limits); }},
    {2654, "1 for 2^e, e + 1 if p = 1 mod 4, 1 or 0 for even or odd e if p = 3 mod 4",
     AT_PRIME_POWER { return p == 2 ? 1 : p % 4 == 1 ? e + 1 : is_even(e); }},
    // Michael Somos. 2 isn't x^2 + 7y^2, so its value is given.
    {2656, "(-7)^e for 7^e, p^e or 0 for even or odd e if p = 3, 5 or 6 mod 7, and if p = 1, 2 or 4 mod 7: "
           "a(p^e) = a(p) a(p^(e-1)) - p^2 a(p^(e-2)), with a(2) = -3 and a(p) = 2 (x^2 - 7y^2) for p = x^2 + 7y^2",
     AT_PRIME_POWER {
         if (p == 7) return power(-7, e, limits);
         ll r = p % 7;
         if (r == 3 || r == 5 || r == 6) return e % 2 ? 0 : power(p, e, limits);
         Num at_prime = -3;
         if (p != 2) {
             auto [x, y] = cornacchia(7, p);
             at_prime = (Num(x) * x - Num(y) * y * 7) * 2;
         }
         return hecke(at_prime, Num(p) * p, e);
     }},
    {3484, "2e + 1, 2e, 2e or 2e + 2 for 2^e with e = 0, 1, 2 or 3 mod 4, and 1 for odd p",
     AT_PRIME_POWER {
         static const int EXTRA[] = {1, 0, 0, 2};
         return p == 2 ? 2 * e + EXTRA[e % 4] : 1;
     }},
    // Vladeta Jovovic
    {3557, "p^(e-1)", AT_PRIME_POWER { return power(p, e - 1, limits); }},
    {3958, "(p - 1)^e", AT_PRIME_POWER { return power(p - 1, e, limits); }},
    {3959, "(p + 1)^e", AT_PRIME_POWER { return power(Num(p) + 1, e, limits); }},
    {3960, "floor((p + 1)/2)^e", AT_PRIME_POWER { return power((Num(p) + 1) / 2, e, limits); }},
    {3961, "q^e, where q is the next prime after p", AT_PRIME_POWER { return power(next_prime(p), e, limits); },
     WITH_NEXT_PRIME},
    {3962, "((q + 1)/2)^e, where q is the next prime after p",
     AT_PRIME_POWER { return power((Num(next_prime(p)) + 1) / 2, e, limits); }, WITH_NEXT_PRIME},
    {3963, "k^e, if p is the k-th prime", AT_PRIME_POWER { return power(prime_index(p, limits), e, limits); },
     WITH_PRIME_COUNT},
    {3964, "partitions(k + 1)^e, if p is the k-th prime",
     AT_PRIME_POWER { return power(partitions(prime_index(p, limits) + 1, limits), e, limits); }, WITH_PARTITIONS},
    {3965, "Fibonacci(k + 2)^e, if p is the k-th prime",
     AT_PRIME_POWER { return power(fibonacci(prime_index(p, limits) + 2, limits), e, limits); }, WITH_PRIME_COUNT},
    {3966, "(p - 2) (p - 1)^(e-1)", AT_PRIME_POWER { return (Num(p) - 2) * power(p - 1, e - 1, limits); }},
    {3967, "1 + (p - 1) + ... + (p - 1)^e", AT_PRIME_POWER { return geometric(p - 1, e, limits); }},
    {3968, "p (p + 1)^(e-1)", AT_PRIME_POWER { return Num(p) * power(Num(p) + 1, e - 1, limits); }},
    {3969, "1 + (p + 1) + ... + (p + 1)^e", AT_PRIME_POWER { return geometric(Num(p) + 1, e, limits); }},
    {3970, "((p - 1)/2) ((p + 1)/2)^(e-1)",
     AT_PRIME_POWER { return Num((p - 1) / 2) * power((Num(p) + 1) / 2, e - 1, limits); }, ANY_64_BIT / 2 + 1,
     nullopt, true},
    {3971, "1 + q + ... + q^e with q = floor((p + 1)/2)",
     AT_PRIME_POWER { return geometric((Num(p) + 1) / 2, e, limits); }},
    {3972, "(q - 1) q^(e-1), where q is the next prime after p",
     AT_PRIME_POWER { return phi_like(next_prime(p), e, limits); }, WITH_NEXT_PRIME},
    {3973, "1 + q + ... + q^e, where q is the next prime after p",
     AT_PRIME_POWER { return geometric(next_prime(p), e, limits); }, WITH_NEXT_PRIME},
    {3974, "((q - 1)/2) ((q + 1)/2)^(e-1), where q is the next prime after p",
     AT_PRIME_POWER {
         Num q = next_prime(p);
         return (q - 1) / 2 * power((q + 1) / 2, e - 1, limits);
     },
     WITH_NEXT_PRIME},
    {3975, "1 + c + ... + c^e with c = (q + 1)/2, where q is the next prime after p",
     AT_PRIME_POWER { return geometric((Num(next_prime(p)) + 1) / 2, e, limits); }, WITH_NEXT_PRIME},
    {3976, "(k - 1) k^(e-1), if p is the k-th prime",
     AT_PRIME_POWER { return phi_like(prime_index(p, limits), e, limits); }, WITH_PRIME_COUNT / 2, nullopt, true},
    {3977, "1 + k + ... + k^e, if p is the k-th prime",
     AT_PRIME_POWER { return geometric(prime_index(p, limits), e, limits); }, WITH_PRIME_COUNT},
    {3978, "(q - 1) q^(e-1) with q = partitions(k + 1), if p is the k-th prime",
     AT_PRIME_POWER { return phi_like(partitions(prime_index(p, limits) + 1, limits), e, limits); }, WITH_PARTITIONS},
    {3979, "1 + q + ... + q^e with q = partitions(k + 1), if p is the k-th prime",
     AT_PRIME_POWER { return geometric(partitions(prime_index(p, limits) + 1, limits), e, limits); }, WITH_PARTITIONS},
    {3980, "(q - 1) q^(e-1) with q = Fibonacci(k + 2), if p is the k-th prime",
     AT_PRIME_POWER { return phi_like(fibonacci(prime_index(p, limits) + 2, limits), e, limits); }, WITH_PRIME_COUNT},
    {3981, "1 + q + ... + q^e with q = Fibonacci(k + 2), if p is the k-th prime",
     AT_PRIME_POWER { return geometric(fibonacci(prime_index(p, limits) + 2, limits), e, limits); }, WITH_PRIME_COUNT},
    // From the generating function in the name: 1 at the odd squares, 2 at the squares of multiples of 4, and 1 at 0.
    {4530, "2 for 2^e with e even and e >= 4, otherwise 0; 1 or 0 for even or odd e if p is odd",
     AT_PRIME_POWER { return p == 2 ? (e % 2 == 0 && e >= 4 ? 2 : 0) : is_even(e); }, ANY_64_BIT, 1},
    {5361, "e", AT_PRIME_POWER { return e; }},
    {6519, "2^e for 2^e, 1 for odd p", AT_PRIME_POWER { return p == 2 ? power(2, e, limits) : 1; }},
    // Michael Somos, with a(p) of the elliptic curve "11a3" by its definition
    {6571, "1 for 11^e, and a(p^e) = a(p) a(p^(e-1)) - p a(p^(e-2)) for p != 11, where a(p) is p minus the number of "
           "solutions of y^2 + y = x^3 - x^2 mod p",
     AT_PRIME_POWER { return curve_value(p, e, {0, -1, 1, 0, 0}, 11, limits); }, WITH_CURVE},
    // Mitch Harris
    {7331, "8^e for 2^e, 1 + p^3 + ... + p^(3e) for odd p",
     AT_PRIME_POWER { return p == 2 ? power(8, e, limits) : geometric(power(p, 3, limits), e, limits); }, ANY_64_BIT,
     0},
    // Lekraj Beedassy
    {7425, "(e + 1)(e + 2)/2", AT_PRIME_POWER { return choose(e + 2, 2); }},
    // Charles R Greathouse IV, in the PARI program of Oct 28 2017
    {7426, "(e + 1)(e + 2)(e + 3)/6", AT_PRIME_POWER { return choose(e + 3, 3); }},
    {7427, "binomial(2, e) (-1)^e", AT_PRIME_POWER { return e == 1 ? -2 : e == 2 ? 1 : 0; }},
    {7428, "binomial(3, e) (-1)^e", AT_PRIME_POWER { return e == 1 ? -3 : e == 2 ? 3 : e == 3 ? -1 : 0; }},
    // Vladeta Jovovic
    {7429, "(p (p^(e+1) - 1) - (p - 1)(e + 1)) / (p - 1)^2",
     AT_PRIME_POWER {
         return (Num(p) * (power(p, e + 1, limits) - 1) - (Num(p) - 1) * (e + 1)) / ((Num(p) - 1) * (Num(p) - 1));
     }},
    {7430, "the sum of binomial(e - k + 2, 2) p^k for k = 0 to e",
     AT_PRIME_POWER {
         Num sum = 0;
         for (int k = e; k >= 0; k--) sum = sum * p + choose(e - k + 2, 2);
         return sum;
     }},
    // Vladeta Jovovic
    {7431, "p - 2 for p, (p - 1)^2 p^(e-2) for e > 1",
     AT_PRIME_POWER { return e == 1 ? Num(p) - 2 : (Num(p) - 1) * (Num(p) - 1) * power(p, e - 2, limits); },
     ANY_64_BIT, 0},
    {7432, "the sum of (-1)^k binomial(3, k) p^(e-k) for k = 0 to min(e, 3)",
     AT_PRIME_POWER {
         Num sum = 0;
         for (int k = 0; k <= min(e, 3); k++) sum = sum + power(p, e - k, limits) * (choose(3, k) * (k % 2 ? -1 : 1));
         return sum;
     }},
    // Michael Somos
    {7433, "(p^(2e+4) - (e + 2) p^2 + e + 1) / (p^2 - 1)^2",
     AT_PRIME_POWER {
         Num square = Num(p) * p;
         return (power(p, 2 * e + 4, limits) - square * (e + 2) + (e + 1)) / ((square - 1) * (square - 1));
     }},
    // Vladeta Jovovic
    {7434, "p^(2e) - p^(2e-2)", AT_PRIME_POWER { return power(p, 2 * e, limits) - power(p, 2 * e - 2, limits); }},
    // Michael Somos, with a(p) of the elliptic curve "37a1" by its definition
    {7653, "a(37)^e for 37^e, and a(p^e) = a(p) a(p^(e-1)) - p a(p^(e-2)) for p != 37, where a(p) is p minus the "
           "number of solutions of y^2 + y = x^3 - x mod p",
     AT_PRIME_POWER { return curve_value(p, e, {0, 0, 1, -1, 0}, 37, limits); }, WITH_CURVE},
    // Zoltan Reti
    {7789, "0 for 3, 3^(e+1) for 3^e with e > 1, p^(e-1) ((e + 1) p - e) if p = 1 mod 3, "
           "p^(2 floor(e/2)) if p = 2 mod 3",
     AT_PRIME_POWER {
         if (p == 3) return e == 1 ? 0 : power(3, e + 1, limits);
         if (p % 3 == 1) return power(p, e - 1, limits) * (Num(p) * (e + 1) - e);
         return power(p, 2 * (e / 2), limits);
     }},
    // Zoltan Reti
    {7790, "0, 2^5, 2^8 and 2^11 for 2^e with e = 1 to 4, (e - 4) 2^(2e+2) for e >= 5; "
           "((e + 1)(e + 2)/2 p^2 - e (e + 2) p + e (e + 1)/2) p^(2e-2) if p = 1 mod 4; "
           "((e + 1)/2 p^2 + p - (e + 1)/2) p^(2e-2) for odd e and ((e + 2)/2 p^2 - e/2) p^(2e-2) for even e "
           "if p = 3 mod 4",
     AT_PRIME_POWER {
         static const int TWO_EXPONENT[] = {0, 0, 5, 8, 11};
         if (p == 2) {
             if (e <= 4) return e == 1 ? 0 : power(2, TWO_EXPONENT[e], limits);
             return power(2, 2 * e + 2, limits) * (e - 4);
         }
         Num square = Num(p) * p, factor = power(p, 2 * e - 2, limits);
         if (p % 4 == 1) return (square * ((e + 1) * (e + 2) / 2) - Num(p) * (e * (e + 2)) + e * (e + 1) / 2) * factor;
         if (e % 2) return (square * ((e + 1) / 2) + p - (e + 1) / 2) * factor;
         return (square * ((e + 2) / 2) - e / 2) * factor;
     }},
    // Zoltan Reti
    {7792, "8 for 2, 2^(4e-4) (9e^2 - 30e + 64) or 2^(4e-4) (9e^2 - 60e + 155) for 2^e with e >= 2 even or odd; "
           "81 for 3, (2e^2 - 8e + 13) 3^(4e) for 3^e with e >= 2; p^(5e) - c p^(4e-4) times the sum of b(j) p^(e-1-j) "
           "for j = 0 to e - 1, with c = (p - 1)^5 and b(j) = binomial(j + 4, 4) if p = 1 mod 6, "
           "c = (p - 1)(p^2 - 1)^2 and b(j) = binomial(floor(j/2) + 2, 2) if p = 5 mod 6",
     AT_PRIME_POWER {
         if (p == 2) {
             if (e == 1) return 8;
             return power(2, 4 * e - 4, limits) * (e % 2 ? 9 * e * e - 60 * e + 155 : 9 * e * e - 30 * e + 64);
         }
         if (p == 3) return e == 1 ? 81 : power(3, 4 * e, limits) * (2 * e * e - 8 * e + 13);
         bool splits = p % 6 == 1;
         Num c = splits ? power(p - 1, 5, limits) : (Num(p) - 1) * power(Num(p) * p - 1, 2, limits), sum = 0;
         for (int j = 0; j < e; j++) sum = sum * p + (splits ? choose(j + 4, 4) : choose(j / 2 + 2, 2));
         return power(p, 5 * e, limits) - c * power(p, 4 * e - 4, limits) * sum;
     }},
    // from the name
    {7897, "1, 2 and 2^(e-2) + 2 for 2^e with e = 1, 2 and e > 2; 1 + (p - 1) p^(e-1)/2 for odd p",
     AT_PRIME_POWER {
         if (p == 2) return e <= 2 ? e : power(2, e - 2, limits) + 2;
         return (Num(p) - 1) * power(p, e - 1, limits) / 2 + 1;
     }},
    // from the name: what is left after dividing by the largest square
    {7913, "p for odd e, 1 for even e", AT_PRIME_POWER { return e % 2 ? p : 1; }},
    {7947, "p", AT_PRIME_POWER { return p; }},
    {7948, "p^min(e, 2)", AT_PRIME_POWER { return power(p, min(e, 2), limits); }},
    // Michael Somos
    {8442, "0 for 2^e, 1 or 0 for even or odd e if p = 3 mod 4, e + 1 if p = 1 mod 4",
     AT_PRIME_POWER { return p == 2 ? 0 : p % 4 == 3 ? is_even(e) : e + 1; }},
    // Vladeta Jovovic
    {8457, "(8^(e+1) - 15)/7 for 2^e, 1 + p^3 + ... + p^(3e) for odd p",
     AT_PRIME_POWER {
         return p == 2 ? (power(8, e + 1, limits) - 15) / 7 : geometric(power(p, 3, limits), e, limits);
     }},
    {8473, "p + e", AT_PRIME_POWER { return Num(p) + e; }},
    {8836, "(-1)^e", AT_PRIME_POWER { return e % 2 ? -1 : 1; }},
    {8966, "1 for e = 1, 0 for e > 1", AT_PRIME_POWER { return e == 1 ? 1 : 0; }},
    {23900, "1 - p", AT_PRIME_POWER { return 1 - p; }},
    {34444, "2", AT_PRIME_POWER { return 2; }},
    {34448, "p^e + 1", AT_PRIME_POWER { return power(p, e, limits) + 1; }},
    {47994, "p^e - 1", AT_PRIME_POWER { return power(p, e, limits) - 1; }},
    {48250, "p + 1", AT_PRIME_POWER { return Num(p) + 1; }},
    // from the name
    {64989, "1 for 2^e, q^e for odd p, where q is the prime before p",
     AT_PRIME_POWER { return p == 2 ? 1 : power(previous_prime(p), e, limits); }},
    // from the name
    {108951, "(2 * 3 * 5 * ... * p)^e", AT_PRIME_POWER { return power(primorial_up_to(p, limits), e, limits); }},
    // Counted here, from the name: the number of solutions mod p^e, which the comment of count_diagonal explains
    {63454, "the number of solutions of x^3 + y^3 = z^3 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_3, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {96020, "the number of solutions of v^2 + w^2 + x^2 + y^2 = z^2 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FIVE_SQUARES, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {254073, "the number of solutions of x^3 + y^3 + z^3 = 1 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, THREE_CUBES_1, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {276919, "the number of solutions of x^3 + y^3 + z^3 + t^3 = 1 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FOUR_CUBES_1, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {276920, "the number of solutions of x^3 + y^3 + z^3 + t^3 = 0 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FOUR_CUBES_0, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288099, "the number of solutions of x^4 + y^4 = z^4 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_4, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288100, "the number of solutions of x^5 + y^5 = z^5 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_5, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288101, "the number of solutions of x^6 + y^6 = z^6 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_6, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288102, "the number of solutions of x^7 + y^7 = z^7 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_7, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288103, "the number of solutions of x^8 + y^8 = z^8 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_8, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288104, "the number of solutions of x^9 + y^9 = z^9 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_9, limits); }, WITH_DIAGONAL, nullopt, false, true},
    {288105, "the number of solutions of x^10 + y^10 = z^10 mod p^e",
     AT_PRIME_POWER { return count_diagonal(p, e, FERMAT_10, limits); }, WITH_DIAGONAL, nullopt, false, true},
};

vector<NativeSequence> multiplicative_functions() {
    vector<NativeSequence> sequences;
    for (const Row &row : ROWS) {
        auto compute = [&row](const Num &n, Limits &limits) -> Num {
            if (n.is_zero()) return *row.at_zero;
            Num result = multiplicative(row.odd ? n.small() * 2 - 1 : n.small(), row.value, limits);
            limits.check_digits((double)result.digits());
            return result;
        };
        string method = row.odd ? "Factors 2n - 1 with Pollard's rho, then multiplies f(p^e) = "
                                : "Factors n with Pollard's rho, then multiplies a(p^e) = ";
        NativeSequence sequence{row.id, row.at_zero ? 0 : 1, row.largest, compute,
                                method + row.text + " over its prime powers p^e."};
        sequence.from_oeis = !row.counted;
        const vector<Num> first = row.at_zero ? vector<Num>{*row.at_zero} : vector<Num>{};
        const bool slow = row.largest <= WITH_DIAGONAL || row.id == 108951;  // at primes near 100,000
        add_shared_prime_powers(sequence, row.value, row.odd ? 2 : 1, row.odd ? -1 : 0, first, slow);
        sequences.push_back(std::move(sequence));
    }
    return sequences;
}
