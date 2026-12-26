// The family MU, multiplicative functions: a(mn) = a(m) a(n) whenever m and n are coprime, so a(n) is the product of
// the values a(p^e) at the prime powers p^e of n. One method, multiplicative(), and one table: each row is a sequence,
// with what a(p^e) is. multiplicative_formulas.cpp has those from the tables in web/data. See
// docs/families/05-multiplicative.md.

#include <cmath>

#include "native/native.hpp"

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
        sequence.from_oeis = true;
        sequences.push_back(std::move(sequence));
    }
    return sequences;
}
