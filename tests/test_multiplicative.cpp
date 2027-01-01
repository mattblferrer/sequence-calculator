// The multiplicative functions of src/native/multiplicative.cpp against their definitions, computed directly and
// further than the terms in their entries: by counting, by sums over divisors, by expanding the power series that
// define them, or from the factorization by trial division. The comparison with the published terms, b-files
// included, is in tools/check_native.cpp.

#include <cmath>
#include <functional>
#include <numeric>
#include <random>

#include "check.hpp"
#include "native/native.hpp"
#include "num/big_math.hpp"

using i128 = __int128;

static string value(int id, ll n, ll max_digits = 1000000) {
    Limits limits(nullptr, 0, max_digits);
    try {
        return compute_native(*find_native(id), Num(n), limits).to_string();
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
}

static string text(i128 v) {
    if (v < 0) return "-" + text(-v);
    string digits;
    do digits += char('0' + (int)(v % 10)); while ((v /= 10) > 0);
    return string(digits.rbegin(), digits.rend());
}
static string text(ll v) { return std::to_string(v); }
static string text(const BigInt &v) { return v.to_string(); }

// a(n) for n = first, first + 1, ... against the expected values, which start at index first
template <class T>
static void compare(int id, const vector<T> &expected, ll first = 1) {
    for (ll n = first; n < (ll)expected.size(); n++) {
        string at = "A" + std::to_string(id) + "(" + std::to_string(n) + ") = ";  // to say which one failed
        CHECK_EQUAL(at + value(id, n), at + text(expected[n]));
    }
}

template <class T>
static vector<T> table(ll size, const function<T(ll)> &f) {  // f(n) for n = 0 to size - 1, f(0) unused
    vector<T> values(size);
    for (ll n = 1; n < size; n++) values[n] = f(n);
    return values;
}

// --- Helpers that use nothing but trial division ---

static vector<pair<ll, int>> trial_factors(ll n) {
    vector<pair<ll, int>> factors;
    for (ll p = 2; p * p <= n; p++) {
        if (n % p) continue;
        factors.push_back({p, 0});
        for (; n % p == 0; n /= p) factors.back().second++;
    }
    if (n > 1) factors.push_back({n, 1});
    return factors;
}

static bool squarefree(ll n) {
    for (auto [p, e] : trial_factors(n)) if (e > 1) return false;
    return true;
}

static ll mobius(ll n) {
    if (!squarefree(n)) return 0;
    return trial_factors(n).size() % 2 ? -1 : 1;
}

static vector<ll> divisors(ll n) {
    vector<ll> found;
    for (ll d = 1; d <= n; d++) if (n % d == 0) found.push_back(d);
    return found;
}

static ll totient(ll n) {  // by counting
    ll count = 0;
    for (ll k = 1; k <= n; k++) count += gcd(k, n) == 1;
    return count;
}

static ll sigma(ll n) {
    ll sum = 0;
    for (ll d : divisors(n)) sum += d;
    return sum;
}

static ll isqrt_floor(ll n) {
    ll r = (ll)sqrt((double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static ll power(ll base, int exponent) {
    ll result = 1;
    while (exponent--) result *= base;
    return result;
}

static vector<bool> prime_sieve(ll size) {
    vector<bool> prime(size, true);
    prime[0] = prime[1] = false;
    for (ll p = 2; p * p < size; p++)
        if (prime[p]) for (ll m = p * p; m < size; m += p) prime[m] = false;
    return prime;
}

// --- Counting solutions ---

static void test_counting() {
    const ll N = 2000;
    auto solutions = [](ll n, const function<ll(ll)> &f) {  // the number of x mod n with f(x) = 0 mod n
        ll count = 0;
        for (ll x = 0; x < n; x++) count += f(x) % n == 0;
        return count;
    };
    auto square_plus_one = [](ll x) { return x * x + 1; };
    compare(86, table<ll>(N, [&](ll n) { return solutions(n, [](ll x) { return x * x - x + 1; }); }));
    compare(89, table<ll>(N, [&](ll n) { return solutions(n, square_plus_one); }));
    // A000095: a(n) = 2 A000089(n) - A000089(2n), by Ridouane Oudra
    compare(95, table<ll>(N, [&](ll n) {
        return 2 * solutions(n, square_plus_one) - solutions(2 * n, square_plus_one);
    }));
    compare(188, table<ll>(N, [&](ll n) { return solutions(n, [n](ll x) { return x * x % n; }); }));
    compare(189, table<ll>(N, [&](ll n) { return solutions(n, [n](ll x) { return x * x % n * x; }); }));
    compare(190, table<ll>(N, [&](ll n) { return solutions(n, [n](ll x) { return x * x % n * x % n * x; }); }));
    compare(224, table<ll>(N, [](ll n) {  // the number of different squares mod n
        vector<bool> square(n);
        for (ll x = 0; x < n; x++) square[x * x % n] = true;
        return (ll)count(square.begin(), square.end(), true);
    }));
    compare(2472, table<ll>(N, [](ll n) {
        ll count = 0;
        for (ll x = 1; x <= n; x++) count += gcd(x, n) == 1 && gcd(x + 2, n) == 1;
        return count;
    }));
    compare(56, table<ll>(300, [](ll n) {  // the order of SL(2, Z/n): matrices [a b; c d] with ad - bc = 1 mod n
        vector<ll> products(n);  // how many (b, c) have bc = r mod n
        for (ll b = 0; b < n; b++)
            for (ll c = 0; c < n; c++) products[b * c % n]++;
        ll count = 0;
        for (ll a = 0; a < n; a++)
            for (ll d = 0; d < n; d++) count += products[(a * d + n - 1) % n];
        return count;
    }));
}

// --- Sums over divisors ---

static void test_divisor_sums() {
    const ll N = 2000;
    auto sum = [](ll n, const function<ll(ll)> &f) {
        ll total = 0;
        for (ll d : divisors(n)) total += f(d);
        return total;
    };
    auto chi4 = [](ll d) { return d % 2 == 0 ? 0 : d % 4 == 1 ? 1 : -1; };
    compare(593, table<ll>(N, [&](ll n) { return sum(n, [](ll d) { return d % 2 * d; }); }));
    compare(1227, table<ll>(N, [&](ll n) { return sum(n, [](ll d) { return d % 2; }); }));
    compare(1001, table<ll>(N, [&](ll n) { return sum(n, [](ll d) { return d * sigma(d); }); }));
    compare(1615, table<ll>(N, [&](ll n) { return sum(n, [n](ll d) { return mobius(n / d) * mobius(n / d) * d; }); }));
    compare(1616, table<ll>(N, [&](ll n) { return sum(n, [n](ll d) { return totient(gcd(d, n / d)); }); }));
    compare(2129, table<ll>(N, [&](ll n) { return sum(n, [](ll d) { return d % 2 ? d : -d; }); }));
    compare(2131, table<ll>(N, [&](ll n) { return sum(n, [n](ll d) { return (n / d) % 2 * d; }); }));
    compare(2173, table<ll>(N, [&](ll n) { return sum(n, [&](ll d) { return chi4(d) * d * d; }); }));
    auto chi3 = [](ll d) { return d % 3 == 1 ? 1 : d % 3 == 2 ? -1 : 0; };
    compare(2324, table<ll>(N, [&](ll n) { return sum(n, chi3); }));
    compare(8457, table<ll>(N, [&](ll n) { return sum(n, [n](ll d) { return ((n - d) % 2 ? -1 : 1) * d * d * d; }); }));
    compare(2618, table<ll>(N, [](ll n) { return n * totient(n); }));
}

// --- Dirichlet transforms, on values from 1 to size - 1 ---

static vector<BigInt> transform(const vector<BigInt> &v, bool inverse) {  // sum over d | n of mu(n/d) v(d), or of v(d)
    vector<BigInt> result(v.size());
    for (ll d = 1; d < (ll)v.size(); d++)
        for (ll n = d; n < (ll)v.size(); n += d) {
            ll weight = inverse ? 1 : mobius(n / d);
            if (weight == 1) result[n] += v[d];
            if (weight == -1) result[n] = result[n] - v[d];
        }
    return result;
}
static vector<BigInt> mobius_transform(const vector<BigInt> &v, int times = 1) {
    vector<BigInt> result = v;
    while (times--) result = transform(result, false);
    return result;
}
static vector<BigInt> inverse_transform(const vector<BigInt> &v, int times = 1) {
    vector<BigInt> result = v;
    while (times--) result = transform(result, true);
    return result;
}

// the completely multiplicative function with f(p) = at_prime(p), from the smallest prime factor by trial division
static vector<BigInt> completely_multiplicative(ll size, const function<BigInt(ll)> &at_prime) {
    vector<BigInt> f(size);
    if (size > 1) f[1] = 1;
    for (ll n = 2; n < size; n++) {
        ll p = trial_factors(n)[0].first;
        f[n] = at_prime(p) * f[n / p];
    }
    return f;
}

static vector<BigInt> at_odd(const vector<BigInt> &v) {  // w(n) = v(2n - 1)
    vector<BigInt> w((v.size() + 1) / 2);
    for (size_t n = 1; n < w.size(); n++) w[n] = v[2 * n - 1];
    return w;
}

static void test_transforms() {
    const ll N = 4000;  // and 2000 for the ones at 2n - 1
    vector<bool> prime = prime_sieve(2 * N);
    vector<ll> index(2 * N);  // pi(p) for primes p
    for (ll p = 2, count = 0; p < 2 * N; p++) index[p] = count += prime[p];
    auto next_prime = [&](ll p) {
        ll q = p + 1;
        while (!prime[q]) q++;
        return q;
    };
    vector<BigInt> partitions(N);  // by adding one part size at a time
    partitions[0] = 1;
    for (ll part = 1; part < N; part++)
        for (ll n = part; n < N; n++) partitions[n] += partitions[n - part];
    vector<BigInt> fibonacci{0, 1};
    while ((ll)fibonacci.size() < N) fibonacci.push_back(fibonacci.back() + fibonacci[fibonacci.size() - 2]);

    vector<function<BigInt(ll)>> at_prime{
        [](ll p) { return BigInt(p - 1); },                       // A003958
        [](ll p) { return BigInt(p + 1); },                       // A003959
        [](ll p) { return BigInt((p + 1) / 2); },                 // A003960
        [&](ll p) { return BigInt(next_prime(p)); },              // A003961
        [&](ll p) { return BigInt((next_prime(p) + 1) / 2); },    // A003962
        [&](ll p) { return BigInt(index[p]); },                   // A003963
        [&](ll p) { return partitions[index[p] + 1]; },           // A003964
        [&](ll p) { return fibonacci[index[p] + 2]; },            // A003965
    };
    vector<BigInt> ones(N, BigInt(1)), naturals(N), squares(N), delta(N), phi(N);
    for (ll n = 1; n < N; n++) naturals[n] = n, squares[n] = n * n, phi[n] = totient(n);
    delta[1] = 1;
    for (int i = 0; i < 8; i++) {
        vector<BigInt> f = completely_multiplicative(N, at_prime[i]);
        compare(3958 + i, f);
        // the Moebius transform of A003958 + k is A003966 + 2k, the inverse Moebius transform A003967 + 2k. For A003960
        // and A003963, the Moebius transform is 0 at even n, and the entry leaves those terms out.
        vector<BigInt> mobius_f = mobius_transform(f);
        compare(3966 + 2 * i, i == 2 || i == 5 ? at_odd(mobius_f) : mobius_f);
        compare(3967 + 2 * i, inverse_transform(f));
    }
    auto first_2000 = [](const vector<BigInt> &v) { return vector<BigInt>(v.begin(), v.begin() + 2000); };  // the rest
    vector<BigInt> small = first_2000(ones), naturals_small = first_2000(naturals), delta_small = first_2000(delta);
    vector<BigInt> squares_small = first_2000(squares), phi_small = first_2000(phi);
    compare(7425, inverse_transform(small, 2));            // d_3, the number of n = r s t: 1 * 1 * 1
    compare(7426, inverse_transform(small, 3));            // d_4
    compare(7427, mobius_transform(delta_small, 2));
    compare(7428, mobius_transform(delta_small, 3));
    compare(7429, inverse_transform(naturals_small, 2));
    compare(7430, inverse_transform(naturals_small, 3));
    compare(7431, mobius_transform(phi_small));            // the sum of phi(d) mu(n/d)
    CHECK_EQUAL(value(7431, 0), "0");
    compare(7432, mobius_transform(naturals_small, 3));
    compare(7433, inverse_transform(squares_small, 2));
    compare(7434, mobius_transform(squares_small));        // Jordan's J_2
}

// --- From the factorization, by trial division ---

static ll radical(ll n) {  // the largest squarefree divisor, by trying them all
    for (ll d = n; d >= 1; d--)
        if (n % d == 0 && squarefree(d)) return d;
    return 1;
}

static ll largest_cubefree_divisor(ll n) {
    for (ll d = n; d >= 1; d--) {
        if (n % d) continue;
        bool cubefree = true;
        for (auto [p, e] : trial_factors(d)) cubefree = cubefree && e < 3;
        if (cubefree) return d;
    }
    return 1;
}

static ll prime_power_factorizations(ll n, ll least) {  // into prime powers >= least, in increasing order
    if (n == 1) return 1;
    ll count = 0;
    for (ll q : divisors(n))
        if (q >= least && q > 1 && trial_factors(q).size() == 1) count += prime_power_factorizations(n / q, q);
    return count;
}

static void test_factorizations() {
    const ll N = 3000;
    auto product = [](ll n, const function<ll(ll, int)> &f) {
        ll result = 1;
        for (auto [p, e] : trial_factors(n)) result *= f(p, e);
        return result;
    };
    auto valuation = [](ll n, ll p) {
        int e = 0;
        for (; n % p == 0; n /= p) e++;
        return e;
    };
    compare(26, table<ll>(N, [&](ll n) { return product(n, [](ll p, int e) { return p * e; }); }));
    compare(82, table<ll>(N, [&](ll n) {  // n^2 times the product of (1 + 1/p)
        return n * n / radical(n) * product(n, [](ll p, int) { return p + 1; });
    }));
    compare(91, table<ll>(N, [&](ll n) {  // its name
        return product(n, [](ll p, int e) { return p == 2 ? 2 : p == 3 ? (e == 1 ? 2 : 0) : p % 3 == 1 ? 2 : 0; });
    }));
    compare(113, table<ll>(N, [&](ll n) {  // psi(n) / (2^i' 3^j'), from the first formula in the entry
        ll psi = n / radical(n) * product(n, [](ll p, int) { return p + 1; });
        int i = valuation(n, 2), j = valuation(n, 3);
        return psi / power(2, i < 6 ? i / 2 : 3) / power(3, j >= 2 ? 1 : 0);
    }));
    compare(265, table<ll>(N, [](ll n) {
        while (n % 2 == 0) n /= 2;
        return n;
    }));
    compare(1511, table<ll>(N, [&](ll n) { return (ll)valuation(2 * n, 2); }));
    compare(3484, table<ll>(N, [&](ll n) {  // n = 2^(4b + c) d with odd d: 8b + 2^c
        int m = valuation(n, 2);
        return 8 * (m / 4) + power(2, m % 4);
    }));
    compare(3557, table<ll>(N, [](ll n) { return n / radical(n); }));
    compare(5361, table<ll>(N, [&](ll n) { return product(n, [](ll, int e) { return (ll)e; }); }));
    compare(6519, table<ll>(N, [](ll n) { return n & -n; }));
    compare(7897, table<ll>(N, [&](ll n) {  // its name
        return product(n, [](ll p, int e) {
            if (p == 2) return e == 1 ? 1 : e == 2 ? 2 : power(2, e - 2) + 2;
            return 1 + (p - 1) * power(p, e - 1) / 2;
        });
    }));
    compare(7947, table<ll>(N, radical));
    compare(7948, table<ll>(N, largest_cubefree_divisor));
    compare(8473, table<ll>(N, [&](ll n) { return product(n, [](ll p, int e) { return p + e; }); }));
    compare(688, table<ll>(N, [](ll n) { return prime_power_factorizations(n, 1); }));
}

// --- Power series ---

// The coefficients of q^shift times the product over k of prod_{m >= 1} (1 - q^(km))^r, for {k, r} in factors, below
// q^size. With shift = sum k r / 24, this is the eta quotient prod eta(q^k)^r. It is computed modulo 2^128 because it
// only adds and subtracts: the results are exact if they are below 2^127, however large the partial products get.
static vector<i128> eta_quotient(const vector<pair<int, int>> &factors, int shift, ll size) {
    using u128 = unsigned __int128;
    vector<u128> a(size);
    a[shift] = 1;
    for (auto [k, r] : factors)
        for (ll step = k; step < size; step += k)
            for (int i = 0; i < abs(r); i++) {
                if (r > 0)  // times 1 - q^step
                    for (ll j = size - 1; j >= step; j--) a[j] -= a[j - step];
                else  // divided by 1 - q^step
                    for (ll j = step; j < size; j++) a[j] += a[j - step];
            }
    return vector<i128>(a.begin(), a.end());
}

// the number of integer pairs (x, y) with x^2 + c y^2 = n, for each n below size
static vector<ll> representations(ll c, ll size) {
    vector<ll> count(size);
    for (ll x = -isqrt_floor(size); x * x < size; x++)
        for (ll y = 0; x * x + c * y * y < size; y++) count[x * x + c * y * y] += y == 0 ? 1 : 2;
    return count;
}

static void test_series() {
    // A000377: eta(q^2) eta(q^3) eta(q^8) eta(q^12) / (eta(q) eta(q^24)), from its Formula section
    compare(377, eta_quotient({{2, 1}, {3, 1}, {8, 1}, {12, 1}, {1, -1}, {24, -1}}, 0, 3000), 0);
    compare(2408, eta_quotient({{1, 8}, {4, 8}, {2, -8}}, 1, 1500), 0);  // (eta(q) eta(q^4) / eta(q^2))^8
    compare(2656, eta_quotient({{1, 3}, {7, 3}}, 1, 2000));              // its name
    compare(6571, eta_quotient({{1, 2}, {11, 2}}, 1, 2000));             // its name
    compare(7331, eta_quotient({{2, 16}, {1, -8}}, 1, 1500), 0);         // eta(q^2)^16 / eta(q)^8
    compare(8442, eta_quotient({{8, 4}, {4, -2}}, 1, 3000));             // eta(q^8)^4 / eta(q^4)^2

    vector<ll> sums_of_squares = representations(1, 3000), with_twice = representations(2, 3000);
    // A002654: a quarter of the number of ways to write n as x^2 + y^2, by its comments
    compare(2654, table<ll>(3000, [&](ll n) { return sums_of_squares[n] / 4; }));
    // A002325: (theta_3(q) theta_3(q^2) - 1) / 2, from its Formula section
    compare(2325, table<ll>(3000, [&](ll n) { return with_twice[n] / 2; }));
    // A002607: the sum of (j + ik)^8 over j^2 + k^2 = n, divided by 4, from its Formula section
    vector<ll> chi8(3000);
    for (ll j = -60; j <= 60; j++)
        for (ll k = -60; k <= 60; k++) {
            ll n = j * j + k * k, j2 = j * j, k2 = k * k;
            if (n < 3000) chi8[n] += j2 * j2 * j2 * j2 - 28 * j2 * j2 * j2 * k2 + 70 * j2 * j2 * k2 * k2 -
                                     28 * j2 * k2 * k2 * k2 + k2 * k2 * k2 * k2;  // the real part
        }
    compare(2607, table<ll>(3000, [&](ll n) { return chi8[n] / 4; }));
    // A004530: (theta_2(q^4) + theta_3(q^4) + theta_4(q^4)) / 2 is 1 + the sum of q^((2k+1)^2) + 2 q^((4k)^2), k >= 0
    vector<ll> theta(5000);
    theta[0] = 1;
    for (ll k = 0; (2 * k + 1) * (2 * k + 1) < 5000; k++) theta[(2 * k + 1) * (2 * k + 1)] += 1;
    for (ll k = 1; 16 * k * k < 5000; k++) theta[16 * k * k] += 2;
    compare(4530, theta, 0);
}

// --- The elliptic curves ---

// A007653 = (A045866 - A045867) / 2, the theta series of two quaternary forms, as in the PARI program of its entry:
// half the number of v with v^T G v = 2n for the first Gram matrix G, minus that for the second.
static vector<ll> quaternary_representations(const ll G[4][4], ll size) {
    // |v_i| <= sqrt(B (G^-1)_ii) where v^T G v <= B. The inverse by Gauss-Jordan elimination.
    double m[4][8];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 8; j++) m[i][j] = j < 4 ? G[i][j] : (j - 4 == i);
    for (int i = 0; i < 4; i++) {
        for (int j = 7; j >= i; j--) m[i][j] /= m[i][i];
        for (int r = 0; r < 4; r++)
            if (r != i)
                for (int j = 7; j >= i; j--) m[r][j] -= m[r][i] * m[i][j];
    }
    ll bound[4];
    for (int i = 0; i < 4; i++) bound[i] = (ll)sqrt(2.0 * size * m[i][4 + i]) + 1;
    vector<ll> count(size);
    ll v[4];
    for (v[0] = -bound[0]; v[0] <= bound[0]; v[0]++)
        for (v[1] = -bound[1]; v[1] <= bound[1]; v[1]++)
            for (v[2] = -bound[2]; v[2] <= bound[2]; v[2]++)
                for (v[3] = -bound[3]; v[3] <= bound[3]; v[3]++) {
                    ll norm = 0;
                    for (int i = 0; i < 4; i++)
                        for (int j = 0; j < 4; j++) norm += v[i] * G[i][j] * v[j];
                    if (norm % 2 == 0 && norm / 2 < size) count[norm / 2]++;
                }
    return count;
}

static void test_curves() {
    const ll first[4][4] = {{2, 1, 0, 1}, {1, 8, 1, -3}, {0, 1, 10, 2}, {1, -3, 2, 12}};
    const ll second[4][4] = {{4, 1, 2, 1}, {1, 4, 1, 0}, {2, 1, 6, -2}, {1, 0, -2, 20}};
    vector<ll> a = quaternary_representations(first, 1000), b = quaternary_representations(second, 1000);
    compare(7653, table<ll>(1000, [&](ll n) { return (a[n] - b[n]) / 2; }));

    // a(p) = p - the number of (x, y) mod p on the curve, by trying every pair
    vector<bool> prime = prime_sieve(400);
    for (ll p = 2; p < 400; p++) {
        if (!prime[p]) continue;
        ll on_11a3 = 0, on_37a1 = 0;
        for (ll x = 0; x < p; x++)
            for (ll y = 0; y < p; y++) {
                on_11a3 += ((y * y + y - x * x * x + x * x) % p + p) % p == 0;
                on_37a1 += ((y * y + y - x * x * x + x) % p + p) % p == 0;
            }
        CHECK_EQUAL(value(6571, p), text(p - on_11a3));
        CHECK_EQUAL(value(7653, p), text(p - on_37a1));
    }
    // a large prime, counting y^2 + y = f(x) with a table of the values of y^2 + y, instead of Legendre symbols
    ll p = 999983;
    vector<ll> hits(p);
    for (ll y = 0; y < p; y++) hits[(y * y + y) % p]++;
    ll on_11a3 = 0, on_37a1 = 0;
    for (ll x = 0; x < p; x++) {
        ll cube = x * x % p * x % p;
        on_11a3 += hits[(cube - x * x % p + p) % p];
        on_37a1 += hits[(cube - x + p) % p];
    }
    CHECK_EQUAL(value(6571, p), text(p - on_11a3));
    CHECK_EQUAL(value(7653, p), text(p - on_37a1));
    CHECK_EQUAL(value(6571, 11), "1");
    CHECK_EQUAL(value(6571, power(11, 6)), "1");
    CHECK_EQUAL(value(7653, 10000001), "too large");  // the largest n
}

// --- Gauss sums of circulant determinants: A007789, A007790 and A007792 ---

static i128 determinant(vector<vector<i128>> m) {  // exact, by Bareiss's fraction-free elimination
    int k = (int)m.size();
    i128 sign = 1, before = 1;
    for (int i = 0; i < k - 1; i++) {
        if (m[i][i] == 0) {
            int j = i + 1;
            while (j < k && m[j][i] == 0) j++;
            if (j == k) return 0;
            swap(m[i], m[j]);
            sign = -sign;
        }
        for (int j = i + 1; j < k; j++)
            for (int l = i + 1; l < k; l++) m[j][l] = (m[j][l] * m[i][i] - m[j][i] * m[i][l]) / before;
        before = m[i][i];
    }
    return sign * m[k - 1][k - 1];
}

static i128 circulant_determinant(const vector<ll> &x) {  // entry (i, j) is x[(j - i) mod k]
    int k = (int)x.size();
    vector<vector<i128>> m(k, vector<i128>(k));
    for (int i = 0; i < k; i++)
        for (int j = 0; j < k; j++) m[i][j] = x[((j - i) % k + k) % k];
    return determinant(m);
}

static ll mod(i128 a, ll n) { return (ll)((a % n + n) % n); }

// the 3 X 3 determinant
static ll cubic(ll a, ll b, ll c) { return a * a * a + b * b * b + c * c * c - 3 * a * b * c; }

// h[r] = the number of x in (Z/n)^k with det(circ(x)) = r mod n, by trying every x
static vector<ll> histogram_by_trying(int k, ll n) {
    vector<ll> h(n), x(k);
    for (ll index = 0, total = power(n, k); index < total; index++) {
        for (ll rest = index, i = 0; i < k; i++, rest /= n) x[i] = rest % n;
        h[mod(circulant_determinant(x), n)]++;
    }
    return h;
}

// For each parity class of (a, b, c), the histogram of the 3 X 3 determinant mod n. Only one class for odd n.
static vector<vector<ll>> cubic_histograms(ll n) {
    vector<vector<ll>> h(n % 2 ? 1 : 8, vector<ll>(n));
    for (ll a = 0; a < n; a++)
        for (ll b = 0; b < n; b++)
            for (ll c = 0; c < n; c++) h[n % 2 ? 0 : a % 2 + 2 * (b % 2) + 4 * (c % 2)][mod(cubic(a, b, c), n)]++;
    return h;
}

static void add_products(vector<ll> &h, const vector<ll> &f, const vector<ll> &g, ll weight) {  // h[rs] += f[r] g[s]
    ll n = (ll)h.size();
    for (ll r = 0; r < n; r++)
        if (f[r])
            for (ll s = 0; s < n; s++) h[r * s % n] += weight * f[r] * g[s];
}

// The 6 X 6 determinant is cubic(A, B, C) cubic(A', B', C') with A = x0 + x3, A' = x0 - x3, B = x1 + x4, B' = x4 - x1,
// C = x2 + x5 and C' = x2 - x5, as its entry says and as test_gauss_sums checks. For odd n, x -> (A, B, C, A', B', C')
// is one to one. For even n, it hits each tuple with A = A', B = B' and C = C' mod 2 eight times, and no other.
static vector<ll> histogram_6(ll n) {
    vector<vector<ll>> h = cubic_histograms(n);
    vector<ll> result(n);
    for (const vector<ll> &part : h) add_products(result, part, part, n % 2 ? 1 : 8);
    return result;
}

// The 4 X 4 determinant is (P^2 - Q^2)(R^2 + S^2) with P = x0 + x2, R = x0 - x2, Q = x1 + x3 and S = x1 - x3: the
// product of f(1), f(-1) and |f(i)|^2 for f(z) = x0 + x1 z + x2 z^2 + x3 z^3. For even n, P = R and Q = S mod 2.
static vector<ll> histogram_4(ll n) {
    int classes = n % 2 ? 1 : 4;
    vector<vector<ll>> difference(classes, vector<ll>(n)), sum(classes, vector<ll>(n));
    for (ll u = 0; u < n; u++)
        for (ll v = 0; v < n; v++) {
            int c = n % 2 ? 0 : (int)(u % 2 + 2 * (v % 2));
            difference[c][mod(u * u - v * v, n)]++;
            sum[c][mod(u * u + v * v, n)]++;
        }
    vector<ll> result(n);
    for (int c = 0; c < classes; c++) add_products(result, difference[c], sum[c], n % 2 ? 1 : 4);
    return result;
}

// (1/n) times the sum of h[r] e^(2 pi i r / n), which the entries say is a whole number
static string gauss_sum(const vector<ll> &h) {
    ll n = (ll)h.size();
    long double re = 0, im = 0;
    for (ll r = 0; r < n; r++) {
        long double angle = 2 * acosl(-1) * r / n;
        re += h[r] * cosl(angle);
        im += h[r] * sinl(angle);
    }
    re /= n;
    im /= n;
    ll rounded = llroundl(re);
    CHECK(fabsl(re - rounded) < 1e-3 && fabsl(im) < 1e-3);
    return std::to_string(rounded);
}

static void test_gauss_sums() {
    // the factorizations of the determinants, against the exact determinant
    mt19937_64 random(7);
    for (int i = 0; i < 300; i++) {
        vector<ll> x(6);
        for (ll &v : x) v = (ll)(random() % 41) - 20;
        ll A = x[0] + x[3], B = x[1] + x[4], C = x[2] + x[5], A2 = x[0] - x[3], B2 = x[4] - x[1], C2 = x[2] - x[5];
        CHECK(circulant_determinant(x) == (i128)cubic(A, B, C) * cubic(A2, B2, C2));
        x.resize(4);
        ll P = x[0] + x[2], R = x[0] - x[2], Q = x[1] + x[3], S = x[1] - x[3];
        CHECK(circulant_determinant(x) == (i128)(P * P - Q * Q) * (R * R + S * S));
        x.resize(3);
        CHECK(circulant_determinant(x) == cubic(x[0], x[1], x[2]));
    }
    // the histograms from them, against trying every x
    for (ll n = 1; n <= 6; n++) CHECK(histogram_6(n) == histogram_by_trying(6, n));
    for (ll n = 1; n <= 10; n++) CHECK(histogram_4(n) == histogram_by_trying(4, n));

    for (ll n = 1; n <= 100; n++) {
        vector<ll> h(n);
        for (const vector<ll> &part : cubic_histograms(n))
            for (ll r = 0; r < n; r++) h[r] += part[r];
        CHECK_EQUAL(value(7789, n), gauss_sum(h));
    }
    for (ll n = 1; n <= 300; n++) CHECK_EQUAL(value(7790, n), gauss_sum(histogram_4(n)));
    for (ll n : {512, 625, 729, 343}) CHECK_EQUAL(value(7790, n), gauss_sum(histogram_4(n)));
    for (ll n = 1; n <= 80; n++) CHECK_EQUAL(value(7792, n), gauss_sum(histogram_6(n)));
    for (ll n : {128, 243, 125, 169, 256}) CHECK_EQUAL(value(7792, n), gauss_sum(histogram_6(n)));
}

// --- The method itself, and large n ---

static void test_method() {
    Limits limits;
    auto plus = [](ll p, int e, Limits &) -> Num { return Num(p) + e; };
    CHECK_EQUAL(multiplicative(1, plus, limits).to_string(), "1");
    CHECK_EQUAL(multiplicative(360, plus, limits).to_string(), "150");  // 2^3 3^2 5: 5 * 5 * 6
    for (int id : {377, 2408, 4530, 7331, 7431}) CHECK_EQUAL(find_native(id)->offset, 0);
    for (int id : {26, 3970, 3976, 8473}) CHECK_EQUAL(find_native(id)->offset, 1);
    CHECK_EQUAL(value(4530, 0), "1");
    CHECK_EQUAL(value(2408, 0), "0");

    ll huge = 9223372036854775807;  // 7^2 73 127 337 92737 649657
    CHECK_EQUAL(value(7947, huge), "1317624576693539401");  // huge / 7
    CHECK_EQUAL(value(3557, huge), "7");
    CHECK_EQUAL(value(5361, huge), "2");
    CHECK_EQUAL(value(8473, huge), "1735974795920541696");  // 9 74 128 338 92738 649658
    CHECK_EQUAL(value(2618, huge), (BigInt(huge) * BigInt("7713001620195508224")).to_string());  // n phi(n)
    // Jordan's J_2 and Dedekind's psi: n^2 and n times the product of 1 - 1/p^2 and 1 + 1/p
    BigInt j2 = BigInt(huge) * BigInt(huge), psi = huge;
    for (ll p : {7, 73, 127, 337, 92737, 649657}) {
        j2 = j2 / (BigInt(p) * p) * (BigInt(p) * p - 1);
        psi = psi / p * (p + 1);
    }
    CHECK_EQUAL(value(7434, huge), j2.to_string());
    CHECK_EQUAL(value(1615, huge), psi.to_string());

    ll two = 1LL << 62;
    CHECK_EQUAL(value(1511, two), "63");
    CHECK_EQUAL(value(6519, two), std::to_string(two));
    CHECK_EQUAL(value(265, 3 * (two / 2)), "3");
    CHECK_EQUAL(value(3959, two), big_pow(3, 62, limits).to_string());
    CHECK_EQUAL(value(3484, two), "124");  // 2^62 = 2^(4 * 15 + 2): 8 * 15 + 4
    CHECK_EQUAL(value(224, 1000000007), "500000004");
    CHECK_EQUAL(value(3961, 1000000007), "1000000009");
    CHECK_EQUAL(value(3963, 1000000007), "50847535");  // 10^9 + 7 is the first prime after 10^9, pi(10^9) = 50847534
    CHECK_EQUAL(value(3965, 1000000007), "too large");  // Fibonacci(50847537) has over 10 million digits
    CHECK_EQUAL(value(3964, 2000001), "too large");  // the largest n
    CHECK_EQUAL(*find_native(3964)->largest, 2000000);

    // the primes above 10^9 found by Cornacchia's algorithm, against a search: 1000000009 = x^2 + y^2 = u^2 + 7v^2
    ll p = 1000000009;
    for (ll x = 1; x * x < p; x++) {
        ll y = isqrt_floor(p - x * x);
        if (y * y == p - x * x) {  // 2 Re((x + iy)^8)
            BigInt re = x, im = y;
            for (int i = 0; i < 3; i++) {
                BigInt next = re * re - im * im;
                im = re * im * 2;
                re = next;
            }
            CHECK_EQUAL(value(2607, p), (re * 2).to_string());
            break;
        }
    }
    for (ll v = 1; 7 * v * v < p; v++) {
        ll u = isqrt_floor(p - 7 * v * v);
        if (u * u == p - 7 * v * v) {
            CHECK_EQUAL(value(2656, p), std::to_string(2 * (u * u - 7 * v * v)));
            break;
        }
    }
}

// --- Diagonal equations ---

// The number of solutions mod n of s_1 x_1^k + ... + s_v x_v^k = t, by listing how often each k-th power comes up
static i128 diagonal_solutions(ll n, int k, const vector<int> &signs, ll t) {
    vector<ll> often(n);
    for (ll x = 0; x < n; x++) {
        ll power = 1 % n;
        for (int i = 0; i < k; i++) power = power * x % n;
        often[power]++;
    }
    vector<ll> powers;
    for (ll v = 0; v < n; v++)
        if (often[v]) powers.push_back(v);
    vector<i128> ways(n);
    ways[0] = 1;
    for (int sign : signs) {
        vector<i128> next(n);
        for (ll u = 0; u < n; u++)
            if (ways[u])
                for (ll v : powers) next[((u + sign * v) % n + n) % n] += ways[u] * often[v];
        ways = next;
    }
    return ways[t % n];
}

static void test_diagonal_equations() {
    struct Equation {
        int id, k;
        vector<int> signs;
        ll t;
        vector<ll> further;  // beyond the b-files, which end at n = 1000 or 10000
    };
    const vector<Equation> equations = {
        {63454, 3, {1, 1, -1}, 0, {10009, 3 * 3 * 7 * 163}},
        {96020, 2, {1, 1, 1, 1, -1}, 0, {4096, 3 * 3 * 3 * 3 * 5}},
        {254073, 3, {1, 1, 1}, 1, {10009, 3 * 3 * 7 * 163}},
        {276919, 3, {1, 1, 1, 1}, 1, {10009}},
        {276920, 3, {1, 1, 1, 1}, 0, {10009}},
        {288099, 4, {1, 1, -1}, 0, {2048, 1153}},
        {288100, 5, {1, 1, -1}, 0, {3125, 1201}},
        {288101, 6, {1, 1, -1}, 0, {2187, 1201}},
        {288102, 7, {1, 1, -1}, 0, {2401, 1303}},
        {288103, 8, {1, 1, -1}, 0, {4096, 1201}},
        {288104, 9, {1, 1, -1}, 0, {19683, 10009}},
        {288105, 10, {1, 1, -1}, 0, {15625, 10061}},
    };
    for (const Equation &equation : equations) {
        vector<ll> sizes = equation.further;
        for (ll n = 1; n <= (equation.signs.size() > 3 ? 150 : 300); n++) sizes.push_back(n);
        for (ll n : sizes) {
            string at = "A" + std::to_string(equation.id) + "(" + std::to_string(n) + ") = ";
            CHECK_EQUAL(at + value(equation.id, n), at + text(diagonal_solutions(n, equation.k, equation.signs, equation.t)));
        }
    }
}

// The list of all terms, and terms that remember what they share, against each term alone
static void test_lists() {
    vector<NativeSequence> sequences = multiplicative_functions();
    for (const auto &others : {divisor_functions(), divisor_power_sums()}) sequences.insert(sequences.end(), others.begin(), others.end());
    sequences.push_back(*find_native(594));
    Limits limits;
    for (const NativeSequence &sequence : sequences) {
        const ll last = sequence.list ? 3000 : 200;
        const vector<Num> listed = sequence.list ? sequence.list(last, limits) : vector<Num>{};
        const ComputeOne several = compute_several(sequence);
        ll wrong = 0;
        if (sequence.list) CHECK_EQUAL((ll)listed.size(), last - sequence.offset + 1);
        for (ll n = sequence.offset; n <= last; n++) {
            const Num alone = compute_native(sequence, n, limits);
            wrong += several(n, limits) != alone || (sequence.list && listed.at((size_t)(n - sequence.offset)) != alone);
        }
        CHECK_EQUAL("A" + std::to_string(sequence.id) + ": " + std::to_string(wrong) + " wrong",
                    "A" + std::to_string(sequence.id) + ": 0 wrong");
    }
    for (int id : {5, 10, 203, 8683, 1221, 1222, 2322, 1157, 7947}) CHECK((bool)find_native(id)->list);
    for (int id : {594, 6571, 63454, 3964, 108951}) CHECK(!find_native(id)->list);  // slow at primes
}

int main() {
    test_method();
    test_lists();
    test_counting();
    test_divisor_sums();
    test_transforms();
    test_factorizations();
    test_series();
    test_curves();
    test_gauss_sums();
    test_diagonal_equations();
    return test_result();
}
