// The sequences of FF-1, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_factor_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <bit>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

// ---- slow but plain whole numbers ----

static BigInt fact(ll n) {
    BigInt result = 1;
    for (ll k = 2; k <= n; k++) result *= k;
    return result;
}

static BigInt power_of(ll base, ll exponent) {
    BigInt result = 1;
    for (ll i = 0; i < exponent; i++) result *= base;
    return result;
}

static ll phi(ll n) {
    ll count = 0;
    for (ll k = 1; k <= n; k++) count += gcd(k, n) == 1;
    return count;
}

static ll sigma(ll n) { return divisor_total(n, [](ll d) { return d; }); }

static BigInt lcm_up_to(ll n) {
    BigInt result = 1;
    for (ll k = 2; k <= n; k++) result = result / big_gcd(result, k, no_limits) * k;
    return result;
}

static BigInt catalan_number(ll n) {
    BigInt c = 1;  // C(k + 1) = C(k) 2 (2k + 1) / (k + 2)
    for (ll k = 0; k < n; k++) c = c * (2 * (2 * k + 1)) / (k + 2);
    return c;
}

static ll mu(ll n) {
    vector<ll> factors = prime_factors_of(n);
    for (size_t i = 1; i < factors.size(); i++)
        if (factors[i] == factors[i - 1]) return 0;
    return factors.size() % 2 ? -1 : 1;
}

// ---- tests ----

static void test_factorials_and_products() {
    const ll LAST = 60;
    check_function(165, LAST, [](ll n) -> Num { return power_of(2, n) * fact(n); });
    check_function(407, LAST, [](ll n) -> Num { return fact(2 * n + 1) / fact(n); });
    check_function(442, LAST, [](ll n) -> Num { return fact(n) * fact(n) * fact(n); });
    check_function(909, LAST, [](ll n) -> Num { return fact(2 * n) * fact(2 * n + 1) / (fact(n) * fact(n)); });
    check_function(1044, LAST, [](ll n) -> Num { return fact(n) * fact(n); });
    check_function(1715, LAST, [](ll n) -> Num { return fact(n) / 6; });
    check_function(1720, LAST, [](ll n) -> Num { return fact(n) / 24; });
    check_function(1725, LAST, [](ll n) -> Num { return fact(n) / 120; });
    check_function(1730, LAST, [](ll n) -> Num { return fact(n) / 720; });
    check_function(2301, LAST, [](ll n) -> Num { return fact(n) / 3; });
    check_function(1818, LAST, [](ll n) -> Num {  // (1 * 3 * 5 * ... * (2n - 1))^2
        BigInt odd = 1;
        for (ll k = 1; k < 2 * n; k += 2) odd *= k;
        return odd * odd;
    });
    check_function(1900, LAST, [](ll n) -> Num { return power_of(2, n) * fact(n / 2) * fact((n + 1) / 2); });
    check_function(2416, LAST, [](ll n) -> Num { return power_of(2, n * n); });
    check_function(2454, LAST, [](ll n) -> Num { return power_of(4, n) * fact(n) * fact(n); });
    check_function(2671, LAST, [](ll n) -> Num { return power_of(4, n) * fact(2 * n + 1); });
    check_function(2109, LAST, [](ll n) -> Num {
        BigInt product = 1;
        for (ll k = 1; k <= n; k++) product *= power_of(k, k);
        return product;
    });
    check_function(1088, LAST, [](ll n) -> Num {
        BigInt product = 1;
        for (ll k = 1; k <= n; k++) product *= phi(k);
        return product;
    });
    check_function(3046, LAST, [](ll n) -> Num {
        BigInt product = 1;
        for (ll k = 0; k <= n; k++) product *= catalan_number(k);
        return product;
    });
    check_function(3266, LAST, [](ll n) -> Num {
        BigInt product = 1, f = 1, g = 1;  // F(k) and F(k + 1)
        for (ll k = 1; k <= n; k++, swap(f, g), g += f) product *= f;
        return product;
    });
    check_function(1041, LAST, [](ll n) -> Num {
        BigInt product = 12;
        for (ll p = 2, found = 0; found < n; p++)
            if (prime(p)) product *= p, found++;
        return product;
    });
    check_function(2397, LAST, [](ll n) -> Num { return fact(n) * lcm_up_to(n + 1); });
}

// a(n) = the sum of k^e sigma(k) sigma(n - k) for k = 1 to n - 1; the rows use a closed form instead
static void check_convolution(int id, int e) {
    check_function(id, 300, [e](ll n) -> Num {
        Num sum = 0;
        for (ll k = 1; k < n; k++) sum = sum + Num(power_of(k, e)) * sigma(k) * sigma(n - k);
        return sum;
    });
}

static void test_divisors_and_totients() {
    check_convolution(441, 1);
    check_convolution(477, 2);
    check_convolution(499, 3);
    check_function(1226, 120, [](ll n) -> Num { return (power_of(2, phi(2 * n - 1)) - BigInt(1)) / (2 * n - 1); });
    check_function(2175, 300, [](ll n) -> Num {  // divisors 4k + 1 minus divisors 4k + 3 of 12n + 1
        return divisor_total(12 * n + 1, [](ll d) { return d % 4 == 1 ? 1 : -1; });
    });
    check_function(2246, 300, [](ll n) -> Num { return n == 1 ? 3 : 4 * phi(n); });
    check_function(2616, 300, [](ll n) -> Num {  // half the smallest m with k^m = 1 mod n for all k coprime to n
        for (ll m = 1;; m++) {
            bool all = true;
            for (ll k = 1; k < n && all; k++) {
                if (gcd(k, n) != 1) continue;
                ll x = 1;
                for (ll i = 0; i < m; i++) x = x * k % n;
                all = x == 1;
            }
            if (all) return m / 2;
        }
    });
    check_function(2659, 300, [](ll n) -> Num { return 2 * sigma(n) - 1; });
    check_function(2944, 200, [](ll n) -> Num {  // a second method: the lcm of the binomials C(n - 1, k)
        BigInt result = 1, binomial = 1;  // C(n - 1, k)
        for (ll k = 0; k < n; k++) {
            result = result / big_gcd(result, binomial, no_limits) * binomial;
            binomial = binomial * (n - 1 - k) / (k + 1);
        }
        return result;
    });
    check_function(2996, 120, [](ll n) -> Num {
        BigInt sum = 0;
        for (ll d : divisors_of(n)) sum += catalan_number(n / d) * mu(d);
        return sum;
    });
    check_function(3165, 300, [](ll n) -> Num {  // the numbers up to n/2 that don't divide n
        ll count = 0;
        for (ll k = 1; k <= n / 2; k++) count += n % k != 0;
        return count;
    });
    check_function(5598, 300, [](ll n) -> Num {
        ll sum = 1;
        for (ll k = 1; k <= n; k++) sum += (n - k + 1) * phi(k);
        return sum;
    });
}

// MacMahon: the sum of k1 k2 ... over m1 < m2 < ... and k_i >= 1 with k1 m1 + k2 m2 + ... = n. With "odd", only odd m;
// with "alternating", k_i counts with the sign (-1)^(k_i - 1).
static ll macmahon(ll n, int parts, ll smallest, bool odd, bool alternating) {
    if (parts == 0) return n == 0;
    ll sum = 0;
    for (ll m = smallest; m <= n; m++) {
        if (odd && m % 2 == 0) continue;
        for (ll k = 1; k * m <= n; k++) {
            const ll weight = alternating && k % 2 == 0 ? -k : k;
            sum += weight * macmahon(n - k * m, parts - 1, m + 1, odd, alternating);
        }
    }
    return sum;
}

static void test_macmahon() {
    check_function(2127, 80, [](ll n) -> Num { return macmahon(n, 2, 1, false, false); });
    check_function(2128, 60, [](ll n) -> Num { return macmahon(n, 3, 1, false, false); });
    check_function(2130, 80, [](ll n) -> Num { return macmahon(n, 2, 1, false, true); });
    check_function(2132, 80, [](ll n) -> Num { return macmahon(n, 2, 1, true, false); });
}

// ---- the functions of factor_sequences.cpp ----

static void test_divisor_classes() {
    auto count = [](ll n, ll modulus, ll residue) -> Num {
        return n ? divisor_total(n, [&](ll d) { return (ll)(d % modulus == residue); }) : 0;
    };
    check_function(1826, 2000, [&](ll n) { return count(n, 4, 1); });
    check_function(1842, 2000, [&](ll n) { return count(n, 4, 3); });
    check_function(1876, 2000, [&](ll n) { return count(n, 5, 1); });
    check_function(1877, 2000, [&](ll n) { return count(n, 5, 2); });
    check_function(1878, 2000, [&](ll n) { return count(n, 5, 3); });
    check_function(1899, 2000, [&](ll n) { return count(n, 5, 4); });
    const ll big = 963761198400;  // 2^6 3^4 5^2 7 11 13 17 19 23, with 6720 divisors
    CHECK_EQUAL(term(1826, big).to_string(), "480");  // of the 960 odd divisors, half, because 3 divides it
    CHECK_EQUAL(term(1842, big).to_string(), "480");
    CHECK_EQUAL((term(1876, big) + term(1877, big) + term(1878, big) + term(1899, big)).to_string(), "2240");
}

static void test_coprime() {
    check_function(1783, 300, [](ll n) -> Num {
        BigInt product = 1;
        for (ll k = 1; k <= n; k++)
            if (gcd(k, n) == 1) product *= k;
        return product;
    });
    check_function(2016, 2000, [](ll n) -> Num {
        ll count = 0;
        for (ll k = 1; k <= n; k++) count += gcd(k * (k + 1) * (k + 2) / 6, n) == 1;
        return count;
    });
}

// sieves phi or mu up to n and adds them up
static ll plain_sum(ll n, bool totient) {
    vector<ll> value(n + 1);
    for (ll k = 1; k <= n; k++) value[k] = totient ? k : 1;
    vector<char> composite(n + 1);
    for (ll p = 2; p <= n; p++) {
        if (composite[p]) continue;
        for (ll m = p; m <= n; m += p) {
            if (m > p) composite[m] = 1;
            value[m] = totient ? value[m] / p * (p - 1) : -value[m];
        }
        if (!totient && p <= n / p)
            for (ll m = p * p; m <= n; m += p * p) value[m] = 0;
    }
    ll sum = 0;
    for (ll k = 1; k <= n; k++) sum += value[k];
    return sum;
}

static void test_sums() {
    check_function(2088, 1000, [](ll n) -> Num { return n ? plain_sum(n, true) : 0; });
    check_function(2321, 1000, [](ll n) -> Num { return plain_sum(n, false); });
    for (ll n : {123457LL, 10000000LL, 29999999LL}) {
        CHECK_EQUAL(term(2088, n).to_string(), Num(plain_sum(n, true)).to_string());
        CHECK_EQUAL(term(2321, n).to_string(), Num(plain_sum(n, false)).to_string());
    }
    // known values: A064018 and A084237, M(10^n)
    CHECK_EQUAL(term(2088, 1000000).to_string(), "303963552392");
    CHECK_EQUAL(term(2088, 10000000000).to_string(), "30396355092886216366");
    CHECK_EQUAL(term(2321, 1000000000).to_string(), "-222");
    CHECK_EQUAL(term(2321, 10000000000).to_string(), "-33722");
}

static void test_iterations() {
    check_function(2217, 3000, [](ll n) -> Num {
        vector<ll> seen{n};
        while (true) {
            vector<ll> factors = prime_factors_of(seen.back());
            const ll next = accumulate(factors.begin(), factors.end(), 0LL);
            if (next == seen.back()) return (ll)seen.size();
            seen.push_back(next);
            if (next == 0) return (ll)seen.size();
        }
    });
    // A002715 and A002716 are coprime sequences: every term is coprime to all others
    for (int id : {2715, 2716})
        for (ll i = 0; i <= 14; i++)
            for (ll j = 0; j < i; j++) CHECK_EQUAL(big_gcd(term(id, i).to_big(), term(id, j).to_big(), no_limits), 1);
    for (ll i = 0; i <= 30; i++) CHECK_EQUAL(term(2715, i).to_big().mod_small(4), 3);
    for (ll k = 0; k <= 15; k++)  // a(2k + 1) = 2^(2^(k + 1)) + 1, the Fermat numbers
        CHECK_EQUAL(term(2716, 2 * k + 1).to_string(), (power_of(2, 1LL << (k + 1)) + BigInt(1)).to_string());
}

static void test_wallis() {
    check_function(1901, 300, [](ll n) -> Num {
        BigInt top = 1, bottom = 1;
        for (ll k = 1; k <= n; k++) top *= 2 * ((k + 1) / 2), bottom *= 2 * (k / 2) + 1;
        return top / big_gcd(top, bottom, no_limits);
    });
}

namespace {  // expressions.hpp has a Fraction too

// a fraction of big integers, with a positive denominator
struct Ratio {
    BigInt top, bottom = 1;
    Ratio(BigInt t = 0, BigInt b = 1) {
        if (b.sign < 0) t = -t, b = -b;
        BigInt g = big_gcd(t, b, no_limits);
        top = t / g, bottom = b / g;
    }
    Ratio operator-(const Ratio &x) const { return {top * x.bottom - x.top * bottom, bottom * x.bottom}; }
    Ratio operator*(const Ratio &x) const { return {top * x.top, bottom * x.bottom}; }
    Ratio operator/(const Ratio &x) const { return {top * x.bottom, bottom * x.top}; }
};

}  // namespace

// a second method: the weights w_0, ..., w_n with w_0 0^j + ... + w_n n^j = n^(j + 1) / (j + 1) for j = 0 to n, from
// Gaussian elimination, divided by n
static Num cotes_by_elimination(ll n) {
    vector<vector<Ratio>> rows(n + 1, vector<Ratio>(n + 2));
    for (ll j = 0; j <= n; j++) {
        for (ll k = 0; k <= n; k++) rows[j][k] = power_of(k, j);
        rows[j][n + 1] = Ratio(power_of(n, j + 1), BigInt(j + 1) * n);
    }
    for (ll c = 0; c <= n; c++) {
        ll pivot = c;
        while (rows[pivot][c].top.sign == 0) pivot++;
        swap(rows[c], rows[pivot]);
        for (ll r = 0; r <= n; r++) {
            if (r == c || rows[r][c].top.sign == 0) continue;
            const Ratio factor = rows[r][c] / rows[c][c];
            for (ll k = c; k <= n + 1; k++) rows[r][k] = rows[r][k] - factor * rows[c][k];
        }
    }
    BigInt result = 1;
    for (ll k = 0; k <= n; k++) {
        const BigInt bottom = (rows[k][n + 1] / rows[k][k]).bottom;
        result = result / big_gcd(result, bottom, no_limits) * bottom;
    }
    return result;
}

static void test_cotes() { check_function(2176, 25, cotes_by_elimination); }

static void test_residue_runs() {
    auto longest = [](ll n, bool residues) -> Num {
        ll p = 2;
        for (ll found = 1; found < n;) found += prime(++p);
        ll longest = 0, run = 0;
        for (ll a = 1; a < p; a++) {
            ll x = 1;  // Euler: a^((p - 1) / 2) is 1 for residues
            for (ll i = 0; i < (p - 1) / 2; i++) x = x * a % p;
            run = (x == 1) == residues ? run + 1 : 0;
            longest = max(longest, run);
        }
        return longest;
    };
    check_function(2307, 200, [&](ll n) { return longest(n, true); });
    check_function(2308, 200, [&](ll n) { return longest(n, false); });
}

static void test_binomial_rows() {
    check_function(4788, 150, [](ll n) -> Num {
        vector<BigInt> row = pascal_row((int)n);
        ll count = 0;
        for (ll p = 2; p <= n; p++) {
            if (!prime(p)) continue;
            bool divides = false;
            for (const BigInt &b : row) divides |= b.mod_small(p) == 0;
            count += divides;
        }
        return count;
    });
}

// a second method for the class number: Dirichlet's formula h(D) = -w / (2 |D|) times the sum of a (D / a) for a = 1 to
// |D|, where w is 6 for D = -3, 4 for D = -4 and 2 otherwise
static ll dirichlet_class_number(ll d) {
    ll sum = 0;
    for (ll a = 1; a <= d; a++) sum += a * kronecker(-d, a);
    const ll w = d == 3 ? 6 : d == 4 ? 4 : 2;
    return -w * sum / (2 * d);
}

static void test_class_numbers() {
    vector<ll> squarefree;
    for (ll k = 1; squarefree.size() < 1500; k++) {
        vector<ll> f = prime_factors_of(k);
        if (adjacent_find(f.begin(), f.end()) == f.end()) squarefree.push_back(k);
    }
    auto discriminant = [&](ll n) { return squarefree[n - 1] % 4 == 3 ? squarefree[n - 1] : 4 * squarefree[n - 1]; };
    auto omega = [](ll k) {
        vector<ll> f = prime_factors_of(k);
        return (ll)(unique(f.begin(), f.end()) - f.begin());
    };
    auto genera = [&](ll n) { const ll k = squarefree[n - 1]; return 1LL << (omega(k) - (k % 4 == 1 ? 0 : 1)); };
    check_function(924, 1500, [&](ll n) -> Num { return dirichlet_class_number(discriminant(n)); });
    check_function(3643, 1500, [&](ll n) -> Num { return genera(n); });
    check_function(3639, 1500, [&](ll n) -> Num { return dirichlet_class_number(discriminant(n)) / genera(n); });
}

// all sets of pairwise coprime numbers from 2 to n - 1, coprime to n, in which each prime below n that doesn't divide n
// is in exactly one number
static ll chains_by_search(ll n, ll next, ll used, const vector<ll> &primes) {
    if (next == n) {
        for (size_t i = 0; i < primes.size(); i++)
            if (n % primes[i] && !(used >> i & 1)) return 0;
        return 1;
    }
    ll count = chains_by_search(n, next + 1, used, primes);
    ll mine = 0;
    for (size_t i = 0; i < primes.size(); i++)
        if (next % primes[i] == 0) mine |= 1LL << i;
    if (gcd(next, n) == 1 && !(mine & used)) count += chains_by_search(n, next + 1, used | mine, primes);
    return count;
}

static void test_coprime_chains() {
    check_function(3139, 42, [](ll n) -> Num {
        vector<ll> primes;
        for (ll p = 2; p < n; p++)
            if (prime(p)) primes.push_back(p);
        return n == 1 ? 1 : chains_by_search(n, 2, 0, primes);
    });
    // Neder: for consecutive primes p < q, a(q) = a(q - 1) + a(q - 2) + ... + a(p)
    for (ll p = 2, q = 3; q < 1000; p = q, q++) {
        while (!prime(q)) q++;
        if (q > 1000) break;
        Num sum = 0;
        for (ll m = p; m < q; m++) sum = sum + term(3139, m);
        CHECK_EQUAL(term(3139, q).to_string(), sum.to_string());
    }
    for (ll n = 1; n <= 168; n += 7) CHECK_EQUAL(term(3140, n).to_string(), term(3139, term(40, n)).to_string());
}

// Neder's sums near the largest n: 2971 and 2999 are consecutive primes
static void test_coprime_chains_far() {
    Num sum = 0;
    for (ll m = 2971; m < 2999; m++) sum = sum + term(3139, m);
    CHECK_EQUAL(term(3139, 2999).to_string(), sum.to_string());
}

// ---- the searches of factor_searches.cpp ----

static ll omega_of(ll n) {
    vector<ll> f = prime_factors_of(n);
    return unique(f.begin(), f.end()) - f.begin();
}

static bool squarefree_slow(ll n) {
    vector<ll> f = prime_factors_of(n);
    return adjacent_find(f.begin(), f.end()) == f.end();
}

static void test_sweeps() {
    check_search(28, 1, 3000, [](ll n) {
        ll bits = 0;
        vector<ll> f = prime_factors_of(n);
        for (size_t i = 0; i < f.size();) {
            size_t j = i;
            while (j < f.size() && f[j] == f[i]) j++;
            bits += popcount((unsigned)(j - i));
            i = j;
        }
        return bits % 2 == 1;
    });
    check_search(3624, 1, 3000, [](ll n) { return n > 1 && !prime(n) && gcd(n, sigma(n)) == 1; });
    check_search(3658, 1, 3000, [](ll n) {
        return (n % 4 == 1 && squarefree_slow(n)) || (n % 4 == 0 && n / 4 % 4 >= 2 && squarefree_slow(n / 4));
    });
    check_search(5236, 2, 3000, [](ll n) {
        for (ll m = 1; m < n; m++)
            if (m + omega_of(m) > n) return false;
        return true;
    });
    check_search(1914, 1, 3000, [](ll p) {
        if (p == 2) return true;
        if (!prime(p) || p == 3 || p == 5) return false;
        ll order = 1;
        for (ll x = 10 % p; x != 1; x = x * 10 % p) order++;
        return order == (p - 1) / 2;
    });
}

static void test_stormer() {
    check_search(2312, 1, 2000, [](ll k) { return prime_factors_of(k * k + 1).back() < 2 * k; });
    vector<Num> primitive;  // the prime factors of k^2 + 1 that divide no m^2 + 1 with m < k
    for (ll k = 1; primitive.size() < 300; k++)
        for (ll p : prime_factors_of(k * k + 1)) {
            bool earlier = false;
            for (ll m = 1; m < k && !earlier; m++) earlier = (m * m + 1) % p == 0;
            if (!earlier && (primitive.empty() || primitive.back() != Num(p))) primitive.push_back(p);
        }
    check_terms(5529, primitive);
}

// the values of f up to "bound", for f(m) with m up to "last"
static vector<char> values_of(ll bound, ll last, const function<ll(ll)> &f) {
    vector<char> seen(bound + 1);
    for (ll m = 1; m <= last; m++)
        if (f(m) <= bound) seen[f(m)] = 1;
    return seen;
}

static vector<ll> phi_table(ll last) {
    vector<ll> phi(last + 1);
    iota(phi.begin(), phi.end(), 0LL);
    for (ll p = 2; p <= last; p++)
        if (phi[p] == p)
            for (ll m = p; m <= last; m += p) phi[m] -= phi[m] / p;
    return phi;
}

static void test_values() {
    const ll bound = 2000;
    const vector<ll> phi = phi_table(2 * bound * bound);  // phi(m) >= sqrt(m / 2)
    const vector<char> totient = values_of(bound, 2 * bound * bound, [&](ll m) { return phi[m]; });
    check_search(2202, 1, bound, [&](ll v) { return totient[v]; });
    check_search(5277, 1, bound, [&](ll v) { return v % 2 == 0 && !totient[v]; });
    vector<Num> halves;
    for (ll v = 2; v <= bound; v++)
        if (totient[v]) halves.push_back(v / 2);
    check_terms(2180, halves);
    const vector<char> sums = values_of(bound, bound, sigma);
    check_search(2191, 1, bound, [&](ll v) { return sums[v]; });
    const ll small = 300;  // m - phi(m) >= sqrt(m) for composite m
    const vector<char> cototient = values_of(small, small * small, [&](ll m) { return m - phi[m]; });
    check_search(5278, 1, small, [&](ll v) { return !cototient[v]; });
}

// Carmichael's lambda from the factorization, and its values: both ways, the values up to 1000 of lambda(m) for m up to
// 200,000 are A002174; and A002396 is the least m with each value, where that is in range
static ll lambda_of(ll m, const vector<ll> &least) {  // least: the least prime factors
    vector<ll> f;
    for (; m > 1; m /= least[m]) f.push_back(least[m]);
    ll result = 1;
    for (size_t i = 0; i < f.size();) {
        size_t j = i;
        ll q = 1;
        while (j < f.size() && f[j] == f[i]) q *= f[j++];
        const ll e = (ll)(j - i), p = f[i];
        const ll part = p == 2 ? (e <= 2 ? e : q / 4) : q / p * (p - 1);
        result = lcm(result, part);
        i = j;
    }
    return result;
}

static void test_lambda() {
    const ll last = 200000, bound = 1000;
    vector<ll> factor(last + 1);
    for (ll p = 2; p <= last; p++)
        if (!factor[p])
            for (ll m = p; m <= last; m += p)
                if (!factor[m]) factor[m] = p;
    vector<ll> least(bound + 1);
    for (ll m = last; m >= 1; m--) {
        const ll v = lambda_of(m, factor);
        if (v <= bound) least[v] = m;
    }
    check_search(2174, 1, bound, [&](ll v) { return least[v] > 0; });
    for (ll n = 1; term(2174, n) <= Num(bound); n++) {
        const ll v = term(2174, n).small();
        CHECK_EQUAL(term(2396, n).to_string(), Num(least[v]).to_string());
    }
    for (ll n = 1; n <= 1000; n += 37) {
        const ll m = term(2396, n).small();
        CHECK_EQUAL(m <= last ? lambda_of(m, factor) : term(2174, n).small(), term(2174, n).small());
    }
}

static void test_other_sets() {
    check_search(2473, 1, 5000, [](ll n) { return prime_factors_of(n).empty() || prime_factors_of(n).back() <= 7; });
    CHECK(term(2473, 80421) > Num(LLONG_MAX / 7));  // the largest below 2^63
    check_function(1598, 400, [](ll n) -> Num {
        vector<ll> powers{1};
        for (ll x = 2; (ll)powers.size() < n; x++) {
            bool perfect = false;
            for (ll b = 2; b * b <= x && !perfect; b++)
                for (ll y = b * b; y <= x; y *= b) perfect |= y == x;
            if (perfect) powers.push_back(x);
        }
        ll count = 0;
        for (ll b : powers) count += gcd(b, powers.back()) == 1;
        return count;
    });
}

static void test_records() {
    check_function(2183, 60, [](ll n) -> Num { return (ll)divisors_of(term(2182, n).small()).size(); });
    // superabundant: sigma(n) / n above all before, by a sieve of sigma
    const ll last = 200000;
    vector<ll> sums(last + 1);
    for (ll d = 1; d <= last; d++)
        for (ll m = d; m <= last; m += d) sums[m] += d;
    ll best = 1;  // the number with the best ratio so far
    vector<Num> records;
    for (ll m = 1; m <= last; m++)
        if (m == 1 || (__int128)sums[m] * best > (__int128)sums[best] * m) records.push_back(m), best = m;
    check_terms(4394, records);
    // the first 15 of A002201 and A004490 agree (Terr), and they are highly composite and superabundant
    for (ll n = 1; n <= 15; n++) CHECK_EQUAL(term(2201, n).to_string(), term(4490, n).to_string());
    vector<Num> composite = find_native(2182)->list(3000, no_limits), abundant = find_native(4394)->list(2000, no_limits);
    for (ll n = 1; n <= 60; n++) {
        CHECK(find(composite.begin(), composite.end(), term(2201, n)) != composite.end());
        CHECK(find(abundant.begin(), abundant.end(), term(4490, n)) != abundant.end());
    }
}

// ---- real quadratic fields and tournaments ----

// A second method for the class number of Q(sqrt f): the narrow classes are the cycles of Zagier's reduced forms,
// a > 0, c > 0, b > a + c, under (a, b, c) -> (c, 2kc - b, a - bk + ck^2) with k = ceil((b + sqrt(D)) / 2c) (Zagier,
// Zetafunktionen und quadratische Körper, 1981). The fundamental unit has norm -1 exactly when the continued fraction
// of sqrt(f), or of (1 + sqrt(f)) / 2 for f = 1 mod 4, has a period of odd length.
static ll zagier_class_number(ll f) {
    const ll d = f % 4 == 1 ? f : 4 * f;
    auto root = [](ll x) {
        ll r = (ll)sqrt((double)x);
        while (r * r > x) r--;
        while ((r + 1) * (r + 1) <= x) r++;
        return r;
    };
    const ll s = root(d);
    // b >= a + c + 1 and b^2 = D + 4ac give D >= (a - c)^2 + 2(a + c) + 1: |a - c| < sqrt(D), a + c <= (D - 1) / 2
    set<tuple<ll, ll, ll>> forms;
    for (ll a = 1; a <= (d - 1) / 2; a++)
        for (ll c = max(1LL, a - s); c <= a + s && a + c <= (d - 1) / 2; c++) {
            const ll b = root(d + 4 * a * c);
            if (b * b == d + 4 * a * c && b > a + c) forms.insert({a, b, c});
        }
    ll cycles = 0;
    while (!forms.empty()) {
        cycles++;
        const auto start = *forms.begin();
        for (auto form = start;;) {
            forms.erase(form);
            auto [a, b, c] = form;
            const ll k = (b + s) / (2 * c) + 1;  // ceil((b + sqrt(D)) / 2c), as sqrt(D) isn't whole
            form = {c, 2 * k * c - b, a - b * k + c * k * k};
            if (form == start) break;
        }
    }
    // the period of (p + sqrt(D')) / q, with D' = f and (p, q) = (0, 1), or (1, 2) for f = 1 mod 4
    ll p = f % 4 == 1 ? 1 : 0, q = f % 4 == 1 ? 2 : 1, period = 0;
    const ll r = root(f);
    set<pair<ll, ll>> states;
    vector<pair<ll, ll>> order;
    while (!states.count({p, q})) {
        states.insert({p, q});
        order.push_back({p, q});
        const ll a = (p + r) / q;
        p = a * q - p;
        q = (f - p * p) / q;
    }
    period = (ll)(order.end() - find(order.begin(), order.end(), pair{p, q}));
    return period % 2 ? cycles : cycles / 2;
}

static void test_real_class_numbers() {
    vector<Num> expected;
    for (ll f = 2; f <= 1500; f++)
        if (squarefree_slow(f)) expected.push_back(zagier_class_number(f));
    check_terms(3649, expected);
    ll n = 0;  // and a few beyond the b-file, which ends at f = 9998
    for (ll f = 1; f <= 20040; f++) {
        if (!squarefree_slow(f)) continue;
        n++;
        if (f >= 20000) CHECK_EQUAL(term(3649, n).to_string(), Num(zagier_class_number(f)).to_string());
    }
}

// tournaments on n <= 6 nodes up to isomorphism, by trying all relabelings
static ll tournaments_by_search(int n) {
    vector<pair<int, int>> pairs;
    for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) pairs.push_back({i, j});
    vector<int> order(n);
    set<ll> classes;
    for (ll mask = 0; mask < 1LL << pairs.size(); mask++) {
        vector<vector<int>> beats(n, vector<int>(n));  // does i beat j?
        for (size_t k = 0; k < pairs.size(); k++) {
            const int bit = (mask >> k) & 1;
            beats[pairs[k].first][pairs[k].second] = bit, beats[pairs[k].second][pairs[k].first] = !bit;
        }
        ll smallest = LLONG_MAX;
        iota(order.begin(), order.end(), 0);
        do {
            ll code = 0;
            for (size_t k = 0; k < pairs.size(); k++) code |= (ll)beats[order[pairs[k].first]][order[pairs[k].second]] << k;
            smallest = min(smallest, code);
        } while (next_permutation(order.begin(), order.end()));
        classes.insert(smallest);
    }
    return (ll)classes.size();
}

static void test_tournaments() {
    vector<ll> count{0};
    for (int n = 1; n <= 6; n++) count.push_back(tournaments_by_search(n));
    check_function(2638, 6, [&](ll n) -> Num {  // Irvine's formula with the counted tournaments
        map<ll, ll> a{{1, -1}};
        for (ll d = 2; d <= n; d++) {
            a[d] = count[d];
            for (ll e = 2; e < d; e++)
                if (d % e == 0) a[d] -= a[e] * count[d / e];
        }
        return a[n];
    });
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_factorials_and_products, test_divisors_and_totients, test_macmahon,
                                   test_divisor_classes,         test_coprime,               test_sums,
                                   test_iterations,              test_wallis,                test_cotes,
                                   test_residue_runs,            test_binomial_rows,         test_class_numbers,
                                   test_coprime_chains,          test_coprime_chains_far,    test_sweeps,
                                   test_stormer,                 test_values,                test_lambda,
                                   test_other_sets,              test_records,               test_real_class_numbers,
                                   test_tournaments};
    return run_part(tests, argc, argv);
}
