// The sequences of FF-1, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_factor_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>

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

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_factorials_and_products, test_divisors_and_totients, test_macmahon,
                                   test_divisor_classes,         test_coprime,               test_sums,
                                   test_iterations,              test_wallis,                test_cotes,
                                   test_residue_runs,            test_binomial_rows,         test_class_numbers,
                                   test_coprime_chains,          test_coprime_chains_far};
    return run_part(tests, argc, argv);
}
