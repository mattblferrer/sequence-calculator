// The sequences of FF-1, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_factor_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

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

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_factorials_and_products, test_divisors_and_totients, test_macmahon};
    return run_part(tests, argc, argv);
}
