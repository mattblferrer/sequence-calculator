// The sequences of FF-2, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_factor_values [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <bit>
#include <map>
#include <set>

#include "native_checks.hpp"

// ---- slow but plain whole numbers ----

namespace {

ll phi(ll n) {
    ll count = 0;
    for (ll k = 1; k <= n; k++) count += gcd(k, n) == 1;
    return count;
}

ll sigma(ll n) { return divisor_total(n, [](ll d) { return d; }); }

ll tau(ll n) { return (ll)divisors_of(n).size(); }

ll mu(ll n) {
    vector<ll> factors = prime_factors_of(n);
    for (size_t i = 1; i < factors.size(); i++)
        if (factors[i] == factors[i - 1]) return 0;
    return factors.size() % 2 ? -1 : 1;
}

bool squarefree(ll n) { return mu(n) != 0; }

set<ll> primes_of(ll n) {
    vector<ll> factors = prime_factors_of(n);
    return {factors.begin(), factors.end()};
}

vector<ll> primes_by_trial(ll count) {
    vector<ll> primes;
    for (ll p = 2; (ll)primes.size() < count; p++)
        if (prime(p)) primes.push_back(p);
    return primes;
}

BigInt fibonacci_number(ll n) {
    BigInt a = 0, b = 1;
    for (ll i = 0; i < n; i++) {
        BigInt c = a + b;
        a = std::move(b), b = std::move(c);
    }
    return a;
}

}  // namespace

// ---- tests ----

static void test_formulas() {
    // A005681: pairs of neighbors in the Thue-Morse word over {1, 2}, from 1 -> 12, 2 -> 21
    vector<int> word{1};
    while (word.size() < 3000) {
        vector<int> next;
        for (int letter : word) next.insert(next.end(), {letter, 3 - letter});
        word = next;
    }
    check_function(5681, 2000, [&](ll n) -> Num { return 2 * (word[n - 1] - 1) + word[n]; });
    auto gcd_sum = [](ll n) -> Num {
        ll sum = 0;
        for (ll k = 1; k < n; k++) sum += gcd(n, k);
        return sum;
    };
    check_function(6579, 2000, gcd_sum);
    for (ll n = 10000; n <= 10050; n++) CHECK_EQUAL(term(6579, n).to_string(), gcd_sum(n).to_string());
    check_function(6580, 1500, [](ll n) -> Num {
        ll sum = 0;
        for (ll k = 1; k < n; k++) sum += lcm(k, n - k);
        return sum;
    });
    vector<BigInt> fubini{1};  // A000670: a(m) = the sum of binomial(m, k) a(m - k) over k >= 1
    for (ll m = 1; m <= 80; m++) {
        BigInt sum = 0;
        vector<BigInt> row = pascal_row((int)m);
        for (ll k = 1; k <= m; k++) sum += row[k] * fubini[m - k];
        fubini.push_back(sum);
    }
    check_function(6936, 80, [&](ll n) -> Num {
        BigInt sum = 0;
        for (ll d : divisors_of(max(n, 1LL))) sum += BigInt(mu(n / d)) * fubini[d - 1];
        return n == 0 ? BigInt(0) : sum;
    });
    check_function(7423, 3000, [](ll n) -> Num { return mu(n) + 1; });
    check_function(7424, 3000, [](ll n) -> Num { return squarefree(n) ? 1 : 2; });
    check_function(7435, 300, [](ll n) -> Num {
        BigInt sum = 0;
        for (ll d : divisors_of(n)) sum += fibonacci_number(d);
        return sum;
    });
    check_function(7436, 300, [](ll n) -> Num {
        BigInt sum = 0;
        for (ll d : divisors_of(n)) sum += BigInt(mu(n / d)) * fibonacci_number(d);
        return sum;
    });
    check_function(7437, 3000, [](ll n) -> Num { return divisor_total(n, [](ll d) { return d * (d + 1) / 2; }); });
    check_function(7438, 3000, [](ll n) -> Num {
        return divisor_total(n, [n](ll d) { return mu(n / d) * d * (d + 1) / 2; });
    });
    const vector<ll> primes = primes_by_trial(10100);
    auto prime_divisor_sum = [&](ll n) -> Num { return divisor_total(n, [&](ll d) { return primes[d - 1]; }); };
    check_function(7445, 2000, prime_divisor_sum);
    for (ll n = 5000; n <= 5050; n++) CHECK_EQUAL(term(7445, n).to_string(), prime_divisor_sum(n).to_string());
    check_function(7517, 3000, [](ll n) -> Num { return phi(n) * (sigma(n) - n); });
    check_function(7956, 1500, [](ll n) -> Num {
        BigInt product = 1;
        for (ll d : divisors_of(n))
            if (d < n) product *= d;
        return product;
    });
    auto around_primes = [&](int id, ll shift, ll (*f)(ll)) {
        check_function(id, 1500, [&](ll n) -> Num { return f(primes[n - 1] + shift); });
        for (ll n = 10000; n <= 10050; n++) CHECK_EQUAL(term(id, n).to_string(), Num(f(primes[n - 1] + shift)).to_string());
    };
    around_primes(8328, -1, tau);
    around_primes(8329, 1, tau);
    around_primes(8330, -1, phi);
    around_primes(8331, 1, phi);
    around_primes(8332, -1, sigma);
    around_primes(8333, 1, sigma);
    check_function(8410, 300, [](ll n) -> Num {
        if (n == 0) return 1;
        BigInt sum = 0;
        for (ll d : divisors_of(n)) sum += BigInt(d) * d * d * d * d * d * d;
        return sum * 480;
    });
    check_function(8438, 3000, [](ll n) -> Num { return sigma(2 * n + 1); });
    check_function(10554, 3000, [](ll n) -> Num { return phi(phi(n)); });
    check_function(10848, 1500, [](ll n) -> Num {  // at least one prime of n doesn't divide k
        ll count = 0;
        for (ll k = 1; k <= n; k++)
            for (ll p : primes_of(n))
                if (k % p) {
                    count++;
                    break;
                }
        return count;
    });
    vector<ll> phis{0};  // phi(k), once for each k
    for (ll k = 1; k <= 3000; k++) phis.push_back(phi(k));
    check_function(11755, 3000, [&](ll n) -> Num {
        ll sum = 0;
        for (ll k = 1; k <= n; k++) sum += k * phis[k];
        return sum;
    });
    vector<char> squarefree_below(10000001, 1);  // a sieve, for a(n) up to 10^7
    for (ll p = 2; p * p < (ll)squarefree_below.size(); p++)
        for (ll m = p * p; m < (ll)squarefree_below.size(); m += p * p) squarefree_below[m] = 0;
    ll count = 0;
    vector<ll> counts;  // of squarefree numbers < n
    for (ll n = 1; n < (ll)squarefree_below.size(); n++) {
        counts.push_back(count);
        count += squarefree_below[n];
    }
    check_function(13928, 3000, [&](ll n) -> Num { return counts[n - 1]; });
    for (ll n : {1000000LL, 7777777LL, 10000000LL}) CHECK_EQUAL(term(13928, n).to_string(), Num(counts[n - 1]).to_string());
    check_function(14193, 3000, [&](ll n) -> Num { return primes[n - 1] + mu(n); });
    check_function(14964, 300, [](ll n) -> Num {
        const BigInt power = big_pow(2, n - 1, no_limits);
        return power / big_gcd(power, n, no_limits) * n;
    });
    check_function(15613, 3000, [&](ll n) -> Num {
        ll sum = 0;
        for (ll i = 1; i <= n; i++) sum += phis[i] * ((n + i - 1) / i - n / i);
        return sum;
    });
    check_function(15614, 3000, [&](ll n) -> Num {
        ll sum = -1;
        for (ll i = 1; i <= n; i++) sum += phis[i];
        return sum;
    });
    check_function(15616, 60, [](ll n) -> Num {
        ll triples = 0;
        for (ll i = 1; i <= n; i++)
            for (ll j = i + 1; j <= n; j++)
                for (ll k = j + 1; k <= n; k++) triples += gcd(gcd(i, j), k) == 1;
        return triples;
    });
    check_function(16035, 3000, [](ll n) -> Num {
        return divisor_total(n, [n](ll d) { return d > 1 && d < n ? phi(d) : 0; });
    });
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_formulas};
    return run_part(tests, argc, argv);
}
