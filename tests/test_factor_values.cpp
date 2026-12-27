// The sequences of FF-2, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_factor_values [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <bit>
#include <map>
#include <numeric>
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

bool squarefree(ll n) {  // by trial division up to sqrt(n)
    for (ll d = 2; d * d <= n; d++)
        if (n % (d * d) == 0) return false;
    return true;
}

// a long list: all of it at once, and only a few of its terms alone, because each of those builds the list again
void check_list(int id, const vector<ll> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < expected.size(); i++) CHECK_EQUAL(listed[i].to_string(), Num(expected[i]).to_string());
    for (size_t i : {(size_t)0, expected.size() / 3, expected.size() - 1})
        CHECK_EQUAL(term(id, sequence.offset + (ll)i).to_string(), Num(expected[i]).to_string());
}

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

// Dirichlet's class number formula for a discriminant -d: h = -w / (2 d) times the sum of a (-d / a) for a = 1 to d,
// where w is 6 for d = 3, 4 for d = 4 and 2 otherwise
ll dirichlet_class_number(ll d) {
    ll sum = 0;
    for (ll a = 1; a <= d; a++) sum += a * kronecker(-d, a);
    const ll w = d == 3 ? 6 : d == 4 ? 4 : 2;
    return -w * sum / (2 * d);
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
}

static void test_formulas_2() {
    const vector<ll> primes = primes_by_trial(10100);
    check_function(7517, 3000, [](ll n) -> Num { return phi(n) * (sigma(n) - n); });
    check_function(7956, 1500, [](ll n) -> Num {
        BigInt product = 1;
        for (ll d : divisors_of(n))
            if (d < n) product *= d;
        return product;
    });
    auto around_primes = [&](int id, ll shift, ll (*f)(ll)) {
        check_function(id, 1500, [&](ll n) -> Num { return f(primes[n - 1] + shift); });
        for (ll n = 10000; n <= 10050; n++)
            CHECK_EQUAL(term(id, n).to_string(), Num(f(primes[n - 1] + shift)).to_string());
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
    for (ll n : {1000000LL, 7777777LL, 10000000LL})
        CHECK_EQUAL(term(13928, n).to_string(), Num(counts[n - 1]).to_string());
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

static void test_pairs() {
    using F = ll (*)(ll);
    const F n_itself = [](ll n) { return n; };
    const vector<tuple<int, F, F, bool>> pairs{
        {9191, n_itself, tau, false}, {9194, n_itself, sigma, false}, {9195, n_itself, phi, false},
        {9205, tau, sigma, false},    {9213, tau, phi, false},        {9223, sigma, phi, false},
        {9230, n_itself, tau, true},  {9242, n_itself, sigma, true},  {9262, n_itself, phi, true},
        {9278, tau, sigma, true},     {9279, tau, phi, true},         {9286, sigma, phi, true}};
    for (auto [id, f, g, is_lcm] : pairs) {
        auto value = [&](ll n) -> Num { return is_lcm ? lcm(f(n), g(n)) : gcd(f(n), g(n)); };
        check_function(id, 1500, value);
        for (ll n = 65537; n <= 65560; n++) CHECK_EQUAL(term(id, n).to_string(), value(n).to_string());
    }
    for (int k = 1; k <= 7; k++)
        for (bool numerator : {true, false}) {
            if (k == 7 && !numerator) continue;
            check_function(17663 + 2 * k + !numerator, 600, [&](ll n) -> Num {
                BigInt sum = 0;  // n^k sigma_{-k}(n) = sigma_k(n)
                for (ll d : divisors_of(n)) sum += big_pow(d, k, no_limits);
                const BigInt power = big_pow(n, k, no_limits), g = big_gcd(sum, power, no_limits);
                return numerator ? sum / g : power / g;
            });
        }
}

static void test_functions() {
    check_function(11773, 3000, [](ll n) -> Num {
        ll result = 1;
        for (ll p : primes_of(n)) {
            ll q = 1;
            for (ll m = n; m % p == 0; m /= p) q *= p;
            result = lcm(result, q / p * (p - 1));
        }
        return result;
    });
    BigInt factorial = 1;  // (n - 1)!
    check_function(14973, 1000, [&](ll n) -> Num {
        const Num result = Num(n) / big_gcd(factorial, n, no_limits);
        factorial *= n;
        return result;
    });
    check_function(14491, 1000, [](ll n) -> Num { return big_gcd(big_pow(2, n, no_limits) - 1, n, no_limits); });
    check_function(14965, 1000, [](ll n) -> Num {
        const BigInt f = fibonacci_number(n);
        return f / big_gcd(f, n, no_limits) * n;
    });
    map<ll, ll> ordered{{1, 1}};  // f(n) = the sum of f(n / p) over the primes p of n
    check_function(8480, 3000, [&](ll n) -> Num {
        if (n > 1)
            for (ll p : primes_of(n)) ordered[n] += ordered[n / p];
        return ordered[n];
    });
    check_function(8479, 1500, [](ll n) -> Num {
        ll count = 0;
        for (ll k = 1; k <= n; k++) count += primes_of(k) == primes_of(n);
        return count;
    });
    check_function(10847, 1500, [](ll n) -> Num {
        ll count = 0;
        for (ll k = 1; k <= n; k++) {
            set<ll> extra = primes_of(k);
            for (ll p : primes_of(n)) extra.erase(p);
            count += !extra.empty();
        }
        return count;
    });
    auto squarefree_pairs = [](ll n) -> Num {
        ll count = 0;
        for (ll j = 1; j < n; j++) count += gcd(j, n) == 1 && gcd(n - j, n) == 1 && squarefree(j) && squarefree(n - j);
        return count;
    };
    check_function(7457, 1500, squarefree_pairs);
    for (ll n = 10001; n <= 10040; n++) CHECK_EQUAL(term(7457, n).to_string(), squarefree_pairs(n).to_string());
    vector<BigInt> factorials{1};
    for (ll k = 1; k <= 120; k++) factorials.push_back(factorials.back() * k);
    check_function(14454, 120, [&](ll n) -> Num {
        BigInt sum = 0;
        for (ll k = 1; k < n; k++) sum += big_gcd(factorials[k], factorials[n] / factorials[k], no_limits);
        return sum;
    });
    vector<ll> k_values;  // A089269, the squarefree k = 1 or 2 mod 4
    for (ll k = 1; k_values.size() < 10020; k++)
        if (squarefree(k) && (k % 4 == 1 || k % 4 == 2)) k_values.push_back(k);
    check_function(6643, 1000, [&](ll n) -> Num { return dirichlet_class_number(4 * k_values[n - 1]); });
    for (ll n = 10001; n <= 10020; n++)
        CHECK_EQUAL(term(6643, n).to_string(), Num(dirichlet_class_number(4 * k_values[n - 1])).to_string());
    // A007896, a second method: multiplies in 1 / (1 - k^-s) phi(k) times for each k, as a division of Dirichlet series
    const ll LAST = 3000;
    vector<ll> psi(LAST + 1);
    psi[1] = 1;
    for (ll k = 2; k <= LAST; k++)
        for (ll times = phi(k); times > 0; times--)
            for (ll m = k; m <= LAST; m += k) psi[m] += psi[m / k];
    check_function(7896, LAST, [&](ll n) -> Num { return psi[n]; });
}

static void test_recursions() {
    vector<BigInt> a{1};
    for (ll m = 1; m <= 120; m++) {
        BigInt sum = 0;
        for (ll i = 0; i < m; i++) sum += a[i] / big_gcd(a[i], a[m - 1 - i], no_limits) * a[m - 1 - i];
        a.push_back(sum);
    }
    check_function(7463, 120, [&](ll n) -> Num { return a[n]; });
    vector<ll> b{1};
    for (ll m = 1; m <= 2000; m++) {
        ll sum = 0;
        for (ll i = 0; i < m; i++) sum += gcd(b[i], b[m - 1 - i]);
        b.push_back(sum);
    }
    check_function(7464, 300, [&](ll n) -> Num { return b[n]; });  // each term alone, then the list of all
    const vector<Num> listed = find_native(7464)->list(2000, no_limits);
    for (ll n = 0; n <= 2000; n++) CHECK_EQUAL(listed[n].to_string(), Num(b[n]).to_string());
    // the transform of the definition twice, term by term
    auto twice = [](ll last, bool inverse) {
        vector<ll> c{0, 1};
        auto transform = [&](const vector<ll> &x, ll m) {
            ll sum = 0;
            for (ll d : divisors_of(m)) sum += (inverse ? 1 : mu(m / d)) * x[d];
            return sum;
        };
        vector<ll> once{0};  // the first transform, which at m only needs c(1) to c(m)
        while ((ll)c.size() <= last) {
            const ll m = (ll)c.size() - 1;  // c(m + 1) from the transforms at m
            once.push_back(transform(c, m));
            c.push_back(transform(once, m));
        }
        return c;
    };
    const vector<ll> moebius = twice(400, false), inverse = twice(400, true);
    check_function(7551, 400, [&](ll n) -> Num { return moebius[n]; });
    check_function(7557, 400, [&](ll n) -> Num { return inverse[n]; });
}

// Does the word have no square xx of a nonempty word x?
static bool squarefree_word(const vector<int> &word) {
    for (size_t length = 1; 2 * length <= word.size(); length++)
        for (size_t i = 0; i + 2 * length <= word.size(); i++)
            if (equal(word.begin() + i, word.begin() + i + length, word.begin() + i + length)) return false;
    return true;
}

static void test_words() {
    const ll LAST = 1500;
    for (int id : {7413, 5679, 5678}) {
        vector<int> word;
        for (ll n = 1; n <= LAST; n++) word.push_back((int)term(id, n).small());
        CHECK(squarefree_word(word));
    }
    // the same substitution with other names: 1, 2, 3 in A007413 are 2, 1, 3 in A005679
    check_function(5679, 3000, [](ll n) -> Num { return vector<ll>{0, 2, 1, 3}[term(7413, n).small()]; });
    // A007413 letter by letter: the n-th letter of the image of x, through the lengths of the images of 1, 2, 3
    check_function(7413, 3000, [](ll n) -> Num {
        const vector<vector<int>> images{{}, {1, 2, 3}, {1, 3}, {2}};
        vector<vector<ll>> lengths{{0, 1, 1, 1}};  // lengths[j][x], of the image of x after j steps
        while (lengths.back()[1] < n) {
            vector<ll> next{0};
            for (int x = 1; x <= 3; x++) {
                ll sum = 0;
                for (int y : images[x]) sum += lengths.back()[y];
                next.push_back(sum);
            }
            lengths.push_back(next);
        }
        int letter = 1;
        ll place = n;  // in the image of letter after j steps
        for (size_t j = lengths.size() - 1; j > 0; j--)
            for (int y : images[letter]) {
                if (place <= lengths[j - 1][y]) {
                    letter = y;
                    break;
                }
                place -= lengths[j - 1][y];
            }
        return letter;
    });
}

// A016021, a second method: the orders of all sets of numbers up to n that hold the divisors of each member
static void test_divisor_orders() {
    check_function(16021, 22, [](ll n) -> Num {
        vector<ll> below(n + 1);
        for (ll k = 1; k <= n; k++)
            for (ll d = 1; d < k; d++)
                if (k % d == 0) below[k] |= 1LL << (d - 1);
        vector<ll> ways(1LL << n);
        ways[0] = 1;
        for (ll set = 0; set < (1LL << n); set++)
            if (ways[set])
                for (ll k = 1; k <= n; k++)
                    if (!(set >> (k - 1) & 1) && (below[k] & set) == below[k]) ways[set | 1LL << (k - 1)] += ways[set];
        return ways.back();
    });
}

static void test_sets() {
    check_search(7304, 1, 5000, [](ll k) {
        const vector<ll> f = prime_factors_of(k);
        return f.size() == 3 && f[0] < f[1] && f[1] < f[2];
    });
    check_search(8367, 1, 20000, [](ll k) {
        const vector<ll> f = prime_factors_of(k);
        return f.size() >= 2 && f[0] >= 17;
    });
    check_search(8365, 1, 20000, [](ll k) { return gcd(k, 2310LL) == 1; });
    for (ll n : {1000000000LL, 123456789012345LL, 1000000000000000000LL}) {  // n numbers coprime to 2310 up to a(n)
        const ll x = term(8365, n).small();
        auto coprime_up_to = [](ll y) {  // inclusion and exclusion over the divisors of 2310
            ll count = 0;
            for (ll d : divisors_of(2310)) count += mu(d) * (y / d);
            return count;
        };
        CHECK(gcd(x, 2310LL) == 1);
        CHECK_EQUAL(coprime_up_to(x), n);
    }
    check_search(15784, 1, 3000, [](ll k) { return sigma(k + 5) % (phi(k) + 5) == 0; });
    check_search(15785, 1, 3000, [](ll k) { return sigma(k + 6) % (phi(k) + 6) == 0; });
    // squarefree sums, by trial division
    vector<ll> places, ends, sums;
    ll k = 0, sum = 0, other_sum = 0;
    for (ll m = 1; m <= 20000; m++) {
        if (squarefree(m)) {
            k++, sum += m;
            if (squarefree(sum)) places.push_back(k), ends.push_back(m);
        } else {
            other_sum += m;
            if (!squarefree(other_sum)) sums.push_back(other_sum);
        }
    }
    check_list(13930, places);
    check_list(13931, ends);
    check_list(13935, sums);
}

static void test_values_with_repeats() {
    const ll V = 500, M = 2 * V * V;  // phi(m) >= sqrt(m / 2), so phi(m) <= V needs m <= 2 V^2
    vector<ll> phis(M + 1);
    iota(phis.begin(), phis.end(), 0LL);
    for (ll p = 2; p <= M; p++)
        if (phis[p] == p)
            for (ll m = p; m <= M; m += p) phis[m] -= phis[m] / p;
    vector<ll> totients, sums;
    for (ll m = 1; m <= M; m++)
        if (phis[m] <= V) totients.push_back(phis[m]);
    sort(totients.begin(), totients.end());
    check_list(7614, totients);
    check_function(14197, V, [&](ll n) -> Num { return count(totients.begin(), totients.end(), n); });
    for (ll m = 1; m <= 3000; m++)
        if (sigma(m) <= 3000) sums.push_back(sigma(m));
    sort(sums.begin(), sums.end());
    check_list(7609, sums);
}

static void test_least() {
    check_function(15808, 40, [](ll n) -> Num {
        for (ll k = 1;; k++)
            if (sigma(k) % (phi(k) + n) == 0) return k;
    });
    check_function(15971, 60, [](ll n) -> Num {
        for (ll k = 1;; k++)
            if (sigma(k) % phi(k + n) == 0) return k;
    });
    check_function(15975, 40, [](ll n) -> Num {
        auto power_of = [](ll k, ll base) {
            for (ll q = 1; q <= k; q *= base)
                if (q == k) return true;
            return false;
        };
        for (ll k = n + 1;; k++) {
            __int128 result = 1;
            for (ll i = 0, b = n % k; k >> i; i++, b = (ll)((__int128)b * b % k))
                if (k >> i & 1) result = result * b % k;
            if (result != k - 1 || power_of(k, n + 1)) continue;
            bool excluded = false;
            for (ll p : primes_of(n + 1)) excluded = excluded || power_of(k, p);
            if (!excluded) return k;
        }
    });
}

// A005934, by factoring every number up to a bound with a table of least prime factors
static void test_highly_powerful() {
    const ll BOUND = 5000000;
    vector<ll> least(BOUND + 1);
    for (ll p = 2; p <= BOUND; p++)
        if (!least[p])
            for (ll m = p; m <= BOUND; m += p)
                if (!least[m]) least[m] = p;
    ll record = 0;
    vector<ll> found;
    for (ll m = 1; m <= BOUND; m++) {
        ll product = 1;
        for (ll rest = m; rest > 1;) {
            const ll p = least[rest];
            ll e = 0;
            for (; rest % p == 0; rest /= p) e++;
            product *= e;
        }
        if (product > record) record = product, found.push_back(m);
    }
    check_list(5934, found);
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_formulas, test_formulas_2,      test_pairs, test_functions,
                                   test_recursions, test_words,         test_divisor_orders, test_sets,
                                   test_values_with_repeats, test_least, test_highly_powerful};
    return run_part(tests, argc, argv);
}
