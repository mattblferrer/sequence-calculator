// The sequences of value_sequences.cpp, against direct calculations from their definitions, further than the OEIS entries
// go, or against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_value_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <cmath>
#include <complex>
#include <map>
#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

vector<Num> list_of(int id, ll last) { return find_native(id)->list(last, no_limits); }

// From the number of ways for each m up to a bound: for c = 1, 2, ..., the least m with exactly c ways, as long as there is
// one, or with at least c ways. Both are certain, as all smaller m are there.
vector<Num> least_with_exactly(const vector<ll> &ways) {
    map<ll, ll> least;
    for (ll m = (ll)ways.size() - 1; m >= 0; m--) least[ways[(size_t)m]] = m;
    vector<Num> found;
    for (ll c = 1; least.count(c); c++) found.push_back(least[c]);
    return found;
}

vector<Num> least_with_at_least(const vector<ll> &ways) {
    vector<Num> found;
    for (ll m = 0; m < (ll)ways.size(); m++)
        while ((ll)found.size() < ways[(size_t)m]) found.push_back(m);
    return found;
}

// the smallest prime factor of each number up to the bound
vector<ll> smallest_factors(ll bound) {
    vector<ll> smallest((size_t)bound + 1, 0);
    for (ll p = 2; p <= bound; p++)
        if (!smallest[(size_t)p])
            for (ll k = p; k <= bound; k += p)
                if (!smallest[(size_t)k]) smallest[(size_t)k] = p;
    return smallest;
}

// ---- sums of squares ----

void test_two_squares() {
    const ll bound = 3000000;
    vector<ll> ways((size_t)bound + 1);
    for (ll x = 0; 2 * x * x <= bound; x++)
        for (ll y = x; x * x + y * y <= bound; y++) ways[(size_t)(x * x + y * y)]++;
    const vector<Num> exactly = least_with_exactly(ways), at_least = least_with_at_least(ways);
    CHECK(exactly.size() >= 12 && at_least.size() >= 18);
    check_terms(446, exactly);
    check_terms(448, at_least);
    // further: the terms up to 10^13 have that many ways, counted one by one
    const auto ways_of = [](ll m) {
        ll count = 0;
        for (ll x = 0; 2 * x * x <= m; x++) count += isqrt(m - x * x) * isqrt(m - x * x) == m - x * x;
        return count;
    };
    int counted = 0;
    for (ll n = 1; n <= 60; n++) {
        if (const Num exact = term(446, n); exact < Num(10000000000000)) CHECK_EQUAL(ways_of(exact.small()), n), counted++;
        if (const Num least = term(448, n); least < Num(10000000000000)) CHECK(ways_of(least.small()) >= n), counted++;
    }
    CHECK(counted > 50);

    // fewest squares, from the definition, further than the b-file goes
    const ll last = 60000;
    vector<int> fewest((size_t)last + 1, 0);
    for (ll m = 1; m <= last; m++) {
        int least = INT_MAX;
        for (ll k = 1; k * k <= m; k++) least = min(least, fewest[(size_t)(m - k * k)] + 1);
        fewest[(size_t)m] = least;
    }
    for (ll m = 0; m <= last; m++) CHECK_EQUAL(term(2828, m).to_string(), to_string(fewest[(size_t)m]));
    // 4 for 4^a (8 b + 7), at the end of the 64-bit numbers
    CHECK_EQUAL(term(2828, Num("9223372036854775807")).to_string(), "4");  // 2^63 - 1 = 7 mod 8
    CHECK_EQUAL(term(2828, Num("9223372030926249001")).to_string(), "1");  // 3037000499^2
}

void test_three_squares() {
    const ll bound = 1500000;
    vector<ll> ways((size_t)bound + 1);
    for (ll x = 0; 3 * x * x <= bound; x++)
        for (ll y = x; x * x + 2 * y * y <= bound; y++)
            for (ll z = y; x * x + y * y + z * z <= bound; z++) ways[(size_t)(x * x + y * y + z * z)]++;
    const vector<Num> expected = least_with_at_least(ways);
    CHECK(expected.size() > 300);  // the b-file has 200
    check_list(451, expected);
}

// the least number of positive k-th powers: at most 9 cubes, and only 23 and 239 need 9 (Wieferich, Kempner, Dickson);
// at most 19 4th powers, which 79, 159, 239, 319, 399, 479 and 559 need (Balasubramanian, Deshouillers and Dress)
void test_waring() {
    const vector<Num> cubes = list_of(2376, 1000000), fourth = list_of(2377, 1000000);
    vector<ll> nine, nineteen;
    for (ll n = 1; n <= 1000000; n++) {
        CHECK(cubes[(size_t)n - 1] <= Num(9) && fourth[(size_t)n - 1] <= Num(19));
        if (cubes[(size_t)n - 1] == Num(9)) nine.push_back(n);
        if (fourth[(size_t)n - 1] == Num(19)) nineteen.push_back(n);
    }
    CHECK(nine == vector<ll>({23, 239}));
    CHECK(nineteen == vector<ll>({79, 159, 239, 319, 399, 479, 559}));
    // from the definition, further than the b-files go
    const ll last = 30000;
    vector<int> three((size_t)last + 1, 0), four((size_t)last + 1, 0);
    for (ll m = 1; m <= last; m++) {
        three[(size_t)m] = four[(size_t)m] = INT_MAX;
        for (ll k = 1; k * k * k <= m; k++) three[(size_t)m] = min(three[(size_t)m], three[(size_t)(m - k * k * k)] + 1);
        for (ll k = 1; k * k * k * k <= m; k++) four[(size_t)m] = min(four[(size_t)m], four[(size_t)(m - k * k * k * k)] + 1);
        CHECK_EQUAL(cubes[(size_t)m - 1].to_string(), to_string(three[(size_t)m]));
        CHECK_EQUAL(fourth[(size_t)m - 1].to_string(), to_string(four[(size_t)m]));
    }
}

// ---- primes ----

void test_goldbach() {
    const ll bound = 200000;
    vector<char> is_odd_prime((size_t)bound + 1);
    vector<ll> odd_primes;
    for (ll p = 3; p <= bound; p++)
        if (prime(p)) is_odd_prime[(size_t)p] = 1, odd_primes.push_back(p);
    vector<ll> ways((size_t)bound / 2 + 1);
    for (size_t i = 0; i < odd_primes.size(); i++)
        for (size_t j = i; j < odd_primes.size() && odd_primes[i] + odd_primes[j] <= bound; j++)
            ways[(size_t)((odd_primes[i] + odd_primes[j]) / 2)]++;
    map<ll, ll> least;
    for (ll m = bound / 2; m >= 1; m--) least[ways[(size_t)m]] = 2 * m;
    vector<Num> expected{0};
    for (ll c = 1; least.count(c); c++) expected.push_back(least[c]);
    CHECK(expected.size() > 300);
    check_list(1172, expected);
    // further: the terms after the b-file have exactly n ways
    const vector<Num> listed = list_of(1172, 10200);
    for (ll n = 10001; n <= 10200; n += 7) {
        const ll even = listed[(size_t)n].small();
        ll count = 0;
        for (ll p : primes_up_to(even / 2, no_limits)) count += p > 2 && prime(even - p);
        CHECK_EQUAL(count, n);
    }
}

// the product of q / (q - 1) over the primes from prime(n) to p, exactly
void test_products_above_2() {
    vector<ll> primes;
    for (ll p = 2; primes.size() < 100000; p++)
        if (prime(p)) primes.push_back(p);
    vector<Num> last, count;
    for (size_t i = 0; i < 70; i++) {
        BigInt top = 1, bottom = 1;
        size_t j = i;
        for (;; j++) {
            top *= primes[j], bottom *= primes[j] - 1;
            if (top > bottom * BigInt(2)) break;
        }
        last.push_back(primes[j]), count.push_back((ll)(j - i + 1));
    }
    check_list(1275, last);
    check_list(1276, count);
}

void test_square_roots_of_minus_1() {
    vector<Num> expected;
    for (ll p = 5; expected.size() < 3000; p += 4)
        if (prime(p)) {
            ll x = 1;
            while (x * x % p != p - 1) x++;
            expected.push_back(x);
        }
    check_list(2314, expected);
    // further: a solution, and the smaller one
    const vector<Num> listed = list_of(2314, 1000000);
    ll n = 0;
    for (ll p = 5; n < 1000000; p += 4)
        if (prime(p) && ++n % 997 == 0) {
            const ll x = listed[(size_t)n - 1].small();
            CHECK((i128)x * x % p == p - 1 && 2 * x < p);
        }
}

// Liouville's lambda(k) = (-1)^Omega(k), from factoring each k
void test_liouville() {
    const ll bound = 3000000;
    const vector<ll> smallest = smallest_factors(bound);
    vector<int> omega((size_t)bound + 1, 0);  // with repeats
    vector<Num> expected{2};
    ll sum = 0;
    for (ll k = 1; k <= bound; k++) {
        if (k > 1) omega[(size_t)k] = omega[(size_t)(k / smallest[(size_t)k])] + 1;
        sum += omega[(size_t)k] % 2 ? -1 : 1;
        if (-sum == (ll)expected.size()) expected.push_back(k);
    }
    CHECK(expected.size() > 200);
    check_list(2053, expected);
}

// ---- least numbers with a value ----

void test_inverse_phi_and_sigma() {
    const ll bound = 2000000, values = bound / 7;
    const vector<ll> smallest = smallest_factors(bound);
    map<ll, ll> phi_least, sigma_least;
    for (ll k = bound; k >= 1; k--) {
        ll phi = 1, sigma = 1;
        for (ll rest = k; rest > 1;) {
            const ll p = smallest[(size_t)rest];
            ll power = 1;
            while (rest % p == 0) rest /= p, power *= p;
            phi *= power / p * (p - 1);
            sigma *= (power * p - 1) / (p - 1);
        }
        if (phi <= values) phi_least[phi] = k;  // all k with phi(k) <= values are below 7 values
        if (sigma <= bound) sigma_least[sigma] = k;
    }
    vector<Num> phi_expected, sigma_expected;
    for (auto [value, k] : phi_least) phi_expected.push_back(k);
    for (auto [value, k] : sigma_least) sigma_expected.push_back(k);
    CHECK(phi_expected.size() > 10000 && sigma_expected.size() > 10000);  // further than the b-files
    phi_expected.resize(min<size_t>(phi_expected.size(), 100000));
    sigma_expected.resize(min<size_t>(sigma_expected.size(), 100000));
    check_list(2181, phi_expected);
    check_list(2192, sigma_expected);
}

// ---- recurrences and iterations ----

// Ulam's rule from the definition: the next number with exactly one sum of two different earlier terms
vector<Num> ulam(ll first, ll second, size_t count) {
    vector<ll> terms{first, second};
    set<ll> members{first, second};
    for (ll m = second + 1; terms.size() < count; m++) {
        int ways = 0;
        for (ll term : terms) {
            if (2 * term >= m) break;
            ways += members.count(m - term) > 0;
            if (ways > 1) break;
        }
        if (ways == 1) terms.push_back(m), members.insert(m);
    }
    return {terms.begin(), terms.end()};
}

void test_ulam() {
    check_list(1857, ulam(2, 3, 3000));
    check_list(2859, ulam(1, 3, 3000));
    // further: a term after the b-file has exactly one way, and the numbers between have another number
    const vector<Num> listed = list_of(1857, 12000);
    const set<Num> members(listed.begin(), listed.end());
    for (ll m = listed[11000].small(); m <= listed[11010].small(); m++) {
        int ways = 0;
        for (const Num &term : listed) {
            if (Num(2) * term >= Num(m)) break;
            ways += members.count(Num(m) - term) > 0;
        }
        CHECK_EQUAL(members.count(m) > 0, ways == 1);
    }
}

// a(n+1) = 1 + [..[[[n 3/2] 5/4] 7/6] ...], from the entry (Birkas Gyorgy), and a(n) ~ n^2 / pi
void test_tchoukaillon() {
    for (ll n = 1; n <= 700; n++) {
        ll x = n - 1;
        for (ll k = 1; x >= 2 * k; k++) x = x * (2 * k + 1) / (2 * k);
        CHECK_EQUAL(term(2491, n).to_string(), to_string(x + 1));
    }
    for (ll n : {100000, 1000000, 10000000}) {
        const double estimate = (double)n * (double)n / M_PI;
        CHECK(fabs((double)term(2491, n).small() - estimate) < (double)n);
    }
}

// problimes, with the product as a fraction in lowest terms
void test_problimes() {
    vector<Num> expected{2};
    BigInt top = 1, bottom = 1;
    for (int i = 1; i < 400; i++) {
        const ll last = expected.back().small();
        top *= last, bottom *= last - 1;
        const BigInt common = big_gcd(top, bottom, no_limits);
        top = top / common, bottom = bottom / common;
        expected.push_back(Num(top / bottom) + last);
    }
    check_list(3066, expected);
}

// the largest N with every k^n < N dividing N, from all N up to a bound
void test_divisible_below_root() {
    for (int n = 1; n <= 5; n++) {
        ll largest = 0;
        for (ll x = 1; x <= 3000000; x++) {
            bool all = true;
            for (ll k = 2; all && power(k, n) < x; k++) all = x % k == 0;
            if (all) largest = x;
        }
        CHECK_EQUAL(term(3102, n).to_string(), to_string(largest));
    }
}

// ---- harmonic numbers ----

void test_harmonic() {
    BigInt top = 0, bottom = 1;  // H(k) exactly
    vector<Num> expected{1};
    for (ll k = 1; expected.size() <= 10; k++) {
        top = top * BigInt(k) + bottom, bottom *= k;
        while (top > bottom * BigInt((ll)expected.size())) expected.push_back(k);
    }
    check_terms(2387, expected);  // a(10) = 12367
    // the ratio of terms tends to e, further than the b-file goes
    for (ll n : {100, 1000, 3000}) {
        const double log_ratio = (log10_abs(term(2387, n + 1).to_big()) - log10_abs(term(2387, n).to_big())) * log(10.0);
        CHECK(fabs(log_ratio - 1) < 1e-9);
    }
}

// ---- class numbers ----

// h- from the definition with complex numbers, for small p: 2p times the product of -B(1, chi)/2 over the odd chi
ll relative_class_number_directly(ll p) {
    ll g = 2;
    while (true) {
        ll x = 1, order = 0;
        do x = x * g % p, order++;
        while (x != 1);
        if (order == p - 1) break;
        g++;
    }
    vector<ll> index((size_t)p);
    for (ll i = 0, x = 1; i < p - 1; i++, x = x * g % p) index[(size_t)x] = i;
    complex<long double> product = 1;
    for (ll j = 1; j < p - 1; j += 2) {  // chi(g) = e^(2 pi i j / (p - 1)), odd for odd j
        complex<long double> sum = 0;
        for (ll a = 1; a < p; a++)
            sum += (long double)a * polar(1.0L, 2 * acosl(-1.0L) * (long double)(j * index[(size_t)a] % (p - 1)) / (long double)(p - 1));
        product *= -sum / (long double)p / 2.0L;
    }
    return llroundl(product.real() * 2 * (long double)p);
}

// Kummer's criterion: p divides h- exactly when p divides the numerator of some B(k), k = 2, 4, ..., p - 3. The B(k) mod p
// come from the sum over j <= k of binomial(k + 1, j) B(j) = 0, as no denominator up to B(p - 3) has p.
bool irregular(ll p) {
    vector<ll> factorial((size_t)p, 1), inverse((size_t)p, 1);
    for (ll i = 1; i < p; i++) factorial[(size_t)i] = factorial[(size_t)i - 1] * i % p;
    for (ll i = 0; i < p; i++) inverse[(size_t)i] = pow_mod(factorial[(size_t)i], p - 2, p);
    const auto binomial = [&](ll a, ll b) { return factorial[(size_t)a] * inverse[(size_t)b] % p * inverse[(size_t)(a - b)] % p; };
    vector<ll> bernoulli((size_t)p - 2, 0);
    bernoulli[0] = 1;
    for (ll k = 1; k <= p - 3; k++) {
        ll sum = 0;
        for (ll j = 0; j < k; j++) sum = (sum + binomial(k + 1, j) * bernoulli[(size_t)j]) % p;
        bernoulli[(size_t)k] = (p - sum) % p * pow_mod(k + 1, p - 2, p) % p;  // binomial(k + 1, k) = k + 1
        if (k % 2 == 0 && bernoulli[(size_t)k] == 0) return true;
    }
    return false;
}

void test_class_numbers() {
    for (ll n = 2; n <= 15; n++) {  // p = 3 to 47
        const ll p = nth_prime(n, no_limits).small();
        CHECK_EQUAL(term(927, n).to_string(), to_string(relative_class_number_directly(p)));
    }
    // further than the b-file: Kummer's criterion up to prime(125) = 691
    for (ll n = 2; n <= 125; n++) {
        const ll p = nth_prime(n, no_limits).small();
        CHECK_EQUAL((term(927, n) % Num(p)).is_zero(), irregular(p));
    }
    CHECK(irregular(37) && irregular(691) && !irregular(41));
}

// ---- fractions ----

// the least m where each pair of neighbors in the Farey fractions of order n has a k/m between them
void test_farey() {
    vector<Num> expected;
    for (ll n = 1; n <= 70; n++) {
        vector<pair<ll, ll>> fractions;  // a/b
        for (ll b = 1; b <= n; b++)
            for (ll a = 0; a <= b; a++)
                if (gcd(a, b) == 1) fractions.push_back({a, b});
        sort(fractions.begin(), fractions.end(), [](auto x, auto y) { return x.first * y.second < y.first * x.second; });
        for (ll m = expected.empty() ? 1 : expected.back().small();; m++) {
            bool all = true;
            for (size_t i = 0; all && i + 1 < fractions.size(); i++) {
                const auto [a, b] = fractions[i];
                const auto [c, d] = fractions[i + 1];
                const ll k = a * m / b + 1;  // the least k with k/m > a/b
                all = k * d < c * m;
            }
            if (all) {
                expected.push_back(m);
                break;
            }
        }
    }
    check_list(1000, expected);  // the entry has 53
}

}  // namespace

int main(int argc, char **argv) {
    return run_part({test_two_squares, test_three_squares, test_waring, test_goldbach, test_products_above_2,
                     test_square_roots_of_minus_1, test_liouville, test_inverse_phi_and_sigma, test_ulam, test_tchoukaillon,
                     test_problimes, test_divisible_below_root, test_harmonic, test_class_numbers, test_farey},
                    argc, argv);
}
