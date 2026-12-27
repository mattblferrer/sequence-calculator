// The sequences about the continued fractions of rational numbers, compared with exact calculations, one
// division at a time.

#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"

struct Quotient {
    BigInt top, bottom;
};

static vector<Num> terms_of(BigInt a, BigInt b) {
    vector<Num> terms;
    while (!b.is_zero()) {
        terms.push_back(a / b);
        BigInt rest = a % b;
        a = std::move(b);
        b = std::move(rest);
    }
    return terms;
}
static vector<ll> terms_of(ll a, ll b) {
    vector<ll> terms;
    for (; b != 0; tie(a, b) = make_pair(b, a % b)) terms.push_back(a / b);
    return terms;
}
static ll length(ll a, ll b) { return (ll)terms_of(a, b).size(); }
static ll total(ll a, ll b) {
    const vector<ll> terms = terms_of(a, b);
    return accumulate(terms.begin(), terms.end(), 0LL);
}

using Terms = vector<Num>;
static Num term_count(const Terms &terms) { return (ll)terms.size(); }
static Num term_sum(const Terms &terms) { return accumulate(terms.begin(), terms.end(), Num(0)); }
static Num largest(const Terms &terms) { return ranges::max(terms); }
static Num last(const Terms &terms) { return terms.back(); }
static Num ones(const Terms &terms) { return (ll)ranges::count(terms, Num(1)); }

// Compares several sequences about the same fractions, for n = first to last
using Statistic = function<Num(const Terms &terms)>;
static void compare(ll first, ll last_n, const function<Quotient(ll n)> &fraction, const vector<pair<int, Statistic>> &sequences) {
    vector<vector<Num>> expected(sequences.size());
    for (ll n = first; n <= last_n; n++) {
        const auto [top, bottom] = fraction(n);
        const Terms terms = terms_of(top, bottom);
        for (size_t i = 0; i < sequences.size(); i++)
            if (n >= find_native(sequences[i].first)->offset) expected[i].push_back(sequences[i].second(terms));
    }
    for (size_t i = 0; i < sequences.size(); i++) check_terms(sequences[i].first, expected[i]);
}

// The sum of sign(k) / denominator(k), over the product of all denominators
static function<Quotient(ll n)> sum_of(ll first, const function<BigInt(ll k)> &denominator, const function<ll(ll k)> &sign = [](ll) { return 1; }) {
    return [=](ll n) {
        Quotient sum{0, 1};
        for (ll k = first; k <= n; k++) {
            const BigInt d = denominator(k);
            sum = {sum.top * d + sum.bottom * sign(k), sum.bottom * d};
        }
        return sum;
    };
}
static BigInt product_up_to(ll n) {
    BigInt product = 1;
    for (ll k = 2; k <= n; k++) product *= k;
    return product;
}

static void test_sums() {
    compare(1, 250, sum_of(1, [](ll k) { return k; }),
            {{55573, term_count}, {58027, term_sum}, {70266, largest}, {139036, ones}, {110020, last}, {103187, [](const Terms &terms) { return terms.size() > 1 ? terms[1] : Num(0); }},
             {111047, [](const Terms &terms) { return accumulate(terms.begin(), terms.end(), Num(1), multiplies<Num>()); }}});
    compare(1, 200, sum_of(1, [](ll k) { return k; }, [](ll k) { return k % 2 ? 1 : -1; }), {{373893, [](const Terms &terms) { return term_count(terms) - 1; }}});
    compare(0, 200, sum_of(0, [](ll k) { return 2 * k + 1; }, [](ll k) { return k % 2 ? -1 : 1; }), {{70154, term_count}});
    compare(1, 150, sum_of(1, [](ll k) { return k * k; }), {{70985, term_count}, {61145, term_sum}});
    compare(1, 120, sum_of(1, [](ll k) { return k * k * k; }), {{70986, term_count}});
    compare(1, 120, sum_of(1, [](ll k) { return k * k * k * k; }), {{70987, term_count}});
    compare(0, 60, sum_of(0, product_up_to), {{58299, term_sum}});
    compare(1, 60, sum_of(1, product_up_to), {{71528, ones}});
    vector<ll> primes = {0};
    for (ll p = 2; primes.size() <= 150; p++)
        if (prime(p)) primes.push_back(p);
    compare(1, 150, sum_of(1, [=](ll k) { return primes[k]; }), {{58028, term_sum}, {353299, term_count}});
}

static void test_powers() {
    auto power = [](ll a, ll n) { return big_pow(a, n, no_limits); };
    compare(1, 200, [=](ll n) { return Quotient{power(n + 1, n), power(n, n)}; },
            {{71597, term_sum}, {71599, [](const Terms &terms) { return accumulate(terms.begin(), terms.end(), Num(1), multiplies<Num>()); }}});
    compare(1, 400, [=](ll n) { return Quotient{power(3, n), power(2, n)}; },
            {{71315, [](const Terms &terms) { return term_count(terms) - 1; }}, {71316, [](const Terms &terms) { return term_sum(terms) - terms[0]; }},
             {71353, [](const Terms &terms) { return terms[1]; }}, {71915, [](const Terms &terms) { return ones(terms) - (terms[0] == Num(1)); }}});
    vector<BigInt> fibonacci = {0, 1};
    while (fibonacci.size() < 250) fibonacci.push_back(fibonacci.back() + fibonacci[fibonacci.size() - 2]);
    auto fifth = [](const BigInt &x) { return x * x * x * x * x; };
    compare(1, 150, [=](ll n) { return Quotient{fifth(fibonacci[n + 1]), fifth(fibonacci[n])}; },
            {{113506, largest}, {213809, [](const Terms &terms) { return (ll)(ranges::max_element(terms) - terms.begin()) + 1; }}});
    compare(1, 200, [](ll n) {
        Quotient ratio{1, 1};
        for (ll k = n; k > 1; k -= 2) ratio.top *= k;
        for (ll k = n - 1; k > 1; k -= 2) ratio.bottom *= k;
        return ratio;
    }, {{58314, term_sum}});
}

static void test_bernoulli() {
    // B(m) = 1 - sum of binomial(m, k) B(k) / (m - k + 1) for k < m, with B(1) = 1/2
    vector<Quotient> numbers;
    for (ll m = 0; m <= 90; m++) {
        Quotient b{1, 1};
        const vector<BigInt> row = pascal_row((int)m);
        for (ll k = 0; k < m; k++) {
            b = {b.top * numbers[k].bottom * (m - k + 1) - row[k] * numbers[k].top * b.bottom, b.bottom * numbers[k].bottom * (m - k + 1)};
            const BigInt common = big_gcd(b.top, b.bottom, no_limits);
            b = {b.top / common, b.bottom / common};
        }
        numbers.push_back(b);
    }
    compare(0, 90, [&](ll n) { return Quotient{numbers[n].top.abs_val(), numbers[n].bottom}; }, {{138703, term_sum}});
    compare(0, 45, [&](ll n) { return Quotient{numbers[2 * n].top.abs_val(), numbers[2 * n].bottom}; }, {{138706, term_sum}});
}

static void test_small_fractions() {
    auto divisor_sum = [](ll n) { return divisor_total(n, [](ll d) { return d; }); };
    check_function(71862, 400, [=](ll n) { return length(divisor_sum(n), n); });
    check_function(342866, 400, [](ll n) {
        ll phi = 0;
        for (ll k = 1; k <= n; k++) phi += gcd(k, n) == 1;
        return length(phi, n);
    });
    check_function(349474, 400, [=](ll n) { return length(n * (ll)divisors_of(n).size(), divisor_sum(n)); });
    vector<ll> primes = {0};
    for (ll p = 2; primes.size() <= 401; p++)
        if (prime(p)) primes.push_back(p);
    check_function(71866, 400, [&](ll n) { return length(primes[n + 1], primes[n]); });
    check_function(112768, 400, [&](ll n) { return total(primes[n + 1], primes[n]); });
    check_function(107898, 400, [&](ll n) { return length(n, primes[n]); });
    check_function(107901, 400, [&](ll n) { return length(primes[n], n); });
    check_function(107900, 400, [&](ll n) { return total(primes[n], n); });
    check_function(107918, 400, [&](ll n) { return length(2 * n * primes[n], n + primes[n]); });
    check_function(107919, 400, [&](ll n) { return total(2 * n * primes[n], n + primes[n]); });
}

static void test_all_fractions() {
    auto with_split_end = [](vector<ll> terms) {
        if (terms.back() > 1) terms.back()--, terms.push_back(1);
        return terms;
    };
    auto best = [](ll n, const function<ll(ll k)> &f) {  // {least f(k), the first such k} for k < n without a common factor
        pair<ll, ll> found{LLONG_MAX, 0};
        for (ll k = 1; k < n; k++)
            if (gcd(k, n) == 1) found = min(found, {f(k), k});
        return found;
    };
    auto greatest = [](ll k, ll n) { return ranges::max(terms_of(k, n)); };
    check_function(141822, 300, [&](ll n) { return best(n, [&](ll k) { return greatest(k, n); }).first; });
    check_function(141821, 300, [&](ll n) { return best(n, [&](ll k) { return greatest(k, n); }).second; });
    check_function(6839, 300, [&](ll n) {
        return n == 1 ? 1 : best(n, [&](ll k) { return ranges::max(with_split_end(terms_of(k, n))); }).first;
    });
    check_function(82408, 300, [&](ll n) {
        for (ll k = 1;; k++)
            if (greatest(n, k) <= 2) return k;
    });
    auto longest = [](ll n) {
        tuple<ll, ll, ll> found{0, 0, 0};  // length, first, count
        auto &[most, first, count] = found;
        for (ll k = 1; k <= n; k++) {
            if (length(n, k) > most) most = length(n, k), first = k, count = 0;
            count += length(n, k) == most;
        }
        return found;
    };
    check_function(71647, 300, [&](ll n) { return get<0>(longest(n)); });
    check_function(84242, 300, [&](ll n) { return get<1>(longest(n)); });
    check_function(89641, 300, [&](ll n) { return get<2>(longest(n)); });
    auto palindromes = [&](ll n, size_t parity) {
        ll count = 0;
        for (ll k = 1; k <= n; k++)
            for (const vector<ll> &terms : set<vector<ll>>{terms_of(n, k), with_split_end(terms_of(n, k))})
                count += terms.size() % 2 == parity && equal(terms.begin(), terms.end(), terms.rbegin());
        return count;
    };
    check_function(92089, 300, [&](ll n) { return palindromes(n, 1); });
    check_function(92147, 300, [&](ll n) { return palindromes(n, 0); });
    check_function(336090, 200, [](ll n) {
        ll count = 0;
        for (ll k = 1; k <= n; k++) count += length(n * n, k * k) == 2 * length(n, k);
        return count;
    });
    vector<Num> table;
    for (ll diagonal = 1; diagonal <= 40; diagonal++)
        for (ll k = 1; k <= diagonal; k++) table.push_back(total((diagonal + 1 - k) % k, k));
    check_terms(332342, table);
}

static void test_with_unit_fraction() {  // the bound for m, by going a lot further
    for (ll n = 1; n <= 40; n++) {
        ll most = 0, first = 0;
        for (ll m = 1; m <= 12 * n * n + 200; m++)
            if (length(m + n, n * m) > most) most = length(m + n, n * m), first = m;
        CHECK(term(91942, n) == Num(most));
        CHECK(term(91941, n) == Num(first));
    }
    for (ll n = 1, a = 1; a <= 8; a++)
        for (ll b = 1; b <= a; b++, n++) {
            ll most = 0, first = 0;
            for (ll m = 1; m <= 12 * a * a * b * b + 200; m++)
                if (const ll now = length((a + b) * m + a * b, a * b * m); now > most) most = now, first = m;
            CHECK(term(91944, n) == Num(most));
            CHECK(term(91943, n) == Num(first));
        }
}

// n [n; k, ..., k, n] = [x; ..., x], with the smallest number of k's
static void test_repeats() {
    auto repeats = [](ll n, ll k) {
        BigInt p = n, before_p = 1, q = 1, before_q = 0;
        for (ll m = 1;; m++) {
            before_p = exchange(p, p * k + before_p);
            before_q = exchange(q, q * k + before_q);
            const vector<Num> terms = terms_of((p * n + before_p) * n, q * n + before_q);
            if (terms.size() > 1 && terms.front() == terms.back()) return m;
        }
    };
    for (const auto &[k, id, fixed] : vector<tuple<ll, int, int>>{{1, 213648, 0}, {2, 262212, 213891}, {3, 262213, 213892}, {5, 262215, 213894},
             {6, 262216, 213895}, {7, 262217, 213896}, {8, 262218, 213897}, {9, 262219, 213898}, {11, 213900, 0}, {12, 262211, 261311}}) {
        check_function(id, 110, [=, k = k](ll n) { return repeats(n, k); });
        if (fixed) check_search(fixed, 2, 110, [=, k = k](ll n) { return repeats(n, k) == n; });
    }
    check_function(262214, 110, [=](ll n) { return repeats(n, 4); });
    check_function(262220, 110, [=](ll n) { return repeats(n, 10); });
}

static void test_zeta_terms() {  // 1/2^n + 1/3^n + ... is between the sum up to 1/300^n, and that plus an integral
    for (ll n = 8; n <= 60; n++) {
        const BigInt one = big_pow(10, 200, no_limits);
        BigInt sum;
        for (ll k = 2; k <= 300; k++) sum += one / big_pow(k, n, no_limits);
        const Num low = one / (sum + BigInt(300) + one / (big_pow(300, n - 1, no_limits) * (n - 1))), high = one / sum;
        CHECK(term(13697, n) >= low && term(13697, n) <= high);
        if (n >= 12) CHECK(low == high);
    }
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_sums, test_powers, test_bernoulli, test_small_fractions, test_all_fractions, test_with_unit_fraction,
                                   test_repeats, test_zeta_terms};
    return run_part(tests, argc, argv);
}
