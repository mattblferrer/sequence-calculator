// The sequences about the periods of sqrt(n), compared with periods from the decimal places of the root, further than most
// terms in the OEIS go.

#include <map>
#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"
#include "num/real.hpp"

using Terms = vector<ll>;

static bool square(ll n) {
    ll root = 0;
    while (root * root < n) root++;
    return root * root == n;
}

// The terms of (p + sqrt(d)) / q from the places of sqrt(d), one division at a time, as long as they are certain. The
// periods for small numbers have less than 100 terms.
static Terms terms_from_places(ll p, ll q, ll d) {
    static const BigInt many = big_pow(10, 500, no_limits), few = big_pow(10, 220, no_limits);
    const BigInt &one = d < 3000 ? few : many;
    const BigInt root = big_root(one * one * d, 2, no_limits);
    BigInt a = one * p + root, b = one * q, c = a + BigInt(1), e = b;
    Terms terms;
    while (!b.is_zero() && !e.is_zero() && a / b == c / e) {
        const BigInt quotient = a / b;
        terms.push_back(quotient.to_ll());
        a = exchange(b, a - quotient * b);
        c = exchange(e, c - quotient * e);
    }
    return terms;
}

// The first period length that fits all of the terms after some of the first ones. None for a square.
static Terms repeating_part(const Terms &terms, size_t from) {
    for (size_t length = 1; from + 2 * length <= terms.size(); length++) {
        bool fits = true;
        for (size_t i = from; fits && i + length < terms.size(); i++) fits = terms[i] == terms[i + length];
        if (fits) return Terms(terms.begin() + (ll)from, terms.begin() + (ll)(from + length));
    }
    return {};
}

static const Terms &period(ll n) {
    static map<ll, Terms> known;
    const auto [place, is_new] = known.try_emplace(n);
    if (is_new && !square(n)) place->second = repeating_part(terms_from_places(0, 1, n), 1);
    return place->second;
}
static ll length(ll n) { return (ll)period(n).size(); }
static ll total(const Terms &terms) { return accumulate(terms.begin(), terms.end(), 0LL); }
static ll amount(ll n, ll value) { return (ll)count(period(n).begin(), period(n).end(), value); }
static ll different(ll n) { return (ll)set<ll>(period(n).begin(), period(n).end()).size(); }

static Terms half_period(ll n) { return square(n) ? Terms() : repeating_part(terms_from_places(1, 2, n), 6); }  // (1 + sqrt(n)) / 2

static vector<ll> numbers_where(ll last, const function<bool(ll n)> &belongs) {
    vector<ll> found;
    for (ll n = 1; n <= last; n++)
        if (belongs(n)) found.push_back(n);
    return found;
}
static const vector<ll> NONSQUARES = numbers_where(1500, [](ll n) { return !square(n); });
static const vector<ll> PRIMES = numbers_where(2500, prime);
static const vector<ll> SQUAREFREE = numbers_where(1500, [](ll n) {
    const vector<ll> factors = prime_factors_of(n);
    return ranges::adjacent_find(factors) == factors.end();
});

static void over(int id, const vector<ll> &values, const function<Num(ll n)> &f) {
    vector<Num> expected;
    for (ll n : values) expected.push_back(f(n));
    check_terms(id, expected);
}

static void test_lengths() {
    check_function(3285, 1500, length);
    check_function(97853, 500, [](ll n) { return max(length(n), 1LL); });
    check_function(67280, 500, [](ll n) { return length(n) + 1; });
    over(13943, NONSQUARES, length);
    over(35015, {SQUAREFREE.begin() + 1, SQUAREFREE.end()}, length);
    over(54269, PRIMES, length);
    check_function(59853, 60, [](ll n) { return length(n * n + 3); });
    check_function(59854, 60, [](ll n) { return length(n * n + 5); });
    over(267857, numbers_where(1500, [](ll n) { return !square(n) && n % 4 < 2; }), length);
    for (const auto &[id, m] : vector<pair<int, ll>>{{64848, 2}, {64849, 3}, {64850, 5}, {64851, 6}, {64860, 7}, {64862, 10}, {64863, 11},
             {64864, 13}, {64887, 14}, {64897, 15}, {64912, 17}, {64913, 19}, {64925, 21}, {64926, 22}, {64927, 23}})
        check_function(id, 40, [m = m](ll n) { return length(m * n * n); });
}

static void test_statistics() {
    check_function(10340, 1200, [](ll n) { return total(period(n)); });
    check_function(10341, 1200, [](ll n) { return period(n).empty() ? 0 : total(period(n)) - period(n).back(); });
    over(13944, NONSQUARES, [](ll n) { return total(period(n)); });
    check_function(28832, 1200, different);
    check_function(28833, 1200, [](ll n) { return length(n) - different(n); });
    check_function(96492, 500, [](ll n) { return max(different(n), 1LL); });
    over(160520, NONSQUARES, different);
    over(96495, PRIMES, different);
    auto prime_terms = [](ll n) {
        const set<ll> values(period(n).begin(), period(n).end());
        return (ll)count_if(values.begin(), values.end(), prime);
    };
    check_function(96493, 1000, prime_terms);
    over(96496, PRIMES, prime_terms);
    over(99725, NONSQUARES, [](ll n) { return amount(n, 1); });
    over(31424, NONSQUARES, [](ll n) { return ranges::min(period(n)); });
    check_function(276689, 1000, [](ll n) { return period(n).empty() ? 0 : ranges::min(period(n)); });
    check_function(77633, 12, [](ll n) {
        ll common = 1;
        for (ll a : period((1LL << n) - 1)) common = lcm(common, a);
        return common;
    });
}

static void test_halves() {
    auto half_length = [](ll n) { return (ll)half_period(n).size(); };
    check_function(146326, 1200, half_length);
    over(146478, PRIMES, half_length);
    over(107356, {SQUAREFREE.begin() + 1, SQUAREFREE.end()}, half_length);
    check_function(8783, 400, [=](ll n) { return half_length(4 * n + 1); });
    over(77427, numbers_where(1500, [](ll n) { return n % 4 == 1 && !square(n); }), half_length);
    check_search(77426, 2, 1200, [=](ll n) { return half_length(n) % 2 == 1; });
    check_function(290013, 60, [](ll n) { return (ll)repeating_part(terms_from_places(n, 2 * n * n, 5 * n * n), 25).size(); });
}

static void test_largest() {
    auto from_period = [](ll n) { return period(n).empty() ? 0 : ranges::max(period(n)); };
    check_function(308720, 1200, from_period);
    check_function(96491, 1200, [=](ll n) { return square(n) ? isqrt(n) : from_period(n); });
    over(96494, PRIMES, from_period);
    check_function(77624, 14, [=](ll n) { return from_period((1LL << n) + 1); });
    check_function(77626, 9, [=](ll n) { return from_period(big_pow(3, n, no_limits).to_ll() + 1); });
    check_function(77627, 9, [=](ll n) { return from_period(big_pow(3, n, no_limits).to_ll() - 1); });
}

static void test_searches() {
    auto middle = [](ll n) { return length(n) % 2 == 0 && length(n) ? period(n)[length(n) / 2 - 1] : -1; };
    check_search(10335, 2, 3000, [=](ll n) { return middle(n) == isqrt(n); });
    check_search(13657, 2, 1500, [](ll n) {
        bool pair = false;
        for (ll i = 1; i < length(n); i++) pair |= period(n)[i] == 1 && period(n)[i - 1] == 1;
        return amount(n, 1) > 1 && !pair;
    });
    check_search(65114, 2, 1500, [](ll n) { return !period(n).empty() && square(total(period(n))); });
    // x^2 - n y^2 = -1 or -4, with y from 1 on: none up to a bound if the period is even
    check_search(87642, 1, 1200, [](ll n) {
        return n > 1 && ranges::binary_search(SQUAREFREE, n) && length(n) % 2 == 0;
    });
    for (ll n : SQUAREFREE) {
        bool solved = false;
        for (ll y = 1; y <= 300; y++) solved |= square(n * y * y - 4) && n * y * y > 4;
        if (solved) CHECK(length(n) % 2 == 1);
    }
    check_search(345475, 2, 1500, [](ll n) {
        for (ll i = 1; i < length(n); i++)
            if (period(n)[i] < period(n)[i - 1]) return false;
        return length(n) > 0;
    });
    check_search(31425, 2, 1500, [](ll n) { return amount(n, 1) > 0; });
    check_search(31434, 2, 3000, [](ll n) { return !period(n).empty() && ranges::min(period(n)) == 10; });
}

// The first number for each value from "first" on, up to the first value that isn't there below a bound
static vector<Num> firsts(ll first, ll step, const vector<ll> &candidates, const function<ll(ll n)> &f) {
    map<ll, ll> found;
    for (ll n : candidates) found.try_emplace(f(n), n);
    vector<Num> terms;
    for (ll value = first; found.contains(value); value += step) terms.push_back(found[value]);
    return terms;
}

static void test_firsts() {
    const vector<ll> all = numbers_where(2500, [](ll) { return true; });
    auto half_length = [](ll n) { return (ll)half_period(n).size(); };
    check_terms(62769, firsts(1, 2, all, length));
    check_terms(240072, firsts(2, 2, all, length));
    check_terms(59800, firsts(1, 1, PRIMES, length));
    check_terms(146343, firsts(1, 1, all, half_length));
    check_terms(146363, firsts(1, 1, PRIMES, half_length));
    check_terms(65115, firsts(2, 1, all, [](ll n) { return total(period(n)); }));
    check_terms(338284, firsts(1, 1, all, [](ll n) { return period(n).empty() ? 0 : length(n) == 1 ? period(n)[0] : period(n)[1]; }));
    check_terms(206582, firsts(0, 1, NONSQUARES, [](ll n) { return amount(n, 2); }));
    check_terms(206583, firsts(0, 1, NONSQUARES, [](ll n) { return amount(n, 3); }));
    check_terms(206584, firsts(0, 1, NONSQUARES, [](ll n) { return amount(n, 4); }));
    map<ll, ll> seen;
    check_function(338629, 1000, [&](ll n) { return seen[length(n)]++; });
}

// The least root that gives a period with these terms, by trying all up to a bound
static void test_given_terms() {
    static constexpr ll BOUND = 6000;
    auto first_with = [](const function<bool(const Terms &terms)> &fits) {
        for (ll n = 2; n <= BOUND; n++)
            if (fits(period(n))) return n;
        return 0LL;
    };
    for (ll count = 1; count <= 12; count++) {
        const ll n = first_with([&](const Terms &terms) {
            return (ll)terms.size() == count + 1 && terms.back() != 1 && std::count(terms.begin(), terms.end() - 1, 1) == count;
        });
        const Num found = term(71296, count);
        CHECK(n ? found == Num(n) : found.is_zero() || found > Num(BOUND));
        CHECK_EQUAL(found.is_zero(), count % 3 == 2);
    }
    for (ll most = 1; most <= 12; most++) {
        Terms wanted;
        for (ll i = 1 - most; i < most; i++) wanted.push_back(most - abs(i));
        const ll n = first_with([&](const Terms &terms) { return terms.size() == wanted.size() + 1 && equal(wanted.begin(), wanted.end(), terms.begin()); });
        CHECK(n ? term(351139, most) == Num(n) : term(351139, most) > Num(BOUND));
    }
    // and large ones: the places of the root begin with that period, twice
    for (ll count : {15, 30, 60}) {
        const BigInt n = term(71296, count).to_big(), scale = big_pow(10, 200, no_limits);
        const BigInt root = big_root(n * scale * scale, 2, no_limits);
        const vector<Num> terms = continued_fraction(root, scale, no_limits);
        for (ll i = 1; i <= 2 * (count + 1); i++) CHECK(terms[i] == (i % (count + 1) ? Num(1) : terms[0] * 2));
    }
    for (ll ones = 1; ones <= 12; ones++) {  // at the start of the period
        auto starts = [](const Terms &terms) { return ranges::find_if(terms, [](ll a) { return a != 1; }) - terms.begin(); };
        const ll n = first_with([&](const Terms &terms) { return starts(terms) >= ones; });
        CHECK(n ? term(309666, ones + 1) == Num(n) : term(309666, ones + 1) > Num(BOUND));
        ll p = 0;
        for (ll candidate : PRIMES)
            if (!p && starts(period(candidate)) == ones && amount(candidate, 1) >= ones) p = candidate;
        CHECK(p ? term(307453, ones) == Num(p) : term(307453, ones) > Num(PRIMES.back()));
    }
}

static void test_tables() {
    vector<Num> with_first, without;
    for (ll n = 1; n <= 700; n++) {
        with_first.push_back(isqrt(n));
        with_first.insert(with_first.end(), period(n).begin(), period(n).end());
        without.insert(without.end(), period(n).begin(), period(n).end());
    }
    with_first.resize(3000), without.resize(3000);
    CHECK(find_native(240071)->list(3000, no_limits) == with_first);
    CHECK(find_native(121339)->list(3001, no_limits) == without);
    over(67614, PRIMES, [](ll p) { return period(p)[0]; });
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_lengths, test_statistics, test_halves, test_largest, test_searches, test_firsts, test_given_terms,
                                   test_tables};
    return run_part(tests, argc, argv);
}
