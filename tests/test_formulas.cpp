// The sequences of FM-1, formulas in n, against direct calculations from their definitions, further than the OEIS entries
// go, or against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_formulas [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native/reals.hpp"
#include "native/tools.hpp"
#include "native_checks.hpp"

// ---- slow but plain whole numbers ----

static BigInt fact(ll n) {
    BigInt result = 1;
    for (ll k = 2; k <= n; k++) result *= k;
    return result;
}

static BigInt choose(ll n, ll k) {
    if (k < 0 || n < 0 || k > n) return 0;
    BigInt result = 1;
    for (ll i = 0; i < k; i++) result = result * (n - i) / (i + 1);  // C(n, i + 1) = C(n, i) (n - i) / (i + 1)
    return result;
}

static BigInt power_of(ll base, ll exponent) {
    BigInt result = 1;
    for (ll i = 0; i < exponent; i++) result *= base;
    return result;
}

static ll isqrt_slow(ll n) {
    ll r = 0;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static ll floor_div(const BigInt &a, const BigInt &b) {  // b > 0, small result
    BigInt q = a / b;
    if (a.sign < 0 && q * b != a) q -= BigInt(1);
    return q.to_ll();
}

// ---- real numbers by plain series, with a bound on the error ----

// x 10^digits with an error of at most "error" units
struct Fixed {
    BigInt value;
    ll error;
};

static const ll DIGITS = 80;
static BigInt scale() { return power_of(10, DIGITS); }

// e^m for a whole m >= 0: the sum of m^k / k!. Each term is rounded down, and the rest is below the last term.
static Fixed exp_of(ll m, ll extra = 0) {
    const BigInt one = power_of(10, DIGITS + extra);
    BigInt sum, term = one;
    ll k = 0;
    for (; !term.is_zero() || k <= 2 * m; k++) {
        sum += term;
        term = term * m / (k + 1);
    }
    return {sum, k + 2};
}

// sin(m) and cos(m) for a whole m >= 0, by their Taylor series without reducing m. The terms grow to about e^m first, so
// it works with that many more digits.
static pair<Fixed, Fixed> sin_cos_of(ll m) {
    const ll extra = (ll)(m * 0.4343) + 10;
    const BigInt one = power_of(10, DIGITS + extra), drop = power_of(10, extra);
    BigInt sine, cosine, term = one;  // m^k / k!
    ll k = 0;
    for (; !term.is_zero() || k <= 2 * m; k++) {
        if (k % 4 == 0) cosine += term;
        if (k % 4 == 1) sine += term;
        if (k % 4 == 2) cosine -= term;
        if (k % 4 == 3) sine -= term;
        term = term * m / (k + 1);
    }
    return {{sine / drop, 2}, {cosine / drop, 2}};
}

// the floor of x / y for x and y with errors, if it is certain; y > 0
static optional<ll> certain_floor(const Fixed &x, const Fixed &y) {
    if (y.value <= BigInt(y.error)) return nullopt;
    const BigInt low_x = x.value - BigInt(x.error), high_x = x.value + BigInt(x.error);
    const BigInt low_y = y.value - BigInt(y.error), high_y = y.value + BigInt(y.error);
    // the quotient is between the four quotients of the ends
    ll low = LLONG_MAX, high = LLONG_MIN;
    for (const BigInt &a : {low_x, high_x})
        for (const BigInt &b : {low_y, high_y}) {
            low = min(low, floor_div(a, b));
            high = max(high, floor_div(a, b));
        }
    if (low != high) return nullopt;
    return low;
}

static Fixed exactly(ll v) { return {scale() * v, 0}; }
static Fixed add_fixed(const Fixed &a, const Fixed &b) { return {a.value + b.value, a.error + b.error}; }
static Fixed subtract_fixed(const Fixed &a, const Fixed &b) { return {a.value - b.value, a.error + b.error}; }
static Fixed half() { return {scale() / 2, 0}; }

static void check_real(int id, ll last, const function<optional<ll>(ll n)> &definition) {
    for (ll n = find_native(id)->offset; n <= last; n++) {
        const optional<ll> expected = definition(n);
        CHECK(expected.has_value());
        if (!expected) continue;
        if (term(id, n) != Num(*expected)) cerr << a_number(id) << " at n = " << n << "\n";
        CHECK_EQUAL(term(id, n).to_string(), std::to_string(*expected));
    }
}

static void test_reals() {
    Limits limits;
    const Reals reals(6, limits);
    auto digits_of = [&](const Ball &x) {  // the 50 digits after the point, if they are certain
        const BigInt low = (x.center - x.radius) / BigInt(10000), high = (x.center + x.radius) / BigInt(10000);
        return low == high ? low.to_string() : string("not certain");
    };
    const Ball one = reals.fraction(1, 1), two = reals.fraction(2, 1);
    CHECK_EQUAL(digits_of(reals.pi()), "314159265358979323846264338327950288419716939937510");
    CHECK_EQUAL(digits_of(reals.exp(one)), "271828182845904523536028747135266249775724709369995");
    CHECK_EQUAL(digits_of(reals.log(two)), "69314718055994530941723212145817656807550013436025");
    CHECK_EQUAL(digits_of(reals.sqrt(two)), "141421356237309504880168872420969807856967187537694");
    // from integer roots of 2 10^150 and 7 10^250 in Python
    CHECK_EQUAL(digits_of(reals.root(two, 3)), "125992104989487316476721060727822835057025146470150");
    CHECK_EQUAL(digits_of(reals.root(reals.fraction(7, 1), 5)), "147577316159455206927691669563224410654409361374020");
    CHECK_EQUAL(digits_of(reals.root(reals.sqrt(two), 3)), digits_of(reals.root(two, 6)));  // with a radius
    CHECK(reals.root(reals.fraction(27, 8), 3).radius.is_zero());
    CHECK_EQUAL(digits_of(reals.sin(one)), "84147098480789650665250232163029899962256306079837");
    CHECK_EQUAL(digits_of(reals.cos(one)), "54030230586813971740093660744297660373231042061792");
    CHECK_EQUAL(digits_of(reals.euler_constant()), "57721566490153286060651209008240243104215933593992");
    CHECK_EQUAL(digits_of(reals.exp(reals.negative(one))), "36787944117144232159552377016146086744581113103176");
    CHECK_EQUAL(digits_of(reals.log(reals.fraction(1, 3))), "-109861228866810969139524523692252570464749055782274");
    CHECK_EQUAL(digits_of(reals.cos(reals.fraction(1000000, 1))), "93675212753314478693853253507491877570809780421236");
    // exact where the value is
    CHECK(reals.sqrt(reals.fraction(9, 4)).radius.is_zero());
    CHECK(reals.exp(reals.fraction(0, 1)).radius.is_zero());
    CHECK(reals.log(one).radius.is_zero());
    CHECK(reals.cos(reals.fraction(0, 1)).center == one.center);
    CHECK(reals.floor(reals.times(reals.sqrt(two), reals.sqrt(two))) == nullopt);  // 2, but it can't know that
    CHECK(*reals.floor(reals.negative(reals.fraction(1, 3))) == BigInt(-1));
    bool wider = false;
    try {
        reals.divided(one, {0, 5});
    }
    catch (const NeedsMorePrecision &) {
        wider = true;
    }
    CHECK(wider);
}

static void test_powers_and_factorials() {
    const ll LAST = 150;
    check_function(139, LAST, [](ll n) -> Num { return fact(3 * n) * 2 / (fact(2 * n + 1) * fact(n + 1)); });
    check_function(168, LAST, [](ll n) -> Num { return power_of(3, n) * 2 * fact(2 * n) / (fact(n) * fact(n + 2)); });
    check_function(245, LAST, [](ll n) -> Num { return n ? fact(2 * n) * 3 / (fact(n + 2) * fact(n - 1)) : BigInt(0); });
    check_function(344, LAST, [](ll n) -> Num { return choose(2 * n, n - 2) * 5 / (n + 3); });
    check_function(346, LAST, [](ll n) -> Num { return power_of(2, 2 * n + 1) - choose(2 * n + 1, n + 1); });
    check_function(356, LAST, [](ll n) -> Num {
        return fact(2 * n) * fact(2 * n + 1) / (fact(n) * fact(n) * fact(n + 1) * fact(n + 2));
    });
    check_function(515, LAST, [](ll n) -> Num { return choose(2 * n, n) * choose(2 * n, n) * (2 * n + 1); });
    check_function(588, LAST, [](ll n) -> Num { return choose(2 * n, n - 3) * 7 / (n + 4); });
    check_function(589, LAST, [](ll n) -> Num { return choose(2 * n, n - 5) * 11 / (n + 6); });
    check_function(590, LAST, [](ll n) -> Num { return choose(2 * n, n - 6) * 13 / (n + 7); });
    auto catalan_number = [](ll n) { return choose(2 * n, n) / (n + 1); };
    check_function(777, LAST, [&](ll n) -> Num { return catalan_number(n) * (n + 2) - BigInt(1); });
    check_function(778, LAST, [&](ll n) -> Num { return catalan_number(n) + catalan_number(n + 1) - BigInt(1); });
    check_function(780, LAST, [](ll n) -> Num { return fact(n + 1) / 2 + fact(n - 1) * (n - 1); });
    check_function(781, LAST, [&](ll n) -> Num { return catalan_number(n) * 3 - catalan_number(n - 1) - BigInt(1); });
    check_function(782, LAST, [&](ll n) -> Num { return catalan_number(n) * 2 - catalan_number(n - 1); });
    check_function(846, LAST, [](ll n) -> Num { return choose(3 * n, n) - choose(2 * n, n); });
    check_function(888, LAST, [](ll n) -> Num { return fact(2 * n) * fact(2 * n) / (fact(n + 1) * fact(n) * fact(n) * fact(n)); });
    check_function(891, LAST, [](ll n) -> Num {
        return fact(2 * n) * fact(2 * n + 1) / (fact(n) * fact(n) * fact(n + 1) * fact(n + 1));
    });
    check_function(894, LAST, [](ll n) -> Num {
        return fact(2 * n) * fact(2 * n + 1) / (fact(n + 1) * fact(n) * fact(n) * fact(n));
    });
    check_function(897, LAST, [](ll n) -> Num { return fact(4 * n) / (fact(2 * n) * fact(n) * fact(n)); });
    check_function(911, LAST, [](ll n) -> Num { return fact(2 * n + 3) / (fact(n) * fact(n + 1)); });
    check_function(917, LAST, [](ll n) -> Num { return fact(2 * n + 3) / (fact(n) * fact(n + 2)); });
    check_function(799, 400, [](ll n) -> Num { return power_of(2, n) / n; });
    check_function(215, 12, [](ll n) -> Num { return power_of(2, 1LL << n) + BigInt(1); });
    check_function(722, 7, [](ll n) -> Num { return fact(1LL << n); });
    check_function(197, 6, [](ll n) -> Num { return fact(fact(n).to_ll()); });
    // A000356, "Formula", Bala: the product of (i + j + 3) / (i + j - 1) over 1 <= i <= j <= n - 1, another way
    check_function(356, 60, [](ll n) -> Num {
        BigInt top = 1, bottom = 1;
        for (ll i = 1; i < n; i++)
            for (ll j = i; j < n; j++) top *= i + j + 3, bottom *= i + j - 1;
        return top / bottom;
    });
}

// The arrangements of the word 1..1 2..2 3..3, with n of each, that have exactly "fixed" letters where the word has the
// same letter: the card matching problem of A000279, A000535 and A000489.
static vector<ll> card_matches(int n) {
    string word;
    for (char letter : {'a', 'b', 'c'}) word += string(n, letter);
    const string original = word;
    vector<ll> counts(3 * n + 1);
    do {
        int same = 0;
        for (size_t i = 0; i < word.size(); i++) same += word[i] == original[i];
        counts[same]++;
    } while (next_permutation(word.begin(), word.end()));
    return counts;
}

static void test_sums() {
    for (int n = 1; n <= 5; n++) {
        const vector<ll> counts = card_matches(n);
        CHECK(term(279, n) == Num(counts[1]));
        CHECK(term(535, n) == Num(counts[2]));
        CHECK(term(489, n) == Num(counts[3]));
    }
    const ll LAST = 120;
    check_function(172, LAST, [](ll n) -> Num {
        BigInt sum;
        for (ll k = 0; k <= n; k++) sum += choose(n, k) * choose(n, k) * choose(n, k);
        return sum;
    });
    // A000276: permutations without fixed points that have two cycles, (n-1)! times 1/2 + ... + 1/(n-2)
    check_function(276, LAST, [](ll n) -> Num {
        BigInt sum;
        for (ll i = 2; i <= n - 2; i++) sum += fact(n - 1) / i;
        return sum;
    });
    // A000321: Hermite polynomials, H(k+1)(x) = 2x H(k)(x) - 2k H(k-1)(x), at x = -1/2
    vector<BigInt> hermite{1, -1};
    for (ll k = 1; k < 300; k++) hermite.push_back(-hermite[k] - hermite[k - 1] * (2 * k));
    check_function(321, 299, [&](ll n) -> Num { return hermite[n]; });
    check_function(774, LAST, [](ll n) -> Num {
        BigInt sum = fact(n);
        for (ll k = 1; k <= n; k++) sum += fact(n) / k;
        return sum;
    });
    check_function(775, LAST, [](ll n) -> Num {
        BigInt sum = fact(n) * (n + 1);
        for (ll k = 1; k <= n; k++) sum += fact(n) / k * 2;
        return sum;
    });
    check_function(776, LAST, [](ll n) -> Num {
        BigInt sum = fact(n);
        for (ll k = 1; k <= n; k++) sum += fact(n) / k * 2;
        return sum;
    });
    check_function(801, 300, [](ll n) -> Num {
        BigInt sum;
        for (ll k = 1; k <= n; k++) sum += power_of(2, k) / k;
        return sum;
    });
    // A000806, "Formula", Noe: a(n) = -(2n - 1) a(n-1) + a(n-2)
    vector<BigInt> bessel{1, 0};
    for (ll k = 2; k <= 300; k++) bessel.push_back(-bessel[k - 1] * (2 * k - 1) + bessel[k - 2]);
    check_function(806, 300, [&](ll n) -> Num { return bessel[n]; });
    // A000967 and A000968: rounded sums of the Fermat coefficients binomial(2n - c, c - 1) / c, with a common denominator
    auto fermat = [](ll n, bool odd_only) -> Num {
        BigInt top, bottom = 1;
        for (ll c = 1; c <= n; c++) bottom *= c;
        for (ll c = 1; c <= n; c += odd_only ? 2 : 1) top += choose(2 * n - c, c - 1) * bottom / c;
        return (top * 2 + bottom) / (bottom * 2);
    };
    check_function(967, LAST, [&](ll n) { return fermat(n, false); });
    check_function(968, LAST, [&](ll n) { return fermat(n, true); });
    // A001007, with the primes by trial division
    check_function(1007, 80, [](ll n) -> Num {
        ll p = 1;
        for (ll count = 0; count < n; count += prime(p)) p++;
        BigInt sum;
        for (ll i = 1; i <= 2 * p / 3; i++) sum += choose(p, i);
        return sum / (p * p);
    });
    // A000371: twice the covers of an n-set, by trying every set of subsets for small n
    for (int n = 0; n <= 4; n++) {
        const int subsets = 1 << n, full = subsets - 1;
        ll covers = 0;
        for (ll chosen = 0; chosen < (1LL << subsets); chosen++) {
            int all = 0;
            for (int s = 0; s < subsets; s++)
                if (chosen >> s & 1) all |= s;
            covers += all == full;
        }
        CHECK(term(371, n) == Num(covers));  // a set of subsets with the empty set or without it: twice the covers
    }
}

// ---- Bernoulli numbers and Stirling numbers ----

static void test_bernoulli() {
    // Akiyama and Tanigawa: B(m) from a table of fractions, as numerators over a common denominator
    const int LAST = 60;
    vector<pair<BigInt, BigInt>> row;  // fractions in lowest terms
    vector<pair<BigInt, BigInt>> bernoulli;
    Limits limits;
    for (int m = 0; m <= LAST; m++) {
        row.push_back({1, m + 1});
        for (int j = m; j >= 1; j--) {
            // row[j-1] = j (row[j-1] - row[j])
            auto [a, b] = row[j - 1];
            auto [c, d] = row[j];
            BigInt top = (a * d - c * b) * j, bottom = b * d;
            BigInt common = big_gcd(top, bottom, limits);
            row[j - 1] = {top / common, bottom / common};
        }
        bernoulli.push_back(row[0]);  // B(1) = +1/2 here, but only even ones are used
    }
    for (ll n = 1; 2 * n <= LAST; n++) {
        auto [top, bottom] = bernoulli[2 * n];
        for (ll p = 2; p <= 2 * n + 1; p++)
            if (prime(p) && (2 * n) % (p - 1) == 0) {
                top = top * p + bottom;
                bottom *= p;
            }
        CHECK(top % bottom == BigInt(0));
        CHECK_EQUAL(term(146, n).to_string(), (top / bottom).to_string());
    }
}

static int cycles_of(const vector<int> &permutation) {
    vector<char> seen(permutation.size());
    int cycles = 0;
    for (size_t i = 0; i < permutation.size(); i++) {
        if (seen[i]) continue;
        cycles++;
        for (size_t j = i; !seen[j]; j = permutation[j]) seen[j] = 1;
    }
    return cycles;
}

// the ways to split n things into groups of at least 2, by the number of groups
static vector<ll> splits_into_groups(int n) {
    vector<ll> counts(n + 1);
    vector<int> group(n);  // a set partition as a restricted growth string
    auto visit = [&](auto &self, int at, int groups) -> void {
        if (at == n) {
            vector<int> size(groups);
            for (int g : group) size[g]++;
            if (all_of(size.begin(), size.end(), [](int s) { return s >= 2; })) counts[groups]++;
            return;
        }
        for (int g = 0; g <= groups; g++) {
            group[at] = g;
            self(self, at + 1, max(groups, g + 1));
        }
    };
    visit(visit, 0, 0);
    return counts;
}

static void test_stirling() {
    // cycles of all permutations of up to 9 things
    for (int n = 3; n <= 9; n++) {
        vector<int> permutation(n);
        for (int i = 0; i < n; i++) permutation[i] = i;
        vector<ll> with_cycles(n + 1);
        do with_cycles[cycles_of(permutation)]++;
        while (next_permutation(permutation.begin(), permutation.end()));
        CHECK(term(399, n) == Num(with_cycles[3]));
        if (n >= 4) CHECK(term(454, n) == Num(with_cycles[4]));
        if (n >= 5) CHECK(term(482, n) == Num(with_cycles[5]));
    }
    // further: the coefficients of x (x + 1) ... (x + n - 1)
    vector<BigInt> rising{1};
    for (ll n = 1; n <= 250; n++) {
        rising.push_back(0);
        for (size_t k = rising.size() - 1; k > 0; k--) rising[k] = rising[k] * (n - 1) + rising[k - 1];
        rising[0] = rising[0] * (n - 1);
        for (int k : {3, 4, 5})
            if (n >= k) CHECK(term(k == 3 ? 399 : k == 4 ? 454 : 482, n) == Num(rising[k]));
    }
    // A000497 and A000504: S2(2n + 2, n) and S2(2n + 3, n), by trying every set partition for small n
    for (int n = 1; n <= 4; n++) {
        CHECK(term(497, n) == Num(splits_into_groups(2 * n + 2)[n]));
        CHECK(term(504, n) == Num(splits_into_groups(2 * n + 3)[n]));
    }
    // further: n! [x^n] (e^x - 1 - x)^k / k! = the sum over a + b + c = k of
    // k! / (a! b! c!) (-1)^(b + c) a^(n - c) n! / (n - c)!, divided by k!
    auto associated = [](ll n, ll k) {
        BigInt sum;
        for (ll a = 0; a <= k; a++)
            for (ll c = 0; a + c <= k && c <= n; c++) {
                const ll b = k - a - c;
                // a multinomial coefficient times n! / (n - c)!, both whole numbers
                BigInt part = fact(k) / (fact(a) * fact(b) * fact(c)) * (fact(n) / fact(n - c)) * power_of(a, n - c);
                sum += (b + c) % 2 ? -part : part;
            }
        return sum / fact(k);
    };
    check_function(497, 40, [&](ll n) -> Num { return associated(2 * n + 2, n); });
    check_function(504, 40, [&](ll n) -> Num { return associated(2 * n + 3, n); });
    // A000558 and A000559: the sum of Stirling2(n, k) Stirling2(k, 2 or 3), with Stirling2 from its triangle
    vector<vector<BigInt>> stirling{{1}};
    for (ll n = 1; n <= 200; n++) {
        vector<BigInt> row(n + 1);
        for (ll k = 1; k <= n; k++) row[k] = (k < n ? stirling[n - 1][k] * k : BigInt(0)) + stirling[n - 1][k - 1];
        stirling.push_back(row);
    }
    for (ll inner : {2, 3})
        check_function(inner == 2 ? 558 : 559, 200, [&](ll n) -> Num {
            BigInt sum;
            for (ll k = inner; k <= n; k++) sum += stirling[n][k] * stirling[k][inner];
            return sum;
        });
}

// ---- numbers of points ----

static void test_lattice_points() {
    const ll LAST = 80;
    auto count = [](ll n, int dimensions) {  // points with coordinates >= 0 and a square sum of at most n^2
        ll found = 0;
        for (ll x = 0; x <= n; x++)
            for (ll y = 0; y <= n; y++) {
                if (dimensions == 2) {
                    found += x * x + y * y <= n * n;
                    continue;
                }
                for (ll z = 0; z <= n; z++) found += x * x + y * y + z * z <= n * n;
            }
        return found;
    };
    check_function(603, LAST, [&](ll n) { return count(n, 2); });
    check_function(604, LAST, [&](ll n) { return count(n, 3); });
    check_function(328, LAST, [](ll n) {
        ll found = 0;
        for (ll x = -n; x <= n; x++)
            for (ll y = -n; y <= n; y++) found += x * x + y * y <= n * n;
        return found;
    });
    // A000099: the records of |A(n) - pi n|, with the points counted one by one
    const ll TOP = 20000;
    vector<ll> on_circle(TOP + 1);
    for (ll x = -200; x <= 200; x++)
        for (ll y = -200; y <= 200; y++)
            if (x * x + y * y <= TOP) on_circle[x * x + y * y]++;
    vector<Num> records;
    long double best = -1, points = 0;
    for (ll n = 0; n <= TOP; n++) {
        points += on_circle[n];
        const long double difference = fabsl(points - 3.14159265358979323846264338327950288L * n);
        if (n > 0 && difference > best) best = difference, records.push_back(n);
    }
    check_terms(99, records);
}

static void test_digits_and_roots() {
    auto valuation = [](BigInt x, ll p) {
        ll count = 0;
        for (; x % BigInt(p) == BigInt(0); x /= p) count++;
        return count;
    };
    check_function(989, 400, [&](ll n) { return valuation(choose(2 * n, n), 3); });
    check_function(999, 400, [&](ll n) { return valuation(choose(2 * n, n), 5); });
    check_function(6, 2000, [](ll n) {
        ll p = 1;
        for (ll count = 0; count < n; count += prime(p)) p++;
        return isqrt_slow(p);
    });
    check_function(93, 3000, [](ll n) { return isqrt_slow(n * n * n); });
    check_function(194, 3000, [](ll n) {  // the nearest integer to sqrt(n): k with (k - 1/2)^2 < n < (k + 1/2)^2
        ll k = 0;
        while ((2 * k + 1) * (2 * k + 1) < 4 * n) k++;
        return k;
    });
    check_function(277, 3000, [](ll n) { return 3 * n - 2 * isqrt_slow(4 * n + 5) + 5; });
    // the nearest integer to log10(n): k with 10^(2k - 1) <= n^2 < 10^(2k + 1)
    check_function(520, 3000, [](ll n) {
        ll k = 0;
        while (n * n * 10 >= (ll)std::pow(10, 2 * k + 2) - 0.5) k++;
        return k;
    });
}

// powmod, order and issquare, which the searches of the family VS use, against direct calculations
static void test_modular_functions() {
    auto values = [](const string &formula, ll last) {
        const NativeSequence sequence = formula_sequence(formula, 0);
        vector<string> found;
        for (ll n = 0; n <= last; n++) found.push_back(sequence.compute(n, no_limits).to_string());
        return found;
    };
    vector<string> powers, orders, negative_orders, squares, big_squares;
    for (ll n = 0; n <= 500; n++) {
        ll power = 1 % 1000003;
        for (ll i = 0; i < n; i++) power = power * 3 % 1000003;
        powers.push_back(to_string(power));
        auto order = [](ll x, ll m) {  // 0 if x and m have a common factor
            x = (x % m + m) % m;
            if (gcd(x, m) != 1) return 0LL;
            ll k = 1;
            for (ll y = x % m; y != 1 % m; y = y * x % m) k++;
            return k;
        };
        orders.push_back(to_string(order(n, 101 * 7)));
        negative_orders.push_back(to_string(order(-n, 11)));
        squares.push_back(isqrt_slow(n) * isqrt_slow(n) == n ? "1" : "0");
        const BigInt big = BigInt("1000000000000000000000") + BigInt(n);  // 10^21 + n
        const BigInt root = big_root(big * big + BigInt(n % 3 == 0 ? 0 : 1), 2, no_limits);
        big_squares.push_back(n % 3 == 0 ? "1" : (root * root == big * big + BigInt(1) ? "1" : "0"));
    }
    CHECK(values("powmod(3,n,1000003)", 500) == powers);
    CHECK(values("if(gcd(n,707)=1,order(n,707),0)", 500) == orders);
    CHECK(values("if(gcd(n,11)=1,order(-n,11),0)", 500) == negative_orders);
    CHECK(values("issquare(n)", 500) == squares);
    CHECK(values("issquare((10^21+n)^2+(n%3>0))", 500) == big_squares);
    CHECK(values("powmod(2,10^18+n,10^9+7)", 3)[0] == to_string(pow_mod(2, 1000000000000000000 % 1000000006, 1000000007)));
}

static void test_real_formulas() {
    const ll LAST = 120;
    auto e = exp_of(1);
    check_real(62, 2000, [&](ll n) { return certain_floor(exactly(n), subtract_fixed(e, exactly(2))); });
    check_real(210, 2000, [&](ll n) { return certain_floor({e.value * n - scale() * n, e.error * n}, exactly(1)); });
    check_real(572, 2000, [&](ll n) { return certain_floor({e.value * n + scale() * n, e.error * n}, exactly(1)); });
    // e^0 = 1 exactly, so the floor below would not be certain there
    CHECK_EQUAL(term(149, 0).to_string(), "1");
    CHECK_EQUAL(term(227, 0).to_string(), "1");
    CHECK_EQUAL(term(501, 0).to_string(), "1");
    for (ll n = 1; n <= LAST; n++) {  // e^n has too many digits for a long long, so compare as numbers
        const Fixed up = exp_of(n, (ll)(n * 0.4343) + 5);
        // e^-n = 1 / e^n, with the same number of digits after the point
        const BigInt one = power_of(10, DIGITS + (ll)(n * 0.4343) + 5);
        const Fixed down{one * one / up.value, 2};
        auto floor_of = [&](const BigInt &x, ll error) {
            const BigInt low = (x - BigInt(error)) / one, high = (x + BigInt(error)) / one;
            CHECK(low == high);
            return low.to_string();
        };
        const BigInt half_one = one / 2;
        CHECK_EQUAL(term(149, n).to_string(), floor_of(up.value, up.error));
        CHECK_EQUAL(term(227, n).to_string(), floor_of(up.value + half_one, up.error));
        CHECK_EQUAL(term(501, n).to_string(), floor_of((up.value + down.value) / 2, up.error + down.error));
        if (n > 0) CHECK_EQUAL(term(471, n).to_string(), floor_of((up.value - down.value) / 2, up.error + down.error));
        if (n > 0)
            CHECK_EQUAL(term(495, n).to_string(), floor_of((up.value - down.value) / 2 + half_one, up.error + down.error));
    }
    // floor(log(n)) and the nearest integer: e^k <= n, and e^(2k - 1) <= n^2
    vector<Fixed> powers;
    for (ll k = 0; k <= 20; k++) powers.push_back(exp_of(k));
    auto below = [&](ll k, ll x) {  // e^k <= x, certainly one way or the other
        const BigInt low = powers[k].value - BigInt(powers[k].error), high = powers[k].value + BigInt(powers[k].error);
        CHECK((high < scale() * x) || (low > scale() * x));
        return high < scale() * x;
    };
    check_function(195, 5000, [&](ll n) {
        ll k = 0;
        while (below(k + 1, n)) k++;
        return k;
    });
    check_function(193, 5000, [&](ll n) {
        ll k = 0;
        while (below(2 * k + 1, n * n)) k++;
        return k;
    });
    // sine, cosine and tangent
    for (ll n = 0; n <= 300; n++) {
        auto [sine, cosine] = sin_cos_of(n);
        CHECK_EQUAL(term(493, n).to_string(), std::to_string(n ? certain_floor(sine, exactly(1)).value() : 0));
        CHECK_EQUAL(term(494, n).to_string(), std::to_string(certain_floor(add_fixed(sine, half()), exactly(1)).value()));
        CHECK_EQUAL(term(480, n).to_string(), std::to_string(n ? certain_floor(cosine, exactly(1)).value() : 1));
        CHECK_EQUAL(term(484, n).to_string(), std::to_string(certain_floor(add_fixed(cosine, half()), exactly(1)).value()));
        // floor(sin / cos), with the signs taken care of
        const bool negative = cosine.value.sign < 0;
        const Fixed top = negative ? Fixed{-sine.value, sine.error} : sine,
                    bottom = negative ? Fixed{-cosine.value, cosine.error} : cosine;
        const Fixed top_half = negative ? Fixed{-sine.value - cosine.value / 2, 4} : Fixed{sine.value + cosine.value / 2, 4};
        if (n == 0) continue;
        CHECK_EQUAL(term(503, n).to_string(), std::to_string(certain_floor(top, bottom).value()));
        CHECK_EQUAL(term(209, n).to_string(), std::to_string(certain_floor(top_half, bottom).value()));
    }
}

// A000155, A000167, A000249: Abramowitz and Stegun 9.6.11, the series for K_n(z) at a whole n, in long doubles
static long double bessel_k(int n, long double z) {
    const long double GAMMA = 0.57721566490153286060651209008240243L, q = z * z / 4;
    long double first = 0, term = 1;  // (n - k - 1)! / k! (-q)^k
    for (int k = 0; k < n; k++) {
        if (k == 0) {
            term = 1;
            for (int i = 1; i < n; i++) term *= i;
        }
        first += term;
        if (k + 1 < n) term = term * -q / ((k + 1) * (long double)(n - k - 1));
    }
    first = first / 2 * powl(z / 2, -n);
    long double bessel_i = 0, psi_sum = 0, t = powl(z / 2, n);
    for (int k = 1; k <= n; k++) t /= k;  // (z/2)^n / n!
    long double harmonic_k = 0, harmonic_nk = 0;
    for (int i = 1; i <= n; i++) harmonic_nk += 1.0L / i;
    for (int k = 0; k < 200; k++) {
        bessel_i += t;
        psi_sum += t * (harmonic_k + harmonic_nk - 2 * GAMMA);  // psi(m + 1) = H_m - gamma
        t = t * q / ((k + 1) * (long double)(n + k + 1));
        harmonic_k += 1.0L / (k + 1);
        harmonic_nk += 1.0L / (n + k + 1);
    }
    const long double sign = n % 2 ? 1 : -1;
    return first + sign * logl(z / 2) * bessel_i - sign * psi_sum / 2;
}

static void test_bessel() {
    for (auto [id, z] : {pair{155, 1}, {167, 2}, {249, 5}})
        for (int n = 0; n <= 16; n++) {
            const long double value = bessel_k(n, z);
            if (fabsl(value - floorl(value) - 0.5L) < 1e-6L * (1 + value)) continue;  // too close to tell
            CHECK_EQUAL(term(id, n).to_string(), std::to_string((ll)llroundl(value)));
        }
}

// ---- the others ----

// A000616 for small n: all colorings of the corners, each with the least one of its class under the symmetries
static ll colorings_by_trying(int n) {
    const int corners = 1 << n;
    vector<int> order(n);
    for (int i = 0; i < n; i++) order[i] = i;
    vector<vector<int>> symmetries;  // where each corner goes
    do
        for (int flips = 0; flips < corners; flips++) {
            vector<int> to(corners);
            for (int c = 0; c < corners; c++) {
                int image = 0;
                for (int i = 0; i < n; i++) image |= (c >> i & 1) << order[i];
                to[c] = image ^ flips;
            }
            symmetries.push_back(to);
        }
    while (next_permutation(order.begin(), order.end()));
    set<ll> classes;
    for (ll coloring = 0; coloring < (1LL << corners); coloring++) {
        ll least = coloring;
        for (const vector<int> &to : symmetries) {
            ll image = 0;
            for (int c = 0; c < corners; c++) image |= (coloring >> c & 1) << to[c];
            least = min(least, image);
        }
        classes.insert(least);
    }
    return (ll)classes.size();
}

// the permanent of the n X n circulant with ones in columns i, i + 1, ..., i + 5 mod n of row i, by Ryser's formula
static i128 circulant_permanent(int n) {
    i128 total = 0;
    vector<int> row_sum(n);
    for (ll set = 1; set < (1LL << n); set++) {
        // Gray code: one column changes from the set before
        const ll gray = set ^ (set >> 1), before = (set - 1) ^ ((set - 1) >> 1);
        const int column = __builtin_ctzll(gray ^ before), change = gray >> column & 1 ? 1 : -1;
        for (int row = 0; row < n; row++)
            if ((column - row + n) % n < 6) row_sum[row] += change;
        i128 product = 1;
        for (int row = 0; row < n && product; row++) product *= row_sum[row];
        total += (n - __builtin_popcountll(gray)) % 2 ? -product : product;
    }
    return total;
}

static void test_others() {
    for (int n = 0; n <= 4; n++) CHECK(term(616, n) == Num(colorings_by_trying(n)));
    check_function(790, 200, [](ll n) {
        for (ll c = 4;; c++) {
            if (prime(c)) continue;
            BigInt power = power_of(n, c);
            if (power % BigInt(c) == BigInt(n % c)) return c;
        }
    });
    // A000800: the Eulerian numbers from their explicit formula
    auto eulerian = [](ll m, ll k) {
        BigInt sum;
        for (ll j = 0; j <= k; j++) sum += power_of(k + 1 - j, m) * choose(m + 1, j) * (j % 2 ? -1 : 1);
        return sum;
    };
    check_function(800, 100, [&](ll n) -> Num {
        BigInt sum;
        for (ll k = 0; 2 * k <= n; k++) sum += eulerian(n - k, k);
        return sum;
    });
    // A000955 and A000956: the definition, (a(2n+1) + 1)^3 = a(1)^3 + ... + a(2n+1)^3 for n >= 1
    for (int id : {955, 956}) {
        const vector<Num> terms = find_native(id)->list(15, no_limits);
        BigInt cubes;
        for (size_t i = 0; i < terms.size(); i++) {
            const BigInt x = terms[i].to_big();
            cubes += x * x * x;
            if (i % 2 == 0 && i > 0) CHECK((x + BigInt(1)) * (x + BigInt(1)) * (x + BigInt(1)) == cubes);
        }
    }
    check_function(1031, 3000, [](ll n) {
        ll count = 0;
        for (ll p = 1; p <= n; p++) count += (p == 1 || prime(p)) && (2 * n - p == 1 || prime(2 * n - p));
        return count;
    });
    for (int n = 1; n <= 23; n++) {
        const i128 permanent = circulant_permanent(n);
        CHECK(term(805, n) == to_num(permanent));
    }
}

// ---- what a formula remembers from one value to the next ----

// All orders of n have to give the same values as a direct calculation: up, down, and with jumps back and forth.
static void check_memory(const string &formula, ll last, const function<BigInt(ll n)> &definition) {
    const NativeSequence sequence = formula_sequence(formula, 0);
    vector<string> expected;
    for (ll n = 0; n <= last; n++) expected.push_back(definition(n).to_string());
    const ComputeOne up = sequence.remembering(), down = sequence.remembering(), jumps = sequence.remembering();
    auto check = [&](const ComputeOne &compute, ll n) {
        const string value = compute(n, no_limits).to_string();
        if (value != expected[n]) cerr << formula << " at n = " << n << "\n";
        CHECK_EQUAL(value, expected[n]);
    };
    for (ll n = 0; n <= last; n++) {
        check(sequence.compute, n);
        check(up, n);
        check(down, last - n);
        check(jumps, n * 37 % (last + 1));
        check(jumps, n / 2);
    }
}

static void test_memory() {
    const ll LAST = 90;
    auto sum = [](ll first, ll last, const function<BigInt(ll k)> &f) {
        BigInt total;
        for (ll k = first; k <= last; k++) total += f(k);
        return total;
    };
    // steps in both arguments of a binomial, past the middle, to zeros and back
    check_memory("sum(k=0,n,binomial(3*n+2*k,n-k))", LAST, [&](ll n) {
        return sum(0, n, [&](ll k) { return choose(3 * n + 2 * k, n - k); });
    });
    check_memory("sum(k=0,2*n,(-1)^k*binomial(n,k)^2*binomial(k,n-k))", LAST, [&](ll n) {
        return sum(0, 2 * n, [&](ll k) { return choose(n, k) * choose(n, k) * choose(k, n - k) * (k % 2 ? -1 : 1); });
    });
    check_memory("binomial(5*n,2*n)", LAST, [](ll n) { return choose(5 * n, 2 * n); });
    // powers of whole numbers, negative ones, fractions and long numbers, with exponents that go up and down
    check_memory("sum(k=0,n,(-7)^(n-k)*3^(2*k))", LAST, [&](ll n) {
        return sum(0, n, [&](ll k) { return power_of(-7, n - k) * power_of(3, 2 * k); });
    });
    check_memory("6^n*sum(k=0,n,(-2/3)^k)", LAST, [&](ll n) {
        return sum(0, n, [&](ll k) { return power_of(-2, k) * power_of(3, n - k) * power_of(2, n); });
    });
    check_memory("sum(k=0,n,(10^12+n)^k)", LAST, [&](ll n) {
        return sum(0, n, [&](ll k) { return power_of(1000000000000 + n, k); });
    });
    check_memory("(n-1)^n*0^(n%3)", LAST, [](ll n) { return n % 3 ? BigInt(0) : power_of(n - 1, n); });
    // factorials, also in denominators
    check_memory("n!*sum(k=0,floor(n/3),1/(k!*(n-3*k)!))", LAST, [&](ll n) {
        return sum(0, n / 3, [&](ll k) { return fact(n) / (fact(k) * fact(n - 3 * k)); });
    });
    // sums that go on, ones that can't, and a product inside a sum
    check_memory("n!*sum(k=1,n,1/k)", LAST, [&](ll n) { return sum(1, n, [&](ll k) { return fact(n) / k; }); });
    check_memory("sum(k=floor(n/3),floor(n/2),k^3)", LAST, [&](ll n) {
        return sum(n / 3, n / 2, [](ll k) { return BigInt(k * k * k); });
    });
    check_memory("1+sum(k=1,n,product(j=1,k,floor(n/j)))", 60, [&](ll n) {
        return BigInt(1) + sum(1, n, [&](ll k) {
            BigInt product = 1;
            for (ll j = 1; j <= k; j++) product *= n / j;
            return product;
        });
    });
    check_memory("sum(k=1,n,sum(j=1,k,j*k))", LAST, [&](ll n) {
        return sum(1, n, [](ll k) { return BigInt(k * k * (k + 1) / 2); });
    });
    // terms of 64 bits where the total needs more, and where the later terms do too
    check_memory("sum(k=0,n,k*10^17)", LAST, [&](ll n) { return sum(0, n, [](ll k) { return power_of(10, 17) * k; }); });
    check_memory("sum(k=0,n,(-1)^k*k^12)", LAST, [&](ll n) {
        return sum(0, n, [](ll k) { return power_of(k, 12) * (k % 2 ? -1 : 1); });
    });
    check_memory("product(k=1,n,2*k-n%2)", LAST, [](ll n) {
        BigInt product = 1;
        for (ll k = 1; k <= n; k++) product *= 2 * k - n % 2;
        return product;
    });
    // real numbers: the sum of the square roots, with 40 digits
    check_memory("floor(sum(k=1,n,sqrt(k)))", LAST, [&](ll n) {
        const BigInt one = power_of(10, 40);
        const BigInt low = sum(1, n, [&](ll k) { return big_root(one * one * k, 2, no_limits); });
        CHECK(low / one == (low + BigInt(n)) / one || n <= 1);  // each root is rounded down
        return low / one;
    });
    // Stirling numbers, from their triangles
    vector<vector<BigInt>> cycles{{1}}, groups{{1}};
    for (ll n = 1; n <= LAST; n++) {
        vector<BigInt> cycle_row(n + 1), group_row(n + 1);
        for (ll k = 0; k <= n; k++) {
            if (k < n) cycle_row[k] = cycles[n - 1][k] * (n - 1), group_row[k] = groups[n - 1][k] * k;
            if (k > 0) cycle_row[k] += cycles[n - 1][k - 1], group_row[k] += groups[n - 1][k - 1];
        }
        cycles.push_back(cycle_row), groups.push_back(group_row);
    }
    check_memory("sum(k=0,n,k*stirling1(n,k))", LAST, [&](ll n) {
        return sum(0, n, [&](ll k) { return cycles[n][k] * k; });
    });
    check_memory("sum(k=0,floor(n/3),stirling2(k,n-3*k))+stirling2(n,2)", LAST, [&](ll n) {
        return sum(0, n / 3, [&](ll k) { return n - 3 * k <= k ? groups[k][n - 3 * k] : BigInt(0); }) +
               (n >= 2 ? groups[n][2] : BigInt(0));
    });
    // terms of other sequences, alone and from a list
    vector<ll> primes;
    for (ll p = 2; (ll)primes.size() <= 2 * LAST; p++)
        if (prime(p)) primes.push_back(p);
    check_memory("sum(k=1,n,A000040(k))+A000040(2*n+1)", LAST, [&](ll n) {
        return sum(1, n, [&](ll k) { return BigInt(primes[k - 1]); }) + BigInt(primes[2 * n]);
    });
}

// What it remembers still has to be right after a calculation that stopped halfway.
static void test_memory_after_errors() {
    const string formulas[]{"sum(k=0,n,binomial(n,k)*binomial(2*n+k,k)*2^k)", "n!*sum(k=1,n,1/k)", "sum(k=0,n,stirling2(n,k)*k!)",
                            "1+sum(k=1,n,product(j=1,k,floor(n/j)))", "floor(sum(k=1,n,sqrt(k)))",
                            "sum(k=0,20*n,k*10^15)"};
    for (const string &formula : formulas) {
        const NativeSequence sequence = formula_sequence(formula, 0);
        const ComputeOne several = sequence.remembering();
        int stopped = 0;
        for (ll n = 40; n < 700; n += 61) {  // far enough apart to need some work
            // the time is the work so far, so it stops somewhere else for each n
            const Limits *self = nullptr;
            Limits limits([&self] { return self ? (double)self->work() : 0; }, (double)(n * n * 97 % 20000), 1000000);
            self = &limits;
            try {
                several(n, limits);
            }
            catch (const EvalError &) {
                stopped++;
            }
            CHECK_EQUAL(several(n, no_limits).to_string(), sequence.compute(n, no_limits).to_string());
        }
        if (stopped == 0) cerr << formula << " never stopped\n";
        CHECK(stopped > 0);
    }
    // 1 / (n - 5) stops at n = 5 only
    const NativeSequence sequence = formula_sequence("sum(k=0,n,k)+0*sum(k=0,n,1/(n-5))", 0);
    const ComputeOne several = sequence.remembering();
    for (ll n = 0; n < 12; n++) {
        bool failed = false;
        try {
            CHECK(several(n, no_limits) == Num(n * (n + 1) / 2));
        }
        catch (const EvalError &) {
            failed = true;
        }
        CHECK(failed == (n == 5));
    }
}

// One partition number takes as long as all before it, so several terms together have to use one list of them.
static void test_memory_of_lists() {
    const NativeSequence sequence = formula_sequence("A000041(n)-A000041(n-1)", 1);
    Limits one, several;
    sequence.compute(3000, one);
    const ComputeOne compute = sequence.remembering();
    for (ll n = 2901; n <= 3000; n++) CHECK_EQUAL(compute(n, several).to_string(), sequence.compute(n, no_limits).to_string());
    CHECK(several.work() < 4 * one.work());
}

// A sequence with a(n) = n, where a term alone and a list of them take the given work. It counts its lists.
static NativeSequence with_work(function<ll(ll)> alone, function<ll(ll)> all, int &lists) {
    const auto spend = [](ll work, Limits &limits) {
        for (; work > 0; work -= 1000) limits.tick(min(work, 1000LL));
    };
    return {.id = 1, .largest = 1000000,
            .compute = [=](const Num &n, Limits &limits) { return spend(alone(n.small()), limits), n; },
            .list = [=, &lists](ll n, Limits &limits) {
                spend(all(n), limits);
                lists++;
                vector<Num> terms;
                for (ll i = 0; i <= n; i++) terms.push_back(i);
                return terms;
            }};
}

// What the terms of a formula with such a sequence take, from 5000 to 5150. After more of them, it always makes a list.
static ll work_from_5000(const NativeSequence &other) {
    const NativeSequence sequence = formula_sequence("A000001(n)+1", 0, {}, [&](int) { return &other; });
    const ComputeOne compute = sequence.remembering();
    Limits limits;
    for (ll n = 5000; n <= 5150; n++) CHECK(compute(n, limits) == Num(n + 1));
    return limits.work();
}

static void test_when_to_list() {
    int lists = 0;
    const ll alone = 100000, singles = 151 * alone;
    const auto same = [=](ll) { return alone; };
    // The list takes as long as two terms, so it is made after about 8
    CHECK(work_from_5000(with_work(same, [](ll n) { return 25 * n; }, lists)) < singles / 8);
    CHECK_EQUAL(lists, 3);  // with the two short ones
    // as long as 1,000 terms, if it is linear or cubic: it costs little to find out
    lists = 0;
    CHECK(work_from_5000(with_work(same, [](ll n) { return 13000 * n; }, lists)) < singles * 11 / 10);
    CHECK(work_from_5000(with_work(same, [](ll n) { return n * n * n / 4500; }, lists)) < singles * 11 / 10);
    // The short lists are quick, but the long one isn't. It stops, and the terms are still right.
    lists = 0;
    CHECK(work_from_5000(with_work(same, [](ll n) { return n < 2000 ? n : 1000000000; }, lists)) < singles * 3 / 2);
    CHECK(lists > 0);
}

// Digits can't show that a number is exactly whole, or exactly 0, so this has to end at some point
static void test_exactly_whole() {
    for (const string &formula : {"floor(sqrt(2)*sqrt(2))", "ceiling((sqrt(5)-sqrt(5))+n)", "floor(1/(sqrt(3)*sqrt(3)-3))"}) {
        const NativeSequence sequence = formula_sequence(formula, 0);
        bool failed = false;
        try {
            sequence.compute(1, no_limits);
        }
        catch (const EvalError &) {
            failed = true;
        }
        CHECK(failed);
    }
    // close to a whole number, but not that close: phi^n is within 10^-4000 of one
    CHECK_EQUAL(formula_sequence("floor(((1+sqrt(5))/2)^(20000*n))-L(20000*n)", 0).compute(1, no_limits).to_string(), "-1");
    CHECK_EQUAL(formula_sequence("floor(((1+sqrt(5))/2)^(20000*n+1))-L(20000*n+1)", 0).compute(1, no_limits).to_string(), "0");
}

// ---- sums and products over the primes in a number ----

struct PrimePower {
    ll prime, exponent, rank;
};

// The primes in x and their exponents, by trial division
static vector<PrimePower> primes_in(BigInt x) {
    vector<PrimePower> found;
    for (ll p = 2; x > BigInt(1); p++) {
        ll exponent = 0;
        for (; x % p == BigInt(0); exponent++) x = x / p;
        if (exponent) found.push_back({p, exponent, (ll)found.size() + 1});
    }
    return found;
}

static BigInt total_over(const BigInt &x, const function<BigInt(const PrimePower &)> &f, bool product = false) {
    BigInt total = product;
    for (const PrimePower &factor : primes_in(x)) {
        if (product) total *= f(factor);
        else total += f(factor);
    }
    return total;
}

// maxprimes and minprimes: 0 if there are no primes
static BigInt extreme_over(const BigInt &x, const function<ll(const PrimePower &)> &f, bool largest) {
    set<ll> values;
    for (const PrimePower &factor : primes_in(x)) values.insert(f(factor));
    return values.empty() ? 0 : largest ? *values.rbegin() : *values.begin();
}

static void test_primes() {
    const ll LAST = 300;
    check_memory("sumprimes(n+1,p*e+r)", LAST, [](ll n) {
        return total_over(n + 1, [](auto &f) { return f.prime * f.exponent + f.rank; });
    });
    check_memory("prodprimes((n+1)^3,p^(e-r)+2)", 100, [](ll n) {  // here, e is at least 3 and r at most 3
        return total_over(power_of(n + 1, 3), [](auto &f) { return power_of(f.prime, f.exponent - f.rank) + 2; }, true);
    });
    check_memory("maxprimes(n+1,(-1)^r*p)", LAST, [](ll n) {
        return extreme_over(n + 1, [](auto &f) { return f.rank % 2 ? -f.prime : f.prime; }, true);
    });
    check_memory("minprimes(n+1,e)*10^6+minprimes(n+1,p)", LAST, [](ll n) {
        return extreme_over(n + 1, [](auto &f) { return f.exponent; }, false) * BigInt(1000000) +
               extreme_over(n + 1, [](auto &f) { return f.prime; }, false);
    });
    // a sum inside of another one: p, e and r are those of the inner one there, and the outer ones again after it
    check_memory("sumprimes(n+1,sumprimes(p+1,p*e)*e+r)", LAST, [](ll n) {
        return total_over(n + 1, [](auto &f) {
            return total_over(f.prime + 1, [](auto &g) { return g.prime * g.exponent; }) * f.exponent + BigInt(f.rank);
        });
    });
    check_memory("sum(k=1,n,sumprimes(k,k*p-e))", LAST, [](ll n) {
        BigInt total = 0;
        for (ll k = 1; k <= n; k++) total += total_over(k, [&](auto &f) { return k * f.prime - f.exponent; });
        return total;
    });
}

// The primes in products come from those of their parts
static void test_primes_of_products() {
    const ll LAST = 45;
    const auto value = [](const PrimePower &f) { return BigInt(f.prime * f.exponent + 1000 * f.rank); };
    const auto check = [&](const string &x, const function<BigInt(ll n)> &direct) {
        check_memory("sumprimes(" + x + ",p*e+1000*r)", LAST, [&](ll n) { return total_over(direct(n), value); });
    };
    check("n!", fact);
    check("(n!)^3*(n+2)", [](ll n) { return fact(n) * fact(n) * fact(n) * (n + 2); });
    check("binomial(2*n,n)", [](ll n) { return choose(2 * n, n); });
    check("(2*n+1)!/n!", [](ll n) { return fact(2 * n + 1) / fact(n); });
    check("product(k=1,n,k^2+1)", [](ll n) {
        BigInt product = 1;
        for (ll k = 1; k <= n; k++) product *= k * k + 1;
        return product;
    });
    check("numerator((n+1)!/12^n)", [](ll n) {
        BigInt top = fact(n + 1), bottom = power_of(12, n);
        for (ll p : {2, 3})
            for (; top % p == BigInt(0) && bottom % p == BigInt(0); bottom = bottom / p) top = top / p;
        return top;
    });
    check("A002110(n)*A003418(n+1)", [](ll n) {  // the product of the first n primes, and the lcm of 1, ..., n + 1
        BigInt product = 1;
        ll left = n;
        for (ll p = 2; left || p <= n + 1; p++) {
            if (primes_in(p)[0].prime != p) continue;
            if (left && left--) product *= p;
            for (ll power = p; power <= n + 1; power *= p) product *= p;
        }
        return product;
    });
    check("10^5+n", [](ll n) { return BigInt(100000 + n); });
    // what isn't a whole number from 1 on has no primes
    for (const string x : {"0*n", "-n-1", "(n+1)/(n+2)"}) {
        bool failed = false;
        try {
            formula_sequence("sumprimes(" + x + ",e)", 0).compute(3, no_limits);
        }
        catch (const EvalError &) {
            failed = true;
        }
        CHECK(failed);
    }
    for (const string wrong : {"p", "sumprimes(n,p)+e", "sum(p=1,n,p)", "sumprimes(p,p)", "sumprimes(n)"}) {
        bool failed = false;
        try {
            formula_sequence(wrong, 0);
        }
        catch (const runtime_error &) {
            failed = true;
        }
        CHECK(failed);
    }
}

// The one of rank n goes on from the one before, unless something else changed
static void test_memory_of_searches() {
    const auto ranked = [](ll start, ll rank, const function<bool(ll k)> &condition) {
        for (ll k = start;; k++)
            if (condition(k) && --rank == 0) return k;
    };
    check_memory("nth(k=1,n+1,maxprimes(k,e)=2)", 120, [&](ll n) {
        return ranked(1, n + 1, [](ll k) { return extreme_over(k, [](auto &f) { return f.exponent; }, true) == BigInt(2); });
    });
    check_memory("nth(k=n,2,gcd(k,n+1)=1)", 120, [&](ll n) {
        return ranked(n, 2, [&](ll k) { return gcd(k, n + 1) == 1; });
    });
    check_memory("sum(j=1,5,nth(k=j,n+1,k%(j+1)=1))", 60, [&](ll n) {
        BigInt total = 0;
        for (ll j = 1; j <= 5; j++) total += ranked(j, n + 1, [&](ll k) { return k % (j + 1) == 1; });
        return total;
    });
}

// ---- totients, orders, gcds and lcms ----

static BigInt lcm_slow(const vector<BigInt> &values) {  // 1 for no values
    BigInt result = 1;
    for (const BigInt &value : values) {
        BigInt a = result, b = value;
        while (b != BigInt(0)) {
            const BigInt rest = a % b;
            a = b;
            b = rest;
        }
        result = result / a * value;
    }
    return result;
}

static vector<ll> divisors_slow(ll n) {
    vector<ll> found;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0) found.push_back(d);
    return found;
}

static void test_common_divisors() {
    const ll LAST = 120;
    check_memory("gcdof(k=1,n+1,binomial(n+2,k))", LAST, [](ll n) {  // p if n + 2 is a power of p, otherwise 1
        const auto primes = primes_in(n + 2);
        return primes.size() == 1 ? primes[0].prime : 1;
    });
    check_memory("lcmof(k=1,n,k^2+1)", 60, [](ll n) {
        vector<BigInt> values;
        for (ll k = 1; k <= n; k++) values.push_back(k * k + 1);
        return lcm_slow(values);
    });
    check_memory("sum(j=0,n,lcmof(k=j,n,k+1)+gcdof(k=j,n,12*k))", 30, [](ll n) {  // the first k also changes
        BigInt total = 0;
        for (ll j = 0; j <= n; j++) {
            vector<BigInt> values;
            ll common = 0;
            for (ll k = j; k <= n; k++) values.push_back(k + 1), common = gcd(common, 12 * k);
            total += lcm_slow(values) + BigInt(common);
        }
        return total;
    });
    check_memory("gcddiv(k,n+1,k+(n+1)/k)", LAST, [](ll n) {
        ll common = 0;
        for (ll d : divisors_slow(n + 1)) common = gcd(common, d + (n + 1) / d);
        return common;
    });
    check_memory("lcmdiv(k,n+1,k+1)", LAST, [](ll n) {
        vector<BigInt> values;
        for (ll d : divisors_slow(n + 1)) values.push_back(d + 1);
        return lcm_slow(values);
    });
    check_memory("1000*gcdprimes(n+1,e)+lcmprimes(n+1,p-1)", LAST, [](ll n) {
        ll common = 0;
        vector<BigInt> values;
        for (auto &f : primes_in(n + 1)) common = gcd(common, f.exponent), values.push_back(f.prime - 1);
        return BigInt(1000 * common) + lcm_slow(values);
    });
    check_memory("maxdiv(k,n+1,k%7)*100+mindiv(k,n+1,(-1)^k*k)", LAST, [](ll n) {
        ll largest = 0, smallest = n + 2;
        for (ll d : divisors_slow(n + 1)) largest = max(largest, d % 7), smallest = min(smallest, d % 2 ? -d : d);
        return largest * 100 + smallest;
    });
    // nothing to take the gcd or lcm of, a zero, and signs
    for (const auto &[formula, value] : vector<pair<string, string>>{{"gcdof(k=1,0,k)", "0"}, {"lcmof(k=1,0,k)", "1"},
             {"gcdof(k=0,2,-6*k)", "6"}, {"lcmof(k=0,2,k)", "0"}, {"lcmof(k=1,3,-k)", "6"}, {"gcdprimes(1,e)", "0"},
             {"lcmprimes(1,e)", "1"}, {"gcdof(k=1,3,10^30*k)", "1" + string(30, '0')}})
        CHECK_EQUAL(formula_sequence(formula, 0).compute(0, no_limits).to_string(), value);
}

static void test_totients_and_orders() {
    const ll LAST = 100;
    // phi(k) >= sqrt(k/2), so no k above 2 n^2 has phi(k) = n
    vector<vector<ll>> with_totient(LAST + 1);
    for (ll k = 1; k <= 2 * LAST * LAST; k++) {
        ll phi = k;
        for (ll p = 2, left = k; left > 1; p++) {
            if (p * p > left) p = left;
            if (left % p) continue;
            phi -= phi / p;
            while (left % p == 0) left /= p;
        }
        if (phi <= LAST) with_totient[phi].push_back(k);
    }
    check_memory("sumtotient(k,n,1)", LAST, [&](ll n) { return (ll)with_totient[n].size(); });
    check_memory("sumtotient(k,n,k^2-n)", LAST, [&](ll n) {
        BigInt total = 0;
        for (ll k : with_totient[n]) total += k * k - n;
        return total;
    });
    check_memory("maxtotient(k,n,k)*1000+mintotient(k,n,k)", LAST, [&](ll n) {
        return with_totient[n].empty() ? 0 : with_totient[n].back() * 1000 + with_totient[n][0];
    });
    check_memory("sum(j=1,n,maxtotient(k,j,k%(j+1)))", LAST, [&](ll n) {
        ll total = 0;
        for (ll j = 1; j <= n; j++) {
            ll largest = 0;
            for (ll k : with_totient[j]) largest = max(largest, k % (j + 1));
            total += largest;
        }
        return total;
    });
    check_memory("sum(k=0,n,if(gcd(k,n+1)=1,order(k,n+1),0))", LAST, [](ll n) {
        ll total = 0;
        for (ll k = 0; k <= n; k++) {
            if (gcd(k, n + 1) != 1) continue;
            ll order = 1;
            for (ll power = k % (n + 1); power != 1 % (n + 1); order++) power = power * k % (n + 1);
            total += order;
        }
        return total;
    });
    CHECK_EQUAL(formula_sequence("order(10^30+1,7)", 0).compute(0, no_limits).to_string(), "3");  // 10^30 + 1 = 2 (mod 7)
    CHECK_EQUAL(formula_sequence("order(-2,7)", 0).compute(0, no_limits).to_string(), "6");       // -2 = 5 (mod 7)
    // powers with a remainder don't need the powers. The base can be negative, and the modulus 1
    check_memory("(3-n)^n%(n+1)", LAST, [](ll n) {
        ll result = 1 % (n + 1);
        for (ll i = 0; i < n; i++) result = (result * (3 - n) % (n + 1) + n + 1) % (n + 1);
        return result;
    });
    CHECK_EQUAL(formula_sequence("2^(10^18)%(10^9+7)", 0).compute(0, no_limits).to_string(), "719476260");
    // the test for primes works for numbers above 2^64
    const set<ll> mersenne{2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127};
    check_memory("isprime(2^n-1)", 140, [&](ll n) { return (ll)mersenne.count(n); });
    CHECK_EQUAL(formula_sequence("isprime(n/2)+isprime(-7)+isprime(-10^30)", 0).compute(7, no_limits).to_string(), "0");
    for (const string wrong : {"order(2,2*n)", "order(2,0)", "order(2,-n)", "gcddiv(k,0,k)", "maxdiv(k,-1,k)",
                               "gcdof(k=1,n,k/2)", "lcmprimes(0,p)", "sumtotient(k,10^30,k)"}) {
        bool failed = false;
        try {
            formula_sequence(wrong, 0).compute(3, no_limits);
        }
        catch (const EvalError &) {
            failed = true;
        }
        if (!failed) cerr << wrong << "\n";
        CHECK(failed);
    }
    for (const string wrong : {"gcdof(k,1,n,k)", "lcmof(k=1,n)", "gcddiv(k=1,n,k)", "maxdiv(n,n,1)", "sumtotient(k,n)",
                               "gcdprimes(n)", "lcmprimes(n,p)+p", "order(2)", "mintotient(n,k,1)"}) {
        bool failed = false;
        try {
            formula_sequence(wrong, 0);
        }
        catch (const runtime_error &) {
            failed = true;
        }
        if (!failed) cerr << wrong << "\n";
        CHECK(failed);
    }
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_reals,     test_powers_and_factorials, test_sums,         test_bernoulli,
                                   test_stirling,  test_lattice_points,        test_digits_and_roots,
                                   test_real_formulas, test_bessel,           test_others,
                                   test_memory,    test_memory_after_errors,  test_memory_of_lists, test_when_to_list, test_exactly_whole,
                                   test_primes,    test_primes_of_products,   test_memory_of_searches,
                                   test_common_divisors, test_totients_and_orders, test_modular_functions};
    return run_part(tests, argc, argv);
}
