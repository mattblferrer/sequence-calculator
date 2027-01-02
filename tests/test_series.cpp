// The sequences of src/native/power_series.cpp against their definitions, computed directly and further than the terms
// in their entries. The library works modulo primes. Here everything is exact, with short and slow methods. The
// comparison with the published terms, b-files included, is in tools/check_native.cpp.

#include <functional>
#include <map>
#include <numeric>

#include "check.hpp"
#include "native/bernoulli_numbers.hpp"
#include "native/generating_functions.hpp"
#include "native/online_series.hpp"
#include "num/big_math.hpp"

static string value(int id, ll n) {
    Limits limits;
    try {
        return compute_native(*find_native(id), Num(n), limits).to_string();
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
}

static void compare_one(int id, ll n, const Num &expected) {
    string at = "A" + std::to_string(id) + "(" + std::to_string(n) + ") = ";  // to say which one failed
    CHECK_EQUAL(at + value(id, n), at + expected.to_string());
}

// a(n) = expected[step n + shift], from the offset on. Uses the list if there is one, and the last term alone too.
static void compare(int id, const vector<Num> &expected, ll step = 1, ll shift = 0) {
    const NativeSequence &native = *find_native(id);
    const ll last = ((ll)expected.size() - 1 - shift) / step;
    if (native.list) {
        Limits limits;
        const vector<Num> all = native.list(last, limits);
        CHECK_EQUAL((ll)all.size(), last - native.offset + 1);
        for (ll n = native.offset; n <= last; n++) {
            string at = "A" + std::to_string(id) + "(" + std::to_string(n) + ") = ";
            CHECK_EQUAL(at + all[n - native.offset].to_string(), at + expected[step * n + shift].to_string());
        }
    }
    for (ll n = native.list ? last : native.offset; n <= last; n++) compare_one(id, n, expected[step * n + shift]);
}

// ---- series with whole coefficients, ordinary and exponential ----

static vector<vector<Num>> pascal(ll size) {
    vector<vector<Num>> rows;
    for (ll n = 0; n < size; n++) {
        rows.emplace_back(n + 1, Num(1));
        for (ll k = 1; k < n; k++) rows[n][k] = rows[n - 1][k - 1] + rows[n - 1][k];
    }
    return rows;
}
static const vector<vector<Num>> CHOOSE = pascal(130);

// Exponential: a[n] is n! times the coefficient of x^n, so a product is a sum of binomial(n, k) a[k] b[n - k]. Ordinary
// ones leave out the binomial. All of these have whole numbers a[n].
template <bool EXPONENTIAL>
struct Whole {
    vector<Num> a;
    static Num weight(ll n, ll k) { return EXPONENTIAL ? CHOOSE[n][k] : Num(1); }

    friend Whole operator+(Whole x, const Whole &y) {
        for (size_t i = 0; i < x.a.size(); i++) x.a[i] = x.a[i] + y.a[i];
        return x;
    }
    friend Whole operator*(Whole x, const Num &factor) {
        for (Num &v : x.a) v = v * factor;
        return x;
    }
    friend Whole operator-(const Whole &x, const Whole &y) { return x + y * -1; }
    friend Whole operator*(const Whole &x, const Whole &y) {
        Whole result{vector<Num>(x.a.size())};
        for (ll n = 0; n < (ll)x.a.size(); n++)
            for (ll k = 0; k <= n; k++)
                if (!x.a[k].is_zero()) result.a[n] = result.a[n] + weight(n, k) * x.a[k] * y.a[n - k];
        return result;
    }
    friend Whole operator/(Whole x, const Whole &y) {  // y starts with 1 or -1
        for (ll n = 0; n < (ll)x.a.size(); n++) {
            for (ll k = 0; k < n; k++) x.a[n] = x.a[n] - weight(n, k) * x.a[k] * y.a[n - k];
            x.a[n] = x.a[n] * y.a[0];
        }
        return x;
    }
};
using Exponential = Whole<true>;
using Ordinary = Whole<false>;

template <class S>
static S make(ll size, const function<Num(ll)> &f) {
    S result;
    for (ll n = 0; n < size; n++) result.a.push_back(f(n));
    return result;
}

template <class S>
static S power(S base, int exponent) {
    S result = make<S>((ll)base.a.size(), [](ll n) { return n == 0; });
    while (exponent--) result = result * base;
    return result;
}

static Exponential integrate(const Exponential &y, const Num &first) {
    Exponential result = y;
    result.a.insert(result.a.begin(), first);
    result.a.pop_back();
    return result;
}

static Exponential exp_of(const Exponential &y) {  // e' = y' e
    Exponential e = y;
    e.a[0] = 1;
    for (ll n = 1; n < (ll)y.a.size(); n++) {
        e.a[n] = 0;
        for (ll k = 1; k <= n; k++) e.a[n] = e.a[n] + CHOOSE[n - 1][k - 1] * y.a[k] * e.a[n - k];
    }
    return e;
}

static Exponential log_of(const Exponential &y) {  // the integral of y' / y
    Exponential slope = y, rest = y;
    slope.a.erase(slope.a.begin());
    rest.a.pop_back();
    Exponential quotient = slope / rest;
    quotient.a.insert(quotient.a.begin(), Num(0));
    return quotient;
}

static Exponential composed(const Exponential &outer, const Exponential &inner) {  // the sum of a[k] inner^k / k!
    const ll size = (ll)outer.a.size();
    Exponential slope = inner, power = make<Exponential>(size, [](ll n) { return n == 0; });
    slope.a.erase(slope.a.begin());
    slope.a.push_back(0);  // unknown, but the integral drops it
    Exponential sum = power * outer.a[0];
    for (ll k = 1; k < size; k++) {
        power = integrate(power * slope, 0);  // (inner^k / k!)' = inner^(k-1) / (k-1)! inner'
        sum = sum + power * outer.a[k];
    }
    return sum;
}

static void test_exponential() {
    const ll N = 80;
    auto series = [&](const function<Num(ll)> &f) { return make<Exponential>(N, f); };
    auto exp_x = [&](ll c) {  // e^(cx)
        Num p = 1;
        return series([&](ll n) { return n == 0 ? p : p = p * c; });
    };
    auto sin_x = [&](ll c) {
        auto all = exp_x(c);
        for (ll n = 0; n < N; n++) all.a[n] = n % 2 == 0 ? Num(0) : n % 4 == 1 ? all.a[n] : -all.a[n];
        return all;
    };
    auto cos_x = [&](ll c) {
        auto all = exp_x(c);
        for (ll n = 0; n < N; n++) all.a[n] = n % 2 ? Num(0) : n % 4 == 0 ? all.a[n] : -all.a[n];
        return all;
    };
    auto at = [&](ll k, ll c) { return series([=](ll n) { return n == k ? c : 0; }); };  // c x^k / k!
    const auto one = at(0, 1), x = at(1, 1), e = exp_x(1), down = exp_x(-1);
    const auto s = sin_x(1), c = cos_x(1), tan = s / c, s2 = sin_x(2), c2 = cos_x(2);

    compare(90, (exp_of(at(3, -2)) / (one - x)).a);  // x^3 / 3 = 2 x^3 / 3!
    compare(138, (exp_of(at(4, -6)) / (one - x)).a);
    compare(266, (exp_of(at(2, -1)) / (one - x)).a);
    compare(180, (down / (one - x * 3)).a);
    compare(354, (down / (one - x * 2)).a);
    compare(1907, (down / (one - x * 4)).a);
    compare(248, exp_of(x * e).a);
    compare(258, exp_of(exp_of(e - one) - one).a);
    compare(268, (log_of(one + log_of(one + log_of(one - x))) * -1).a);
    compare(587, exp_of(one - e).a);
    compare(1861, exp_of((e - one) * 2).a);
    compare(556, (down / (one - e + down)).a);
    compare(557, (one / (one - e + down)).a);
    compare(772, exp_of(tan + one / c - one).a);
    compare(281, (c / c2).a, 2);
    compare(464, (s / c2).a, 2, 1);
    compare(795, (series([](ll n) { return n % 2 == 0; }) / c).a, 2);
    compare(810, ((s + c) / cos_x(3)).a);
    compare(813, ((s + c) / cos_x(4)).a);
    compare(816, (s * s / c2).a, 2);
    compare(819, (c * c / c2).a, 2);
    compare(822, ((s * s + s) / c2).a);
    compare(825, (c * (one + s) / c2).a);
    compare(828, (c / (c - s)).a);
    compare(831, ((one + tan) / (one - tan)).a);
    compare(834, (e * (one + tan) / (one - tan)).a);
    compare(1728, (c / cos_x(4)).a, 2);
    compare(1340, (e * 2 / power(one - x, 3)).a);
    compare(1341, (e * 6 / power(one - x, 4)).a);
    compare(1342, (e * 24 / power(one - x, 5)).a);
    compare(1464, exp_of(at(1, -1) + at(2, -1)).a);
    auto twice = exp_of(at(1, 2) + at(2, 2));  // 2x + x^2, then (e^that + 1) / 2
    for (ll n = 0; n < N; n++) twice.a[n] = (twice.a[n] + (n == 0)) / 2;
    compare(902, twice.a);
    // A001469: x tan(x / 2) for the size, and the signs alternate. tan(x / 2) = sin(x) / (1 + cos(x)), and with 2x for x
    // the denominators go away: 2x tan(x) has the coefficients 4^n a(n)
    vector<Num> genocchi = (x * 2 * tan).a;
    for (ll n = 0; n < N; n += 2) {
        for (ll i = 0; i < n; i++) genocchi[n] = genocchi[n] / 2;
        if (n % 4 == 2) genocchi[n] = -genocchi[n];
    }
    compare(1469, genocchi, 2);
    // c(x) / (1 - 2x)^(k / 2), where the coefficients of 1 / sqrt(1 - 2x) are 1, 1, 3, 15, 105, ...
    Num odd = 1;
    const auto root = series([&](ll n) { return n == 0 ? odd : odd = odd * (2 * n - 1); });
    compare(457, ((one + x * 3) * power(root, 7)).a);
    compare(906, ((one + x * 3) * power(root, 7) * 2).a);
    const vector<Num> two_to = (exp_x(2)).a;
    compare(1814, (x * power(series([&](ll n) { return root.a[n] * two_to[n]; }), 3)).a);

    // The functional equations, by putting in the series so far again and again: each round gives one more coefficient.
    const ll M = 32;
    Exponential twice_applied = make<Exponential>(M, [](ll n) { return n == 1; }), substituted, airey;
    const Exponential unit = make<Exponential>(M, [](ll n) { return n == 0; });
    Num factorial = 1;
    const Exponential inner = make<Exponential>(M, [&](ll n) { return n == 0 ? Num(0) : factorial = factorial * n; });
    substituted = unit;
    airey = unit * 0;
    for (ll round = 0; round < M; round++) {
        twice_applied = integrate(unit + composed(twice_applied, twice_applied), 0);
        substituted = integrate(composed(substituted, inner), 1);  // inner is x / (1 - x)
        // A001662: B = (W(e^(4x + 1)) - 1) / 2 has 1 + 2B + log(1 + 2B) = 4x + 1, and so B' = (1 + 2B) / (1 + B)
        airey = integrate((unit + airey * 2) / (unit + airey), 0);
    }
    compare(1028, twice_applied.a);
    compare(1063, substituted.a);
    compare(1662, airey.a);
}

// ---- ordinary ones ----

static void test_ordinary() {
    const ll N = 260;
    auto series = [](ll size, const function<Num(ll)> &f) { return make<Ordinary>(size, f); };
    auto product = [&](ll size, ll sign) {  // of 1 - (sign x)^k, one factor after the other
        Ordinary all = series(size, [](ll n) { return n == 0; });
        for (ll k = 1; k < size; k++)
            for (ll n = size - 1; n >= k; n--) all.a[n] = all.a[n] - all.a[n - k] * (k % 2 ? sign : 1);
        return all;
    };
    const Ordinary one = series(N, [](ll n) { return n == 0; }), eta = product(N, 1), minus = product(N, -1) - one;
    for (auto [id, exponent] : {pair{727, 4}, {728, 5}, {729, 6}, {730, 7}, {731, 8}, {735, 12}, {739, 16}})
        compare(id, power(eta, exponent).a);
    for (auto [id, exponent] : {pair{1482, 4}, {1483, 5}, {1484, 6}, {1485, 7}, {1486, 8}, {1487, 9}, {1488, 10}})
        compare(id, power(minus, exponent).a);
    compare(1490, power(minus, 12).a, 1, 11);
    compare(713, (one / (one - series(N, [](ll n) { return n == 1; })) / eta / eta).a);

    // the mock theta function by its definition, the sum of x^(n^2) / ((1 + x) (1 + x^2) ... (1 + x^n))^2
    Ordinary mock = one, term = one;
    for (ll n = 1; n * n < N; n++) {
        const Ordinary factor = one + series(N, [=](ll i) { return i == n; });
        term = term / factor / factor;
        mock = mock + term * series(N, [=](ll i) { return i == n * n; });
    }
    compare(25, mock.a);
    compare(39, mock.a, 2);
    compare(199, mock.a, 2, -1);

    // A001365, partitions into parts 1, 1, 2, 6, 12, 24, 48 and 60
    vector<Num> ways = one.a;
    for (ll part : {1, 1, 2, 6, 12, 24, 48, 60})
        for (ll n = part; n < N; n++) ways[n] = ways[n] + ways[n - part];
    compare(1365, ways);

    const ll M = 90;
    const Ordinary unit = series(M, [](ll n) { return n == 0; });
    auto choose = [](ll n, ll k) {  // small binomials
        Num result = 1;
        for (ll i = 1; i <= k; i++) result = result * (n - k + i) / i;
        return result;
    };
    // 1 / (1 - x^k)^count, from the number of ways to choose j things of "count" kinds
    auto with_kinds = [&](const Ordinary &before, ll k, const Num &count) {
        Num ways = 1;
        Ordinary factor = series(M, [&](ll n) -> Num {
            if (n % k) return 0;
            if (n) ways = ways * (count + (n / k - 1)) / (n / k);
            return ways;
        });
        return before * factor;
    };
    for (auto [id, k] : {pair{294, 2}, {335, 3}, {391, 4}, {417, 5}, {428, 6}}) {  // binomial(n + k - 1, k) kinds of n
        Ordinary all = unit;
        for (ll n = 1; n < M; n++) all = with_kinds(all, n, choose(n + k - 1, k));
        compare(id, all.a);
    }

    // Series-parallel networks. s(n) counts those with n edges, and s(0) = 1. For n > 1, half of them are in parallel, and
    // half in series. As a product: divide 1 / (1 - x) by (1 - x^k)^(the coefficient of x^k so far) for k = 2, 3, ...
    Ordinary s = with_kinds(unit, 1, 1);
    for (ll k = 2; k < M; k++) s = with_kinds(s, k, s.a[k]);
    CHECK_EQUAL(s.a[8].to_string(), "522");  // A000084
    const Ordinary networks = s - unit, x = series(M, [](ll n) { return n == 1; });
    compare(137, (x * s / (unit - networks)).a);
    compare(163, (s * 2 / power(unit - networks, 3)).a, 1, -2);
    compare(432, ((unit * 2 + networks) * s * 4 / power(unit - networks, 5)).a, 1, -3);
    compare(527, ((unit * 13 + networks * 14 + networks * networks * 3) * s * 4 / power(unit - networks, 7)).a, 1, -4);

    const Ordinary eisenstein = series(M, [](ll n) {  // 1 - 504 (the sum of sigma_5(n) x^n)
        Num sum = 0;
        for (ll d = 1; d <= n; d++) if (n % d == 0) sum = sum + Num(d) * d * d * d * d;
        return n == 0 ? Num(1) : sum * -504;
    });
    compare(706, (unit / eisenstein).a);

    // A001659 by its definition, the sum of x^k / ((1 + x)^k - x^k)
    Ordinary bracket = unit * 0, up = unit;
    for (ll k = 1; k < M; k++) {
        up = up * (unit + x);
        const Ordinary x_k = series(M, [=](ll n) { return n == k; });
        bracket = bracket + x_k / (up - x_k);
    }
    compare(1659, bracket.a);

    // A001002: A = 1 + x A^2 + x^2 A^3, and A000912: c(x) - x c(x^2), where c = 1 + x c^2
    Ordinary dissections = unit, catalan = unit;
    for (ll round = 0; round < 60; round++) {
        dissections = unit + x * dissections * dissections + x * x * power(dissections, 3);
        catalan = unit + x * catalan * catalan;
    }
    dissections.a.resize(60);
    compare(1002, dissections.a);
    vector<Num> difference(catalan.a.begin(), catalan.a.begin() + 60);
    for (ll n = 1; n < 60; n += 2) difference[n] = difference[n] - catalan.a[n / 2];
    compare(912, difference);
}

// ---- other definitions ----

struct Rational {  // in lowest terms, bottom > 0
    BigInt top, bottom;
    Rational(BigInt t, BigInt b = 1) {
        Limits limits;
        const BigInt divisor = big_gcd(t, b, limits);
        top = t / divisor;
        bottom = b / divisor;
    }
    friend Rational operator+(const Rational &x, const Rational &y) {
        return {x.top * y.bottom + y.top * x.bottom, x.bottom * y.bottom};
    }
    friend Rational operator*(const Rational &x, const Rational &y) { return {x.top * y.top, x.bottom * y.bottom}; }
};

static BigInt odd_part(BigInt v) {
    while (!v.is_odd()) v = v / 2;
    return v;
}

static void test_polynomials() {
    const ll N = 45;
    using Polynomial = vector<Num>;  // the coefficient of x^i is at i
    auto combine = [](const Polynomial &x_times, const Num &a, const Polynomial &p, const Num &b, const Polynomial &q,
                      const Num &c) {  // a x (the first) + b p + c q
        Polynomial result(x_times.size() + 1);
        for (size_t i = 0; i < x_times.size(); i++) result[i + 1] = x_times[i] * a;
        for (size_t i = 0; i < p.size(); i++) result[i] = result[i] + p[i] * b;
        for (size_t i = 0; i < q.size(); i++) result[i] = result[i] + q[i] * c;
        return result;
    };
    // Bessel polynomials: y_n = (2n - 1) x y_(n-1) + y_(n-2). Laguerre, times n!: L_n = (2n - 1 - x) L_(n-1) - (n - 1)^2 L_(n-2)
    vector<Polynomial> bessel{{1}, {1, 1}}, laguerre{{1}, {1, -1}};
    for (ll n = 2; n < N; n++) {
        bessel.push_back(combine(bessel[n - 1], 2 * n - 1, bessel[n - 2], 1, {}, 0));
        laguerre.push_back(combine(laguerre[n - 1], -1, laguerre[n - 1], 2 * n - 1, laguerre[n - 2], -(n - 1) * (n - 1)));
    }
    for (ll n = 4; n < N; n++) {
        compare_one(1880, n, bessel[n][n - 4]);
        compare_one(1811, n, laguerre[n][4]);
    }
    for (ll n = 5; n < N; n++) {
        compare_one(1881, n, bessel[n][n - 5]);
        compare_one(1812, n, -laguerre[n][5]);
    }
    // (2x)^m in Hermite polynomials, from 2x H_k = H_(k+1) + 2k H_(k-1)
    vector<Num> hermite{1};
    for (ll m = 1; m < 2 * N; m++) {
        vector<Num> next(m + 1);
        for (ll k = 0; k < m; k++) {
            next[k + 1] = next[k + 1] + hermite[k];
            if (k) next[k - 1] = next[k - 1] + hermite[k] * (2 * k);
        }
        hermite = next;
        if (m % 2 == 0) compare_one(1814, m / 2, hermite[2]);
    }
    // x^m in Legendre polynomials, from x P_k = ((k + 1) P_(k+1) + k P_(k-1)) / (2k + 1)
    vector<Rational> legendre{Rational(1)};
    Num central = 1;  // binomial(2m, m)
    for (ll m = 0; m < 2 * N; m++) {
        for (ll k = m % 2; k <= min(m, 4LL); k += 2) {
            Rational expected = legendre[k] * Rational(odd_part(central.to_big()));
            CHECK(expected.bottom == BigInt(1));
            compare_one(1795 + (int)k, m / 2, expected.top);
        }
        vector<Rational> next(m + 2, Rational(0));
        for (ll k = 0; k <= m; k++) {
            next[k + 1] = next[k + 1] + legendre[k] * Rational(k + 1, 2 * k + 1);
            if (k) next[k - 1] = next[k - 1] + legendre[k] * Rational(k, 2 * k + 1);
        }
        legendre = next;
        central = central * (2 * (2 * m + 1)) / (m + 1);
    }
}

static void test_other_definitions() {
    // (1 - x)^(-1/2) and (1 - x)^(-3/2): each coefficient from the one before
    Rational root(1), cubed(1);
    for (ll n = 0; n < 80; n++) {
        compare_one(1790, n, root.top);
        compare_one(1803, n, cubed.top);
        root = root * Rational(2 * n + 1, 2 * n + 2);
        cubed = cubed * Rational(2 * n + 3, 2 * n + 2);
    }

    // A000965: the coefficients c(n) of x^(2n) in sinh(x) / sin(x), from c(x) sin(x) = sinh(x), then times (2n)!
    vector<Rational> c;
    vector<BigInt> factorial{1};
    for (ll n = 1; n < 100; n++) factorial.push_back(factorial.back() * n);
    for (ll n = 0; n < 40; n++) {
        Rational next(1, factorial[2 * n + 1]);
        for (ll k = 1; k <= n; k++) next = next + c[n - k] * Rational(k % 2 ? 1 : -1, factorial[2 * k + 1]);
        c.push_back(next);
        compare_one(965, n, (next * Rational(factorial[2 * n])).top);
    }

    // The triangle A059366 has 2^n n! times the average of binomial(n, k) cos(t)^(2k) sin(t)^(2n - 2k) over a circle.
    // With z = e^(it), that average is the constant term of (z + 1/z)^(2k) (z - 1/z)^(2n - 2k) (-1)^(n - k) / 4^n.
    auto entry = [&](ll n, ll k) {
        vector<Num> p{1};  // times z^(2n)
        for (ll i = 0; i < 2 * n; i++) {
            p.resize(p.size() + 2);
            for (size_t j = p.size() - 1; j >= 2; j--) p[j] = p[j - 2] + (i < 2 * k ? p[j] : -p[j]);
            if (i >= 2 * k) p[0] = -p[0], p[1] = -p[1];
        }
        Num sum = (n - k) % 2 ? -p[2 * n] : p[2 * n];
        sum = sum * CHOOSE[n][k] * factorial[n];
        for (ll i = 0; i < n; i++) sum = sum / 2;  // 2^n / 4^n
        return sum;
    };
    for (ll n = 0; n < 40; n++) {
        if (n >= 2) compare_one(1194, n, entry(n, 2));
        if (n >= 3) compare_one(1756, n, entry(n, 3));
        compare_one(1757, n, entry(n, n / 2));
    }

    // A000275 counts pairs of permutations that never rise at the same place
    for (int n = 0; n <= 6; n++) {
        vector<int> order(n);
        iota(order.begin(), order.end(), 0);
        map<int, ll> with_rises;  // how many permutations have rises exactly at these places
        do {
            int rises = 0;
            for (int i = 0; i + 1 < n; i++) rises |= (order[i] < order[i + 1]) << i;
            with_rises[rises]++;
        } while (next_permutation(order.begin(), order.end()));
        ll pairs = 0;
        for (auto [p, count] : with_rises)
            for (auto [q, other] : with_rises) pairs += (p & q) == 0 ? count * other : 0;
        compare_one(275, n, pairs);
    }
    // and beyond that, 1 = J0 / J0: the sum of (-1)^k binomial(n, k)^2 a(n - k) is 0 for n > 0
    vector<Num> bessel{1};
    for (ll n = 1; n < 60; n++) {
        Num sum = 0;
        for (ll k = 1; k <= n; k++) sum = sum + CHOOSE[n][k] * CHOOSE[n][k] * bessel[n - k] * (k % 2 ? 1 : -1);
        bessel.push_back(sum);
    }
    compare(275, bessel);

    for (ll n = 0; n < 1000; n++) {
        ll roots = 0, one = 0, two = 0;
        for (ll m = -32; m <= 32; m++) roots += m * m == n;
        compare_one(122, n, roots);
        for (ll d = 1; d <= n; d++)
            if (n % d == 0) one += d % 3 == 1, two += d % 3 == 2;
        if (n) compare_one(1817, n, one);
        if (n) compare_one(1822, n, two);
    }
}

// ---- large n, by a second method ----

// The tangent or secant numbers by the method of Brent and Harvey, "Fast computation of Bernoulli, tangent and secant
// numbers", 2011, algorithms 3 and 4. It is exact and only multiplies by small factors.
static vector<BigInt> tangents_step_by_step(ll count) {
    vector<BigInt> t{1};
    for (ll k = 1; k < count; k++) t.push_back(t.back() * k);
    for (ll k = 1; k < count; k++)
        for (ll j = k; j < count; j++) t[j] = t[j - 1] * (j - k) + t[j] * (j - k + 2);
    return t;
}
static vector<BigInt> secants_step_by_step(ll count) {
    vector<BigInt> s{1};
    for (ll k = 1; k < count; k++) s.push_back(s.back() * k);
    for (ll k = 1; k < count; k++)
        for (ll j = k + 1; j < count; j++) s[j] = s[j - 1] * (j - k) + s[j] * (j - k + 1);
    return s;
}

static void test_bernoulli_numbers() {
    Limits limits;
    const ll most = 601;
    const vector<BigInt> tangents = tangents_step_by_step(most), secants = secants_step_by_step(most);
    for (ll count : {1LL, 2LL, 3LL, 4LL, 17LL, 130LL, most}) {
        CHECK(tangent_numbers(count, limits) == vector<BigInt>(tangents.begin(), tangents.begin() + count));
        CHECK(secant_numbers(count, limits) == vector<BigInt>(secants.begin(), secants.begin() + count));
        // |B(2k)| = 2k T(k) / (4^k (4^k - 1)), in lowest terms
        const ll last = count - 1;
        const EvenBernoulliNumbers even = even_bernoulli_numbers(last, limits);
        CHECK_EQUAL((ll)even.numerators.size(), last + 1);
        CHECK_EQUAL((ll)even.denominators.size(), last + 1);
        CHECK(even.numerators[0] == BigInt(1) && product_of(even.denominators[0], limits) == BigInt(1));
        for (ll k = 1; k <= last; k++) {
            const BigInt power = big_pow(4, k, limits), bottom = product_of(even.denominators[k], limits);
            const BigInt expected = tangents[k - 1] * (2 * k) * bottom, top = even.numerators[k] * (k % 2 ? 1 : -1);
            CHECK(top * power * (power - BigInt(1)) == expected);
            CHECK(big_gcd(top, bottom, limits) == BigInt(1));
        }
    }
    const vector<BigInt> even = even_bernoulli_numbers(200, limits).numerators;
    vector<Num> numerators{1, -1}, up_down;
    for (ll n = 2; n <= 400; n++) numerators.push_back(n % 2 ? BigInt(0) : even[n / 2]);
    for (ll n = 0; n <= 400; n++) up_down.push_back(n % 2 ? tangents[n / 2] : secants[n / 2]);
    compare(27641, numerators);
    compare(111, up_down);
}

static void test_large() {
    Limits limits;
    // a(n) from a(n - 1) and a(n - 2), which follows from a differential equation for the generating function
    auto recurrence = [](ll n, Num before, Num now, const function<pair<ll, ll>(ll)> &factors, bool alternating = false) {
        for (ll i = 2; i <= n; i++) {
            auto [b, a] = factors(i);
            Num next = now * a + before * b + (alternating ? i % 2 ? -1 : 1 : 0);
            before = now;
            now = next;
        }
        return now;
    };
    const ll big = 6000;
    for (auto [id, c] : {pair{354, 2}, {180, 3}, {1907, 4}})  // (1 - cx) A = e^-x
        compare_one(id, big, recurrence(big, 1, c - 1, [c = c](ll n) { return pair(0LL, c * n); }, true));
    compare_one(1464, big, recurrence(big, 1, -1, [](ll n) { return pair(1 - n, -1LL); }));
    compare_one(902, big, recurrence(big, 1, 2, [](ll n) { return pair(2 * n - 2, 2LL); }) / 2);
    compare_one(1340, big, recurrence(big, 2, 8, [](ll n) { return pair(1 - n, n + 3); }));

    // (1 + tan x) / (1 - tan x) = sec 2x + tan 2x, cos x / (cos x - sin x) is half of that plus 1/2, and
    // cos(x)^2 / cos 2x = (1 + sec 2x) / 2.
    const Num up_down = secants_step_by_step(601).back();
    compare_one(831, 1200, up_down * big_pow(2, 1200, limits));
    compare_one(828, 1200, up_down * big_pow(2, 1199, limits));
    compare_one(819, 600, up_down * big_pow(2, 1199, limits));
    compare_one(816, 600, up_down * big_pow(2, 1199, limits));
    const Num tangent = tangents_step_by_step(501).back();  // a(n) = (-1)^n n T(n) / 4^(n - 1)
    compare_one(1469, 501, -(tangent * 501 / big_pow(4, 500, limits)));

    // These powers of eta are Hecke eigenforms, if x^n stands for q^(dn + 1): b(pq) = b(p) b(q) for primes p and q
    for (auto [id, d] : {pair{727, 6}, {729, 4}, {731, 3}, {735, 2}}) {
        auto b = [&, id = id, d = d](ll index) { return Num(value(id, (index - 1) / d)); };
        CHECK(!b(1009).is_zero());
        CHECK_EQUAL(b(1009LL * 997).to_string(), (b(1009) * b(997)).to_string());
    }

    CHECK_EQUAL(value(122, 1000000007LL * 1000000007), "2");
    CHECK_EQUAL(value(1817, 7 * 7 * 7 * 25 * 11 * 27), "12");  // 4 powers of 7; 1, 25 and 5 * 11 of 25 * 11
    CHECK_EQUAL(value(1822, 7 * 7 * 7 * 25 * 11 * 27), "12");
    CHECK_EQUAL(value(1790, 1 << 20), (Num(value(1795, 1 << 19)) * ((1 << 20) + 1)).to_string());  // the same binomial
    CHECK_EQUAL(value(457, 100000000), "too large");
    CHECK_EQUAL(value(1811, 100000000), "too large");
    CHECK_EQUAL(value(1814, 100000000), "too large");
    CHECK_EQUAL(value(90, 6001), "too large");
}

// ---- the method itself ----

static string row_value(const GeneratingFunction &row, ll n, ll max_digits = 1000000) {
    Limits limits(nullptr, 0, max_digits);
    try {
        const NativeSequence sequence = from_generating_function(row);
        const Num alone = sequence.compute(n, limits), last = sequence.list(n, limits).back();
        return alone == last ? alone.to_string() : "two different values";
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
    catch (const exception &error) {
        return error.what();
    }
}

// Compares Field's SIMD transform and pointwise_mul against the scalar fallback across primes and lengths.
static void test_simd_transform() {
    Limits no_limits;
    unsigned rng = 1;
    for (ll below : {1LL << 30, 800000000LL, (1LL << 29) + 1000000LL}) {
        const uint32_t prime = Field::prime_for(2048, below);
        const Field f(prime, 2048, no_limits);
        for (size_t n : {8u, 16u, 32u, 64u, 128u, 256u, 1024u, 4096u}) {
            for (bool largest : {false, true}) {
                Series a(n), b(n);
                for (size_t i = 0; i < n; i++) {
                    a[i] = largest ? f.p - 1 : (rng = rng * 1103515245u + 12345u) % f.p;
                    b[i] = largest ? f.p - 1 : (rng = rng * 1103515245u + 12345u) % f.p;
                }
                Series simd_a = a, scalar_a = a;
                f.transform(simd_a);
                f.transform_scalar(scalar_a);
                CHECK(simd_a == scalar_a);

                Series simd_b = b, scalar_b = b;
                f.transform(simd_b);
                f.transform_scalar(scalar_b);
                CHECK(simd_b == scalar_b);

                f.pointwise_mul(simd_a, simd_b);
                for (size_t i = 0; i < n; i++) scalar_a[i] = f.mul(scalar_a[i], scalar_b[i]);
                f.transform_back(simd_a);
                f.transform_back_scalar(scalar_a);
                CHECK(simd_a == scalar_a);

                // Round-trip transform_back(transform(a)) == a
                Series round = a;
                f.transform(round);
                f.transform_back(round);
                CHECK(round == a);
            }
        }
    }
}

// The tables of a Field against their definitions, for new ones and for those that are there already.
static void test_fields() {
    Limits limits;
    for (ll size : {1, 4, 5, 100, 3000}) {
        ll below = 1 << 30, step = 8;
        while (step < 2 * size) step *= 2;
        for (int time = 0; time < 3; time++) {
            const uint32_t prime = Field::prime_for(size, below);
            CHECK(prime < below && prime % step == 1 && is_prime(prime));
            for (ll between = prime + step; between < below; between += step) CHECK(!is_prime(between));
            CHECK_EQUAL(Field::prime_for(size, below), prime);
            CHECK_EQUAL(Field::prime_for(size, prime + 1), prime);  // from a number that isn't one of the primes
            const Field f(prime, size, limits), again(prime, size, limits);
            CHECK_EQUAL(f.size(), max(size, 2LL));
            CHECK(f.inverse(1) == f.one() && f.factorial(0) == f.one() && f.inverse_factorial(0) == f.one());
            for (ll n = 1; n < f.size(); n++) {
                CHECK(f.mul(f.inverse(n), f.from(n)) == f.one() && again.inverse(n) == f.inverse(n));
                CHECK(f.factorial(n) == f.mul(f.factorial(n - 1), f.from(n)));
                CHECK(f.mul(f.factorial(n), f.inverse_factorial(n)) == f.one());
            }
            CHECK(f.mul(f.imaginary_unit(), f.imaginary_unit()) == f.negative(f.one()));
            for (ll value : {0LL, 1LL, -1LL, (ll)prime - 1, (ll)prime, -(ll)prime, LLONG_MAX, LLONG_MIN})
                CHECK_EQUAL((ll)f.remainder(f.from(value)), (value % (ll)prime + prime) % prime);
            below = prime;
        }
    }
    // More tables than there is room for, so that some are made again
    for (int time = 0; time < 2; time++)
        for (ll size : {1 << 19, 1 << 18, 1 << 19, 100}) {
            const uint32_t first = Field::prime_for(size), second = Field::prime_for(size, first);
            const Field f(first, size, limits), g(second, size, limits);
            for (const Field *field : {&f, &g})
                CHECK(field->mul(field->inverse(size - 1), field->from(size - 1)) == field->one());
        }
}

// Sums over columns with SIMD, without it, and one product after the other.
static void test_column_sums() {
    unsigned rng = 1;
    for (size_t count : {0, 1, 2, 15, 16, 17, 32, 33, 100, 1000}) {
        for (bool largest : {false, true}) {
            auto next = [&] { return largest ? (1u << 30) - 1 : (rng = rng * 1103515245u + 12345u) >> 2; };
            vector<unsigned> rows(count * ColumnSums::COLUMNS), weights(count);
            for (unsigned &x : rows) x = next();
            for (unsigned &x : weights) x = next();
            const ColumnSums fast = column_sums(rows.data(), weights.data(), count);
            const ColumnSums slow = column_sums_without_simd(rows.data(), weights.data(), count);
            CHECK(fast.low == slow.low && fast.high == slow.high);
            for (size_t column = 0; column < ColumnSums::COLUMNS; column++) {
                unsigned __int128 sum = 0;
                for (size_t i = 0; i < count; i++) sum += (ull)rows[i * ColumnSums::COLUMNS + column] * weights[i];
                CHECK(sum == fast.low[column] + ((unsigned __int128)fast.high[column] << 32));
            }
        }
    }
}

// Sums of rows modulo p with SIMD, without it, and one number after the other.
static void test_sums_of_rows() {
    unsigned rng = 1;
    for (unsigned p : {(1u << 30) - 35, 998244353u, 7u})
        for (size_t count : {0, 1, 3, 4, 5, 7, 8, 9, 15, 16, 17, 100}) {
            for (size_t row_count : {0, 1, 2, 3, 4, 5, 7, 27}) {
                for (bool largest : {false, true}) {
                    vector<vector<unsigned>> rows(row_count, vector<unsigned>(count));
                    vector<const unsigned *> starts;
                    for (vector<unsigned> &row : rows) {
                        for (unsigned &x : row) x = largest ? p - 1 : ((rng = rng * 1103515245u + 12345u) >> 2) % p;
                        starts.push_back(row.data());
                    }
                    vector<unsigned> fast(count + 1, 123), slow = fast;  // the last one must stay as it is
                    sum_of_rows(fast.data(), starts.data(), row_count, count, p);
                    sum_of_rows_without_simd(slow.data(), starts.data(), row_count, count, p);
                    CHECK(fast == slow && fast[count] == 123);
                    ull all = 0;
                    for (size_t i = 0; i < count; i++) {
                        ull sum = 0;
                        for (const vector<unsigned> &row : rows) sum += row[i];
                        CHECK(fast[i] == sum % p);
                        all += fast[i];
                    }
                    CHECK(sum_of_numbers(fast.data(), count) == all);
                }
            }
        }
}

// The same for the sum of a[i] b[count - 1 - i].
static void test_reversed_products() {
    unsigned rng = 1;
    for (size_t count : {0, 1, 3, 4, 7, 8, 9, 15, 16, 17, 127, 128, 129, 1000, 1003}) {
        for (bool largest : {false, true}) {
            auto next = [&] { return largest ? (1u << 30) - 1 : (rng = rng * 1103515245u + 12345u) >> 2; };
            vector<unsigned> a(count), b(count);
            for (unsigned &x : a) x = next();
            for (unsigned &x : b) x = next();
            unsigned __int128 sum = 0;
            for (size_t i = 0; i < count; i++) sum += (ull)a[i] * b[count - 1 - i];
            const SplitSum fast = reversed_products(a.data(), b.data(), count);
            const SplitSum slow = reversed_products_without_simd(a.data(), b.data(), count);
            CHECK(sum == fast.low + ((unsigned __int128)fast.high << 32));
            CHECK(sum == slow.low + ((unsigned __int128)slow.high << 32));
        }
    }
}

// Multiples of a list added to another one, with SIMD, without it, and one number after the other.
static void test_multiples() {
    unsigned rng = 1;
    for (ll below : {1LL << 30, 800000000LL, (1LL << 29) + 1000000LL}) {
        Limits no_limits;
        const Field f(Field::prime_for(100, below), 100, no_limits);
        auto next = [&] { return (rng = rng * 1103515245u + 12345u) % f.p; };
        for (size_t count : {0, 1, 3, 4, 5, 7, 8, 9, 15, 16, 17, 100, 1003}) {
            for (Residue factor : {0u, 1u, f.one(), f.negative(f.one()), f.p - 1, next(), next()}) {
                for (bool largest : {false, true}) {
                    Series from(count), to(count + 1);  // the last one must stay as it is
                    for (Residue &x : from) x = largest ? f.p - 1 : next();
                    for (Residue &x : to) x = largest ? f.p - 1 : next();
                    Series expected = to, fast = to, slow = to;
                    for (size_t i = 0; i < count; i++)
                        expected[i] = (Residue)(((ull)from[i] * f.remainder(factor) + to[i]) % f.p);
                    f.add_multiple(fast.data(), from.data(), count, factor);
                    const unsigned plain = f.remainder(factor), quotient = (unsigned)(((ull)plain << 32) / f.p);
                    add_multiple_without_simd(slow.data(), from.data(), count, plain, quotient, f.p);
                    CHECK(fast == expected && slow == expected);
                }
            }
        }
    }
}

// Reversed series put into the original, and a(b(x)) against the sum of a[k] b^k, one product after the other.
static void test_reverse_and_compose() {
    Limits limits;
    unsigned rng = 1;
    for (size_t size : {1, 2, 3, 8, 9, 17, 90, 91, 150, 400}) {
        const Field f(Field::prime_for((ll)size), (ll)size, limits);
        for (size_t gap : {1, 7}) {  // between terms that aren't 0
            Series a(size), b(size), x(size);
            for (size_t i = 0; i < size; i++) a[i] = f.from(rng = rng * 1103515245u + 12345u);
            for (size_t i = 1; i < size; i += gap) b[i] = f.from(rng = rng * 1103515245u + 12345u);
            if (size > 1) x[1] = f.one();
            const Series reversed = reverse(f, b);
            CHECK(compose(f, b, reversed) == x && compose(f, reversed, b) == x);
            Series sum(size), power(size);
            power[0] = f.one();
            for (size_t k = 0; k < size; k++) {
                for (size_t i = k; i < size; i++) sum[i] = f.add(sum[i], f.mul(a[k], power[i]));
                Series next(size);
                for (size_t i = k; i < size; i++)
                    for (size_t j = 1; i + j < size; j += gap) next[i + j] = f.add(next[i + j], f.mul(power[i], b[j]));
                power = std::move(next);
            }
            CHECK(compose(f, a, b) == sum);
        }
    }
}

// Products, divisions, exp and log around the lengths where another method starts, with many terms and with few.
static void test_short_series() {
    Limits limits;
    unsigned rng = 1;
    for (ll size : {1, 2, 15, 89, 90, 91, 300, 301, 899, 900, 901, 1799, 1800, 1801, 2500}) {
        const Field f(Field::prime_for(size), size, limits);
        for (ll gap : {1, 6, 30, 200}) {  // between terms that aren't 0
            Series a((size_t)size), b((size_t)size);
            for (ll i = 0; i < size; i++) a[(size_t)i] = f.from(rng = rng * 1103515245u + 12345u);
            for (ll i = 0; i < size; i += gap) b[(size_t)i] = f.from(rng = rng * 1103515245u + 12345u);
            b[0] = f.one();
            Series product((size_t)size);
            for (size_t i = 0; i < b.size(); i++)
                for (size_t j = 0; b[i] && i + j < product.size(); j++)
                    product[i + j] = f.add(product[i + j], f.mul(b[i], a[j]));
            CHECK(multiply(f, a, b) == product && multiply(f, b, a) == product);
            CHECK(divide(f, product, b) == a);
            const Series l = log(f, b);  // b l' = b'
            CHECK(derivative(f, b) == multiply(f, b, derivative(f, l)));
            CHECK(exp(f, l) == b);
            Series few = b;  // exp of few terms
            few[0] = 0;
            CHECK(log(f, exp(f, few)) == few);
        }
    }
}

// Whole numbers and fractions of all lengths, in any order, from their remainders.
static void test_numbers_from_remainders() {
    Limits limits;
    unsigned rng = 1;
    auto random_number = [&](size_t digits) {
        string text = "1";
        while (text.size() < digits) text += (char)('0' + (rng = rng * 1103515245u + 12345u) / 65536 % 10);
        return rng / 65536 % 2 ? -BigInt(text) : BigInt(text);
    };
    auto check = [&](const vector<BigInt> &numbers) {
        const auto found = whole_numbers(numbers.size(), 100, [&](const Field &f) {
            Series remainders;
            for (const BigInt &number : numbers) remainders.push_back(f.from(Num(number)));
            return remainders;
        }, limits);
        CHECK(found == numbers);
    };
    for (size_t count : {1, 15, 16, 17, 33}) {
        check(vector<BigInt>(count));  // zeros
        check(vector<BigInt>(count, BigInt(-1)));
        for (size_t most : {1, 9, 30, 300, 600}) {
            vector<BigInt> numbers;
            for (size_t i = 0; i < count; i++)
                numbers.push_back(i % 7 == 3 ? BigInt(0) : random_number(1 + rng / 65536 % most));
            check(numbers);
        }
    }
    vector<BigInt> all;  // up to 160 primes, so that every number of digits comes up
    for (size_t digits = 1; digits < 1400; digits += 3) all.push_back(random_number(digits));
    check(all);
    reverse(all.begin(), all.end());
    check(all);
    check({random_number(20000)});

    vector<pair<BigInt, BigInt>> fractions_wanted{{0, 1}, {-1, 1}, {1, 3}};
    for (size_t digits = 1; digits < 900; digits += 23) {
        const BigInt top = random_number(digits), bottom = random_number(900 - digits);
        BigInt divisor = big_gcd(top, bottom, limits);
        if (bottom < BigInt(0)) divisor = -divisor;
        fractions_wanted.push_back({top / divisor, bottom / divisor});
    }
    CHECK(fractions(fractions_wanted.size(), 100, [&](const Field &f) {
        Series remainders;
        for (const auto &[top, bottom] : fractions_wanted)
            remainders.push_back(f.divide(f.from(Num(top)), f.from(Num(bottom))));
        return remainders;
    }, limits) == fractions_wanted);
}

static void test_method() {
    test_fields();
    test_simd_transform();
    test_column_sums();
    test_sums_of_rows();
    test_reversed_products();
    test_multiples();
    test_reverse_and_compose();
    test_short_series();
    test_numbers_from_remainders();
    auto ordinary = [](const string &text, ll n) { return row_value({.id = 1, .offset = 0, .largest = 9999, .text = text}, n); };
    auto exponential = [](const string &text, ll n) {
        return row_value({.id = 1, .offset = 0, .largest = 9999, .text = text, .factorials = 1}, n);
    };
    CHECK_EQUAL(ordinary("1/(1-x-x^2)", 100), "573147844013817084101");
    CHECK_EQUAL(ordinary("-1/(1-x-x^2)", 100), "-573147844013817084101");
    CHECK_EQUAL(ordinary("1/(1-1000000007*x)", 3), "1000000021000000147000000343");
    CHECK_EQUAL(ordinary("(1-sqrt(1-4*x))/(2*x)", 10), "16796");
    CHECK_EQUAL(ordinary("reverse(x-x^2)/x", 10), "16796");
    CHECK_EQUAL(ordinary("reverse(x-x^2-x^3)/x", 600), value(1002, 600));
    CHECK_EQUAL(ordinary("(1-4*x)^(-1/2)", 5), "252");
    CHECK_EQUAL(ordinary("(1-4*x)^(-3/2)", 2), "30");
    CHECK_EQUAL(ordinary("(2+x)^3", 1), "12");
    CHECK_EQUAL(ordinary("(x+x^2)^3", 4), "3");
    CHECK_EQUAL(ordinary("7", 0), "7");
    CHECK_EQUAL(ordinary("7", 1), "0");
    CHECK_EQUAL(ordinary("euler(x/(1-x))", 100), "190569292");  // partitions, three ways
    CHECK_EQUAL(ordinary("1/eta(x)", 100), "190569292");
    CHECK_EQUAL(ordinary("1+sum(n=1,x^n^2/eta(x)*eta(x))", 9), "1");
    CHECK_EQUAL(ordinary("eta(x^2)^5/eta(x)^2/eta(x^4)^2", 400), "2");  // theta_3
    CHECK_EQUAL(ordinary("sum(n=1,n^3*x^n/(1-x^n))", 12), "2044");  // sigma_3
    CHECK_EQUAL(ordinary("A001160", 12), "257908");
    CHECK_EQUAL(exponential("exp(x)", 50), "1");
    CHECK_EQUAL(exponential("exp(exp(x)-1)", 10), "115975");
    CHECK_EQUAL(exponential("log(1/(1-x))", 21), "2432902008176640000");
    CHECK_EQUAL(exponential("cosh(x)^2-sinh(x)^2+sin(x)^2+cos(x)^2", 0), "2");
    CHECK_EQUAL(exponential("cosh(x)^2-sinh(x)^2+sin(x)^2+cos(x)^2", 40), "0");
    CHECK_EQUAL(exponential("tan(x)", 9), "7936");
    CHECK_EQUAL(exponential("tan(x)-sin(x)/cos(x)", 300), "0");

    // long series, where products use the transform: these have to be 0 or 1
    CHECK_EQUAL(ordinary("exp(log(1/eta(x)))*eta(x)", 3000), "0");
    CHECK_EQUAL(ordinary("(1/eta(x))^(1/3)*(1/eta(x))^(2/3)-1/eta(x)", 3000), "0");
    CHECK_EQUAL(exponential("sin(x/(1-x))^2+cos(x/(1-x))^2", 500), "0");

    // what can't work is an error, not a wrong number
    CHECK_EQUAL(ordinary("1/x", 3), "the generating function isn't a power series");
    CHECK_EQUAL(ordinary("1/(x-x)", 3), "the generating function divides by 0");
    CHECK_EQUAL(ordinary("log(2+x)", 3), "log needs a series that starts with 1");
    CHECK_EQUAL(ordinary("exp(1+x)", 3), "exp needs a series that starts with 0");
    CHECK_EQUAL(ordinary("euler(1+x)", 3), "the Euler transform needs a series that starts with 0");
    CHECK_EQUAL(ordinary("reverse(1+x)", 3), "this series can't be reversed");
    CHECK_EQUAL(ordinary("eta(x+x^2)", 3), "eta needs a multiple of a power of x");
    CHECK_EQUAL(ordinary("2^x", 3), "log needs a series that starts with 1");
    CHECK_EQUAL(ordinary("A000001", 3), "a sequence in the formula isn't there");
    for (string bad : {"1/(1-x", "y", "exp x", "A45", "sum(n=1)", "2x"})
        CHECK_EQUAL(ordinary(bad, 3), "cannot read the formula " + bad);
    // 1/8 is never whole, so there is no end to its digits
    CHECK_EQUAL(row_value({.id = 1, .offset = 0, .largest = 9, .text = "1/(2-x)"}, 2, 2000), "too large");
    CHECK_EQUAL(row_value({.id = 1, .offset = 0, .largest = 9999, .text = "1/(1-10*x)"}, 3000, 2000), "too large");
}

// ---- equations for the generating function ----

static string solved(const string &text, ll n, int factorials = 0) {
    return row_value({.id = 1, .offset = 0, .largest = 9999, .text = text, .factorials = factorials}, n);
}

// Each kind of series that is calculated one coefficient after the other, against the same with all coefficients of A at
// once. For those, A is a random series, and its next coefficient is only told after the one that depends on it.
static void test_online_series() {
    using Part = OnlineSeries::Part;
    struct Case {
        size_t start;  // how many coefficients of A it knows at first, of which the ones before the last are 0
        function<Part(OnlineSeries &, Part)> online;
        function<Series(const Field &, const Series &)> at_once;
        size_t later = 0;  // the coefficient of x^n depends on the one of x^(n + later) in A
    };
    Limits limits;
    static constexpr ll SIZE = 40;
    const Field f(Field::prime_for(SIZE), SIZE, limits);
    const Series y = [&] {  // another series, 1 + 2 x + 3 x^2 + ...
        Series result;
        for (ll n = 1; n <= SIZE; n++) result.push_back(f.from(n));
        return result;
    }();
    auto times_x = [&](Series a, size_t power) {
        a.insert(a.begin(), power, 0);
        a.resize(SIZE);
        return a;
    };
    const Series x_y = times_x(y, 1);
    auto sine = [&](const Series &a, bool hyperbolic, int sign) {  // the cosine for 1
        const Residue i = hyperbolic ? f.one() : f.imaginary_unit();
        const Series up = exp(f, scale(f, a, i)), down = exp(f, scale(f, a, f.negative(i)));
        return scale(f, sign > 0 ? add(f, up, down) : subtract(f, up, down),
                     f.divide(f.inverse(2), sign > 0 ? f.one() : i));
    };
    const vector<Case> cases{
        {1, [&](OnlineSeries &all, Part a) { return all.sum(all.scale(a, f.from(3)), all.constant(y)); },
         [&](const Field &, const Series &a) { return add(f, scale(f, a, f.from(3)), y); }},
        {1, [&](OnlineSeries &all, Part a) { return all.sum(a, all.number(f.from(5))); },
         [&](const Field &, Series a) { a[0] = f.add(a[0], f.from(5)); return a; }},
        {1, [&](OnlineSeries &all, Part a) { return all.product(all.product(a, a), all.shift(a, 2)); },
         [&](const Field &, const Series &a) { return times_x(power(f, a, 3, 1), 2); }},
        {3, [&](OnlineSeries &all, Part a) { return all.product(all.constant(x_y), a); },
         [&](const Field &, const Series &a) { return multiply(f, x_y, a); }},
        {1, [&](OnlineSeries &all, Part a) { return all.quotient(all.constant(y), a); },
         [&](const Field &, const Series &a) { return divide(f, y, a); }},
        {2, [&](OnlineSeries &all, Part a) { return all.quotient(all.product(a, all.constant(y)), all.constant(x_y)); },
         [&](const Field &, const Series &a) { return divide(f, multiply(f, a, y), x_y); }, 1},
        {2, [&](OnlineSeries &all, Part a) { return all.quotient(all.constant(x_y), a); },
         [&](const Field &, const Series &a) { return divide(f, x_y, a); }, 1},
        {1, [&](OnlineSeries &all, Part a) { return all.power(a, -7, 1); },
         [&](const Field &, const Series &a) { return power(f, a, -7, 1); }},
        {1, [&](OnlineSeries &all, Part a) { return all.power(a, -2, 3); },
         [&](const Field &, const Series &a) { return power(f, a, -2, 3); }},
        {3, [&](OnlineSeries &all, Part a) { return all.power(a, 5, 2); },
         [&](const Field &, const Series &a) { return power(f, a, 5, 2); }},
        {3, [&](OnlineSeries &all, Part a) { return all.sum(all.power(a, 4, 1), all.power(a, 0, 1)); },
         [&](const Field &, const Series &a) { return add(f, power(f, a, 4, 1), power(f, a, 0, 1)); }},
        {2, [&](OnlineSeries &all, Part a) { return all.exp(a); },
         [&](const Field &, const Series &a) { return exp(f, a); }},
        {1, [&](OnlineSeries &all, Part a) { return all.log(a); },
         [&](const Field &, const Series &a) { return log(f, a); }},
        {2, [&](OnlineSeries &all, Part a) { return all.sine(a, false); },
         [&](const Field &, const Series &a) { return sine(a, false, -1); }},
        {2, [&](OnlineSeries &all, Part a) { return all.cosine(a, false); },
         [&](const Field &, const Series &a) { return sine(a, false, 1); }},
        {2, [&](OnlineSeries &all, Part a) { return all.sine(a, true); },
         [&](const Field &, const Series &a) { return sine(a, true, -1); }},
        {2, [&](OnlineSeries &all, Part a) { return all.cosine(a, true); },
         [&](const Field &, const Series &a) { return sine(a, true, 1); }},
        {1, [&](OnlineSeries &all, Part a) { return all.derivative(a); },
         [&](const Field &, const Series &a) { return derivative(f, a); }, 1},
        {1, [&](OnlineSeries &all, Part a) { return all.integral(all.product(a, a)); },
         [&](const Field &, const Series &a) { return ::integral(f, multiply(f, a, a)); }},
        {2, [&](OnlineSeries &all, Part a) { return all.compose(a, a); },
         [&](const Field &, const Series &a) { return compose(f, a, a); }},
        {3, [&](OnlineSeries &all, Part a) { return all.compose(all.constant(y), a); },
         [&](const Field &, const Series &a) { return compose(f, y, a); }},
        {1, [&](OnlineSeries &all, Part a) { return all.compose(a, all.constant(x_y)); },
         [&](const Field &, const Series &a) { return compose(f, a, x_y); }},
        {1, [&](OnlineSeries &all, Part a) { return all.stretch(a, f.from(-2), 3); },
         [&](const Field &, const Series &a) { return compose(f, a, times_x(Series(1, f.from(-2)), 3)); }},
        {2, [&](OnlineSeries &all, Part a) { return all.reverse(a); },
         [&](const Field &, const Series &a) { return reverse(f, a); }},
        // a x + a^2 x^2 + a^3 x^3, and without an end
        {1, [&](OnlineSeries &all, Part a) {
             return all.sum_of([](ll i) { return i < 3 ? i + 1 : -1; },
                               [&all, a](ll i) { return all.shift(all.power(a, i + 1, 1), (size_t)i + 1); });
         },
         [&](const Field &, const Series &a) {
             return add(f, times_x(a, 1), add(f, times_x(power(f, a, 2, 1), 2), times_x(power(f, a, 3, 1), 3)));
         }},
        {1, [&](OnlineSeries &all, Part a) {
             return all.sum_of([](ll i) { return i; },
                               [&all, a](ll i) { return all.shift(all.power(a, i, 1), (size_t)i); });
         },
         [&](const Field &, const Series &a) {
             Series one(SIZE), below = scale(f, times_x(a, 1), f.from(-1));
             one[0] = below[0] = f.one();
             return divide(f, one, below);
         }},
    };
    unsigned rng = 1;
    for (const Case &c : cases) {
        for (bool keep : {false, true}) {  // Do the parts keep their coefficients?
            Series a((size_t)SIZE);
            for (size_t i = c.start - 1; i < a.size(); i++) a[i] = f.from(rng = rng * 1103515245u + 12345u);
            if (c.start != 2) a[c.start - 1] = f.one();  // for logarithms and roots
            const Series expected = c.at_once(f, a);
            OnlineSeries all(f, Series(a.begin(), a.begin() + (ptrdiff_t)c.start));
            Part part = c.online(all, all.unknown);
            for (size_t n = 0; n < expected.size() && n + c.later < a.size(); n++) {
                while (all.known() < n + c.later) all.set_next(a[all.known()]);
                if (keep) part->need(n);
                const LinearOf<Field> found = part->at(n);
                const Residue next = all.known() < a.size() ? a[all.known()] : 0;
                CHECK(f.add(found.value, f.mul(found.slope, next)) == expected[n]);
            }
        }
        // all at once, when A is known already
        Series a((size_t)SIZE);
        for (size_t i = c.start - 1; i < a.size(); i++) a[i] = f.from(rng = rng * 1103515245u + 12345u);
        if (c.start != 2) a[c.start - 1] = f.one();
        const Series expected = c.at_once(f, a);
        OnlineSeries all(f, a);
        Part part = c.online(all, all.unknown);
        CHECK(part->at(expected.size() - 1 - c.later).value == expected[expected.size() - 1 - c.later]);
        for (size_t n = 0; n + c.later < expected.size(); n++) CHECK(part->at(n).value == expected[n]);
    }

    // what can't be calculated in this way
    auto refuses = [&](const Series &start, const function<Part(OnlineSeries &)> &make, size_t n) {
        OnlineSeries all(f, start);
        try {
            make(all)->at(n);
        }
        catch (const NotOnline &) {
            return true;
        }
        return false;
    };
    const Residue one = f.one();
    CHECK(refuses({one}, [](OnlineSeries &all) { return all.unknown; }, 2));  // two unknown coefficients
    CHECK(refuses({0}, [](OnlineSeries &all) { return all.product(all.unknown, all.unknown); }, 2));  // e^2
    CHECK(refuses({one}, [](OnlineSeries &all) { return all.exp(all.unknown); }, 1));
    CHECK(refuses({0}, [](OnlineSeries &all) { return all.log(all.unknown); }, 1));
    CHECK(refuses({one}, [](OnlineSeries &all) { return all.compose(all.unknown, all.unknown); }, 1));
    CHECK(refuses({one}, [](OnlineSeries &all) { return all.reverse(all.unknown); }, 1));
    CHECK(refuses({0, one}, [](OnlineSeries &all) { return all.power(all.unknown, 1, 2); }, 1));
    CHECK(refuses({0, one}, [](OnlineSeries &all) { return all.power(all.unknown, -1, 1); }, 1));
    CHECK(refuses({one}, [](OnlineSeries &all) { return all.quotient(all.unknown, all.number(0)); }, 1));
    CHECK(refuses({one}, [&](OnlineSeries &all) { return all.quotient(all.unknown, all.constant(x_y)); }, 1));
    CHECK(refuses({one}, [&](OnlineSeries &all) { return all.constant({one, one}); }, 2));
    CHECK(refuses({one}, [](OnlineSeries &all) {  // a sum that doesn't end
        return all.sum_of([](ll) { return 0; }, [&all](ll) { return all.unknown; });
    }, 0));
}

// Equations that need them, against a solution in another form
static void test_online_equations() {
    for (string zero : {"solve(A=integral(cos(arcsin(A))),0)-sin(x)", "solve(A=integral(1/cosh(A)),0)-arcsinh(x)",
                        "solve(A=integral(1/(1+tan(A)^2)),0)-arctan(x)", "solve(A=integral(1/(1-tanh(A)^2)),0)-arctanh(x)",
                        "solve(A=integral(1/sqrt(1-sin(A)^2)),0)-arcsin(x)",
                        "solve(A=integral(1+tan(arctan(A))^2),0)-tan(x)", "solve(A=integral(cosh(arcsinh(A))),0)-sinh(x)",
                        "solve(A=1+integral(A*log(A)+A),1)-exp(exp(x)-1)", "solve(A=1+integral(A^(5/3)),1)-(1-2*x/3)^(-3/2)",
                        "solve(A=1+integral(A^(1+x)*A^(-x)),1)-exp(x)", "solve(A=x*compose(exp(x),A),0)+lambertw(-x)",
                        "solve(2*A=2*x/(1-x)+x/(1+x)-reverse(A),x)-x/(1-x)"})
        for (ll n : {0, 1, 2, 3, 24, 41}) CHECK_EQUAL(solved(zero, n, 1), "0");
    for (string zero : {"solve(A^2-x*A=x^3/(1-x)^2,x)-x/(1-x)", "solve(A^3-A^2*x=x^4*(1+x)^2,x+x^2)-x-x^2",
                        // Bell numbers
                        "solve(A=1+x*A(x/(1-x))/(1-x),1)-sum(n=0,x^n/product(k=1,n,1-k*x))",
                        // sums and products with A under the index, which can't use the slope because of the integral
                        "solve(A=1+x*product(k=1,3,A)+x^99*integral(A),1)-solve(A=1+x*A^3,1)",
                        "solve(A=1+x*sum(n=0,x^n*A^n)+x^99*integral(A),1)-solve(A=1+x/(1-x*A),1)",
                        "solve(A=1+x*sum(d|6,A^d)+x^99*integral(A),1)-solve(A=1+x*(A+A^2+A^3+A^6),1)",
                        "solve(A=1+x*product(d|6,A^d)+x^99*integral(A),1)-solve(A=1+x*A^12,1)"})
        for (ll n : {0, 1, 2, 3, 24, 41}) CHECK_EQUAL(solved(zero, n), "0");
    // on both sides of the length where Newton's method starts
    for (ll n : {280, 292, 300, 350}) CHECK_EQUAL(solved("solve(A=1+x*A^2,1)-A000108", n), "0");
    for (ll n : {85, 100, 130}) CHECK_EQUAL(solved("solve(A=1+x*sum(n=0,x^n*A^n),1)-solve(A=1+x/(1-x*A),1)", n), "0");
    // By Lagrange, as for A^(N+1) below, the coefficient of x^N in exp((N+1)*x) is (N+1)^N/N!
    for (string zero : {"zero(exp((N+1)*A)-(N+1)^N/N!*x^N,0)-x", "zero(x*derivative(A)-N*x^N,1)-1/(1-x)",
                        "zero((1+x)^(N^2)/A-binomial(N^2,N)*x^N,1)-1"})
        for (ll n : {0, 1, 2, 3, 40}) CHECK_EQUAL(solved(zero, n), "0");
}

static void test_equations() {
    Limits counting;  // the work doesn't depend on the time, so it is the same twice
    for (ll expected = 0, i = 1; i <= 3; i++) {
        counting.tick(i * 4000);
        expected += i * 4000;
        CHECK_EQUAL(counting.work(), expected);
    }
    // Fuss-Catalan numbers, the coefficients of A = 1 + x A^m, are binomial(m n, n) / ((m - 1) n + 1)
    for (ll m = 2; m <= 6; m++) {
        for (ll n : {0, 1, 2, 3, 4, 7, 8, 9, 40, 150}) {
            Limits limits;
            const Num expected = Num(binomial(BigInt(m * n), n, limits) / BigInt((m - 1) * n + 1));
            const string text = "1+x*A^" + std::to_string(m);
            CHECK_EQUAL(solved("solve(A=" + text + ",1)", n), expected.to_string());
        }
    }
    // Labeled trees: A = x e^A gives n^(n-1), and A = e^(x A) gives (n + 1)^(n - 1)
    for (ll n : {1, 2, 5, 30, 90}) {
        Num rooted = 1, forests = 1;
        for (ll i = 1; i < n; i++) {
            rooted = rooted * Num(n);
            forests = forests * Num(n + 1);
        }
        for (string text : {"solve(A=x*exp(A),0)", "reverse(x*exp(-x))", "-lambertw(-x)", "solve(A*exp(-A)=x,0)"})
            CHECK_EQUAL(solved(text, n, 1), rooted.to_string());
        for (string text : {"solve(A=exp(x*A),1)", "solve(log(A)=x*A,1)", "exp(-lambertw(-x))", "solve(1=A*exp(-x*A),1)"})
            CHECK_EQUAL(solved(text, n, 1), forests.to_string());
    }
    // rooted trees without labels, where A(x^k) is part of the equation. A000081, from Otter's recurrence
    vector<Num> trees{0, 1};
    for (ll n = 1; n < 60; n++) {
        Num total = 0;
        for (ll k = 1; k <= n; k++) {
            Num divisors = 0;
            for (ll d = 1; d <= k; d++)
                if (k % d == 0) divisors = divisors + Num(d) * trees[d];
            total = total + divisors * trees[n - k + 1];
        }
        trees.push_back(Num(total.to_big() / BigInt(n)));
    }
    for (ll n : {1, 2, 3, 4, 5, 20, 59}) {
        CHECK_EQUAL(solved("solve(A=x*euler(A),0)", n), trees[n].to_string());
        CHECK_EQUAL(solved("solve(A=x*exp(sum(n=1,A(x^n)/n)),0)", n), trees[n].to_string());
    }
    // equations solved one coefficient after the other, against another form of the same series
    CHECK_EQUAL(solved("solve(A=1+integral(A),1)", 40, 1), "1");
    CHECK_EQUAL(solved("solve(A=integral(1+A^2),0)-tan(x)", 41, 1), "0");
    CHECK_EQUAL(solved("solve(A=1/(1-integral(A)),1)-(1-2*x)^(-1/2)", 30, 1), "0");
    CHECK_EQUAL(solved("solve(A=1+x*A(-x),1)-(1+x)/(1+x^2)", 33), "0");
    CHECK_EQUAL(solved("solve(A=x+A(x^2),0)", 32), "1");
    CHECK_EQUAL(solved("solve(A=x+A(x^2),0)", 33), "0");
    // A = x + A(A(x))^2, by putting the terms in: x + x^2 + 4 x^3 + ...
    CHECK_EQUAL(solved("solve(A=x+x*A(A),0)", 1), "1");
    CHECK_EQUAL(solved("solve(A=x+x*A(A),0)", 2), "1");
    CHECK_EQUAL(solved("solve(A=x+x*A(A),0)", 3), "2");
    CHECK_EQUAL(solved("solve(A=x+x*A(A),0)", 4), "6");
    // long enough for the transform, and then for several rounds of Newton's method
    CHECK_EQUAL(solved("solve(A=1+x*A^2,1)-(1-sqrt(1-4*x))/(2*x)", 700), "0");
    CHECK_EQUAL(solved("solve(x=A-3*A^2-2*A^3,0)-reverse(x-3*x^2-2*x^3)", 500), "0");
    CHECK_EQUAL(solved("solve(A=1/(1-x*exp(x)*A)^4,1)-solve(A^(-1/4)=1-x*exp(x)*A,1)", 100, 1), "0");
    // equations where A isn't alone on one side, against a solution in closed form
    CHECK_EQUAL(solved("solve(A(A)=x/(1-2*x),x)-x/(1-x)", 30), "0");
    CHECK_EQUAL(solved("solve(A(x-x^2)=x,0)-(1-sqrt(1-4*x))/2", 30), "0");
    CHECK_EQUAL(solved("solve(A(x*exp(-x))=x,0)+lambertw(-x)", 30, 1), "0");
    CHECK_EQUAL(solved("solve(derivative(A)=A^2,1)-1/(1-x)", 30), "0");
    CHECK_EQUAL(solved("solve(A=x+x*derivative(A)*A,0)-solve(A=x/(1-x*derivative(A)),0)", 20), "0");
    CHECK_EQUAL(solved("solve(A^2=x^2+x^3,x)-x*(1+x)^(1/2)", 30, 1), "0");
    test_online_series();
    test_online_equations();
    // inside a larger formula
    CHECK_EQUAL(solved("exp(x*solve(A=1+x*A^2,1))-exp((1-sqrt(1-4*x))/2)", 60, 1), "0");

    // Terms can be 0 for longer than it takes to end a sum: there is no prime between 523 and 541.
    for (string zero : {"sum(n=1,A010051(n)*x^n)-sum(n=1,x^A000040(n))", "sum(n=0,A010052(n)*x^n)-(theta(x,x)+1)/2",
                        "product(n=1,(1+x^n)^A010051(n))-product(n=1,1+x^A000040(n))",
                        "product(n=1,1+A010052(n)*x^n)-product(n=1,1+x^(n^2))"})
        for (ll n : {100, 541, 625}) CHECK_EQUAL(solved(zero, n), "0");

    // equations with single coefficients of A
    for (string zero : {"solve(A=product(n=1,(1-x^n)^(-a(n-1))),1)-solve(A=euler(x*A),1)",
                        "solve(1=sum(n=0,a(n)*x^n*(1-x)^n),1)-1", "solve(exp(x)=sum(n=0,a(n)*x^n/n!),1)-1/(1-x)",
                        "solve(1/(1-x)=sum(n=0,a(n)*x^n/(1-x)^n),1)-1-x", "scaled(exp(x),n!)-1/(1-x)",
                        "scaled(1/(1-x),1/n!)-exp(x)", "solve(A=1+x*scaled(A,n+1),1)-A000142",
                        // by Lagrange, the coefficient of x^N in A^(N+1) is N + 1 times the next one of reverse(x/A)
                        "zero(A^(N+1)-(N+1)*x^N,1)-1-x", "zero(A^(N+1)-(N+1)*A000108(N)*x^N,1)-1/(1-x)"})
        for (ll n : {0, 1, 2, 3, 20}) CHECK_EQUAL(solved(zero, n), "0");
    CHECK_EQUAL(solved("zero(A-x^N*N^2,0)", 7), "49");
    CHECK_EQUAL(solved("2*zero(A^2-x^N,1)", 1), "1");

    // an equation that doesn't determine A is an error, not a guess
    const string unsolvable = "this kind of equation can't be solved";
    CHECK_EQUAL(solved("solve(A=A,1)", 3), unsolvable);
    CHECK_EQUAL(solved("solve(A=A(-x),1)", 3), unsolvable);
    CHECK_EQUAL(solved("solve(A=2*A-A,1)", 3), unsolvable);
    CHECK_EQUAL(solved("solve(A(A)=x+x^2,0)", 3), unsolvable);  // x + ... or -x + ...
    CHECK_EQUAL(solved("solve(A^2=x^2,0)", 3), unsolvable);     // x or -x
    CHECK_EQUAL(solved("solve(A(x)*x=A*x,1)", 3), unsolvable);
    CHECK_EQUAL(solved("solve(A=1+x*A,1+2*x)", 3), unsolvable);  // it is 1 + x + ...
    CHECK_EQUAL(solved("solve(A=1+x*A,2)", 3), "the equation doesn't hold at x = 0");
    CHECK_EQUAL(solved("solve(A^2=1+x,0)", 3), "the equation doesn't hold at x = 0");
    CHECK_EQUAL(solved("A", 3), "there is an A outside of an equation");
    CHECK_EQUAL(solved("sum(n=0,a(n)*x^n)", 3), "there is an A outside of an equation");
    CHECK_EQUAL(solved("zero(x*A,1)", 3), unsolvable);
    CHECK_EQUAL(solved("zero(A^2-x^2,0)", 3), unsolvable);
    for (string bad : {"solve(A=1+x*A)", "solve(1+x*A,1)", "A(", "A()"})
        CHECK_EQUAL(solved(bad, 3), "cannot read the formula " + bad);
}

static void test_roots() {
    for (string zero : {"sqrt(4+x)-2*sqrt(1+x/4)", "(1/8+x)^(1/3)-(1+8*x)^(1/3)/2", "(-27+x)^(1/3)+3*(1-x/27)^(1/3)",
                        "(9-x)^(-3/2)-(1-x/9)^(-3/2)/27", "sqrt(2+x)*sqrt(3+x)-sqrt(6+5*x+x^2)",
                        "sqrt(2)*sqrt(3)-sqrt(6)", "sqrt(3/4)*2-sqrt(3)", "sqrt(-1)^2+1", "sqrt(-2)-sqrt(-1)*2^(1/2)",
                        "sqrt(0)", "12^(-3/2)*24*sqrt(3)-1", "cosh(sqrt(2)*x)^2-sinh(sqrt(2)*x)^2-1",
                        "sum(n=0,F(n)*x^n)-x/((1-(1+sqrt(5))/2*x)*(1-(1-sqrt(5))/2*x))"})
        for (ll n : {0, 1, 2, 9}) CHECK_EQUAL(solved(zero, n), "0");
    CHECK_EQUAL(solved("sinh(sqrt(2)*x)/sqrt(2)", 21, 1), "1024");
    // it isn't a whole number, so there is no end to its digits
    CHECK_EQUAL(row_value({.id = 1, .offset = 0, .largest = 9, .text = "sqrt(2)"}, 0, 2000), "too large");
    CHECK_EQUAL(solved("(2+x)^(1/3)", 3), "a root needs a series that starts with 1 or a small number");
    CHECK_EQUAL(solved("(1+sqrt(2)+x)^(1/2)", 3), "a root needs a series that starts with 1 or a small number");
}

static void test_term_index() {
    for (ll n : {0, 1, 2, 3, 10, 41}) {
        Limits limits;
        const string central = binomial(BigInt(2 * n), n, limits).to_string();
        for (string text : {"(1+x)^(2*N)", "1/(1-x)^(N+1)", "1/(1-x)*(1+x)^(2*N)-x/(1-x)*(1+x)^(2*N)",
                            "sum(k=0,N,binomial(N,k)*x^k)*(1+x)^N", "compose((1+x)^N,2*x+x^2)", "binomial(2*N,N)*x^N"})
            CHECK_EQUAL(solved(text, n), central);
        CHECK_EQUAL(solved("exp(N*x)", n, 1), (n ? big_pow(BigInt(n), n, limits) : BigInt(1)).to_string());
    }
    // terms one after the other are the same as each alone, and only a different series if there is an N
    const GeneratingFunction row{.id = 1, .offset = 1, .largest = 99, .text = "(1+x+x^2)^N", .step = 2, .shift = -1};
    Limits limits;
    const vector<Num> all = terms_of(row, 1, 12, limits);
    for (ll n = 1; n <= 12; n++) CHECK_EQUAL(all[n - 1].to_string(), terms_of(row, n, n, limits)[0].to_string());
    CHECK_EQUAL(all[3].to_string(), "4");  // x^7 in (1 + x + x^2)^4
    CHECK(!uses_term_index("zero(exp(N*x)/A,1)"));  // one series for all terms
    CHECK(uses_term_index("sum(n=0,N*x^n)") && !uses_term_index("sum(n=0,A000040(n+1)*x^n)"));
    CHECK_EQUAL(solved("sum(N=0,x^N)", 3), "cannot read the formula sum(N=0,x^N)");
}

static void test_fractions() {
    // harmonic numbers and Bernoulli numbers, with exact fractions
    BigInt top = 0, bottom = 1;
    for (ll n = 1; n <= 300; n++) {
        Limits limits;
        top = top * BigInt(n) + bottom, bottom = bottom * BigInt(n);
        const BigInt divisor = big_gcd(top, bottom, limits);
        top = top / divisor, bottom = bottom / divisor;
        if (n > 6 && n % 49) continue;
        CHECK_EQUAL(solved("numerator(-log(1-x)/(1-x))", n), top.to_string());
        CHECK_EQUAL(solved("denominator(log(1-x)/(1-x))", n), bottom.to_string());
    }
    CHECK_EQUAL(solved("numerator(x/(exp(x)-1))", 12, 1), "-691");
    CHECK_EQUAL(solved("denominator(x/(exp(x)-1))", 12, 1), "2730");
    CHECK_EQUAL(solved("numerator(x/(exp(x)-1))", 13, 1), "0");
    CHECK_EQUAL(solved("denominator(x/(exp(x)-1))", 13, 1), "1");
    CHECK_EQUAL(solved("denominator((1-x/3)^N)", 5), "243");
    CHECK_EQUAL(solved("1+numerator(x)", 1), "the generating function has something that isn't a series");
}

static void test_remainders() {
    // 1/(1+x+x^4) modulo 2 is a shift register: a(n) = a(n - 1) + a(n - 4)
    vector<int> a;
    for (int n = 0; n < 300; n++) a.push_back(n ? (a[n - 1] + (n > 3 ? a[n - 4] : 0)) % 2 : 1);
    for (int n : {0, 1, 2, 3, 4, 5, 50, 173, 299})
        CHECK_EQUAL(solved("mod(1/(1+x+x^4),2)", n), std::to_string(a[n]));
    CHECK_EQUAL(solved("mod(1/(1+x),3)", 7), "2");  // of -1
    CHECK_EQUAL(solved("mod(1/(1-10*x),7)", 1000), "4");  // 10^6 leaves 1, so this is 10^4
    CHECK_EQUAL(solved("mod(1/(1-x),0)", 3), "mod needs a whole number above 0");
}

// c(1), c(2), ... of the product of (1 + factor(k) k^(-s))^exponent(k), or of its inverse, by choosing the factors k of n
// one after the other
static vector<ll> dirichlet_product(int size, const function<ll(ll)> &factor, const function<ll(ll)> &exponent) {
    vector<ll> c(size);
    c[1] = 1;
    for (int k = 2; k < size; k++)
        for (ll time = 0; time < abs(exponent(k)); time++) {
            if (exponent(k) > 0)
                for (int n = (size - 1) / k * k; n > 0; n -= k) c[n] += factor(k) * c[n / k];
            else
                for (int n = k; n < size; n += k) c[n] -= factor(k) * c[n / k];
        }
    return c;
}

static void test_dirichlet_products() {
    static constexpr int SIZE = 130;
    auto one = [](ll) { return 1LL; };
    auto compare = [](const string &text, const vector<ll> &c) {
        for (int n = 0; n < SIZE; n++) CHECK_EQUAL(solved(text, n), std::to_string(c[n]));
    };
    compare("dirichlet(n=2,1/(1-x))", dirichlet_product(SIZE, [](ll) { return -1LL; }, [](ll) { return -1LL; }));
    compare("dirichlet(n=2,(1+x)^n)", dirichlet_product(SIZE, one, [](ll k) { return k; }));
    compare("dirichlet(n=2,1-n*x)", dirichlet_product(SIZE, [](ll k) { return -k; }, one));
    compare("dirichlet(k=2,1/(1+2*x)^2)", dirichlet_product(SIZE, [](ll) { return 2LL; }, [](ll) { return -2LL; }));
    Limits limits;
    CHECK_EQUAL(solved("dirichlet(n=2,(1+x)^(2^(n-1)))", 101), big_pow(BigInt(2), 100, limits).to_string());  // a prime
    const string method = from_generating_function({.id = 1, .offset = 1, .largest = 9, .text = "dirichlet(n=2,1+x)"}).method;
    CHECK(method.find("with x for n^(-s)") != string::npos);
    CHECK_EQUAL(solved("dirichlet(n=1,1+x)", 5), "the product for a Dirichlet series has to start at 2");
    CHECK_EQUAL(solved("dirichlet(n=2,5,1+x)", 5), "cannot read the formula dirichlet(n=2,5,1+x)");
}

// The terms of sums and products are calculated in y = x^d if all powers of x in them are multiples of some d. With
// compose(..., x) around them, they aren't, and the result has to be the same.
static void test_terms_in_higher_powers() {
    for (string term : {"x^n/(1-x^n)", "n*x^n/(1-x^(2*n))^2", "(1-(-x)^n)^n-1", "x^(n*(n+1)/2)/(1-x^(2*n+1))",
                        "exp(x^n)*log(1+x^(2*n))", "(-2*x^n)^3*sqrt(1-4*x^n)",
                        "x^(6*n-3)/(1+x^(4*n-2))", "A010051(n)*x^n/(1-x^n)", "n^2*x^(n^2)-(x^n)^n", "tan(x^n)-x^n",
                        "sum(d|n,d*x^n)/(1+x^n)", "sum(k=1,n,x^(n*k)/(1-x^k))", "sum(k=1,x^(n*k)*k)"})
        for (ll n : {0, 1, 6, 12, 35, 60})
            CHECK_EQUAL(solved("sum(n=1," + term + ")-sum(n=1,compose(" + term + ",x))", n), "0");
    for (string factor : {"1-x^n", "(1+x^(2*n-1))^n/(1-x^(3*n))^(2*n)", "1+n*(-x)^n", "(1+x^n)^A010051(n)", "exp(x^n)",
                          "1/((1-x^(3*n-1))^(3*n-1)*(1-x^(3*n-2))^(3*n-2))", "1+x^n+x^(2*n)", "(1-x^n)^(1/2)",
                          "product(d|n,1+x^(n*d))/(1-x^n)^A000005(n)", "product(k=1,n,1+x^(n*k))",
                          "product(k=1,1-x^(n^2+k^2))", "product(k=0,1+x^(n*5^k))"})
        for (ll n : {0, 1, 6, 12, 35, 60})
            CHECK_EQUAL(solved("product(n=1," + factor + ")-product(n=1,compose(" + factor + ",x))", n), "0");
    // with the unknown A in the terms, and its coefficients
    for (string zero : {"solve(A=1+x*sum(n=0,a(n)*x^(2*n)),1)-solve(A=1+x*A(x^2),1)",
                        "solve(A=1+x*sum(n=0,x^n*A^n),1)-solve(A=1+x/(1-x*A),1)",
                        "solve(A=product(n=1,1+x^n*A),1)-solve(A=exp(sum(n=1,log(1+x^n*A))),1)"})
        for (ll n : {0, 1, 2, 3, 20}) CHECK_EQUAL(solved(zero, n), "0");
    // This takes 5 * 10^8. With all 5000 coefficients of all factors, it would be more than 10^10.
    Limits limits;
    const string factors = "product(n=1,(1+x^n)^(4*n)/(1-x^(2*n-1)))";
    const GeneratingFunction row{.id = 1, .offset = 0, .largest = 9999, .text = factors, .factorials = 0};
    terms_of(row, 5000, 5000, limits);
    CHECK(limits.work() < 1000000000);
}

// Sums and products of numbers go on from the last one where they can, and count all their steps.
static void test_running_numbers() {
    for (string zero : {"sum(n=0,product(k=0,n-1,3/2+k)/n!*x^n)-(1-x)^(-3/2)", "sum(n=0,sum(k=1,n,k)*x^n)-x/(1-x)^3",
                        "sum(n=0,product(k=1,n,k)*x^(2*n))-compose(A000142,x^2)",
                        "sum(n=0,(sum(k=0,n,k)-product(k=1,n,2)+2^n)*x^n)-x/(1-x)^3",
                        "sum(n=0,sum(k=1,n,product(j=1,k,j))*x^n)-(A000142-1)/(1-x)",  // both can go on
                        // These have to start again: n is in the terms, in the first bound, or in an inner sum. Or the
                        // last bound goes down.
                        "sum(n=0,sum(k=0,n,n*k)*x^n)-sum(n=0,n^2*(n+1)/2*x^n)", "sum(n=0,sum(k=n,2*n,k)*x^n)-3*x/(1-x)^3",
                        "sum(n=0,sum(k=0,n,sum(j=0,k,n))*x^n)-sum(n=0,n*(n+1)*(n+2)/2*x^n)",
                        "sum(n=0,sum(k=1,(n-3)^2,1)*x^n)-sum(n=0,(n-3)^2*x^n)",
                        "sum(n=1,sum(m=1,n,sum(k=1,m,k))*x^n)-x/(1-x)^4"})
        for (ll n : {0, 1, 2, 5, 40}) CHECK_EQUAL(solved(zero, n), "0");
    CHECK_EQUAL(solved("solve(A=1+x*sum(n=0,sum(k=0,n,a(k))*x^n),1)-solve(A=1+x*A/(1-x),1)", 20), "0");
    // binomials modulo p against exact ones: 1/2-1/2 keeps the first from being read as a whole number
    for (string b : {"binomial(n,3)", "binomial(3*n,n)", "binomial(n-4,2)", "binomial(5,n)", "binomial(n^2,n-2)",
                     "binomial(9*n,8*n)", "binomial(10^9+n,2)", "binomial(10^12+n,4)", "binomial(5*n,3*n)^(n+1)"}) {
        const string exact = b.substr(0, 9) + "1/2-1/2+" + b.substr(9);
        for (ll n : {0, 1, 2, 5, 40})
            CHECK_EQUAL(solved("sum(n=0," + b + "*x^n)-sum(n=0," + exact + "*x^n)", n), "0");
    }
    CHECK_EQUAL(solved("sum(n=0,(5*n)!/n!^5*x^n)", 2), "113400");
    CHECK_EQUAL(solved("sum(n=0,binomial(3*n,n)*x^n)", 5), "3003");
    CHECK_EQUAL(solved("sum(n=0,binomial(10^12+n,2)*x^n)", 1), "500000000000500000000000");
    auto work = [](const string &text) {
        Limits limits;
        terms_of({.id = 1, .offset = 0, .largest = 9999, .text = text, .factorials = 0}, 1000, 1000, limits);
        return limits.work();
    };
    CHECK(work("sum(n=0,sum(k=1,n,k)*x^n)") < 2000000);  // 1000 steps for each prime
    CHECK(work("sum(n=0,sum(k=1,n,n*k)*x^n)") > 5000000);  // 500,000 steps for each prime
}

// Products move along with their bounds, and only the coefficients that count are calculated. With 0*n in a factor and
// compose() around the term, neither happens.
static void test_moving_products() {
    // The terms have to be whole numbers.
    const vector<string> factors{"1-x^k", "1+x^k+x^(2*k)", "1+x^(3*k)/(1-x^k)", "(1-x^(2*k))/(1-x^k)^2", "k*x^k-x^k+x/(1-x)",
                                 "x^k", "x+x^k", "1-x^(k-1)", "(1+x^k)^(-3)", "-1-x^k", "1+k*x", "exp(log(1+x^k))", "1-x^(k^2-4*k+5)"};
    const vector<string> bounds{"1,n", "1,n-2", "n,2*n", "2*n,5*n+3", "n,n+3", "n+2,7", "(n-4)^2,(n-4)^2+6", "1,12-n"};
    auto first_terms = [](const string &text) {
        try {
            string all;
            const Limits *self = nullptr;  // fractions would never end
            Limits limits([&self] { return self ? (double)self->work() : 0; }, 3e7, 1000000);
            self = &limits;
            const GeneratingFunction row{.id = 1, .offset = 0, .largest = 9999, .text = text, .factorials = 0};
            for (const Num &term : terms_of(row, 0, 24, limits)) all += term.to_string() + " ";
            return all;
        }
        catch (const exception &) {
            return string("error");  // which one it is depends on the order
        }
    };
    int good = 0;
    auto compare = [&](const string &before, const string &product, const string &after) {
        string other = product;
        other.insert(other.size() - 1, "+0*n");  // before the last parenthesis
        const string direct = first_terms("sum(n=1,compose(" + before + other + after + ",x))");
        const string moving = first_terms("sum(n=1," + before + product + after + ")");
        CHECK_EQUAL(before + product + after + ": " + moving, before + product + after + ": " + direct);
        good += direct != "error";
    };
    for (const string &factor : factors) {
        for (const string &range : bounds) {
            const string product = "product(k=" + range + "," + factor + ")";
            compare("x^n*", product, "");
            compare("x^(2*n-1)/(1-x^n)*", product, "");
            compare("x^n/", product, "");
            compare("(1+x)*x^n/((1+x^n)*", product, "^2)");
            compare("x^n*(1-x^n)/(-x^(n-1)*", product, ")");  // no number at the start of what it is divided by
        }
    }
    for (string factor : {"1-x^k", "(1-x^(2*k))/(1-x^k)^2", "1+x^(3*k)/(1-x^k)", "1+x^k/(1-x)", "exp(log(1+x^k))"})
        for (string first : {"n", "n+1", "3*n", "9*n", "(n-4)^2+1", "1"}) {
            compare("n*x^n*", "product(k=" + first + "," + factor + ")", "");
            compare("x^(2*n)/", "product(k=" + first + "," + factor + ")", "");
        }
    for (string first : {"n", "n+1", "(n-4)^2+1"}) {
        compare("x^n*", "sum(k=" + first + ",x^k/(1-x^k))", "");
        compare("x^n/(1-x^n)*", "sum(k=" + first + ",3*n+2,k*x^k/(1-x^k))", "");
        compare("-3*x^n*", "sum(k=" + first + ",3*n+2,1+x^k)", "/(1-x)");
    }
    CHECK(good > 400);  // most of them are power series
    // the unknown A in what moves
    for (string factor : {"1-x^k*A", "(1+x^k*A)/(1-x^k)"})
        for (ll n : {0, 1, 2, 9})
            CHECK_EQUAL(solved("solve(A=1+sum(n=1,x^n/product(k=n,2*n," + factor + ")),1)", n),
                        solved("solve(A=1+sum(n=1,x^n/product(k=n,2*n," + factor + "+0*n)),1)", n));
    // inner quotients whose numerator and denominator start with 0 (such as A196193, A196194, A326086)
    compare("x^n*", "product(k=1,n,(exp(k*x)-1)/(exp(x)-1))", "");
    compare("x^n/n!*", "product(k=1,n,(exp(k*x)-1)/(exp(x)-1))", "");
    CHECK_EQUAL(solved("sum(n=0,2^(n^2)*(lambertw(-x)/(-x))^(2^n)*x^n/n!)", 15, 1),
                solved("sum(n=0,compose(2^(n^2)*(lambertw(-x)/(-x))^(2^n)*x^n/n!,x))", 15, 1));
    Limits limits;  // with a new product for each n, this would take over 10^10
    terms_of({.id = 1, .offset = 0, .largest = 9999, .text = "sum(n=0,n*x^n/product(k=1,n,1-x^k))", .factorials = 0}, 3000,
             3000, limits);
    CHECK(limits.work() < 500000000);
}

static void test_more_functions() {
    // each against the function that undoes it, or another form
    for (string zero : {"sin(arcsin(x))-x", "tan(arctan(x))-x", "sinh(arcsinh(x))-x", "tanh(arctanh(x))-x",
                        "arcsin(sin(x))-x", "arctan(tan(x))-x", "arcsinh(sinh(x))-x", "arctanh(tanh(x))-x",
                        "arctanh(x)-log((1+x)/(1-x))/2", "arcsinh(x)-log(x+sqrt(1+x^2))", "tanh(x)-sinh(x)/cosh(x)",
                        "lambertw(x)*exp(lambertw(x))-x", "derivative(sin(x))-cos(x)", "integral(exp(x))-exp(x)+1",
                        "(1+x)^x-exp(x*log(1+x))", "(1+x)^(1/3)*(1+x)^(2/3)-1-x"})
        for (ll n : {0, 1, 2, 3, 30, 41}) CHECK_EQUAL(solved(zero, n, 1), "0");
    for (string zero : {"product(n=1,1-x^n)-eta(x)", "product(n=1,1/(1-x^n)^n)-euler(sum(n=1,n*x^n))",
                        "theta(x,x)-eta(x^2)^5/eta(x)^2/eta(x^4)^2", "theta(x,x^3)-eta(x^2)^2/eta(x)",
                        "theta(-x,-x^2)-eta(x)", "theta(x,x)-1-2*sum(n=1,x^(n^2))",
                        "sum(n=0,x^n*product(k=1,n,1/(1-x^k)))-1/eta(x)", "compose(1/(1-x),x+x^2)-1/(1-x-x^2)",
                        "compose(A000108,x*(1-x))-1/(1-x)", "compose(eta(x),x^5)-eta(x^5)",
                        "solve(A=1+x*compose(1/(1-x)-1,x*A),1)-solve(A=1+x*(1/(1-x*A)-1),1)",
                        "sum(n=0,x^n*sum(k=0,n,x^k))-1/((1-x)*(1-x^2))", "sum(n=1,A000010(n)*x^n/(1-x^n))-x/(1-x)^2",
                        "sum(n=0,A000108(n)*x^n)-A000108",
                        "exp(sum(n=1,A000203(3*n)*x^n/n))-exp(sum(n=1,A000203(n*3)*x^n/n))",
                        "sum(n=0,sum(k=0,n,binomial(n,k)^2)*x^n)-(1-4*x)^(-1/2)",
                        "sum(n=1,x^A000040(n))-sum(n=1,x^A000040(n)*x)/x",
                        "sqrt(x^2+x^3)-x*sqrt(1+x)",
                        // the inner sum starts at the k of the outer one
                        "sum(k=1,5,sum(k=k,5,x^k))-x-2*x^2-3*x^3-4*x^4-5*x^5",
                        "sum(n=0,x^n*sum(k=1,3,sum(k=k,3,x^k)))-(x+2*x^2+3*x^3)/(1-x)", "sum(n=0,n!*x^n)-A000142",
                        "sum(n=1,sum(m=1,x^(m*n)))-sum(n=1,sum(d|n,1)*x^n)",
                        "sum(m=1,sum(d|m,d^3)*x^m)-sum(k=1,k^3*x^k/(1-x^k))",
                        "exp(sum(n=1,sum(d|n,d*x^n)/n))-1/eta(x)",
                        "product(j=1,product(d|2*j,1-x^j)/(1-x^j)^A000005(2*j))-1",
                        "sum(i=0,x^i*sum(j=0,i,sum(k=0,j,k)))-x/(1-x)^4", "sum(n=1,product(d|n,d)*x^n)-A007955",
                        // an inner sum that starts again for each n, because the n of an outer one is in it
                        "sum(n=1,sum(k=1,n,n*x^n))-sum(n=1,n^2*x^n)"})
        for (ll n : {0, 1, 2, 3, 30, 200}) CHECK_EQUAL(solved(zero, n), "0");
    // products of factors with few terms, against the logarithm of each one
    for (string factor : {"1+x^n", "1-n*x^n", "1-3*x^n+x^(2*n)", "1+x^n-x^n", "1-x^(n^2)+2*x^(n^2+n)", "2-1-x^n/2",
                          "1+sum(k=0,x^(n*2^k))", "1-sum(k=1,(-1)^k*k*x^(n*k^2))", "(1-x^n)^n/(1+x^(2*n)-x^(3*n))",
                          "1+sum(k=1,x^(n*k))", "1+A010051(n)*x^n"})
        for (ll n : {0, 1, 2, 3, 30, 150})
            CHECK_EQUAL(solved("product(n=1," + factor + ")-exp(sum(n=1,log(" + factor + ")))", n), "0");
    CHECK_EQUAL(solved("product(n=1,2+x^n)", 3), "log needs a series that starts with 1");
    for (string zero : {"sum(n=0,x^(2^n))-sum(n=0,x^(1+2^n))/x", "sum(n=0,0^n*x^n)-1", "sum(n=0,x^(n+1+(-1)^n))-x/(1-x)",
                        "sum(n=0,x^(2^(2^n)))-x^2-x^4-x^16"})
        for (ll n : {0, 1, 2, 3, 30}) CHECK_EQUAL(solved(zero, n), "0");
    // terms with a division by a series that starts with 0, which needs more than the last coefficient
    for (string zero : {"sum(n=0,x^n*((exp(2*x)-1)/(exp(x)-1)))-(exp(x)+1)/(1-x)",
                        "sum(n=0,x^n*(lambertw(-x)/(-x)))-exp(-lambertw(-x))/(1-x)",
                        "sum(n=1,x^n*product(k=1,2,(exp(k*x)-1)/(exp(x)-1)))-x*(exp(x)+1)/(1-x)"})
        for (ll n : {0, 1, 5, 30}) CHECK_EQUAL(solved(zero, n), "0");
    CHECK_EQUAL(solved("sum(n=0,3^(n^2)*x^n/n!)", 3, 1), "19683");
    test_roots();
    test_term_index();
    test_fractions();
    test_remainders();
    test_dirichlet_products();
    CHECK_EQUAL(solved("arcsin(1+x)", 3), "an inverse function needs a series that starts with 0");
    CHECK_EQUAL(solved("lambertw(1+x)", 3), "lambertw needs a series that starts with 0");
    CHECK_EQUAL(solved("theta(x+x^2,x)", 3), "theta needs multiples of powers of x");
    CHECK_EQUAL(solved("sum(n=0,1/(1-x))", 3), "the sum doesn't end");
    CHECK_EQUAL(solved("product(n=1,1+sum(k=0,0*k*x^n))", 3), "the sum doesn't end");
    CHECK_EQUAL(solved("sum(n=0,sum(d|n,1)*x^n)", 3), "divisors of something else than 1, 2, 3, ...");
    for (string bad : {"sum(e=1,x^e)", "sum(x=1,x)", "sum(n=x,x^n)", "sum(d|n,1,x)", "sum(d|x,x)", "sum(n=1,2,3,x)"})
        CHECK_EQUAL(solved(bad, 3), "cannot read the formula " + bad);
    // nested infinite sums of zero/high-degree monomials must still tick Limits
    {
        const Limits *self = nullptr;
        Limits limits([&self] { return self ? (double)self->work() : 0; }, 1e5, 1000000);
        self = &limits;
        const GeneratingFunction row{.id = 1, .offset = 0, .largest = 9999,
                                     .text = "sum(i=0,sum(j=0,sum(k=0,sum(m=0,0*x^(i+j+k+m)))))", .factorials = 0};
        bool stopped = false;
        try {
            terms_of(row, 0, 50, limits);
        }
        catch (const EvalError &error) {
            stopped = error.kind == Failure::Time;
        }
        CHECK(stopped);
    }
}

// usage: test_series [part]. Without a part, it runs them all.
int main(int argc, char **argv) {
    const vector<void (*)()> parts{test_method, test_exponential, test_ordinary, test_polynomials, test_other_definitions,
                                   test_large, test_equations, test_more_functions,
                                   test_terms_in_higher_powers, test_running_numbers, test_moving_products,
                                   test_bernoulli_numbers};
    for (int i = 0; i < (int)parts.size(); i++)
        if (argc < 2 || stoi(argv[1]) == i) parts[i]();
    return test_result();
}
