// The digits of constants, compared with other series and formulas, further than the terms in the OEIS go.

#include <cmath>
#include <map>
#include <regex>

#include "native/constants.hpp"
#include "native/growth.hpp"
#include "native/tools.hpp"
#include "native/zeta_functions.hpp"
#include "native_checks.hpp"

// The digits a(offset), a(offset + 1), ..., read as one whole number
static BigInt as_number(const vector<Num> &digits, ll base) {
    vector<ll> reversed;
    for (size_t i = digits.size(); i-- > 0;) reversed.push_back(digits[i].small());
    return from_base(reversed, base, no_limits);
}

// The first "count" digits. Some are computed alone too, and have to be the same.
static vector<Num> first_digits(int id, ll count) {
    const ll offset = find_native(id)->offset;
    vector<Num> digits = find_native(id)->list(offset + count - 1, no_limits);
    CHECK_EQUAL((ll)digits.size(), count);
    for (ll i = 0; i < count; i += i < 40 ? 1 : count / 12) CHECK(term(id, offset + i) == digits[i]);
    return digits;
}

static BigInt power_of(ll base, ll exponent) { return big_pow(base, exponent, no_limits); }

// Compares with value / one, which can be off in its last 10 decimal places.
static void check_digits(int id, ll base, ll count, const BigInt &value, const BigInt &one) {
    const BigInt digits = as_number(first_digits(id, count), base);
    const BigInt scale = power_of(base, count - find_native(id)->offset), slack = BigInt(10000000000LL) * scale;
    const BigInt rest = value * scale - digits * one;
    CHECK(rest > -slack && rest < one + slack);
}

static void test_square_roots() {
    // r = floor(sqrt(n) base^k) exactly if r^2 <= n base^(2k) < (r + 1)^2
    auto check = [](int id, ll n, ll base, ll count, ll k) {
        const BigInt r = as_number(first_digits(id, count), base), exact = power_of(base, k * (count - find_native(id)->offset)) * n;
        CHECK(big_pow(r, k, no_limits) <= exact && exact < big_pow(r + BigInt(1), k, no_limits));
    };
    for (auto [first, n, base] : {tuple{4539, 2, 2}, {4547, 3, 2}, {4555, 5, 2}, {4563, 6, 4}, {4609, 6, 2}, {4569, 7, 2},
                                  {4578, 8, 3}, {4585, 10, 2}})
        for (int b = base; b <= (first == 4609 ? 3 : 9); b++) check(first + b - base, n, b, 11000, 2);
    for (auto [id, n] : {pair{2193, 2}, {2194, 3}, {2163, 5}}) check(id, n, 10, 25000, 2);
    for (auto [id, n] : {pair{2580, 2}, {2581, 3}}) check(id, n, 10, 25000, 3);
}

// 1/x - 1/(3 x^3) + 1/(5 x^5) - ..., times one
static BigInt inverse_tangent(ll x, const BigInt &one) {
    BigInt sum, power = one / x;
    for (ll k = 1; !power.is_zero(); k += 2, power /= x * x) sum += k % 4 == 1 ? power / k : -(power / k);
    return sum;
}

static BigInt machin(const BigInt &one) { return inverse_tangent(5, one) * 16 - inverse_tangent(239, one) * 4; }

static void test_pi() {
    const BigInt one = power_of(10, 21040), pi = machin(one);
    check_digits(2388, 10, 21000, pi * pi / one, one);
    check_digits(13661, 10, 21000, pi * pi / one / 6, one);
    check_digits(3881, 10, 21000, pi / 4, one);
    check_digits(3077, 10, 21000, one * 22 / 7 - pi, one);
    for (int base : {2, 3, 4, 5, 6, 7, 9}) check_digits(4599 + base, base, 11000, pi, one);
    // sqrt(pi), again from its square
    const BigInt root = as_number(first_digits(2161, 10500), 10), scale = power_of(10, 2 * 10499);
    CHECK(root * root * one <= pi * scale && pi * scale < (root + BigInt(1)) * (root + BigInt(1)) * one);
}

static void test_e() {
    const BigInt one = power_of(10, 11040), pi = machin(one);
    BigInt e, part = one;
    for (ll k = 1; !part.is_zero(); k++) e += part, part /= k;
    for (int base = 2; base <= 9; base++) check_digits(4591 + base, base, 11000, e, one);
    const vector<Num> mixed = first_digits(1355, 22000);
    vector<Num> odd, even;
    for (size_t i = 0; i < mixed.size(); i++) (i % 2 ? even : odd).push_back(mixed[i]);
    CHECK(as_number(odd, 10) == pi / power_of(10, 11040 - 10999));
    CHECK(as_number(even, 10) == e / power_of(10, 11040 - 10999));
}

static void test_logarithms() {
    const BigInt one = power_of(10, 21040);
    auto minus_log_of_1_minus = [&](ll x) {  // -log(1 - 1/x), the sum of 1 / (k x^k)
        BigInt sum, power = one / x;
        for (ll k = 1; !power.is_zero(); k++, power /= x) sum += power / k;
        return sum;
    };
    const BigInt log_2 = minus_log_of_1_minus(2), log_10 = log_2 * 3 + minus_log_of_1_minus(5);
    check_digits(2162, 10, 21000, log_2, one);
    check_digits(2391, 10, 21000, log_2 + minus_log_of_1_minus(3), one);
    check_digits(2392, 10, 21000, log_10, one);
    check_digits(2285, 10, 21000, one * one / log_10, one);
    // log(phi) = arsinh(1/2), the sum of (-1)^k binomial(2k, k) / (2^(4k + 1) (2k + 1))
    BigInt log_phi, part = one / 2;
    for (ll k = 0; !part.is_zero(); k++, part = part * (2 * k - 1) / (8 * k)) log_phi += (k % 2 ? -part : part) / (2 * k + 1);
    check_digits(2390, 10, 21000, log_phi, one);
}

static void test_equations() {
    // e to the power of A002389 times Euler's constant is 1. The digits of that constant are tested in test_building_blocks.cpp.
    const ll places = 1100;
    const BigInt one = power_of(10, places);
    const BigInt x = as_number(first_digits(2389, places), 10), gamma = as_number(first_digits(1620, places), 10);
    BigInt exponential, part = one;
    for (ll k = 1; !part.is_zero(); k++) exponential += part, part = part * x / one / k;
    CHECK((exponential * gamma - one * one).abs_val() < one * 10000);

    // cos(x) = x. As x + 1 / 10^places is on the other side, there is no other solution near.
    const ll more = 10100;
    const BigInt unit = power_of(10, more), dottie = as_number(first_digits(3957, more), 10);
    const BigInt square = dottie * dottie / unit;
    BigInt cosine, power = unit;
    for (ll k = 1; !power.is_zero(); k += 2) {
        cosine += k % 4 == 1 ? power : -power;
        power = (power * square / unit) / (k * (k + 1));
    }
    // cos(x) - x falls with a slope from 1.6 to 1.7 there, and x is rounded down
    const BigInt difference = cosine - dottie;
    CHECK(difference > BigInt(-4000) && difference < BigInt(4000));
}

// log(2) log(K) is the sum of (zeta(2n) - 1) / n * (1 - 1/2 + 1/3 - ... + 1/(2n - 1)), without leaving out more terms of
// zeta. The values of zeta come from the alternating series with the weights of Cohen, Rodriguez Villegas and Zagier.
static void test_khinchin() {
    const ll places = 1300, terms = (places + 40) * 100 / 76;
    const BigInt one = power_of(10, places + 30);
    BigInt d = 1, next = 3;
    for (ll i = 0; i < terms; i++) {
        const BigInt after = next * 6 - d;
        d = next, next = after;
    }
    vector<BigInt> parts;  // the terms of the series for zeta(2n) (1 - 2^(1 - 2n)), first for n = 0
    BigInt b = -1, c = -d;
    for (ll k = 0; k < terms; k++) {
        c = b - c;
        parts.push_back(one * c / d);
        b = b * (2 * (k + terms)) * (k - terms) / ((2 * k + 1) * (k + 1));
    }
    BigInt total, power = 2;                                // 2^(1 - 2n) is 1 / power
    BigInt alternating = one;                               // 1 - 1/2 + ... + 1/(2n - 1)
    for (ll n = 1; n < (places + 40) * 1000 / 602; n++) {
        BigInt eta;
        for (ll k = 0; k < terms && !parts[k].is_zero(); k++) eta += parts[k] /= (k + 1) * (k + 1);
        const BigInt zeta = eta + eta / (power - BigInt(1));
        if (n > 1) alternating += one / (2 * n - 1) - one / (2 * n - 2);
        total += (zeta - one) * alternating / one / n;
        power *= 4;
    }
    BigInt log_2, half = one / 2;
    for (ll k = 1; !half.is_zero(); k++, half /= 2) log_2 += half / k;
    const BigInt exponent = total * one / log_2;
    BigInt value, part = one;
    for (ll k = 1; !part.is_zero(); k++) value += part, part = part * exponent / one / k;
    check_digits(2210, 10, places, value, one);
}

static void test_counting() {
    vector<Num> digits;
    for (ll n = 1; n <= 5000; n++) {
        const vector<ll> reversed = to_base(n, 3, no_limits);
        bool leading = true;
        for (size_t i = reversed.size(); i-- > 0;)
            if (leading = leading && reversed[i] == 0; !leading) digits.push_back(reversed[i]);
    }
    check_terms(3137, digits);
    // The numbers with fewer than 31 digits end at 3^30 - 1 = 222...2, and then comes 1000...0.
    ll before = 0, count = 2;
    for (ll length = 1; length <= 30; length++, count *= 3) before += count * length;
    CHECK_EQUAL(term(3137, before).to_string(), "2");
    CHECK_EQUAL(term(3137, before + 1).to_string(), "1");
    for (int i = 2; i <= 31; i++) CHECK_EQUAL(term(3137, before + i).to_string(), "0");
    CHECK_EQUAL(term(3137, before + 32).to_string(), "1");
    CHECK_EQUAL(term(3137, before + 62).to_string(), "1");  // the last digit of 3^30 + 1
}

// Is every number within its error bound? Compares each one with the same one to many more places.
static void test_error_bounds() {
    for (const char *text : {"1/3", "22/7-pi", "sqrt(2)*sqrt(3)-sqrt(6)", "1/(sqrt(2)-1)^20", "pi^30", "1/pi^30", "cbrt(1/7)",
                             "sqrt(10^21+1)", "sqrt(1/(10^21+1))", "cbrt(1/3^90)", "exp(1)", "exp(100)", "exp(-100)", "exp(1/10^12)",
                             "cos(1)", "cos(100)", "cos(1/10^12)", "log(pi)", "log(1/pi)", "log(10^25)", "log(1/7^40)", "log(997)",
                             "log(1+1/10^15)", "sin(1)", "sin(-100)", "sin(1/10^12)", "tan(11/7)",
                             "arctan(1/10^12)", "arctan(-2)", "arctan(10^40)", "arcsin(1-1/10^12)", "arccos(-1/3)", "sinh(30)", "tanh(1/7)",
                             "arcsinh(-1/9)", "arccosh(1+1/10^12)", "arctanh(99/100)", "root(10^30+1,30)", "2^sqrt(2)", "pi^-pi",
                             "(1/7)^(pi^3)", "Gamma(1/1000)", "Gamma(999/1000)", "Gamma(1)", "zeta(2)", "zeta(99)", "exp(log(7))", "log(exp(5))", "khinchin", "dottie", "glaisher", "log(gamma)*e",
                             "zeta(3/2)", "zeta(-7/2)", "zeta(sqrt(2))", "zeta(2,1/100)", "zeta(40,1/7,2)", "zeta(-9,1,1)", "zeta(-3,pi,1)",
                             "zeta(1+1/10^12)", "stieltjes(1)", "stieltjes(9,1/7)", "L(-4,1/2)", "L(-23,2,1)", "L(12,-3,1)"}) {
        const Real reference = evaluate(text, Precision::at_least(400, no_limits));
        CHECK(reference.error < 1e60);
        for (ll places : {1, 10, 20, 35, 60, 100, 170}) {
            const Real x = evaluate(text, Precision::at_least(places, no_limits));
            if (x.error == INFINITY) {  // sometimes too few places to know anything
                CHECK(places < 60);
                continue;
            }
            const Real difference = x.to(reference.precision) - Real(reference.value, 0, reference.precision);
            const bool inside = Real(difference.value, 0, reference.precision).size() <=
                                (x.error + 1e-6) * pow(10, -(double)x.precision.places()) + 1e-250;
            if (!inside) cerr << text << " with " << places << " places\n";
            CHECK(inside);
        }
        // the bound is only useful if it is small
        const Real x = evaluate(text, Precision::at_least(170, no_limits));
        CHECK(x.error < 1e60);
    }
}

// Are both the same number, to this many places?
static void check_same(const string &x, const string &y, ll places) {
    const Real difference = evaluate("(" + x + ")-(" + y + ")", Precision::at_least(places, no_limits));
    const bool same = difference.error < 1e15 && (difference.value.is_zero() || (int)difference.value.a.size() <= 2);
    if (!same) cerr << x << " isn't " << y << "\n";
    CHECK(same);
}

// The functions against their series, and against other formulas for the same number
static void test_functions() {
    const ll places = 1500;
    const Precision precision = Precision::at_least(places, no_limits);
    auto check = [&](const string &text, const BigInt &expected) {  // expected: times one, off by less than 10^6
        const Real x = evaluate(text, precision);
        CHECK(x.error < 1e6 && (x.value - expected).abs_val() < BigInt(10000000));
    };
    const BigInt one = BigInt(1).shift(precision.limbs);
    auto series = [&](ll top, ll bottom, ll first, int sign) {  // x^first / first! + sign x^(first + 2) / (first + 2)! + ...
        BigInt sum, term = first == 1 ? one * top / bottom : one;
        for (ll k = first; !term.is_zero(); k += 2) sum += term, term = term * (sign * top * top) / (bottom * bottom * (k + 1) * (k + 2));
        return sum;
    };
    for (auto [top, bottom] : {pair{1LL, 1LL}, {2, 3}, {-9, 4}, {20, 1}}) {
        const string x = "(" + std::to_string(top) + "/" + std::to_string(bottom) + ")";
        check("sin" + x, series(top, bottom, 1, -1));
        check("cos" + x, series(top, bottom, 0, -1));
        check("sinh" + x + "/10^9", series(top, bottom, 1, 1) / BigInt::BASE);
        check("cosh" + x + "/10^9", series(top, bottom, 0, 1) / BigInt::BASE);
        check_same("tan" + x + "*cos" + x, "sin" + x, places);
        check_same("tanh" + x, "1-2/(1+exp(2*" + x + "))", places);
        check_same("tan(arctan" + x + ")", x, places);
        check_same("sinh(arcsinh" + x + ")", x, places);
    }
    for (ll m : {2, 7, 239}) check("arctan(1/" + std::to_string(m) + ")", inverse_tangent(m, one));
    check_same("16*arctan(1/5)-4*arctan(1/239)", "pi", places);
    check_same("arctan(-1000)", "arctan(1/1000)-pi/2", places);
    check_same("arcsin(1/2)", "pi/6", places);
    check_same("arccos(-1/2)", "2*pi/3", places);
    check_same("cosh(arccosh(3))", "3", places);
    check_same("tanh(arctanh(1/3))", "1/3", places);

    check_same("2^(1/2)", "sqrt(2)", places);
    check_same("(2^sqrt(2))^sqrt(2)", "4", places);
    check_same("2^3^2", "512", places);
    check_same("pi^-2", "1/pi^2", places);
    check_same("root(5,6)^3", "sqrt(5)", places);
    for (ll k : {5, 9, 30, 64, 100, 250})  // also with few places, where rounding matters the most
        for (const char *x : {"2", "99/100", "27/64", "1/10^9", "10^20-1"})
            for (ll few : {9, 30, 100, 300, 1000}) {
                const string root = "root(" + string(x) + "," + std::to_string(k) + ")";
                check_same("log(" + root + ")*" + std::to_string(k), "log(" + string(x) + ")", few);
            }

    // Euler: Gamma(x) Gamma(1 - x) = pi / sin(pi x). Legendre: Gamma(x) Gamma(x + 1/2) = 2^(1 - 2x) sqrt(pi) Gamma(2x)
    for (const char *x : {"1/3", "1/4", "2/7", "11/24", "1/2"}) {
        const string text = x;
        const ll top = stoll(text), bottom = stoll(text.substr(text.find('/') + 1));
        const string other = std::to_string(bottom - top) + "/" + std::to_string(bottom);
        check_same("Gamma(" + text + ")*Gamma(" + other + ")", "pi/sin(pi*" + text + ")", places);
    }
    check_same("Gamma(1/6)*Gamma(2/3)", "root(2,3)^2*sqrt(pi)*Gamma(1/3)", places);
    check_same("Gamma(1)", "1", places);
    // Gauss: Gamma(1/4)^4 = 8 pi^3 / M^2, where M is the arithmetic-geometric mean of 1 and sqrt(2)
    Real a(1, precision), b = root(Real(2, precision), 2);
    for (int i = 0; i < 20; i++) {
        const Real middle = (a + b) / 2;
        b = root(a * b, 2);
        a = middle;
    }
    const Real ratio = evaluate("8*pi^3/Gamma(1/4)^4", precision) / (a * a);
    CHECK((ratio.value - one).abs_val() < BigInt(BigInt::BASE));

    check_same("zeta(2)", "pi^2/6", places);
    check_same("zeta(12)", "691*pi^12/638512875", places);
    check_same("zeta(3)", "zeta3", places);
    // Ramanujan: zeta(7) = 19 pi^7 / 56700 - 2 * the sum of 1 / (k^7 (e^(2 pi k) - 1))
    Real sum(0, precision);
    const Real step = evaluate("exp(2*pi)", precision);
    Real power(1, precision);
    for (ll k = 1; k <= 600; k++) {  // e^(-2 pi) is 0.0019, so this is enough for 1,600 places
        power = power / step;
        Real term = power / (Real(1, precision) - power);
        for (int i = 0; i < 7; i++) term = term / k;
        sum = sum + term;
    }
    const Real difference = evaluate("19*pi^7/56700-zeta(7)", precision) - sum * 2;
    CHECK(difference.value.abs_val() < BigInt(BigInt::BASE));
}

// Those from arithmetic-geometric means against others, which come from a series. Legendre's formula has Gamma(x) Gamma(x + 1/2)
// for Gamma(2x), and the one of Gauss has Gamma(x) Gamma(x + 1/3) Gamma(x + 2/3) = 2 pi 3^(1/2 - 3x) Gamma(3x).
static void test_gamma() {
    auto gamma = [](ll top, ll bottom) { return "Gamma(" + std::to_string(top) + "/" + std::to_string(bottom) + ")"; };
    for (ll places : {5, 50, 400, 2500})
        for (ll k = 1; k < 12; k++) {
            const string over_12 = std::to_string(k) + "/12";
            if (k % 3) check_same(gamma(k, 36) + "*" + gamma(k + 12, 36) + "*" + gamma(k + 24, 36), "2*pi*3^(1/2-" + over_12 + ")*" + gamma(k, 12), places);
            else check_same(gamma(k, 24) + "*" + gamma(k + 12, 24), "2^(1-" + over_12 + ")*sqrt(pi)*" + gamma(k, 12), places);
            check_same(gamma(k, 12) + "*" + gamma(12 - k, 12), "pi/sin(pi*" + over_12 + ")", places);
        }
    check_same("Gamma(2/8)/Gamma(1/4)", "1", 100);
    check_same("Gamma(1/1000000)*Gamma(999999/1000000)", "pi/sin(pi/1000000)", 30);
}

// Equations against other formulas for their solutions. A wrong slope would stop Newton's method or the proof.
static void test_solutions() {
    for (ll places : {40, 100, 1000, 3000}) {
        for (auto [equation, solution] : vector<pair<const char *, const char *>>{
                 {"solve(x^2-2,1.4)", "sqrt(2)"}, {"solve(x^2-2,-1.4)", "-sqrt(2)"}, {"solve(2-x*x,1.4)", "sqrt(2)"},
                 {"solve(x^5-7,1)", "root(7,5)"}, {"solve(x^-3-1/5,1.7)", "cbrt(5)"}, {"solve(1/x-e,0.4)", "1/e"},
                 {"solve(x^2-x-1,1.6)", "phi"}, {"solve(sqrt(x)-pi,9.9)", "pi^2"}, {"solve(cbrt(x)-e,20)", "e^3"},
                 {"solve(root(x,7)-phi,29)", "phi^7"}, {"solve(exp(x)-2,0.7)", "log(2)"}, {"solve(log(x)-1,2.7)", "e"},
                 {"solve(sin(x)-1/3,0.3)", "arcsin(1/3)"}, {"solve(cos(x)-1/3,1.2)", "arccos(1/3)"},
                 {"solve(tan(x)-1,0.8)", "pi/4"}, {"solve(tan(x)-1,3.9)", "5*pi/4"}, {"solve(arcsin(x)-1,0.84)", "sin(1)"},
                 {"solve(arccos(x)-1,0.54)", "cos(1)"}, {"solve(arctan(x)-1,1.5)", "tan(1)"},
                 {"solve(sinh(x)-3,1.8)", "arcsinh(3)"}, {"solve(cosh(x)-3,-1.8)", "-arccosh(3)"},
                 {"solve(tanh(x)-1/3,0.35)", "arctanh(1/3)"}, {"solve(arcsinh(x)-1,1.2)", "sinh(1)"},
                 {"solve(arccosh(x)-1,1.5)", "cosh(1)"}, {"solve(arctanh(x)-1,0.76)", "tanh(1)"},
                 {"solve(2^x-3,1.6)", "log(3)/log(2)"}, {"solve(x^x-27,2.9)", "3"}, {"solve(x^pi-2,1.2)", "2^(1/pi)"},
                 {"solve(x-cos(x),0.7)", "dottie"}, {"solve(x/(x+1)-3/4,2.9)", "3"}, {"solve(x-1/10^30,0)", "1/10^30"},
                 {"solve(x^3-3*x+1,0.35)", "2*sin(pi/18)"}, {"solve(x^2-solve(x^2-16,4),2)", "2"},
                 {"1+2*solve(x^2-2,1.4)", "1+sqrt(8)"}, {"solve(x^300-x^299-1,1.02)-solve(x^300-x^299-1,1.01)", "0"}})
            check_same(equation, solution, places);
        // a polynomial with whole numbers has to change its sign within the error
        const Real x = evaluate("solve(x^5-x-1,1.2)", Precision::at_least(places, no_limits));
        const BigInt one = BigInt(1).shift(x.precision.limbs);
        auto sign = [&](const BigInt &top) {
            const BigInt square = one * one, fourth = square * square;
            return (top * top * top * top * top - top * fourth - one * fourth).sign;
        };
        const BigInt error = (ll)ceil(x.error);
        CHECK(sign(x.value - error) < 0 && sign(x.value + error) > 0);
    }
    for (const char *equation : {"solve(x^2,0.1)", "solve(x^2+1,0.5)", "solve((x-1)^3,1)", "solve(3,1)", "solve(x-1)", "solve(x-1,)",
                                 "solve(x-1,y)", "solve(x-1,1.)", "solve(y-1,1)", "x-1", "solve(x-1,1)+x", "solve(cos(x)-2,1)"}) {
        bool refused = false;
        try {
            evaluate(equation, Precision::at_least(100, no_limits));
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << equation << "\n";
        CHECK(refused);
    }
    // the largest n goes down with what is in the equation
    const ll polynomial = *read_table_row("A999999,1,constant,,,,\"solve(x^2-2,1.4)\"").largest;
    const ll cosine = *read_table_row("A999999,1,constant,,,,cos(1)").largest;
    const ll equation = *read_table_row("A999999,1,constant,,,,\"solve(x-cos(x),0.7)\"").largest;
    CHECK(polynomial > 100000 && equation < cosine && equation > cosine / 3);
}

// Rows such as those in web/data/tables
static void test_rows() {
    auto digits = [](const string &line, ll count) {
        const NativeSequence sequence = read_table_row(line);
        string text;
        const vector<Num> listed = sequence.list(sequence.offset + count - 1, no_limits);
        for (ll i = 0; i < count; i++) {
            CHECK(compute_native(sequence, sequence.offset + i, no_limits) == listed[i]);
            text += (i && sequence.offset < 0 ? " " : "") + listed[i].to_string();
        }
        return text;
    };
    CHECK_EQUAL(digits("A019609,1,constant,,,,pi*e", 20), "85397342226735670654");
    CHECK_EQUAL(digits("A999999,1,constant,,2,,pi*e/8", 12), "100010001010");  // 1.0001000101...
    CHECK_EQUAL(digits("A999999,-2,constant,,,,1/807", 5), "1 2 3 9 1");       // 0.00123915...
    CHECK_EQUAL(digits("A060295,18,constant,,,,exp(pi*sqrt(163))", 32), "26253741264076874399999999999925");
    CHECK(read_table_row("A019609,1,constant,,,,pi*e").from_oeis);
    const string method = read_table_row("A019609,1,constant,,,,sin(1)+cos(2)").method;
    CHECK_EQUAL(method.find("Sine and cosine"), method.rfind("Sine and cosine"));  // said once
    // the more there is to calculate, the smaller the largest n
    const ll one = *read_table_row("A999999,1,constant,,,,sin(1)").largest;
    const ll two = *read_table_row("A999999,1,constant,,,,sin(1)+sin(2)+sin(3)").largest;
    CHECK(two < one && two > one / 3);
    CHECK_EQUAL(*read_table_row("A999999,1,constant,,,,pi+pi^2").largest, *read_table_row("A999999,1,constant,,,,pi").largest);
    for (const char *line : {"A019609,1,constant,,1,,pi*e", "A019609,1,constant,,x,,pi*e", "A019609,1,constant,,2 3,,pi*e", "A019609,1,constant,,-2,,pi*e",
                             "A019609,1,constant,proven,,,pi*e", "A019609,1,constant,,,8,pi*e", "A019609,1,constant,,,,"}) {
        bool refused = false;
        try {
            read_table_row(line);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << line << "\n";
        CHECK(refused);
    }
}

static void test_certain_digits() {
    const Precision precision = Precision::at_least(50, no_limits);
    auto digits = [&](const string &text, ll base, ll places) -> string {
        const optional<BigInt> result = digits_up_to(evaluate(text, precision), base, places);
        return result ? result->to_string() : "?";
    };
    CHECK_EQUAL(digits("pi", 10, 20), "314159265358979323846");
    CHECK_EQUAL(digits("pi*1000", 10, -2), "31");
    CHECK_EQUAL(digits("pi*1000", 2, -4), "196");
    CHECK_EQUAL(digits("1/8", 2, 3), "1");  // exact, so it is certain
    CHECK_EQUAL(digits("1/8", 10, 30), "125" + string(27, '0'));
    CHECK_EQUAL(digits("1/3+2/3", 10, 5), "?");  // it could be 0.99999...
    CHECK_EQUAL(digits("pi", 10, 80), "?");      // too few places
    CHECK_EQUAL(digits("1/(1/3-1/3)", 10, 5), "?");
    for (const char *text : {"", "pi+", "pie", "sqrt2", "sqrt(2", "2)", "log", "pi^", "1..2", "log(-1)", "sqrt(-1)", "(-2)^pi",
                             "root(2)", "root(2,0)", "root(2,251)", "root(2,pi)", "zeta(1)", "Gamma(0)", "Gamma(3/2)", "Gamma(pi)", "sine(1)"}) {
        bool refused = false;
        try {
            evaluate(text, precision);
        }
        catch (const EvalError &) {
            refused = true;
        }
        CHECK(refused);
    }
}

// ---- infinite sums ----

static double call(const string &name, double x) {
    static const map<string, double (*)(double)> functions{
        {"exp", exp}, {"log", log}, {"sin", sin}, {"cos", cos}, {"tan", tan}, {"sinh", sinh}, {"cosh", cosh}, {"tanh", tanh},
        {"arctan", atan}, {"arcsin", asin}, {"arctanh", atanh}, {"arcsinh", asinh}, {"factorial", [](double n) { return tgamma(n + 1); }}};
    if (auto found = functions.find(name); found != functions.end()) return found->second(x);
    const ll n = (ll)x;
    double a = name == "Lucas" ? 2 : 0, b = 1;
    if (name == "Fibonacci" || name == "Lucas") {
        for (ll i = 0; i < n; i++) tie(a, b) = pair{b, a + b};
        return a;
    }
    if (name == "prime") return (double)first_primes(n, no_limits).back();
    double count = 0, sum = 0, coprime = 0, primes = 0;
    for (ll d = 1; d <= n; d++) {
        if (n % d == 0) count++, sum += (double)d;
        coprime += gcd(d, n) == 1;
        primes += d > 1 && first_primes(d, no_limits)[primes] == d;
    }
    if (name == "zeta") return 1 + pow(2, -x) + pow(3, -x) + pow(4, -x) + pow(5, -x);  // the start of it
    return name == "tau" ? count : name == "sigma" ? sum : name == "totient" ? coprime : name == "primepi" ? primes : NAN;
}
static double power(double x, double y) { return pow(x, y); }
static double root(double x, ll k) { return pow(x, 1 / (double)k); }

// Compares what growth.cpp says about a term with the term itself, for many k. A term is f(k, c), where c(2) is the number 2.
template <class Term>
static void check_growth(const char *name, const Term &f, bool gets_small, bool gets_near_one = false) {
    const Precision precision = Precision::at_least(40, no_limits);
    auto constant = [&](ll n) { return Growth(Real(n, precision)); };
    auto number = [](ll n) { return (double)n; };
    bool small = false, near_one = false;
    for (ll start : {1, 2, 3, 5, 8, 13, 40}) {
        const Growth growth = f(Growth::index(start), constant);
        small = small || log2_of_sum(growth.most, (double)start) < INFINITY;
        near_one = near_one || log2_of_sum(growth.off_one, (double)start) < INFINITY;
        double factorials = 0;
        for (ll j = 0; j < 60; j++) {
            const double value = f((double)(start + j), number), size = log2(fabs(value));
            if (!(fabs(value) < 1e300) || fabs(value) < 1e-300) break;
            if (j > 0) factorials += log2((double)(start + j));
            auto at = [&](const Bound &bound) { return bound.at + bound.slope * (double)j + bound.factorials * factorials; };
            const double room = 1e-9 * (1 + fabs(size)), room_here = 1e-9 * (1 + fabs(value));
            const bool right = (!growth.most || size <= at(*growth.most) + room) && (!growth.least || size >= at(*growth.least) - room) &&
                               (!growth.off_one || fabs(value - 1) <= exp2(at(*growth.off_one)) * (1 + 1e-9) + 1e-12) &&
                               (!growth.low || value >= growth.low->at + growth.low->slope * (double)j - room_here) &&
                               (!growth.high || value <= growth.high->at + growth.high->slope * (double)j + room_here) &&
                               (growth.sign == 0 || value * growth.sign > 0);
            if (!right) cerr << name << " for k from " << start << ", at k = " << start + j << "\n";
            CHECK(right);
        }
    }
    if (small != gets_small || near_one != gets_near_one) cerr << name << ": " << small << " " << near_one << "\n";
    CHECK(small == gets_small && near_one == gets_near_one);
}

static void test_growth() {
#define TERM(expression) #expression, []([[maybe_unused]] auto k, [[maybe_unused]] auto c) { return expression; }
    check_growth(TERM(k), false);
    check_growth(TERM(c(1) / k), false);
    check_growth(TERM(c(1) / (k * k)), false);
    check_growth(TERM(c(1) / power(c(2), k)), true);
    check_growth(TERM(power(c(2), k) - c(7)), false);
    check_growth(TERM(c(1) / (power(c(2), k) - c(7))), true);
    check_growth(TERM(c(1) / (c(7) - power(c(2), k))), true);
    check_growth(TERM(c(1) / (power(c(3), k) - power(c(2), k))), true);
    check_growth(TERM(power(k, c(3)) / power(c(3), k)), true);
    check_growth(TERM((k - c(20)) * (c(30) - k) / power(c(3), k)), true);
    check_growth(TERM(power(-c(1) / c(3), k)), true);
    check_growth(TERM(c(1) - c(1) / power(c(2), k)), false, true);
    check_growth(TERM((c(1) + c(1) / power(c(2), k)) / (c(1) - c(1) / power(c(3), k))), false, true);
    check_growth(TERM(root(c(1) + c(5) / power(c(3), k), 2) - c(1)), true);
    check_growth(TERM(power(c(2), c(1) / power(c(2), k)) - c(1)), true);
    check_growth(TERM(power(k, c(1) / power(k, k))), false, true);
    check_growth(TERM(c(1) / power(c(2), k * (k + c(1)) / c(2))), true);
    check_growth(TERM(c(1) / power(c(2), power(c(2), k))), true);
    check_growth(TERM(c(1) / power(k, k)), true);
    check_growth(TERM(power(k, k)), false);
    check_growth(TERM(call("factorial", k) / power(k, k)), true);
    check_growth(TERM(power(c(1) / c(2) - c(1) / power(c(2), k), k)), true);
    check_growth(TERM(power(c(10), k) / call("factorial", k)), true);
    check_growth(TERM(call("factorial", c(2) * k - c(1))), false);
    check_growth(TERM(power(call("factorial", k), c(2)) / call("factorial", c(2) * k)), true);
    check_growth(TERM(call("factorial", c(2) * k) / power(call("factorial", k), c(2))), false);
    check_growth(TERM(call("factorial", c(3) * k + c(2)) / call("factorial", c(4) * k)), true);
    check_growth(TERM(c(1) / call("factorial", k * k)), true);
    check_growth(TERM(call("factorial", c(3))), false);
    check_growth(TERM(call("exp", -k) * call("sin", k)), true);
    check_growth(TERM(call("exp", -k * k) + power(c(2), -k)), true);
    check_growth(TERM(call("exp", c(1) / power(c(3), k))), false, true);
    check_growth(TERM(call("log", c(1) + c(1) / power(c(2), k))), true);
    check_growth(TERM(call("log", k) / power(c(2), k)), true);
    check_growth(TERM(c(1) / call("log", k + c(1))), false);
    check_growth(TERM(call("cos", c(1) / power(c(2), k))), false, true);
    check_growth(TERM(call("arctan", c(1) / power(c(2), k)) * call("arctan", k)), true);
    check_growth(TERM(call("tan", c(1) / power(c(3), k)) + call("arcsin", c(1) / power(c(3), k))), true);
    check_growth(TERM(call("arctanh", c(1) / power(c(3), k)) - call("arcsinh", c(1) / power(c(3), k))), true);
    check_growth(TERM(call("sinh", c(1) / power(c(3), k)) * call("tanh", k)), true);
    check_growth(TERM(c(1) / call("sinh", k)), true);
    check_growth(TERM(k / call("cosh", k)), true);
    check_growth(TERM(c(1) / call("Fibonacci", k)), true);
    check_growth(TERM(call("Fibonacci", k) / call("Lucas", c(2) * k)), true);
    check_growth(TERM(call("tau", k) * call("sigma", k) / power(c(2), k)), true);
    check_growth(TERM(call("primepi", k) / call("totient", k) / power(c(2), k)), true);
    check_growth(TERM(c(1) / power(c(2), call("prime", k))), true);
    check_growth(TERM(c(1) / power(c(2), call("sigma", k))), true);
    check_growth(TERM(call("zeta", k + c(1)) - c(1)), true);
    check_growth(TERM(call("zeta", c(2) * k)), false, true);
#undef TERM
}

static void test_series() {
    for (ll places : {40, 100, 200}) {
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"sum(1/factorial(k),0)", "e"}, {"sum(1/2^k,0)", "2"}, {"sum((-1/3)^k,1)", "-1/4"}, {"sum(k^2/2^k,1)", "6"},
                 {"sum(k/2^k,7)", "1/8"}, {"sum((-1)^k*pi^(2*k)/factorial(2*k),0)", "-1"}, {"sum(1/(k*2^k),1)", "log(2)"},
                 {"sum(2^(k+1)*factorial(k)^2/factorial(2*k+1),0)", "pi"}, {"sum(5^k/factorial(k)+1/2^k,0)", "exp(5)+2"},
                 {"sum(factorial(k)^2/(factorial(2*k)*k^2),1)", "pi^2/18"}, {"sum(1/Fibonacci(2^k),0)", "(7-sqrt(5))/2"},
                 {"sum(Fibonacci(k)/2^k,1)", "2"}, {"sum(Lucas(k)/3^k,0)", "3"}, {"sum(zeta(k)-1,2)", "1"},
                 {"sum((-1)^k*(zeta(k)-1),2)", "1/2"}, {"sum((zeta(2*k)-1)/k,1)", "log(2)"}, {"sum((zeta(k)-1)/k,2)", "1-gamma"},
                 {"sum(mu(k)/(2^k-1),1)", "1/2"}, {"sum(totient(k)/(2^k-1),1)", "2"}, {"sum(tau(k)/2^k-1/(2^k-1),1)", "0"},
                 {"sum(sigma(k)/3^k-k/(3^k-1),1)", "0"}, {"sum(sigma(k,3)/3^k-k^3/(3^k-1),1)", "0"},
                 {"sum(lambda(k)/(2^k-1),1)", "sum(1/2^(k^2),1)"}, {"sum(primepi(k)/2^k,1)", "2*sum(1/2^prime(k),1)"},
                 {"sum(harmonic(k)/2^k,1)", "2*log(2)"}, {"sum(harmonic(k,2)/2^k,1)", "pi^2/6-log(2)^2"},
                 {"sum(log(1+1/2^(2^k)),0)", "log(2)"}, {"sum(arctan(1/Fibonacci(2*k+1)),1)", "pi/4"},
                 {"sum(exp(-k),0)", "1/(1-1/e)"}, {"sum(cos(k)/2^k,0)", "(4-2*cos(1))/(5-4*cos(1))"},
                 {"sum(exp(-pi*k^2),1)", "(root(pi,4)/Gamma(3/4)-1)/2"}, {"sum(1/2^k*sum(1/3^k,0),0)", "3"},
                 // each term from the one before, also with 0 in the way or an irrational factor
                 {"sum((k-3)^2/2^k,0)", "12"}, {"sum((k-3)/factorial(k),0)", "-2*e"}, {"sum((-1)^(k*(k+1)/2)/2^k,0)", "2/5"},
                 {"sum(k*exp(-k),1)", "e/(e-1)^2"}, {"sum((-1)^k*k*log(2)^k/factorial(k),0)", "-log(2)/2"},
                 {"sum(1/(2*3^(2*k-1)),1)", "3/16"}, {"sum(4^k*5/(-5)^k,2)", "16/9"}, {"sum((5-2*k)*k/3^k,0)", "3/4"},
                 {"product(1+1/2^(2^k),0)", "2"}, {"product(1-1/2^k,1)", "sum((-1)^k*(1/2^(k*(3*k-1)/2)+1/2^(k*(3*k+1)/2)),1)+1"},
                 {"product((1+1/3^k)*(1-1/3^(2*k-1)),1)", "1"}, {"product(cos(1/2^k),1)", "sin(1)"}, {"product(root(2,2)^(1/2^k),0)", "2"},
                 {"product(k^3/2^k-k^3/2^k+1,1)", "1"}, {"product(1-2*k/2^k,1)", "0"}})
            check_same(series, value, places);
    }
    check_same("sum(1/(2^k-1),1)", "sum((1+1/2^k)/((1-1/2^k)*2^(k^2)),1)", 1000);  // Clausen
    for (const char *series : {"sum(1/k,1)", "sum(1,1)", "sum(2^k,1)", "product(1/2,1)", "product(1/2^k,1)",
                               "sum(1/k^log(k),1)", "sum(1/2^k)", "sum(1/2^k,)", "sum(1/2^k,-1)",
                               "sum(1/2^x,1)", "sum(k,1)", "k", "sum(1/2^k,1)+k", "sum(1/factorial(k-3),1)", "sum(1/factorial(k/2),1)",
                               "sum(mu(k)/2^k,0)", "sum(harmonic(k,0)/2^k,1)", "sum(tau(k,2)/2^k,1)", "sum(log(k-9)/2^k,1)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(100, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    // the digits after place 59,049 are certain only with 118,097 more, which are all 0
    const NativeSequence powers = read_table_row("A999999,0,constant,,,,\"sum(1/10^(3^k),0)\"");
    CHECK(compute_native(powers, 59048, no_limits) == 1);
    CHECK(compute_native(powers, 59999, no_limits) == 0);
    // the largest n is smaller if there is more than whole numbers in it
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/k^k,1)\"").largest > 10000);  // few terms
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/(2^k+1),1)\"").largest < 5000);  // many
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/exp(k),1)\"").largest == 250);
}

// Sums that converge slowly, from expansions in 1/k. The values are known, or from mpmath, or come from the zeta function.
static void test_slow_series() {
    for (ll places : {40, 100, 300}) {
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"sum(1/k^2,1)", "pi^2/6"}, {"sum(1/k^7,3)", "zeta(7)-1-1/128"}, {"sum(1/(k*(k+1)),1)", "1"},
                 {"sum(1/(k^2+1),1)", "(pi/tanh(pi)-1)/2"}, {"sum((-1)^k/(k^2+1),0)", "(1+pi/sinh(pi))/2"},
                 {"sum((-1)^k/k,1)", "-log(2)"}, {"sum((-1)^(k+1)/(2*k-1),1)", "pi/4"}, {"sum((-1)^(3*k)/(3*k+1),0)", "(pi/sqrt(3)+log(2))/3"},
                 {"sum(1/((3*k+1)*(3*k+2)),0)", "pi/(3*sqrt(3))"}, {"sum(1/(k*(k-1/2)),1)", "4*log(2)"},
                 {"sum(1/(k^2-k-1/2),1)", "pi*tan(pi*sqrt(3)/2)/sqrt(3)"}, {"sum(1/k-1/(k+20),1)", "harmonic(20)"},
                 {"product(1-1/k^2,2)", "1/2"}, {"product(1+1/k^2,1)", "sinh(pi)/pi"}, {"product((k^3-1)/(k^3+1),2)", "2/3"},
                 {"product(1+(-1)^k/(2*k+1),1)", "sqrt(2)/2"}, {"product(1-100/(k+10)^2,1)", "1/184756"},
                 {"product(1/(1-1/(6*k-2)^2),1)", "sqrt(3)/cbrt(4)"}, {"sum(1/(50*k+1)^2-1/(50*k+1)^2+1/k^4,1)", "zeta(4)"},
                 {"sum(1^k/k^2,1)", "pi^2/6"}})
            check_same(series, value, places);
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"sum(arctan(1/(k^2+k+1)),1)", "pi/4"}, {"sum(pi/2-arctan(k^2+k+1),1)", "pi/4"}, {"sum(log(1+1/(k*(k+2))),1)", "log(2)"},
                 {"sum(1/k-log(1+1/k),1)", "gamma"}, {"sum(arctanh(1/(2*k^2)),1)", "log(sinh(pi/sqrt(2))/sin(pi/sqrt(2)))/2"},
                 {"sum(exp(1/k)-1-1/k,1)", "sum(zeta(k)/factorial(k),2)"}, {"sum(cosh(1/k)-1,1)", "sum(zeta(2*k)/factorial(2*k),1)"},
                 {"sum(cos(1/k)-1,1)", "sum((-1)^k*zeta(2*k)/factorial(2*k),1)"}, {"sum(sin(1/k)/k,1)", "sum((-1)^k*zeta(2*k+2)/factorial(2*k+1),0)"},
                 {"sum(sinh(1/k)/k-1/k^2,1)", "sum(zeta(2*k+2)/factorial(2*k+1),1)"}, {"sum((-1)^k*log(1+1/k),1)", "log(2/pi)"},
                 {"sum(tan(1/k)*cos(1/k)-sin(1/k)+1/k^2,1)", "pi^2/6"}, {"sum(tanh(1/k)*cosh(1/k)-sinh(1/k)+1/k^2,1)", "pi^2/6"},
                 {"sum(arcsin(sin(1/k))-1/k+1/k^2,1)", "pi^2/6"}, {"sum(arccos(cos(1/k))-1/k+1/k^2,1)", "pi^2/6"},
                 {"sum(sin(1+1/k)-sin(1+1/(k+1)),1)", "sin(2)-sin(1)"}, {"sum(arctan(2+1/k)-arctan(2+1/(k+1)),1)", "arctan(3)-arctan(2)"},
                 {"sum(exp(2/k)-exp(2/(k+1)),1)", "exp(2)-1"}, {"sum(2^(1/k)-2^(1/(k+1)),1)", "1"},
                 {"sum((1+1/(k+1))^(k+1)-(1+1/k)^k,1)", "e-2"}, {"sum(arcsinh(1/k)-arcsinh(1/(k+1)),1)", "arcsinh(1)"},
                 {"sum(sqrt(1+1/k^2)-sqrt(1+1/(k+1)^2),1)", "sqrt(2)-1"}, {"sum(root(1+1/k,3)-(1+1/(k+1))^(1/3),1)", "cbrt(2)-1"},
                 {"sum(sqrt(k^2+1)-k-sqrt((k+1)^2+1)+k+1,1)", "sqrt(2)-1"}})
            if (places <= 100) check_same(series, value, places);
    }
    check_same("sum(1/(k^2+1),1)", "(pi/tanh(pi)-1)/2", 1500);
    // it can't be split into powers of 1/k, or it doesn't converge
    for (const char *series : {"sum(1/k,1)", "sum(1,1)", "sum(k,1)", "sum((-1)^k,1)", "sum(1/(2*k)-1/(3*k),1)", "sum((-1)^k/k+1/k,1)",
                               "sum(1/sqrt(k)^3,1)", "sum(sin(k)/k^2,1)", "sum((-1)^(k*(k+1)/2)/k,1)",
                               "product(1+1/k,1)", "product(2,1)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(100, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/(k^2+1),1)\"").largest == 3000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(sin(1/k)^2,1)\"").largest == 500);
}

// Sums and products over primes. The Euler product of the zeta function gives closed forms.
static void test_prime_series() {
    for (ll places : {30, 100, 400}) {
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"product(1-1/prime(k)^2,1)", "6/pi^2"}, {"product(1-1/prime(k)^2,3)", "9/pi^2"},
                 {"product(1+1/prime(k)^2,1)", "15/pi^2"}, {"product((prime(k)^2+1)/(prime(k)^2-1),1)", "5/2"},
                 {"product(1/(1-1/prime(k)^3),1)", "zeta(3)"}, {"product(1+1/prime(k)^3,1)", "zeta(3)/zeta(6)"},
                 {"product(1+1/(prime(k)*(prime(k)-1)),1)", "zeta(2)*zeta(3)/zeta(6)"},
                 // these only have expansions for p > 7 or so
                 {"product((1-7/prime(k))*(1+7/prime(k))/(1-49/prime(k)^2)*(1-1/prime(k)^2),5)", "1225/(128*pi^2)"},
                 {"sum(1/(prime(k)^2-1),1)", "sum(1/prime(k)^2,1)+sum(1/(prime(k)^4-prime(k)^2),1)"}})
            check_same(series, value, places);
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"sum(1/prime(k)^2,1)", "sum(mu(k)/k*log(zeta(2*k)),1)"},
                 {"sum(1/prime(k)^5,1)", "sum(mu(k)/k*log(zeta(5*k)),1)"},
                 {"sum(log(1-1/prime(k)^2),1)", "log(6/pi^2)"}, {"sum(arctanh(1/prime(k)^2),1)", "log(5/2)/2"},
                 {"product(sqrt(1-1/prime(k)^2),1)", "sqrt(6)/pi"}, {"product(exp(1/prime(k)^2),1)", "exp(sum(1/prime(k)^2,1))"},
                 {"sum(log(1-1/prime(k))+1/prime(k),1)", "sum(mu(k)/k*log(zeta(k)),2)"},
                 {"product((1-1/prime(k))^(1/prime(k)),1)", "exp(sum(log(1-1/prime(k))/prime(k),1))"}})
            if (places <= 100) check_same(series, value, places);
    }
    check_same("product(1-1/prime(k)^2,1)", "6/pi^2", 1200);
    // these diverge, or aren't functions of the prime with a power series in 1/p
    for (const char *series : {"sum(1/prime(k),1)", "product(1-1/prime(k),1)", "product(1/2,1)",
                               "sum(1+1/prime(k)^2,1)", "sum(k/prime(k)^3,1)",
                               "sum(1/prime(prime(k))^2,1)", "sum(1/prime(k+1)^2,1)", "sum((-1)^prime(k)/prime(k)^2,1)",
                               "sum(1/sqrt(prime(k))^3,1)", "sum(1/prime(k)^2,99999)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(100, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/prime(k)^2,1)\"").largest == 2100);
    CHECK(*read_table_row("A999999,1,constant,,,,\"product(1-1/(prime(k)-1)^2,2)\"").largest == 1300);
    CHECK(*read_table_row("A999999,1,constant,,,,\"product(cos(pi/prime(k)),2)\"").largest == 1100);
}

// The sum of (-1)^k f(k) for k >= 0, by Cohen, Rodriguez Villegas and Zagier, "Convergence acceleration of alternating
// series", 2000, algorithm 1. Every term gives 0.77 digits. f is an expression with k in it.
static Real alternating(const string &f, ll places) {
    const Precision precision = Precision::at_least(places + 20, no_limits);
    const ll n = (ll)((double)places / 0.76) + 5;
    BigInt d = 1, before = 3;  // d = ((3 + sqrt(8))^n + (3 - sqrt(8))^n) / 2, from a recurrence
    for (ll i = 0; i < n; i++) {
        const BigInt next = i == 0 ? BigInt(3) : before * 6 - d;
        d = i == 0 ? d : before, before = next;
    }
    d = before;
    BigInt b = -1, c = -d;
    Real sum(0, precision);
    for (ll k = 0; k < n; k++) {
        c = b - c;
        string term;
        for (char letter : f) term += letter == 'k' ? "(" + to_string(k) + ")" : string(1, letter);
        sum = sum + evaluate(term, precision) * Real(c.shift(precision.limbs), 0, precision);
        b = b * (2 * (k + n) * (k - n)) / ((2 * k + 1) * (k + 1));
    }
    return sum / Real(d.shift(precision.limbs), 0, precision);
}

static void test_zeta() {
    // with large s, where 1/(1/q)^s once lost s log10(q) places. These sums need only the terms up to 1/100^100.
    string by_sevens = "(1", alternating_l = "(1";
    for (ll j = 1; 7 * j + 1 < 110; j++) by_sevens += "+1/" + std::to_string(7 * j + 1) + "^100";
    for (ll j = 3; j < 110; j += 2) alternating_l += (j % 4 == 3 ? "-1/" : "+1/") + std::to_string(j) + "^100";
    check_same("zeta(100,1/7)/7^100", by_sevens + ")", 200);
    check_same("L(-4,100)", alternating_l + ")", 200);
    // against another method. The sum of (-1)^k / (k + 1)^s is (1 - 2^(1 - s)) zeta(s)
    for (auto [f, value] : vector<pair<const char *, const char *>>{
             {"1/root(k+1,2)^3", "(1-1/sqrt(2))*zeta(3/2)"},
             {"1/root(k+1,3)", "(1-root(2,3)^2)*zeta(1/3)"},
             {"log(k+1)/(k+1)^3", "-(3/4*zeta(3,1,1)+log(2)/4*zeta3)"},
             {"log(k+1)^2/(k+1)^2", "zeta(2,1,2)/2+log(2)*zeta(2,1,1)-log(2)^2/2*zeta(2)"},
             {"log(k+1)/(k+1)", "log(2)^2/2-gamma*log(2)"},
             {"1/(2*k+1)^2", "L(-4,2)"}, {"1/root(2*k+1,2)", "L(-4,1/2)"},
             {"log(2*k+1)/(2*k+1)^2", "-L(-4,2,1)"}, {"log(2*k+1)^2/(2*k+1)", "L(-4,1,2)"}}) {
        const Real x = alternating(f, 200), y = evaluate(value, x.precision);
        CHECK(y.error < 1e9);
        const Real difference = x - y;
        if (difference.value.a.size() > 3) cerr << f << " isn't " << value << "\n";  // so equal in 200 places or more
        CHECK(difference.value.a.size() <= 3);
    }
    for (const char *refused_one : {"zeta(1)", "zeta(1,2)", "zeta(1,1,1)", "zeta(2,0)", "zeta(2,-1/2)", "zeta(2,1,-1)", "zeta(2,1,1/2)", "stieltjes(-1)",
                                    "stieltjes(1/2)", "L(1,1)", "L(3,2)", "L(1/2,2)", "sum(zeta(k+2,1,1),1)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(refused_one, Precision::at_least(50, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << refused_one << "\n";
        CHECK(refused);
    }
    // 1 / 10^400 is too large for a double, but still known
    const Precision many = Precision::at_least(500, no_limits);
    const Real small = Real(1, many) / Real(power_of(10, 400).shift(many.limbs), 0, many);
    CHECK(small.error < 5 && small.value == power_of(10, many.places() - 400));

    CHECK(*read_table_row("A999999,1,constant,,,,\"stieltjes(1)/2\"").largest == 10010);
    CHECK(*read_table_row("A999999,1,constant,,,,\"zeta(2)\"").largest == 1000000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"zeta(3)\"").largest == *read_table_row("A999999,1,constant,,,,zeta3").largest);
    // the longer the numbers in the series, the smaller the largest n
    CHECK(*read_table_row("A999999,1,constant,,,,\"zeta(5)\"").largest == 150000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"zeta(21)\"").largest == 30000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"Gamma(1/5)\"").largest == 130000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"Gamma(7/12)^2/Gamma(1/6)\"").largest == 250000);
    CHECK(*read_table_row("A999999,1,constant,,,,\"zeta(sqrt(2))\"").largest == 5005);
    CHECK(*read_table_row("A999999,1,constant,,,,\"L(-163,2)\"").largest < 2000);
}

static bool is_zero_within_error(const Real &x) {
    const BigInt most = (ll)x.error + 1;
    return x.value <= most && x.value >= -most;
}

// The parts that zeta functions are made of, against other methods for the same numbers
static void test_zeta_parts() {
    for (ll places : {30, 400, 2900}) {  // the last one is more than the series for short numbers is for
        const Precision precision = Precision::at_least(places, no_limits);
        Logarithms logarithm(precision);
        const ll step = places < 100 ? 1 : places < 1000 ? 7 : 101;
        auto check = [&](ll n) {
            const Real ours = logarithm(n), difference = ours - function_at("log", Real(n, precision));
            CHECK(ours.error < 1e9 && is_zero_within_error(difference));
        };
        for (ll n = 1; n <= 1200; n += step) check(n);
        for (ll n : {65537, 66999, 67003, 1000003}) check(n);  // around the largest n for that series, and above
        // B(2i) / (2i)! is 2 zeta(2i) / (2 pi)^(2i), with alternating signs
        const size_t count = places < 1000 ? 90 : 40;
        const vector<Real> bernoulli = bernoulli_over_factorials(count, precision);
        CHECK_EQUAL(bernoulli.size(), count);
        const Real square = evaluate("4*pi^2", precision);
        Real power = square;
        for (size_t i = 1; i <= count; i++, power = power * square) {
            const Real expected = zeta_of_whole(2 * (ll)i, precision) * 2 / power;
            const Real difference = i % 2 == 1 ? bernoulli[i - 1] - expected : bernoulli[i - 1] + expected;
            CHECK(difference.error < 1e9 && is_zero_within_error(difference));
        }
    }
}

// The sums of powers over the primes: numbers that don't start at 1, large denominators, and characters
static void test_power_sums() {
    // the character of d as a sum over the classes modulo |d|, where every one is a sum of its own
    auto by_classes = [](ll d, const string &s, int derivative = 0) {
        string sum = "(0";
        for (ll k = 1; k < abs(d); k++)
            if (const int sign = kronecker(d, k); sign != 0)
                sum += (sign == 1 ? "+zeta(" : "-zeta(") + s + "," + to_string(k) + "/" + to_string(abs(d)) +
                       (derivative > 0 ? "," + to_string(derivative) : "") + ")";
        return sum + ")";
    };
    for (ll places : {30, 250}) {
        for (auto [x, y] : vector<pair<string, string>>{
                 {"zeta(3/2,7/2)", "zeta(3/2,1/2)-sqrt(2)^3*(1+1/sqrt(3)^3+1/sqrt(5)^3)"},
                 {"zeta(1/3,29/6)", "zeta(1/3,5/6)-root(6,3)*(1/root(5,3)+1/root(11,3)+1/root(17,3)+1/root(23,3))"},
                 {"zeta(3,500)-zeta(3,501)", "1/500^3"},  // fewer terms than what is left out before them, for few places
                 // the terms of the first two are added one by one, and those of the last one over the primes
                 {"zeta(5/2,1/1006)+zeta(5/2,252/503)", "sqrt(2)^5*zeta(5/2,1/503)"},
                 {"zeta(2,1/1006,1)+zeta(2,252/503,1)", "4*zeta(2,1/503,1)+log(2)*4*zeta(2,1/503)"},
                 {"zeta(1/2,1/6,1)+zeta(1/2,1/2,1)+zeta(1/2,5/6,1)", "sqrt(3)*zeta(1/2,1/2,1)+log(3)*sqrt(3)*zeta(1/2,1/2)"},
                 {"L(-163,0)", "1"}, {"L(-163,1)", "pi/sqrt(163)"}, {"L(-84,1)", "4*pi/sqrt(84)"}, {"L(12,1)", "log(2+sqrt(3))/sqrt(3)"},
                 {"L(-20,1/2)", by_classes(-20, "1/2") + "/sqrt(20)"}, {"L(21,5/3)", by_classes(21, "5/3") + "/root(21,3)^5"},
                 // powers with whole numbers in them, which can cancel exactly, unlike the logarithms
                 {"L(-20,0,1)", by_classes(-20, "0", 1) + "-log(20)*L(-20,0)"},
                 {"L(21,-1,1)", "21*(" + by_classes(21, "-1", 1) + ")-log(21)*L(21,-1)"},
                 {"L(-24,-1/2)", by_classes(-24, "-1/2") + "*sqrt(24)"}})
            check_same(x, y, places);
    }
}

static void check_zeta(ll places) {
    for (auto [x, y] : vector<pair<const char *, const char *>>{
             {"zeta(-1/2)", "-zeta(3/2)/(4*pi)"},  // from the functional equation
             {"zeta(-1,1,1)", "1/12-log(glaisher)"}, {"zeta(-2,1,1)", "-zeta3/(4*pi^2)"}, {"zeta(0,1,1)", "-log(2*pi)/2"},
             {"zeta(-4,1,1)", "3*zeta(5)/(4*pi^4)"}, {"zeta(-3,1,1)", "-11/720+(gamma+log(2*pi))/120-3*zeta(4,1,1)/(4*pi^4)"},
             {"zeta(5/2,1/2)", "(4*sqrt(2)-1)*zeta(5/2)"}, {"zeta(2,1/4)", "pi^2+8*catalan"},
             {"zeta(0,1/3,1)", "log(Gamma(1/3))-log(2*pi)/2"},
             {"zeta(-1,1/4,1)", "catalan/(4*pi)-zeta(-1,1,1)/8"},
             {"stieltjes(0)", "gamma"}, {"stieltjes(0,1/2)", "gamma+2*log(2)"},
             {"stieltjes(1,1/2)", "stieltjes(1)-2*gamma*log(2)-log(2)^2"},
             {"stieltjes(1)", "(stieltjes(1,1/3)+stieltjes(1,2/3)+stieltjes(1))/3+gamma*log(3)+log(3)^2/2"},
             {"stieltjes(2,3)", "stieltjes(2)-log(2)^2/2"},
             {"L(-4,2)", "catalan"}, {"L(-4,3)", "pi^3/32"}, {"L(-7,1)", "pi/sqrt(7)"}, {"L(5,1)", "2*log((1+sqrt(5))/2)/sqrt(5)"},
             {"L(5,2)", "4*pi^2/(25*sqrt(5))"}, {"L(8,1)", "log(3+2*sqrt(2))/sqrt(8)"}, {"L(-23,0)", "3"},
             {"L(-4,0,1)", "2*log(Gamma(1/4))-log(2*pi)-log(2)/2"}, {"L(-4,-1,1)", "2*catalan/pi"},
             {"zeta(solve(zeta(x)-2,1.7))", "2"}})
        check_same(x, y, places);
    if (places <= 700)  // these take longer, as every term needs its own power
        for (auto [x, y] : vector<pair<const char *, const char *>>{
                 {"zeta(sqrt(2),1/2)", "(2^sqrt(2)-1)*zeta(sqrt(2))"}, {"zeta(sqrt(2),sqrt(3))-zeta(sqrt(2),sqrt(3)+1)", "1/sqrt(3)^sqrt(2)"},
                 {"zeta(0,sqrt(2)+1,1)-zeta(0,sqrt(2),1)", "log(2)/2"}, {"stieltjes(3)", "stieltjes(3,2)"},
                 {"zeta(4,1/2,3)", "15*zeta(4,1,3)+48*log(2)*zeta(4,1,2)+48*log(2)^2*zeta(4,1,1)+16*log(2)^3*zeta(4)"}})
            check_same(x, y, places);
}

static void test_zeta_identities() {
    for (ll places : {20, 100, 700}) check_zeta(places);
}

// The four methods for whole s against the Euler-Maclaurin formula, which zeta(s,1) uses
static void test_whole_zeta() {
    for (auto [places, most, step] : vector<tuple<ll, ll, ll>>{{10, 70, 1}, {90, 130, 1}, {300, 90, 3}, {1000, 40, 5}, {3000, 25, 11}})
        for (ll s = 2; s <= most; s += step) check_same("zeta(" + to_string(s) + ")", "zeta(" + to_string(s) + ",1)", places);
    for (ll s : {249, 250, 401, 998, 999}) check_same("zeta(" + to_string(s) + ")", "zeta(" + to_string(s) + ",1)", 700);
    check_same("zeta(100000)", "1", 20000);
    // the sum over all s: 1/2^2 + 1/3^2 + ... + 1/2^3 + ... is 1/(1 2) + 1/(2 3) + ... = 1
    check_same("sum(zeta(k)-1,2)", "1", 400);
}

// This is where Bernoulli numbers with fewer places come in.
static void test_zeta_with_many_places() { check_zeta(2600); }

// Sums over the primes of a class, and with log(p), against Euler products of other functions
static void check_prime_classes(const vector<ll> &all_places) {
    for (ll places : all_places) {
        for (auto [series, value] : vector<pair<const char *, const char *>>{
                 {"product(1/(1-1/prime(k,1,4)^2),1)*product(1/(1+1/prime(k,3,4)^2),1)", "catalan"},
                 {"product(1/(1-1/prime(k,1,4)^2),1)*product(1/(1-1/prime(k,3,4)^2),1)*4/3", "pi^2/6"},
                 {"product(1/(1-1/prime(k,1,3)^3),1)*product(1/(1+1/prime(k,2,3)^3),1)", "L(-3,3)"},
                 // (5/p) is 1 for p = 1 or 4 (mod 5), and -1 for 2 or 3
                 {"product(1/(1-1/prime(k,1,5)^2),1)*product(1/(1-1/prime(k,4,5)^2),1)*product(1/(1+1/prime(k,2,5)^2),1)*"
                  "product(1/(1+1/prime(k,3,5)^2),1)", "L(5,2)"},
                 {"product(1/(1-1/prime(k,1,8)^2),1)*product(1/(1+1/prime(k,3,8)^2),1)*product(1/(1+1/prime(k,5,8)^2),1)*"
                  "product(1/(1-1/prime(k,7,8)^2),1)", "L(8,2)"},
                 // |L(2, chi)|^2 for the character mod 5 with chi(2) = i, which isn't real
                 {"product(1/(1-1/prime(k,1,5)^2)^2,1)*product(1/(1+1/prime(k,4,5)^2)^2,1)*product(1/(1+1/prime(k,2,5)^4),1)*"
                  "product(1/(1+1/prime(k,3,5)^4),1)", "((zeta(2,1/5)-zeta(2,4/5))^2+(zeta(2,2/5)-zeta(2,3/5))^2)/625"},
                 {"sum(1/prime(k,1,7)^3,1)+sum(1/prime(k,2,7)^3,1)+sum(1/prime(k,3,7)^3,1)+sum(1/prime(k,4,7)^3,1)+"
                  "sum(1/prime(k,5,7)^3,1)+sum(1/prime(k,6,7)^3,1)+1/7^3", "sum(1/prime(k)^3,1)"},
                 {"sum(1/prime(k,1,4)^2,2)", "sum(1/prime(k,1,4)^2,1)-1/25"},
                 // the sum of log(p) / p^(m s) over all m is that of Lambda(n) / n^s, which is -zeta'(s) / zeta(s)
                 {"sum(log(prime(k))/(prime(k)^2-1),1)", "-zeta(2,1,1)/zeta(2)"},
                 {"sum(-log(prime(k))*2/(prime(k)^3-1),1)", "2*zeta(3,1,1)/zeta(3)"},
                 {"sum(log(prime(k))^2*prime(k)^2/(prime(k)^2-1)^2,1)", "(zeta(2,1,2)*zeta(2)-zeta(2,1,1)^2)/zeta(2)^2"},
                 {"sum(log(prime(k))/prime(k)^2,2)", "sum(log(prime(k))/prime(k)^2,1)-log(2)/4"}})
            if (places <= 200 || series[0] == 'p') check_same(series, value, places);
    }
}

// The sum of chi(p) / p^2 over the odd primes, for the character mod 4, is the sum of mu(k) log L(chi^k, 2k) / k, where
// chi^k is chi for an odd k, and 1 at odd numbers for an even k. Each log L(..., 2k) is about 3^-2k, so k < 450 is enough
// for 410 places. Above s = 200, L(-4, s) is written as its sum, as l_function refuses so large an s.
static string moebius_of_l_values() {
    string sum;
    for (ll k = 1; k < 450; k++) {
        ll rest = k, sign = 1;
        for (ll d = 2; d * d <= rest; d++)
            if (rest % d == 0) {
                rest /= d, sign = -sign;
                if (rest % d == 0) sign = 0;
            }
        if (rest > 1) sign = -sign;
        if (sign == 0) continue;
        const string s = std::to_string(2 * k);
        string value;
        if (k % 2 == 0) value = "zeta(" + s + ")*(1-1/2^" + s + ")";
        else if (2 * k <= 200) value = "L(-4," + s + ")";
        else {
            value = "(1";
            for (ll j = 3; (double)j < pow(10, 430.0 / (double)(2 * k)) + 2; j += 2) value += (j % 4 == 3 ? "-1/" : "+1/") + std::to_string(j) + "^" + s;
            value += ")";
        }
        sum += (sign > 0 ? "+log(" : "-log(") + value + ")/" + std::to_string(k);
    }
    return "(" + sum.substr(1) + ")";  // without the first +
}

static void test_prime_classes_with_many_places() {
    check_prime_classes({1000});
    // past 308 places, as a bound below the smallest double once cut these sums short
    check_same("sum(1/prime(k,1,4)^2,1)-sum(1/prime(k,3,4)^2,1)", moebius_of_l_values().c_str(), 410);
}

static void test_prime_classes() {
    check_prime_classes({30, 200});
    for (const char *series : {"sum(1/prime(k,2,4)^2,1)", "sum(1/prime(k,1,4),1)", "sum(log(prime(k))/prime(k),1)",
                               "sum(1/prime(k,1,101)^2,1)", "sum(log(prime(k,1,4))/prime(k,1,4)^2,1)",
                               "sum(1/(prime(k,1,4)*prime(k,3,4)),1)", "sum((1+log(prime(k)))/prime(k)^2,1)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(50, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/prime(k,1,4)^2,1)\"").largest == 2100);
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(1/prime(k,1,24)^2,1)\"").largest == 1100);
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(log(prime(k))/prime(k)^2,1)\"").largest == 600);
}

// Sums with powers of log(k), against derivatives of zeta. With 1/(k^2 - 1) = the sum of 1/k^(2j) for j >= 1, the sum of
// log(k)^r / (k^2 - 1) is the sum of (-1)^r zeta^(r)(2j), and with 1/(k^2 + 1), each has another (-1)^(j - 1). Each is
// about 2^-2j, so j < 95 is enough below 50 places.
static string zeta_series(int r, int sign, const string &scale = "") {
    string sum = "0";
    for (ll j = 1; j < 95; j++) {
        const bool negative = (r % 2 == 1) != (sign < 0 && j % 2 == 0);  // (-1)^r, times (-1)^(j - 1) for 1/(k^2 + 1)
        sum += string(negative ? "-" : "+") + "zeta(" + std::to_string(2 * j) + ",1," +
               std::to_string(r) + ")" + (scale.empty() ? "" : "/" + scale + "^" + std::to_string(j));
    }
    return sum;
}

static void check_log_series(const vector<ll> &all_places) {
    for (ll places : all_places) {
        for (auto [series, value] : vector<pair<string, string>>{
                 {"sum(log(k)/k^2,1)", "-zeta(2,1,1)"},
                 {"sum(log(k)^2/k^3,1)", "zeta(3,1,2)"},
                 {"sum(log(k)/(k+1)^2,1)", "-zeta(2,2,1)+sum(log(1-1/k)/k^2,2)"},
                 {"sum(log(k+1)/k^2,1)", "sum(log(k)/(k-1)^2,2)"},
                 // the sum over odd k is that of all k, minus the even ones, 2^-s times (zeta(s) + log(2) zeta(s))
                 {"sum(log(2*k+1)/(2*k+1)^2,0)", "-(log(2)/4*pi^2/6+3/4*zeta(2,1,1))"},
                 {"sum((-1)^(k+1)*log(k)/k^2,1)", "-(log(2)*pi^2/6+zeta(2,1,1))/2"}})
            check_same(series, value, places);
        if (places > 50) continue;
        check_same("sum(log(k)/(k^2-1),2)", zeta_series(1, 1), places);
        check_same("sum(log(k)^2/(k^2-1),2)", zeta_series(2, 1), places);
        check_same("sum(log(k)^3/(k^2+1),1)", zeta_series(3, -1), places);
        check_same("sum(log(k)/(4*k^2-1),1)", zeta_series(1, 1, "4"), places);
    }
}

static void test_log_series() {
    check_log_series({20, 50});
    // log(k) / k doesn't converge; the others need log(k) where these expansions have none
    for (const char *series : {"sum(log(k)/k,1)", "sum((-1)^k*log(k)/k,1)", "sum(log(k)^7/k^2,1)", "sum(1/(k^2*log(k)),2)",
                               "sum(log(log(k))/k^2,3)", "sum(log(k)*sqrt(k)/k^3,1)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(30, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum(log(k+1)/k^2,1)\"").largest == 450);
}

static void test_log_series_with_many_places() { check_log_series({300}); }

// An alternating sum from the averages of its partial sums, which is Euler's transform: for (-1)^k f(k) with a completely
// monotone f, n rounds of averages are off by less than f(first) / 2^n. It takes far more terms than the calculator.
static Real averaged_sum(const string &term, ll first, ll places) {
    const Precision precision = Precision::at_least(places + 10, no_limits);
    const ll rounds = (ll)((double)(places + 5) * log2(10.0)) + 2;
    vector<Real> sums;
    Real sum(0, precision);
    for (ll k = first; k <= first + rounds; k++) {
        sum = sum + evaluate(regex_replace(term, regex("k"), "(" + std::to_string(k) + ")"), precision);
        sums.push_back(sum);
    }
    for (ll round = 0; round < rounds; round++)
        for (size_t i = 0; i + 1 + round < sums.size(); i++) sums[i] = (sums[i] + sums[i + 1]) / 2;
    return sums[0];
}

static void check_accelerated_series(const vector<ll> &all_places) {
    for (ll places : all_places)
        for (auto [term, first] : vector<pair<string, ll>>{{"(-1)^k/log(k)", 2},
                                                            {"(-1)^(k-1)/(k+log(k))", 1},
                                                            {"(-1)^k/(k*log(k))", 2},
                                                            {"(-1)^k/log(log(log(k)))", 16},
                                                            {"(-1)^k/log(k*(k+1)/2)", 2},
                                                            {"-(-1)^k*3/sqrt(log(k)+k)", 1}}) {
            const Precision precision = Precision::at_least(places, no_limits);
            const Real fast = evaluate("sum(" + term + "," + std::to_string(first) + ")", precision);
            const Real difference = fast - averaged_sum(term, first, places).to(precision);
            const bool same = difference.error < 1e15 && (difference.value.is_zero() || (int)difference.value.a.size() <= 2);
            if (!same) cerr << term << " from " << first << "\n";
            CHECK(same);
        }
}

// A number such as -8.749 as an expression, with parts of 15 digits, because the calculator reads no decimal points
static string decimal(const string &number) {
    const bool negative = number[0] == '-';
    const size_t point = number.find('.');
    string sum = number.substr(negative, point - negative);
    for (size_t at = point + 1; at < number.size(); at += 15)
        sum += "+" + number.substr(at, 15) + "/10^" + std::to_string(min(at + 15, number.size()) - point - 1);
    return negative ? "-(" + sum + ")" : sum;
}

// Sums of (-1)^k times a completely monotone function, as Shape proves
static void test_accelerated_series() {
    check_accelerated_series({20, 50});
    // from mpmath, nsum with the method "alternating"
    check_same("sum((-1)^k/log(k),2)", decimal("0.92429989722293885595957018135959005377331939788692"), 45);
    check_same("sum((-1)^k/log(log(k)),3)", decimal("-8.7495512410859260857908629690645254143127437536626"), 45);
    check_same("sum((-1)^(k-1)/(k+log(k)),1)", decimal("0.76940215028080048412212697194600531557620553203354"), 45);
    // k - log(k) and k^log(k) aren't of a kind that the rules know, and log(k) isn't completely monotone
    for (const char *series : {"sum((-1)^(k-1)/(k-log(k)),1)", "sum((-1)^k/k^log(k),1)", "sum((-1)^k*log(k),2)",
                               "sum((-1)^k*log(k)/(k+log(k)),2)", "sum((-1)^k/log(k-1),2)"}) {
        bool refused = false;
        try {
            refused = !(evaluate(series, Precision::at_least(30, no_limits)).error < INFINITY);
        }
        catch (const EvalError &) {
            refused = true;
        }
        if (!refused) cerr << series << "\n";
        CHECK(refused);
    }
    CHECK(*read_table_row("A999999,1,constant,,,,\"sum((-1)^k/log(k),2)\"").largest == 1000);
}

static void test_accelerated_series_with_many_places() { check_accelerated_series({300}); }

// For whole numbers, zeta(s) has a method of its own, 4 to 10 times as fast as the one for zeta(s,a). The counts of their
// work are close, but not the same.
static void test_zeta_of_whole_numbers() {
    auto work = [](const string &expression) {
        Limits limits(nullptr, 0, 1000000);
        evaluate(expression, Precision::at_least(1000, limits));
        return limits.work();
    };
    for (const char *s : {"3", "5", "20"}) {
        const string whole = "zeta(" + string(s) + ")", general = "zeta(" + string(s) + ",1)";
        check_same(whole, general, 1000);
        CHECK(work(whole) != work(general));
    }
}

// zeta(1 - x) near x = 19 is a sum of large parts that cancel, so the slope near a solution needs more places than the
// solution, to prove that there is only one there.
static void test_equations_with_few_places() {
    const string root = decimal("19.067750847069662072791458365623447303384201732658539833474617785436");
    for (ll places : {5, 10, 25, 60}) check_same("solve(zeta(x)-zeta(1-x),19)", root, places);
}

// So many places that the errors on the way are larger than the largest double: from about 75,000 for sines and cosines,
// and 320,000 for the exponential function
static void test_many_places() {
    check_same("sin(pi/3)", "sqrt(3)/2", 80000);
    check_same("exp(1/3)^3", "e", 340000);
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_square_roots, test_pi, test_e, test_logarithms, test_equations, test_khinchin,
                                   test_counting, test_error_bounds, test_certain_digits, test_functions, test_gamma, test_rows, test_solutions, test_growth,
                                   test_series, test_slow_series, test_prime_series, test_zeta, test_zeta_identities,
                                   test_whole_zeta, test_zeta_with_many_places, test_zeta_parts, test_power_sums, test_prime_classes,
                                   test_prime_classes_with_many_places, test_log_series, test_log_series_with_many_places,
                                   test_accelerated_series, test_accelerated_series_with_many_places,
                                   test_zeta_of_whole_numbers, test_equations_with_few_places,
                                   test_many_places};
    return run_part(tests, argc, argv);
}
