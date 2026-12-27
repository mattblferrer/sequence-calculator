// Continued fractions and convergents, compared with patterns and exact calculations, further than the terms in the OEIS
// go.

#include <cmath>

#include "native/constants.hpp"
#include "native/tools.hpp"
#include "native_checks.hpp"

static NativeSequence sequence(const string &part, const string &expression, ll offset = 0) {
    return read_table_row("A999999," + to_string(offset) + ",fraction,," + part + ",,\"" + expression + "\"");
}

// The first "count" terms. Some are computed alone too, and have to be the same.
static vector<Num> first_terms(const NativeSequence &of, ll count) {
    const vector<Num> terms = of.list(of.offset + count - 1, no_limits);
    CHECK_EQUAL((ll)terms.size(), count);
    for (ll i = 0; i < count; i += i < 12 ? 1 : count / 5) CHECK(of.compute(of.offset + i, no_limits) == terms[i]);
    return terms;
}

static vector<Num> terms_of(const string &expression, ll count) { return first_terms(sequence("terms 0", expression), count); }

static vector<Num> these(const vector<ll> &values) { return {values.begin(), values.end()}; }

static void test_patterns() {
    auto check = [](const string &expression, const function<ll(ll k)> &term, ll count = 6000) {
        vector<Num> expected;
        for (ll k = 0; k < count; k++) expected.push_back(term(k));
        CHECK(terms_of(expression, count) == expected);
    };
    check("phi", [](ll) { return 1; });
    check("sqrt(2)", [](ll k) { return k ? 2 : 1; });
    check("sqrt(3)", [](ll k) { return k ? 2 - k % 2 : 1; });
    check("sqrt(19)", [](ll k) { return k ? array{8, 2, 1, 3, 1, 2}[k % 6] : 4; });
    // Euler: e, e^(1/m), e^2 and tanh(1/m)
    check("e", [](ll k) { return k ? k % 3 == 2 ? 2 * (k / 3 + 1) : 1 : 2; });
    check("e^2", [](ll k) {
        const ll i = (k - 1) / 5;
        return k ? array{3 * i + 2, 1LL, 1LL, 3 * i + 3, 12 * i + 18}[(k - 1) % 5] : 7;
    });
    for (ll m : {2, 7}) {
        check("exp(1/" + to_string(m) + ")", [m](ll k) { return k % 3 == 1 ? m * (2 * (k / 3) + 1) - 1 : 1; }, 1500);
        check("tanh(1/" + to_string(m) + ")", [m](ll k) { return k ? m * (2 * k - 1) : 0; }, 1500);
    }
    check("tan(1)", [](ll k) { return k % 2 ? k : 1; }, 1500);
    check("-phi", [](ll k) { return k ? k == 1 ? 2 : 1 : -2; });  // the floor of a negative number, and then as usual
}

// The numbers whose continued fractions start with the same terms as x are between p / q and (p + p') / (q + q'), where
// p / q and p' / q' are the last two convergents. So if x is there, all terms up to this one are right.
static void check_between(const string &expression, ll count, const function<bool(const BigInt &p, const BigInt &q)> &is_below) {
    const vector<Num> terms = terms_of(expression, count);
    const vector<Num> p = first_terms(sequence("numerators 0", expression), count);
    const vector<Num> q = first_terms(sequence("denominators 0", expression), count);
    for (ll k = 0; k < count; k++) {
        CHECK(p[k] == terms[k] * (k > 0 ? p[k - 1] : 1) + (k > 1 ? p[k - 2] : k));
        CHECK(q[k] == terms[k] * (k > 0 ? q[k - 1] : 0) + (k > 1 ? q[k - 2] : 1 - k));
    }
    for (ll k : {count - 1, count - 2}) {
        CHECK(is_below(p[k].to_big(), q[k].to_big()) == (k % 2 == 0));
        CHECK(is_below((p[k] + p[k - 1]).to_big(), (q[k] + q[k - 1]).to_big()) == (k % 2 != 0));
    }
}

static void test_roots() {
    for (auto [expression, n, k] : {tuple{"cbrt(2)", 2, 3}, {"cbrt(46)", 46, 3}, {"root(5,5)", 5, 5}, {"sqrt(709)", 709, 2}})
        check_between(expression, 5000, [n, k](const BigInt &p, const BigInt &q) {
            return big_pow(p, k, no_limits) < big_pow(q, k, no_limits) * (ll)n;
        });
}

// sum(1/2^(k^2),1) between the exact sum of the first 60 terms, and that plus the next one, doubled
static void test_sum() {
    static constexpr int LAST = 60;
    BigInt sum;
    for (int k = 1; k <= LAST; k++) sum += big_pow(2, LAST * LAST - k * k, no_limits);
    const BigInt one = big_pow(2, LAST * LAST, no_limits), rest = big_pow(2, 2 * LAST, no_limits);
    check_between("sum(1/2^(k^2),1)", 1000, [&](const BigInt &p, const BigInt &q) {
        const bool below = p * one <= sum * q;
        CHECK(below || p * one * rest > (sum * rest + BigInt(1)) * q);
        return below;
    });
}

// pi with Machin's formula: 16 arctan(1/5) - 4 arctan(1/239)
static void test_pi() {
    const BigInt one = big_pow(10, 6000, no_limits);
    auto inverse_tangent = [&](ll x) {
        BigInt sum, power = one / x;
        for (ll k = 1; !power.is_zero(); k += 2, power /= x * x) sum += k % 4 == 1 ? power / k : -(power / k);
        return sum;
    };
    const BigInt pi = inverse_tangent(5) * 16 - inverse_tangent(239) * 4, slack = 1000000;
    check_between("pi", 5000, [&](const BigInt &p, const BigInt &q) {
        const bool below = p * one < (pi - slack) * q;
        CHECK(below || p * one > (pi + slack) * q);
        return below;
    });
}

static void test_starts() {
    CHECK(first_terms(sequence("terms 0", "pi-3", 5), 4) == these({0, 7, 15, 1}));
    CHECK(first_terms(sequence("terms 1", "pi-3", 5), 4) == these({7, 15, 1, 292}));
    CHECK(first_terms(sequence("numerators -2", "pi"), 5) == these({0, 1, 3, 22, 333}));
    CHECK(first_terms(sequence("denominators -2", "pi", 1), 5) == these({1, 0, 1, 7, 106}));
    CHECK(first_terms(sequence("numerators -1", "pi"), 3) == these({1, 3, 22}));
    CHECK(first_terms(sequence("denominators 1", "pi"), 3) == these({7, 106, 113}));
    CHECK(sequence("numerators -2", "pi").compute(0, no_limits) == Num(0));
}

// Large terms need more places than usual. For the sum of 1/10^(k!), one term has 4! 3 - 2 * ... digits, and so on.
static void test_large_terms() {
    const vector<Num> terms = terms_of("sum(1/10^factorial(k),1)", 60);
    CHECK(terms[0] == Num(0) && terms[1] == Num(9) && terms[2] == Num(11) && terms[3] == Num(99));
    // the same with the first 6 terms of the sum, which gives over 60 terms, and Euclid's algorithm one step at a time
    BigInt b = big_pow(10, 720, no_limits), a;
    for (ll k = 1, f = 1; k <= 6; f *= ++k) a += big_pow(10, 720 - f, no_limits);
    for (size_t i = 0; i < 31; i++) {
        CHECK(terms[i].to_big() == a / b);
        BigInt rest = a % b;
        a = std::move(b);
        b = std::move(rest);
    }
}

// All terms that continued_fraction says are certain have to be those of every number in the interval.
static void test_certain() {
    const Precision precision = Precision::at_least(1, no_limits);  // one limb
    static constexpr ll ONE = BigInt::BASE;
    for (ll i = 1; i <= 3000; i++) {
        const ll value = (i * 7919 * 104729 + i * i * 1299709) % (5 * ONE) - ONE, error = 1 + i * i % 100000;
        const vector<Num> certain = continued_fraction(Real(value, (double)error, precision), 100);
        for (int j = 0; j <= 10; j++) {
            ll a = value - error + 2 * error * j / 10, b = ONE;
            for (const Num &term : certain) {
                if (b == 0) {
                    CHECK(false);
                    break;
                }
                const ll quotient = a / b - (a % b < 0);
                CHECK(term == Num(quotient));
                a = exchange(b, a - quotient * b);
            }
        }
        CHECK(certain.size() >= 1 || value / ONE != (value + 2 * error) / ONE || value / ONE != (value - 2 * error) / ONE);
        CHECK(continued_fraction(Real(value, (double)error, precision), 2).size() == min<size_t>(certain.size(), 2));
    }
    CHECK(continued_fraction(Real(5, INFINITY, precision), 5).empty());
}

static void test_rows() {
    auto fails = [](const string &row, const string &why) {
        try {
            read_table_row(row);
        }
        catch (const runtime_error &error) {
            if (string(error.what()).find(why) != string::npos) return true;
        }
        cerr << row << "\n";
        return false;
    };
    CHECK(fails("A999999,0,fraction,,,,pi", "needs terms"));
    CHECK(fails("A999999,0,fraction,,terms,,pi", "start"));
    CHECK(fails("A999999,0,fraction,,terms -1,,pi", "start"));
    CHECK(fails("A999999,0,fraction,,numerators -3,,pi", "start"));
    CHECK(fails("A999999,0,fraction,,numerators 1x,,pi", "start"));
    CHECK(fails("A999999,0,fraction,,terms 0,,", "no expression"));
    CHECK(fails("A999999,0,fraction,,terms 0,1 2,pi", "no first terms"));
    // the largest n, from the limits for the constant
    CHECK(*sequence("terms 0", "pi").largest == 149999);
    CHECK(*sequence("terms 1", "pi", 1).largest == 149999);
    CHECK(*sequence("terms 0", "e").largest == 39999);
    CHECK(*sequence("terms 0", "e+pi").largest == 149999);
    CHECK(*sequence("terms 0", "tanh(1/2)").largest == 1699);
    CHECK(*sequence("terms 0", "tanh(tanh(1))").largest == 13583);
    CHECK(*sequence("terms 0", "sqrt(e)").largest == 39999);
    CHECK(*sequence("terms 0", "exp(pi)").largest == 38811);
    CHECK(*sequence("numerators -2", "pi", 1).largest == 20002);
    CHECK(*sequence("terms 0", "khinchin").largest == 5820);
    // a fraction has no more terms, but the calculator can't know that it is one
    bool stopped = false;
    try {
        Limits limits(nullptr, 0, 20000);
        sequence("terms 0", "22/7").compute(5, limits);
    }
    catch (const EvalError &error) {
        stopped = error.kind == Failure::TooLarge;
    }
    CHECK(stopped);
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_patterns, test_roots, test_sum, test_pi, test_starts, test_large_terms, test_certain,
                                   test_rows};
    return run_part(tests, argc, argv);
}
