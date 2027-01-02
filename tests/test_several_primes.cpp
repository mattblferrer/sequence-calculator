// Power series modulo several primes at a time (SeveralField) against the same modulo one prime after the other (Field),
// which test_series.cpp checks against the definitions.

#include <functional>

#include "check.hpp"
#include "native/generating_functions.hpp"
#include "native/modular_series.hpp"
#include "num/big_math.hpp"

#ifdef HAS_SIMD_NTT
namespace {
struct Random {
    unsigned state = 1;
    unsigned operator()() { return (state = state * 1103515245u + 12345u) >> 2; }
};

// Several primes at a time, and each one alone
template <size_t COUNT>
struct Both {
    using Together = SeveralField<COUNT>;
    using Number = Together::Number;
    using Numbers = Together::Series;

    Limits limits;
    Together::Primes primes;
    optional<Together> together;
    vector<Field> alone;

    explicit Both(ll size, ll below = 1 << 30) {
        for (uint32_t &prime : primes) below = prime = Field::prime_for(size, below);
        together.emplace(primes, size, limits);
        for (const uint32_t prime : primes) alone.emplace_back(prime, size, limits);
    }

    Number random(Random &next, bool largest = false) const {
        Number result;
        for (size_t lane = 0; lane < COUNT; lane++) result[lane] = largest ? primes[lane] - 1 : next() % primes[lane];
        return result;
    }
    Numbers random_list(size_t count, Random &next, bool largest = false) const {
        Numbers result(count);
        for (Number &x : result) x = random(next, largest);
        return result;
    }
    static Series lane_of(const Numbers &list, size_t lane) {
        Series result;
        for (const Number &x : list) result.push_back(x[lane]);
        return result;
    }

    // Do both give the same? "calculate" is called with a field and with the same lists for it.
    template <class Function>
    void compare(const Function &calculate, const vector<Numbers> &lists) const {
        const Numbers found = calculate(*together, lists);
        for (size_t lane = 0; lane < COUNT; lane++) {
            vector<Series> own;
            for (const Numbers &list : lists) own.push_back(lane_of(list, lane));
            CHECK(lane_of(found, lane) == calculate(alone[lane], own));
        }
    }
};

template <class F>
using Lists = vector<SeriesOf<F>>;

template <size_t COUNT>
void test_numbers() {
    Random next;
    for (ll size : {1, 4, 5, 100, 3000})
        for (ll below : {1LL << 30, 800000000LL}) {
            const Both<COUNT> both(size, below);
            const auto &f = *both.together;
            CHECK_EQUAL(f.size(), both.alone[0].size());
            auto same = [&](const auto &calculate) {
                const auto found = calculate(f);
                for (size_t lane = 0; lane < COUNT; lane++) CHECK(found[lane] == calculate(both.alone[lane]));
            };
            same([](const auto &g) { return g.one(); });
            same([](const auto &g) { return g.imaginary_unit(); });
            for (ll n = 0; n < f.size(); n++) {
                if (n) same([n](const auto &g) { return g.inverse(n); });
                same([n](const auto &g) { return g.factorial(n); });
                same([n](const auto &g) { return g.inverse_factorial(n); });
            }
            for (ll value : {0LL, 1LL, -1LL, 5LL, (1LL << 29) - 1, 1LL << 29, 1 - (1LL << 29), -(1LL << 29), 1LL << 30,
                             (ll)both.primes[0], -(ll)both.primes[1], LLONG_MAX, LLONG_MIN})
                same([value](const auto &g) { return g.from(value); });
            for (string text : {"1073741824", "-1152921504606846976", "123456789012345678901234567890123456789",
                                "-999999999999999999999999999999999999999999999999999999999999"})
                same([value = Num(BigInt(text))](const auto &g) { return g.from(value); });
        }

    const Both<COUNT> both(100);
    const auto &f = *both.together;
    for (bool largest : {false, true})
        for (int time = 0; time < 50; time++) {
            const auto a = both.random(next, largest), b = both.random(next, largest);
            const auto sum = f.add(a, b), difference = f.sub(a, b), product = f.mul(a, b), negative = f.negative(a);
            const auto power = f.power(a, time), inverse = f.invert(a), quotient = f.divide(a, b);
            for (size_t lane = 0; lane < COUNT; lane++) {
                const Field &g = both.alone[lane];
                CHECK(sum[lane] == g.add(a[lane], b[lane]) && difference[lane] == g.sub(a[lane], b[lane]));
                CHECK(product[lane] == g.mul(a[lane], b[lane]) && negative[lane] == g.negative(a[lane]));
                CHECK(power[lane] == g.power(a[lane], time) && inverse[lane] == g.invert(a[lane]));
                CHECK(quotient[lane] == g.divide(a[lane], b[lane]));
            }
        }
    CHECK(f.negative(0) == 0 && f.invert(f.one()) == f.one());

    for (ll value : {0, 1, -1, 7, 99, -100, 100}) CHECK(f.small_value(f.from(value), 100) == value);
    for (ll value : {101, -101, 1 << 29}) CHECK(!f.small_value(f.from(value), 100));
    for (size_t lane = 0; lane < COUNT; lane++) {
        auto other = f.from(5), zero = f.from(5);
        other[lane] = f.from(6)[lane], zero[lane] = 0;
        CHECK(!f.small_value(other, 100) && !(other == f.from(5)) && !(zero == 0));
        bool different = false;
        try {
            f.invert(zero);
        }
        catch (const DifferentPrimes &) {
            different = true;
        }
        CHECK(different);
    }
    string error;
    try {
        f.invert(0);
    }
    catch (const EvalError &e) {
        error = e.what();
    }
    CHECK(!error.empty());
}

// Square roots exist only for primes where the number is a square. Then they are the same as for one prime.
template <size_t COUNT>
void test_square_roots() {
    for (ll value : {0, 1, 4, 2, 3, 12, -1, -5, 18, -72}) {
        Limits limits;
        vector<uint32_t> usable, others;
        for (ll below = 1 << 30; usable.size() < COUNT;) {
            below = Field::prime_for(100, below);
            const Field f((uint32_t)below, 100, limits);
            try {
                f.square_root(value);
                usable.push_back(f.p);
            }
            catch (const UnusablePrime &unusable) {
                CHECK(unusable.root != 0 && !f.has_root(unusable.root));
                others.push_back(f.p);
            }
        }
        typename SeveralField<COUNT>::Primes primes;
        copy(usable.begin(), usable.end(), primes.begin());
        const SeveralField<COUNT> f(primes, 100, limits);
        const auto root = f.square_root(value);
        CHECK(f.mul(root, root) == f.from(value));
        for (size_t lane = 0; lane < COUNT; lane++)
            CHECK(root[lane] == Field(primes[lane], 100, limits).square_root(value));
        if (others.empty()) continue;
        primes[COUNT - 1] = others[0];
        ll missing = 0;
        try {
            SeveralField<COUNT>(primes, 100, limits).square_root(value);
        }
        catch (const UnusablePrime &unusable) {
            missing = unusable.root;
        }
        CHECK(missing && !Field(others[0], 100, limits).has_root(missing));
    }
}

template <size_t COUNT>
void test_lists() {
    Random next;
    for (ll below : {1LL << 30, (1LL << 29) + 3000000LL}) {
        const Both<COUNT> both(2000, below);
        for (size_t count : {0, 1, 2, 3, 7, 8, 9, 16, 17, 40, 1000})
            for (bool largest : {false, true}) {
                const auto a = both.random_list(count, next, largest), b = both.random_list(count, next, largest);
                const auto factor = both.random_list(1, next, largest);
                both.compare([&]<class F>(const F &f, const Lists<F> &lists) {
                    SeriesOf<F> all;  // the results of all functions, one after the other
                    const auto &x = lists[0], &y = lists[1];
                    const auto by = lists[2][0];
                    auto keep = [&](const SeriesOf<F> &result) { all.insert(all.end(), result.begin(), result.end()); };
                    SeriesOf<F> to(count);
                    f.add(to.data(), x.data(), y.data(), count), keep(to);
                    f.subtract(to.data(), x.data(), y.data(), count), keep(to);
                    f.multiply(to.data(), x.data(), y.data(), count), keep(to);
                    f.scale(to.data(), x.data(), count, by), keep(to);
                    f.multiply_by_index(to.data(), x.data(), count, 5), keep(to);
                    to = x;  // into one of the two lists
                    f.subtract(to.data(), to.data(), y.data(), count), keep(to);
                    f.multiply(to.data(), y.data(), to.data(), count), keep(to);
                    f.multiply_by_index(to.data(), to.data(), count, 0), keep(to);
                    for (size_t step : {1, 2, 5}) {
                        SeriesOf<F> sums(count * step + 1, f.one());
                        f.add_multiple(sums.data(), x.data(), count, by, step), keep(sums);
                    }
                    all.push_back(f.reversed_products(x.data(), y.data(), count));
                    return all;
                }, {a, b, factor});
            }
        // where the first number is that isn't 0, also if it is 0 modulo all primes but one
        for (size_t count : {0, 1, 8, 30})
            for (size_t at = 0; at <= count; at++) {
                typename Both<COUNT>::Numbers list(count);
                if (at < count) list[at][at % COUNT] = 1;
                for (size_t from = 0; from <= count; from++)
                    CHECK_EQUAL((ll)SeveralField<COUNT>::next_not_zero(list.data(), from, count),
                                (ll)(from <= at ? at : count));
            }
    }
}

template <size_t COUNT>
void test_recurrences() {
    Random next;
    const Both<COUNT> both(300);
    for (const vector<size_t> &back : vector<vector<size_t>>{{}, {1}, {3}, {1, 2}, {1, 5, 40}, {2, 3, 5, 7, 11, 13, 17, 19, 23},
                                                             {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17}})
        for (bool slopes : {false, true})
            for (size_t factor_step : {0, 1, 2})
                for (bool largest : {false, true}) {
                    const auto start = both.random_list(300, next, largest), factors = both.random_list(600, next, largest);
                    const auto weights = both.random_list(back.size(), next, largest);
                    const auto slope = both.random_list(slopes ? back.size() : 0, next, largest);
                    for (size_t from : {0, 1, 50})
                        both.compare([&]<class F>(const F &f, const Lists<F> &lists) {
                            using Number = F::Number;
                            const RecurrenceTerms<Number> terms{back, {lists[1].begin(), lists[1].end()},
                                                                {lists[2].begin(), lists[2].end()}};
                            SeriesOf<F> r = lists[0];
                            f.continue_recurrence(r.data(), from, r.size(), terms);
                            f.continue_recurrence(r.data(), from, r.size(), terms, lists[3].data(), factor_step);
                            return r;
                        }, {start, weights, slope, factors});
                }
}

template <size_t COUNT>
void test_transforms() {
    Random next;
    for (ll below : {1LL << 30, 800000000LL, (1LL << 29) + 3000000LL}) {
        const Both<COUNT> both(2048, below);
        const auto &f = *both.together;
        for (size_t length = 1; length <= 4096; length *= 2)
            for (bool largest : {false, true}) {
                const auto a = both.random_list(length, next, largest), b = both.random_list(length, next, largest);
                auto round = a;
                f.transform(round), f.transform_back(round);
                CHECK(round == a);
                both.compare([&]<class F>(const F &g, const Lists<F> &lists) {  // the product modulo x^length - 1
                    SeriesOf<F> x = lists[0], y = lists[1];
                    g.transform(x), g.transform(y), g.pointwise_mul(x, y), g.transform_back(x);
                    return x;
                }, {a, b});
            }
    }
}

// All functions for series, around the lengths where another method starts, with many terms and with few
template <size_t COUNT>
void test_series() {
    Random next;
    for (ll size : {1, 2, 15, 89, 90, 91, 300, 301, 899, 901, 1801}) {
        const Both<COUNT> both(size);
        for (ll gap : {1, 6, 200}) {  // between terms that aren't 0
            const auto any = both.random_list((size_t)size, next);
            auto from_0 = any, from_1 = any;
            for (ll i = 0; i < size; i++)
                if (i % gap) from_0[(size_t)i] = from_1[(size_t)i] = 0;
            from_0[0] = 0, from_1[0] = both.together->one();
            auto from_x = from_1;
            from_x.insert(from_x.begin(), 0), from_x.pop_back();
            auto from_4 = from_1;
            from_4[0] = both.together->from(4);
            auto check = [&](const auto &calculate) { both.compare(calculate, {any, from_0, from_1, from_x, from_4}); };
            check([]<class F>(const F &f, const Lists<F> &s) { return add(f, s[0], s[1]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return subtract(f, s[0], s[1]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return scale(f, s[0], f.from(-3)); });
            check([]<class F>(const F &f, const Lists<F> &s) { return multiply(f, s[0], s[2]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return multiply(f, s[0], s[0]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return divide(f, s[0], s[2]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return divide(f, s[0], s[4]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return exp(f, s[1]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return log(f, s[2]); });
            for (auto [top, bottom] : vector<pair<ll, ll>>{{0, 1}, {2, 1}, {5, 1}, {-3, 1}, {1, 2}, {-1, 2}, {3, 2}})
                check([=]<class F>(const F &f, const Lists<F> &s) { return power(f, s[4], top, bottom); });
            check([]<class F>(const F &f, const Lists<F> &s) { return power(f, s[2], 2, 3); });
            check([]<class F>(const F &f, const Lists<F> &s) { return derivative(f, s[0]); });
            check([]<class F>(const F &f, const Lists<F> &s) { return ::integral(f, derivative(f, s[0])); });
            check([]<class F>(const F &f, const Lists<F> &s) { return euler_transform(f, s[1]); });
            if (size > 1 && size < 400) {
                check([]<class F>(const F &f, const Lists<F> &s) { return divide(f, s[1], s[3]); });
                check([]<class F>(const F &f, const Lists<F> &s) { return compose(f, s[0], s[1]); });
                check([]<class F>(const F &f, const Lists<F> &s) { return reverse(f, s[3]); });
            }
        }
    }
}

void test_memory() {
    Random next;
    vector<pair<SeveralSeries<4>, unsigned>> lists;  // each one is filled with its own number
    for (int time = 0; time < 3000; time++) {
        if (lists.size() == 20) {
            auto &[list, number] = lists[next() % 20];
            for (const auto &x : list) CHECK(x[0] == number && x[3] == number);
            swap(list, lists.back().first), swap(number, lists.back().second);
            lists.pop_back();
        }
        const unsigned number = next();
        const size_t count = next() % 50 == 0 ? 300000 : next() % 200;  // some are too long to be kept
        auto &list = lists.emplace_back(SeveralSeries<4>(count), number).first;
        CHECK((uintptr_t)list.data() % 16 == 0);
        for (auto &x : list) {
            CHECK(x == 0);
            x.lanes.fill(number);
        }
    }
}

// ---- whole numbers and fractions ----

struct Result {
    vector<BigInt> numbers;
    string error;
    ll work = 0;
    friend bool operator==(const Result &, const Result &) = default;
};

static constexpr ll MOST_DIGITS = 20000;

Result run(size_t count, ll size, const Remainders &remainders) {
    Result result;
    Limits limits(nullptr, 0, MOST_DIGITS);
    try {
        result.numbers = whole_numbers(count, size, remainders, limits);
    }
    catch (const EvalError &error) {
        result.error = error.what();
    }
    result.work = limits.work();
    return result;
}

// The same for one prime at a time, for four, for eight, and with whatever is best
template <class Function>
Result check_all_ways(size_t count, ll size, const Function &remainders) {
    const Remainders one{remainders};
    const Result expected = run(count, size, one);
    Remainders four = one, all = one;
    four.four = all.four = remainders;
    CHECK(run(count, size, four) == expected);
#ifdef HAS_EIGHT_LANES
    Remainders eight = one;
    eight.eight = all.eight = remainders;
    CHECK(run(count, size, eight) == expected);
    CHECK(run(count, size, all) == expected);
#endif
    return expected;
}

void test_whole_numbers() {
    Random next;
    Limits limits;
    for (ll size : {50, 2000})  // these start in different ways
        for (size_t count : {1, 16, 40})
            for (size_t digits : {1, 20, 60, 100, 150, 500, 3000}) {
                vector<BigInt> numbers;
                for (size_t i = 0; i < count; i++) {
                    string text = "1";
                    while (text.size() < 1 + digits * i / count) text += (char)('0' + next() % 10);
                    numbers.push_back(i % 3 ? BigInt(text) : -BigInt(text));
                }
                const Result result = check_all_ways(count, size, [&]<class F>(const F &f) {
                    SeriesOf<F> remainders;
                    for (const BigInt &number : numbers) remainders.push_back(f.from(Num(number)));
                    f.limits.tick((ll)count * 7);
                    return remainders;
                });
                CHECK(result.numbers == numbers && result.error.empty());
            }

    // It divides by one of the primes. That only matters if that prime is needed.
    vector<uint32_t> primes;
    for (ll below = 1 << 30; primes.size() < 30;) primes.push_back((uint32_t)(below = Field::prime_for(50, below)));
    int fine = 0;
    for (size_t which = 0; which < primes.size(); which++) {
        const Num divisor((ll)primes[which]), number = Num(BigInt(string(100, '7')));  // for about 15 primes
        const Result result = check_all_ways(1, 50, [&]<class F>(const F &f) {
            return SeriesOf<F>(1, f.mul(f.from(number), f.mul(f.from(divisor), f.invert(f.from(divisor)))));
        });
        CHECK(result.error.empty() == (which > 13 && result.numbers == vector{number.to_big()}));
        fine += result.error.empty();
    }
    CHECK(fine > 10 && fine < 20);

    // It needs roots that only some primes have, and finds out about one after the other.
    for (ll size : {50, 2000}) {
        const Result result = check_all_ways(1, size, []<class F>(const F &f) {
            auto product = f.one();
            for (ll root : {2, 3, 5, 7}) {
                f.limits.tick(1000);
                product = f.mul(product, f.power(f.square_root(root), 100));
            }
            return SeriesOf<F>(1, product);
        });
        CHECK(result.error.empty() && result.numbers[0] == big_pow(BigInt(210), 50, limits));
    }
    // No prime works.
    for (ll root : {0, 1})
        CHECK(!check_all_ways(1, 50, [root]<class F>(const F &) -> SeriesOf<F> { throw UnusablePrime{root}; }).error.empty());

    // All primes for this length, and more than all
    static constexpr ll LONG = 1 << 17;
    BigInt product = 1;
    vector<BigInt> products;  // of the first primes
    for (ll below = 1 << 30;;) {
        try {
            below = Field::prime_for(LONG, below);
        }
        catch (const EvalError &) {
            break;
        }
        products.push_back(product = product * BigInt(below));
    }
    CHECK(products.size() > 20);
    for (size_t spare : {0, 2, 3}) {
        const BigInt number = products[products.size() - 1 - spare] / BigInt(3);
        const Result result = check_all_ways(1, LONG, [&]<class F>(const F &f) {
            return SeriesOf<F>(1, f.from(Num(number)));
        });
        CHECK(result.error.empty() == (spare >= 3));
        if (spare >= 3) CHECK(result.numbers[0] == number);
    }
}

void test_fractions() {
    for (ll most : {1, 5, 40, 400}) {  // 1/1, -1/2, 2/3, ... with powers, so that they get long
        vector<pair<BigInt, BigInt>> wanted;
        Limits limits;
        for (ll n = 1; n <= 20; n++)
            wanted.push_back({big_pow(BigInt(n % 2 ? n : -n), most | 1, limits), big_pow(BigInt(n + 1), most, limits)});
        auto remainders = [&]<class F>(const F &f) {
            SeriesOf<F> result;
            for (const auto &[top, bottom] : wanted) result.push_back(f.divide(f.from(Num(top)), f.from(Num(bottom))));
            return result;
        };
        Remainders one{remainders}, all{remainders};
        all.four = remainders;
#ifdef HAS_EIGHT_LANES
        all.eight = remainders;
#endif
        Limits first, second;
        CHECK(fractions(wanted.size(), 50, one, first) == wanted && fractions(wanted.size(), 50, all, second) == wanted);
        CHECK_EQUAL(first.work(), second.work());
    }
}

// ---- formulas ----

// The terms a(0), ..., a(last) of a formula, and the counted work, which has to be the same on every computer
void compare_formula(const string &text, ll last, int factorials = 0) {
    static constexpr ll SPARE = 8, SPARE_TO_SOLVE = 24;  // as in generating_functions.cpp
    const SeriesMaker maker = read_series(text, 0);
    const Result expected = run((size_t)last + 1, last + 1 + SPARE + SPARE_TO_SOLVE, {[&](const Field &f) {
        Series all = maker(f, last + 1 + SPARE);
        all.resize((size_t)last + 1);
        for (ll n = 0; n <= last && factorials; n++) all[(size_t)n] = f.mul(all[(size_t)n], f.factorial(n));
        return all;
    }});
    Limits limits(nullptr, 0, MOST_DIGITS);
    const GeneratingFunction row{.id = 1, .offset = 0, .largest = 9999, .text = text, .factorials = factorials};
    Result found;
    try {
        for (const Num &term : terms_of(row, 0, last, limits)) found.numbers.push_back(term.to_big());
    }
    catch (const EvalError &error) {
        found.error = error.what();
    }
    if (found.numbers != expected.numbers || found.error != expected.error) CHECK_EQUAL("wrong terms", text + " " + to_string(last));
    if (limits.work() != expected.work) CHECK_EQUAL("other work", text + " " + to_string(last));
    CHECK_EQUAL(limits.work(), expected.work);
}

void test_formulas() {
    for (string text : {"1/(1-x-x^2)", "1/(1-3*x+5*x^3-x^7)^2", "(1+x)^20/(1-x)^3", "sqrt(1-4*x)", "1/sqrt(1-6*x+x^2)",
                        "(1-sqrt(1-4*x))/(2*x)", "(1-9*x)^(1/3)", "product(n=1,1/(1-x^n))", "product(n=1,(1+x^n)^3)",
                        "product(n=1,1-n*x^n)", "sum(n=0,x^(n^2))^4", "theta(x,x)^2", "sum(n=1,n*x^n/(1-x^n))",
                        "compose(1/(1-x-x^2),x+x^3)", "reverse(x-x^2-x^3)", "sum(n=0,3^(n^2)*x^n)",
                        "sum(k=0,sum(n=0,x^(k*n+n^2)*2^k))", "sqrt(2)*sqrt(3)*sqrt(6)/(1-x)", "sum(n=0,A000040(n+1)*x^n)",
                        "product(n=1,1/(1-x^n)^A000040(n))", "1/(1-x)/0", "sqrt(2)/(1-x)", "x^5/(1-x^200)",
                        "zero(1+x*A^2-A,1)", "zero(1+x*A^3-A,1)", "zero(1+x*A*compose(A,x^2)-A,1)"})
        for (ll last : {0, 1, 10, 100, 1200}) {
            if (text.starts_with("sum(n=0,3^") && last > 100) continue;
            if (text.starts_with("sqrt(2)/") && last > 0) continue;  // it only ends at the largest number of digits
            compare_formula(text, last);
        }
    for (string text : {"exp(x)", "exp(exp(x)-1)", "1/(2-exp(x))", "tan(x)+1/cos(x)", "-log(1-x)", "exp(-x)/(1-x)",
                        "sinh(x)*cosh(sqrt(2)*x)", "arcsin(x)", "arctan(x)", "lambertw(-x)", "zero(exp(x*A)-A,1)",
                        "zero(log(1+x*A)+1-A,1)", "zero(1+integral(A^2*cos(x))-A,1)", "zero(exp(integral(A))-A,1)"})
        for (ll last : {0, 1, 10, 60, 300}) compare_formula(text, last, 1);
}
}  // namespace

// usage: test_several_primes [part]. Without a part, it runs them all.
int main(int argc, char **argv) {
    if (!can_use_simd()) {
        printf("this computer has no AVX2, so it always uses one prime at a time\n");
        return 0;
    }
    vector<void (*)()> parts;
    parts.push_back([] {
        test_numbers<4>(), test_square_roots<4>(), test_lists<4>(), test_recurrences<4>(), test_transforms<4>();
        test_memory(), test_fractions();
    });
    parts.push_back(test_series<4>);
    parts.push_back(test_whole_numbers);
    parts.push_back(test_formulas);
#ifdef HAS_EIGHT_LANES
    parts.push_back([] {
        test_numbers<8>(), test_square_roots<8>(), test_lists<8>(), test_recurrences<8>(), test_transforms<8>();
    });
    parts.push_back(test_series<8>);
#endif
    for (int i = 0; i < (int)parts.size(); i++)
        if (argc < 2 || stoi(argv[1]) == i) parts[(size_t)i]();
    return test_result();
}
#else
int main() { return 0; }
#endif
