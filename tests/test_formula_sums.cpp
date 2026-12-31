// The sums, products and other ranges in formulas, which calculate many values at once, put fractions together in halves, or
// never calculate the terms at all. Each is compared with a slower method, or with an identity that is known.
//
// usage: test_formula_sums [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <random>

#include "native/fractions.hpp"
#include "native_checks.hpp"

using namespace exact_fractions;

static string value_of(const string &formula, const Num &n) {
    return formula_sequence(formula, 0).compute(n, no_limits).to_string();
}

static bool fails(const string &formula, const Num &n, Failure kind = Failure::Internal) {
    try {
        formula_sequence(formula, 0).compute(n, no_limits);
    }
    catch (const EvalError &error) {
        return error.kind == kind;
    }
    return false;
}

static void check_same(const string &formula, const string &other, const Num &n) {
    const string value = value_of(formula, n), expected = value_of(other, n);
    if (value != expected) cerr << formula << " at n = " << n.to_string() << "\n";
    CHECK(value == expected);
}

// ---- fractions ----

static bool same(const Fraction &a, const Fraction &b) { return a.top == b.top && a.bottom == b.bottom; }

static void test_fractions() {
    mt19937_64 random(1);
    const auto number = [&](int digits) {
        BigInt result = 1 + (ll)(random() % 1000);
        for (int i = 0; i < digits / 9; i++) result = result * 1000000000 + (ll)(random() % 1000000000);
        return Num(result);
    };
    for (int round = 0; round < 300; round++) {
        SumInHalves sum;
        ProductInHalves product;
        Fraction slow_sum{0}, slow_product{1};
        const int count = (int)(random() % 40), digits = round % 3 ? 5 : 60;
        for (int i = 0; i < count; i++) {
            const Num shared = number(digits);  // so that they have something in common
            Num top = number(digits) * (random() % 2 ? shared : 1), bottom = number(digits) * (random() % 2 ? shared : 1);
            if (random() % 2) top = -top;
            if (random() % 100 == 0) top = 0;
            const Fraction next = make_fraction(top, random() % 4 ? bottom : Num(1), no_limits);
            sum.add(next, no_limits);
            product.multiply(next, no_limits);
            slow_sum = in_lowest_terms(add(slow_sum, next, no_limits), no_limits);
            slow_product = in_lowest_terms(make_fraction(slow_product.top * next.top, slow_product.bottom * next.bottom, no_limits), no_limits);
        }
        CHECK(same(sum.total(no_limits), slow_sum));
        CHECK(same(product.total(no_limits), slow_product));
    }
    // whole numbers of up to 128 bits
    for (const ll sign : {1, -1}) {
        SumInHalves sum;
        for (int i = 0; i < 1000; i++) sum.add_whole((__int128)sign * LLONG_MAX * 1000 + i);
        CHECK_EQUAL(sum.total(no_limits).top.to_string(), (BigInt(LLONG_MAX) * 1000000 * sign + 499500).to_string());
    }
    // (2/1) (3/2) (4/3) ... never has many digits, but its numerators together have
    Limits short_ones(nullptr, 0, 100);
    ProductInHalves product;
    for (ll k = 1; k <= 1000; k++) product.multiply({k + 1, k}, short_ones);
    CHECK_EQUAL(product.total(short_ones).top.to_string(), "1001");
    ProductInHalves too_long;
    bool failed = false;
    try {
        for (ll k = 1; k <= 1000; k++) too_long.multiply({k}, short_ones);
        too_long.total(short_ones);
    }
    catch (const EvalError &error) {
        failed = error.kind == Failure::TooLarge;
    }
    CHECK(failed);
}

// ---- random formulas ----

// A formula in n and k, and how to calculate it from its definition, or nothing if it has no value
struct Random {
    string text;
    function<optional<Fraction>(ll n, ll k)> at;
};

static ll floor_of(const Fraction &x) {
    const Num below = x.top / x.bottom;
    return (x.top.sign() < 0 && !(x.top % x.bottom).is_zero() ? below - 1 : below).small();
}

static Random random_formula(mt19937_64 &random, int depth) {
    if (depth == 0) {
        const ll number = (ll)(random() % 9);
        switch (random() % 3) {
            case 0: return {"n", [](ll n, ll) { return Fraction{n}; }};
            case 1: return {std::to_string(number), [number](ll, ll) { return Fraction{number}; }};
            default: return {"k", [](ll, ll k) { return Fraction{k}; }};
        }
    }
    const Random a = random_formula(random, depth - 1), b = random_formula(random, depth - 1), c = random_formula(random, depth - 1);
    // a function of two fractions, or of two whole numbers
    using Fractions = function<optional<Fraction>(const Fraction &, const Fraction &)>;
    using Wholes = function<optional<Num>(const Num &, const Num &)>;
    const auto both = [&](const string &text, const Fractions &f) -> Random {
        return {text, [a, b, f](ll n, ll k) -> optional<Fraction> {
                    const auto x = a.at(n, k), y = b.at(n, k);
                    return x && y ? f(*x, *y) : nullopt;
                }};
    };
    const auto of_wholes = [&](const string &text, const Wholes &f) {
        return both(text, [f](const Fraction &x, const Fraction &y) -> optional<Fraction> {
            if (x.bottom != Num(1) || y.bottom != Num(1)) return nullopt;
            const optional<Num> value = f(x.top, y.top);
            return value ? optional(Fraction{*value}) : nullopt;
        });
    };
    const auto quotient = [](const Fraction &x, const Fraction &y) -> optional<Fraction> {
        if (y.top.is_zero()) return nullopt;
        return in_lowest_terms(make_fraction(x.top * y.bottom, x.bottom * y.top, no_limits), no_limits);
    };
    const auto less = [](const Fraction &x, const Fraction &y) { return x.top * y.bottom < y.top * x.bottom; };
    const string pair = "(" + a.text + "," + b.text + ")", divided = "((" + a.text + ")/(" + b.text + "))";
    switch (random() % 17) {
        case 0: return both("(" + a.text + "+" + b.text + ")", [](const Fraction &x, const Fraction &y) { return in_lowest_terms(add(x, y, no_limits), no_limits); });
        case 1: return both("(" + a.text + "-(" + b.text + "))", [](const Fraction &x, const Fraction &y) {
                    return in_lowest_terms(add(x, {-y.top, y.bottom}, no_limits), no_limits);
                });
        case 2:
        case 3: return both("(" + a.text + ")*(" + b.text + ")", [](const Fraction &x, const Fraction &y) {
                    return in_lowest_terms(make_fraction(x.top * y.top, x.bottom * y.bottom, no_limits), no_limits);
                });
        case 4: return both(divided, quotient);
        case 5:
        case 6: return both("floor" + divided, [quotient](const Fraction &x, const Fraction &y) -> optional<Fraction> {
                    const auto value = quotient(x, y);
                    return value ? optional(Fraction{floor_of(*value)}) : nullopt;
                });
        case 7: return both("ceiling" + divided, [quotient](const Fraction &x, const Fraction &y) -> optional<Fraction> {
                    const auto value = quotient({-x.top, x.bottom}, y);
                    return value ? optional(Fraction{-floor_of(*value)}) : nullopt;
                });
        case 8: return of_wholes("(" + a.text + ")%(" + b.text + ")", [](const Num &x, const Num &y) -> optional<Num> {
                    if (y.sign() <= 0) return nullopt;
                    const Num rest = x % y;
                    return rest.sign() < 0 ? rest + y : rest;
                });
        case 9: return of_wholes("gcd" + pair, [](const Num &x, const Num &y) { return Num(big_gcd(x.to_big(), y.to_big(), no_limits)); });
        case 10: return both("max" + pair, [less](const Fraction &x, const Fraction &y) { return less(x, y) ? y : x; });
        case 11: return both("min" + pair, [less](const Fraction &x, const Fraction &y) { return less(y, x) ? y : x; });
        case 12: return both("(" + a.text + "<" + b.text + ")", [less](const Fraction &x, const Fraction &y) { return Fraction{less(x, y) ? 1 : 0}; });
        case 13: return both("abs(" + a.text + "-(" + b.text + "))", [](const Fraction &x, const Fraction &y) {
                     const Fraction value = in_lowest_terms(add(x, {-y.top, y.bottom}, no_limits), no_limits);
                     return Fraction{value.top.abs(), value.bottom};
                 });
        case 14: return both("(" + a.text + ")^3+sign(" + b.text + ")", [](const Fraction &x, const Fraction &y) {
                     const Num bottom = x.bottom * x.bottom * x.bottom;
                     return Fraction{x.top * x.top * x.top + bottom * Num(y.top.sign()), bottom};
                 });
        case 15:
            return {"if(" + a.text + "," + b.text + "," + c.text + ")", [a, b, c](ll n, ll k) -> optional<Fraction> {
                        const auto condition = a.at(n, k);
                        return !condition ? nullopt : condition->top.is_zero() ? c.at(n, k) : b.at(n, k);
                    }};
        default: {
            const bool is_and = random() % 2;
            return {(is_and ? "and" : "or") + pair, [a, b, is_and](ll n, ll k) -> optional<Fraction> {
                        const auto x = a.at(n, k);
                        if (!x) return nullopt;
                        if (x->top.is_zero() == is_and) return Fraction{is_and ? 0 : 1};
                        const auto y = b.at(n, k);
                        return !y ? nullopt : optional(Fraction{y->top.is_zero() ? 0 : 1});
                    }};
        }
    }
}

// the values of a formula for k = first..last, with each kind of range. One error makes all of them fail.
static void check_random_ranges(const Random &formula, ll n, ll first, ll last) {
    vector<Fraction> values;
    bool all_whole = true;
    for (ll k = first; k <= last; k++) {
        const auto value = formula.at(n, k);
        if (!value) {
            CHECK(fails("sum(k=" + std::to_string(first) + "," + std::to_string(last) + "," + formula.text + ")", n));
            return;
        }
        all_whole &= value->bottom == Num(1);
        values.push_back(*value);
    }
    Fraction sum{0}, product{1}, largest = values[0], smallest = values[0];
    Num common = 0;
    for (const Fraction &x : values) {
        sum = in_lowest_terms(add(sum, x, no_limits), no_limits);
        product = in_lowest_terms(make_fraction(product.top * x.top, product.bottom * x.bottom, no_limits), no_limits);
        if (largest.top * x.bottom < x.top * largest.bottom) largest = x;
        if (x.top * smallest.bottom < smallest.top * x.bottom) smallest = x;
        common = Num(big_gcd(common.to_big(), x.top.to_big(), no_limits));
    }
    const string rest = "(k=" + std::to_string(first) + "," + std::to_string(last) + "," + formula.text + ")";
    const auto check = [&](const string &range, const Fraction &expected) {
        const string top = value_of("numerator(" + range + ")", n), bottom = value_of("denominator(" + range + ")", n);
        if (top != expected.top.to_string() || bottom != expected.bottom.to_string()) cerr << range << " at n = " << n << "\n";
        CHECK(top == expected.top.to_string() && bottom == expected.bottom.to_string());
    };
    check("sum" + rest, sum);
    check("product" + rest, product);
    check("maxof" + rest, largest);
    check("minof" + rest, smallest);
    if (all_whole) check("gcdof" + rest, {common});
}

static void test_random_formulas(unsigned seed) {
    mt19937_64 random(seed);
    for (int round = 0; round < 250; round++) {
        const Random formula = random_formula(random, 1 + round % 3);
        const ll n = random() % 4 ? (ll)(random() % 30) : 1000000000 + (ll)(random() % 1000000000);
        const ll first = (ll)(random() % 5);
        check_random_ranges(formula, n, first, first + (ll)(random() % 60));
    }
}

static void test_random_formulas_1() { test_random_formulas(1); }
static void test_random_formulas_2() { test_random_formulas(2); }
static void test_random_formulas_3() { test_random_formulas(3); }
static void test_random_formulas_4() { test_random_formulas(4); }

// ---- numbers around 2^63, and nodes that aren't calculated in blocks ----

static void test_blocks() {
    // the same with x*10^30/10^30, which never fits in 64 bits
    for (const string x : {"k^21-k^20", "(-1)^k*floor(n/k)", "(n-150)^k%1000003", "floor(sqrt(n*k))+issquare(k)", "xor(k,n)+bitor(k,n)-bitand(k,7)",
                           "A000005(k)*A000010(n+k)", "A000040(k)", "A000005(1000000*k)", "digitsum(k^2,3)", "isprime(6*k+1)", "sumdiv(j,k,j^2)",
                           "sum(j=1,k,floor(k/j))", "sum(j=k,n,gcd(j,k))", "product(j=1,3,k+j)", "maxof(j=1,k,n%j)", "sumprimes(k,p*e)",
                           "(9223372036854775807-150+k)", "(k-1-9223372036854775807)", "9223372036854775806+k%3", "(-2)^(k%64)", "2^(k%64)",
                           "floor((-k*n)/7)-ceiling((-k)/n)", "powmod(k,n,1000)", "k*2^40*2^18", "floor(n^5/k^5)*A008683(k)",
                           "floor((k+1/2)*n/3)", "floor((n/k)^3)", "ceiling((-n/(k+1))^(k%3))", "round(k/3)", "binomial(n,2)*k", "F(k%50)", "if(k%2=0,k/2,(3*k+1)/2)", "F(k)", "abs(k-100)!"})
        for (const string range : {"sum", "minof", "maxof", "product"}) {
            check_same(range + "(k=1,n," + x + ")", range + "(k=1,n,(" + x + ")*10^30/10^30)", 200);
            check_same(range + "(k=1,n," + x + ")", range + "(k=1,n,(" + x + ")*10^30/10^30)", 17);
        }
    CHECK_EQUAL(value_of("sum(k=1,n,9223372036854775807)", 1000), "9223372036854775807000");
    CHECK_EQUAL(value_of("sum(k=1,n,-9223372036854775807-1)", 1000), "-9223372036854775808000");
    CHECK_EQUAL(value_of("sum(k=10^18,10^18+n,k)", 999), "1000000000000000499500");
    CHECK_EQUAL(value_of("sum(k=10^30,10^30+n,k)", 999), "1000000000000000000000000000499500");
    CHECK_EQUAL(value_of("sum(k=9223372036854775807-n,9223372036854775807,1)", 99), "100");
    CHECK_EQUAL(value_of("sum(k=5,4,1/0)+product(k=n+1,n,1/0)", 99), "1");
    // an error in only one of the terms
    CHECK(fails("sum(k=0,n,1/(k-77))", 100));
    CHECK(fails("product(k=0,n,floor(3/(k-77)))", 100));
    CHECK(fails("sum(k=0,n,if(k=77,1/0,1))", 100));
    CHECK_EQUAL(value_of("sum(k=0,n,if(k=177,1/0,1))", 100), "101");
    CHECK_EQUAL(value_of("sum(k=0,n,if(or(k=77,1/(k-77)=0),1,0))", 100), "1");
    CHECK(fails("sum(k=0,n,floor((n/(k-77))^0))", 100));
    // more than one index, and a recurrence
    CHECK_EQUAL(value_of("sum(k=1,n,sum(j=1,n,if(gcd(j,k)=1,1,0)))", 100), "6087");
    const NativeSequence list = formula_sequence("sum(k=0,n-1,a(k)*a(n-1-k))", 0, {1});  // the Catalan numbers
    list.list(300, no_limits);
    CHECK_EQUAL(list.compute(300, no_limits).to_string(), term(108, 300).to_string());
}

// ---- sums without their terms ----

static void test_ratios() {
    // x+1 isn't a product, so those sums calculate all terms
    for (const string x : {"binomial(n,k)", "binomial(n,k)^2*(-1)^k", "(2*k+1)*binomial(2*n+3*k+1,n-k)/(2*n+3*k+1)", "3^k*(-2)^(n-k)", "k!", "(n-k)!/k!",
                           "1/k!", "(2*k)!/(k!*(k+1)!)", "binomial(n-k,k)*A000005(k+1)", "binomial(k,n-2*k)", "binomial(n+k-1,k)*binomial(n+2*k,n-3*k)/4^n",
                           "(1/3)^k*k^3", "(k+1)^3/(k+2)^2*(2/3)^(n-k)", "-binomial(5*k,2*k)*n/3^(2*k+1)", "A000108(k)*binomial(n,k)", "A000984(n-k)*2^k",
                           "A000108(k)*A000984(n-k)/(k+1)", "2^k*floor(n/(k+1))", "A000040(k+1)*10^k", "A008683(k+1)*n^k", "(3*k+2)!/(3^k*k!)",
                           "binomial(3*n-3*k,n-3*k)", "binomial(n,2*k+10)*7^(-k)", "binomial(n,k)*binomial(20,k)", "((-1)^k*k!)^3", "(k!/(k+1)!)^2*2^(k*3)",
                           "(n/2)^k*binomial(n,k)", "binomial(k+5,k)*2^(n-n)", "binomial(k,3)*2^k", "(n+k)!/(n!*k!)*(k%3)", "n!*2^n*binomial(n,k)",
                           "(2*n-2*k)!/((n-k)!^2*(k+1))", "(-1)^(k*k)*2^k",
                           "2^k*binomial(20,k)^(n%3)", "2^k*(k-20)^(n%3)", "3^k*binomial(20,k)^2/(k+1)^(n%2)"})
        for (const ll n : {39, 45, 100, 333})
            for (const string first : {"0", "7"})
                check_same("numerator(sum(k=" + first + ",n," + x + "))", "numerator(sum(k=" + first + ",n," + x + "+1)-(n+1-" + first + "))", n);
    // long ones, by identities
    CHECK(value_of("sum(k=0,n,binomial(n,k)^2)", 5000) == term(984, 5000).to_string());
    CHECK(value_of("sum(k=0,n,A000108(k)*A000108(n-k))", 3000) == term(108, 3001).to_string());
    check_same("sum(k=1,n,k*k!)", "(n+1)!-1", 5000);
    check_same("sum(k=0,n,(-1)^k*binomial(3*n,k))", "(-1)^n*binomial(3*n-1,n)", 5000);
    check_same("sum(k=0,3*n,binomial(n,k)*binomial(2*n,n-k))", "binomial(3*n,n)", 3000);
    check_same("sum(k=0,n,k*2^k)", "(n-1)*2^(n+1)+2", 20000);
    check_same("sum(k=0,n,binomial(n+k,k)/2^k)", "2^n", 3000);
    check_same("sum(k=0,floor(n/2),binomial(n-k,k))", "F(n+1)", 10000);
    // the terms and the numbers on the way are longer than the result
    Limits short_ones(nullptr, 0, 400);
    CHECK_EQUAL(formula_sequence("sum(k=0,n,(-1)^k*binomial(n,k)*binomial(n+k,k)*(-1)^n)", 0).compute(500, short_ones).to_string(), "1");
}

static void test_errors_in_ratios() {
    CHECK(fails("sum(k=0,n,binomial(n,k)/(k-77))", 100));
    CHECK(fails("sum(k=0,n,binomial(50,k)/(k-77))", 100));  // also where the coefficient is 0
    CHECK(fails("sum(k=0,n,binomial(50,k)*(90-k)!)", 100, Failure::TooLarge));
    CHECK(fails("sum(k=0,n,0^(5-k)*binomial(n,k))", 100));
    CHECK(fails("sum(k=0,n,binomial(n,k)/binomial(50,k))", 100));
    CHECK(fails("sum(k=0,n,2^(k/2))", 100));
    CHECK(fails("sum(k=0,n,binomial(-n,k+1)*(n-n)/(n-n))", 100));
    CHECK_EQUAL(value_of("sum(k=0,n,binomial(-n,k+1)*2^k)", 100), "0");
    CHECK_EQUAL(value_of("sum(k=0,n,0^k*binomial(n,k))", 100), "1");
    CHECK_EQUAL(value_of("sum(k=0,n,0*binomial(n,k))", 100), "0");
    CHECK_EQUAL(value_of("sum(k=0,n,binomial(n,k)*A000040(k+1)*0)", 100), "0");
}

// A list of terms goes on from the last ones, also after an error
static void test_lists() {
    for (const string formula : {"sum(k=0,n,k^3*2^k)", "(n+1)!*sum(k=0,n,1/(k+1))", "product(k=0,n,2*k+1)", "2^n*product(k=1,n,(2*k-1)/k)",
                                 "sum(k=0,n,binomial(n,k)*A000005(k+1))", "sum(k=0,150,k*n^k)", "maxof(k=0,n,(k*k)%101)", "lcmof(k=1,n+1,k)",
                                 "sum(k=1,n,sum(j=1,k,floor(k/j)))", "sum(k=0,n,k!)"}) {
        const NativeSequence sequence = formula_sequence(formula, 0);
        const ComputeOne several = compute_several(sequence);
        for (const ll n : {0, 1, 2, 3, 4, 40, 41, 45, 200, 201, 300, 100, 101, 350}) {
            const string value = several(n, no_limits).to_string(), expected = sequence.compute(n, no_limits).to_string();
            if (value != expected) cerr << formula << " at n = " << n << "\n";
            CHECK(value == expected);
        }
    }
    const NativeSequence sequence = formula_sequence("sum(k=1,n,6/(k-5)/(k-6)*(k-5)*(k-6))", 0);
    const ComputeOne several = compute_several(sequence);
    for (const ll n : {3, 4, 5, 6, 60, 4, 3}) {
        bool failed = false;
        try {
            CHECK_EQUAL(several(n, no_limits).to_string(), std::to_string(6 * n));
        }
        catch (const EvalError &) {
            failed = true;
        }
        CHECK_EQUAL(failed, n >= 5);
    }
    Limits few_digits(nullptr, 0, 30);
    const NativeSequence factorials = formula_sequence("product(k=1,n,k)", 0);
    const ComputeOne short_factorials = compute_several(factorials);
    for (const ll n : {5, 26, 28, 29, 27, 28}) {
        bool failed = false;
        try {
            CHECK_EQUAL(short_factorials(n, few_digits).to_string(), term(142, n).to_string());
        }
        catch (const EvalError &) {
            failed = true;
        }
        CHECK_EQUAL(failed, n > 28);
    }
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_fractions, test_random_formulas_1, test_random_formulas_2, test_random_formulas_3,
                                   test_random_formulas_4, test_blocks, test_ratios, test_errors_in_ratios, test_lists};
    return run_part(tests, argc, argv);
}
