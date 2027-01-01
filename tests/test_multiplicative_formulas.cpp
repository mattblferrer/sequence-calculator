// The language for a(p^e) of src/native/multiplicative_formulas.cpp. Formulas of sequences that the OEIS defines are
// compared with a direct calculation: trial division, sums over divisors, and counting solutions.

#include <functional>
#include <numeric>
#include <set>

#include "check.hpp"
#include "native/native.hpp"

static NativeSequence row(const string &formula, const string &coefficients = "", const string &first = "", ll offset = 1) {
    return read_multiplicative({offset, "", coefficients, first, formula});
}

static string value(const NativeSequence &sequence, ll n) {
    Limits limits(nullptr, 0, 1000000);
    try {
        return compute_native(sequence, Num(n), limits).to_string();
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
}
static string value(const string &formula, ll n) { return value(row(formula), n); }

static string error_of(const string &formula) {
    try {
        row(formula);
        return "";
    }
    catch (const exception &error) {
        return error.what();
    }
}

// The list of all terms, if there is one, and terms that remember what they share, against each term alone
static void check_shared(const NativeSequence &sequence, ll last) {
    Limits limits;
    const ComputeOne several = sequence.remembering();
    const vector<Num> listed = sequence.list ? sequence.list(last, limits) : vector<Num>{};
    if (sequence.list) CHECK_EQUAL((ll)listed.size(), last - sequence.offset + 1);
    for (ll n = sequence.offset; n <= last; n++) {
        const string alone = value(sequence, n);
        CHECK_EQUAL(several(n, limits).to_string(), alone);
        if (sequence.list) CHECK_EQUAL(listed.at((size_t)(n - sequence.offset)).to_string(), alone);
    }
}

static void compare(const string &formula, const function<ll(ll)> &expected, ll count = 300) {
    const NativeSequence sequence = row(formula);
    for (ll n = 1; n <= count; n++) {
        string at = formula + " at " + std::to_string(n) + ": ";  // to say which one failed
        CHECK_EQUAL(at + value(sequence, n), at + std::to_string(expected(n)));
    }
    check_shared(sequence, count);
}

static ll sum_over_divisors(ll n, const function<ll(ll)> &f) {
    ll sum = 0;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0) sum += f(d);
    return sum;
}
static ll phi(ll n) {
    ll count = 0;
    for (ll k = 1; k <= n; k++) count += std::gcd(k, n) == 1;
    return count;
}
// How many x and y mod n have f(x, y) = 0 mod n
static ll solutions(ll n, const function<ll(ll, ll)> &f) {
    ll count = 0;
    for (ll x = 0; x < n; x++)
        for (ll y = 0; y < n; y++) count += f(x, y) % n == 0;
    return count;
}

static void test_arithmetic() {
    CHECK_EQUAL(value("p^e", 360), "360");
    CHECK_EQUAL(value("2+3*4-1", 7), "13");
    CHECK_EQUAL(value("-2^2", 7), "-4");
    CHECK_EQUAL(value("2^3^2", 7), "512");
    CHECK_EQUAL(value("(p^(e+1)-1)/(p-1)", 1000000007), "1000000008");
    CHECK_EQUAL(value("1/2+1/3+1/6", 7), "1");  // fractions, if the result is a whole number
    CHECK(value("1/2", 7) != "0");
    CHECK_EQUAL(value("(-7)%3", 7), "2");
    CHECK_EQUAL(value("floor(7/2)*10+ceiling(7/2)", 7), "34");
    CHECK_EQUAL(value("floor(-7/2)", 7), "-4");
    CHECK_EQUAL(value("abs(-5)+min(3,4)+max(3,4)", 7), "12");
    CHECK_EQUAL(value("gcd(12,18)*100+lcm(4,6)", 7), "612");
    CHECK_EQUAL(value("binomial(6,2)", 7), "15");
    CHECK_EQUAL(value("numerator(6/8)*10+denominator(6/8)", 7), "34");
    CHECK_EQUAL(value("bitand(12,10)*10000+bitor(12,10)*100+bitxor(12,10)", 7), "81406");
    CHECK_EQUAL(value("valuation(48,2)", 7), "4");
    CHECK_EQUAL(value("log(80,3)*10+log(81,3)", 7), "34");
    CHECK_EQUAL(value("root(26,3)*10+root(27,3)", 7), "23");
    CHECK_EQUAL(value("zeckendorf(11)", 7), "20");  // 8 + 3
    CHECK_EQUAL(value("p^e", 1), "1");  // an empty product
}

static void test_cases() {
    const string formula = "2^(e-1) if p=2; 0 if p%4=3 and e%2=1; (e+1 if e<3; 7) if p in {5,13}; 1";
    CHECK_EQUAL(value(formula, 8), "4");
    CHECK_EQUAL(value(formula, 3), "0");
    CHECK_EQUAL(value(formula, 9), "1");
    CHECK_EQUAL(value(formula, 25), "3");
    CHECK_EQUAL(value(formula, 125), "7");
    CHECK_EQUAL(value(formula, 17), "1");
    CHECK_EQUAL(value("5 if not (p=2 or p>=7); 6", 3), "5");
    CHECK_EQUAL(value("5 if not (p=2 or p>=7); 6", 7), "6");
    CHECK_EQUAL(value("(e=1)", 7), "1");
    CHECK_EQUAL(value("(e!=1)", 7), "0");
    CHECK(value("1 if p=2", 3).find("no case") != string::npos);
}

static void test_functions_of_primes() {
    CHECK_EQUAL(value("nextprime(p)", 7), "11");
    CHECK_EQUAL(value("prevprime(p)", 7), "5");
    CHECK_EQUAL(value("prevprime(p)", 2), "1");
    CHECK_EQUAL(value("nextprime(p,1,4)", 17), "29");
    CHECK_EQUAL(value("prevprime(p,3,4)", 17), "11");
    CHECK_EQUAL(value("prevprime(p,1,4)", 5), "1");
    CHECK_EQUAL(value("primepi(p)", 97), "25");
    for (ll p = 3; p < 200; p++) {
        if (!is_prime(p)) continue;
        ll count = 0;
        for (ll q = 2; q <= p; q++) count += is_prime(q) && q % 4 == p % 4;
        CHECK_EQUAL(value("primepi(p,p%4,4)", p), std::to_string(count));
        CHECK_EQUAL(value("prime(primepi(p,p%4,4),p%4,4)", p), std::to_string(p));
    }
    CHECK(value("prime(5,2,4)", 7).find("not enough") != string::npos);
    CHECK_EQUAL(value("primepi(p,1,4)", 1000000007), "too large");
    CHECK_EQUAL(value("kronecker(2,p)+10", 7), "11");
    CHECK_EQUAL(value("kronecker(-4,p)+10", 7), "9");
    CHECK_EQUAL(value("kronecker(5,p)+10", 5), "10");
}

static void test_loops() {
    compare("sum(k,0,e,p^k)", [](ll n) { return sum_over_divisors(n, [](ll d) { return d; }); });
    CHECK_EQUAL(value("sum(k,1,0,k)", 7), "0");
    CHECK_EQUAL(value("product(k,1,0,k)", 7), "1");
    CHECK_EQUAL(value("sum(i,1,3,product(j,1,i,j))", 7), "9");
    CHECK_EQUAL(value("first(k,10,k%7=0)", 7), "14");
    CHECK_EQUAL(value("last(k,10,k%7=0)", 7), "7");
    CHECK(value("last(k,10,k=11)", 7).find("isn't there") != string::npos);
}

// Dirichlet series: the coefficients for x = p^(-s)
static void test_series() {
    compare("coeff(1/((1-x)*(1-p*x)))", [](ll n) { return sum_over_divisors(n, [](ll d) { return d; }); });
    compare("coeff((1-x)/(1-p*x))", phi);
    compare("coeff((1+x)^2)", [](ll n) {  // 2^omega if n has no cube, and 1 for a square
        ll product = 1;
        for (ll p = 2; n > 1; p++) {
            int e = 0;
            for (; n % p == 0; n /= p) e++;
            product *= e == 0 ? 1 : e == 1 ? 2 : e == 2 ? 1 : 0;
        }
        return product;
    });
    CHECK_EQUAL(value("coeff(1/product(k,1,e,1-x^k))", 1LL << 40), "37338");  // the partitions of 40
    CHECK_EQUAL(value("coeff(1/product(k,1,e,1-x^k))", 7 * 32), "7");
    // The square root of zeta: its convolution with itself is 1
    for (int e = 0; e < 10; e++) {
        string sum = "sum(k,0,e,numerator(coeff((1-x)^(-1/2)))*0+1)";
        CHECK_EQUAL(value(sum, 1LL << e), std::to_string(e ? e + 1 : 1));
        CHECK_EQUAL(value("numerator(coeff((1-x)^(-1/2)))*2^(2*e)/denominator(coeff((1-x)^(-1/2)))", 1LL << e),
                    value("binomial(2*e,e)", 1LL << e));
    }
    CHECK(value("coeff((2-x)^(1/2))", 8) != "0");
    CHECK(value("coeff((2-x)^(1/2))", 8).find_first_of("0123456789") != 0);
}

static void test_other_terms() {
    CHECK_EQUAL(value("A000005(p^e)", 72), "12");
    CHECK_EQUAL(value("A000120(e)", 128), "3");
    CHECK_EQUAL(value("a(primepi(p))+1", 11), "5");  // 11, 5, 3, 2 and 1 are each the prime with the next number
    CHECK_EQUAL(value("a(primepi(p))+1", 31), "6");
    CHECK_EQUAL(value("(p if p<=3; a(p-1)*a(1))^e", 49), "36");
    CHECK(value("a(p)", 7).find("itself") != string::npos);
    CHECK_EQUAL(value("at(p+1,p^e)", 11), "12");
    compare("at(A000203(p^e),(p-1)*p^(e-1))",  // phi(sigma(p^e)) for prime powers, multiplied
            [](ll n) {
                ll product = 1;
                for (ll p = 2; n > 1; p++) {
                    ll sum = 1, power = 1;
                    for (; n % p == 0; n /= p) sum += power *= p;
                    product *= phi(sum);
                }
                return product;
            });
    CHECK_EQUAL(value("at(p,(1 if p=2; at(p-1,2^e)))", 7), "4");  // 6 = 2 * 3
}

static void test_curves_and_forms() {
    for (ll p = 2; p < 100; p++) {
        if (!is_prime(p)) continue;
        // y^2 + y = x^3 - x^2, and one with every coefficient
        CHECK_EQUAL(value("p-curve(0,-1,1,0,0)", p),
                    std::to_string(solutions(p, [](ll x, ll y) { return y * y + y - x * x * x + x * x; })));
        CHECK_EQUAL(value("p-curve(1,2,3,-4,5)", p), std::to_string(solutions(p, [](ll x, ll y) {
                        return y * y + x * y + 3 * y - x * x * x - 2 * x * x + 4 * x - 5;
                    })));
        for (auto [m, d] : vector<pair<ll, ll>>{{1, 1}, {1, 2}, {1, 7}, {4, 3}, {4, 11}, {4, 23}, {4, 27}}) {
            set<string> all;  // several if d is 1 or 3
            for (ll y = 0; y * y * d <= m * p; y++)
                for (ll x = 0; x * x + d * y * y <= m * p; x++)
                    if (x * x + d * y * y == m * p) all.insert(std::to_string(x));
            if (all.empty()) all = {"0"};
            CHECK(d == 1 || d == 3 || all.size() == 1);
            CHECK(all.count(value("cornacchia(" + std::to_string(m) + "," + std::to_string(d) + ")", p)));
        }
    }
    CHECK_EQUAL(value("curve(0,0,0,1,1)", 1000000007), "too large");
    CHECK(value("cornacchia(2,1)", 7).find("needs") != string::npos);
}

static void test_rows() {
    const NativeSequence odd_part = row("p^e if p>2; 1", "2 -1");  // f(2n-1)
    CHECK_EQUAL(value(odd_part, 8), "15");
    const NativeSequence shifted = row("p^e", "1 1", "", 0);
    CHECK_EQUAL(value(shifted, 0), "1");
    CHECK_EQUAL(value(shifted, 9), "10");
    const NativeSequence with_zero = row("p^e", "", "42", 0);
    CHECK_EQUAL(value(with_zero, 0), "42");
    CHECK_EQUAL(value(with_zero, 6), "6");
    CHECK_EQUAL(value(row("primepi(p)"), 5), "3");
    CHECK(row("primepi(p)").largest < row("p").largest);
    CHECK(row("primepi(e)").largest == row("p").largest);
}

static void test_lists() {
    // large values, 0 and negative ones, and a condition that holds for only a few primes
    for (string formula : {"p^(9*e)", "0 if e=2; -p", "e if p<20; 1-p", "(-1)^e*(p+1)/2 if p>2; 3"}) {
        const NativeSequence sequence = row(formula);
        CHECK((bool)sequence.list);
        check_shared(sequence, 5000);
        for (ll last : {1, 2, 3, 4}) check_shared(sequence, last);
    }
    // f(2n-1), where there is no value for p = 2, f(n+1), and first terms, also if the list ends within them
    const NativeSequence odd = row("p^e if p>2", "2 -1"), after = row("p^e+1", "1 1", "", 0), with_first = row("p+e", "1 0", "7 5", -1);
    for (const NativeSequence &sequence : {odd, after, with_first}) {
        CHECK((bool)sequence.list);
        for (ll last : {sequence.offset, sequence.offset + 1, sequence.offset + 2, 2000LL}) check_shared(sequence, last);
    }
    CHECK(!row("p^e", "3 1").list);  // it would ask for the values at primes that no term needs
    check_shared(row("p^e if p%3!=0", "3 1"), 1000);
    // where the values at primes take long, a list would calculate many that nobody asked for
    for (string slow : {"curve(0,0,0,-1,0)", "A000594(p^e)", "primepi(p,1,4)+1", "p^(p*e)"}) CHECK(!row(slow).list);
    check_shared(row("coeff(1/(1-curve(0,0,0,-1,0)*x+p*x^2)) if p>2; 0"), 500);
    CHECK_EQUAL(value(row("p^e"), 9223372036854775807), "9223372036854775807");
    Limits limits;
    CHECK_EQUAL(row("p^e").remembering()(9223372036854775807, limits).to_string(), "9223372036854775807");
}

// What a calculation remembers must not depend on the order of the terms
static void test_memory() {
    const string swap = "(prime(primepi(p,1,4),3,4) if p%4=1; prime(primepi(p,3,4),1,4) if p>2; 2)";
    vector<string> formulas = {swap + "^e", "primepi(p,2,5)*100+primepi(p,1,3)+p", "A000041(p%50)+A000040(primepi(p))",
                               "A000040(p)*A000720(p)", "sum(k,0,e,A000045(k+p%7))", "at(p+1,A000010(p^e))+1"};
    for (const string &formula : formulas) {
        const NativeSequence sequence = row(formula);
        check_shared(sequence, 3000);
        const ComputeOne several = sequence.remembering();
        Limits limits;
        for (ll n : {99991, 2, 50021, 99989, 13, 5, 3, 100003, 7})
            CHECK_EQUAL(several(n, limits).to_string(), value(sequence, n));
    }
    // more residue classes than it remembers
    const NativeSequence many = row("sum(k,1,60,primepi(p,1,k))+1");
    check_shared(many, 150);
    // one after the other, each prime of one class has the next place in it
    const NativeSequence place = row("primepi(p,1,4)");
    const ComputeOne places = place.remembering();
    Limits limits;
    ll count = 0;
    for (ll p = 2; p < 20000; p = next_prime(p))
        if (p % 4 == 1) CHECK_EQUAL(places(p, limits).to_string(), std::to_string(++count));
    // the 635,436 primes 4k + 3 up to 2*10^7, and one more
    CHECK_EQUAL(value("primepi(20000000,3,4)", 2), "635436");
    CHECK_EQUAL(value("prime(635436,3,4)", 2), "19999999");
    CHECK_EQUAL(value("prime(635437,3,4)", 2), "too large");
    CHECK_EQUAL(value("primepi(20000001,3,4)", 2), "too large");
    CHECK(value("A000040(e-1)", 2).find("before the first one of A000040") != string::npos);
}

static void test_errors() {
    CHECK_EQUAL(error_of("p^e"), "");
    for (string wrong : {"", "p^", "(p", "p)", "q", "n", "p if", "1 if p=2;", "p^e+x", "coeff(1/(1-x)", "sum(p,1,2,p)",
                         "sum(k,1,2,k)+k", "sum(k,1,2,sum(k,1,2,k))", "gcd(1)", "unknown(p)", "p e", "p in {1", "1.5"})
        CHECK(!error_of(wrong).empty());
    CHECK(error_of("A399999(p)").find("A399999") != string::npos);
    for (auto [coefficients, first, offset] : vector<tuple<string, string, ll>>{{"", "", 0}, {"0 1", "", 1}, {"1", "", 1}, {"2 -1", "", 0}}) {
        bool failed = false;
        try {
            row("p^e", coefficients, first, offset);
        }
        catch (const exception &) {
            failed = true;
        }
        CHECK(failed);
    }
}

int main() {
    test_arithmetic();
    test_cases();
    test_functions_of_primes();
    test_loops();
    test_series();
    test_other_terms();
    test_curves_and_forms();
    test_rows();
    test_lists();
    test_memory();
    test_errors();
    return test_result();
}
