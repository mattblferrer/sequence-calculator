// Tests of the family TF: the transforms of transforms.cpp, compared with direct calculations.
// usage: test_transforms [part] [parts]

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

template <class Error>
static bool throws(const function<void()> &calculate) {
    try {
        calculate();
    }
    catch (const Error &) {
        return true;
    }
    return false;
}

// ---- the transforms ----

static NativeSequence read(const string &text, ll offset = 0) { return transform_sequence(text, offset, {}, find_native); }

// The first terms, from the list of all if there is one, and each alone
static vector<Num> first_terms(const string &text, size_t count, ll offset = 0) {
    const NativeSequence sequence = read(text, offset);
    vector<Num> terms;
    for (size_t i = 0; i < count; i++) terms.push_back(sequence.compute(offset + (ll)i, no_limits));
    if (sequence.list) CHECK(sequence.list(offset + (ll)count - 1, no_limits) == terms);
    if (sequence.remembering) {
        const ComputeOne several = sequence.remembering();
        for (size_t i = 0; i < count; i++) CHECK_EQUAL(several(offset + (ll)i, no_limits).to_string(), terms[i].to_string());
    }
    return terms;
}

static void check_transform(const string &text, const vector<Num> &expected) {
    const vector<Num> terms = first_terms(text, expected.size());
    for (size_t i = 0; i < expected.size(); i++) {
        if (terms[i] != expected[i]) cerr << text << ", term " << i << "\n";
        CHECK_EQUAL(terms[i].to_string(), expected[i].to_string());
    }
}

static constexpr int COUNT = 40;

// Terms with both signs, some of them longer than 64 bits: (-3)^n + n^2 for n = 0, 1, 2, ...
static const string MIXED = "terms(0,(-3)^n+n^2)";
static vector<Num> mixed(int count) {
    vector<Num> terms;
    Num power = 1;
    for (int n = 0; n < count; n++, power = power * -3) terms.push_back(power + n * n);
    return terms;
}

static vector<Num> primes(int count) {
    vector<Num> found;
    for (ll n = 2; (int)found.size() < count; n++)
        if (prime(n)) found.push_back(n);
    return found;
}

static void test_sums_and_differences() {
    const vector<Num> b = mixed(COUNT + 10);
    vector<Num> sums, products, differences, thirds;
    for (int n = 0; n < COUNT; n++) {
        Num sum = 0, product = 1;
        for (int k = 0; k <= n; k++) sum = sum + b[k], product = product * (b[k] + 1000);
        sums.push_back(sum);
        products.push_back(product);
        differences.push_back(b[n + 1] - b[n]);
        thirds.push_back(b[n + 3] - 3 * b[n + 2] + 3 * b[n + 1] - b[n]);
    }
    check_transform("sums(" + MIXED + ")", sums);
    check_transform("products(terms(0,(-3)^n+n^2+1000))", products);
    check_transform("differences(" + MIXED + ",1)", differences);
    check_transform("differences(" + MIXED + ",3)", thirds);
    check_transform("differences(" + MIXED + ",0)", vector<Num>(b.begin(), b.begin() + COUNT));
    check_transform("differences(sums(A000040),1)", [] { auto p = primes(COUNT + 1); p.erase(p.begin()); return p; }());
}

static void test_choices() {
    const vector<Num> p = primes(200);
    vector<Num> odd, thirds, skipped, longer{-7, 0, 3};
    for (int i = 0; i < COUNT; i++) {
        odd.push_back(p[2 * i + 1]);
        thirds.push_back(p[3 * i]);
        skipped.push_back(p[i + 5]);
        longer.push_back(p[i]);
    }
    check_transform("A000040", vector<Num>(p.begin(), p.begin() + COUNT));
    check_transform("every(A000040,2,1)", odd);
    check_transform("every(A000040,3,0)", thirds);
    check_transform("skip(A000040,5)", skipped);
    check_transform("prepend(A000040,-7,0,3)", longer);
    check_transform("prepend(skip(A000040,5),-7,0,3)", [&] { vector<Num> all{-7, 0, 3}; all.insert(all.end(), skipped.begin(), skipped.end()); return all; }());
    CHECK_EQUAL(first_terms("prepend(A000040,4,5)", 1)[0].to_string(), "4");
    // one term far out doesn't need all before it, also if n doesn't fit in 64 bits after that
    CHECK_EQUAL(read("every(A000005,2,1)", 1).compute(500000000000000, no_limits).to_string(), term(5, 1000000000000000).to_string());
    CHECK(!read("skip(A000005,1)").list);
    CHECK(throws<EvalError>([&] { first_terms("sums(every(A000005,1000000000,0))", 5); }));  // 4 * 10^9 terms
    CHECK((bool)read("skip(sums(A000005),1)").list);
}

static void test_convolutions() {
    const vector<Num> a = mixed(COUNT), p = primes(COUNT);
    vector<Num> both, one;
    for (int n = 0; n < COUNT; n++) {
        Num sum = 0, unit = 0;
        for (int k = 0; k <= n; k++) sum = sum + a[k] * p[n - k];
        both.push_back(sum);
        one.push_back(n == 0);
    }
    check_transform("convolution(" + MIXED + ",A000040)", both);
    check_transform("convolution(" + MIXED + ",inverse_convolution(" + MIXED + "))", one);
    check_transform("convolution(terms(0,3*n-1),inverse_convolution(terms(0,3*n-1)))", one);  // b0 = -1
    CHECK(throws<EvalError>([&] { first_terms("inverse_convolution(A000040)", 3); }));
}

// The numbers of up-down permutations, 1, 1, 1, 2, 5, 16, ..., by counting: E(n, k) of 1, ..., n that start with k
static vector<Num> zigzag(int count) {
    vector<Num> all{1};
    for (int n = 1; n < count; n++) {
        Num sum = 0;  // 2 E(n) = the sum of binomial(n-1, k) E(k) E(n-1-k)
        const vector<BigInt> row = pascal_row(n - 1);
        for (int k = 0; k < n; k++) sum = sum + Num(row[k]) * all[k] * all[n - 1 - k];
        all.push_back(n == 1 ? sum : sum / 2);
    }
    return all;
}

static void test_triangles() {
    const vector<Num> b = mixed(COUNT), e = zigzag(COUNT);
    vector<Num> binomial, inverse, boustrophedon;
    for (int n = 0; n < COUNT; n++) {
        const vector<BigInt> row = pascal_row(n);
        Num sums[3] = {0, 0, 0};
        for (int k = 0; k <= n; k++) {
            sums[0] = sums[0] + Num(row[k]) * b[k];
            sums[1] = sums[1] + Num(row[k]) * b[k] * ((n - k) % 2 ? -1 : 1);
            sums[2] = sums[2] + Num(row[k]) * b[k] * e[n - k];  // the formula of Millar, Sloane and Young
        }
        binomial.push_back(sums[0]), inverse.push_back(sums[1]), boustrophedon.push_back(sums[2]);
    }
    check_transform("binomial_transform(" + MIXED + ")", binomial);
    check_transform("inverse_binomial_transform(" + MIXED + ")", inverse);
    check_transform("boustrophedon(" + MIXED + ")", boustrophedon);
    check_transform("inverse_binomial_transform(binomial_transform(" + MIXED + "))", b);
}

// Applied to the sequence itself, the transform has to give the sequence without its first terms.
static void test_shifted() {
    for (const auto &[starts, places] : vector<pair<string, int>>{{"1,0", 2}, {"0,1", 2}, {"1,0,0", 3}, {"3,-1,4,1", 4}, {"1", 1}}) {
        for (const string transform : {"binomial", "boustrophedon"}) {
            const string text = "shifted_by_" + transform + "(" + starts + ")";
            const string applied = (transform == "binomial" ? "binomial_transform(" : "boustrophedon(") + text + ")";
            vector<Num> terms = first_terms(text, COUNT + places);
            CHECK_EQUAL(terms[0].to_string(), starts.substr(0, starts.find(',')));
            terms.erase(terms.begin(), terms.begin() + places);
            check_transform(applied, terms);
        }
    }
    check_transform("shifted_by_binomial(1)", first_terms("A000110", COUNT));
}

static void test_searches() {
    // the number of divisors of n = 1, 2, 3, ...
    vector<Num> with_4, records, places, not_prime, others;
    ll record = 0;
    for (ll n = 1; n <= 3000; n++) {
        const ll divisors = (ll)divisors_of(n).size();
        if (divisors == 4) with_4.push_back(n);
        if (divisors > record) record = divisors, records.push_back(divisors), places.push_back(n);
        if (!prime(n)) not_prime.push_back(n);
        if (n >= 7 && !prime(n)) others.push_back(n);
    }
    check_transform("positions(A000005,4)", vector<Num>(with_4.begin(), with_4.begin() + 700));
    check_transform("records(A000005)", records);
    check_transform("record_positions(A000005)", places);
    check_transform("missing_from(A000040,1)", vector<Num>(not_prime.begin(), not_prime.begin() + 1000));
    check_transform("missing_from(A000040,7)", vector<Num>(others.begin(), others.begin() + 1000));
    check_transform("missing_from(terms(1,2*n),-3)", {-3, -2, -1, 0, 1, 3, 5, 7, 9});
    check_transform("positions(terms(-4,n^2),4)", {-2, 2});
    CHECK(throws<EvalError>([&] { first_terms("missing_from(terms(0,-n),0)", 3); }));
}

static void test_inverse() {
    // n = 0, 1, 2, ... in groups of three that are turned around: 2, 1, 0, 5, 4, 3, ...
    const string turned = "terms(0,2+n-2*(n%3))";
    check_transform("inverse(" + turned + ")", first_terms(turned, COUNT));
    // A006368, where some terms come much later than others: 2m -> 3m, 4m + 1 -> 3m + 1, and 4m - 1 -> 3m - 1
    vector<Num> expected;
    for (ll x = 0; x <= 200; x++) expected.push_back(x % 3 == 0 ? x / 3 * 2 : x % 3 == 1 ? x / 3 * 4 + 1 : x / 3 * 4 + 3);
    check_transform("inverse(terms(0,if(n%2=0,3*n/2,if(n%4=1,(3*n+1)/4,(3*n-1)/4))))", expected);
    CHECK(throws<EvalError>([&] { first_terms("inverse(terms(1,floor(n/2)+1))", 5); }));  // a number twice
    CHECK(throws<EvalError>([&] { first_terms("inverse(terms(1,n-3))", 5); }));           // below the offset
}

// The largest n of a sequence is also a limit for the ones made from it.
static void test_largest() {
    NativeSequence squares = formula_sequence("n^2", 1);
    squares.id = 999999, squares.largest = 50;
    const FindSequence find = [&](int id) { return id == 999999 ? &squares : find_native(id); };
    const auto last = [&](const string &text, ll n) { return transform_sequence(text, 1, {}, find).compute(n, no_limits).to_string(); };
    CHECK_EQUAL(last("sums(A999999)", 50), "42925");
    CHECK(throws<EvalError>([&] { last("sums(A999999)", 51); }));
    CHECK_EQUAL(last("skip(A999999,1)", 49), "2500");
    CHECK(throws<EvalError>([&] { last("skip(A999999,1)", 50); }));
    CHECK_EQUAL(last("missing_from(A999999,1)", 2450), "2499");  // it can use all squares up to 2500, and no more
    CHECK(throws<EvalError>([&] { last("missing_from(A999999,1)", 2451); }));
    CHECK_EQUAL(last("A999999(n)+A000040(n)", 3), "14");
}

static void test_reading() {
    CHECK(read("sums(A000040)").sources == vector<int>{40});
    CHECK((read("convolution(A000045,terms(0,A000040(n+1)))").sources == vector<int>{40, 45}));
    CHECK((read("A000040(n+1)-A000045(n)+A000040(n+2)").sources == vector<int>{40, 45}));
    CHECK(!read("sums(A000040)").from_oeis && read("A000040(n+1)-1").from_oeis);
    CHECK_EQUAL(read("sums(skip(A001037,2))").method, "Calculates the partial sums of A001037 without the first terms, this many: 2.");
    CHECK_EQUAL(read("positions(terms(1,n^2),4)").method, "Calculates the positions of 4 in the numbers n^2 from n = 1 on.");
    CHECK(is_transform("sums(A000040)") && is_transform("A000040") && !is_transform("A000040(n)") && !is_transform("n+1"));
    CHECK(!is_transform("floor(n/2)") && !is_transform("sums(A000040)+sums(A000045)"));
    for (const string wrong : {"sums(A000040,A000040)", "sums(3)", "sums()", "every(A000040,2)", "every(A000040,0,1)", "skip(A000040,-1)",
                               "differences(A000040,99)", "sums(sums(A000040)", "sums(prime)", "sums(n+1)", "terms(1)", "terms(n,1)",
                               "sums(terms(1,a(n-1)+1))", "shifted_by_binomial()", "records(A000040)+1", "convolution(A000040)", "sums(A00004)"})
        CHECK(throws<runtime_error>([&] { read(wrong); }));
    CHECK(throws<runtime_error>([&] { transform_sequence("sums(A000040)", 1, {5}, find_native); }));  // first terms are for formulas
    // a sequence that isn't there is only a problem when it is needed
    CHECK(throws<EvalError>([&] { read("sums(A999999)").compute(3, no_limits); }));
    // as a row of a table
    const NativeSequence row = read_table_row("A000001,1,transform,,20,,sums(A000040)");
    CHECK(row.id == 1 && row.offset == 1 && *row.largest == 20 && row.proven && !row.from_oeis && row.sources == vector<int>{40});
    CHECK(throws<runtime_error>([&] { read_table_row("A000001,1,transform,,,,sums(A000040)"); }));       // no largest n
    CHECK(throws<runtime_error>([&] { read_table_row("A000001,1,transform,,20,4,sums(A000040)"); }));    // a first term
    CHECK(throws<runtime_error>([&] { read_table_row("A000001,1,transform,proven,20,,sums(A000040)"); }));
    const NativeSequence formula = read_table_row("A000001,1,transform,,,7,A000040(n)-1");
    CHECK(formula.given == 1 && !formula.largest && formula.compute(1, no_limits) == Num(7) && formula.compute(2, no_limits) == Num(2));
}

int main(int argc, char **argv) {
    return run_part({test_sums_and_differences, test_choices, test_convolutions, test_triangles, test_shifted, test_searches, test_inverse,
                     test_largest, test_reading},
                    argc, argv);
}
