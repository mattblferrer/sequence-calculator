// Tests of the family TF: the transforms of transforms.cpp and the sequences of transform_functions.cpp, compared with direct
// calculations. usage: test_transforms [part] [parts]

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

// ---- records of multiplicative functions ----

// the numbers up to a bound where the value is larger than for all before
static vector<Num> records_up_to(ll bound, const function<pair<ll, ll>(ll p, int e)> &at, const function<bool(ll p)> &wanted) {
    vector<Num> found;
    pair<ll, ll> best{-1, 1};
    for (ll k = 1; k <= bound; k++) {
        ll top = 1, bottom = 1, rest = k;
        bool fits = true;
        for (ll p = 2; rest > 1; p++) {
            int e = 0;
            for (; rest % p == 0; rest /= p) e++;
            if (e) top *= at(p, e).first, bottom *= at(p, e).second, fits &= wanted(p);
        }
        if (!fits || top * best.second <= best.first * bottom) continue;
        best = {top, bottom};
        found.push_back(k);
    }
    return found;
}

static void test_multiplicative_records() {
    const auto any = [](ll) { return true; };
    const auto check = [](const string &text, const vector<Num> &expected) {
        CHECK(expected.size() > 8);
        CHECK(read(text, 1).list((ll)expected.size(), no_limits) == expected);
    };
    check("multiplicative_records(k+1)", records_up_to(60000, [](ll, int e) { return pair{e + 1LL, 1LL}; }, any));
    check("multiplicative_records(k+1,n>3)", records_up_to(100000, [](ll, int e) { return pair{e + 1LL, 1LL}; }, [](ll p) { return p > 3; }));
    check("multiplicative_records(max(1,k-1))", records_up_to(300000, [](ll, int e) { return pair{max(1LL, e - 1LL), 1LL}; }, any));
    check("multiplicative_records((n^(k+1)-1)/((n-1)*n^k))", records_up_to(60000, [](ll p, int e) {
        ll power = 1, sum = 1;
        for (; e; e--) power *= p, sum += power;
        return pair{sum, power};
    }, any));
    // the divisors that aren't unitary
    vector<Num> expected;
    ll most = -1;
    for (ll k = 1; k <= 60000; k++) {
        ll count = 0;
        for (ll d = 1; d * d <= k; d++)
            if (k % d == 0 && gcd(d, k / d) > 1) count += d * d == k ? 1 : 2;
        if (count > most) most = count, expected.push_back(k);
    }
    check("multiplicative_records(k+1,1,2)", expected);
    check("skip(multiplicative_records(k+1,1,2),1)", {expected.begin() + 1, expected.end()});
    // Further than a sweep gets: the highly composite numbers have an algorithm of their own
    for (ll n : {100, 300}) CHECK_EQUAL(read("multiplicative_records(k+1)", 1).compute(n, no_limits).to_string(), term(2182, n).to_string());
    CHECK(throws<EvalError>([] { read("multiplicative_records(n)", 1).list(9, no_limits); }));  // it grows with the prime
    CHECK(throws<EvalError>([] { read("multiplicative_records(k,1,k+1)", 1).list(9, no_limits); }));
    CHECK(throws<runtime_error>([] { read("multiplicative_records(k,1,1,1)", 1); }));
}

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
// Long lists, which are calculated modulo primes, compared with the definitions. The terms are short, long with both signs,
// mostly 0, or growing so fast that it may still add up products.
static void test_long_lists() {
    const int count = 260;
    vector<vector<BigInt>> lists(4);
    vector<BigInt> powers{1};
    for (int n = 0; n <= count; n++) powers.push_back(powers.back() * BigInt(-3));
    for (int n = 0; n < count; n++) {
        lists[0].push_back(n % 2 ? n + 1 : -n - 1);
        lists[1].push_back(powers[n] + BigInt(n * n));
        lists[2].push_back(n % 50 == 0 ? 1 : 0);
        lists[3].push_back(big_pow(2, n * n / 8, no_limits));
    }
    const vector<string> texts{"terms(0,(-1)^(n+1)*(n+1))", "terms(0,(-3)^n+n^2)", "terms(0,n%50=0)", "terms(0,2^floor(n^2/8))"};
    vector<vector<BigInt>> pascal;
    for (int n = 0; n < count; n++) pascal.push_back(pascal_row(n));
    auto compare = [&](const string &text, const vector<BigInt> &expected) {
        const vector<Num> found = read(text).list(count - 1, no_limits);
        CHECK_EQUAL(found.size(), expected.size());
        for (int n = 0; n < count; n++) CHECK(found[n] == Num(expected[n]));
    };
    for (size_t i = 0; i < lists.size(); i++) {
        const vector<BigInt> &b = lists[i];
        for (size_t j = i; j < lists.size(); j++) {
            vector<BigInt> products(count, 0);
            for (int n = 0; n < count; n++)
                for (int k = 0; k <= n; k++) products[n] += b[k] * lists[j][n - k];
            compare("convolution(" + texts[i] + "," + texts[j] + ")", products);
        }
        vector<BigInt> one(count, 0), binomial(count, 0), inverse(count, 0), boustrophedon, row;
        one[0] = 1;
        compare("convolution(" + texts[i] + ",inverse_convolution(" + texts[i] + "))", one);
        for (int n = 0; n < count; n++) {
            for (int k = 0; k <= n; k++) {
                const BigInt part = pascal[n][k] * b[k];
                binomial[n] += part;
                inverse[n] += (n - k) % 2 ? -part : part;
            }
            vector<BigInt> next{b[n]};  // Seidel's triangle: partial sums of the row above, which is read backward
            for (int k = n - 1; k >= 0; k--) next.push_back(next.back() + row[k]);
            row = next;
            boustrophedon.push_back(row.back());
        }
        compare("binomial_transform(" + texts[i] + ")", binomial);
        compare("inverse_binomial_transform(" + texts[i] + ")", inverse);
        compare("boustrophedon(" + texts[i] + ")", boustrophedon);
    }
    Limits few_digits(nullptr, 0, 50);
    CHECK(throws<EvalError>([&] { read("binomial_transform(terms(0,2^n))").list(count - 1, few_digits); }));
}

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
    // first_positions: floor(n/2) for n >= 0 hits 0 at 0, 1 at 2, 2 at 4, ...
    check_transform("first_positions(terms(0,floor(n/2)),0)", {0, 2, 4, 6, 8, 10, 12, 14});
    check_transform("first_positions(terms(1,floor(n/2)),1)", {2, 4, 6, 8, 10, 12});
    // run_lengths and run_lengths_of: floor(sqrt(n)) for n >= 1 has run lengths 3, 5, 7, 9, ...
    // and floor(n/3) for n >= 0 has run lengths 3, 3, 3, ...
    check_transform("run_lengths(terms(1,floor(sqrt(n))))", {3, 5, 7, 9, 11, 13, 15});
    // floor(sqrt(n)) % 2 has runs of 1 (len 3), 0 (len 5), 1 (len 7), 0 (len 9), ...
    check_transform("run_lengths_of(modulo(terms(1,floor(sqrt(n))),2),1)", {3, 7, 11, 15, 19});
    check_transform("run_lengths_of(modulo(terms(1,floor(sqrt(n))),2),0)", {5, 9, 13, 17, 21});
    // fixed_points: n^2 - 3*n has fixed points where n^2 - 4*n = 0 -> n = 0, 4
    check_transform("fixed_points(terms(0,if(n%3=0,n,n+1)))", {0, 3, 6, 9, 12, 15});
    // prime_positions: 2*n + 1 is prime for n = 1, 2, 3, 5, 6, 8, 9, 11, 14, ...
    check_transform("prime_positions(terms(0,2*n+1))", {1, 2, 3, 5, 6, 8, 9, 11, 14, 15});
}

static void test_term_by_term() {
    const vector<Num> b = mixed(COUNT), c = primes(COUNT);
    vector<Num> sum, difference, rest;
    for (int i = 0; i < COUNT; i++) {
        sum.push_back(b[i] + c[i]);
        difference.push_back(b[i] - c[i]);
        Num positive = b[i];
        while (positive < Num(0)) positive = positive + Num(7) * (Num(1) - positive);  // a multiple of 7
        rest.push_back(positive % Num(7));
    }
    check_transform("plus(" + MIXED + ",A000040)", sum);
    check_transform("minus(" + MIXED + ",A000040)", difference);
    check_transform("modulo(" + MIXED + ",7)", rest);
}

static void test_equal_terms() {
    // compares each n with all before it
    const int count = 300;
    vector<vector<ll>> values;
    for (ll n = 1; n <= count; n++) values.push_back({(ll)divisors_of(n).size(), n % 5});
    vector<Num> both, only_divisors, times;
    ll used_both = 0, used = 0;
    for (int i = 0; i < count; i++) {
        int same_both = -1, same = -1;
        ll so_far = 1;
        for (int j = i - 1; j >= 0; j--) {
            if (values[j] == values[i]) same_both = j;
            if (values[j][0] == values[i][0]) same = j, so_far++;
        }
        both.push_back(same_both < 0 ? Num(++used_both) : both[same_both]);
        only_divisors.push_back(same < 0 ? Num(++used) : only_divisors[same]);
        times.push_back(so_far);
    }
    check_transform("restricted_growth(A000005,terms(1,n%5))", both);
    check_transform("restricted_growth(A000005)", only_divisors);
    check_transform("ordinal(A000005)", times);
    check_transform("restricted_growth(terms(0,(-3)^(n%4+50)),terms(3,n%2))", {1, 2, 3, 4, 1, 2, 3, 4});  // more than 64 bits
}

static void test_dirichlet() {
    const int count = 200;
    const string signs = "terms(1,(-1)^n*(n^2-3))", large = "terms(1,(-7)^n)";  // both signs, 1 = -b(1) c(1), and long terms
    const auto b = [](ll n) { return Num((n % 2 ? -1 : 1) * (n * n - 3)); };
    vector<Num> c;
    for (Num power = -7; (int)c.size() < count; power = power * -7) c.push_back(power);
    vector<Num> expected;
    for (ll n = 1; n <= count; n++) {
        Num sum = 0;
        for (ll d : divisors_of(n)) sum = sum + b(d) * c[n / d - 1];
        expected.push_back(sum);
    }
    check_transform("dirichlet(" + signs + "," + large + ")", expected);
    // mu * 1 = 1, 0, 0, ..., phi * 1 = n, and the inverse of n is n mu(n)
    vector<Num> one(count, 0), mu, phi, n_mu;
    one[0] = 1;
    for (ll n = 1; n <= count; n++) {
        ll coprime = 0, value = 1, left = n;
        for (ll k = 1; k <= n; k++) coprime += gcd(k, n) == 1;
        for (ll p = 2; p <= left; p++) {
            if (left % p) continue;
            value = left / p % p ? -value : 0;
            while (left % p == 0) left /= p;
        }
        mu.push_back(value), phi.push_back(coprime), n_mu.push_back(n * value);
    }
    check_transform("inverse_dirichlet(terms(1,1))", mu);
    check_transform("inverse_dirichlet(terms(1,n))", n_mu);
    check_transform("moebius_transform(terms(1,n))", phi);
    check_transform("inverse_dirichlet(terms(1,-1))", [&] { vector<Num> minus; for (const Num &x : mu) minus.push_back(-x); return minus; }());
    // without a closed form: the product with the sequence itself is 1, 0, 0, ...
    check_transform("dirichlet(inverse_dirichlet(terms(1,-n^3+2*(n>1))),terms(1,-n^3+2*(n>1)))", one);
    CHECK(throws<EvalError>([&] { first_terms("inverse_dirichlet(terms(1,n+1))", 3, 1); }));
    CHECK(throws<EvalError>([&] { first_terms("dirichlet(terms(1,n),terms(2,n))", 3, 1); }));
    check_transform("moebius_transform(terms(-1,n))", phi);  // b(-1) and b(0) don't count
    check_transform("dirichlet(terms(0,n+(n=0)*9),inverse_dirichlet(terms(-3,1)))", phi);
}

// c(1) = 1, and then 2 c(n) = b(n) - (the sum of c(d) c(n/d) for 1 < d < n), with fractions
static void check_root(const string &text, const function<ll(ll)> &b, int count) {
    vector<pair<ll, ll>> root{{1, 1}};
    vector<Num> tops{1}, bottoms{1};
    for (ll n = 2; n <= count; n++) {
        ll top = b(n), bottom = 1;
        for (ll d : divisors_of(n)) {
            if (d == 1 || d == n) continue;
            const auto [x, y] = root[d - 1];
            const auto [z, w] = root[n / d - 1];
            top = top * y * w - x * z * bottom, bottom *= y * w;
            const ll common = gcd(top, bottom);
            top /= common, bottom /= common;
        }
        bottom *= 2;
        const ll common = gcd(top, bottom);
        root.emplace_back(top / common, bottom / common);
        tops.push_back(top / common), bottoms.push_back(bottom / common);
    }
    check_transform("dirichlet_root(" + text + ")", tops);
    check_transform("dirichlet_root_denominators(" + text + ")", bottoms);
}

static void test_shifted_by_dirichlet() {
    // its Dirichlet power, one factor after the other, is the sequence without the first terms
    const size_t count = 90;
    for (const vector<ll> &numbers : {vector<ll>{2, 1}, {2, 1, 1, 1}, {3, 1}, {4, 1, 5}, {7, 2, -1}, {512, 1}}) {
        string text = "shifted_by_dirichlet(";
        for (const ll &number : numbers) text += to_string(number) + (&number == &numbers.back() ? ")" : ",");
        const vector<Num> terms = first_terms(text, count, 1);
        const size_t start = numbers.size() - 1;
        for (size_t i = 0; i < start; i++) CHECK(terms[i] == Num(numbers[i + 1]));
        vector<Num> power = terms;
        for (ll times = 1; times < numbers[0]; times++) {
            vector<Num> next(count, 0);
            for (size_t i = 1; i <= count; i++)
                for (size_t j = 1; i * j <= count; j++) next[i * j - 1] = next[i * j - 1] + power[i - 1] * terms[j - 1];
            power = next;
        }
        CHECK(vector<Num>(power.begin(), power.end() - (ptrdiff_t)start) == vector<Num>(terms.begin() + (ptrdiff_t)start, terms.end()));
    }
    CHECK(throws<EvalError>([] { first_terms("shifted_by_dirichlet(1,1)", 3, 1); }));
    CHECK(throws<EvalError>([] { first_terms("shifted_by_dirichlet(2)", 3, 1); }));
}

static void test_dirichlet_root() {
    check_root("terms(1,1)", [](ll) { return 1; }, 300);
    check_root("terms(1,n)", [](ll n) { return n; }, 300);
    check_root("A000005", [](ll n) { return (ll)divisors_of(n).size(); }, 300);  // the root is 1, 1, 1, ...
    check_root("terms(1,5*n-4*n^2)", [](ll n) { return 5 * n - 4 * n * n; }, 100);
    CHECK(throws<EvalError>([&] { first_terms("dirichlet_root(terms(1,2*n))", 3, 1); }));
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
    CHECK_EQUAL(read("restricted_growth(A000005,A000010)").method, "Calculates a number for each n that is the same as for an earlier "
                "n if these are the same: A000005; A000010. New numbers are 1, 2, 3, ... in order.");
    CHECK(is_transform("sums(A000040)") && is_transform("A000040") && !is_transform("A000040(n)") && !is_transform("n+1"));
    CHECK(!is_transform("floor(n/2)") && !is_transform("sums(A000040)+sums(A000045)"));
    for (const string wrong : {"sums(A000040,A000040)", "sums(3)", "sums()", "every(A000040,2)", "every(A000040,0,1)", "skip(A000040,-1)",
                               "differences(A000040,99)", "sums(sums(A000040)", "sums(prime)", "sums(n+1)", "terms(1)", "terms(n,1)",
                               "sums(terms(1,a(n-1)+1))", "shifted_by_binomial()", "records(A000040)+1", "convolution(A000040)", "sums(A00004)",
                               "restricted_growth()", "restricted_growth(A000040,3)", "modulo(A000040,0)", "dirichlet(A000040)"})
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

// ---- the sequences written by hand ----

// A000413: the points in the balls, one by one
static void test_record_balls() {
    const int bound = 12000, side = 110;
    vector<int> spheres(bound);
    for (int x = -side; x <= side; x++)
        for (int y = -side; y <= side; y++)
            for (int z = -side; z <= side; z++)
                if (x * x + y * y + z * z < bound) spheres[x * x + y * y + z * z]++;
    vector<Num> expected;
    double record = -1;
    ll points = 0;
    for (int m = 0; m < bound; m++) {
        points += spheres[m];
        const double error = fabs((double)points - 4 * acos(-1.0) / 3 * pow(m, 1.5));
        if (error > record) record = error, expected.push_back(points);
    }
    check_list(413, expected);
}

// A000250 and A000666: Burnside's lemma, for each partition of n as the lengths of the cycles
static Num relations(int n) {
    BigInt all = product_range(1, n, no_limits), total = 0;
    vector<int> cycles;
    const function<void(int, int)> choose = [&](int rest, int longest) {
        if (rest == 0) {
            BigInt orders = 1;  // of the permutations that commute with one of these
            ll orbits = 0;
            map<int, int> times;
            for (size_t i = 0; i < cycles.size(); i++) {
                orders *= cycles[i];
                orders *= ++times[cycles[i]];
                orbits += cycles[i] / 2 + 1;
                for (size_t j = 0; j < i; j++) orbits += gcd(cycles[i], cycles[j]);
            }
            total += big_pow(2, orbits, no_limits) * (all / orders);
            return;
        }
        for (int length = min(rest, longest); length > 0; length--) {
            cycles.push_back(length);
            choose(rest - length, length);
            cycles.pop_back();
        }
    };
    choose(n, n);
    return total / all;
}

static void test_relations() {
    vector<Num> expected, half;
    for (int n = 0; n <= 24; n++) expected.push_back(relations(n));
    for (int n = 1; n <= 24; n++) half.push_back(expected[n] / 2);
    check_list(666, expected);
    check_list(250, half);
    CHECK_EQUAL(term(250, 41).to_string(), (relations(41) / 2).to_string());  // after the b-file
}

// A000705: all critical values of the primes up to a bound, sorted
static void test_superior_highly_composite() {
    vector<pair<double, ll>> values;
    for (ll p = 2; p < 120000; p++) {
        if (!prime(p)) continue;
        for (int k = 1; k <= 200; k++) values.push_back({-log1p(1.0 / k) / log((double)p), p});
    }
    sort(values.begin(), values.end());
    vector<Num> expected;
    for (int i = 0; i < 10500; i++) expected.push_back(values[i].second);
    check_list(705, expected);
}

// A001092
static void test_twin_prime_powers() {
    const ll bound = 600000;
    vector<char> is_power(bound + 3);
    is_power[1] = 1;
    for (ll p = 2; p <= bound + 2; p++)
        if (prime(p))
            for (ll q = p; q <= bound + 2; q *= p) is_power[q] = 1;
    check_all_up_to(1092, bound, [&](ll n) { return is_power[n] && (is_power[n + 2] || (n > 2 && is_power[n - 2])); });
}

// A001177: goes through the Fibonacci numbers mod n
static void test_entry_points() {
    const auto direct = [](ll n) -> Num {
        ll k = 1;
        for (ll f = 1 % n, next = 1 % n; f != 0; k++) tie(f, next) = pair(next, (f + next) % n);
        return k;
    };
    for (ll n = 1; n <= 10200; n++) CHECK_EQUAL(term(1177, n).to_string(), direct(n).to_string());
    for (ll n : {4782969LL, 9765625LL, 8388608LL, 10000019LL, 9999991LL, 13841287201LL % 50000000, 24157817LL, 11111111LL})
        CHECK_EQUAL(term(1177, n).to_string(), direct(n).to_string());
}

// A001410: the recurrence of the triangle, one number at a time
static void test_sums_of_triangle() {
    map<pair<int, int>, Num> known;
    const function<Num(int, int)> t = [&](int m, int j) -> Num {
        if (j > m) return 0;
        if (m == 0) return 1;
        if (auto found = known.find({m, j}); found != known.end()) return found->second;
        Num sum = 0;
        if (j == 0) sum = t(m - 1, 0) + t(m - 1, 1);
        else for (int i = 0; i <= j + 1; i++) sum = sum + t(m - j, i);
        return known[{m, j}] = sum;
    };
    vector<Num> expected;
    for (int m = 0; m <= 60; m++) {
        Num sum = 0;
        for (int j = 0; j <= m; j++) sum = sum + t(m, j);
        expected.push_back(sum);
    }
    check_list(1410, expected);
}

// A001479 and A001480: tries all x and y
static void test_cuban_primes() {
    vector<Num> x_values, y_values;
    for (ll p = 2; p < 40000; p++) {
        if (!prime(p)) continue;
        for (ll y = 0; 3 * y * y <= p; y++) {
            const ll x = llround(sqrt((double)(p - 3 * y * y)));
            if (x * x + 3 * y * y == p) x_values.push_back(x), y_values.push_back(y);
        }
    }
    check_terms(1479, vector<Num>(x_values.begin(), x_values.begin() + 100));
    check_terms(1480, vector<Num>(y_values.begin(), y_values.begin() + 100));
    check_list(1479, x_values);
    check_list(1480, y_values);
}

// A002038: tries all numbers, as the PARI program of M. F. Hasler in the entry
static void test_primorial_divisors() {
    vector<Num> expected;
    ll product = 1, bound = 1;
    for (ll n = 1; n <= 300000; n++) {
        if (n > product) {
            for (ll p = bound + 1; p <= 3 * bound; p++)
                if (prime(p)) product *= p;
            bound *= 3;
        }
        if (product % n == 0) expected.push_back(n);
    }
    check_list(2038, expected);
}

// A002286: multiplies all factors of the eta functions out
static void test_eta_product() {
    const int size = 240;
    vector<Num> series(size);
    series[0] = 1;
    const auto factor = [&](int m, int times) {  // times (1 - x^m)^times
        for (int i = 0; i < abs(times); i++) {
            if (times > 0) for (int j = size - 1; j >= m; j--) series[j] = series[j] - series[j - m];
            else for (int j = m; j < size; j++) series[j] = series[j] + series[j - m];
        }
    };
    for (int m = 1; m < size; m++) {
        factor(m, -4);
        if (2 * m < size) factor(2 * m, 22);
        if (4 * m < size) factor(4 * m, -4);
    }
    vector<Num> expected;
    for (int n = 1; 2 * n - 2 < size; n++) expected.push_back(series[2 * n - 2]);
    check_terms(2286, expected);
}

int main(int argc, char **argv) {
    return run_part({test_sums_and_differences, test_choices, test_convolutions, test_triangles, test_long_lists, test_shifted, test_searches, test_inverse,
                     test_term_by_term, test_equal_terms, test_dirichlet, test_dirichlet_root, test_shifted_by_dirichlet, test_largest, test_reading, test_record_balls, test_relations, test_superior_highly_composite, test_twin_prime_powers,
                     test_multiplicative_records, test_entry_points, test_sums_of_triangle, test_cuban_primes, test_primorial_divisors, test_eta_product},
                    argc, argv);
}
