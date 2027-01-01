// The native library against direct definitions for small n, and against well-known values for large n. The comparison
// with the published terms is in tools/check_native.cpp.

#include <numeric>

#include "check.hpp"
#include "native/native.hpp"

static Limits no_limits;

static string value(int id, const string &n, ll max_digits = 1000000) {
    Limits limits(nullptr, 0, max_digits);
    try {
        return compute_native(*find_native(id), Num(n), limits).to_string();
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
}

static void test_against_definitions() {
    // straight from the definitions, by trying every number up to n
    vector<ll> primes;
    for (int n = 1; n <= 1500; n++) {
        ll divisors = 0, sum = 0, coprime = 0, lambda = 1;
        for (int d = 1; d <= n; d++) {
            if (n % d == 0) divisors++, sum += d;
            if (gcd(d, n) == 1) coprime++;
        }
        int distinct = 0, repeated = 0;
        for (int p = 2, rest = n; rest > 1; p++) {
            if (rest % p == 0) distinct++;
            for (; rest % p == 0; rest /= p) repeated++;
        }
        if (n <= 300) {  // the smallest exponent that takes every number coprime to n to 1
            for (int a = 1; a <= n; a++) {
                if (gcd(a, n) != 1) continue;
                ll order = 1;
                for (ll x = a % n; x != 1 % n; x = x * a % n) order++;
                lambda = lcm(lambda, order);
            }
            CHECK_EQUAL(value(2322, std::to_string(n)), std::to_string(lambda));
        }
        if (divisors == 2) primes.push_back(n);
        ll ones = 0, steps = 0;
        for (int rest = n; rest; rest /= 2) ones += rest % 2;
        for (ll x = n; x != 1; steps++) x = x % 2 ? 3 * x + 1 : x / 2;

        string text = std::to_string(n);
        CHECK_EQUAL(value(5, text), std::to_string(divisors));
        CHECK_EQUAL(value(203, text), std::to_string(sum));
        CHECK_EQUAL(value(10, text), std::to_string(coprime));
        CHECK_EQUAL(value(8683, text), std::to_string(repeated > distinct ? 0 : distinct % 2 ? -1 : 1));
        CHECK_EQUAL(value(1221, text), std::to_string(distinct));
        CHECK_EQUAL(value(1222, text), std::to_string(repeated));
        CHECK_EQUAL(value(720, text), std::to_string(primes.size()));
        CHECK_EQUAL(value(120, text), std::to_string(ones));
        CHECK_EQUAL(value(6577, text), std::to_string(steps));
    }
    BigInt primorial = 1;
    for (size_t i = 0; i < primes.size(); i++) {
        CHECK_EQUAL(value(40, std::to_string(i + 1)), std::to_string(primes[i]));
        primorial = primorial * primes[i];
        CHECK_EQUAL(value(2110, std::to_string(i + 1)), primorial.to_string());
    }
}

// {A-number, k} for each sigma_k, written down again here so that a typo in the table is found
static void test_divisor_powers() {
    vector<pair<int, int>> sequences{{203, 1}, {1157, 2}, {1158, 3}, {1159, 4}, {1160, 5}, {281959, 25}, {362870, 29}};
    for (int k = 6; k <= 24; k++) sequences.push_back({13948 + k, k});
    for (auto [id, k] : sequences) {
        for (int n = 1; n <= 200; n++) {
            BigInt sum = 0;
            for (int d = 1; d <= n; d++) {
                if (n % d != 0) continue;
                BigInt power = 1;
                for (int i = 0; i < k; i++) power = power * d;
                sum += power;
            }
            CHECK_EQUAL(value(id, std::to_string(n)), sum.to_string());
        }
    }
    CHECK_EQUAL(value(1157, "999", 7), "1123400");  // (1 + 9 + 81 + 729) * (1 + 37^2) has 7 digits
    CHECK_EQUAL(value(1157, "999", 6), "too large");
}

static string row_value(const string &line, const string &n) {
    Limits limits(nullptr, 0, 1000000);
    try {
        return compute_native(read_table_row(line), Num(n), limits).to_string();
    }
    catch (const EvalError &error) {
        return error.kind == Failure::TooLarge ? "too large" : error.what();
    }
}

static bool reads(const string &line) {
    try {
        read_table_row(line);
        return true;
    }
    catch (const runtime_error &) {
        return false;
    }
}

static void test_linear_recurrences() {
    // the jump to a far term, against one term after the other
    vector<pair<vector<int>, vector<int>>> samples{
        {{1, 1}, {0, 1}},                    // Fibonacci
        {{-3}, {2}},                         // order 1, negative
        {{0, 0, 4}, {9, 7, 5, 1, 2, 3}},     // starts late, with terms that don't fit
        {{2, 0}, {5, 1}},                    // last coefficient 0
        {{0}, {7}},                          // 7, 0, 0, 0, ...
        {{0, 0, 0, 0, 0, 0, 0, 1}, {3, 1, 4, 1, 5, 9, 2, 6}},
        {{1, -2, 3, -4, 5, -6, 7}, {1, 0, 0, -1, 0, 0, 2}},
    };
    for (auto &[coefficients, first] : samples) {
        vector<Num> c(coefficients.begin(), coefficients.end()), a(first.begin(), first.end());
        const vector<Num> given = a;
        Limits limits;
        for (int n = 0; n <= 400; n++) {
            if (n >= (int)a.size()) {
                Num next = 0;
                for (size_t j = 1; j <= c.size(); j++) next = next + c[j - 1] * a[n - j];
                a.push_back(next);
            }
            CHECK_EQUAL(linear_recurrence_term(c, given, n, limits).to_string(), a[n].to_string());
        }
    }
    // the same as the separate algorithm for Fibonacci numbers, and closed forms at large n
    CHECK_EQUAL(row_value("A000045,0,recurrence,proven,1 1,0 1,", "100003"), value(45, "100003"));
    CHECK_EQUAL(row_value("A000290,0,recurrence,proven,3 -3 1,0 1 4,", "1" + string(30, '0')), "1" + string(60, '0'));
    CHECK_EQUAL(row_value("A000035,0,recurrence,proven,0 1,0 1,", string(40, '9')), "1");
    CHECK_EQUAL(row_value("A000027,1,recurrence,proven,2 -1,1 2,", "123456789012345678901"), "123456789012345678901");
    CHECK_EQUAL(row_value("A000079,0,recurrence,proven,2,1,", "1" + string(18, '0')), "too large");
    CHECK_EQUAL(row_value("A000079,0,recurrence,proven,2,1,", "100000000"), "too large");  // over a million digits

    // list path vs single-term (including offset > 0, terms before recurrence holds, signed coefficients, i128->BigInt,
    // and large n where signed Kronecker squaring is used)
    for (string line : {
             "A000073,0,recurrence,proven,1 1 1,0 0 1,",
             "A000338,3,recurrence,unproven,-1 0 3,5 18 42 75,",
             "A999991,2,recurrence,proven,1 -2 3 -4 5 -6 7,1 0 0 -1 0 0 2 9,",
             "A999992,0,recurrence,proven,-3 2 -5 4 -7 6 -9 8 -11 10,1 -1 2 -2 3 -3 4 -4 5 -5,",
         }) {
        NativeSequence sequence = read_table_row(line);
        CHECK((bool)sequence.list);
        Limits limits;
        const ll last = sequence.offset + 600;
        const vector<Num> all = sequence.list(last, limits);
        CHECK_EQUAL(all.size(), (size_t)(last - sequence.offset + 1));
        for (ll n : {sequence.offset, sequence.offset + 1, sequence.offset + 50, sequence.offset + 250, last})
            CHECK_EQUAL(sequence.compute(n, limits).to_string(), all[(size_t)(n - sequence.offset)].to_string());
    }

    CHECK(read_table_row("A000079,0,recurrence,proven,2,1,").proven);
    CHECK(!read_table_row("A000079,0,recurrence,unproven,2,1,").proven);
    CHECK_EQUAL(read_table_row("A000338,3,recurrence,unproven,-1 0 3,5 18 42 75,").given, 4);
    CHECK(read_table_row("A048250,1,multiplicative,,,,p+1").proven);
    CHECK_EQUAL(row_value("A048250,1,multiplicative,,,,p+1", "30"), "72");
    CHECK_EQUAL(row_value("A099999,1,multiplicative,,2 -1,,\"gcd(p,9)\"", "8"), "3");  // f(15)
    CHECK(!reads("A048250,1,multiplicative,proven,,,p+1"));
    CHECK(read_table_row("A048250,1,multiplicative,,,,p+1").from_oeis);
    CHECK(!read_table_row("A052273,1,multiplicative,derived,,,p+1").from_oeis);
    string method = read_table_row("A000338,3,recurrence,unproven,-1 0 3,5 18 42,").method;
    CHECK_EQUAL(method.substr(0, method.find(". ")), "a(n) = -a(n-1) + 3 a(n-3)");
    for (string bad : {"A000079,0,recurrence,proven,2", "A000079,0,recurrence,proven,2,,", "A000079,0,recurrence,proven,,1,",
                       "A000079,0,recurrence,guess,2,1,",
                       "A000079,x,recurrence,proven,2,1,", "A000079,0,recurrence,proven,2 3,1,",
                       "A000079,0,recurrence,proven,2,1,,", "A000079,0,recurrence,proven,2,1,n",
                       "A000079,0,recurrence,proven,\"2,1,", "A000079,,recurrence,proven,2,1,", ""}) CHECK(!reads(bad));
}

static void test_generating_functions() {  // the method is tested in test_series.cpp
    CHECK_EQUAL(row_value("A009006,0,series,,1 1 0 500,,1+tan(x)", "9"), "7936");
    CHECK_EQUAL(row_value("A000182,1,series,,1 2 -1 200,,tan(x)", "5"), "7936");  // odd powers only
    CHECK_EQUAL(row_value("A000108,0,series,,0 1 0 99,,\"solve(A=1+x*A^2,1)\"", "10"), "16796");
    CHECK_EQUAL(row_value("A000108,0,series,,0 1 0 99,,\"solve(A=1+x*A^2,1)\"", "100").substr(0, 1), "t");  // too large
    CHECK(read_table_row("A009006,0,series,,1 1 0 500,,1+tan(x)").from_oeis);
    for (string bad : {"A009006,0,series,proven,1 1 0 500,,1+tan(x)", "A009006,0,series,,1 1 0 500,1,1+tan(x)",
                       "A009006,0,series,,1 1 0,,1+tan(x)", "A009006,0,series,,1 0 0 500,,1+tan(x)",
                       "A009006,0,series,,-1 1 0 500,,1+tan(x)", "A009006,0,series,,3 1 0 500,,1+tan(x)",
                       "A009006,0,series,,1 1 -1 500,,1+tan(x)", "A009006,9,series,,1 1 0 5,,1+tan(x)",
                       "A009006,0,series,,1 1 0 99999999999999999999,,x", "A009006,0,series,,1 1 0 500,,1+tan(x",
                       "A009006,0,series,,1 1 0 500,,", "A009006,0,series,,1 1 0 500,,1+tan(y)"}) CHECK(!reads(bad));
}

static string formula_row(const string &formula) { return "A000001,0,formula,,,,\"" + formula + "\""; }

static void test_formulas() {
    vector<tuple<string, string, string>> samples{  // formula, n, value
        {"2+3*4^2^1-n", "5", "45"},     // 4^(2^1), then *, then + and -
        {"-2^2+n-1-1", "10", "4"},      // -(2^2)
        {"2^-1*n", "6", "3"},
        {"n*(n+1)/2", "100000000000000000000", "5000000000000000000050000000000000000000"},
        {"(1/2)*(5*F(2*n+2)+L(2*n+1)-L(n+3))", "3", "58"},
        {"floor(-n/2)", "7", "-4"},     // down, not toward zero
        {"-7%n", "3", "2"},
        {"2^((3-(-1)^n)/2)", "1000000000000000000001", "4"},
        {"binomial(n,n-2)", "1000000", "499999500000"},
        {"binomial(n,7)", "5", "0"},
        {"F(-n)", "8", "-21"}, {"F(-n)", "7", "13"}, {"L(-n)", "7", "-29"}, {"L(-n)", "4", "7"},
        {"1|10*n|n^2", "7", "70"}, {"1|10*n|n^2", "8", "64"},  // by n mod 3
        {"2^n", "100000000", "too large"},
        {"2^(10^n)", "30", "too large"},
        {"n/2", "3", "the formula doesn't give a whole number here"},
        {"1/(n-3)", "3", "the formula divides by 0 here"},
        // the functions added for the family FM
        {"n!", "20", "2432902008176640000"},
        {"(n!)!", "3", "720"},
        {"sum(k=1,n,k^2)", "10", "385"},
        {"sum(k=5,n,k)", "4", "0"},                  // empty
        {"product(k=1,n,2*k-1)", "5", "945"},
        {"sum(k=1,n,1/k)*n!", "4", "50"},            // fractions on the way
        {"sum(j=0,n,sum(k=0,j,binomial(j,k)))", "3", "15"},
        {"round(n/4)", "6", "2"}, {"round(-n/4)", "6", "-1"}, {"ceiling(n/4)", "5", "2"}, {"ceiling(-n/4)", "5", "-1"},
        {"stirling1(n,2)", "5", "50"}, {"stirling2(n,2)", "5", "15"}, {"associated2(n,2)", "6", "25"},  // no signs
        {"digitsum(n,10)", "98765", "35"}, {"digitsum(n,2)", "255", "8"},
        {"A000040(n)", "100", "541"},
        {"floor(sqrt(n))", "1000000000000000000000000", "1000000000000"},
        {"floor(exp(n))", "10", "22026"},
        {"floor(n*pi)", "100", "314"},
        {"floor(log(n))", "1000", "6"},
        {"round(n*cos(n))", "3", "-3"},
        {"floor(10^20*sin(1))", "0", "84147098480789650665"},
        {"floor(sum(k=1,n,sqrt(k)))", "10", "22"},
        {"floor(cos(n))", "0", "1"},                 // exactly 1
        {"sqrt(n)", "4", "a real number needs floor, round or ceiling"},
        {"floor(sqrt(-n))", "4", "the formula takes the square root of a negative number"},
        {"floor(log(n))", "0", "the formula takes the logarithm of a number that isn't positive"},
        {"A000001(n)", "1", "it needs a sequence that isn't native"},
        {"digitsum(n,1)", "5", "digitsum needs n >= 0, b >= 2"},
        {"abs(3-n)", "10", "7"}, {"abs(n/4-3)", "6", "the formula doesn't give a whole number here"},
        {"sumdiv(k,n,k)", "12", "28"}, {"sumdiv(k,n,A008683(k)*2^(n/k))/n", "6", "9"},  // irreducible polynomials over GF(2)
        {"proddiv(k,n,k)", "12", "1728"}, {"sum(j=1,n,sumdiv(k,j,1))", "10", "27"},
        {"sum(k=1,n,sumdiv(j,k,j))", "6", "33"}, {"sumdiv(k,1,k)", "1", "1"},
        {"sumdiv(k,n-5,k)", "5", "the formula needs the divisors of a number below 1"},
        {"sign(n-5)", "3", "-1"}, {"sign(n-5)", "5", "0"}, {"sign(n/7)", "6", "1"},
        {"floor(root(n,3))", "1000000000000000000000000000000", "10000000000"},
        {"floor(root(n,3))", "999999999999999999999999999999", "9999999999"},
        {"floor(root(n,3)*1000)", "2", "1259"}, {"floor(n*root(2,3)^2)", "100", "158"},  // 2^(2/3)
        {"ceiling(root(n/8,3))", "27", "2"}, {"round(root(n,5)^5)", "7", "7"},
        {"floor(root(-n,3))", "8", "the formula takes a root of a negative number"},
        {"floor(root(n,0))", "8", "the formula takes a root that isn't from 1 to 1000"},
    };
    for (auto &[formula, n, expected] : samples) CHECK_EQUAL(row_value(formula_row(formula), n), expected);
    CHECK_EQUAL(row_value("A000001,-1,formula,,,5 6,n", "-1"), "5");
    CHECK_EQUAL(row_value("A000001,-1,formula,,,5 6,n", "0"), "6");
    CHECK_EQUAL(row_value("A000001,-1,formula,,,5 6,n", "1"), "1");
    CHECK_EQUAL(row_value("A000001,-5,formula,,,,n|n+100", "-3"), "97");  // -3 mod 2 = 1
    for (string bad : {"2*", "(n", "n)", "x+1", "2n", "F n", "binomial(n)", "|n", "n**2", "+n", "A(n)", "sum(k=1,n)",
                       "sum(d=1,n,d)", "exp(x)"})
        CHECK(!reads(formula_row(bad)));
    for (string bad : {"A000001,0,formula,,,,", "A000001,0,formula,,,n", "A000001,0,formula,proven,,,n",
                       "A000001,5,formula,,1,,n", "A000001,0,formula,,1 2,,n", "A000001,0,formula,,x,,n",
                       "A000001,0,magic,,1,2,", "A000001,0,formula,,,,binomial(n,2)"})
        CHECK(!reads(bad));
    CHECK_EQUAL(row_value("A000001,0,formula,,,,n^2", "7"), "49");  // it only needs quotation marks if it has commas
    CHECK_EQUAL(row_value("A000001,0,formula,,10,,n^2", "10"), "100");  // with the largest n
    CHECK_EQUAL(row_value("A000001,0,formula,,10,,n^2", "11"), "too large");
    CHECK(read_table_row("A000001,0,formula,,10,,n^2").largest == 10);
}

static void test_formulas_with_earlier_terms() {
    const string factorials = "A000142,0,formula,,1000,1,n*a(n-1)";
    CHECK_EQUAL(row_value(factorials, "0"), "1");
    CHECK_EQUAL(row_value(factorials, "20"), "2432902008176640000");
    CHECK_EQUAL(row_value(factorials, "1001"), "too large");
    const vector<tuple<string, string, string>> samples{  // the row after "A000001,", n, value
        {"5,formula,,100,3 4,a(n-1)+a(n-2)", "9", "18"},            // 3 4 7 11 18
        {"-3,formula,,100,1,2*a(n-1)", "4", "128"},                 // a negative offset
        {"1,formula,,1000,1 1,a(a(n-1))+a(n-a(n-1))", "100", "57"},  // places that depend on terms: A004001
        {"0,formula,,100,1,\"sum(k=0,n-1,a(k)*a(n-1-k))\"", "10", "16796"},           // Catalan numbers
        {"0,formula,,100,1,\"product(k=0,n-1,a(k))+1\"", "5", "1807"},                 // Sylvester's sequence
        {"0,formula,,100,1 1,(2*n-1)*(a(n-1)+a(n-2))/n", "0", "1"},
        {"0,formula,,100,0,a(n-1)+1|2*a(n-1)", "7", "14"},          // by n mod 2: 0 0 1 2 3 6 7 14
        {"0,formula,,1000,1,floor(3*a(n-1)/2)+1", "8", "61"},        // 1 2 4 7 11 17 26 40 61
        {"0,formula,,,0,a(floor(n/2))+n%2", "1000000000000000000", "24"},                // binary digits, by jumps
        {"1,formula,,,0,n+a(floor(n/2))+a(ceiling(n/2))", "1048576", "20971520"},        // n log2(n) for powers of 2
        {"1,formula,,,1,a(floor((n-1)/3))+a(n/2)", "2", "the recurrence needs a term below the offset"},
        {"0,formula,,100,1,a(n)+1", "3", "the recurrence needs a term that isn't known yet"},
        {"0,formula,,100,1,a(n+1)", "3", "the recurrence needs a term that isn't known yet"},
        {"0,formula,,100,1,a(n-2)", "1", "the recurrence needs a term below the offset"},
        {"0,formula,,100,1,a(n-1)/2", "1", "the formula doesn't give a whole number here"},
        {"0,formula,,100,2,a(n-1)^2", "40", "too large"},
    };
    for (auto &[row, n, expected] : samples) CHECK_EQUAL(row_value("A000001," + row, n), expected);
    // all terms at once, and the places of a term alone, where older terms aren't kept
    for (string row : {"0,formula,,300,0 1 1,a(n-1)+n*a(n-3)", "0,formula,,300,1,1+a(n-1)+a(floor(n/2))",
                       "1,formula,,300,1 1,a(n-a(n-1))+a(n-a(n-2))"}) {
        const NativeSequence sequence = read_table_row("A000001," + row);
        const vector<Num> terms = sequence.list(300, no_limits);
        for (ll n = sequence.offset; n <= 300; n++)
            CHECK_EQUAL(sequence.compute(n, no_limits).to_string(), terms[(size_t)(n - sequence.offset)].to_string());
    }
    CHECK(!read_table_row("A000001,0,formula,,,0,a(floor(n/2))+1").list);  // it doesn't need them all
    for (string bad : {"0,formula,,,1,n*a(n-1)", "0,formula,,9,1,a(n-1", "0,formula,,9,1,a()", "0,formula,,9,1,a", ""})
        CHECK(!reads("A000001," + bad));
}

// The functions for rules in words: conditions, digits, searches, and what a recurrence remembers
static void test_rules() {
    const auto formula = [](const string &text, const string &n) {
        return row_value("A000001,-9,formula,,9223372036854775807,,\"" + text + "\"", n);
    };
    const vector<tuple<string, string, string>> samples{  // formula, n, value
        {"(n<5)+10*(n<=5)+100*(n>5)+1000*(n>=5)+10000*(n=5)+100000*(n<>5)", "5", "11010"},
        {"(n<5)+10*(n<=5)+100*(n>5)+1000*(n>=5)+10000*(n=5)+100000*(n<>5)", "4", "100011"},
        {"if(n/2<7/3,1,2)", "4", "1"},
        {"if(n=0,7,12/n)", "0", "7"},  // the other one, which divides by 0, isn't calculated
        {"if(n=0,7,12/n)", "4", "3"},
        {"and(n<>0,12/n=4)+2*or(n=0,12/n=4)+4*not(n=3)", "3", "3"},
        {"and(n<>0,12/n=4)+2*or(n=0,12/n=4)+4*not(n=3)", "0", "6"},
        {"isprime(n)", "2147483647", "1"},
        {"isprime(n)", "-7", "0"},
        {"gcd(n,30)+100*gcd(0,n)", "-9", "903"},
        {"gcd(n,30)", "42", "6"},
        {"gcd(6^30,4^20*n)", "3", "3221225472"},
        {"max(n,3)*100+min(n,3)", "7", "703"},
        {"maxof(k=1,n,k*(10-k))*100+minof(k=1,n,k*(10-k))", "9", "2509"},
        {"maxof(k=1,n,k)", "0", "the formula takes the largest or smallest of no numbers"},
        {"xor(n,10)*10000+bitor(n,10)*100+bitand(n,10)", "12", "61408"},
        {"xor(2^100+n,2^100+2^70)-2^70", "5", "5"},
        {"bitor(2^100,n)-2^100+bitand(2^100+6,n)", "3", "5"},
        {"xor(n,1)*100+bitand(n,12)", "-3", "-388"},  // two's complement, with all bits set above
        {"xor(n,2^70)", "-1", "too large"},
        {"concat(n,concat(0,n))", "12", "1212"},
        {"rebase(n,2,10)", "10", "1010"},
        {"numerator(n/6)*1000+denominator(n/6)", "-9", "-2998"},  // -3/2
        {"numerator(n/6)*1000+denominator(n/6)", "0", "1"},
        {"denominator(sum(k=1,n,1/k^2))", "10", "1270080"},
        {"numerator(A027641(n)/(A027642(n)*n))", "12", "-691"},  // -691/32760
        // sums and products that don't fit in 64 bits, but their terms do
        {"sum(k=1,10,n)-10*n", "9223372036854775807", "0"},
        {"product(k=1,5,n-k)-(n-1)*(n-2)*(n-3)*(n-4)*(n-5)", "4611686018427387904", "0"},
        {"maxof(k=0,3,n+k)-n", "9223372036854775806", "3"},
        {"least(k=n,k%4=2)-n", "9223372036854775807", "3"},
        {"rebase(rebase(n^20,7,11),11,7)-n^20", "123", "0"},
        {"rebase(n,2,3)", "0", "0"},
        {"rebase(n,1,3)", "5", "the formula needs digits of n >= 0 in base b >= 2"},
        {"sumdigits(k,n,10,k^2)", "345", "50"},
        {"proddigits(k,n,10,max(k,1))", "3045", "60"},
        {"sumdigits(k,2^100,2^10,k)", "0", "1"},
        {"least(k=n+1,isprime(k))", "113", "127"},
        {"greatest(k=n,k^2<=n)", "99", "9"},
        {"greatest(k=n,k>n)", "3", "there is no such number"},
        {"nth(k=1,n,gcd(k,10)=1)", "6", "13"},
        {"nth(k=1,n,k>0)", "0", "there is no such number"},
        {"sum(i=1,n,sum(j=1,i,sum(k=1,j,sum(m=1,k,1))))", "10", "715"},  // binomial(13, 4)
    };
    for (auto &[text, n, expected] : samples) CHECK_EQUAL(formula(text, n), expected);
    // In a loop, numbers of 64 bits have their own quick calculation. With 1/2 in each term, it is the exact one.
    const auto exactly = [](const string &text) { return "sum(k=0-20,20,(" + text + ")+1/2)-41/2"; };
    for (string text : {"(n+k)%7", "floor((n+k)/7)", "ceiling((n*k)/9)", "floor(k/3)*k^3", "n*k-k^2", "n+k", "k^5*n", "abs(k-3)",
                        "sign(k)*k", "-(n*k)", "if(k%2=0,n/2,k)", "max(k,n%10)-min(k,3)", "gcd(k,n)", "gcd(n*k,12)",
                        "floor(sqrt(n+20+k))", "floor(sqrt(k^2))", "xor(k+20,n)", "bitor(k+20,n)-bitand(n,20+k)", "digitsum(n+20+k,3)",
                        "isprime(n+k)", "and(k<3,n>=k)", "or(k=3,n<>k)", "not(k)", "(12*k)/6", "A000005(20+k+1)", "2^(k+20)",
                        "round(k/2)", "floor(k/2+n/4)", "numerator(k/6)-denominator(n/4)"})
        for (string n : {"0", "8", "1000", "3037000500", "4611686018427387904", "9223372036854775784", "9223372036854775807"})
            CHECK_EQUAL(formula("sum(k=0-20,20," + text + ")", n), formula(exactly(text), n));
    for (string bad : {"if(n,1)", "and(n)", "least(k,n)", "least(n=1,n)", "nth(k=1,k)", "ways(n,n,1)", "ways(n,i<,1)", "n<", "n<=n<=n"})
        CHECK(!reads("A000001,0,formula,,9,1,\"" + bad + "\""));

    // All terms of a rule against a direct calculation
    const auto check = [](const string &row, const vector<ll> &expected) {
        const NativeSequence sequence = read_table_row("A000001," + row);
        const vector<Num> terms = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
        for (size_t i = 0; i < expected.size(); i++) CHECK_EQUAL(terms[i].to_string(), std::to_string(expected[i]));
    };
    const size_t count = 400;
    vector<ll> recaman{0}, van_eck{0}, missing{1}, primes_first{1}, products{3, 4}, counts{1};
    const auto has = [](const vector<ll> &terms, ll value) { return find(terms.begin(), terms.end(), value) != terms.end(); };
    for (ll n = 1; n < (ll)count; n++) {
        const ll down = recaman.back() - n;
        recaman.push_back(down > 0 && !has(recaman, down) ? down : recaman.back() + n);
        ll distance = 0;
        for (ll i = n - 2; i >= 0 && !distance; i--)
            if (van_eck[(size_t)i] == van_eck.back()) distance = n - 1 - i;
        van_eck.push_back(distance);
        ll next = 1;  // the least number that isn't there yet and has no divisor in common with the last one
        while (has(primes_first, next) || gcd(next, primes_first.back()) != 1) next++;
        primes_first.push_back(next);
        counts.push_back(std::count(counts.begin(), counts.end(), counts.back()));
    }
    check("0,formula,,1000,0,\"if(and(a(n-1)-n>0,not(used(a(n-1)-n))),a(n-1)-n,a(n-1)+n)\"", recaman);
    check("1,formula,,1000,0,\"if(before(a(n-1))>0,n-1-before(a(n-1)),0)\"", van_eck);
    check("1,formula,,1000,1,\"least(k=1,and(not(used(k)),gcd(k,a(n-1))=1))\"", primes_first);
    check("1,formula,,1000,1,count(a(n-1))", counts);
    // The first sum goes on from that of the term before. The second can't, because used(k) changes.
    vector<ll> sums{1}, different{1};
    for (ll n = 2; n <= (ll)count; n++) {
        ll sum = 0, used = 0;
        for (ll k = 1; k < n; k++) sum += k * sums[(size_t)k - 1], used += has(different, k);
        sums.push_back(1 + sum % 1000);
        different.push_back(used + 1 + n % 3);
    }
    check("1,formula,,1000,1,\"1+sum(k=1,n-1,k*a(k))%1000\"", sums);
    check("1,formula,,1000,1,\"sum(k=1,n-1,used(k))+1+n%3\"", different);
    // Down from n, where the same sum starts for a(floor(n/2)) before that for n ends: a(n) = 3 a(floor(n/2)) + 6
    CHECK_EQUAL(row_value("A000001,0,formula,,,1,\"sum(k=1,3,a(floor(n/2))+k)\"", "1000000"), std::to_string(4 * 3486784401LL - 3));
    // a(n) = a(n-1) + b(n-1), where b has the numbers that aren't in a
    while (missing.size() < count) {
        ll other = 0;
        for (size_t rank = 0; rank < missing.size();) rank += !has(missing, ++other);
        missing.push_back(missing.back() + other);
    }
    check("1,formula,,1000,1,a(n-1)+complement(n-1)", missing);
    // not a(i)*a(j)-1 for i < j
    while (products.size() < 60) {
        const auto is_product = [&](ll value) {
            for (size_t j = 0; j < products.size(); j++)
                for (size_t i = 0; i < j; i++)
                    if (products[i] * products[j] - 1 == value) return true;
            return false;
        };
        ll next = products.back() + 1;
        while (is_product(next)) next++;
        products.push_back(next);
    }
    check("1,formula,,1000,3 4,\"least(k=a(n-1)+1,not(ways(k,i<j,a(i)*a(j)-1)))\"", products);
    // how many ways, with each kind of order: a(n) = n - 1, so a sum of two or three numbers
    for (ll n = 1; n <= 12; n++) {
        ll less = 0, at_most = 0, any = 0, three = 0;
        for (ll i = 1; i < n; i++)
            for (ll j = 1; j < n; j++) {
                less += i < j && i + j == n, at_most += i <= j && i + j == n, any += i + j == n;
                for (ll k = 1; k < n; k++) three += i <= j && j < k && i + j + k == n;
            }
        const string row = "1,formula,,1000,1 2,\"(ways(n,i<j,i+j)=" + std::to_string(less) + ")+(ways(n,i<=j,i+j)=" + std::to_string(at_most) +
                           ")+(ways(n,i:j,i+j)=" + std::to_string(any) + ")+(ways(n,i<=j<k,i+j+k)=" + std::to_string(three) + ")\"";
        if (n > 2) CHECK_EQUAL(row_value("A000001," + row, std::to_string(n)), "4");
    }
}

static void test_registry() {
    const vector<NativeSequence> &all = native_sequences();
    for (size_t i = 0; i < all.size(); i++) {
        CHECK(find_native(all[i].id) == &all[i]);
        CHECK(i == 0 || all[i - 1].id < all[i].id);  // sorted, and no A-number twice
    }
    CHECK(find_native(1) == nullptr && find_native(0) == nullptr && find_native(999999) == nullptr);
}

static void test_growing_sequences() {
    BigInt f0 = 0, f1 = 1, l0 = 2, l1 = 1, factorial = 1, central = 1;
    for (int n = 0; n <= 400; n++) {
        string text = std::to_string(n);
        if (n > 0) {
            factorial = factorial * n;
            central = central * (2 * (2 * n - 1)) / n;
        }
        CHECK_EQUAL(value(45, text), f0.to_string());
        CHECK_EQUAL(value(32, text), l0.to_string());
        CHECK_EQUAL(value(142, text), factorial.to_string());
        CHECK_EQUAL(value(984, text), central.to_string());
        CHECK_EQUAL(value(108, text), (central / (n + 1)).to_string());
        swap(f0, f1), f1 = f0 + f1;
        swap(l0, l1), l1 = l0 + l1;
    }
    // Partitions by adding one part size at a time, and Bell(n) as a sum of Stirling numbers
    vector<BigInt> ways(301);
    ways[0] = 1;
    for (int part = 1; part <= 300; part++)
        for (int n = part; n <= 300; n++) ways[n] += ways[n - part];
    vector<BigInt> stirling{1};
    for (int n = 0; n <= 300; n++) {
        CHECK_EQUAL(value(41, std::to_string(n)), ways[n].to_string());
        if (n <= 120) {
            BigInt sum = 0;
            for (const BigInt &s : stirling) sum += s;
            CHECK_EQUAL(value(110, std::to_string(n)), sum.to_string());
            vector<BigInt> next(stirling.size() + 1);
            for (size_t k = 0; k < stirling.size(); k++) next[k] += stirling[k] * (ll)k, next[k + 1] += stirling[k];
            stirling = std::move(next);
        }
    }
}

// The lists that come from another algorithm than the terms alone, and those that go on from the last term (P11.24)
static void test_lists() {
    const vector<int> from_series{110, 311, 670, 2493}, in_one_pass{409, 2195, 2196, 2197, 2198, 2387, 4150, 27641};
    const vector<int> stepping{85, 166, 178, 262, 1003, 1006, 2426, 5130, 6318, 14137, 14138};
    for (const vector<int> &ids : {from_series, in_one_pass, stepping}) {
        for (int id : ids) {
            const NativeSequence &sequence = *find_native(id);
            const ll first = sequence.offset, count = 130;
            const vector<Num> listed = sequence.list(first + count - 1, no_limits);
            CHECK_EQUAL(listed.size(), (size_t)count);
            for (ll i = 0; i < count; i++) CHECK_EQUAL(listed.at((size_t)i).to_string(), sequence.compute(first + i, no_limits).to_string());
            CHECK_EQUAL(sequence.list(first, no_limits).size(), 1u);
        }
    }
    for (int id : stepping) {
        const NativeSequence &sequence = *find_native(id);
        const ComputeOne several = compute_several(sequence);
        const auto check = [&](ll n) { CHECK_EQUAL(several(n, no_limits).to_string(), sequence.compute(n, no_limits).to_string()); };
        for (ll n : {0, 1, 2, 2, 7, 90, 91, 101, 112, 40, 41, 0, 3}) check(n);  // on, the same again, far on, and back
        // what a limit stops must not change the next terms
        double time = 0;
        Limits none_left([&] { return time += 1000; }, 0, 1000000);
        try {
            several(500, none_left);
            CHECK(false);
        }
        catch (const EvalError &error) {
            CHECK(error.kind == Failure::Time);
        }
        for (ll n : {41, 42, 43}) check(n);
    }
}

static void test_large_values() {
    CHECK_EQUAL(value(40, "1000000"), "15485863");
    CHECK_EQUAL(value(40, "100000000"), "2038074743");
    CHECK_EQUAL(value(720, "1000000000"), "50847534");
    CHECK_EQUAL(value(720, "100000000000"), "4118054813");
    for (ll n : {100001, 123456, 999999, 5000000})  // the two sides of the estimate, checked against each other
        CHECK_EQUAL(value(720, value(40, std::to_string(n))), std::to_string(n));
    CHECK_EQUAL(value(10, "1000000007"), "1000000006");
    CHECK_EQUAL(value(10, "9223372036854775807"), "7713001620195508224");  // 7^2 73 127 337 92737 649657
    CHECK_EQUAL(value(2322, "9223372036854775807"), "119536704");
    CHECK_EQUAL(value(5, "9223372036854775807"), "96");
    CHECK_EQUAL(value(1222, "4611686018427387904"), "62");
    CHECK_EQUAL(value(203, "9223372036854775806").size(), 20u);  // larger than 64 bits
    CHECK_EQUAL(value(1221, "9223371994482243049"), "1");        // the square of the prime 3037000493
    CHECK_EQUAL(value(8683, "9223371994482243049"), "0");
    CHECK_EQUAL(value(41, "1000"), "24061467864032622473692149727991");
    CHECK_EQUAL(value(45, "1000000").size(), 208988u);
    CHECK_EQUAL(value(45, "1000000").substr(0, 12), "195328212870");
    CHECK_EQUAL(value(142, "1000").size(), 2568u);
    CHECK_EQUAL(value(108, "1000").substr(0, 12), "204610552146");
    CHECK_EQUAL(value(120, "1267650600228229401496703205375"), "100");  // 2^100 - 1
    CHECK_EQUAL(value(6577, "1267650600228229401496703205376"), "100");
    CHECK_EQUAL(value(6577, "837799"), "524");  // the longest below a million
}

static void test_limits() {
    CHECK_EQUAL(value(45, "100", 21), "354224848179261915075");
    CHECK_EQUAL(value(45, "100", 20), "too large");
    CHECK_EQUAL(value(142, "1000", 2568).size(), 2568u);
    CHECK_EQUAL(value(142, "1000", 2567), "too large");
    string huge = "1" + string(30, '0');
    for (int id : {45, 32, 142, 41, 40, 5, 108, 2110}) CHECK_EQUAL(value(id, huge), "too large");
    double time = 0;
    Limits limits([&] { return time += 1; }, 50, 1000000);
    bool stopped = false;
    try {
        compute_native(*find_native(720), Num(10000000000000LL), limits);
    }
    catch (const EvalError &error) {
        stopped = error.kind == Failure::Time;
    }
    CHECK(stopped);
}

int main() {
    test_registry();
    test_divisor_powers();
    test_linear_recurrences();
    test_generating_functions();
    test_formulas();
    test_formulas_with_earlier_terms();
    test_rules();
    test_against_definitions();
    test_growing_sequences();
    test_lists();
    test_large_values();
    test_limits();
    return test_result();
}
