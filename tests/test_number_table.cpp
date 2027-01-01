// Tests for the searches of src/native/number_table.cpp, against direct calculations from the definitions at its top.
//
// usage: test_number_table [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <complex>
#include <map>
#include <numbers>
#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

NativeSequence search(const string &text, const string &status = "", int offset = 1) {
    return read_table_row("A000040," + to_string(offset) + ",number," + status + ",,,\"" + text + "\"");
}

// the list, and a few terms alone
void check(const string &text, const vector<Num> &expected, const string &status = "") {
    CHECK(expected.size() > 5);
    if (expected.empty()) return;
    const NativeSequence sequence = search(text, status);
    const vector<Num> listed = sequence.list((ll)expected.size(), no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
        if (listed[i] != expected[i]) {
            cerr << text << " at n = " << i + 1 << "\n";
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
            break;
        }
    for (size_t i = expected.size(); i > 0; i /= 3)
        CHECK_EQUAL(compute_native(sequence, (ll)i, no_limits).to_string(), expected[i - 1].to_string());
}

// the numbers from "first" to a bound that fit
void check_numbers(const string &text, ll first, ll bound, const function<bool(ll k)> &fits) {
    vector<Num> expected;
    for (ll k = first; k <= bound; k++)
        if (fits(k)) expected.push_back(k);
    check(text, expected);
}

bool prime(ll n) {
    if (n < 2) return false;
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return true;
}

ll phi(ll n) {
    ll count = 0;
    for (ll k = 1; k <= n; k++) count += gcd(k, n) == 1;
    return count;
}

ll digit_sum(ll n) { return n ? digit_sum(n / 10) + n % 10 : 0; }

set<ll> digits_of(ll n, ll base) {
    set<ll> digits;
    do digits.insert(n % base);
    while (n /= base);
    return digits;
}

// In how many ways each number up to a bound is a sum of terms, by trying all of them. The terms increase.
vector<ll> ways_to_add(const vector<ll> &terms, int count, bool distinct, ll bound) {
    vector<ll> ways((size_t)bound + 1);
    const auto choose = [&](const auto &self, int left, size_t from, ll sum) -> void {
        if (left == 0) {
            ways[(size_t)sum]++;
            return;
        }
        for (size_t i = from; i < terms.size() && sum + terms[i] <= bound; i++) self(self, left - 1, distinct ? i + 1 : i, sum + terms[i]);
    };
    choose(choose, count, 0, 0);
    return ways;
}

vector<ll> powers(ll first, int exponent, ll bound) {
    vector<ll> terms;
    for (ll n = first; power(n, exponent) <= bound; n++) terms.push_back(power(n, exponent));
    return terms;
}

void test_formulas() {
    vector<ll> phis(3003);
    for (ll k = 1; k < 3003; k++) phis[(size_t)k] = phi(k);
    check_numbers("numbers 1; if A000010(k)=A000010(k+2)", 1, 3000, [&](ll k) { return phis[(size_t)k] == phis[(size_t)k + 2]; });
    check_numbers("numbers 0; if digitsum(k,10)=7", 0, 100000, [](ll k) { return digit_sum(k) == 7; });
    check_numbers("numbers 5; if k%3=1; if k%5<>2", 5, 70000, [](ll k) { return k % 3 == 1 && k % 5 != 2; });
    check_numbers("numbers 1; if k/6", 1, 100, [](ll) { return true; });              // a fraction isn't 0
    check_numbers("numbers 1; if F(k)%5=0", 1, 300, [](ll k) { return k % 5 == 0; });  // one at a time
}

void test_places() {
    vector<Num> expected;
    for (ll n = 0; n <= 3000; n++)
        if (n % 4 == 1) expected.push_back(n * n + n);
    check("values 0 n*(n+1); if n%4=1", expected);
    for (Num &value : expected) value = value * 3;
    check("values 0 n*(n+1); if n%4=1; give 3*k", expected);
    check("values 0 n*(n+1); if n%4=1; give 3*n^2+3*n", expected);
}

void test_primes() {
    check_numbers("numbers 1; prime k^2+k+41", 1, 3000, [](ll k) { return prime(k * k + k + 41); });
    check_numbers("numbers 0; prime 6*k-1; prime 6*k+1", 0, 20000, [](ll k) { return prime(6 * k - 1) && prime(6 * k + 1); });
    check_numbers("numbers 1; composite 2*k+1", 1, 20000, [](ll k) { return !prime(2 * k + 1); });
    check_numbers("numbers 1; prime k/digitsum(k,10)", 1, 20000, [](ll k) { return k % digit_sum(k) == 0 && prime(k / digit_sum(k)); });
    // above 64 bits: exponents of Mersenne primes
    const vector<Num> exponents{2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607};
    check("numbers 1; prime 2^k-1", exponents, "unproven");
    check("numbers 1; prime 2^k-1", exponents);
    // proofs wait until all conditions fit: 2^521 - 1 is prime, but 525 isn't
    const vector<Num> before_primes{3, 7, 13, 19, 127};
    CHECK(search("numbers 1; prime 2^k-1; prime k+4").list(5, no_limits) == before_primes);
    // the other k up to 300, where a proof has to say that 2^89 - 1, 2^107 - 1 and 2^127 - 1 are prime
    check_numbers("numbers 2; composite 2^k-1", 2, 300, [&](ll k) { return !count(exponents.begin(), exponents.end(), Num(k)); });
}

void test_digits() {
    for (const auto &[text, base, wanted] : vector<tuple<string, ll, set<ll>>>{
             {"10 1 2 3 5 7", 10, {1, 2, 3, 5, 7}}, {"10 0 4", 10, {0, 4}}, {"3 0 2", 3, {0, 2}}, {"2 1", 2, {1}}, {"7 0 1 2 3 4 5 6", 7, {0, 1, 2, 3, 4, 5, 6}}}) {
        const auto only = [base = base, wanted = wanted](ll k) {
            const set<ll> digits = digits_of(k, base);
            return includes(wanted.begin(), wanted.end(), digits.begin(), digits.end());
        };
        const auto some = [base = base, wanted = wanted](ll k) {
            for (ll digit : digits_of(k, base))
                if (wanted.count(digit)) return true;
            return false;
        };
        check_numbers("digits " + text, 0, 100000, only);
        check_numbers("anydigit " + text, 0, 100000, some);
        if (wanted.size() > 1) check_numbers("digits " + text + "; if k%7<3", 0, 100000, [&](ll k) { return only(k) && k % 7 < 3; });
    }
}

void test_large_places() {
    CHECK_EQUAL(compute_native(search("digits 3 0 1"), 1024 + 1, no_limits).to_string(), to_string(power(3, 10)));
    CHECK_EQUAL(compute_native(search("digits 10 1 2"), 6, no_limits).to_string(), to_string(22));
    // up to 10^17, 9^17 numbers have no 0, and 0 itself has one
    ll without = 0;
    for (int digits = 1; digits <= 15; digits++) without += power(9, digits);
    CHECK_EQUAL(compute_native(search("anydigit 10 0"), power(10, 15) - without + 1, no_limits).to_string(), to_string(power(10, 15)));
}

void test_sums() {
    constexpr ll BOUND = 30000;
    for (int exponent : {2, 3})
        for (int count : {2, 3, 4})
            for (ll first : {0, 1})
                for (bool distinct : {false, true}) {
                    const ll bound = exponent == 2 && count == 4 ? 5000 : BOUND;
                    const vector<ll> ways = ways_to_add(powers(first, exponent, bound), count, distinct, bound);
                    const string rule = to_string(count) + (distinct ? " distinct " : " any "), terms = " " + to_string(first) + " n^" + to_string(exponent);
                    for (const auto &[text, least, most] : vector<tuple<string, ll, ll>>{{"1 -", 1, LLONG_MAX}, {"2 -", 2, LLONG_MAX}, {"1 1", 1, 1}, {"2 3", 2, 3}}) {
                        const auto fits = [&, least = least, most = most](ll k) { return ways[(size_t)k] >= least && ways[(size_t)k] <= most; };
                        ll all = 0;
                        for (ll k = 0; k <= bound; k++) all += fits(k);
                        if (all < 6 || all > bound - 5) continue;  // such as all numbers, which are sums of four squares
                        check_numbers("sums " + rule + text + terms, 0, bound, fits);
                        check_numbers("numbers 0; sums " + rule + text + terms, 0, bound, fits);
                        check_numbers("numbers 0; nosums " + rule + text + terms, 0, bound, [&](ll k) { return !fits(k); });
                    }
                }
}

void test_sums_among_other_numbers() {
    const vector<ll> two = ways_to_add(powers(1, 2, 1000000), 2, false, 1000000), three = ways_to_add(powers(1, 2, 40000), 3, false, 40000);
    vector<Num> squares;
    for (ll n = 1; n <= 1000; n++)
        if (!two[(size_t)(n * n)]) squares.push_back(n * n);
    check("values 1 n^2; nosums 2 any 1 - 1 n^2", squares);
    const vector<ll> with_0 = ways_to_add(powers(0, 2, 40000), 2, false, 40000);
    check_numbers("sums 2 any 1 - 0 n^2; nosums 3 any 1 - 1 n^2", 0, 40000, [&](ll k) { return with_0[(size_t)k] && !three[(size_t)k]; });
    // up to 10^9, with windows that have to get larger: Hardy and Ramanujan's taxicab numbers
    map<ll, int> cubes;
    for (ll a = 1; a <= 1000; a++)
        for (ll b = a; b <= 1000 && a * a * a + b * b * b <= 1000000000; b++) cubes[a * a * a + b * b * b]++;
    vector<Num> taxicab;
    for (const auto &[value, ways] : cubes)
        if (ways > 1) taxicab.push_back(value);
    check("sums 2 any 2 - 1 n^3", taxicab);
}

void test_names() {
    const vector<string> small{"zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve", "thirteen",
                               "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen"},
        tens{"", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety"};
    const auto name = [&](const auto &self, ll k) -> string {
        if (k >= 1000000) return self(self, k / 1000000) + " million";
        if (k >= 1000) return self(self, k / 1000) + " thousand";
        if (k >= 100) return small[(size_t)(k / 100)] + " hundred";
        return k < 20 ? small[(size_t)k] : tens[(size_t)(k / 10)];
    };
    for (const string letters : {"aeiou", "f", "t", "z o", "n"})
        check_numbers("numbers 0; spelled begins " + letters, 0, letters == "z o" ? 99999 : 1200000,
                      [&](ll k) { return letters.find(name(name, k)[0]) != string::npos; });
}

// Searches of number_searches.py that don't follow directly from the name of the entry
void test_other_forms_of_definitions() {
    // A001074: a sum of cube roots of 1 and other roots isn't 0
    check_numbers("numbers 1; if prodprimes(k,or(p%3=1,e%3<>1))", 1, 2000, [](ll m) {
        complex<double> sum = 0;
        for (ll k = 0; k < m; k++) sum += polar(1.0, 2 * numbers::pi * (double)(k * k % m * k % m) / (double)m);
        return abs(sum) > 1e-6;
    });
    // A000379: how many ones there are in the binary exponents together
    check_numbers("numbers 1; if sumprimes(k,digitsum(e,2))%2=0", 1, 20000, [](ll k) {
        int ones = 0;
        for (ll p = 2; k > 1; p++) {
            unsigned e = 0;
            for (; k % p == 0; k /= p) e++;
            ones += popcount(e);
        }
        return ones % 2 == 0;
    });
    // A001682: 3^k, 3^(k+1) and 3^(k+2) have the same number of digits
    vector<size_t> digits;
    BigInt value = 1;
    for (int k = 0; k <= 1502; k++, value = value * BigInt(3)) digits.push_back(value.to_string().size());
    check_numbers("numbers 0; if if(k=0,1,floor((k+2)*log(3)/log(10))=floor(k*log(3)/log(10)))", 0, 1500,
                  [&](ll k) { return digits[(size_t)k] == digits[(size_t)k + 2]; });
    // A001284: k = m j with m < j < 2m
    check_numbers("numbers 1; if sumdiv(j,k,and(j*j<k,2*j*j>k))", 1, 5000, [](ll k) {
        for (ll m = 1; m * m < k; m++)
            if (k % m == 0 && k / m < 2 * m) return true;
        return false;
    });
    // A000548: the squares that aren't the sum of two squares above 0
    const vector<ll> two = ways_to_add(powers(1, 2, 1000000), 2, false, 1000000);
    vector<Num> squares;
    for (ll n = 1; n <= 1000; n++)
        if (!two[(size_t)(n * n)]) squares.push_back(n * n);
    check("numbers 1; if prodprimes(k,p%4<>1); give k^2", squares);
}

void test_records() {
    // a value as a fraction, so that nothing is rounded
    const auto check_records = [](const string &text, bool low, ll bound, const function<bool(ll k)> &fits, const function<pair<ll, ll>(ll k)> &value) {
        vector<Num> expected;
        pair<ll, ll> best;
        for (ll k = 1; k <= bound; k++) {
            if (!fits(k)) continue;
            const auto [top, bottom] = value(k);
            if (!expected.empty() && (low ? top * best.second >= best.first * bottom : top * best.second <= best.first * bottom)) continue;
            best = {top, bottom};
            expected.push_back(k);
        }
        check(text, expected);
    };
    const auto divisors = [](ll k, int power) {
        ll sum = 0;
        for (ll d = 1; d <= k; d++)
            if (k % d == 0) sum += power ? d : 1;
        return sum;
    };
    const auto any = [](ll) { return true; };
    check_records("numbers 1; record A000005(k)", false, 5100, any, [&](ll k) { return pair{divisors(k, 0), 1LL}; });
    check_records("numbers 1; record A000203(k)/k", false, 2600, any, [&](ll k) { return pair{divisors(k, 1), k}; });
    check_records("numbers 1; if k%2=1; record A000203(k)", false, 500, [](ll k) { return k % 2 == 1; }, [&](ll k) { return pair{divisors(k, 1), 1LL}; });
    check_records("numbers 1; lowrecord A000010(k)/k", true, 2400, any, [](ll k) { return pair{phi(k), k}; });
    // a condition that is only tested for one number at a time, and a value without a column
    check_records("numbers 1; if sumdiv(j,k,1)%4=0; record sumdiv(j,k,j)", false, 700, [&](ll k) { return divisors(k, 0) % 4 == 0; },
                  [&](ll k) { return pair{divisors(k, 1), 1LL}; });
    const NativeSequence values = search("numbers 1; record A000005(k); give A000005(k)");
    CHECK(values.list(8, no_limits) == (vector<Num>{1, 2, 3, 4, 6, 8, 9, 10}));
}

void test_powers_and_smooth_numbers() {
    // the slow way: try all numbers
    const auto check_all = [](const string &text, ll bound, const function<bool(ll k)> &fits) {
        vector<Num> expected;
        for (ll k = 1; k <= bound; k++)
            if (fits(k)) expected.push_back(k);
        check(text, expected);
    };
    const auto is_power = [](ll k, ll least) {
        for (ll r = 2; r * r <= k; r++) {
            ll power = r, m = 1;
            while (power < k) power *= r, m++;
            if (power == k && m >= least) return true;
        }
        return k == 1;
    };
    const auto largest_prime = [](ll k) {
        ll largest = 1;
        for (ll p = 2; k > 1; p++)
            while (k % p == 0) k /= p, largest = p;
        return largest;
    };
    check_all("powers 2", 200000, [&](ll k) { return is_power(k, 2); });
    check_all("powers 3", 200000, [&](ll k) { return is_power(k, 3); });
    check_all("powers 5; if k%2=0", 200000, [&](ll k) { return k % 2 == 0 && is_power(k, 5); });
    check_all("powerful", 200000, [](ll k) {
        for (ll p = 2; k > 1; p++) {
            ll e = 0;
            while (k % p == 0) k /= p, e++;
            if (e == 1) return false;
            if (p * p > k && k > 1) return false;
        }
        return true;
    });
    for (ll p : {2, 3, 7, 23}) check_all("smooth " + to_string(p), 20000, [&](ll k) { return largest_prime(k) <= p; });
    check_all("smooth 6; if n>3", 9000, [&](ll k) { return k > 3 && largest_prime(k) <= 5; });

    // far out, where they come in many blocks: a(n) are the squares, except that cubes and others can come between them
    const vector<Num> powers = search("powers 2").list(60000, no_limits);
    CHECK(is_sorted(powers.begin(), powers.end()) && adjacent_find(powers.begin(), powers.end()) == powers.end());
    set<Num> expected{1};
    for (Num r = 2; r * r <= powers.back(); r = r + 1)
        for (Num power = r * r; power <= powers.back(); power = power * r) expected.insert(power);
    CHECK(vector<Num>(expected.begin(), expected.end()) == powers);
    const vector<Num> smooth = search("smooth 3").list(1100, no_limits);
    expected.clear();
    for (Num a = 1; a <= smooth.back(); a = a * 2)
        for (Num b = a; b <= smooth.back(); b = b * 3) expected.insert(b);
    CHECK(vector<Num>(expected.begin(), expected.end()) == smooth);
    check_error([] { search("smooth 2").list(100, no_limits); }, "above 4 * 10^18");
}

void test_mistakes() {
    for (const char *text : {"powers", "powers 1", "powers 61", "powerful 2", "smooth 1", "smooth 101", "smooth 2 3",
                             "numbers", "numbers -1", "number 1", "numbers 1; if", "numbers 1; unknown 5", "digits 10", "digits 10 0", "digits 10 10",
                             "digits 1 0", "values n^2", "sums 1 any 1 - 0 n^2", "sums 2 some 1 - 0 n^2", "sums 2 any 0 - 0 n^2", "sums 2 any 3 2 0 n^2",
                             "sums 2 any 1000 - 0 n^2", "numbers 1; give k; if k", "numbers 1; last 0", "numbers 1; spelled ends y", "numbers 1; record", "numbers 1; record k; if k"})
        check_error([&] { search(text); }, "");
    check_error([&] { search("numbers 1", "conjecture"); }, "");
    check_error([&] { search("values 1 10-n").list(3, no_limits); }, "");  // it doesn't increase
    check_error([&] { search("sums 2 any 1 - 0 5").list(3, no_limits); }, "");
    check_error([&] { search("numbers 1; if k%3=1; give k/2").list(3, no_limits); }, "");  // not a whole number
    check_error([&] { search("values 1 n^20").list(20, no_limits); }, "");
}

}  // namespace

int main(int argc, char **argv) {
    return run_part({test_formulas, test_places, test_primes, test_digits, test_large_places, test_sums, test_sums_among_other_numbers, test_names,
                     test_other_forms_of_definitions, test_records, test_powers_and_smooth_numbers,
                     test_mistakes},
                    argc, argv);
}
