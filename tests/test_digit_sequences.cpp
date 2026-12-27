// The sequences of DF-1, against direct calculations from their definitions, further than the OEIS entries go, or
// against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_digit_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

using i128 = __int128;

namespace {

// ---- plain helpers ----

string text(const BigInt &x) { return x.to_string(); }

string backward(string s) {
    reverse(s.begin(), s.end());
    const size_t first = s.find_first_not_of('0');
    return first == string::npos ? "0" : s.substr(first);
}

ll digit_total(const string &s) {
    ll total = 0;
    for (char c : s) total += c - '0';
    return total;
}

BigInt power_of(ll base, ll exponent) {
    BigInt result = 1;
    for (ll i = 0; i < exponent; i++) result *= base;
    return result;
}

// x in a base up to 10, by repeated division
string in_base(BigInt x, ll base) {
    if (x.is_zero()) return "0";
    string digits;
    while (!x.is_zero()) digits += char('0' + x.mod_small(base)), x /= base;
    reverse(digits.begin(), digits.end());
    return digits;
}

// the digits of x in binary, the highest first
string binary(ll x) {
    string bits;
    for (; x > 0; x /= 2) bits += char('0' + x % 2);
    reverse(bits.begin(), bits.end());
    return bits.empty() ? "0" : bits;
}

// the terms are the digits of a string, from the first one
void check_stream(int id, const string &digits, size_t count) {
    vector<Num> expected;
    for (size_t i = 0; i < count; i++) expected.push_back(digits.at(i) - '0');
    check_terms(id, expected);
}

// For a long list, where each term alone computes the list again: the list, and a few terms alone
void check_list(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
        if (listed[i] != expected[i]) {
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
            break;
        }
    for (size_t i = 0; i < expected.size(); i += expected.size() / 5 + 1)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i).to_string(), expected[i].to_string());
}

// ---- digit sums and reversals of other sequences ----

void check_sum_and_backward(int sum_id, int backward_id, const function<BigInt(ll n)> &source, ll last) {
    if (sum_id) check_function(sum_id, last, [&](ll n) -> Num { return digit_total(text(source(n))); });
    if (backward_id) check_function(backward_id, last, [&](ll n) -> Num { return Num(backward(text(source(n)))); });
}

void test_polynomials() {
    const ll LAST = 3000;
    check_sum_and_backward(4092, 4093, [](ll n) { return BigInt(2 * n); }, LAST);
    check_sum_and_backward(4155, 4156, [](ll n) { return BigInt(2 * n + 1); }, LAST);
    check_sum_and_backward(4157, 4158, [](ll n) { return BigInt(n * (n + 1) / 2); }, LAST);
    check_sum_and_backward(4160, 4161, [](ll n) { return BigInt(n * (n + 1) * (n + 2) / 6); }, LAST);
    check_sum_and_backward(4162, 4163, [](ll n) { return BigInt(n * (3 * n - 1) / 2); }, LAST);
    check_sum_and_backward(4159, 2942, [](ll n) { return power_of(n, 2); }, LAST);
    check_sum_and_backward(4164, 4165, [](ll n) { return power_of(n, 3); }, LAST);
    const vector<pair<int, ll>> powers{{2108, 4}, {2118, 5}, {2138, 6}, {2140, 7}, {2232, 8}, {2239, 9}, {2241, 10}};
    for (auto [id, k] : powers) check_sum_and_backward(0, id, [k](ll n) { return power_of(n, k); }, LAST);
    // far out, where n^k doesn't fit in 64 bits
    for (ll n : {999999999989LL, 123456789012LL}) {
        CHECK_EQUAL(term(2241, n).to_string(), backward(text(power_of(n, 10))));
        CHECK_EQUAL(term(4164, n).small(), digit_total(text(power_of(n, 3))));
        CHECK_EQUAL(term(4161, n).to_string(), backward(text(BigInt(n) * (n + 1) * (n + 2) / 6)));
    }
}

void test_exponential_sources() {
    const ll LAST = 2000;
    vector<BigInt> powers{1}, fibonacci{0, 1}, factorials{1}, catalan{1};
    for (ll k = 1; k <= LAST + 1; k++) {
        powers.push_back(powers.back() * 2);
        fibonacci.push_back(fibonacci[k] + fibonacci[k - 1]);
        factorials.push_back(factorials.back() * k);
        catalan.push_back(catalan.back() * (2 * (2 * k - 1)) / (k + 1));
    }
    check_sum_and_backward(1370, 4094, [&](ll n) { return powers[n]; }, LAST);
    check_sum_and_backward(4090, 4091, [&](ll n) { return fibonacci[n]; }, LAST);
    check_sum_and_backward(4152, 4153, [&](ll n) { return factorials[n]; }, LAST);
    check_sum_and_backward(4095, 4096, [&](ll n) { return catalan[n]; }, LAST);
    check_function(4154, LAST, [&](ll n) -> Num {
        string s = text(factorials[n]);
        while (s.size() > 1 && s.back() == '0') s.pop_back();
        return Num(s);
    });
    check_function(1048, 500, [&](ll n) -> Num { return factorials[n] + factorials[n - 1]; });
    check_function(1344, 500, [&](ll n) -> Num {
        if (n == -1) return 2;
        return factorials[n] + factorials[n + 1] * 2 + factorials[n + 2];
    });
}

// Bell numbers with B(n + 1) = the sum of binomial(n, k) B(k), a second method
void test_bell() {
    const ll LAST = 400;
    vector<BigInt> bell{1};
    for (ll n = 0; n < LAST; n++) {
        vector<BigInt> row = pascal_row((int)n);
        BigInt sum = 0;
        for (ll k = 0; k <= n; k++) sum += row[k] * bell[k];
        bell.push_back(sum);
    }
    vector<Num> sums, backward_bell;
    for (const BigInt &b : bell) sums.push_back(digit_total(text(b))), backward_bell.push_back(Num(backward(text(b))));
    check_list(4097, sums);
    check_list(4098, backward_bell);
}

// The Euler up/down numbers with Seidel's boustrophedon, a second method
void test_euler() {
    const ll LAST = 450;
    vector<BigInt> euler{1}, row{1};
    for (ll n = 1; n <= LAST; n++) {
        vector<BigInt> next{0};
        for (ll k = 0; k < n; k++) next.push_back(next.back() + row[n - 1 - k]);
        row = next;
        euler.push_back(row.back());
    }
    check_sum_and_backward(0, 4150, [&](ll n) { return euler[n]; }, LAST);
}

void test_totient() {
    check_function(4085, 5000, [](ll n) -> Num {
        ll phi = 0;
        for (ll k = 1; k <= n; k++) phi += gcd(k, n) == 1;
        return digit_total(std::to_string(phi));
    });
}

// ---- single numbers ----

void test_digits_of_n() {
    const ll LAST = 200000;
    auto first_digit = [](BigInt x) {
        while (x >= BigInt(10)) x /= 10;
        return Num(x);
    };
    check_function(30, LAST, [&](ll n) { return first_digit(n); });
    check_function(2993, LAST, [&](ll n) { return first_digit(power_of(n, 2)); });
    check_function(2994, LAST, [&](ll n) { return first_digit(power_of(n, 3)); });
    check_function(1613, LAST, [](ll n) -> Num {
        ll result = 0, place = 1;  // keeps the even digits, from the lowest one
        for (ll m = n; m > 0; m /= 10)
            if (m % 2 == 0) result += m % 10 * place, place *= 10;
        return result;
    });
    check_function(3132, LAST, [](ll n) -> Num {
        ll sum = 0;
        for (ll m = n; m > 0; m /= 10) sum += (m % 10) * (m % 10);
        return sum;
    });
    check_function(4151, LAST, [](ll n) -> Num {
        while (n % 10 == 0) n /= 10;
        return n;
    });
    check_function(1703, 20000, [](ll n) { return Num(std::to_string(n) + std::to_string(n + 1) + std::to_string(n + 2)); });
    check_function(1704, 20000, [](ll n) { return Num(std::to_string(n) + std::to_string(n + 1)); });
    check_function(422, 400, [](ll n) {
        string s;
        for (ll k = n; k >= 1; k--) s += std::to_string(k);
        return Num(s);
    });
    check_function(461, 400, [](ll n) {
        BigInt result = 0, shift = power_of(10, (ll)std::to_string(n).size());
        for (ll k = 0; k < n; k++) result = result * shift + BigInt(n);
        return Num(result);
    });
    check_function(3590, 150, [](ll n) {
        string s;
        for (const BigInt &entry : pascal_row((int)n)) s += text(entry);
        return Num(s);
    });
}

void test_bases() {
    const ll LAST = 5000;
    check_function(468, 600, [](ll n) { return Num(in_base(power_of(10, n), 8)); });
    check_function(866, 600, [](ll n) { return Num(in_base(power_of(2, n), 5)); });
    check_function(1357, 600, [](ll n) { return Num(in_base(power_of(2, n), 9)); });
    check_function(1738, LAST, [](ll n) { return Num(in_base(power_of(n, 2), 3)); });
    // the numbers whose base-4 digits are 0 and 1, and those with only runs of even length in binary
    check_search(695, 0, 1 << 20, [](ll n) {
        for (; n > 0; n /= 4)
            if (n % 4 > 1) return false;
        return true;
    });
    check_search(1196, 0, 1 << 20, [](ll n) {
        const string bits = binary(n);
        for (size_t i = 0; i < bits.size();) {
            size_t j = i;
            while (j < bits.size() && bits[j] == bits[i]) j++;
            if ((j - i) % 2 && n) return false;
            i = j;
        }
        return true;
    });
    // Szekeres: the greedy sequence without three terms in an arithmetic progression, the second definition
    vector<Num> szekeres{1, 2};
    set<ll> taken{1, 2};
    for (ll k = 3; szekeres.size() < 1500; k++) {
        bool progression = false;
        for (ll b : taken)
            if (2 * b - k >= 1 && taken.count(2 * b - k)) progression = true;
        if (!progression) szekeres.push_back(k), taken.insert(k);
    }
    check_terms(3278, szekeres);
    check_function(3602, LAST, [](ll n) -> Num {
        for (ll m = 0;; m++)
            for (ll k = 1; (2 * k - 1) << m <= n; k++)
                if (((2 * k - 1) << m) == n) return k;
    });
    // the greedy algorithm with the cubes, writing the digits from the lowest one
    check_function(433, 30000, [](ll n) -> Num {
        ll k = 1;
        while ((k + 1) * (k + 1) * (k + 1) <= n) k++;
        map<ll, ll> times;
        for (ll rest = n; rest > 0;) {
            ll c = 1;
            while ((c + 1) * (c + 1) * (c + 1) <= rest) c++;
            times[c]++, rest -= c * c * c;
        }
        if (n == 0) return 0;
        string s;
        for (ll c = k; c >= 1; c--) s += char('0' + times[c]);
        return Num(s);
    });
    ll ones = 0;
    check_function(788, 100000, [&](ll n) -> Num { return ones += __builtin_popcountll(n); });
}

// ---- digits of lists of numbers ----

void test_streams() {
    string powers, squares, ruler, repeating, binaries;
    for (BigInt x = 1; powers.size() < 60000; x *= 2) powers += text(x);
    check_stream(455, powers, 60000);
    for (ll k = 1; squares.size() < 300000; k++) squares += std::to_string(k * k);
    check_stream(1191, squares, 300000);
    for (ll label = 0; ruler.size() < 300000; label += (ll)std::to_string(label).size()) ruler += std::to_string(label);
    check_stream(1073, ruler, 300000);
    while (repeating.size() < 2000 * 2001 / 2) repeating += "12345678910";
    check_function(1369, 2000, [&](ll n) {
        const string block = repeating.substr(n * (n - 1) / 2, n);
        return Num(block);
    });
    for (ll k = 0; binaries.size() < 500000; k++) binaries += binary(k);
    vector<Num> zeros;
    for (size_t i = 0; i < binaries.size(); i++)
        if (binaries[i] == '0') zeros.push_back((ll)i);
    check_terms(3607, zeros);
}

// ---- numbers with some digits ----

void test_sets() {
    check_search(787, 0, 2000000, [](ll n) {
        const string s = std::to_string(n);
        string turned;
        for (auto c = s.rbegin(); c != s.rend(); ++c) {
            if (string("01689").find(*c) == string::npos) return false;
            turned += *c == '6' ? '9' : *c == '9' ? '6' : *c;
        }
        return turned == s;
    });
    auto has_loop = [](ll n) { return std::to_string(n).find_first_of("0689") != string::npos; };
    check_search(1729, 1, 1000000, [&](ll n) { return !has_loop(n); });
    check_search(1746, 0, 1000000, has_loop);
    // the numbers of zeros at the end of m! for m up to a bound, and those that are missing
    set<ll> ends;
    for (ll m = 0; m <= 1000000; m++) {
        ll z = 0;
        for (ll q = m; q > 0; q /= 5) z += q / 5;
        ends.insert(z);
    }
    vector<Num> missing;
    for (ll z = 0; z < 200000; z++)
        if (!ends.count(z)) missing.push_back(z);
    check_terms(966, missing);
}

// ---- periods of fractions, by long division ----

// the period of 1/m in decimal, from the remainders: where one comes back, for m coprime to 10
ll period_by_division(ll m) {
    ll remainder = 1 % m, length = 0;
    do remainder = remainder * 10 % m, length++;
    while (remainder != 1 % m);
    return length;
}

void test_periods() {
    vector<Num> periods;
    for (ll m = 1; periods.size() < 5000; m++)
        if (gcd(m, 10LL) == 1) periods.push_back(period_by_division(m));
    check_terms(2329, periods);
    // 1/n! has the period of 1/m, where m is n! without 2 and 5; up to n = 22 the period is short enough to count
    check_function(976, 22, [](ll n) -> Num {
        i128 m = 1;
        for (ll k = 2; k <= n; k++) {
            ll f = k;
            while (f % 2 == 0) f /= 2;
            while (f % 5 == 0) f /= 5;
            m *= f;
        }
        if (n < 3) return 0;
        i128 remainder = 10 % m;
        ll length = 1;
        for (; remainder != 1; length++) remainder = remainder * 10 % m;
        return length;
    });
    // the period of 1/p by long division, from its first digit that isn't 0
    vector<Num> cyclic{0};
    for (ll p = 3; cyclic.size() < 120; p++) {
        if (!prime(p) || p == 5 || period_by_division(p) != p - 1) continue;
        string digits;
        for (ll r = 1, i = 0; i < p - 1; i++) digits += char('0' + r * 10 / p), r = r * 10 % p;
        const size_t first = digits.find_first_not_of('0');
        cyclic.push_back(Num(digits.substr(first) + digits.substr(0, first)));
    }
    check_terms(4042, cyclic);
}

// ---- square roots, digit by digit as by hand ----

// the digits of sqrt(n) after the point, by the method by hand
string sqrt_places(ll n, ll places) {
    BigInt root = (ll)sqrt((double)n), rest = BigInt(n) - root * root;
    while (rest.sign < 0) root -= BigInt(1), rest = BigInt(n) - root * root;
    while (rest >= root * 2 + BigInt(1)) rest -= root * 2 + BigInt(1), root += BigInt(1);
    string digits;
    for (ll i = 0; i < places; i++) {
        rest *= 100;
        ll d = 9;
        while ((root * 20 + BigInt(d)) * d > rest) d--;
        rest -= (root * 20 + BigInt(d)) * d;
        root = root * 10 + BigInt(d);
        digits += char('0' + d);
    }
    return digits;
}

void test_square_roots() {
    check_function(1165, 20000, [](ll n) -> Num {
        const string digits = sqrt_places(n, 40);
        return (ll)digits.find_first_of("02468") + 1;
    });
    check_function(3076, 350, [](ll n) -> Num { return n == 0 ? 0 : sqrt_places(n, n)[n - 1] - '0'; });
}

// ---- iterations ----

string look_and_say(const string &s, int base) {
    string result;
    for (size_t i = 0; i < s.size();) {
        size_t j = i;
        while (j < s.size() && s[j] == s[i]) j++;
        result += in_base(BigInt((ll)(j - i)), base) + s[i];
        i = j;
    }
    return result;
}

void check_iteration(int id, ll first, ll last, string start, const function<string(const string &, ll)> &step) {
    vector<Num> expected;
    for (ll k = first; k <= last; k++) expected.push_back(Num(start)), start = step(start, k);
    check_list(id, expected);
}

void test_look_and_say() {
    for (auto [id, seed] : vector<pair<int, string>>{
             {1140, "4"}, {1141, "5"}, {1143, "6"}, {1145, "7"}, {1151, "8"}, {1154, "9"}, {1155, "0"}})
        check_iteration(id, 1, 40, seed, [](const string &s, ll) { return look_and_say(s, 10); });
    check_iteration(1387, 1, 28, "1", [](const string &s, ll) { return look_and_say(s, 2); });
    check_iteration(1391, 1, 28, "10", [](const string &s, ll) { return look_and_say(s, 2); });
    check_iteration(1388, 1, 36, "1", [](const string &s, ll) { return look_and_say(s, 3); });
    check_iteration(1389, 1, 36, "2", [](const string &s, ll) { return look_and_say(s, 3); });
    // the entry of A001140: those with seeds 4 to 9 and 0 only differ in the last digit
    for (int id : {1141, 1143, 1145, 1151, 1154})
        for (ll n = 1; n <= 49; n++) {
            const string a = term(id, n).to_string(), b = term(1155, n).to_string();
            CHECK(a.substr(0, a.size() - 1) == b.substr(0, b.size() - 1));
        }
}

void test_other_iterations() {
    check_iteration(1098, 1, 9, "1", [](const string &s, ll) { return in_base(BigInt(s) * 2, 2); });
    check_iteration(1128, 1, 14, "2", [](const string &s, ll) { return text(BigInt(s) * BigInt(backward(s))); });
    check_iteration(4071, 0, 8, "1", [](const string &s, ll) {
        string t;
        for (char c : s)
            for (char d = '1'; d <= c; d++) t += d;
        return text(BigInt(t) + BigInt(1));
    });
    check_iteration(4073, 1, 9, "1", [](const string &s, ll k) {
        string t;
        for (char c : s)
            for (char d = '1'; d <= c; d++) t += d;
        return t + std::to_string(k + 1);
    });
    vector<Num> iccanobif{0, 1};
    for (ll n = 2; n <= 3000; n++)
        iccanobif.push_back(Num(BigInt(backward(iccanobif[n - 1].to_string())) +
                                BigInt(backward(iccanobif[n - 2].to_string()))));
    check_list(1129, iccanobif);
    check_iteration(4000, 1, 2000, "1", [](const string &s, ll) {
        string sum = text(BigInt(s) + BigInt(backward(s)));
        sort(sum.begin(), sum.end());
        return text(BigInt(sum));
    });
    // far out, the closed forms in the entry of A004000 (Jianing Song)
    for (ll n : {1001LL, 2001LL, 5000LL}) {
        const BigInt odd = (BigInt(37) * power_of(10, n - 3) + BigInt(3332)) / 3,
                     even = (BigInt(167) * power_of(10, n - 3) + BigInt(3331)) / 3;
        CHECK_EQUAL(term(4000, 2 * n - 1).to_string(), text(odd));
        CHECK_EQUAL(term(4000, 2 * n).to_string(), text(even));
    }
}

// A004065 from the binary words, as the entry says
void test_binary_predecessors() {
    const ll LAST = 1 << 14;
    vector<Num> a{1};
    for (ll m = 1; m <= LAST; m++) {
        const string bits = binary(m);
        Num sum = 0;
        for (size_t i = 0; i + 1 < bits.size(); i++)
            if (bits[i] == '1' && bits[i + 1] == '0') {
                string changed = bits;
                swap(changed[i], changed[i + 1]);
                sum = sum + a[stoll(changed, nullptr, 2)];
            }
        if (bits.back() == '1') sum = sum + a[m - 1];
        a.push_back(sum);
    }
    check_list(4065, a);
}

// the digits of e with the spigot of Sale: e = 2 + 1/2! + 1/3! + ..., digit by digit in factorial base
string digits_of_e(ll places) {
    ll terms = 10;
    for (double digits = 0; digits < places + 10; terms++) digits += log10((double)terms);
    vector<ll> rest(terms + 1, 1);
    string digits = "2";
    for (ll i = 0; i < places; i++) {
        ll carry = 0;
        for (ll k = terms; k >= 2; k--) {
            const ll x = rest[k] * 10 + carry;
            rest[k] = x % k, carry = x / k;
        }
        digits += char('0' + carry);
    }
    return digits;
}

void test_blocks_of_e() {
    const string e = digits_of_e(30000);
    vector<Num> blocks;
    string before;
    for (size_t at = 0;;) {
        size_t length = before.size() + 1;
        if (!before.empty() && e.substr(at, before.size()) > before) length = before.size();
        while (at + length < e.size() && e[at + length] == '0') length++;
        if (at + length >= e.size()) break;
        before = e.substr(at, length);
        blocks.push_back(Num(before));
        at += length;
    }
    check_list(1114, blocks);
}

// ---- words ----

// names in US English with spaces and hyphens, as in "one hundred twenty-six", built in another way
string spoken(ll n) {
    const vector<string> ones{"zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten",
                              "eleven", "twelve", "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen",
                              "nineteen"};
    const vector<string> tens{"twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety"};
    if (n < 20) return ones[n];
    if (n < 100) return tens[n / 10 - 2] + (n % 10 ? "-" + ones[n % 10] : "");
    if (n < 1000) return ones[n / 100] + " hundred" + (n % 100 ? " " + spoken(n % 100) : "");
    return spoken(n / 1000) + " thousand" + (n % 1000 ? " " + spoken(n % 1000) : "");
}

void test_names() {
    auto letters = [](const string &name) {
        string only;
        for (char c : name)
            if (isalpha((unsigned char)c)) only += c;
        return only;
    };
    vector<Num> forward, back;
    for (ll first = 0, end = 10; end <= 100000; first = end, end *= 10) {
        vector<ll> group;
        for (ll k = first; k < end; k++) group.push_back(k);
        map<string, ll> by_letters;
        for (ll k : group) by_letters[letters(spoken(k))] = k;
        group.clear();
        for (auto &[name, k] : by_letters) group.push_back(k);
        forward.insert(forward.end(), group.begin(), group.end());
        back.insert(back.end(), group.rbegin(), group.rend());
    }
    check_list(52, forward);
    check_list(1058, back);
}

// Roman numerals, written out first
void test_roman() {
    check_function(2963, 3999, [](ll n) -> Num {
        const vector<pair<ll, string>> numerals{{1000, "M"}, {900, "CM"}, {500, "D"}, {400, "CD"}, {100, "C"},
                                                {90, "XC"},  {50, "L"},   {40, "XL"},  {10, "X"},   {9, "IX"},
                                                {5, "V"},    {4, "IV"},   {1, "I"}};
        string roman;
        for (auto [value, letters] : numerals)
            for (; n >= value; n -= value) roman += letters;
        const map<char, ll> strokes{{'I', 1}, {'V', 2}, {'X', 2}, {'L', 2}, {'C', 2}, {'D', 3}, {'M', 4}};
        ll total = 0;
        for (char c : roman) total += strokes.at(c);
        return total;
    });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_polynomials,  test_exponential_sources, test_bell,
                                   test_euler,        test_totient,             test_digits_of_n,
                                   test_bases,        test_streams,             test_sets,
                                   test_periods,      test_square_roots,        test_look_and_say,
                                   test_other_iterations, test_binary_predecessors, test_blocks_of_e,
                                   test_names,        test_roman};
    return run_part(tests, argc, argv);
}
