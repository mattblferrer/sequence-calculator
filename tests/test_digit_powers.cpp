// The sequences of DF-4, against direct calculations from their definitions, further than the OEIS entries go, or against
// a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_digit_powers [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

using i128 = __int128;

namespace {

BigInt to_power(const BigInt &base, ll exponent) {
    BigInt power = 1;
    for (ll i = 0; i < exponent; i++) power *= base;
    return power;
}

bool begins_with(const Num &x, const Num &n) { return x.to_string().rfind(n.to_string(), 0) == 0; }

// for each n up to "last", the first k where the k-th number begins with n
vector<Num> first_places(ll last, ll first_n, const function<string(ll k)> &text) {
    vector<Num> places(last + 1, -1);
    ll missing = last + 1 - first_n;
    for (ll k = 0; missing > 0; k++) {
        ll beginning = 0;
        for (char c : text(k)) {
            beginning = 10 * beginning + (c - '0');
            if (beginning > last) break;
            if (beginning >= first_n && places[beginning] < Num(0)) places[beginning] = k, missing--;
        }
    }
    return vector<Num>(places.begin() + first_n, places.end());
}

// ---- the least power that begins with n ----

void test_powers_that_begin_with_n() {
    const vector<int> ids{18856, 18858, 18860, 18862, 18864, 18866, 18868, 18870};
    for (int base = 2; base <= 9; base++) {
        BigInt power = 1;
        long double first = 1;  // of the power, as a number from 1 to 10. Some k for 7 are above a million.
        check_terms(ids[base - 2], first_places(1100, 1, [&](ll k) {
                        if (k > 0) first *= base;
                        if (first >= 10) first /= 10;
                        if (k > 100) return to_string((ll)(first * 10000));
                        if (k > 0) power *= base;
                        return power.to_string();
                    }));
    }
    // later ones begin with n, and with logarithms, no smaller exponent comes close
    for (ll n : {123456, 999999, 1000000, 7654321, 12345678})
        for (int base : {2, 7}) {
            const Num k = term(ids[base - 2], n);
            const long double slope = log10l(base), from = log10l(n) - floorl(log10l(n)), size = log10l(n + 1) - log10l(n);
            auto distance = [&](ll i) {
                const long double past = i * slope - from;
                return past - floorl(past);
            };
            CHECK(distance(k.small()) < size * 1.0001L || distance(k.small()) > 1 - size * 0.0001L);
            for (ll i = 60; i < min(k.small(), 20000000LL); i++) CHECK(distance(i) > size * 0.9999L);
        }
    CHECK_EQUAL(term(18856, 1LL << 56).to_string(), "56");
}

void test_fibonacci_numbers_that_begin_with_n() {
    BigInt now = 0, next = 1;
    check_terms(20344, first_places(1100, 0, [&](ll k) {
                    if (k > 0) swap(now, next), next += now;
                    return now.to_string();
                }));
    CHECK_EQUAL(term(20344, 23416728348467685).to_string(), "80");
}

void test_bases_that_begin_with_n() {
    const vector<int> ids{18851, 18852, 18853, 18872, 18874, 18876, 18878, 18880, 18882};
    for (int e = 2; e <= 10; e++)
        check_terms(ids[e - 2], first_places(e < 5 ? 3000 : 1000, 0, [&](ll k) { return to_power(k, e).to_string(); }));
    check_terms(18801, first_places(5000, 1, [](ll k) { return to_string(k * (k + 1) / 2); }));
    // much larger: it begins with n, and the number before gives less
    const Num n("271828182845904523536028747135266249775724709369995");
    for (int e = 2; e <= 10; e++) {
        const BigInt k = term(ids[e - 2], n).to_big();
        CHECK(begins_with(to_power(k, e), n));
        CHECK(!begins_with(to_power(k - BigInt(1), e), n));
    }
}

// ---- the last digits of powers ----

void test_automorphic_numbers() {
    // 16^(5^n) mod 10^n, by raising to the 5th power again and again
    BigInt modulus = to_power(10, 300), power = 16;
    vector<Num> expected;
    for (ll n = 1; n <= 300; n++) {
        power = to_power(power, 5) % modulus;
        expected.push_back(power % to_power(10, n));
    }
    check_terms(16090, expected);
    for (ll n : {20001, 50000}) {
        const Num x = term(16090, n);
        const string square = (x * x).to_string(), text = x.to_string();
        CHECK(text.back() == '6' && square.compare(square.size() - text.size(), string::npos, text) == 0);
        CHECK((ll)text.size() == n || square[square.size() - text.size() - 1] == '0');
    }
    // both numbers add up to ...0001
    const vector<Num> fives = find_native(18247)->list(20000, no_limits), sixes = find_native(18248)->list(20000, no_limits);
    CHECK(fives[0] == Num(5) && sixes[0] == Num(6));
    for (size_t i = 1; i < fives.size(); i++) CHECK(fives[i] + sixes[i] == Num(9));
    const string text = term(16090, 1000).to_string();
    for (size_t i = 0; i < text.size(); i++) CHECK(sixes[i] == Num(text[text.size() - 1 - i] - '0'));
}

void test_endings_of_powers_of_2() {
    for (auto [id, even, odd] : vector<array<int, 3>>{{23396, 2, 1}, {23397, 2, 3}, {23398, 2, 5}, {23399, 2, 7}, {23400, 2, 9},
                                                      {23401, 4, 1}, {23402, 4, 3}, {23403, 4, 5}, {23404, 4, 7}, {23405, 4, 9}, {23406, 6, 1},
                                                      {23407, 6, 3}, {23408, 6, 5}, {23409, 6, 7}, {23410, 6, 9}, {23411, 8, 1},
                                                      {23412, 8, 3}, {23413, 8, 5}, {23414, 8, 7}, {23415, 8, 9}}) {
        const vector<Num> digits = find_native(id)->list(find_native(id)->offset + 11999, no_limits);
        BigInt number = 0, ten = 1, two = 2;
        for (int n = 1; n <= 600; n++, ten *= 10, two *= 2) {  // the definition: the other digit doesn't work
            const int digit = (int)digits[n - 1].small(), other = even + odd - digit;
            CHECK(digit == even || digit == odd);
            CHECK(!((number + ten * other) % two).is_zero() || other % 2 == 1);
            number += ten * digit;
            CHECK((number % two).is_zero());
        }
        string text;
        for (const Num &digit : digits) text += digit.to_string();
        reverse(text.begin(), text.end());
        CHECK((Num(text).to_big() % to_power(2, 12000)).is_zero());
    }
}

// ---- how long a number is ----

void test_lengths_in_bases() {
    auto length = [](BigInt x, ll base) {
        ll digits = 0;
        for (; !x.is_zero(); x /= base) digits++;
        return Num(digits);
    };
    BigInt three = 1, two = 1;
    check_function(20914, 1500, [&](ll) {
        const Num digits = length(three, 2);
        three *= 3;
        return digits;
    });
    check_function(20915, 1500, [&](ll) {
        const Num digits = length(two, 3);
        two *= 2;
        return digits;
    });
    vector<Num> expected[3];
    BigInt now = 1, next = 1;
    for (int n = 1; n <= 1500; n++, swap(now, next), next += now)
        for (int i = 0; i < 3; i++) expected[i].push_back(length(now, i + 2));
    check_terms(20909, expected[0]);
    check_terms(20911, expected[1]);
    check_terms(20912, expected[2]);
    for (ll n : {1000000000LL, 9000000000000LL}) {  // with logarithms
        CHECK_EQUAL(term(20914, n).to_string(), to_string((ll)floorl(n * log2l(3)) + 1));
        CHECK_EQUAL(term(20909, n).to_string(), to_string((ll)floorl(n * log2l((1 + sqrtl(5)) / 2) - log2l(5) / 2) + 1));
    }
}

// ---- concatenations ----

void test_concatenations() {
    auto check_joined = [](int id, ll last, const function<Num(ll k)> &part) {
        string text;
        check_function(id, last, [&](ll n) { return Num(text += part(n).to_string()); });
    };
    check_joined(19519, 600, [](ll k) { return Num(2 * k - 1); });
    check_joined(19520, 600, [](ll k) { return Num(2 * k); });
    check_joined(19521, 400, [](ll k) { return Num(k) * k; });
    check_joined(19522, 400, [](ll k) { return Num(k) * k * k; });
    check_joined(19523, 300, [](ll k) { return term(45, k); });
    for (auto [id, factor] : vector<pair<int, ll>>{{19550, 2}, {19551, 3}, {19552, 4}, {19553, 5}})
        check_function(id, 3000, [f = factor](ll n) { return Num(to_string(n) + to_string(f * n)); });
    check_function(19566, 1100, [](ll n) {  // Sum of k 10^(...) for both directions
        BigInt up = 0, down = 0, place = 1;
        for (ll k = 1; k <= n; k++) {
            BigInt ten = 10;
            for (ll rest = k / 10; rest > 0; rest /= 10) ten *= 10;
            up = up * ten + BigInt(k);
            down += place * k, place *= ten;
        }
        return Num(down) - Num(up);
    });
    vector<Num> words;
    for (ll n = 1; n <= 16; n++) {
        string text = to_string(n);
        for (const Num &word : words) text += word.to_string();
        words.push_back(Num(text));
    }
    check_terms(18238, words);
}

void test_numbers_without_digits() {
    vector<Num> left, no_4;
    for (ll k = 0; k < 60000; k++) {
        string kept;
        for (char c : to_string(k))
            if (string("2357").find(c) == string::npos) kept += c;
        if (!kept.empty()) left.push_back(Num(kept));
        bool fits = true;
        for (ll rest = k; rest > 0; rest /= 5) fits = fits && rest % 5 != 4;
        if (fits) no_4.push_back(k);
    }
    check_terms(19516, left);
    check_terms(20654, no_4);
}

// ---- iterations ----

string describe(const string &term, bool from_right, bool digit_first) {
    string text = term, result;
    if (from_right) reverse(text.begin(), text.end());
    for (size_t i = 0; i < text.size();) {
        const size_t end = min(text.find_first_not_of(text[i], i), text.size());
        const string run = to_string(end - i), digit(1, text[i]);
        result += digit_first ? digit + run : run + digit;
        i = end;
    }
    return result;
}

vector<string> described(ll start, bool from_right, bool digit_first, size_t count) {
    vector<string> terms{to_string(start)};
    while (terms.size() < count) terms.push_back(describe(terms.back(), from_right, digit_first));
    return terms;
}

void test_descriptions() {
    auto check = [](int id, ll start, bool from_right, bool digit_first) {
        vector<Num> expected;
        for (const string &text : described(start, from_right, digit_first, 30)) expected.push_back(Num(text));
        check_list(id, expected);
    };
    for (int id : {22470, 22499, 22500, 22501, 22502, 22503, 22504, 22505}) check(id, id == 22470 ? 2 : id - 22496, false, true);
    check(22482, 2, true, false);
    check(22506, 0, true, false);
    for (int id = 22507; id <= 22513; id++) check(id, id - 22504, true, false);
    check(22481, 1, true, true);
    check(22488, 2, true, true);
    for (int id = 22514; id <= 22520; id++) check(id, id - 22511, true, true);
}

void test_counts_of_descriptions() {
    auto check = [](int id, const vector<string> &terms, const function<ll(const string &)> &count) {
        vector<Num> expected;
        for (const string &text : terms) expected.push_back(count(text));
        check_list(id, expected);
    };
    auto how_many = [](char digit) { return [=](const string &text) { return (ll)count(text.begin(), text.end(), digit); }; };
    auto sum = [](const string &text) {
        ll total = 0;
        for (char c : text) total += c - '0';
        return total;
    };
    const vector<string> ones = described(1, true, false, 42), twos = described(2, true, false, 42);
    check(22476, ones, [](const string &text) { return (ll)text.size(); });
    check(22478, ones, how_many('2'));
    check(22479, ones, how_many('3'));
    check(22480, ones, sum);
    check(22484, twos, how_many('1'));
    check(22485, twos, how_many('2'));
    check(22486, twos, how_many('3'));
    check(22487, twos, sum);
    check(22475, described(2, false, true, 42), sum);  // from the terms themselves, without Conway's pieces
}

void test_add_4() {
    for (auto [id, start] : vector<pair<int, ll>>{{16081, 3}, {16082, 10}}) {
        vector<Num> expected{start};
        while (expected.size() < 3000) {
            string text = (expected.back() + 4).to_string();
            reverse(text.begin(), text.end());
            expected.push_back(Num(text));
        }
        check_list(id, expected);
    }
}

// ---- searches ----

void test_armstrong() {
    for (ll base = 3; base <= 89; base++) {
        const ll found = term(16087, base).small();
        ll expected = -1;
        for (ll n = base; n <= found && expected < 0; n++) {
            vector<ll> digits;
            for (ll rest = n; rest > 0; rest /= base) digits.push_back(rest % base);
            i128 sum = 0;
            for (ll d : digits) {
                i128 power = 1;
                for (size_t i = 0; i < digits.size(); i++) power *= d;
                sum += power;
            }
            if (sum == n) expected = n;
        }
        CHECK_EQUAL(found, expected);
    }
}

void test_squares_from_1_to_2() {
    // every pair of divisors of 10^t
    vector<Num> larger, smaller;
    for (ll t = 1; t <= 45; t++) {
        const BigInt ten = to_power(10, t);
        set<pair<Num, Num>> found;
        for (ll i = 0; i <= t; i++)
            for (ll j = 0; j <= t; j++) {
                const BigInt a = to_power(2, i) * to_power(5, j), b = ten / a;
                if (a >= b || (a + b).is_odd()) continue;
                const Num m = (a + b) / 2, k = (b - a) / 2;
                if ((k * k).to_string()[0] != '1' || (k * k).digits() != t + 1) continue;
                if (m.to_string().back() == '0' && k.to_string().back() == '0') continue;
                string changed = (k * k).to_string();
                changed[0] = '2';
                CHECK_EQUAL(changed, (m * m).to_string());
                found.insert({m, k});
            }
        for (auto &[m, k] : found) larger.push_back(m), smaller.push_back(k);
    }
    CHECK(larger.size() > 10);
    check_list(18232, larger);
    check_list(18233, smaller);
}

void test_patterns_in_squares() {
    vector<Num> two_digits;
    for (ll k = 0; k <= 3000000; k++) {
        const string text = to_string(k * k);
        if (set<char>(text.begin(), text.end()).size() <= 2) two_digits.push_back(k * k);
    }
    check_list(18885, two_digits);
    // a calculator turned around, for all roots up to 10^7, and for the later terms
    auto turned = [](const string &text) {
        const string digits = "012xx59x86";
        string result;
        for (size_t i = text.size(); i-- > 0;) result += digits[text[i] - '0'];
        return result;
    };
    vector<Num> same;
    for (ll k = 0; k <= 10000000; k++)
        if (k < 2 || (k * k) % 10 != 0)
            if (const string text = to_string(k * k); turned(text) == text) same.push_back(k * k);
    check_list(18849, same);
    const vector<Num> later = find_native(18849)->list(find_native(18849)->largest.value(), no_limits);
    for (size_t i = 1; i < later.size(); i++) CHECK(later[i - 1] < later[i] && turned(later[i].to_string()) == later[i].to_string());
}

void test_cubes_of_cubes() {
    set<string> cubes;
    for (ll k = 0; k <= 30000; k++) cubes.insert(to_string(k * k * k));
    vector<Num> expected;
    for (ll k = 0; k <= 30000; k++) {
        const string whole = to_string(k * k * k);
        function<bool(size_t)> splits = [&](size_t from) {
            if (from == whole.size()) return true;
            for (size_t length = 1; from + length <= whole.size() && length < whole.size(); length++)
                if (cubes.count(whole.substr(from, length)) && splits(from + length)) return true;
            return false;
        };
        if (splits(0)) expected.push_back(k * k * k);
    }
    check_list(19548, expected);
}

void test_vampires() {
    check_all_up_to(20342, 300000, [](ll n) {
        string sorted = to_string(n);
        sort(sorted.begin(), sorted.end());
        function<bool(ll, ll, const string &)> splits = [&](ll rest, ll least, const string &digits) {
            for (ll factor = least; factor * factor <= rest; factor++) {
                if (rest % factor) continue;
                string both = digits + to_string(factor) + to_string(rest / factor);
                if (both.size() > sorted.size()) continue;
                sort(both.begin(), both.end());
                if (both == sorted || splits(rest / factor, factor, digits + to_string(factor))) return true;
            }
            return false;
        };
        return splits(n, 2, "");
    });
}

void test_powers_and_zeros() {
    check_function(20665, 60, [](ll n) {
        ll largest = 0;
        BigInt power = 1;
        for (ll k = 1; k <= 600; k++) {
            power *= n;
            if (power.to_string().find('0') == string::npos) largest = k;
        }
        return Num(largest);
    });
    CHECK(!find_native(20665)->proven);
    check_function(20666, 400, [](ll n) {
        for (ll k = n == 1 ? 1023456000 : n == 2 ? 10000 : 2;; k++) {
            const string text = to_power(k, n).to_string();
            if (set<char>(text.begin(), text.end()).size() == 10) return Num(k);
        }
    });
}

void test_powers_of_digit_sum() {
    vector<Num> expected{0, 1};
    for (ll s = 2; s <= 9 * 180; s++) {
        BigInt power = s;
        for (; power.to_string().size() <= 180; power *= s) {
            ll sum = 0;
            for (char c : power.to_string()) sum += c - '0';
            if (sum == s) expected.push_back(power);
        }
    }
    sort(expected.begin(), expected.end());
    check_list(23106, expected);
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_powers_that_begin_with_n, test_fibonacci_numbers_that_begin_with_n,
                                   test_bases_that_begin_with_n, test_automorphic_numbers, test_endings_of_powers_of_2,
                                   test_lengths_in_bases, test_concatenations, test_numbers_without_digits, test_descriptions,
                                   test_counts_of_descriptions, test_add_4, test_armstrong,
                                   test_squares_from_1_to_2, test_patterns_in_squares, test_cubes_of_cubes, test_vampires,
                                   test_powers_and_zeros, test_powers_of_digit_sum};
    return run_part(tests, argc, argv);
}
