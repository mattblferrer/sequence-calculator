// The sequences of DF-3, against direct calculations from their definitions, further than the OEIS entries go, or against
// a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_digit_patterns [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

using i128 = __int128;

namespace {

// ---- plain helpers ----

string backward(string s) {
    reverse(s.begin(), s.end());
    const size_t first = s.find_first_not_of('0');
    return first == string::npos ? "0" : s.substr(first);
}

vector<ll> digits_in(BigInt x, ll base) {  // the highest first
    vector<ll> digits;
    for (; !x.is_zero(); x /= base) digits.push_back(x.mod_small(base));
    reverse(digits.begin(), digits.end());
    return digits;
}

string written(const vector<ll> &digits) {
    string text;
    for (ll digit : digits) text += to_string(digit);
    return text.empty() ? "0" : text;
}

BigInt value_in(const string &text, ll base) {
    BigInt value = 0;
    for (char c : text) value = value * base + BigInt(c - '0');
    return value;
}

ll digit_total(ll n, ll base = 10) {
    ll total = 0;
    for (ll digit : digits_in(n, base)) total += digit;
    return total;
}

bool is_palindrome(const string &text) { return text == string(text.rbegin(), text.rend()); }

vector<ll> primes_from(ll count) {
    vector<ll> primes;
    for (ll p = 2; (ll)primes.size() < count; p++)
        if (prime(p)) primes.push_back(p);
    return primes;
}

// ---- numbers with some digits only ----

void test_sets_of_digits() {
    auto has = [](ll n, const string &some) { return to_string(n).find_first_of(some) != string::npos; };
    check_search(11539, 1, 30000, [&](ll n) { return has(n, "9"); });
    check_search(7928, 0, 15000, [&](ll n) { return has(n, "02468"); });
    check_search(7929, 0, 30000, [&](ll n) { return n % 2 && has(n, "02468"); });
    check_search(7284, 0, 1200000, [&](ll n) { return !has(n, "245679"); });
    // 10^18 - 9^18 numbers below 10^18 have a 9, and the last one is 999...9
    ll without = 1;
    for (int i = 0; i < 18; i++) without *= 9;
    CHECK_EQUAL(term(11539, 1000000000000000000 - without).to_string(), string(18, '9'));
}

void test_patterns_in_other_bases() {
    check_search(6995, 0, 2000000, [](ll n) {
        ll reversed = 0;
        for (ll rest = n; rest > 0; rest /= 2) reversed = 2 * reversed + rest % 2;
        return reversed == n;
    });
    set<ll> there;  // the definition: k is in the sequence unless k/3 is
    check_search(7417, 1, 30000, [&](ll k) { return !(k % 3 == 0 && there.count(k / 3)) && there.insert(k).second; });
    for (ll n : {1000000000000000000, 123456789012345678}) {
        CHECK(is_palindrome(written(digits_in(term(6995, n).to_big(), 2))));
        CHECK(term(6995, n - 1) < term(6995, n));
        CHECK(term(7417, n - 1) < term(7417, n));
    }
}

void test_powers_of_palindromes() {
    vector<Num> squares, cubes, fourths;
    for (ll n = 0; n < 200000; n++) {
        if (!is_palindrome(to_string(n))) continue;
        const Num x = n;
        squares.push_back(x * x), cubes.push_back(x * x * x), fourths.push_back(x * x * x * x);
    }
    check_terms(14186, squares);
    check_terms(14187, cubes);
    check_terms(14188, fourths);
}

// ---- changing the digits of n ----

void test_products_and_places() {
    check_function(7954, 20000, [](ll n) {
        ll product = 1;
        for (char c : to_string(n)) product *= c - '0';
        return Num(product);
    });
    BigInt power = 1;
    check_function(14257, 400, [&](ll) {
        Num product = 1;
        for (char c : power.to_string()) product = product * (c - '0');
        power *= 2;
        return product;
    });
    // one digit at a time, from the last one on
    function<BigInt(BigInt, BigInt, ll)> larger = [&](BigInt x, BigInt y, ll base) -> BigInt {
        if (x.is_zero()) return y;
        const ll digit = max(x.mod_small(base), y.mod_small(base));
        return larger(x / base, y / base, base) * base + BigInt(digit);
    };
    for (auto [id, k, base] : vector<array<int, 3>>{{7745, 2, 2}, {8467, 2, 3}, {8468, 3, 2}, {8469, 3, 3}})
        check_function(id, 2500, [&, k = k, base = base](ll n) {
            BigInt x = n;
            for (int i = 1; i < k; i++) x *= n;
            return Num(larger(x, n, base));
        });
    for (ll n = 10001; n < 10400; n++) {
        CHECK_EQUAL(term(7745, n).to_string(), to_string(n | n * n));
        CHECK_EQUAL(term(8468, n).to_string(), to_string(n | n * n * n));
    }
}

void test_binary_patterns() {
    auto shortest = [](ll n) {  // the fewest bits where -2^(bits - 1) <= -n
        ll bits = 1;
        while ((1LL << (bits - 1)) < n) bits++;
        return (1LL << bits) - n;
    };
    check_function(10078, 20000, [&](ll n) { return Num(shortest(n)); });
    check_function(8687, 20000, [&](ll n) { return Num(n == 0 ? 0 : digit_total(shortest(n), 2)); });
    vector<ll> thue_morse{1};
    while (thue_morse.size() < 30000)
        for (size_t i = 0, size = thue_morse.size(); i < size; i++) thue_morse.push_back(1 - thue_morse[i]);
    check_function(10059, 30000, [&](ll n) { return Num(thue_morse[n]); });
    // paper folding: 1, 0, 1, 0, ... in every other place, and the sequence itself between them
    vector<ll> folds(30001);
    for (size_t n = 0; n < folds.size(); n++) folds[n] = n % 2 == 0 ? n % 4 == 0 : folds[n / 2];
    check_function(14577, 30000, [&](ll n) { return Num(folds[n]); });
    const vector<string> lit{"abcdef", "bc", "abdeg", "abcdg", "bcfg", "acdfg", "acdefg", "abcf", "abcdefg", "abcdfg"};
    check_function(10371, 20000, [&](ll n) {
        string all;
        for (char c : to_string(n)) all += lit[c - '0'];
        return Num((ll)all.size());
    });
}

void test_place_values() {
    auto greedy = [](ll n, const vector<ll> &places) {  // takes away one at a time
        string text;
        for (size_t i = places.size(); i-- > 0;) {
            char digit = '0';
            for (; n >= places[i]; n -= places[i]) digit++;
            text += digit;
        }
        return Num(text);
    };
    vector<ll> squares, catalan_numbers{1, 2, 5, 14, 42, 132, 429, 1430, 4862, 16796, 58786, 208012};
    for (ll k = 1; k <= 112; k++) squares.push_back(k * k);
    check_function(7961, 12000, [&](ll n) { return greedy(n, squares); });
    check_function(14418, 60000, [&](ll n) { return greedy(n, catalan_numbers); });
    ll b = 2, c = -1;
    check_function(14368, 20000, [&](ll) {
        if (++c == b) b++, c = 0;
        return Num(to_string(b) + to_string(c));
    });
}

// ---- concatenations ----

void test_concatenations() {
    auto joined = [](const vector<ll> &numbers) {
        string text;
        for (ll x : numbers) text += to_string(x);
        return Num(text);
    };
    check_function(7907, 450, [&](ll n) {
        vector<ll> numbers;
        for (ll i = 0; i < n; i++) numbers.push_back(min(i + 1, n - i));
        return joined(numbers);
    });
    check_function(7908, 400, [&](ll n) {
        vector<ll> numbers(n);
        iota(numbers.begin(), numbers.end(), 1);
        return joined(numbers);
    });
    check_function(7942, 300, [&](ll n) {
        vector<ll> numbers;
        for (ll i = -n; i <= n; i++)
            if (i != 0 && i != 1) numbers.push_back(abs(i));
        return joined(numbers);
    });
    check_function(7943, 300, [&](ll n) {
        vector<ll> numbers;
        for (ll i = 1; i <= 4 * n; i += 2) numbers.push_back(i < 2 * n ? i : 4 * n + 1 - i);
        return joined(numbers);
    });
    string cycle;
    while (cycle.size() < 1000000) cycle += "123456789";
    size_t at = 0;
    check_function(7923, 1100, [&](ll n) {
        const string text = cycle.substr(at, n);
        at += n;
        return Num(text);
    });
    for (auto [id, factor] : vector<pair<int, ll>>{{9440, 6}, {9441, 7}, {9470, 8}, {9474, 9}})
        check_function(id, 3000, [f = factor](ll n) { return Num(to_string(n) + to_string(f * n)); });
}

void test_pairs_and_words() {
    vector<ll> numbers = primes_from(6000);
    auto pairs = [&]() {
        vector<Num> result;
        for (size_t i = 0; i + 1 < numbers.size(); i += 2) result.push_back(Num(to_string(numbers[i + 1]) + to_string(numbers[i])));
        return result;
    };
    check_list(7797, pairs());
    numbers.insert(numbers.begin(), 1);
    check_list(7796, pairs());
    // each step changes 1 to 2 and 2 to 21, or to 12
    auto words = [](const string &two) {
        vector<Num> result{1};
        for (string word = "2"; result.size() < 21;) {
            result.push_back(Num(word));
            string next;
            for (char c : word) next += c == '1' ? "2" : two;
            word = next;
        }
        return result;
    };
    check_list(8351, words("21"));
    check_list(8352, words("12"));
}

// ---- periods ----

void test_periods() {
    for (auto [id, base] : vector<pair<int, ll>>{
             {7732, 10}, {7734, 3}, {7735, 4}, {7736, 5}, {7737, 6}, {7738, 7}, {7739, 8}, {7740, 9}})
        check_function(id, id == 7732 ? 10500 : 3000, [b = base](ll n) {  // long division, until a remainder repeats
            vector<ll> seen(n, -1);
            ll r = 1 % n, step = 0;
            for (; seen[r] < 0; r = r * b % n) seen[r] = step++;
            return Num(step - seen[r]);
        });
}

// ---- factorials and powers ----

void test_first_and_last_digits() {
    vector<Num> first, sizes, last;
    BigInt factorial = 1;
    for (int n = 0; n <= 2500; n++) {
        if (n > 0) factorial *= n;
        string text = factorial.to_string();
        first.push_back(text[0] - '0');
        while (text.back() == '0') text.pop_back();
        sizes.push_back((ll)text.size());
        last.push_back(text.back() - '0');
    }
    check_list(8905, first);
    check_list(8906, sizes);
    check_terms(8904, last);

    // further, with logarithms, and with the last digits of the product without its factors 2 and 5
    long double logarithm = 0;
    ll product = 1, twos = 0, fives = 0;
    const vector<Num> listed = find_native(8905)->list(200000, no_limits);
    for (ll n = 1; n <= 200000; n++) {
        logarithm += log10l(n);
        const long double fraction = logarithm - floorl(logarithm), digit = powl(10, fraction);
        if (fabsl(digit - roundl(digit)) > 1e-6L) CHECK(listed[n] == Num((ll)floorl(digit)));
        ll rest = n;
        for (; rest % 2 == 0; rest /= 2) twos++;
        for (; rest % 5 == 0; rest /= 5) fives++;
        product = product * (rest % 10) % 10;
        if (n % 9 && n < 199000) continue;
        ll expected = product;
        for (ll i = 0; i < (twos - fives) % 4 + 4; i++) expected = expected * 2 % 10;  // 2, 4, 8, 6 repeat
        if (n > 20) CHECK_EQUAL(term(8904, n).to_string(), to_string(expected));
    }
}

void test_first_digits_of_powers() {
    BigInt power = 1;
    check_function(8952, 3000, [&](ll) {
        const ll digit = power.to_string()[0] - '0';
        power *= 2;
        return Num(digit);
    });
    const long double log_2 = log10l(2);  // 2^n = 10^(n log10(2))
    for (ll n = 100000; n < 130000; n++) {
        const long double fraction = n * log_2 - floorl(n * log_2), digit = powl(10, fraction);
        if (fabsl(digit - roundl(digit)) > 1e-6L) CHECK(term(8952, n) == Num((ll)floorl(digit)));
    }
    BigInt a = 0, b = 1;
    check_function(8963, 3000, [&](ll) {
        const ll digit = a.to_string()[0] - '0';
        swap(a, b), b += a;
        return Num(digit);
    });
    ll sum = 0;
    check_function(8953, 20000, [&](ll n) {
        sum += n;
        return Num(to_string(sum)[0] - '0');
    });
}

// ---- digit sums ----

void test_sums_over_bases() {
    auto check = [](int id, const function<bool(ll base, ll n)> &belongs, const function<ll(ll sum, ll base)> &change, bool mod_n) {
        check_function(id, 1100, [&](ll n) {
            ll total = 0;
            for (ll base = 2; base < n; base++)
                if (belongs(base, n)) total += change(digit_total(n, base), base);
            return Num(mod_n ? total % n : total);
        });
    };
    auto any = [](ll, ll) { return true; };
    auto same = [](ll sum, ll) { return sum; };
    check(14836, any, same, true);
    check(14837, any, same, false);
    check(14838, [](ll base, ll) { return prime(base); }, same, false);
    check(14839, [](ll base, ll) { return prime_factors_of(base).front() == prime_factors_of(base).back(); }, same, false);
    check(14840, [](ll base, ll n) { return gcd(base, n) == 1; }, same, false);
    check(14841, any, [](ll sum, ll base) { return sum % base; }, false);
    // Legendre: the digit sum is n - (b - 1) (floor(n/b) + floor(n/b^2) + ...)
    for (ll n : {10001, 54321, 100000}) {
        ll total = 0;
        for (ll base = 2; base < n; base++) {
            ll floors = 0;
            for (ll rest = n / base; rest > 0; rest /= base) floors += rest;
            total += n - (base - 1) * floors;
        }
        CHECK_EQUAL(term(14837, n).to_string(), to_string(total));
    }
}

void test_digit_sums_of_primes() {
    const vector<ll> primes = primes_from(12000);
    vector<Num> sums, last, ones;
    for (ll p : primes) sums.push_back(digit_total(p)), last.push_back(p % 10), ones.push_back(digit_total(p, 2));
    check_list(7605, sums);
    check_list(7652, last);
    check_list(14499, ones);
    check_function(7513, 1500, [&](ll n) {
        for (size_t i = 0;; i++)
            if (sums.at(i) == sums.at(i + n - 1)) return Num(primes[i]);
    });
}

void test_own_digit_sums() {
    check_function(7471, 20000, [](ll n) {
        for (ll s = 1; s <= 1000; s++)
            if (digit_total(n * s) == s) return Num(s);
        return Num(0);
    });
    for (auto [id, base] : vector<pair<int, ll>>{{10061, 2}, {10064, 4}, {10067, 6}, {10070, 8}}) {
        set<ll> made;
        for (ll m = 1; m <= 60000; m++) made.insert(m + digit_total(m, base));
        check_all_up_to(id, 60000, [&](ll n) { return !made.count(n); });
    }
}

// ---- iterations ----

void test_add_and_reverse() {
    for (auto [id, added] : vector<pair<int, ll>>{{7396, 2}, {7397, 5}, {7398, 7}, {7399, 8}}) {
        vector<Num> expected{0};
        while (expected.size() < 5000) expected.push_back(Num(backward((expected.back() + added).to_string())));
        check_list(id, expected);
    }
    vector<Num> newest{0, 1}, older{0, 1};
    for (int n = 2; n <= 1200; n++) {
        newest.push_back(Num(backward(newest[n - 1].to_string())) + newest[n - 2]);
        older.push_back(older[n - 1] + Num(backward(older[n - 2].to_string())));
    }
    check_list(14259, newest);
    check_list(14260, older);
    vector<Num> lengths;
    BigInt x = 196;
    for (; lengths.size() < 3000; x += BigInt(backward(x.to_string()))) lengths.push_back((ll)x.to_string().size());
    check_list(11375, lengths);
}

void test_descriptions() {
    vector<Num> described{1}, summary{1};
    while (described.size() < 32) {
        const string before = described.back().to_string();
        string text;
        for (size_t i = 0; i < before.size();) {
            const size_t end = min(before.find_first_not_of(before[i], i), before.size());
            text += before[i] + to_string(end - i);
            i = end;
        }
        described.push_back(Num(text));
    }
    check_list(7651, described);
    while (summary.size() < 200) {
        const string before = summary.back().to_string();
        string text;
        for (char c = '9'; c >= '0'; c--)
            if (const ll times = count(before.begin(), before.end(), c)) text += to_string(times) + c;
        summary.push_back(Num(text));
    }
    check_list(7890, summary);
}

void test_base_changes() {
    auto check = [](int id, vector<Num> terms, size_t count, ll from, ll to) {
        while (terms.size() < count) terms.push_back(Num(written(digits_in(value_in(terms.back().to_string(), from), to))));
        check_list(id, terms);
    };
    check(8557, {8}, 85, 10, 8);
    check(8558, {9}, 85, 10, 8);
    check(8559, {2}, 9, 10, 2);
    check(8560, {2}, 18, 3, 2);
    check(8561, {3, 11}, 18, 3, 2);
    vector<Num> terms{2};
    while (terms.size() < 18) terms.push_back(value_in(written(digits_in(terms.back().to_big(), 2)), 3));
    check_list(14118, terms);
}

// ---- constants ----

// the digits of pi with Gibbons's spigot
string pi_by_spigot(size_t count) {
    string digits;
    BigInt q = 1, r = 0, t = 1, k = 1, n = 3, l = 3;
    while (digits.size() < count) {
        if (q * 4 + r - t < n * t) {
            digits += n.to_string();
            const BigInt next = (r - n * t) * 10;
            n = (q * 3 + r) * 10 / t - n * 10;
            q *= 10, r = next;
        } else {
            const BigInt next = (q * 2 + r) * l;
            n = (q * (k * 7) + BigInt(2) * q + r * l) / (t * l);
            q *= k, t *= l, l += BigInt(2), k += BigInt(1), r = next;
        }
    }
    return digits;
}

void test_digits_of_constants() {
    const string digits = pi_by_spigot(1500);
    check_function(11545, 1200, [&](ll n) { return Num(digits.substr(0, n + 1)); });
    vector<Num> blocks;  // the least number that is larger than the one before, tried digit by digit
    for (size_t at = 1; at < 1300;) {
        size_t length = 1;
        while ((!blocks.empty() && Num(digits.substr(at, length)) <= blocks.back()) || digits[at + length] == '0') length++;
        blocks.push_back(Num(digits.substr(at, length)));
        at += length;
    }
    check_list(8829, blocks);
    vector<Num> places;
    for (ll n = 0; digits.find(to_string(n), 1) != string::npos; n++) places.push_back((ll)digits.find(to_string(n), 1));
    CHECK(places.size() > 50);
    check_list(14777, places);
    check_function(11549, 400, [](ll n) {  // the definition of the square root
        const BigInt root = term(11549, n).to_big();
        BigInt square = 3;
        for (ll i = 0; i < 2 * n; i++) square *= 10;
        CHECK(root * root <= square && square < (root + BigInt(1)) * (root + BigInt(1)));
        return Num(root);
    });
}

// ---- searches ----

void test_apocalyptic() {
    BigInt power = 1;
    check_all_up_to(7356, 5500, [&](ll) {
        power *= 2;
        return power.to_string().find("666") != string::npos;
    });
}

void test_modest() {
    check_all_up_to(7627, 1200000, [](ll n) {
        for (ll ten = 10; ten <= n; ten *= 10) {
            const ll a = n / ten, b = n % ten;
            if (a < b && gcd(a, b) == 1 && n % b == a) return true;
        }
        return false;
    });
}

void test_reflectable_emirps() {
    check_all_up_to(7628, 4000000, [](ll n) {
        if (to_string(n).find_first_of("245679") != string::npos) return false;
        const ll reversed = stoll(backward(to_string(n)));
        return n != reversed && prime(n) && prime(reversed);
    });
}

void test_conway_differences() {
    // all i with up to 7 digits, which gives everything below 10^3, says the bound in the entry
    set<ll> found;
    for (ll i = 1; i < 10000000; i++) {
        ll reversed = 0;
        for (ll rest = i; rest > 0; rest /= 10) reversed = reversed * 10 + rest % 10;
        const ll j = abs(i - reversed);
        ll back = 0;
        for (ll rest = j; rest > 0; rest /= 10) back = back * 10 + rest % 10;
        found.insert(j + back);
    }
    const vector<Num> listed = find_native(8920)->list(40000, no_limits);
    const set<Num> all(listed.begin(), listed.end());
    size_t small = 0;
    for (ll k : found) {
        CHECK(Num(k) > listed.back() || all.count(k));  // the others are there too
        if (k < 1000) small++, CHECK(listed.at(small - 1) == Num(k));
    }
    CHECK(listed.at(small) >= Num(1000));
}

void test_squarefree_palindromes() {
    vector<Num> expected;
    for (int n = 0; n <= 12; n++) {
        ll count = 0;
        string half(n + 1, '0');
        function<void(int)> fill = [&](int at) {
            if (at > n) {
                const string word = string(half.rbegin(), half.rend() - 1) + half;
                for (size_t size = 1; 2 * size <= word.size(); size++)
                    for (size_t i = 0; i + 2 * size <= word.size(); i++)
                        if (word.compare(i, size, word, i + size, size) == 0) return;
                count++;
                return;
            }
            for (char letter : {'0', '1', '2'})
                if (at == 0 || letter != half[at - 1]) half[at] = letter, fill(at + 1);
        };
        fill(0);
        expected.push_back(count);
    }
    check_list(12212, expected);
}

void test_contained_digits() {
    vector<Num> expected{1};
    for (ll x = 1; expected.size() < 300;) {
        string needed = to_string(x * x);
        sort(needed.begin(), needed.end());
        for (x++;; x++) {
            string there = to_string(x * x);
            sort(there.begin(), there.end());
            if (includes(there.begin(), there.end(), needed.begin(), needed.end())) break;
        }
        expected.push_back(x);
    }
    check_list(14563, expected);
}

void test_never_palindromes() {
    check_all_up_to(16038, 6000, [](ll n) {
        for (ll base = 2; base <= n - 2; base++) {
            const vector<ll> digits = digits_in(n, base);
            if (equal(digits.begin(), digits.end(), digits.rbegin())) return false;
        }
        return true;
    }, 0);
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_sets_of_digits, test_patterns_in_other_bases, test_powers_of_palindromes,
                                   test_products_and_places, test_binary_patterns, test_place_values, test_concatenations,
                                   test_pairs_and_words, test_periods, test_first_and_last_digits,
                                   test_first_digits_of_powers, test_sums_over_bases, test_digit_sums_of_primes,
                                   test_own_digit_sums, test_add_and_reverse, test_descriptions, test_base_changes,
                                   test_digits_of_constants, test_apocalyptic, test_modest, test_reflectable_emirps,
                                   test_conway_differences, test_squarefree_palindromes, test_contained_digits,
                                   test_never_palindromes};
    return run_part(tests, argc, argv);
}
