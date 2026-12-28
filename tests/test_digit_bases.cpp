// The sequences of DF-5, against direct calculations from their definitions, further than the OEIS entries go, or against
// a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_digit_bases [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <set>

#include "native_checks.hpp"

namespace {

vector<ll> digits_in(ll n, ll base) {  // the highest first, and one digit for 0
    vector<ll> digits;
    do digits.push_back(n % base), n /= base;
    while (n > 0);
    reverse(digits.begin(), digits.end());
    return digits;
}

// all numbers from 0 up to the bound that belong to the sequence, for one that has no list
void check_numbers_up_to(int id, ll bound, const function<bool(ll n)> &belongs) {
    vector<Num> expected;
    for (ll n = 0; n <= bound; n++)
        if (belongs(n)) expected.push_back(n);
    check_terms(id, expected);
}

const vector<ll> BASES{3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16};

void test_digits_in_order() {
    for (size_t i = 0; i < BASES.size(); i++) {
        check_numbers_up_to(23745 + (int)i, 150000, [&](ll n) {
            const vector<ll> digits = digits_in(n, BASES[i]);
            return is_sorted(digits.begin(), digits.end());
        });
        check_numbers_up_to(23759 + (int)i, 150000, [&](ll n) {
            const vector<ll> digits = digits_in(n, BASES[i]);
            return is_sorted(digits.rbegin(), digits.rend());
        });
    }
}

void test_different_digits() {
    for (int id : {23796, 23797}) {  // all of them, from the subsets of the digits
        vector<Num> expected;
        const int base = id - 23781;
        for (ll subset = 1; subset < 1LL << base; subset++) {
            Num value = 0;
            for (int d = base - 1; d >= 0; d--)
                if (subset >> d & 1) value = value * base + d;
            expected.push_back(value);
        }
        sort(expected.begin(), expected.end());
        CHECK(Num((ll)expected.size()) == Num(find_native(id)->largest.value()));
        check_terms(id, expected);
    }
    for (int i = 0; i < 8; i++) {
        const ll base = i < 2 ? i + 8 : i + 9;
        check_numbers_up_to(23803 + i, 300000, [&](ll n) {
            const vector<ll> digits = digits_in(n, base);
            return set<ll>(digits.begin(), digits.end()).size() == digits.size();
        });
        // the last one is (base - 1) ... 3 2 1 0
        Num last = 0;
        for (ll d = base - 1; d >= 0; d--) last = last * base + d;
        CHECK_EQUAL(term(23803 + i, find_native(23803 + i)->largest.value()).to_string(), last.to_string());
    }
}

void test_long_ordered_numbers() {
    // far out: after a number whose digits never decrease comes the one where the last digit below 15 goes up by 1,
    // and all after it get that digit too
    for (ll n : {99999999999, 54321012345}) {
        vector<ll> digits;  // the last one first
        for (BigInt rest = term(23757, n).to_big(); !rest.is_zero(); rest /= 16) digits.push_back(rest.mod_small(16));
        CHECK(digits.size() > 16 && is_sorted(digits.rbegin(), digits.rend()));
        size_t i = 0;
        while (digits[i] == 15) i++;
        fill(digits.begin(), digits.begin() + i + 1, digits[i] + 1);
        BigInt next = 0;
        for (size_t j = digits.size(); j-- > 0;) next = next * 16 + digits[j];
        CHECK_EQUAL(term(23757, n + 1).to_string(), next.to_string());
    }
}

void test_fractional_bases() {
    int id = 24629;
    for (ll p = 3; p <= 10; p++)
        for (ll q = 2; q < p; q++, id++) {
            // adding 1 to the number before: a digit p becomes 0, and q are carried
            vector<ll> digits{0};  // the last one first
            check_function(id, 3000, [&](ll n) {
                if (n > 0) digits[0]++;
                for (size_t i = 0; i < digits.size(); i++)
                    if (digits[i] >= p) {
                        if (i + 1 == digits.size()) digits.push_back(0);
                        digits[i] -= p, digits[i + 1] += q;
                    }
                string text;
                for (ll digit : digits) text += to_string(digit);
                reverse(text.begin(), text.end());
                return Num(text);
            });
        }
    CHECK_EQUAL(id, 24665);
}

void test_digits_of_roots() {
    for (int k = 2; k <= 9; k++)
        check_function(23959 + k, 3000, [&](ll n) {  // the largest x with x^k <= 10^k n, by trying
            ll x = 0;
            auto power = [&](ll y) {
                BigInt result = 1;
                for (int i = 0; i < k; i++) result *= y;
                return result;
            };
            BigInt bound = n;
            for (int i = 0; i < k; i++) bound *= 10;
            x = max(0LL, (ll)(10 * pow((double)n, 1.0 / k)) - 2);
            while (power(x + 1) <= bound) x++;
            return Num(x % 10);
        });
    check_function(23977, 3000, [](ll n) { return Num(n == 1 ? 0 : (ll)(10 * powl(n, 1.0L / n)) % 10); });
    // the first n digits of the n-th root of n, as x^n <= n base^(n n) < (x + 1)^n
    auto check = [](int id, ll base, ll last) {
        check_function(id, last, [&](ll n) {
            BigInt bound = n, low = 0, step = 1;
            for (ll i = 0; i < n * n; i++) bound *= base;
            auto fits = [&](const BigInt &x) {
                BigInt power = 1;
                for (ll i = 0; i < n; i++) power *= x;
                return power <= bound;
            };
            while (fits(step)) step *= 2;
            for (; !step.is_zero(); step /= 2)
                if (fits(low + step)) low += step;
            return Num(low.mod_small(base));
        });
    };
    check(23957, 10, 45);
    check(23959, 2, 70);
}

void test_sums_and_descriptions() {
    BigInt modulus = 1, sum = 0, factorial = 1;
    for (int i = 0; i < 1500; i++) modulus *= 10;
    for (ll k = 1; !factorial.is_zero(); k++) sum += factorial, factorial = factorial * k % modulus;
    string text = (sum % modulus).to_string();
    reverse(text.begin(), text.end());
    vector<Num> expected;
    for (char c : text) expected.push_back(c - '0');
    check_list(25016, expected);

    vector<Num> summaries{2};
    while (summaries.size() < 100) {
        const string before = summaries.back().to_string();
        string after;
        for (char c = '0'; c <= '9'; c++)
            if (const ll times = count(before.begin(), before.end(), c)) after += to_string(times) + c;
        summaries.push_back(Num(after));
    }
    check_list(23989, summaries);
}

void test_ends_of_digits() {
    for (int version = 1; version <= 4; version++)
        check_function(27385 + version, 20000, [&](ll n) {
            ll ends = 0;
            for (char c : to_string(n)) {
                if (c == '0' || c == '8') continue;
                ends += c == '6' || c == '9' ? 1 : (c == '4' && version % 2 == 0) || (c == '7' && version > 2) ? 4 : 2;
            }
            return Num(ends);
        });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_digits_in_order, test_different_digits, test_long_ordered_numbers,
                                   test_fractional_bases, test_digits_of_roots, test_sums_and_descriptions,
                                   test_ends_of_digits};
    return run_part(tests, argc, argv);
}
