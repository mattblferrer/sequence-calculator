// The sequences of DF-6, against direct calculations from their definitions, further than the OEIS entries go, or against
// a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_digit_maps [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <set>

#include "native_checks.hpp"

namespace {

string in_base(ll n, ll base) {  // n >= 0
    string text;
    do text += char('0' + n % base), n /= base;
    while (n > 0);
    reverse(text.begin(), text.end());
    return text;
}

bool is_palindrome(const string &text) { return equal(text.begin(), text.end(), text.rbegin()); }

bool has_all_digits_of(const string &text, const string &digits) {
    return all_of(digits.begin(), digits.end(), [&](char c) { return text.find(c) != string::npos; });
}

bool has_none_of(const string &text, const string &digits) { return text.find_first_of(digits) == string::npos; }

void test_quadratic_palindromes() {
    // all k with values below 10^13, in the order of k
    const vector<array<ll, 5>> forms{{27574, 3, 6, 5, 1},  {27577, 4, 12, 14, 0}, {27713, 1, 1, 2, 0}, {27715, 1, 1, 3, 0},
                                     {27717, 1, 1, 4, 0},  {27720, 1, 0, 1, 0},   {27721, 1, 1, 6, 0}, {27723, 1, 1, 7, 0},
                                     {27725, 1, 1, 8, 0},  {27727, 1, 1, 9, 0},   {27728, 1, 1, 5, 0}, {28349, 1, 3, 1, 0},
                                     {28414, 1, 1, 1, 0},  {28554, 1, 3, 0, 0},   {28556, 1, 4, 0, 0}, {28562, 1, 6, 0, 0},
                                     {28565, 1, 7, 0, 0},  {28571, 1, 9, 0, 0},   {28985, 2, 0, 0, 1}};
    for (auto [id, a, b, c, first] : forms) {
        vector<Num> expected;
        for (ll k = first, value; (value = (a * k + b) * k + c) < 10000000000000; k++)
            if (is_palindrome(to_string(value))) expected.push_back(value);
        check_list((int)id, expected);
    }
    vector<Num> octal;
    for (ll k = 0; k * k < 1LL << 45; k++)
        if (is_palindrome(in_base(k * k, 8))) octal.push_back(k * k);
    check_list(29806, octal);
}

void test_maps_of_digits() {
    // in base -2, n + ...1010 written in binary, with the bits of ...1010 switched: Schroeppel, HAKMEM, item 128
    constexpr unsigned long long TENS = 0xAAAAAAAAAAAAAAAAULL;
    check_function(27615, 100000, [&](ll n) { return Num((ll)__builtin_popcountll(((unsigned long long)n + TENS) ^ TENS)); });
    for (ll base = 2; base <= 9; base++)
        check_function(28895 + (int)base, 20000, [&](ll n) {  // digits above base - 1 too
            ll value = 0;
            for (char c : to_string(n)) value = value * base + (c - '0');
            return Num(value);
        });
    for (ll base = 2; base <= 4; base++)
        check_function(30099 + (int)base, 20000, [&](ll n) {
            string text = in_base(n, base);
            reverse(text.begin(), text.end());
            return Num(stoll(text, nullptr, (int)base));
        });
    for (int down = 0; down < 2; down++) {
        auto sorted = [&](string text) {
            sort(text.begin(), text.end());
            if (down) reverse(text.begin(), text.end());
            return Num(BigInt(text));
        };
        check_function(28907 + down, 5000, [&](ll n) { return sorted(to_string(n * n)); });
        BigInt power = 1;
        check_function(28909 + down, 500, [&](ll n) {
            if (n > 0) power *= 2;
            return sorted(power.to_string());
        });
    }
    check_function(30076, 5000, [](ll n) {
        const string text = to_string(n);
        return Num(10 - (*max_element(text.begin(), text.end()) - '0'));
    });
    check_function(29837, 5000, [](ll n) {
        ll k = 0;
        while ((1LL << k) < n) k++;
        return Num(k);
    });
}

void test_logarithm_chains() {
    for (ll base = 2; base <= 10; base++)
        for (bool ending_with_n : {true, false})
            check_function(ending_with_n ? 28421 + (int)base : 28430 + (int)base, 3000, [&](ll n) {
                vector<string> parts{in_base(n, base)};
                for (ll x = n;;) {  // floor(log_b x), from a double that is checked
                    ll log = (ll)floor(std::log((double)x) / std::log((double)base) + 1e-9);
                    while (log > 0 && pow((double)base, (double)log) > (double)x) log--;
                    while (pow((double)base, (double)(log + 1)) <= (double)x) log++;
                    parts.push_back(in_base(log, base));
                    if ((x = log) <= 1) break;
                }
                if (ending_with_n) reverse(parts.begin(), parts.end());
                string text;
                for (const string &part : parts) text += part;
                return Num(stoll(text, nullptr, (int)base));
            });
}

void test_counts_of_zeros() {
    auto zeros = [](const string &text) { return Num((ll)count(text.begin(), text.end(), '0')); };
    BigInt factorial = 1, power = 1;
    check_function(27869, 1500, [&](ll n) {
        if (n > 1) factorial *= n;
        return zeros(factorial.to_string());
    });
    check_function(27870, 3000, [&](ll n) {
        if (n > 0) power *= 2;
        return zeros(power.to_string());
    });
    factorial = 1;
    check_function(27868, 1500, [&](ll n) {
        if (n > 1) factorial *= n;
        const string text = factorial.to_string();
        return Num((ll)(text.size() - 1 - text.find_last_not_of('0')));
    });
}

void test_roots_and_logarithms() {
    // the largest x with x^k <= bound, by bisection
    auto root = [](const BigInt &bound, ll k) {
        BigInt low = 0, step = 1;
        auto fits = [&](const BigInt &x) {
            BigInt power = 1;
            for (ll i = 0; i < k; i++) power *= x;
            return power <= bound;
        };
        while (fits(step)) step *= 2;
        for (; !step.is_zero(); step /= 2)
            if (fits(low + step)) low += step;
        return low;
    };
    auto digit = [&](ll n, ll k, ll base) {
        BigInt bound = n;
        for (ll i = 0; i < k * n; i++) bound *= base;
        return Num(root(bound, k).mod_small(base));
    };
    for (ll k = 3; k <= 9; k++) check_function(29680 + (int)k, 40, [&](ll n) { return digit(n, k, 10); });
    check_function(29691, 150, [&](ll n) { return digit(n, 2, 2); });
    check_function(29693, 100, [&](ll n) { return digit(n, 3, 2); });
    // long doubles have about 19 digits, and none of these is close to a half
    for (ll places : {3, 5, 7})
        check_function(27660 + (int)(places + 1) / 2, 20000, [&](ll n) {
            return Num((ll)llroundl(sqrtl((long double)n) * powl(10.0L, (long double)places)));
        });
    for (ll places : {5, 7})
        check_function(27665 + (int)(places - 5) / 2, 20000, [&](ll n) {
            return Num((ll)llroundl(log10l((long double)n) * powl(10.0L, (long double)places)));
        });
}

void test_searches() {
    auto digit_sum = [](ll n) {
        ll sum = 0;
        for (char c : to_string(n)) sum += c - '0';
        return sum;
    };
    check_all_up_to(28839, 1000000, [&](ll n) {
        const ll root = (ll)sqrt((double)digit_sum(n));
        return root * root == digit_sum(n);
    });
    set<ll> fibonacci;
    for (ll a = 1, b = 2; a < 100000000; swap(a, b), b += a) fibonacci.insert(a);
    check_all_up_to(28890, 1000000, [&](ll n) {
        ll product = 1;
        for (char c : to_string(n)) product *= c - '0';
        return fibonacci.count(product) > 0;
    });
    check_all_up_to(29772, 300000, [](ll n) { return has_all_digits_of(to_string(n * n), to_string(n)); }, 0);
    check_all_up_to(29776, 300000, [](ll n) { return has_all_digits_of(to_string(n * n * n), to_string(n)); }, 0);
    check_all_up_to(29778, 1000000, [](ll n) { return has_all_digits_of(to_string(n), to_string(n * n * n)); }, 0);
    check_all_up_to(29783, 3000000, [](ll n) { return has_none_of(to_string(n * n), to_string(n)); });
    check_all_up_to(30094, 3000000, [](ll n) { return is_palindrome(to_string(666 * n)); }, 0);
    // the definition, and not the automorphic numbers
    check_all_up_to(29943, 1000000, [](ll n) {
        const string text = to_string(n);
        return to_string(n * n).find(text) != string::npos && to_string(n * n * n).find(text) != string::npos;
    }, 0);
    check_search(29742, 1, 300000, [](ll n) { return !is_palindrome(to_string(n)); });
    check_search(29950, 1, 3000000, [](ll n) { return is_palindrome(to_string(n)) && to_string(n)[0] % 2 == 1; });
    check_search(29951, 0, 3000000, [](ll n) { return is_palindrome(to_string(n)) && to_string(n)[0] % 2 == 0; });
}

void test_far_palindromes() {
    // far out, the n-th one isn't a palindrome, and there are n of them up to it
    for (ll n : {1000000000000LL, 123456789012345LL}) {
        const Num value = term(29742, n);
        CHECK(!is_palindrome(value.to_string()));
        CHECK(is_palindrome(term(29742, n - 1).to_string()) == false);
        ll palindromes = 0;  // up to the value, by length and first half
        const string text = value.to_string();
        for (size_t length = 1; length < text.size(); length++) palindromes += 9 * (ll)pow(10, (length + 1) / 2 - 1);
        const string half = text.substr(0, (text.size() + 1) / 2);
        string mirror = half;
        mirror += string(half.rbegin() + (ll)(text.size() % 2), half.rend());
        palindromes += stoll(half) - (ll)pow(10, half.size() - 1) + (mirror <= text ? 1 : 0);
        CHECK_EQUAL(value.to_string(), to_string(n + palindromes));
    }
    for (ll n : {1000000000000LL, 98765432109876LL}) {  // odd ones: the first half counts in a base with 5 first digits
        const string text = term(29950, n).to_string();
        CHECK(is_palindrome(text) && text[0] % 2 == 1);
    }
}

void test_primes() {
    vector<ll> primes;
    vector<char> composite(3000000);
    for (ll p = 2; p < (ll)composite.size(); p++)
        if (!composite[p]) {
            primes.push_back(p);
            for (ll m = p * p; m < (ll)composite.size(); m += p) composite[m] = 1;
        }
    for (auto [id, exponent, all_in] : vector<array<ll, 3>>{{30081, 2, 1}, {30082, 3, 1}, {30088, 2, 0}, {30089, 3, 0}}) {
        vector<Num> expected;
        for (ll p : primes) {
            if (exponent == 3 && p > 2000000) break;  // so that p^3 fits
            const ll value = exponent == 2 ? p * p : p * p * p;
            const string text = to_string(value), digits = to_string(p);
            if (all_in ? has_all_digits_of(text, digits) : has_none_of(text, digits)) expected.push_back(value);
        }
        if (id == 30089) expected.resize(min<size_t>(expected.size(), 40));
        check_list((int)id, expected);
    }
    for (int exponent : {2, 3})
        check_function(exponent == 2 ? 29944 : 29946, 800, [&](ll n) {
            const string p = to_string(primes[n - 1]);
            ll k = 1;
            while (to_string(exponent == 2 ? k * k : k * k * k).find(p) == string::npos) k++;
            return Num(k);
        });
    check_function(29881, 5000, [](ll n) {
        ll sum = 0;
        for (ll d : divisors_of(n)) sum += moebius(n / d, no_limits).small() * (1 + __builtin_popcountll(d - 1) % 2);
        return Num(sum);
    });
}

void test_two_bell() {
    // the pieces, put together, are 121212..., and the digits of the n-th one add up to n
    const vector<Num> pieces = find_native(28359)->list(2000, no_limits);
    string together;
    for (size_t i = 0; i < pieces.size(); i++) {
        const string text = pieces[i].to_string();
        ll sum = 0;
        for (char c : text) sum += c - '0';
        CHECK_EQUAL(sum, (ll)i + 1);
        together += text;
    }
    for (size_t i = 0; i < together.size(); i++) CHECK(together[i] == (i % 2 == 0 ? '1' : '2'));
    CHECK_EQUAL(term(28359, 2000).to_string(), pieces.back().to_string());
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_quadratic_palindromes, test_maps_of_digits, test_logarithm_chains,
                                   test_counts_of_zeros,       test_roots_and_logarithms, test_searches,
                                   test_far_palindromes,       test_primes,           test_two_bell};
    return run_part(tests, argc, argv);
}
