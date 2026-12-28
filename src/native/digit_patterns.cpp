// The family DF, digit functions, part 3: periods of 1/n, concatenations, digit sums in all bases, and numbers with some
// pattern in their digits. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <cmath>
#include <numeric>

#include "native/constants.hpp"
#include "native/digit_tools.hpp"
#include "num/big_math.hpp"

using namespace digit_tools;

namespace {

// ---- numbers with some digits only ----

// How many numbers from 1 to x have only these digits, given in increasing order?
i128 count_with_only(i128 x, const string &digits) {
    if (x < 1) return 0;
    const string text = to_num(x).to_string();
    const ll nonzero = (ll)digits.size() - (digits[0] == '0');
    i128 count = 0, shorter = nonzero;  // with 1, 2, ... digits
    for (size_t length = 1; length < text.size(); length++, shorter *= (ll)digits.size()) count += shorter;
    for (size_t i = 0; i < text.size(); i++) {  // the same digits as x before place i, and a smaller one there
        i128 rest = 1;
        for (size_t j = i + 1; j < text.size(); j++) rest *= (ll)digits.size();
        for (char digit : digits)
            if (digit < text[i] && (i > 0 || digit != '0')) count += rest;
        if (digits.find(text[i]) == string::npos) return count;
    }
    return count + 1;
}

// the least x >= 0 with count(x) >= n
Num least_with_count(i128 n, i128 high, const function<i128(i128 x)> &count) {
    i128 low = -1;
    while (high - low > 1) {
        const i128 middle = low + (high - low) / 2;
        (count(middle) >= n ? high : low) = middle;
    }
    return to_num(high);
}

// A011539, numbers with a 9: https://oeis.org/A011539
Num with_a_9(const Num &n, Limits &) {
    return least_with_count(n.small(), (i128)10 * n.small() + 9, [](i128 x) { return x - count_with_only(x, "012345678"); });
}

// A007928, numbers with an even digit, from 0 on: https://oeis.org/A007928
Num with_an_even_digit(const Num &n, Limits &) {
    return least_with_count(n.small(), (i128)10 * n.small(), [](i128 x) { return x + 1 - count_with_only(x, "13579"); });
}

// A007929, the odd ones among them: https://oeis.org/A007929
Num odd_with_an_even_digit(const Num &n, Limits &) {
    return least_with_count(n.small(), (i128)40 * n.small(), [](i128 x) { return (x + 1) / 2 - count_with_only(x, "13579"); });
}

// A007417, numbers with an even number of zeros at the end in ternary: https://oeis.org/A007417
Num even_power_of_3(const Num &n, Limits &) {
    return least_with_count(n.small(), (i128)2 * n.small(), [](i128 x) {
        i128 count = 0;
        for (int sign = 1; x > 0; x /= 3, sign = -sign) count += sign * x;
        return count;
    });
}

// A007284, numbers with only the digits 0, 1, 3 and 8: n in base 4, with these digits: https://oeis.org/A007284
Num symmetric_digits(const Num &n, Limits &limits) {
    string text;
    for (ll digit : to_base(n.to_big(), 4, limits)) text += "0138"[digit];
    return from_text(reversed(text));
}

// A006995, palindromes in binary, from 0 on: https://oeis.org/A006995
// 2^(h - 1) of them have 2h - 1 digits, and as many have 2h. The first h digits decide the rest.
Num binary_palindrome(const Num &n, Limits &) {
    if (n == Num(1)) return 0;
    ll rest = n.small() - 2, half = 1, odd = 1;  // half = 2^(h - 1)
    while (rest >= half) {
        rest -= half;
        if (!odd) half *= 2;
        odd = !odd;
    }
    const ll first = half + rest;
    Num value = first;
    for (ll left = odd ? first / 2 : first; left > 0; left /= 2) value = value * 2 + left % 2;
    return value;
}

// A014186 to A014188, powers of the palindromes 0, 1, 2, ...
Num palindrome_power(ll index, ll exponent, Limits &limits) {
    return big_pow(compute_native(*find_native(2113), index + 1, limits).to_big(), exponent, limits);  // A002113
}

// ---- changing the digits of n ----

// A007954, the product of the digits of n: https://oeis.org/A007954
Num digit_product(const Num &n, Limits &limits) {
    ll count[10]{};
    for (char c : n.to_string()) count[c - '0']++;
    if (count[0]) return 0;
    return big_pow(2, count[2] + 2 * count[4] + count[6] + 3 * count[8], limits) *
           big_pow(3, count[3] + count[6] + 2 * count[9], limits) * big_pow(5, count[5], limits) * big_pow(7, count[7], limits);
}

// A014257, the product of the digits of 2^n: https://oeis.org/A014257
Num digit_product_of_power(const Num &n, Limits &limits) {
    if (n.small() >= 63) {  // most of the time, one of the last 18 digits is a 0
        const string end = to_string(1000000000000000000 + pow_mod(2, n.small(), 1000000000000000000));
        if (end.find('0', 1) != string::npos) return 0;
    }
    return digit_product(big_pow(2, n.small(), limits), limits);
}

// A007745, A008467 to A008469: the larger digit of n and n^k at each place, in base 2 or 3: https://oeis.org/A008467
Num or_with_power(const Num &n, ll k, ll base, Limits &limits) {
    vector<ll> a = to_base(big_pow(n.to_big(), k, limits), base, limits), b = to_base(n.to_big(), base, limits);
    if (a.size() < b.size()) a.resize(b.size());
    for (size_t i = 0; i < b.size(); i++) a[i] = max(a[i], b[i]);
    return from_base(a, base, limits);
}

// A008687, the ones of -n in two's complement, without those that only repeat the sign: https://oeis.org/A008687
// That is n - 1 with all bits flipped, and a 1 for the sign.
Num ones_of_negative(const Num &n, Limits &) {
    if (n.is_zero()) return 0;
    ll ones = 1;
    for (ll rest = n.small() - 1; rest > 0; rest /= 2) ones += rest % 2 == 0;
    return ones;
}

// A010078, -n in two's complement with as few digits as possible: https://oeis.org/A010078
Num shortest_negative(const Num &n, Limits &) {
    i128 power = 1;  // the least power of 2 that is at least n
    while (power < n.small()) power *= 2;
    return to_num((n == Num(1) ? 2 : 2 * power) - n.small());
}

// A010371, the segments that light up for n on a display where 7 has 4: https://oeis.org/A010371
Num segments_with_long_7(const Num &n, Limits &) {
    static const int SEGMENTS[]{6, 2, 5, 5, 4, 5, 6, 4, 7, 6};
    ll total = 0;
    for (char c : n.to_string()) total += SEGMENTS[c - '0'];
    return total;
}

// A014577, the turns of the dragon curve: whether the odd part of n + 1 is 1 mod 4: https://oeis.org/A014577
Num paper_folding(const Num &n, Limits &) {
    const unsigned long long m = (unsigned long long)n.small() + 1;
    return (m >> __builtin_ctzll(m)) % 4 == 1;
}

// A010059, 1 if n has an even number of ones in binary: https://oeis.org/A010059
Num is_evil(const Num &n, Limits &limits) { return 1 - binary_ones(n, limits).small() % 2; }

// ---- other place values ----

// A007961, n written with the place values ..., 9, 4, 1, where each digit is as large as possible: https://oeis.org/A007961
Num in_squares(const Num &n, Limits &limits) {
    ll rest = n.small();
    string text;
    for (ll k = isqrt(rest); k >= 1; k--) {
        text += char('0' + rest / (k * k));
        rest %= k * k;
    }
    limits.tick((ll)text.size());
    return Num(text);
}

// A014418, n written with the Catalan numbers 1, 2, 5, 14, ... as place values: https://oeis.org/A014418
Num in_catalan_numbers(const Num &n, Limits &limits) {
    vector<ll> places;
    for (ll k = 1; k <= 35 && catalan(k, limits).small() <= n.small(); k++) places.push_back(catalan(k, limits).small());
    string text;
    ll rest = n.small();
    for (auto place = places.rbegin(); place != places.rend(); ++place) {
        text += char('0' + rest / *place);
        rest %= *place;
    }
    return from_text(text);
}

// A014368, b and c one after the other, where n = binomial(b, 2) + c and b > c >= 0: https://oeis.org/A014368
Num in_binomials(const Num &n, Limits &) {
    ll b = isqrt(2 * n.small());
    while (b * (b + 1) / 2 <= n.small()) b++;
    while (b * (b - 1) / 2 > n.small()) b--;
    return Num(to_string(b) + to_string(n.small() - b * (b - 1) / 2));
}

// ---- concatenations ----

// from, from + step, ..., to
void append_numbers(string &text, ll from, ll to, ll step) {
    for (ll k = from; step > 0 ? k <= to : k >= to; k += step) text += to_string(k);
}

// A007907: 1, 2, ..., ceil(n/2), then floor(n/2), ..., 2, 1: https://oeis.org/A007907
Num up_and_down(const Num &n, Limits &) {
    string text;
    append_numbers(text, 1, (n.small() + 1) / 2, 1);
    append_numbers(text, n.small() / 2, 1, -1);
    return Num(text);
}
// A007908: 1, 2, ..., n: https://oeis.org/A007908
Num up(const Num &n, Limits &) {
    string text;
    append_numbers(text, 1, n.small(), 1);
    return Num(text);
}
// A007942: n, ..., 2, 1, 2, ..., n: https://oeis.org/A007942
Num down_and_up(const Num &n, Limits &) {
    string text;
    append_numbers(text, n.small(), 1, -1);
    append_numbers(text, 2, n.small(), 1);
    return Num(text);
}
// A007943: 1, 3, ..., 2n - 1, 2n, ..., 4, 2: https://oeis.org/A007943
Num odd_up_even_down(const Num &n, Limits &) {
    string text;
    append_numbers(text, 1, 2 * n.small() - 1, 2);
    append_numbers(text, 2 * n.small(), 2, -2);
    return Num(text);
}

// A007923, the next n digits of 123456789123456789...: https://oeis.org/A007923
Num cycling_digits(const Num &n, Limits &) {
    const ll before = n.small() * (n.small() - 1) / 2;
    string text;
    for (ll i = 0; i < n.small(); i++) text += char('1' + (before + i) % 9);
    return Num(text);
}

// A007796 and A007797: the numbers in a list in pairs, the second one of each pair first: https://oeis.org/A007797
vector<Num> reversed_pairs(const vector<ll> &numbers) {
    vector<Num> pairs;
    for (size_t i = 0; i + 1 < numbers.size(); i += 2) pairs.push_back(Num(to_string(numbers[i + 1]) + to_string(numbers[i])));
    return pairs;
}
vector<Num> prime_pairs(ll last, Limits &limits) { return reversed_pairs(first_primes(2 * last, limits)); }
vector<Num> prime_pairs_from_1(ll last, Limits &limits) {
    vector<ll> numbers = first_primes(2 * last - 1, limits);
    numbers.insert(numbers.begin(), 1);
    return reversed_pairs(numbers);
}

// A008351 and A008352: the two terms before, one after the other: https://oeis.org/A008351
vector<Num> joined(ll count, bool newest_first, Limits &limits) {
    string before = "1", term = "2";
    vector<Num> all{1, 2};
    while ((ll)all.size() < count) {
        const string next = newest_first ? term + before : before + term;
        before = term, term = next;
        limits.check_digits((double)term.size());
        limits.tick((ll)term.size());
        all.push_back(Num(term));
    }
    all.resize(count);
    return all;
}

// ---- periods ----

// A007732 to A007740, the length of the period of 1/n in a base, 1 if it ends: https://oeis.org/A007732
Num period_of_inverse(const Num &n, ll base, Limits &limits) {
    ll m = n.small();
    for (ll common; (common = gcd(m, base)) > 1;) m /= common;
    return order_of(base, m, limits);
}

// ---- first digits of large numbers ----

// A number between low 10^exponent and high 10^exponent. Both have about 60 digits, so millions of multiplications don't
// change the first digits.
struct Rough {
    BigInt low = 1, high = 1;
    ll exponent = 0;

    void shorten() {
        const ll extra = high.size() - 60;
        if (extra < 10) return;
        BigInt unit = 1;
        for (ll i = 0; i < extra; i++) unit *= 10;
        low /= unit;
        high = high / unit + BigInt(1);
        exponent += extra;
    }
    Rough operator*(const Rough &other) const {
        Rough product{low * other.low, high * other.high, exponent + other.exponent};
        product.shorten();
        return product;
    }
    ll first_digit() const {
        const string a = low.to_string(), b = high.to_string();
        if (a.size() != b.size() || a[0] != b[0]) throw EvalError(Failure::Internal, "the first digit isn't certain");
        return a[0] - '0';
    }
    ll digits() const {
        if (low.size() != high.size()) throw EvalError(Failure::Internal, "the number of digits isn't certain");
        return (ll)high.size() + exponent;
    }
};

// A008952, the first digit of 2^n: https://oeis.org/A008952
Num first_digit_of_power(const Num &n, Limits &) {
    Rough result, square{2, 2, 0};
    for (ll rest = n.small(); rest > 0; rest /= 2) {
        if (rest % 2) result = result * square;
        square = square * square;
    }
    return result.first_digit();
}

// A008905, the first digit of n!, and A008906, its digits without the zeros at the end: https://oeis.org/A008906
vector<Num> factorials(ll last, bool first_digits, Limits &limits) {
    vector<Num> all;
    Rough factorial;
    ll zeros = 0;
    for (ll k = 0; k <= last; k++) {
        if (k > 0) factorial = factorial * Rough{k, k, 0};
        for (ll rest = k; rest > 0 && rest % 5 == 0; rest /= 5) zeros++;
        limits.tick(20);
        all.push_back(first_digits ? factorial.first_digit() : factorial.digits() - zeros);
    }
    return all;
}

// A008904, the last digit of n! that isn't 0: https://oeis.org/A008904
// Without its factors 5, n! is (-1)^(n/5) (n mod 5)! mod 5 times the same for floor(n/5). Then it still has to be divided
// by 2 for each 5, and 1/2 = 3 mod 5. The digit is even for n >= 2.
Num last_nonzero_of_factorial(const Num &n, Limits &) {
    if (n < Num(2)) return 1;
    static const int FACTORIALS[]{1, 1, 2, 1, 4};  // mod 5
    ll digit = 1;
    for (ll rest = n.small(); rest > 0; rest /= 5) {
        digit = digit * FACTORIALS[rest % 5] % 5;
        const ll fives = rest / 5;
        if (fives % 2) digit = digit * 4 % 5;
        digit = digit * pow_mod(3, fives, 5) % 5;
    }
    return digit % 2 ? digit + 5 : digit;
}

// A008953, the first digit of n (n + 1) / 2: https://oeis.org/A008953
Num first_digit_of_triangular(const Num &n, Limits &) { return (n * (n + 1) / 2).to_string()[0] - '0'; }

// ---- digit sums ----

ll digit_sum_in_base(ll n, ll base) {
    ll sum = 0;
    for (; n > 0; n /= base) sum += n % base;
    return sum;
}

// The digit sums of n in the bases 2 to n - 1 that belong, each one changed first: https://oeis.org/A014837
Num sum_over_bases(const Num &n, const vector<ll> &bases, ll (*change)(ll sum, ll base), Limits &limits) {
    ll total = 0;
    for (ll base : bases) total += change(digit_sum_in_base(n.small(), base), base);
    limits.tick(4 * (ll)bases.size());
    return total;
}

vector<ll> all_bases(ll n, Limits &limits) {
    limits.tick(n);
    vector<ll> bases(max(n - 2, 0LL));
    iota(bases.begin(), bases.end(), 2);
    return bases;
}
vector<ll> prime_bases(ll n, Limits &limits) { return primes_up_to(n - 1, limits); }
vector<ll> prime_power_bases(ll n, Limits &limits) {
    vector<ll> bases;
    for (ll p : primes_up_to(n - 1, limits))
        for (ll q = p; q < n; q *= p) bases.push_back(q);
    return bases;
}
vector<ll> coprime_bases(ll n, Limits &limits) {
    limits.tick(20 * n);
    vector<ll> bases;
    for (ll base = 2; base < n; base++)
        if (gcd(base, n) == 1) bases.push_back(base);
    return bases;
}

ll same(ll sum, ll) { return sum; }
ll mod_base(ll sum, ll base) { return sum % base; }

// A007471, the least s where the digit sum of n s is s, or 0: https://oeis.org/A007471
Num own_digit_sum(const Num &n, Limits &) {
    // n s has at most 22 digits for s <= 198, so s can't be larger
    for (ll s = 1; s <= 198; s++) {
        ll sum = 0;
        for (i128 rest = (i128)n.small() * s; rest > 0; rest /= 10) sum += (ll)(rest % 10);
        if (sum == s) return s;
    }
    return 0;
}

// A007605, A007652 and A014499: something about each prime
ComputeAll of_primes(ll (*f)(ll p)) {
    return [f](ll last, Limits &limits) {
        vector<Num> all;
        for (ll p : first_primes(last, limits)) all.push_back(f(p));
        return all;
    };
}
ll sum_of_digits(ll x) { return digit_sum_in_base(x, 10); }
ll last_digit(ll x) { return x % 10; }
ll ones_in_binary(ll x) { return digit_sum_in_base(x, 2); }

// A007513, the first of n primes in a row where the first and the last have the same digit sum: https://oeis.org/A007513
Num same_digit_sum(const Num &n, Limits &limits) {
    for (ll count = n.small() + 1000;; count *= 2) {
        const vector<ll> primes = first_primes(count, limits);
        for (size_t i = 0; i + n.small() <= primes.size(); i++) {
            limits.tick(10);
            if (sum_of_digits(primes[i]) == sum_of_digits(primes[i + n.small() - 1])) return primes[i];
        }
    }
}

// Self or Colombian numbers: those that aren't m plus the digit sum of m: https://oeis.org/A010061
NativeSequence self_numbers(int id, ll base) {
    auto block = [base](ll low, ll high) {
        vector<char> marks(high - low, true);
        for (ll m = max(low - 64 * (base - 1), 1LL); m < high; m++) {
            const ll value = m + digit_sum_in_base(m, base);
            if (value >= low && value < high) marks[value - low] = false;
        }
        return marks;
    };
    return {.id = id, .offset = 1, .largest = 5000000,
            .compute = [=](const Num &n, Limits &limits) -> Num { return nth_by_sweep(n.small(), 1, block, limits); },
            .method = "Goes through all numbers m and crosses out m plus its digit sum in base " + to_string(base) + ".",
            .list = [=](ll n, Limits &limits) { return list_by_sweep(n, 1, block, limits); }};
}

// ---- iterations ----

// A007396 to A007399: adds a number, then writes the digits backward: https://oeis.org/A007396
template <int ADDED>
string add_then_reverse(const string &term, ll, Limits &) { return strip_zeros(reversed(to_string(stoll(term) + ADDED))); }

// A007651: each run of equal digits becomes the digit, then its length: https://oeis.org/A007651
string say_digit_first(const string &term, ll, Limits &) { return reversed(say(reversed(term), 10)); }

// A007890: how often each digit is there, from 9 to 0: https://oeis.org/A007890
string summarize(const string &term, ll, Limits &) {
    string sorted = term;
    sort(sorted.rbegin(), sorted.rend());
    return say(sorted, 10);
}

string to_octal(const string &term, ll, Limits &limits) { return written_in_base(Num(term), 8, limits).to_string(); }
string to_binary(const string &term, ll, Limits &limits) { return written_in_base(Num(term), 2, limits).to_string(); }

BigInt read_in_base(const string &text, ll base, Limits &limits) {
    vector<ll> digits;
    for (char c : reversed(text)) digits.push_back(c - '0');
    return from_base(digits, base, limits);
}
// A008560 and A008561: read in base 3, written in base 2: https://oeis.org/A008560
string from_ternary_to_binary(const string &term, ll, Limits &limits) {
    return written_in_base(read_in_base(term, 3, limits), 2, limits).to_string();
}
// A014118: written in base 2, read in base 3: https://oeis.org/A014118
string binary_read_in_ternary(const string &term, ll k, Limits &limits) {
    return read_in_base(to_binary(term, k, limits), 3, limits).to_string();
}

// A014259 and A014260: the last term and the one before it, one of them backward: https://oeis.org/A014259
vector<Num> half_iccanobif(ll last, bool newest_backward, Limits &limits) {
    vector<string> all{"0", "1"};
    while ((ll)all.size() <= last) {
        const string &a = all[all.size() - 1], &b = all[all.size() - 2];
        all.push_back(newest_backward ? add_text(strip_zeros(reversed(a)), b) : add_text(a, strip_zeros(reversed(b))));
        limits.tick((ll)all.back().size());
    }
    vector<Num> result;
    for (ll k = 0; k <= last; k++) result.push_back(Num(all[k]));
    return result;
}

// A011375, the digits of the terms of A006960, Reverse and Add from 196: https://oeis.org/A011375
vector<Num> reverse_and_add_lengths(ll last, Limits &limits) {
    vector<Num> lengths;
    for (string term = "196"; (ll)lengths.size() <= last; term = add_text(term, strip_zeros(reversed(term)))) {
        lengths.push_back((ll)term.size());
        limits.tick(2 * (ll)term.size());
    }
    return lengths;
}

// How often each digit from 0 to 9 is in x, in 6 bits each
unsigned long long digit_counts(ll x) {
    unsigned long long counts = 0;
    for (; x > 0; x /= 10) counts += 1ULL << (6 * (x % 10));
    return counts;
}

// A014563: a(n + 1) is the least number above a(n) with all digits of a(n)^2 in its square: https://oeis.org/A014563
vector<Num> digits_contained(ll last, Limits &limits) {
    constexpr unsigned long long HIGH_BITS = 0x820820820820820;  // the highest of each 6 bits
    vector<Num> all{1};
    for (ll x = 1; (ll)all.size() <= last; all.push_back(x)) {
        const unsigned long long needed = digit_counts(x * x);
        do {
            x++;
            limits.tick(10);
        } while ((((digit_counts(x * x) | HIGH_BITS) - needed) & HIGH_BITS) != HIGH_BITS);  // no digit is missing
    }
    return all;
}

// ---- searches ----

// A007356, the k where 2^k contains 666: https://oeis.org/A007356
vector<Num> apocalyptic(ll last, Limits &limits) {
    constexpr ll PART = 1000000000000000000;
    vector<ll> parts{1};  // 2^k, 18 digits each, the lowest first
    vector<Num> found;
    for (ll k = 1; (ll)found.size() < last; k++) {
        ll carry = 0;
        for (ll &part : parts) {
            part = 2 * part + carry;
            carry = part >= PART;
            if (carry) part -= PART;
        }
        if (carry) parts.push_back(carry);
        int sixes = 0;  // in a row, from the last digit on, also across parts
        for (size_t i = 0; i < parts.size() && sixes < 3; i++) {
            ll rest = parts[i];
            for (int place = 0; place < 18 && sixes < 3; place++, rest /= 10) sixes = rest % 10 == 6 ? sixes + 1 : 0;
            limits.tick(18);
        }
        if (sixes == 3) found.push_back(k);
    }
    return found;
}

// A007627, primitive modest numbers a 10^k + b with b < 10^k, a < b coprime, and remainder a mod b: https://oeis.org/A007627
// So b divides a (10^k - 1), and then 10^k - 1. Goes through those with 2, 3, ... digits.
vector<Num> primitive_modest(ll last, Limits &limits) {
    vector<ll> found;
    for (int digits = 2; (ll)found.size() < last; digits++) {
        vector<ll> group;
        for (int k = 1; k < digits; k++) {
            const ll ten = power(10, k), low = power(10, digits - k - 1);  // a has digits - k digits
            vector<ll> divisors{1};
            for (auto [p, e] : factorize(ten - 1, limits))
                for (size_t i = 0, size = divisors.size(); i < size; i++)
                    for (ll j = 0, q = divisors[i]; j < e; j++) divisors.push_back(q *= p);
            for (ll b : divisors)
                for (ll a = low; a < min(10 * low, b); a++) {
                    limits.tick(10);
                    if (gcd(a, b) == 1) group.push_back(a * ten + b);
                }
        }
        sort(group.begin(), group.end());
        group.erase(unique(group.begin(), group.end()), group.end());
        found.insert(found.end(), group.begin(), group.end());
    }
    return vector<Num>(found.begin(), found.begin() + last);
}

// A007628, primes with only the digits 0, 1, 3 and 8 that are another prime backward: https://oeis.org/A007628
vector<Num> reflectable_emirps(ll last, Limits &limits) {
    vector<Num> found;
    for (ll n = 1; (ll)found.size() < last; n++) {
        if (n % 4 != 1 && n % 4 != 2) continue;  // a prime above 10 ends in 1 or 3 here
        const Num x = symmetric_digits(n, limits), backward = written_backward(x, limits);
        limits.tick(200);
        if (x != backward && is_prime(x.small()) && is_prime(backward.small())) found.push_back(x);
    }
    return found;
}

// A008920, the numbers j + (j backward), where j = |i - (i backward)|: https://oeis.org/A008920
// For i with L digits, j is the sum of d(k) (10^(L - 1 - k) - 10^k) over the places k in the first half, where the d(k)
// are differences of digits. The entry says that j is at least 9 10^(L/2 - 1) if it isn't 0. So for j < 10^m, L is at
// most 2m + 1, and it is enough to try the differences that can still lead to a j up to the bound.
vector<Num> conway_differences(ll last, Limits &limits) {
    for (int m = 3;; m++) {
        const i128 bound = power(10, m);
        vector<ll> found{0};
        for (int length = 2; length <= 2 * m + 1; length++) {
            vector<i128> weight, rest;  // rest = the most that the places after this one can change
            for (int k = 0; k < length / 2; k++) {
                i128 high = 1, low = 1;
                for (int i = 0; i < length - 1 - k; i++) high *= 10;
                for (int i = 0; i < k; i++) low *= 10;
                weight.push_back(high - low);
            }
            rest.assign(weight.size(), 0);
            for (size_t k = weight.size() - 1; k > 0; k--) rest[k - 1] = rest[k] + 9 * weight[k];
            function<void(size_t, i128)> choose = [&](size_t k, i128 sum) {
                limits.tick(5);
                if (k == weight.size()) {
                    if (sum <= 0 || sum >= bound) return;
                    const ll j = (ll)sum, total = j + stoll(reversed(to_string(j)));
                    if (total < bound) found.push_back(total);
                    return;
                }
                for (int d = -9; d <= 9; d++) {
                    const i128 next = sum + d * weight[k];
                    if (next + rest[k] > 0 && next - rest[k] < bound) choose(k + 1, next);
                }
            };
            choose(0, 0);
        }
        sort(found.begin(), found.end());
        found.erase(unique(found.begin(), found.end()), found.end());
        if ((ll)found.size() >= last) return vector<Num>(found.begin(), found.begin() + last);
    }
}

// A012212, squarefree palindromes over {0, 1, 2} with 2n + 1 letters: https://oeis.org/A012212
// Without its first and last letter, such a word is one too, so this adds a letter at both ends. A new square then starts
// at one end, or ends at the other, which is the same because of the symmetry. Words that only differ in the names of the
// letters are counted together: 3 choices for the middle, then 2 for the letter next to it.
vector<Num> squarefree_palindromes(ll last, Limits &limits) {
    vector<ll> count(last + 1);
    count[0] = 3;
    string half = "0";  // from the middle to the end
    function<void()> extend = [&]() {
        const ll n = (ll)half.size() - 1;
        if (n > 0) count[n] += 6;
        if (n == last) return;
        for (char letter : n == 0 ? string("1") : string("012")) {
            half += letter;
            const ll end = n + 1;
            auto at = [&](ll i) { return half[i < 0 ? -i : i]; };  // the whole word, with the middle at 0
            bool square = false;
            for (ll size = 1; size <= end && !square; size++) {
                square = true;
                for (ll i = 0; i < size && square; i++) square = at(end - i) == at(end - i - size);
            }
            limits.tick(4 * end);
            if (!square) extend();
            half.pop_back();
        }
    };
    extend();
    return vector<Num>(count.begin(), count.end());
}

// A014777, the first place of n in the digits of pi after the point: https://oeis.org/A014777
vector<Num> places_in_pi(ll last, Limits &limits) {
    const size_t longest = to_string(last).size();
    for (ll digits = 200 + 20 * (last + 1);; digits *= 2) {
        const optional<BigInt> value = digits_up_to(evaluate("pi", Precision::at_least(digits + 20, limits)), 10, digits);
        if (!value) continue;
        const string text = value->to_string();  // starts with the 3 before the point
        vector<ll> first(last + 1);
        ll missing = last + 1;
        for (size_t length = 1; length <= longest; length++) {
            limits.tick((ll)text.size());
            for (size_t at = 1; at + length <= text.size(); at++) {
                if (text[at] == '0' && length > 1) continue;
                ll x = 0;
                for (size_t i = 0; i < length; i++) x = 10 * x + (text[at + i] - '0');
                if (x <= last && !first[x]) first[x] = (ll)at, missing--;
            }
        }
        if (missing == 0) return vector<Num>(first.begin(), first.end());
    }
}

// A011545, floor(10^n pi): https://oeis.org/A011545
Num pi_to_places(const Num &n, Limits &limits) {
    for (ll extra = 20;; extra *= 2) {
        const Precision precision = Precision::at_least(n.small() + extra, limits);
        if (const optional<BigInt> value = digits_up_to(evaluate("pi", precision), 10, n.small())) return *value;
    }
}

// A016038, numbers that aren't palindromes in any base from 2 to n - 2: https://oeis.org/A016038
// Those above 6 are primes, says the entry. For a prime p, a base above sqrt(p) gives two digits d d, so p = d (b + 1),
// which only works for b = p - 1.
vector<Num> never_palindromes(ll last, Limits &limits) {
    vector<Num> found{0, 1, 2, 3, 4, 6};
    auto palindrome_in = [](ll p, ll base) {
        ll rest = p, backward = 0;
        if (p % base == 0) return false;
        while (rest > backward) backward = backward * base + rest % base, rest /= base;
        return rest == backward || rest == backward / base;
    };
    for (ll p = 7; (ll)found.size() < last; p = next_prime(p)) {
        bool never = true;
        for (ll base = 2; base * base <= p && never; base++) never = !palindrome_in(p, base), limits.tick(8);
        if (never) found.push_back(p);
    }
    found.resize(last);
    return found;
}

}  // namespace

vector<NativeSequence> digit_patterns() {
    vector<NativeSequence> all{
        {6995, 1, 4000000000000000000, binary_palindrome,
         "Counts the binary palindromes with 1, 2, 3, ... digits, then mirrors the right first half."},
        {7284, 0, nullopt, symmetric_digits, "Writes n in base 4 with the digits 0, 1, 3 and 8."},
        {7417, 1, 1000000000000000000, even_power_of_3,
         "Finds a(n) by bisection, counting the numbers up to x with x - floor(x/3) + floor(x/9) - ..."},
        {7471, 1, ANY_64_BIT, own_digit_sum, "Tries each s from 1 to 198."},
        {7513, 1, 1000000, same_digit_sum, "Lists primes and compares the digit sums of those n - 1 places apart."},
        {7745, 1, nullopt, [](const Num &n, Limits &limits) { return or_with_power(n, 2, 2, limits); },
         "Compares n and n^2 place by place in binary."},
        {8467, 1, nullopt, [](const Num &n, Limits &limits) { return or_with_power(n, 2, 3, limits); },
         "Compares n and n^2 place by place in ternary."},
        {8468, 1, nullopt, [](const Num &n, Limits &limits) { return or_with_power(n, 3, 2, limits); },
         "Compares n and n^3 place by place in binary."},
        {8469, 1, nullopt, [](const Num &n, Limits &limits) { return or_with_power(n, 3, 3, limits); },
         "Compares n and n^3 place by place in ternary."},
        {7907, 1, 203000, up_and_down, "Writes 1, 2, ..., ceil(n/2), floor(n/2), ..., 1 one after the other."},
        {7908, 1, 185000, up, "Writes 1, 2, ..., n one after the other."},
        {7923, 1, 1000000, cycling_digits, "a(n) starts at place n (n - 1) / 2 of 123456789123456789..."},
        {7928, 1, 1000000000000000000, with_an_even_digit,
         "Finds a(n) by bisection, counting the numbers up to it with only odd digits."},
        {7929, 1, 1000000000000000000, odd_with_an_even_digit,
         "Finds a(n) by bisection, counting the numbers up to it with only odd digits."},
        {7942, 1, 101000, down_and_up, "Writes n, ..., 2, 1, 2, ..., n one after the other."},
        {7943, 1, 92000, odd_up_even_down, "Writes 1, 3, ..., 2n - 1, 2n, ..., 4, 2 one after the other."},
        {7954, 0, nullopt, digit_product, "Counts each digit of n and multiplies powers of 2, 3, 5 and 7."},
        {7961, 1, 999999999999, in_squares, "Takes away the largest square as often as it goes, then the next one, and so on."},
        {8687, 0, ANY_64_BIT, ones_of_negative, "Counts the zeros of n - 1 in binary, and one more for the sign."},
        {8904, 0, ANY_64_BIT, last_nonzero_of_factorial,
         "Computes n! without its factors 5 mod 5 from the digits of n in base 5, then divides by 2 for each 5."},
        {8952, 0, ANY_64_BIT, first_digit_of_power, "Squares and multiplies lower and upper bounds with 60 digits."},
        {8953, 1, nullopt, first_digit_of_triangular, "The first decimal digit of n (n + 1) / 2."},
        {8963, 0, 4000000, [](const Num &n, Limits &limits) -> Num { return fibonacci(n, limits).to_string()[0] - '0'; },
         "Computes the Fibonacci number F(n), then takes its first decimal digit."},
        {10059, 0, nullopt, is_evil, "1 minus the number of ones of n in binary mod 2."},
        {10078, 1, ANY_64_BIT, shortest_negative, "2^(k + 1) - n for the least 2^k that is at least n."},
        {10371, 0, nullopt, segments_with_long_7, "Adds up the segments of each decimal digit of n."},
        {11539, 1, 1000000000000000000, with_a_9, "Finds a(n) by bisection, counting the numbers up to it without a 9."},
        {11549, 0, 499999, [](const Num &n, Limits &limits) -> Num {
             return big_root(big_pow(10, 2 * n.small(), limits) * 3, 2, limits);
         }, "The integer square root of 3 10^(2n)."},
        {14186, 1, nullopt, [](const Num &n, Limits &limits) { return palindrome_power(n.small() - 1, 2, limits); },
         "Finds the palindrome by counting those of each length, then squares it."},
        {14187, 0, nullopt, [](const Num &n, Limits &limits) { return palindrome_power(n.small(), 3, limits); },
         "Finds the palindrome by counting those of each length, then takes its cube."},
        {14188, 0, nullopt, [](const Num &n, Limits &limits) { return palindrome_power(n.small(), 4, limits); },
         "Finds the palindrome by counting those of each length, then takes its fourth power."},
        {14257, 0, 3000000, digit_product_of_power,
         "0 if one of the last 18 digits of 2^n is 0, otherwise the product of all of them."},
        {14368, 1, 1000000000000000000, in_binomials, "Finds the largest b with b (b - 1) / 2 up to n, and writes the rest after it."},
        {14418, 0, 3000000000000000000, in_catalan_numbers,
         "Takes away the largest Catalan number as often as it goes, then the next one, and so on."},
        {14577, 0, ANY_64_BIT, paper_folding, "1 if n + 1 without its factors 2 is 1 mod 4, otherwise 0."},
    };
    for (auto [id, base] : vector<pair<int, ll>>{
             {7732, 10}, {7734, 3}, {7735, 4}, {7736, 5}, {7737, 6}, {7738, 7}, {7739, 8}, {7740, 9}})
        all.push_back({id, 1, 1000000000000000000,
                       [base](const Num &n, Limits &limits) { return period_of_inverse(n, base, limits); },
                       "The order of " + to_string(base) + " mod m, where m is n without the prime factors of " +
                           to_string(base) + ", from Carmichael's lambda(m)."});
    for (auto [id, factor] : vector<pair<int, int>>{{9440, 6}, {9441, 7}, {9470, 8}, {9474, 9}})
        all.push_back({id, 1, nullopt,
                       [factor](const Num &n, Limits &) { return Num(n.to_string() + (n * factor).to_string()); },
                       "Writes n and " + to_string(factor) + "n one after the other."});
    for (auto [id, base] : vector<pair<int, ll>>{{10061, 2}, {10064, 4}, {10067, 6}, {10070, 8}})
        all.push_back(self_numbers(id, base));

    using Bases = vector<ll> (*)(ll n, Limits &limits);
    auto over_bases = [&](int id, Bases bases, ll (*change)(ll, ll), bool mod_n_at_end, const string &method) {
        all.push_back({id, 3, 10000000,
                       [=](const Num &n, Limits &limits) {
                           const Num sum = sum_over_bases(n, bases(n.small(), limits), change, limits);
                           return mod_n_at_end ? Num(sum.small() % n.small()) : sum;
                       },
                       method});
    };
    over_bases(14836, all_bases, same, true, "Adds up the digits of n in every base from 2 to n - 1, mod n.");
    over_bases(14837, all_bases, same, false, "Adds up the digits of n in every base from 2 to n - 1.");
    over_bases(14838, prime_bases, same, false, "Adds up the digits of n in every prime base below n.");
    over_bases(14839, prime_power_bases, same, false, "Adds up the digits of n in every prime power base below n.");
    over_bases(14840, coprime_bases, same, false, "Adds up the digits of n in every base below n that is coprime to n.");
    over_bases(14841, all_bases, mod_base, false, "Adds up the digit sums of n mod the base, for every base from 2 to n - 1.");

    all.push_back(from_list(7605, 1, 5000000, of_primes(sum_of_digits), "Sieves the first n primes, and adds up the digits."));
    all.push_back(from_list(7652, 1, 5000000, of_primes(last_digit), "Sieves the first n primes, and takes the last digit."));
    all.push_back(from_list(14499, 1, 5000000, of_primes(ones_in_binary),
                            "Sieves the first n primes, and counts the ones in binary."));
    all.push_back(from_list(7796, 1, 2000000, prime_pairs_from_1, "Sieves the primes and writes them in pairs, after a 1."));
    all.push_back(from_list(7797, 1, 2000000, prime_pairs, "Sieves the primes and writes them in pairs."));
    all.push_back(from_list(8905, 0, 5000000, [](ll n, Limits &limits) { return factorials(n, true, limits); },
                            "Multiplies lower and upper bounds with 60 digits by 1, 2, ..., n."));
    all.push_back(from_list(8906, 0, 5000000, [](ll n, Limits &limits) { return factorials(n, false, limits); },
                            "Multiplies lower and upper bounds with 60 digits by 1, 2, ..., n, and counts the factors 5."));
    all.push_back(from_list(8351, 1, 30, [](ll n, Limits &limits) { return joined(n, true, limits); },
                            "Writes the two terms before one after the other, the newest first."));
    all.push_back(from_list(8352, 0, 29, [](ll n, Limits &limits) { return joined(n + 1, false, limits); },
                            "Writes the two terms before one after the other."));
    const string REVERSED = " to the term before, then writes the digits backward.";
    all.push_back(from_list(7396, 0, 1000000, iterate(0, "0", add_then_reverse<2>), "Adds 2" + REVERSED));
    all.push_back(from_list(7397, 0, 1000000, iterate(0, "0", add_then_reverse<5>), "Adds 5" + REVERSED));
    all.push_back(from_list(7398, 0, 1000000, iterate(0, "0", add_then_reverse<7>), "Adds 7" + REVERSED));
    all.push_back(from_list(7399, 0, 1000000, iterate(0, "0", add_then_reverse<8>), "Adds 8" + REVERSED));
    all.push_back(from_list(7651, 1, 50, iterate(1, "1", say_digit_first),
                            "Describes the term before: each run of equal digits becomes the digit, then its length."));
    all.push_back(from_list(7890, 1, 1000000, iterate(1, "1", summarize),
                            "Counts how often each digit is in the term before, from 9 down to 0."));
    all.push_back(from_list(8557, 1, 144, iterate(1, "8", to_octal), "Writes the term before in base 8."));
    all.push_back(from_list(8558, 1, 144, iterate(1, "9", to_octal), "Writes the term before in base 8."));
    all.push_back(from_list(8559, 1, 13, iterate(1, "2", to_binary), "Writes the term before in binary."));
    const string TERNARY = "Reads the term before in base 3 and writes it in base 2.";
    all.push_back(from_list(8560, 1, 33, iterate(1, "2", from_ternary_to_binary), TERNARY));
    all.push_back(from_list(8561, 1, 32,
                            [](ll last, Limits &limits) {
                                vector<Num> terms{3};
                                if (last == 1) return terms;
                                const vector<Num> others = iterate(2, "11", from_ternary_to_binary)(last, limits);
                                terms.insert(terms.end(), others.begin(), others.end());
                                return terms;
                            },
                            TERNARY + " The first two terms are 3 and 11."));
    all.push_back(from_list(14118, 1, 33, iterate(1, "2", binary_read_in_ternary),
                            "Writes the term before in base 2 and reads it in base 3."));
    all.push_back(from_list(8829, 1, 1500, [](ll n, Limits &limits) { return increasing_blocks("pi", 1, n, limits); },
                            "Computes pi to enough places, then cuts the digits after the point into blocks, each one the "
                            "shortest that is larger than the one before and isn't followed by a 0."));
    all.push_back(from_list(11375, 0, 20000, reverse_and_add_lengths,
                            "Adds each number written backward to it, from 196 on, and counts the digits."));
    all.push_back({11545, 0, 999999, pi_to_places, "Computes pi to n places."});
    all.push_back(from_list(14259, 0, 20000, [](ll n, Limits &limits) { return half_iccanobif(n, true, limits); },
                            "Adds the term before, written backward, to the one before that."));
    all.push_back(from_list(14260, 0, 20000, [](ll n, Limits &limits) { return half_iccanobif(n, false, limits); },
                            "Adds the term before and the one before that, written backward."));
    all.push_back(from_list(14563, 0, 1500, digits_contained,
                            "Goes through all numbers and compares the digits of their squares."));
    all.push_back(from_list(7356, 1, 30000, apocalyptic, "Doubles 1 again and again, and looks for 666 in the digits."));
    all.push_back(from_list(7627, 1, 1000000, primitive_modest,
                            "For each k, tries all a below each divisor b of 10^k - 1, for the number a 10^k + b."));
    all.push_back(from_list(7628, 1, 30000, reflectable_emirps,
                            "Tests all numbers with only the digits 0, 1, 3 and 8, and the same backward, with Miller-Rabin."));
    all.push_back(from_list(8920, 1, 100000, conway_differences,
                            "Tries all differences between the digits of i and those of i backward that give a small j."));
    all.push_back(from_list(12212, 0, 60, squarefree_palindromes,
                            "Adds letters at both ends of the squarefree palindromes, from one letter on, and counts them."));
    all.push_back(from_list(14777, 0, 99999, places_in_pi, "Computes pi to enough places, and looks for each number."));
    all.push_back(from_list(16038, 1, 30000, never_palindromes,
                            "Tests each prime p in all bases up to sqrt(p)."));
    return all;
}
