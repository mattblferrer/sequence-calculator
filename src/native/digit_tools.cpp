// What the files of the family DF share: digits as text, orders mod m, and iterations. See digit_tools.hpp.

#include "native/digit_tools.hpp"

#include <algorithm>
#include <cmath>

#include "native/constants.hpp"
#include "num/big_math.hpp"

namespace digit_tools {

string reversed(string text) {
    reverse(text.begin(), text.end());
    return text;
}

Num from_text(const string &text) { return text.empty() ? Num(0) : Num(text); }  // leading zeros are dropped

Num written_in_base(const Num &x, ll base, Limits &limits) {
    limits.check_digits((double)x.digits() * log(10.0) / log((double)base));
    vector<ll> digits = to_base(x.to_big(), base, limits);
    while (!digits.empty() && digits.back() == 0) digits.pop_back();
    string text;
    for (auto d = digits.rbegin(); d != digits.rend(); ++d) text += char('0' + *d);
    return from_text(text);
}

Num decimal_digit_sum(const Num &x, Limits &limits) { return digit_sum(x.abs().to_big(), 10, limits); }

Num written_backward(const Num &x, Limits &) { return from_text(reversed(x.to_string())); }

ll pow_mod(ll base, ll exponent, ll modulus) {
    i128 result = 1 % modulus, b = base % modulus;
    for (; exponent > 0; exponent /= 2, b = b * b % modulus)
        if (exponent % 2) result = result * b % modulus;
    return (ll)result;
}

ll order_of(ll base, ll m, Limits &limits) {
    if (m == 1) return 1;
    ll order = carmichael_lambda(m, limits).small();  // a multiple of the order
    for (auto [p, e] : factorize(order, limits))
        while (order % p == 0 && pow_mod(base, order / p, m) == 1) order /= p;
    return order;
}

ComputeAll iterate(ll offset, string start, string (*step)(const string &, ll k, Limits &limits)) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        string term = start;
        for (ll k = offset; k <= last; k++) {
            all.push_back(Num(term));
            if (k == last) break;
            term = step(term, k, limits);
            limits.check_digits((double)term.size());
            limits.tick((ll)term.size());
        }
        return all;
    };
}

string say(const string &term, int base) {
    string result;
    for (size_t i = 0; i < term.size();) {
        size_t j = i;
        while (j < term.size() && term[j] == term[i]) j++;
        string count;
        for (size_t length = j - i; length > 0; length /= base) count += char('0' + length % base);
        result += reversed(count) + term[i];
        i = j;
    }
    return result;
}

string say_digit_first(const string &term, ll, Limits &) { return reversed(say(reversed(term), 10)); }
string say_from_right(const string &term, ll, Limits &) { return say(reversed(term), 10); }
string say_digit_first_from_right(const string &term, ll, Limits &) { return reversed(say(term, 10)); }

string add_text(const string &x, const string &y) {
    string sum;
    int carry = 0;
    for (size_t i = 0; i < max(x.size(), y.size()) || carry; i++) {
        const int digit = carry + (i < x.size() ? x[x.size() - 1 - i] - '0' : 0) + (i < y.size() ? y[y.size() - 1 - i] - '0' : 0);
        sum += char('0' + digit % 10);
        carry = digit / 10;
    }
    return reversed(sum);
}

string strip_zeros(string text) {
    const size_t first = text.find_first_not_of('0');
    return first == string::npos ? "0" : text.substr(first);
}

BigInt floor_scaled(const string &expression, ll base, ll places, Limits &limits) {
    const ll decimals = (ll)((double)places * log10((double)base));  // as many as these places need
    for (ll extra = 10;; extra *= 2) {
        const Precision precision = Precision::at_least(decimals + extra, limits);
        if (const optional<BigInt> value = digits_up_to(evaluate(expression, precision), base, places)) return *value;
    }
}

vector<Num> increasing_blocks(const string &constant, size_t skipped, ll last, Limits &limits) {
    for (ll places = 100 + last * last / 2;; places *= 2) {
        optional<BigInt> digits = digits_up_to(evaluate(constant, Precision::at_least(places + 20, limits)), 10, places);
        if (!digits) continue;
        const string text = digits->to_string();
        vector<Num> result;
        string before;
        size_t at = skipped;
        while ((ll)result.size() < last && at < text.size()) {
            size_t length = text.compare(at, before.size(), before) > 0 && !before.empty() ? before.size() : before.size() + 1;
            while (at + length < text.size() && text[at + length] == '0') length++;
            if (at + length >= text.size()) break;  // more digits might belong to it
            before = text.substr(at, length);
            result.push_back(Num(before));
            at += length;
        }
        if ((ll)result.size() == last) return result;
    }
}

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

Num least_with_count(i128 n, i128 high, const function<i128(i128 x)> &count) {
    i128 low = -1;
    while (high - low > 1) {
        const i128 middle = low + (high - low) / 2;
        (count(middle) >= n ? high : low) = middle;
    }
    return to_num(high);
}

unsigned long long digit_counts(ll x) {
    unsigned long long counts = 0;
    for (; x > 0; x /= 10) counts += 1ULL << (6 * (x % 10));
    return counts;
}

}  // namespace digit_tools
