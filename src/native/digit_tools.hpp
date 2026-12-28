#pragma once

// What the files of the family DF share. Only for use in src/native. Numbers as text have their digits from the first one.

#include "native/tools.hpp"

namespace digit_tools {

string reversed(string text);
Num from_text(const string &text);  // leading zeros are dropped, and no digits give 0
string strip_zeros(string text);    // the zeros in front, but it keeps one digit
string add_text(const string &x, const string &y);  // the sum

// x >= 0 written in a base up to 10, read as a decimal number, as in "2^n written in base 5"
Num written_in_base(const Num &x, ll base, Limits &limits);

Num decimal_digit_sum(const Num &x, Limits &limits);
Num written_backward(const Num &x, Limits &limits);

ll pow_mod(ll base, ll exponent, ll modulus);
// the multiplicative order of the base mod m, if they are coprime: the least k >= 1 with base^k = 1 (mod m)
ll order_of(ll base, ll m, Limits &limits);

// The terms from a(offset) = start to a(last), where a(k + 1) = step(a(k), k)
ComputeAll iterate(ll offset, string start, string (*step)(const string &, ll k, Limits &limits));

// Look and say: each run of equal digits becomes its length, written in the base, then the digit
string say(const string &term, int base);
// The same in base 10 as a step for "iterate", with the digit before the length, or reading the term from the right, or both
string say_digit_first(const string &term, ll, Limits &);
string say_from_right(const string &term, ll, Limits &);
string say_digit_first_from_right(const string &term, ll, Limits &);

// Another step: adds a number to the term, then writes the digits backward
template <int ADDED>
string add_then_reverse(const string &term, ll, Limits &) {
    return strip_zeros(reversed(to_string(stoll(term) + ADDED)));
}

// How many numbers from 1 to x have only these digits, given in increasing order?
i128 count_with_only(i128 x, const string &digits);
// the least x >= 0 with count(x) >= n, if that is so for "high"
Num least_with_count(i128 n, i128 high, const function<i128(i128 x)> &count);

// How often each digit from 0 to 9 is in x, in 6 bits each
unsigned long long digit_counts(ll x);

// floor(base^places x), for an expression as in constants.hpp that isn't exactly a number with so many places
BigInt floor_scaled(const string &expression, ll base, ll places, Limits &limits);

// The digits of a constant, without the first few, cut into blocks that increase and never start with 0. A block has as
// many digits as the one before if that makes it larger, and otherwise one more. If the digit after it is 0, that belongs
// to it too, and so on.
vector<Num> increasing_blocks(const string &constant, size_t skipped, ll last, Limits &limits);

}  // namespace digit_tools
