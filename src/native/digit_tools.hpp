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

// The digits of a constant, without the first few, cut into blocks that increase and never start with 0. A block has as
// many digits as the one before if that makes it larger, and otherwise one more. If the digit after it is 0, that belongs
// to it too, and so on.
vector<Num> increasing_blocks(const string &constant, size_t skipped, ll last, Limits &limits);

}  // namespace digit_tools
