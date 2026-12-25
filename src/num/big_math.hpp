#pragma once

// Integer functions on top of BigInt. They all take a Limits, so that a huge calculation can be stopped.

#include "num/big_integer.hpp"
#include "num/limits.hpp"

BigInt big_mul(const BigInt &a, const BigInt &b, Limits &limits);  // checks the size before multiplying
BigInt big_pow(BigInt base, ll exponent, Limits &limits);          // exponent >= 0
BigInt big_gcd(BigInt a, BigInt b, Limits &limits);                // never negative
BigInt big_root(const BigInt &a, ll k, Limits &limits);            // floor of the k-th root, a >= 0, k >= 1
ll big_log(const BigInt &a, const BigInt &base, Limits &limits);   // floor of the logarithm, a >= 1, base >= 2

double log10_abs(const BigInt &a);  // approximate log10 |a|, a != 0

// first * (first + 1) * ... with count factors; first >= 1
BigInt product_range(const BigInt &first, ll count, Limits &limits);
BigInt binomial(const BigInt &n, ll k, Limits &limits);  // 0 <= k <= n

// divides a by b as often as it goes in exactly, and returns how often; a != 0, b >= 2
ll remove_factor(BigInt &a, const BigInt &b, Limits &limits);

// digits of a >= 0 in a base from 2 to about 9e9, least significant first; may end in extra zeros
vector<ll> to_base(const BigInt &a, ll base, Limits &limits);
BigInt from_base(const vector<ll> &digits, ll base, Limits &limits);
BigInt digit_sum(const BigInt &a, const BigInt &base, Limits &limits);  // a >= 0, base >= 2

// two's complement with unlimited sign bits
enum class BitOp { And, Or, Xor };
BigInt bitwise(const BigInt &a, const BigInt &b, BitOp op, Limits &limits);
