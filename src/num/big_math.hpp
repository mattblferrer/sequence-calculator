#pragma once

// Integer functions on top of BigInt. They all take a Limits, so that a huge calculation can be stopped.

#include "num/big_integer.hpp"
#include "num/limits.hpp"
#include "num/num.hpp"

BigInt big_mul(const BigInt &a, const BigInt &b, Limits &limits);  // checks the size before multiplying
void tick_product(ll a_limbs, ll b_limbs, Limits &limits);         // the work of a * b
void tick_division(const BigInt &a, const BigInt &b, Limits &limits);  // the work of a / b or a % b
void tick_division(ll a_limbs, ll b_limbs, Limits &limits);
BigInt big_pow(BigInt base, ll exponent, Limits &limits);          // exponent >= 0
BigInt big_gcd(BigInt a, BigInt b, Limits &limits);                // never negative

// Several steps of Euclid's algorithm at once: a and b become p a + q b and r a + s b
struct EuclidSteps {
    ll p = 1, q = 0, r = 0, s = 1;  // below 4 * 10^9
    void apply(BigInt &a, BigInt &b, Limits &limits) const;
};
// a >= b > 0. If q is 0, b is too small, so divide instead. The quotients of the steps go to the end of the list.
EuclidSteps euclid_steps(const BigInt &a, const BigInt &b, vector<ll> *quotients = nullptr);

// All quotients of Euclid's algorithm for a and b >= 0 until b is 0 or "most" are found, or a few more. The first can be
// negative. Long numbers take about n log(n)^2 steps instead of n^2.
vector<Num> euclid_quotients(BigInt a, BigInt b, size_t most, Limits &limits);

// The number of quotients in euclid_quotients(a, b, SIZE_MAX, limits), without building the list of Num values.
ll euclid_length(BigInt a, BigInt b, Limits &limits);

// Runs Euclid's algorithm in halves on a > b > 0 until b has about half as many limbs as a, applying the same
// steps to u and v.
void euclid_half(BigInt &a, BigInt &b, BigInt &u, BigInt &v, Limits &limits);

BigInt big_root(const BigInt &a, ll k, Limits &limits);            // floor of the k-th root, a >= 0, k >= 1
ll big_log(const BigInt &a, const BigInt &base, Limits &limits);   // floor of the logarithm, a >= 1, base >= 2

// A sum of many products. It is much faster than adding them up one by one, because it only carries at the end.
class SumOfProducts {
public:
    void add(const BigInt &a, const BigInt &b, Limits &limits);  // += a * b
    void add(const BigInt &a, ll b, Limits &limits);
    BigInt value() const;

private:
    vector<__int128> limbs;  // in base 10^9 like a BigInt, but each can be negative or far above the base
};

double log10_abs(const BigInt &a);  // approximate log10 |a|, a != 0

// first * (first + 1) * ... with count factors; first >= 1
BigInt product_range(const BigInt &first, ll count, Limits &limits);
BigInt product_of(const vector<ll> &numbers, Limits &limits);  // 1 if there are none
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
