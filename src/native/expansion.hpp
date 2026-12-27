#pragma once

// Terms of an infinite sum as power series in 1/k, for sums that converge slowly, such as that of 1/(k^2+1). Only for
// constants.cpp.

#include "num/real.hpp"

// f(k) = (m/k)^order (d0 + d1 m/k + d2 (m/k)^2 + ...) for every whole k > m. The first d are known, and the sizes of all others
// add up to at most "rest".
//
// How that is proven: the sizes of the d of f + g, f g, 1/f, exp(f) and so on are at most those of the same calculation with
// the sizes of the d of f and g, where every sign is +. And that is a number at m/k = 1, such as exp(|d0| + |d1| + ...).
struct Expansion {
    optional<Real> constant;  // f(k), if it is always the same number. Then nothing below is used.
    int order = 0;
    vector<Real> known;
    double rest = 0;
    ll m = 0;
    int parity = -1;  // 0 if this is only for even k, 1 if only for odd ones, and -1 if for all

    Expansion(const Real &constant): constant(constant) {}
    static Expansion index(ll m, int length, int parity, const Precision &precision);  // f(k) = k

private:
    Expansion() = default;
    Expansion like(int order, vector<Real> known, double rest) const;
    double size(size_t from = 0) const;  // the sum of the sizes of all d from this one on
    vector<double> sizes() const;
    Expansion without_first() const;     // d1 m/k + d2 (m/k)^2 + ..., where order is 0

    friend Expansion operator+(const Expansion &a, const Expansion &b);
    friend Expansion operator-(const Expansion &a);
    friend Expansion operator*(const Expansion &a, const Expansion &b);
    friend Expansion operator/(const Expansion &a, const Expansion &b);
    friend Expansion power(const Expansion &x, const Expansion &exponent);
    friend Expansion root(const Expansion &x, ll k);
    friend Expansion call(const string &name, const Expansion &x);
    friend Expansion exp_of(const Expansion &x);
    friend Expansion log_of(const Expansion &x);
    friend Expansion of_small(const Expansion &x, const string &name);
    friend Expansion from_order_0(const Expansion &x);
    friend Expansion sign_of(const Expansion &exponent, const Precision &precision);
    friend size_t bernoulli_needed(const Expansion &f, ll a, ll step);
    friend struct Tail tail_of_sum(const Expansion &f, ll a, ll step, const vector<Real> &bernoulli);
};

// These throw Unsuited (terms.hpp) if they can't be written like that, such as log(k), or if m is too small.
Expansion operator+(const Expansion &a, const Expansion &b);
Expansion operator-(const Expansion &a);
Expansion operator-(const Expansion &a, const Expansion &b);
Expansion operator*(const Expansion &a, const Expansion &b);
Expansion operator/(const Expansion &a, const Expansion &b);
Expansion power(const Expansion &x, const Expansion &exponent);  // not of two constants
Expansion root(const Expansion &x, ll k);                        // not of a constant
Expansion call(const string &name, const Expansion &x);          // a function in constants.hpp, not of a constant

// f(a) + f(a + step) + f(a + 2 step) + ... to infinity, but without the part of f that is a multiple of 1/k. That is
// "leading". It has to be 0, or with the even k and the odd k apart, the two have to be opposite.
//
// bernoulli[i] is B(2i) / (2i)!. Throws Unsuited if a is too small for this precision.
struct Tail {
    Real sum, leading;
};
// How many of them it needs. This throws Unsuited too.
size_t bernoulli_needed(const Expansion &f, ll a, ll step);
Tail tail_of_sum(const Expansion &f, ll a, ll step, const vector<Real> &bernoulli);
