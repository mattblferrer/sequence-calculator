#pragma once

// Two faster ways to calculate the terms of an infinite sum than one by one with all places. Only for constants.cpp.

#include "num/real.hpp"

// What a term throws if it can't be calculated in one of these ways
struct Unsuited {};

// An exact fraction, for terms that only have whole numbers in them, such as 1/(2^k-1)
struct Quotient {
    BigInt top, bottom;
    Limits *limits;

    Quotient(BigInt top, BigInt bottom, Limits *limits);
    Quotient(const Real &x);  // only for a whole number
    ll whole() const;         // only if it is one
};

Quotient operator+(const Quotient &a, const Quotient &b);
Quotient operator-(const Quotient &a, const Quotient &b);
Quotient operator-(const Quotient &a);
Quotient operator*(const Quotient &a, const Quotient &b);
Quotient operator/(const Quotient &a, const Quotient &b);
Quotient power(const Quotient &x, ll exponent);

// How to get from f(k - 1) to f(k) with a small factor, such as 1/k for 1/k!. This works for products and quotients of
// factorials, powers and polynomials. A sum such as 2^k + 1 has no small factor.
struct TermStep {
    optional<Real> constant;         // f(k), if it is always the same number
    optional<Quotient> now, before;  // f(k) and f(k - 1), if they are short and exact
    optional<Quotient> ratio;        // f(k) / f(k - 1), but for the factor in "scale"
    optional<Real> scale;
    bool undefined = false;  // for this k, because something is 0. For the next one it can work again.

    TermStep(const Real &constant);
    TermStep(const optional<Quotient> &now, const optional<Quotient> &before, const optional<Quotient> &ratio);
    static TermStep index(ll k, Limits &limits);  // f(k) = k
};

TermStep operator+(const TermStep &a, const TermStep &b);
TermStep operator-(const TermStep &a, const TermStep &b);
TermStep operator-(const TermStep &a);
TermStep operator*(const TermStep &a, const TermStep &b);
TermStep operator/(const TermStep &a, const TermStep &b);
TermStep power(const TermStep &x, const TermStep &exponent);  // not of two constants
TermStep factorial(const TermStep &n);                    // not of a constant
