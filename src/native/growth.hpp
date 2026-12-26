#pragma once

// How fast the terms of an infinite sum shrink, to prove how little the terms that are left out can add. Only for
// constants.cpp.

#include "num/real.hpp"

// A bound for log2 |f(k)| that holds for every k = K + j with j >= 0:
//   at + slope j + factorials log2((K + j)! / K!)
struct Bound {
    double at, slope, factorials;
};

// A bound for f(k) itself: at + slope j
struct Line {
    double at, slope;
};

// What is known about f(k) for every k from some K on. Whatever isn't there is unknown. The numbers are doubles, so they
// are off by a little, and what uses them has to leave some room.
struct Growth {
    double first = 0;             // K, or 0 for a constant
    optional<Real> constant;      // f(k), if it is always the same number
    optional<Bound> least, most;  // of log2 |f(k)|
    optional<Bound> off_one;      // at most this is log2 |f(k) - 1|
    optional<Line> low, high;     // of f(k)
    int sign = 0;                 // 0 if it isn't known, or not always the same

    Growth() = default;
    Growth(const Real &constant);
    static Growth index(ll first);  // f(k) = k, for first >= 1

    void complete();  // finds what follows from the rest
};

Growth operator+(const Growth &a, const Growth &b);
Growth operator-(const Growth &a, const Growth &b);
Growth operator-(const Growth &a);
Growth operator*(const Growth &a, const Growth &b);
Growth operator/(const Growth &a, const Growth &b);
Growth root(const Growth &x, ll k);
Growth power(const Growth &x, const Growth &exponent);  // not of two constants

// For the functions with one argument in constants.hpp, of an x that isn't a constant. Of a function that isn't in here,
// nothing is known.
Growth call(const string &function, const Growth &x);
Growth call(const string &function, const Growth &x, ll s);  // sigma(x,s) and harmonic(x,s)

// log2 of the sum of 2^bound over all j >= 0, or infinity if this bound doesn't say that it is finite
double log2_of_sum(const optional<Bound> &bound, double first);
