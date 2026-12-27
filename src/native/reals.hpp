#pragma once

// Real numbers with a bound on their error, for formulas such as floor(e^n) or round(sin(n)). Only for use in src/native.
//
// A Ball is an interval: the exact number is between (center - radius) / one and (center + radius) / one, where
// one = 10^(9 limbs). Every operation returns a ball that surely holds the exact result. So when the whole ball has the
// same floor, that floor is certain. If it doesn't, the caller starts again with more limbs.

#include <optional>

#include "native/native.hpp"

struct Ball {
    BigInt center, radius;  // radius >= 0. It is 0 only if the value is exact
};

// thrown when a ball is too wide for an operation, such as a division by a ball around 0: more limbs would help
struct NeedsMorePrecision {};

class Reals {
public:
    const int limbs;

    Reals(int limbs, Limits &limits);

    Ball fraction(const BigInt &top, const BigInt &bottom) const;  // bottom > 0
    Ball plus(const Ball &a, const Ball &b) const;
    Ball minus(const Ball &a, const Ball &b) const;
    Ball negative(const Ball &a) const;
    Ball times(const Ball &a, const Ball &b) const;
    Ball divided(const Ball &a, const Ball &b) const;
    Ball power(const Ball &a, ll exponent) const;  // exponent >= 0

    Ball sqrt(const Ball &x) const;
    Ball root(const Ball &x, ll m) const;  // the m-th root of x >= 0, for m >= 1
    Ball exp(const Ball &x) const;
    Ball log(const Ball &x) const;
    Ball sin(const Ball &x) const;
    Ball cos(const Ball &x) const;
    Ball pi() const;
    Ball euler_constant() const;

    // the floor of every number in the ball, if they all have the same one
    std::optional<BigInt> floor(const Ball &x) const;

private:
    BigInt one;
    Limits &limits;

    pair<Ball, Ball> sine_and_cosine(const Ball &x) const;
};
