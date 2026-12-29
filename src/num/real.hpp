#pragma once

// Real numbers to many decimal places. Each one knows how far off it can be, so a digit is only used once it is certain.

#include <optional>

#include "num/big_math.hpp"
#include "num/num.hpp"

struct Precision {
    int limbs;  // how many limbs of a BigInt are behind the decimal point
    Limits *limits;

    ll places() const { return (ll)limbs * BigInt::BASE_DIGITS; }
    Precision more(ll extra) const { return at_least(places() + extra, *limits); }
    static Precision at_least(ll places, Limits &limits) {
        return {(int)(places / BigInt::BASE_DIGITS) + 1, &limits};
    }
};

// Multiplies without a check of the length, because only one digit is the answer.
BigInt multiply(const BigInt &a, const BigInt &b, Limits &limits);

// a BASE^limbs / b, off by less than 1 + 1e-8. It only uses the digits of b that matter for this.
BigInt quotient(const BigInt &a, const BigInt &b, int limbs, Limits &limits);

BigInt rounded_up(double x);  // a whole number that is at least x, for an error below 1e290

class Real {
public:
    // The number is between (value - error) and (value + error), both divided by 10^places. An error of infinity means
    // that nothing is known. This happens after dividing by something that could be 0, and more places may help.
    BigInt value;
    double error;
    Precision precision;

    Real(ll n, const Precision &precision): Real(BigInt(n).shift(precision.limbs), 0, precision) {}
    Real(BigInt value, double error, const Precision &precision)
        : value(std::move(value)), error(error), precision(precision) {}

    Real to(const Precision &other) const;  // the same number with more or fewer places
    Real shifted(int limbs) const;          // times BASE^limbs
    double size() const;                    // the absolute value is at most this much
    double least_size() const;              // and at least this much; 0 or below if it could be 0
    optional<ll> whole() const;             // the number, if it is known to be exactly a small whole number
};

// Both sides must have the same precision.
Real operator+(const Real &a, const Real &b);
Real operator-(const Real &a, const Real &b);
Real operator-(const Real &a);
Real operator*(const Real &a, const Real &b);
Real operator/(const Real &a, const Real &b);
Real operator*(const Real &a, ll b);
Real operator/(const Real &a, ll b);
Real power(const Real &a, ll exponent);  // exponent >= 0
Real root(const Real &a, ll k);          // the k-th root of a >= 0
Real exp(const Real &x);                 // this and the next are meant for small x, up to 1000 or so
Real cos(const Real &x);

// The first terms of the continued fraction of x, up to "most" of them: those that are certain. The first one can be
// negative, and the others are at least 1.
vector<Num> continued_fraction(const Real &x, size_t most);

// All terms for a / b with b > 0. The last one is at least 2, except for the number 1.
vector<Num> continued_fraction(const BigInt &a, const BigInt &b, Limits &limits);
ll continued_fraction_length(const BigInt &a, const BigInt &b, Limits &limits);

// floor(x * base^places), where places can be negative; or nothing if x isn't known well enough. x >= 0.
optional<BigInt> digits_up_to(const Real &x, ll base, ll places);
