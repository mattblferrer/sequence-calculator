#pragma once

// Exact fractions, and the sum or product of many of them. For formulas.cpp.

#include "native/expressions.hpp"

namespace exact_fractions {

Num times(const Num &a, const Num &b, Limits &limits);
Num add_whole(const Num &a, const Num &b, Limits &limits);
void tick_divide(const Num &a, const Num &b, Limits &limits);  // the work of a / b
Num common_divisor(const Num &a, const Num &b, Limits &limits);  // never negative

// top / bottom, for any bottom but 0. It is only certain to be in lowest terms if it is a whole number.
Fraction make_fraction(Num top, Num bottom, Limits &limits);
Fraction in_lowest_terms(const Fraction &x, Limits &limits);
Fraction add(const Fraction &a, const Fraction &b, Limits &limits);

// The same for fractions that are in lowest terms already, and so is the result. They only need the common divisors of
// parts of a and b, which are quick if one of the two is short.
Fraction add_lowest(const Fraction &a, const Fraction &b, Limits &limits);
Fraction multiply_lowest(const Fraction &a, const Fraction &b, Limits &limits);

// The sum of many fractions. Two parts are only added if they have about as many terms, so most additions are of short
// numbers. One after the other, each term would need a pass over the whole total.
class SumInHalves {
public:
    void add(const Fraction &next, Limits &limits);
    void add_whole(__int128 next);
    Fraction total(Limits &limits) const;  // in lowest terms

private:
    struct Part {
        Fraction value;  // in lowest terms, and never a whole number at first
        size_t terms;
    };
    vector<Part> parts;  // each has more terms than the next one
    BigInt whole;        // of the terms that are whole numbers
};

// The same for the product
class ProductInHalves {
public:
    void multiply(const Fraction &next, Limits &limits);
    Fraction total(Limits &limits);  // in lowest terms. Nothing can be multiplied after it

private:
    // A product is these times each other. Each is at least about twice as long as the next one.
    struct Factors {
        ll small = 1;  // the last ones, as long as they fit
        vector<BigInt> large;
    };
    void include(Factors &factors, const Num &next, Limits &limits);
    void add_large(Factors &factors, const BigInt &next, Limits &limits);
    void join_last(Factors &factors, Limits &limits);
    void cancel(Limits &limits);

    Factors top, bottom;
};

}  // namespace exact_fractions
