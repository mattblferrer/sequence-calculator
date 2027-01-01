#pragma once

// The values of a formula in several variables, in increasing order, such as p^2+q^3 for primes p and q. For searches.

#include "native/search_parts.hpp"

// Read from text, with a word for each variable and then the formula without spaces:
//
//     x:0 y:0>=x x^2+x*y+5*y^2        x = 0, 1, 2, ... and y >= x
//     p:prime q:prime>p p*q+2         primes p < q
//     i:A000045 j:A000142 i+j         the terms of other sequences, which may not decrease
//
// After the colon is the first whole number >= 0, prime, oddprime, or an A-number, also with the
// first n, such as A000045@1. Then there can be > or >= and a variable before it.
// The formula has whole numbers >= 0, variables, + - * ^ and brackets, and / and a number at its end. What follows a - has to be a
// number, and nothing that is multiplied or a power may get below 0. So a larger variable never gives a smaller value, and no
// value up to a bound is missed: that is checked here, when the text is read.
class GridValues {
public:
    GridValues(const string &text, const FindSequence &find);
    ~GridValues();

    // Visits each value above 0 once, in increasing order, until the function returns false. With for_primes, it may leave out
    // even ones above 2, which is much faster for a sum of powers of primes: one of these has to be 2.
    void visit(const function<bool(const Num &value)> &take, bool for_primes, Limits &limits) const;

    // For numbers that don't decrease: is each of them a value?
    function<bool(const Num &number)> membership(bool for_primes, Limits &limits) const;

    const vector<int> &sources() const { return needed; }  // the other sequences

private:
    struct Plan;
    shared_ptr<const Plan> plan;
    vector<int> needed;
};
