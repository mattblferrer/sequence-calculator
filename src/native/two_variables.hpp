#pragma once

// Coefficients of power series in two variables, such as 1/(1-x-x*y). Only for use in src/native.
//
// The coefficient of each power of x has to be a polynomial in y. For an array, where it isn't, put x*y in place of y: then
// T(n,k) x^n y^k becomes T(n,k) x^(n+k) y^k, and there are only finitely many of them for each power of x.
//
// This puts numbers in place of y, modulo a prime. For each of them, it is a power series in x alone, so everything from
// generating_functions.hpp works, also roots and equations. The polynomials follow from their values at enough places,
// which are roots of unity times a number, so that the number theoretic transform finds them quickly.

#include "native/generating_functions.hpp"

class SeriesInTwo {
public:
    explicit SeriesInTwo(const string &text);  // throws if it can't be read

    // c(x, y) times the factorials of "above", divided by those of "below"
    struct Place {
        ll x, y;  // the exponents. If one of them is negative, the coefficient is 0
        vector<ll> above = {}, below = {};
    };
    vector<Num> coefficients(const vector<Place> &places, Limits &limits) const;

    // For tools/fit_triangle.cpp: the polynomials in y that belong to x^0, x^1, ..., x^(count-1), modulo a prime. The number
    // of coefficients is the same for all, so there can be zeros at the end.
    struct Rows {
        ll prime;
        vector<vector<ll>> remainders;
    };
    Rows rows(ll count, Limits &limits) const;

private:
    SeriesInTwoMaker maker;
};
