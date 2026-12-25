#pragma once

// Sequences given by a generating function as text, such as exp(x*exp(x)). One method and a table: see power_series.cpp
// for the rows. Only for use in src/native.

#include "native/modular_series.hpp"

// The first "size" coefficients modulo a prime. It can give a few less, because dividing by x costs one.
using SeriesMaker = function<Series(const Field &f, ll size)>;

// Reads a generating function in x. It can have whole numbers, x, + - * / ^ and brackets, with fractions as exponents, and
//   exp, log, sqrt, sin, cos, tan, sinh, cosh
//   eta(y)              the product of 1 - y^k for k = 1, 2, 3, ..., where y is a multiple of a power of x
//   euler(y)            the Euler transform: the product of 1 / (1 - x^k)^(the coefficient of x^k in y)
//   reverse(y)          the series g for which y(g(x)) = x
//   sum(n=1,y)          a sum over n = 1, 2, 3, ... where y has an n in it and starts with a higher and higher power of x
//   A001160             the sum of a(n) x^n over the terms of a sequence that is native itself, or A000084
SeriesMaker read_series(const string &text);

// a(n) = c(m) m!^factorials for m = step n + shift, where c(m) is the coefficient of x^m
struct GeneratingFunction {
    int id;
    ll offset, largest;
    string text;         // the generating function, for read_series if there is no other maker, and for the user
    int factorials = 0;  // 1 for an exponential generating function
    ll step = 1, shift = 0;
    SeriesMaker maker = {};
    // If the numbers are fractions: a multiple of the denominator. Then a(n) is the numerator, in lowest terms.
    function<BigInt(ll m, Limits &limits)> denominator = {};
};
NativeSequence from_generating_function(const GeneratingFunction &row);
