#pragma once

// Real constants from expressions, such as 22/7-pi. Only for use in src/native.

#include "num/real.hpp"

// An expression can have whole numbers, + - * / ^ and brackets, and these names:
//   pi, e, phi (the golden ratio), gamma (Euler's constant), zeta3 (zeta(3)), catalan, glaisher, khinchin, and
//   dottie (the x with cos(x) = x)
//   sqrt(x), cbrt(x), root(x,k) for the k-th root with k <= 250, log(x), exp(x)
//   sin(x), cos(x), tan(x), sinh(x), cosh(x), tanh(x), and the inverse of each, such as arcsin(x) and arcsinh(x)
//   Gamma(p/q) for a fraction with 0 < p/q <= 1, written with two whole numbers, and zeta(s) for a whole s from 2 to 100
//   solve(x^2-cos(x),0.82) for the x near 0.82 where x^2 - cos(x) is 0. There x is a name too.
Real evaluate(const string &expression, const Precision &precision);
