#pragma once

// Real constants from expressions, such as 22/7-pi. Only for use in src/native.

#include "num/real.hpp"

// An expression can have whole numbers, + - * / and brackets, whole powers such as pi^2, and these names:
//   pi, e, phi (the golden ratio), gamma (Euler's constant), zeta3 (zeta(3)), catalan, glaisher, khinchin, and
//   dottie (the x with cos(x) = x)
//   sqrt(x), cbrt(x), log(x), exp(x), cos(x)
Real evaluate(const string &expression, const Precision &precision);
