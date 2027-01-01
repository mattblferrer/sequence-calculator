#pragma once

// The numbers where a multiplicative function gets larger than for all smaller numbers, such as the highly composite ones.
// Only for use in src/native, by transforms.cpp.

#include "native/native.hpp"

// The parts are formulas as in formulas.cpp, where n is a prime p and k an exponent e >= 1:
//   the value of the function at p^e, which may not grow with p for the same e
//   if there is a second one, a condition on p: only numbers with these primes count
//   if there is a third one, the value of another multiplicative function at p^e, at most that of the first one, which is
//   subtracted. Then neither may depend on p
NativeSequence multiplicative_records(const vector<string> &parts, ll offset);
