#pragma once

// The rest of an infinite sum over primes, such as that of 1/(p^2-1). Only for constants.cpp.

#include "native/expansion.hpp"

// The sum of f(p) over all primes p > n, where n >= f.m and n >= 10. If the parts of f that are multiples of 1 and 1/p could
// be 0, they are left out, because the sum only converges without them. If not, it throws an EvalError.
Real sum_over_primes_above(ll n, const Expansion &f);

// Only the primes p = a (mod q), where a and q have no common factor, and 3 <= q <= 100
struct PrimeClass {
    ll a = 1, q = 1;
};

// The sum of log(p)^logs f(p) over the primes p > n of a class, with the same conditions. Not with both a class and logs.
Real sum_over_primes_above(ll n, const Expansion &f, const PrimeClass &which, int logs);
