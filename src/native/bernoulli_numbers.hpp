#pragma once

// Bernoulli, tangent and secant numbers, for the families that need them. Only for use in src/native.

#include "native/tools.hpp"

// T(1), ..., T(count), where tan(x) is the sum of T(k) x^(2k - 1) / (2k - 1)!: https://oeis.org/A000182
vector<BigInt> tangent_numbers(ll count, Limits &limits);

// S(0), ..., S(count - 1), where 1 / cos(x) is the sum of S(k) x^(2k) / (2k)!: https://oeis.org/A000364
vector<BigInt> secant_numbers(ll count, Limits &limits);

// The Bernoulli numbers B(0), B(2), ..., B(2 last) in lowest terms. The others are 0, except for B(1) = -1/2.
struct EvenBernoulliNumbers {
    vector<BigInt> numerators;
    vector<vector<ll>> denominators;  // as numbers below 4 * 10^9 with that product
};
EvenBernoulliNumbers even_bernoulli_numbers(ll last, Limits &limits);
