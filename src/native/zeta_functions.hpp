#pragma once

// Riemann's and Hurwitz's zeta functions at real numbers, and their derivatives. Only for constants.

#include <optional>

#include "num/real.hpp"

// A number that may be known as an exact fraction, which is much faster
struct Argument {
    Real value;
    optional<pair<ll, ll>> fraction;  // top and bottom > 0

    explicit Argument(const Real &value): value(value) {}
    Argument(ll top, ll bottom, const Precision &precision);
};

// zeta(s, a) is the sum of 1/(k + a)^s over k = 0, 1, 2, ..., continued to every s except 1, for a > 0.
struct Shift {
    Argument a;
    ll weight;
};

// The sum of weight * D^m zeta(s, a) over all shifts, for m = 0, 1, ..., most, where D^m is the m-th derivative in s.
//
// For s = 1, zeta(s, a) - 1/(s - 1) takes the place of zeta(s, a). Its m-th derivative there is (-1)^m times the generalized
// Stieltjes constant gamma_m(a). The value is right for the zeta function too if the weights add up to 0.
vector<Real> zeta_derivatives(const Argument &s, const vector<Shift> &shifts, int most, const Precision &precision);

// D^m of L(s) = the sum of (d/k) / k^s over k >= 1, with the Kronecker symbol (d/k), for a discriminant d such as -4
Real l_function(ll d, const Argument &s, int m, const Precision &precision);

Real zeta_of_whole(ll s, const Precision &precision);  // zeta(s) for 2 <= s <= 1000000, much faster; in whole_zeta.cpp
