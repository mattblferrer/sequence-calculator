#pragma once

// Real constants from expressions, such as 22/7-pi. Only for use in src/native.

#include <map>

#include "num/real.hpp"

// An expression can have whole numbers, + - * / ^ and brackets, and these names:
//   pi, e, phi (the golden ratio), gamma (Euler's constant), zeta3 (zeta(3)), catalan, glaisher, khinchin, and
//   dottie (the x with cos(x) = x)
//   sqrt(x), cbrt(x), root(x,k) for the k-th root with k <= 250, log(x), exp(x)
//   sin(x), cos(x), tan(x), sinh(x), cosh(x), tanh(x), and the inverse of each, such as arcsin(x) and arcsinh(x)
//   Gamma(p/q) for a fraction with 0 < p/q <= 1, written with two whole numbers
//   zeta(s) for every s except 1, Hurwitz's zeta(s,a), and zeta(s,a,m) for its m-th derivative in s
//   stieltjes(m) and stieltjes(m,a) for Stieltjes constants, which zeta has at s = 1
//   L(d,s) for the sum of (d/k)/k^s with the Kronecker symbol (d/k), such as d = -4, and L(d,s,m) for its derivatives
//   solve(x^2-cos(x),0.82) for the x near 0.82 where x^2 - cos(x) is 0. There x is a name too.
//   sum(1/(2^k-1),1) for the sum over k = 1, 2, 3, ..., where k is a name too, and product(1-1/2^k,1). Either
//   there is a proof of how small the rest is, see growth.hpp, or the term is a power series in 1/k, see expansion.hpp,
//   or in 1/prime(k), see prime_sums.hpp.
//   for whole numbers: factorial(n), Fibonacci(n), Lucas(n), prime(n), primepi(n) (the number of primes up to n), mu(n)
//   (Moebius), lambda(n) (Liouville), totient(n), tau(n) (the number of divisors), sigma(n) or sigma(n,s) (the sum of
//   their s-th powers), and harmonic(n) or harmonic(n,s) for 1 + 1/2^s + ... + 1/n^s
Real evaluate(const string &expression, const Precision &precision);

Real function_at(const string &name, const Real &x);  // one of those with one argument, such as sin

// The logarithms of whole numbers. Each prime is only calculated once, in a similar way as in alternating_log_sum: for some
// n = k p, log(n) is half the logarithms of n - 1 and n + 1, which only have smaller primes in them, plus
// artanh(1 / (2 n^2 - 1)).
class Logarithms {
public:
    explicit Logarithms(const Precision &precision): precision(precision) {}
    Real operator()(ll n);

private:
    Precision precision;
    map<ll, Real> known;
    vector<BigInt> odd_inverses;  // 1/1, 1/3, 1/5, ...

    Real of_prime(ll p);
    BigInt small_artanh(ll m);
};

vector<Real> bernoulli_over_factorials(size_t count, const Precision &precision);  // B(2i) / (2i)! for i = 1 to count

// How many decimal places an expression gets to in 3 to 8 seconds, and how that works, in sentences for the user
struct Practical {
    ll places;
    string method;
};
Practical practical(const string &expression);  // in constant_digits.cpp

// How many places sum(term,start) or product(term,start) gets to in about 5 seconds
ll most_places_of_series(const string &kind, const string &term, const string &start, Limits &limits);
