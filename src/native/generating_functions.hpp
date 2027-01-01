#pragma once

// Sequences given by a generating function as text, such as exp(x*exp(x)). One method and a table: see power_series.cpp
// for the rows. Only for use in src/native.

#include "native/modular_series.hpp"

// The first "size" coefficients modulo a prime. It can give a few less, because dividing by x costs one.
using SeriesMaker = function<Series(const Field &f, ll size)>;

// Reads a generating function in x. It can have whole numbers, x, + - * / ^ and brackets, with fractions as exponents, and
//   exp, log, sqrt, sin, cos, tan, sinh, cosh, tanh, arcsin, arctan, arcsinh, arctanh
//   lambertw(y)         Lambert's function, the w with w exp(w) = y
//   derivative(y), integral(y)      by x. The integral starts with 0
//   eta(y)              the product of 1 - y^k for k = 1, 2, 3, ..., where y is a multiple of a power of x
//   euler(y)            the Euler transform: the product of 1 / (1 - x^k)^(the coefficient of x^k in y)
//   reverse(y)          the series g for which y(g(x)) = x
//   theta(y,z)          Ramanujan's f(y, z), the sum of y^(n (n + 1) / 2) z^(n (n - 1) / 2) over all whole n
//   sum(n=1,y)          a sum over n = 1, 2, 3, ... where y has an n in it and starts with a higher and higher power of x
//   product(n=1,y)      the same as a product, where y starts with 1
//   sum(k=0,n,y)        a sum over k from 0 to n, and product(k=1,n,y). The bounds can be other numbers
//   sum(d|n,y)          a sum over the divisors of n, and product(d|n,y)
//                       An index can be n, k, m, j, i or d, and sums and products can be inside each other
//   A001160             the sum of a(n) x^n over the terms of a sequence that is native itself, or A000084
//   A001160(n)          one of its terms, in a sum or product
//   compose(y,z)        y with z in place of x, where z starts with 0
//   scaled(y,n!)        y with each coefficient multiplied by a number, where n is the exponent of x
//   solve(A=1+x*A^2,1)  the series A for which this equation holds, and what it starts with. A(x^2) is A of something
//                       else, and a(n) one of its coefficients
//   dirichlet(n=2,y)    the product over n = 2, 3, 4, ... for a Dirichlet series: in y, which starts with 1, x stands for
//                       n^(-s), and in the result, x^n does. So dirichlet(n=2,1/(1-x)) counts the ways to write n as a
//                       product
//   zero((1+x)^(N^2)/A,1)   the series A for which the coefficient of x^N in this is 0 for each N, after what it starts
//                       with. It has to say so with an N, because otherwise all of it would be 0
//
// The start can also be a polynomial: solve(A(A)=x+x^2,x). solve throws an error if the equation doesn't determine A.
// Most equations take a few rounds of Newton's method. The ones with an integral or derivative, or with A of something
// other than a power of x, need at least one round for each coefficient, so they don't get as far.
//
// sqrt(2) and other square roots of numbers work if they cancel in the end.
// With an N in it, there is another series for each term: a(n) is a coefficient of the one for N = n, as in (1+x+x^2)^N.
// If all of it is in numerator(...) or denominator(...), a(n) is that part of the coefficient, in lowest terms. In
// mod(...,2), a(n) is the remainder of the coefficient, a whole number, when it is divided by 2, or by another number.
// If all of it is at(N^2,...), a(n) is the coefficient of x^(n^2) in the rest, or of another power that depends on N.
bool is_at_position(const string &text);
bool is_exact_part(const string &text);    // is all of it in one of these three?
SeriesMaker read_series(const string &text, ll term = 0);
bool uses_term_index(const string &text);  // is there an N in it, other than in this power?

// The same with a second variable y in it, for one value of y modulo the prime. y can be anywhere that a number can be, also
// in an exponent, as in (1+x)^y. See two_variables.hpp.
using SeriesInTwoMaker = function<Series(const Field &f, ll size, Residue y)>;
SeriesInTwoMaker read_series_in_two(const string &text);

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
vector<Num> terms_of(const GeneratingFunction &row, ll first, ll last, Limits &limits);  // a(first), ..., a(last)
// The same as a list for a sequence whose terms alone come from another algorithm: n!^factorials times the coefficient of x^n
ComputeAll list_from_series(const string &text, int factorials, ll offset);
// The coefficients of x^first to x^last in the series with N = term, times m! for x^m if factorials is 1
vector<Num> coefficients_of(const string &text, int factorials, ll term, ll first, ll last, Limits &limits);
