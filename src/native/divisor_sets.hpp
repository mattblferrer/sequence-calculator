#pragma once

// Counts factorizations and sets of divisors, for the functions factorizations(...), divisorsets(...) and the like in
// formulas.cpp. Only for use in src/native.

#include "native/tools.hpp"

enum class Factorizations { ANY, STRICT, ORDERED };  // any factors in any order, all different, or where the order matters

// The number of factorizations of x >= 1 into factors above 1, if there are kinds_of(d) different factors with the value d. If
// that is negative, there are as many without the sign, and a factorization is counted as -1 if it has an odd number of these.
Num count_factorizations(ll x, Factorizations type, const function<Num(ll factor)> &kinds_of, Limits &limits);

// How many factorizations of x >= 1 into factors above 1, in any order, are there where each two factors a <= b fit? A
// factor that is in it twice has to fit with itself.
Num fitting_factorizations(ll x, const function<bool(ll a, ll b)> &fits, Limits &limits);

// How many sets of these numbers add up to the total, counting equal numbers as different ones? All have to be above 0.
Num sets_with_sum(vector<ll> numbers, ll total, Limits &limits);

// How many different sums do sets of these numbers have, with 0 for the empty set? All have to be above 0.
ll different_sums(const vector<ll> &numbers, Limits &limits);
