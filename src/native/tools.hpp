#pragma once

// What several families need: primes, factoring, and searching for the n-th number with a property. Only for use in
// src/native. The code is in divisors.cpp (factoring), primes.cpp (primes) and number_searches.cpp (searching).

#include "native/native.hpp"

using i128 = __int128;

ll isqrt(ll n);  // floor(sqrt(n)) for 0 <= n < 9e18

bool is_prime(ll n);
struct Factor {
    ll prime;
    int exponent;
};
vector<Factor> factorize(ll n, Limits &limits);  // n >= 1, primes in increasing order
ll power(ll base, int exponent);                 // only where the result fits, such as p^e that divides n

vector<ll> primes_up_to(ll n, Limits &limits);
vector<ll> primes_between(ll low, ll high, Limits &limits);  // in [low, high]
ll count_primes(ll n, Limits &limits);                       // pi(n)

// pi(v) for every v of the form floor(n / k), from one calculation
class PrimeCounts {
public:
    PrimeCounts(ll n, Limits &limits);  // n >= 1
    ll operator()(ll v) const { return v <= r ? low[v] : high[n / v]; }

private:
    ll n, r;
    vector<ll> low, high;
};

// The n-th number of a set, where count(x) says quickly how many are up to x, and between(low, high) lists those in
// [low, high]. The guess doesn't have to be good.
ll nth_by_count(ll n, double guess, const function<ll(ll)> &count, const function<vector<ll>(ll, ll)> &between);

// The n-th number of a set, by going through all numbers from "first" on: in_block(low, high) says for each number in
// [low, high) if it belongs to the set.
ll nth_by_sweep(ll n, ll first, const function<vector<char>(ll, ll)> &in_block, Limits &limits);

Num to_num(i128 value);
