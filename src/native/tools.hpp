#pragma once

// What several families need: primes, factoring, and searching for the n-th number with a property. Only for use in
// src/native. The code is in divisors.cpp (factoring), primes.cpp (primes) and number_searches.cpp (searching).

#include "native/native.hpp"

using i128 = __int128;

ll isqrt(ll n);  // floor(sqrt(n)) for 0 <= n < 9e18

ll power(ll base, int exponent);  // only where the result fits, such as p^e that divides n

vector<ll> primes_up_to(ll n, Limits &limits);
vector<ll> primes_between(ll low, ll high, Limits &limits);  // in [low, high]
ll count_primes(ll n, Limits &limits);                       // pi(n)
vector<ll> first_primes(ll count, Limits &limits);

// The sum of f(p) over the primes p up to n, where f(a b) = f(a) f(b) for all a and b, and total(v) = f(2) + ... + f(v).
i128 prime_sum(ll n, i128 (*f)(ll p), i128 (*total)(ll v), Limits &limits);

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
vector<Num> list_by_sweep(ll n, ll first, const function<vector<char>(ll, ll)> &in_block, Limits &limits);  // all n

// Factors the numbers in [low, high) with a sieve: visit(i, p, e) for each prime power p^e that exactly divides low + i.
template <class Visit>
void factor_block(ll low, ll high, Visit visit, Limits &limits) {
    vector<ll> rest(high - low);
    for (ll i = 0; i < high - low; i++) rest[i] = low + i;
    for (ll p : primes_up_to(isqrt(high - 1), limits)) {
        limits.tick(1 + (high - low) / p);
        for (ll m = (low + p - 1) / p * p; m < high; m += p) {
            int e = 0;
            for (; rest[m - low] % p == 0; e++) rest[m - low] /= p;
            visit(m - low, p, e);
        }
    }
    for (ll i = 0; i < high - low; i++)
        if (rest[i] > 1) visit(i, rest[i], 1);  // a prime above sqrt(high)
}

Num to_num(i128 value);

// In constants.cpp: 10^places times the constant, off by less than 100
BigInt pi_digits(ll places, Limits &limits);
BigInt log_2_digits(ll places, Limits &limits);
BigInt euler_constant_digits(ll places, Limits &limits);
