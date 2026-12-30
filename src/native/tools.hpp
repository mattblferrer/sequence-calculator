#pragma once

// What several families need: primes, factoring, and searching for the n-th number with a property. Only for use in
// src/native. The code is in divisors.cpp (factoring), primes.cpp (primes) and number_searches.cpp (searching).

#include "native/native.hpp"

using i128 = __int128;

ll isqrt(ll n);  // floor(sqrt(n)) for 0 <= n < 9e18

ll power(ll base, int exponent);  // only where the result fits, such as p^e that divides n

// Products modulo an odd n > 1 without divisions (Montgomery, Math. Comp. 44, 1985). It works with x 2^64 mod n in place of
// x: to(x) makes that from an x in [0, n), and 0 stays 0.
class OddModulus {
public:
    explicit OddModulus(ll n): n((ull)n), inverse((ull)n) {
        for (int i = 0; i < 5; i++) inverse *= 2 - this->n * inverse;  // each step doubles the number of right bits
        const ull r = (0 - this->n) % this->n;                          // 2^64 mod n
        square = (ull)((unsigned __int128)r * r % this->n);
    }
    ll to(ll x) const { return times(x, (ll)square); }
    ll times(ll a, ll b) const {
        const unsigned __int128 product = (unsigned __int128)(ull)a * (ull)b;
        const ull high = (ull)((unsigned __int128)((ull)product * inverse) * n >> 64);
        const ll result = (ll)((ull)(product >> 64) - high);
        return result < 0 ? result + (ll)n : result;
    }
    ll power(ll a, ll exponent) const {  // exponent >= 0; a and the result are in the form of to()
        ll result = to(1);
        for (; exponent; exponent >>= 1, a = times(a, a))
            if (exponent & 1) result = times(result, a);
        return result;
    }

private:
    ull n, inverse, square;
};

ll pow_mod(ll base, ll exponent, ll modulus);  // base^exponent mod m in [0, m), for exponent >= 0 and m >= 1
// the multiplicative order of the base mod m, if they are coprime: the least k >= 1 with base^k = 1 (mod m)
ll order_of(ll base, ll m, Limits &limits);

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

// big_primes.cpp, for numbers of any size
enum class Primality { Composite, Probable, Prime };
// Composite and Prime are certain. Probable is only for numbers above 3.3 * 10^24: they passed the Baillie-PSW test, which
// no composite number is known to pass.
Primality primality(const Num &n, Limits &limits);
// Is n > 2 prime, where "primes" are all primes that divide n - 1? Certain for every n.
bool is_prime_with_factors(const Num &n, const vector<ll> &primes, Limits &limits);

// In constants.cpp: 10^places times the constant, off by less than 100
BigInt pi_digits(ll places, Limits &limits);
BigInt log_2_digits(ll places, Limits &limits);
BigInt euler_constant_digits(ll places, Limits &limits);
