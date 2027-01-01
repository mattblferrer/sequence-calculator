#pragma once

// Functions that are put together from their values at prime powers, such as multiplicative ones, for many n at once: each
// f(p^e) is only calculated once. Only for use in src/native.

#include "native/native.hpp"

using PrimePowerFunction = function<Num(ll p, int e, Limits &limits)>;
// Makes the function for one calculation, which can remember what the next value can use
using StartPrimePowers = function<PrimePowerFunction()>;

struct PrimePowers {
    vector<ll> primes;  // up to the last number
    vector<int> least;  // for each number m > 1, the power p^e that exactly divides it, for its least prime p
};
PrimePowers sieve_prime_powers(ll last, Limits &limits);

// f(0) to f(last), last >= 1, where f(1) = one, f(p^e) = value(p, e, limits), and f(a b) = combine(f(a), f(b)) if a and b
// have no common factor. f(0) is 0. With only_odd, all f(2k) are 0 too, and nothing asks for the value at powers of 2.
template <class Value, class Combine>
vector<Num> from_prime_powers(ll last, Value value, Combine combine, const Num &one, bool only_odd, Limits &limits) {
    const PrimePowers sieve = sieve_prime_powers(last, limits);
    vector<Num> f((size_t)last + 1);
    f[1] = one;
    for (const ll p : sieve.primes) {
        if (p == 2 && only_odd) continue;
        ll q = p;
        for (int e = 1; q <= last; e++, q *= p) {
            f[(size_t)q] = value(p, e, limits);
            limits.check_digits((double)f[(size_t)q].digits());
        }
    }
    for (ll m = only_odd ? 3 : 2; m <= last; m += only_odd ? 2 : 1) {
        const ll q = sieve.least[(size_t)m];
        if (q == m) continue;
        Num &result = f[(size_t)m];
        result = combine(f[(size_t)q], f[(size_t)(m / q)]);
        limits.tick(4 + result.limbs());
        if (!result.is_small()) limits.check_digits((double)result.digits());
    }
    return f;
}

// all terms from the offset 1 on, for "list" of a sequence
template <class Value, class Combine>
ComputeAll list_from_prime_powers(Value value, Combine combine, const Num &one) {
    return [=](ll n, Limits &limits) {
        vector<Num> terms = from_prime_powers(n, value, combine, one, false, limits);
        terms.erase(terms.begin());
        return terms;
    };
}

// For a sequence a(n) = f(factor n + shift), where f is multiplicative with these values f(p^e). It starts with the terms
// "first", before factor n + shift >= 1. This adds the list of all terms, and what several terms can remember. If a value
// at a prime takes long, a list would calculate many that nobody asked for, so then it only remembers them.
void add_shared_prime_powers(NativeSequence &sequence, StartPrimePowers start, ll factor, ll shift, vector<Num> first,
                             bool slow);
