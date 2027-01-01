#pragma once

// What several families need: primes, factoring, and searching for the n-th number with a property. Only for use in
// src/native. The code is in divisors.cpp (factoring), primes.cpp (primes) and number_searches.cpp (searching).

#include <memory>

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

// Some primes in increasing order. They are usually part of a table that all calculations share, so copies are cheap.
class Primes {
public:
    Primes(const ll *first, size_t count): first(first), count(count) {}  // of an array that always stays there
    Primes(vector<ll> primes): own(make_shared<const vector<ll>>(std::move(primes))), first(own->data()), count(own->size()) {}
    explicit operator vector<ll>() const { return vector<ll>(begin(), end()); }  // a copy, to change them

    const ll *begin() const { return first; }
    const ll *end() const { return first + count; }
    size_t size() const { return count; }
    bool empty() const { return count == 0; }
    ll operator[](size_t i) const { return first[i]; }
    ll back() const { return first[count - 1]; }
    void keep_first(size_t most) { count = min(count, most); }

private:
    shared_ptr<const vector<ll>> own;  // empty if they are in the table
    const ll *first;
    size_t count;
};

Primes primes_up_to(ll n, Limits &limits);
vector<ll> primes_between(ll low, ll high, Limits &limits);  // in [low, high]
ll count_primes(ll n, Limits &limits);                       // pi(n)
Primes first_primes(ll count, Limits &limits);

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

// For a sequence where each term quickly gives the next one. A State has what that needs, and the term as "value": start
// makes the one for any n, and step changes the one for n - 1 into the one for n. This adds a list of all terms up to
// "listed", which shouldn't take too much memory, and a function for several terms that goes on from the last one if
// that is at most "near" steps away.
template <class State>
NativeSequence with_steps(NativeSequence sequence, function<State(ll n, Limits &)> start,
                          function<void(State &, ll n, Limits &)> step, ll listed, ll near) {
    sequence.list = [=, offset = sequence.offset](ll n, Limits &limits) {
        vector<Num> terms;
        if (n < offset) return terms;
        State state = start(offset, limits);
        terms.push_back(state.value);
        for (ll i = offset + 1; i <= n; i++) step(state, i, limits), terms.push_back(state.value);
        return terms;
    };
    sequence.list_up_to = listed;
    sequence.remembering = [=]() -> ComputeOne {
        auto last = make_shared<optional<pair<ll, State>>>();
        return [=](const Num &n, Limits &limits) -> Num {
            const ll wanted = n.small();
            optional<pair<ll, State>> now;
            swap(now, *last);  // so that nothing wrong is left there if a limit stops this
            if (!now || now->first > wanted || wanted - now->first > near) now = {wanted, start(wanted, limits)};
            while (now->first < wanted) step(now->second, now->first + 1, limits), now->first++;
            *last = std::move(now);
            return (*last)->second.value;
        };
    };
    return sequence;
}

ll sqrt_mod(ll a, ll p);  // in multiplicative.cpp: an x with x^2 = a mod an odd prime p, if there is one
ll inverse_mod(ll a, ll m);  // the x in [0, m) with a x = 1 mod m, if they have no common factor

// Factors start, start + step, ..., "count" numbers from 1 to 10^18, with a sieve: visit(i, p, e) for each prime power p^e
// that exactly divides start + i step. The primes of each number come in increasing order.
template <class Visit>
void factor_progression(ll start, ll step, ll count, Visit visit, Limits &limits) {
    if (count <= 0) return;
    vector<ull> rest((size_t)count);
    for (ll i = 0; i < count; i++) rest[(size_t)i] = (ull)(start + i * step);
    for (ll p : primes_up_to(isqrt(start + (count - 1) * step), limits)) {
        ll i = 0, next = 1;  // the first multiple of p, and how far the others are apart
        if (step % p) i = (p - start % p) % p, next = p;
        else if (start % p) continue;
        if (next == p && step != 1) i = (ll)((i128)i * inverse_mod(step % p, p) % p);
        limits.tick(1 + count / next);
        if (p == 2) {
            for (; i < count; i += next) {
                const int e = __builtin_ctzll(rest[(size_t)i]);
                rest[(size_t)i] >>= e;
                visit(i, p, e);
            }
            continue;
        }
        // x is divisible by p if x times the inverse of p mod 2^64 is at most (2^64 - 1) / p, and then that is x / p
        ull inverse = (ull)p;
        for (int j = 0; j < 5; j++) inverse *= 2 - (ull)p * inverse;
        const ull most = ULLONG_MAX / (ull)p;
        for (; i < count; i += next) {
            ull left = rest[(size_t)i] * inverse;
            int e = 1;
            for (ull quotient = left * inverse; quotient <= most; quotient *= inverse) left = quotient, e++;
            rest[(size_t)i] = left;
            visit(i, p, e);
        }
    }
    for (ll i = 0; i < count; i++)
        if (rest[(size_t)i] > 1) visit(i, (ll)rest[(size_t)i], 1);  // a prime above the square root
}

// The same for the numbers low + i in [low, high)
template <class Visit>
void factor_block(ll low, ll high, Visit visit, Limits &limits) {
    factor_progression(low, 1, high - low, visit, limits);
}

ll class_number(ll d, Limits &limits);  // factor_sequences.cpp: of the discriminant -d < 0, which has to be fundamental

Num to_num(i128 value);

// big_primes.cpp, for numbers of any size
enum class Primality { Composite, Probable, Prime };
// Composite and Prime are certain. Probable is only for numbers above 3.3 * 10^24: they passed the Baillie-PSW test, which
// no composite number is known to pass.
Primality primality(const Num &n, Limits &limits);
// Is n > 2 prime, where "primes" are all primes that divide n - 1? Certain for every n.
bool is_prime_with_factors(const Num &n, const vector<ll> &primes, Limits &limits);

// prime_proofs.cpp
// Is n prime? Certain for every n, but slow for hundreds of digits, and an error (NO_PROOF) for about a thousand.
constexpr const char *NO_PROOF = "a number is too large to prove that it is prime";
bool is_certainly_prime(const Num &n, Limits &limits);
// The proof alone, for an odd n > 10^18 without prime factors below 500 that passed the Baillie-PSW test. If n is a polynomial in
// a number x, it is often much faster with x as a hint. Without the factors of n - 1 and n + 1, it is slower.
bool prove_prime(const BigInt &n, Limits &limits, ll hint = 0, bool use_factors = true);

// In constants.cpp: 10^places times the constant, off by less than 100
BigInt pi_digits(ll places, Limits &limits);
BigInt log_2_digits(ll places, Limits &limits);
BigInt euler_constant_digits(ll places, Limits &limits);
