#pragma once

// What the calculation of a formula remembers. In a sum over k, or in several terms in a row, the next binomial
// coefficient, factorial or power is often a few small factors away from the last one. Only for use in src/native.

#include <map>
#include <memory>
#include <unordered_map>

#include "native/native.hpp"

// x^y for y >= 0. Returns false if it doesn't fit in 64 bits.
inline bool small_power(ll x, ll y, ll &result) {
    if (y < 0) return false;
    result = 1;
    if (x == 0 || x == 1) return result = x || !y, true;
    if (x == -1) return result = y % 2 ? -1 : 1, true;
    if (y > 63) return false;
    for (ll i = 0; i < y; i++)
        if (__builtin_mul_overflow(result, x, &result)) return false;
    return true;
}

class Layout;  // in triangle_formulas.hpp

class LastFactorial {
public:
    Num at(const Num &n, Limits &limits);  // n!

private:
    ll last = -1;  // -1: nothing yet
    Num value;
};

class LastBinomial {
public:
    Num at(const Num &n, ll k, Limits &limits);  // for 0 <= 2k <= n

private:
    ll last_n = -1, last_k = 0;
    Num value;
};

class LastPower {
public:
    Num at(const Num &base, ll exponent, Limits &limits);  // for exponent >= 0

private:
    Num last_base;
    ll last_exponent = -1;
    Num value;
};

// The Stirling numbers of one n, from which those of n + 1 follow. The two kinds only differ in one factor.
class StirlingRow {
public:
    explicit StirlingRow(bool first_kind): first_kind(first_kind) {}
    Num at(ll n, ll k, Limits &limits);

private:
    void start(size_t columns);

    bool first_kind;
    ll row = -1;            // which n it is for
    vector<BigInt> values;  // for k = 0, 1, ..., but not always up to n
};

// The terms of other sequences, such as in sum(k=1,n,A000040(k)). Once many were asked for, or the single ones took long
// enough, it calculates a list of them.
class OtherTerms {
public:
    explicit OtherTerms(FindSequence find = find_native): find(std::move(find)) {}
    Num at(int id, ll index, Limits &limits);
    // The terms for all of these indices. Returns false if one of them doesn't fit in 64 bits.
    bool small_terms(int id, const ll *indices, size_t count, ll *result, Limits &limits);
    // T(n,k) of a sequence that is a triangle or an array, and 0 outside of it
    Num entry(int id, ll n, ll k, Limits &limits);
    const NativeSequence &sequence(int id);  // throws if it isn't native

private:
    static constexpr size_t MOST_REMEMBERED = 200000;  // of the terms in a map
    static constexpr ll MOST_NEAR = 1 << 20;           // of those in an array, 32 MB
    static constexpr ll MOST_TRIED = 1 << 20;          // of those in a list that may not be worth it
    static constexpr ll LEAST_WORK = 20000;            // of the single terms, before it tries one
    struct Terms {
        const NativeSequence *sequence = nullptr;
        ll asked = 0;
        ll work = 0;                  // of the single terms since the last list
        ll work_to_try = LEAST_WORK;  // when to try a list, even if it wasn't asked for many terms
        vector<Num> listed;  // from the offset on
        // Without a list: the terms from the offset on that were asked for, if they are close enough to each other for an
        // array, and the others
        vector<optional<Num>> near;
        map<ll, Num> others;
        shared_ptr<Layout> layout;  // only for entry()

        const Num *known(ll place) const;  // or a nullptr
    };
    Terms &terms_of(int id);
    static bool make_list(Terms &terms, ll index, Limits &limits);  // returns whether it has this term now

    FindSequence find;
    unordered_map<int, Terms> terms;
};
