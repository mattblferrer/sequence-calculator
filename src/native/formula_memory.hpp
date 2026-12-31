#pragma once

// What the calculation of a formula remembers. In a sum over k, or in several terms in a row, the next binomial
// coefficient, factorial or power is often a few small factors away from the last one. Only for formulas.cpp.

#include <map>
#include <memory>
#include <unordered_map>

#include "native/native.hpp"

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

// The terms of other sequences, such as in sum(k=1,n,A000040(k)). Once many were asked for, it calculates a list of them.
class OtherTerms {
public:
    explicit OtherTerms(FindSequence find = find_native): find(std::move(find)) {}
    Num at(int id, ll index, Limits &limits);
    // T(n,k) of a sequence that is a triangle or an array, and 0 outside of it
    Num entry(int id, ll n, ll k, Limits &limits);
    const NativeSequence &sequence(int id);  // throws if it isn't native

private:
    static constexpr size_t MOST_REMEMBERED = 200000;  // terms of one sequence, besides the list
    struct Terms {
        const NativeSequence *sequence = nullptr;
        ll asked = 0;
        vector<Num> listed;  // from the offset on
        map<ll, Num> others;
        shared_ptr<Layout> layout;  // only for entry()
    };
    Terms &terms_of(int id);

    FindSequence find;
    unordered_map<int, Terms> terms;
};
