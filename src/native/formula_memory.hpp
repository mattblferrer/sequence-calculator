#pragma once

// What the calculation of a formula remembers. In a sum over k, or in several terms in a row, the next binomial
// coefficient, factorial or power is often a few small factors away from the last one. Only for formulas.cpp.

#include "native/native.hpp"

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
