#pragma once

// A formula in k for many numbers k at once, such as A000010(k)=A000010(k+2). It means the same as in formulas.cpp, but
// everything is in 64 bits, and functions of the prime factors come from one sieve for the whole stretch of numbers. That
// is 10 to 50 times faster. Only for searches, see number_table.cpp.

#include "native/expressions.hpp"
#include "native/tools.hpp"

// One value for each number. Fractions have a bottom above 0, and "unknown" marks the values that didn't fit, or that have
// an error in them: formulas.cpp has to calculate these.
struct Column {
    vector<ll> top, bottom;  // bottom is empty if all of them are 1. A constant has only one value
    vector<char> unknown;    // empty if there are none

    ll top_at(size_t i) const { return top[top.size() > 1 ? i : 0]; }
    ll bottom_at(size_t i) const { return bottom.empty() ? 1 : bottom[bottom.size() > 1 ? i : 0]; }
    bool is_known(size_t i) const { return unknown.empty() || !unknown[unknown.size() > 1 ? i : 0]; }
};

class ColumnFormula {
public:
    // Nothing if there is something in the formula that isn't known here. n is the place of a number k in its sequence.
    static optional<ColumnFormula> read(const string &text);

    // numbers: in increasing order, in [low, high)
    Column at(const vector<ll> &numbers, const vector<ll> &places, ll low, ll high, Limits &limits) const;

private:
    // The functions of the prime factors of a k + b, for one a and all b with the same rest mod a
    struct Sieved {
        ll a, first, last;         // the smallest and the largest b
        vector<int> functions;     // A-numbers
        bool needs_primes = false;  // for a sum over them, such as sumprimes(k,p*e)
    };

    bool prepare(Node &node, bool over_primes);
    void add_sieved(ll a, ll b, int function);

    shared_ptr<const Node> formula;
    vector<Sieved> sieved;

    friend class ColumnCalculation;
};
