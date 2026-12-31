#pragma once

// Sums in which the ratio of a term and the one before it is a short fraction, such as
//     sum(k=0,n,(2*k+1)*binomial(n,k)^2*3^k)
// where binomial(n,k)^2*3^k changes by 3 (n-k)^2 / (k+1)^2. Only for formulas.cpp.

#include "native/fractions.hpp"

class RatioSum {
public:
    // How to get values from the formula, where only the index of the sum changes
    struct Source {
        function<Fraction(const Node &node, ll index)> exact;
        // for the indices from "from" on. Returns false if one of the values doesn't fit in 64 bits.
        function<bool(const Node &node, ll from, size_t count, ll *values)> block;
        size_t block_length;
    };

    // The sum of a node for the index at this place from first to last. Nothing if it isn't such a sum, or if adding the
    // terms one by one is quicker.
    static optional<Fraction> find(const Node &node, ll place, ll first, ll last, const Source &source, Limits &limits);
};
