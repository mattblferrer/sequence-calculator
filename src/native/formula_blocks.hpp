#pragma once

// The values of a part of a formula for many values of one index at once, such as those of k*floor(n/k) for k = 1..256.
// It goes through the tree only once for all of them, so it is several times faster than one after the other. It works as
// long as all numbers on the way are whole and fit in 64 bits. Only for formulas.cpp.

#include "native/expressions.hpp"
#include "native/formula_memory.hpp"

class FormulaBlock {
public:
    static constexpr size_t LENGTH = 256;  // the most values at once
    struct Values {
        bool same;       // are they all the first one? Then the others aren't set
        ll list[LENGTH];
        void spread(size_t count);  // sets them
    };
    // the value of a node for one value of the index, for the rare kinds of nodes. Nothing if it doesn't fit
    using Alone = function<optional<ll>(const Node &node, ll index)>;

    // "which" is the place of the index in "indices", where all the others are. earlier: the terms of a recurrence from
    // the offset on, or a nullptr
    FormulaBlock(const Indices &indices, size_t which, OtherTerms &others, const vector<Num> *earlier, ll offset, Alone alone,
                 Limits &limits)
        : indices(indices), which(which), others(others), earlier(earlier), offset(offset), alone(std::move(alone)), limits(limits) {}

    // The values of a node for these values of the index. If it returns false, one of them doesn't fit or is a fraction.
    bool find(const Node &node, const ll *index, size_t count, Values &result);

private:
    bool find_alone(const Node &node, const ll *index, size_t count, Values &result);
    bool find_choice(const Node &node, const ll *index, size_t count, Values &result);
    bool find_floor(const Node &node, const ll *index, size_t count, Values &result);
    bool find_power(const Node &node, const ll *index, size_t count, Values &result);
    bool find_earlier(const ll *places, size_t count, ll *result) const;

    const Indices &indices;
    const size_t which;
    OtherTerms &others;
    const vector<Num> *earlier;
    const ll offset;
    const Alone alone;
    Limits &limits;
};
