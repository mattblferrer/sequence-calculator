#pragma once

// Rules for arrays of numbers, such as "rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2". See grids.cpp for what they
// mean. Only for use in src/native.

#include "native/grids.hpp"

struct CellOffset {
    int row, column;
    auto operator<=>(const CellOffset &) const = default;
};

// One condition, which has to hold at each place of the array where its cells are. For "each", that is around each element,
// and cells outside the array are left out. For a "block", all of its cells have to be in the array.
struct GridCondition {
    // The value of each cell, as 0, 1, ... from the first allowed one on, or -1 if it is outside
    using Content = vector<signed char>;

    bool block = false;
    vector<CellOffset> cells;  // row by row. For "each", from the element, which is 0, 0
    vector<int> group;         // of each cell. The condition doesn't depend on which cell of a group has which value
    function<bool(const Content &)> holds;

    // Does it hold if the array has only the cells that aren't -1?
    bool accepts(const Content &content) const;
    GridCondition transposed() const;
};

struct GridSize {
    ll per_n = 0, per_k = 0, constant = 0;
    ll at(ll n, ll k = 0) const { return per_n * n + per_k * k + constant; }
    bool fixed() const { return per_n == 0 && per_k == 0; }
};

struct GridRule {
    GridSize rows, columns;
    int values = 0;         // how many different ones
    bool in_order = false;  // new values are introduced in order: 0 comes first, then 1 ...
    bool first_is_least = false;  // the upper left element has the first value
    vector<GridCondition> conditions;
    GridSize least_failures, most_failures;  // how often a condition doesn't hold

    bool table() const { return rows.per_k || columns.per_k; }  // T(n,k), by antidiagonals
};

GridRule read_grid_rule(const string &text);  // throws a runtime_error if it can't be read
