#pragma once

// The rows of elementary cellular automata, slowly: every cell of every row by itself. For the tests of these automata.

#include "native_checks.hpp"

using Row = vector<char>;  // from left to right

// rows 0 to last of a rule, from one ON cell. Row n has the 2n + 1 cells around the middle.
inline vector<Row> rows_of(int rule, int last) {
    vector<Row> rows{{1}};
    char outside = 0;
    for (int n = 1; n <= last; n++) {
        const Row &above = rows.back();
        auto cell = [&](int i) { return i < 0 || i >= (int)above.size() ? outside : above[i]; };
        Row row(2 * n + 1);
        for (int i = 0; i < (int)row.size(); i++)  // place i is below place i - 1 of the shorter row above
            row[i] = rule >> (4 * cell(i - 2) + 2 * cell(i - 1) + cell(i)) & 1;
        outside = rule >> (7 * outside) & 1;
        rows.push_back(row);
    }
    return rows;
}

inline Row left_half(const Row &row) { return {row.begin(), row.begin() + (ll)row.size() / 2 + 1}; }
inline Row right_half(const Row &row) { return {row.begin() + (ll)row.size() / 2, row.end()}; }
inline ll count_on(const Row &row) { return count(row.begin(), row.end(), 1); }
inline ll count_off(const Row &row) { return count(row.begin(), row.end(), 0); }

inline Num in_binary(const Row &row) {
    BigInt value = 0;
    for (size_t i = 0; i < row.size(); i += 30) {
        ll chunk = 0, scale = 1;
        for (size_t j = i; j < min(i + 30, row.size()); j++) chunk = 2 * chunk + row[j], scale *= 2;
        value = value * scale + BigInt(chunk);
    }
    return Num(value);
}
