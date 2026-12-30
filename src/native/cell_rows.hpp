#pragma once

// Rows of cells of one-dimensional automata, 64 cells at a time. For elementary_automata.cpp and automaton_rows.cpp, where
// everything else about them is explained.

#include <array>
#include <bit>

#include "native/tools.hpp"
#include "num/big_math.hpp"

using Word = uint64_t;
using Bits = vector<Word>;  // bit 0 is the rightmost cell

constexpr ll LAST_ROW = 300000;  // that takes 2 to 5 seconds

inline bool bit(const Bits &bits, ll place) { return bits[place / 64] >> (place % 64) & 1; }

// bits first to first + count - 1
inline Bits part_of(const Bits &bits, ll first, ll count) {
    Bits part((count + 63) / 64);
    for (size_t i = 0; i < part.size(); i++) {
        const size_t from = first / 64 + i;
        part[i] = bits[from] >> (first % 64);
        if (first % 64 && from + 1 < bits.size()) part[i] |= bits[from + 1] << (64 - first % 64);
    }
    if (count % 64) part.back() &= (Word(1) << (count % 64)) - 1;
    return part;
}

inline ll ones_in(const Bits &bits) {
    ll ones = 0;
    for (Word word : bits) ones += popcount(word);
    return ones;
}

inline Num as_number(const Bits &bits, Limits &limits) {
    limits.check_digits(19.3 * (double)bits.size() - 19);
    vector<ll> halves;
    for (Word word : bits) halves.push_back(word & 0xffffffff), halves.push_back(word >> 32);
    return from_base(halves, 1LL << 32, limits);
}

// The rows of a rule from a single ON cell. Row n has 2n + 1 cells. All cells outside have the same state.
class Rows {
public:
    Rows(int rule, Limits &limits): limits(limits) {
        // the rule as a polynomial modulo 2, with a coefficient for each product of left, middle and right
        for (int i = 0; i < 8; i++) {
            bool odd = false;
            for (int j = 0; j < 8; j++) odd ^= (i & j) == j && (rule >> j & 1);
            product[i] = odd ? ~Word(0) : 0;
        }
    }

    void next() {
        row++;
        const size_t words = 2 * row / 64 + 1;
        cells.resize(words, outside);
        above.swap(cells);
        cells.resize(words);
        for (size_t i = 0; i < words; i++) {
            const Word before = i ? above[i - 1] : outside;
            cells[i] = new_cells(above[i], above[i] << 1 | before >> 63, above[i] << 2 | before >> 62);
        }
        outside = new_cells(outside, outside, outside);
        limits.tick((ll)words);
    }
    void go_to(ll n) {
        while (row < n) next();
    }

    ll number() const { return row; }
    bool cell(ll place) const { return bit(cells, place); }  // 0 is the rightmost one, "row" the middle, 2 row the last
    Bits all() const { return part_of(cells, 0, 2 * row + 1); }
    Bits left_half() const { return part_of(cells, row, row + 1); }  // with the middle

private:
    Word new_cells(Word left, Word middle, Word right) const {
        return product[0] ^ (product[1] & right) ^ (middle & (product[2] ^ (product[3] & right))) ^
               (left & (product[4] ^ (product[5] & right) ^ (middle & (product[6] ^ (product[7] & right)))));
    }

    Limits &limits;
    array<Word, 8> product;
    ll row = 0;
    Bits cells{1}, above;
    Word outside = 0;
};

// a(n) is a function of row n - first.
inline NativeSequence row_function(int id, ll offset, ll first, int rule, Num (*read)(const Rows &rows, Limits &limits),
                            const string &what) {
    const ComputeOne one = [=](const Num &n, Limits &limits) {
        Rows rows(rule, limits);
        rows.go_to(n.small() - first);
        return read(rows, limits);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        vector<Num> all;
        Rows rows(rule, limits);
        for (ll k = offset; k <= n; k++) {
            rows.go_to(k - first);
            all.push_back(read(rows, limits));
        }
        return all;
    };
    return {.id = id, .offset = offset, .largest = first + LAST_ROW, .compute = one,
            .method = "Runs Rule " + std::to_string(rule) + " from a single cell, 64 cells at a time, and " + what + ".",
            .list = list, .slow_alone = true};
}

// bits times a polynomial with these exponents of x, for x^scale in place of x, modulo 2
inline Bits times(const Bits &bits, const vector<ll> &exponents, ll scale, Limits &limits) {
    const ll longest = exponents.back() * scale;
    Bits product(bits.size() + longest / 64 + 1);
    for (ll exponent : exponents) {
        const ll shift = exponent * scale, words = shift / 64, rest = shift % 64;
        for (size_t i = 0; i < bits.size(); i++) {
            product[i + words] ^= bits[i] << rest;
            if (rest) product[i + words + 1] ^= bits[i] >> (64 - rest);
        }
    }
    while (product.size() > 1 && product.back() == 0) product.pop_back();
    limits.tick((ll)product.size());
    return product;
}

inline Bits times_power(Bits bits, const vector<ll> &exponents, ll n, Limits &limits) {
    for (ll scale = 1; scale <= n; scale *= 2)
        if (n & scale) bits = times(bits, exponents, scale, limits);
    return bits;
}
