#pragma once

// Triangles and arrays T(n, k), read row by row or by antidiagonals: a layout says which n and k the terms have, and a
// formula what T(n, k) is. Both are text. Only for use in src/native.
//
// Layouts:
//   rows 1 0 n-1        rows n = 1, 2, 3, ..., each with the columns k = 0 to n - 1. Both ends can depend on n in any way
//                       that a formula can, such as 0 floor(n/2)
//   down 0 0            the antidiagonals of an array with n, k >= 0, each from its first row down: T(0,0), T(0,1), T(1,0),
//                       T(0,2), T(1,1), T(2,0), ... The OEIS calls these downward or descending
//   up 0 0              the same from the first column up: T(0,0), T(1,0), T(0,1), T(2,0), T(1,1), T(0,2), ...
// After that can come the largest index of a term.
//
// Formulas:
//   n*binomial(n-1,k-1)          one in n and k, with everything from formulas.cpp
//   k*T(n-1,k)+T(n-1,k-1)        the same with other entries, which have to come before it, or be in the same row. T is 0
//                                outside of the layout
//   A007318(n,j)*A000045(k)      entries of another triangle or array, which are 0 outside of it, and terms of other
//                                sequences. A product of two matrices is a sum of these, and an inverse is a recurrence
//   n![x^n](exp(x)-1)^N/N!       the coefficient of x^n in a power series, times n!, where N stands for k. See
//                                generating_functions.hpp. The n! can be left out
//   [x^k](1+x+x^2)^N             the coefficient of x^k, where N stands for n. Also with k! before it
//   [x^(2*k),N=n-1](1+x)^N       another exponent, and what N stands for. Both can be any formula in n and k with whole
//                                values. With (2*k)! before it, that is multiplied too
//   n![x^n*y^k]exp(y*(exp(x)-1))   the coefficient of x^n y^k in a power series in x and y, see two_variables.hpp. Before it can
//                                be factorials to multiply and divide by, such as n!*k!/(n-k)!. The exponents can be any
//                                formulas, as in [x^(n+k)*y^k]
//   b(n,i)=if(n=0,1,if(i<1,0,b(n,i-1)+b(n-i,i)));b(n,k)
//                                a program with helper functions, which remember their values. See programs.hpp
//   if(k=0,1,[x^n](1+x)^N)       another value under a condition, which can also be a power series or a formula in n and k

#include "native/expressions.hpp"
#include "native/programs.hpp"
#include "native/two_variables.hpp"

// A formula in n and k. It remembers what the next entries can use, so each thread needs its own. A copy shares the formula,
// but not what the other one remembers. It can also be a program, which has no tree.
class EntryFormula {
public:
    using Earlier = function<Num(ll n, ll k)>;  // gives T(n, k)

    explicit EntryFormula(const string &text, const FindSequence &find = find_native);
    EntryFormula(const EntryFormula &other);
    EntryFormula &operator=(const EntryFormula &other);

    Num at(ll n, ll k, Limits &limits, const Earlier *earlier = nullptr) const;
    const Node &tree() const { return *formula; }
    bool is_program() const { return program.has_value(); }
    bool has_real_numbers() const;

private:
    struct Remembered;

    shared_ptr<const Node> formula;
    FindSequence find;
    shared_ptr<Remembered> remembered;
    optional<Program> program;
};

// Which n and k the terms have. "Row" is a row or an antidiagonal here, and they count from 0.
class Layout {
public:
    explicit Layout(const string &text, const FindSequence &find = find_native);

    struct Row {
        ll start;  // the index of its first term, where the first of all is 0
        ll size;
        ll first_column;  // only for rows
    };
    struct Place {
        ll row, position;  // in the row, from 0
    };
    struct Entry {
        ll n, k;
    };

    const Row &row(ll which, Limits &limits);           // it remembers all rows up to this one
    Place locate(ll index, Limits &limits);             // often without the rows before it
    Entry entry(const Place &place, Limits &limits);    // for a place in the layout
    optional<Place> find(ll n, ll k, ll last_row, Limits &limits);  // nothing outside. "position" is 0 after the last row
    optional<ll> index_of(ll n, ll k, Limits &limits);  // from 0. Nothing outside
    bool by_antidiagonals() const { return kind != 'r'; }

    optional<ll> largest;

private:
    // Rows whose sizes grow in steady steps, as in n or floor(n/2): row t * period + i has growth * t more entries than row i
    struct Steady {
        ll period, growth;
        vector<ll> sizes;  // of the first rows
    };

    ll size_of(ll which, Limits &limits) const;
    ll first_column(ll which, Limits &limits) const;
    void find_steady(Limits &limits);

    char kind;  // rows, up or down
    ll first_n, first_k = 0;
    optional<EntryFormula> from, to;  // the columns of a row
    optional<Steady> steady;
    vector<Row> rows;
};

// The coefficients of a power series, such as [x^n]x^N/(1-x)^N, as entries
struct SeriesOfLines {
    static optional<SeriesOfLines> read(const string &formula);  // nothing if it is another kind of formula

    int factorials = 0;
    string power, other;  // the exponent of x and N, as formulas in n and k
    string text;          // for read_series

    // the coefficients for these exponents, with one N. Those of negative ones are 0
    vector<Num> coefficients(ll line, ll first, ll last, Limits &limits) const;
};

// The coefficients of a power series in x and y, such as n![x^n*y^k]exp(y*(exp(x)-1)), as entries
struct SeriesOfPairs {
    static optional<SeriesOfPairs> read(const string &formula);  // nothing if it is another kind of formula

    vector<string> above, below;  // their factorials are multiplied, or divided by. Formulas in n and k, as all of these
    string power, other;          // the exponents of x and y
    string text;                  // for SeriesInTwo
};

// Where the coefficients of a SeriesOfPairs are for each n and k. The formulas remember something, so each thread needs its own
class PlacesOfPairs {
public:
    explicit PlacesOfPairs(const SeriesOfPairs &series);
    SeriesInTwo::Place find(const Layout::Entry &entry, Limits &limits) const;

private:
    vector<EntryFormula> above, below;
    EntryFormula power, other;
};

// The same with other values under conditions. The last piece has no condition.
struct SeriesInPieces {
    struct Piece {
        string condition;
        optional<SeriesOfLines> series;
        optional<SeriesOfPairs> pairs;
        string formula;  // if it isn't one of these
    };
    static optional<SeriesInPieces> read(const string &formula);  // nothing if there is no power series in it

    vector<Piece> pieces;

    // Says which piece an entry is in, and finds N and the exponent. The formulas remember something, so each thread needs its
    // own.
    class Places {
    public:
        explicit Places(const SeriesInPieces &series);
        struct Place {
            size_t piece;
            ll line = 0, exponent = 0;     // for a series
            SeriesInTwo::Place pair = {};  // for one in x and y
            Num value = {};                // for a formula
        };
        Place find(const Layout::Entry &entry, Limits &limits) const;

    private:
        struct Formulas {
            optional<EntryFormula> condition, power, other, value;
            optional<PlacesOfPairs> pairs;
        };
        vector<Formulas> pieces;
    };
};

// For tools/fit_triangle.cpp: what a formula gives for each entry if the known ones before it are used for T(...). So one
// wrong entry doesn't make those after it wrong too. "known" has to outlive it.
class FromKnownEntries {
public:
    FromKnownEntries(const Layout &layout, const EntryFormula &formula, const vector<Num> &known);
    bool has_entries() const { return recurrence; }
    Layout::Entry entry(ll index, Limits &limits);  // its n and k
    Num at(ll index, Limits &limits);               // from 0. Throws an EvalError if the formula gives nothing

private:
    Layout layout;
    EntryFormula formula;
    const vector<Num> &known;
    bool recurrence;
};
