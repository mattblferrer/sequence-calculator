#pragma once

// Formulas as text, such as 1+F(2*n+1)+(-1)^n*L(n), read into a tree. formulas.cpp calculates those in n, and
// generating_functions.cpp power series in x. Only for use in src/native.

#include <array>

#include "native/native.hpp"

// The names that whole numbers can have in a formula: n, and in a series also those of the sums and products in it, and N
// for the n of the term a(n) that is wanted
inline const string INDEX_NAMES = "nkmjidN";
static constexpr ll TERM_INDEX = 6;  // the place of N
using Indices = array<Num, 7>;       // what each of them is

struct Node {
    // '0' number, 'v' an index, one of + - * / ^ %, '~' minus sign, '!' factorial, or the kind of a function. In a
    // series also 'x', 'A' a sequence, 'a' one of its terms, 'Y' the unknown A(x) of an equation, '@' A of something else, and
    //   '&' '$'  a sum or product over an index that starts at parts[0] and has no end
    //   'u' 'p'  the same from parts[0] to parts[1]
    //   '|' ':'  the same over the divisors of parts[0]
    //   'z'      the coefficient of x^parts[0] of A
    char kind;
    Num number;  // for '0', 'A' and 'a'. For an index, and for sums and products, the place in INDEX_NAMES
    vector<Node> parts;
    bool has_x = false;  // is it a series in x? If not, it is a number that depends on the indices at most
};

struct FunctionName {
    string opening;  // with the bracket, such as "floor("
    char kind;
    string separators = "";  // what is between the arguments: "," if there are two
    bool of_x = false;       // is it a series in x even if its arguments aren't?
};

// They can have whole numbers, n, + - * / ^ % and brackets, and these functions. In a series also x, the other indices,
// n!, sums and products, A000045 for the series of a sequence, A000045(n) for a term, and A or A(x^2) for the unknown
// series of an equation, with a(n) for its coefficients.
// Throws a runtime_error if the text is anything else.
Node read_expression(const string &text, const vector<FunctionName> &functions, bool series = false);

// formulas.cpp
extern const vector<FunctionName> NUMBER_FUNCTIONS;  // floor, binomial, F and L
struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};
Fraction calculate(const Node &node, const Indices &indices, Limits &limits);  // not for a series
