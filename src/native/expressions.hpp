#pragma once

// Formulas as text, such as 1+F(2*n+1)+(-1)^n*L(n), read into a tree. formulas.cpp calculates those in n, and
// generating_functions.cpp power series in x. Only for use in src/native.

#include "native/native.hpp"

struct Node {
    // '0' number, 'n', 'k', one of + - * / ^ %, '~' minus sign, '!' factorial, or the kind of a function. In a series
    // also 'x', 'A' a sequence, 'a' one of its terms, 'Y' the unknown A(x) of an equation, and '@' A of something else
    char kind;
    Num number;  // for '0', 'A' and 'a'
    vector<Node> parts;
    bool has_x = false;  // is it a series in x? If not, it is a number that depends on n and k at most
};

struct FunctionName {
    string opening;  // with the bracket, such as "floor("
    char kind;
    string separators = "";  // what is between the arguments: "," if there are two
    bool of_x = false;       // is it a series in x even if its arguments aren't?
};

// They can have whole numbers, n, + - * / ^ % and brackets, and these functions. In a series also x, k, n!, A000045 for
// the series of a sequence, A000045(n) for a term, and A or A(x^2) for the unknown series of an equation.
// Throws a runtime_error if the text is anything else.
Node read_expression(const string &text, const vector<FunctionName> &functions, bool series = false);

// formulas.cpp
extern const vector<FunctionName> NUMBER_FUNCTIONS;  // floor, binomial, F and L
struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};
Fraction calculate(const Node &node, const Num &n, Limits &limits, const Num &k = 0);  // not for a series
