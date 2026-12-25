#pragma once

// Formulas as text, such as 1+F(2*n+1)+(-1)^n*L(n), read into a tree. formulas.cpp calculates those in n, and
// generating_functions.cpp power series in x. Only for use in src/native.

#include "native/native.hpp"

struct Node {
    char kind;  // '0' number, 'n', 'x', 'A' sequence, one of + - * / ^ %, '~' minus sign, or that of a function
    Num number;  // for '0' and 'A'
    vector<Node> parts;
    bool has_x = false;  // is there an x or a sequence in it? If not, it is a number that depends on n at most
};

struct FunctionName {
    string opening;  // with the bracket, such as "floor("
    char kind;
    int arguments;
    bool of_x = false;  // is it a series in x even if its arguments aren't?
};

// They can have whole numbers, n, + - * / ^ % and brackets, and these functions. In a series, x and A-numbers too.
// Throws a runtime_error if the text is anything else.
Node read_expression(const string &text, const vector<FunctionName> &functions, bool series = false);

// formulas.cpp
extern const vector<FunctionName> NUMBER_FUNCTIONS;  // floor, binomial, F and L
struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};
Fraction calculate(const Node &node, const Num &n, Limits &limits);  // only with NUMBER_FUNCTIONS, and without an x
