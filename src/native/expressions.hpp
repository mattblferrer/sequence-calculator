#pragma once

// Formulas as text, such as 1+F(2*n+1)+(-1)^n*L(n), read into a tree. formulas.cpp calculates those in n, and
// generating_functions.cpp power series in x. Only for use in src/native.

#include <array>

#include "native/native.hpp"

// The names that whole numbers can have: n, and those of the sums and products in a formula. A formula in n only has k and
// j for them, a series all, and N for the n of the term a(n) that is wanted. In sumprimes and the like, p is the prime, e its
// exponent, and r its rank: 1 for the smallest one. y is the other variable of a power series in x and y
inline const string INDEX_NAMES = "nkmjidNpery";
static constexpr ll TERM_INDEX = 6;   // the place of N
static constexpr ll PRIME_INDEX = 7;  // the place of p, before e and r
static constexpr ll OTHER_VARIABLE = 10;  // the place of y
using Indices = array<Num, 11>;       // what each of them is

// The printable characters are all taken
static constexpr char ANY_FACTORS = 1, STRICT_FACTORS = 2, ORDERED_FACTORS = 3, FITTING_FACTORS = 4, DIVISOR_SETS = 5, DIVISOR_SUMS = 6;
static constexpr char PROGRAM = 7;  // for an EntryFormula that isn't a formula but a program

struct Node {
    // '0' number, 'v' an index, one of + - * / ^ %, '~' minus sign, '!' factorial, 'a' a term of a sequence, the kind of a
    // function, or
    //   'u' 'p'  a sum or product over an index from parts[0] to parts[1]
    //   '|' ':'  the same over the divisors of parts[0]
    // A formula in n also has 'P' pi, 'T' an earlier term a(parts[0]) of the sequence itself, '<' and '=' that are 1 or 0,
    // and
    //   ';' '.'  a sum or product over the digits of parts[0] in base parts[1]
    //   ']' '['  the largest and smallest value over an index, as for 'u'
    //   'W' 'w'  the least or greatest index from parts[0] on for which parts[1] isn't 0
    //   'k'      the one of rank parts[1] of the indices from parts[0] on for which parts[2] isn't 0
    //   '4' '5'  a sum or product of parts[1] over the primes that divide parts[0]
    //   '6' '7'  the largest and smallest value of parts[1] over these
    //   '8' '9'  the greatest common divisor and least common multiple of parts[1] over these
    //   '{' '}'  these two over an index, as for 'u'
    //   '(' ')' '>' '?'      these two, and the largest and smallest value, over the divisors of parts[0]
    //   '_' '"' '\''         a sum, the largest and the smallest value over the numbers k with phi(k) = parts[0]
    //   ANY_FACTORS, STRICT_FACTORS, ORDERED_FACTORS       the number of factorizations of parts[0], with parts[1] kinds
    //            of each factor
    //   FITTING_FACTORS      in how many factorizations of parts[0] parts[2] isn't 0 for each two factors. The place of the
    //            first of the two indices is parts[1], a number
    //   DIVISOR_SETS         how many sets of divisors of parts[0] have values parts[2] that add up to parts[1]
    //   DIVISOR_SUMS         how many different sums such sets have, with the values parts[1]
    //   ','      the entry in row parts[0] and column parts[1] of a sequence that is a triangle or an array
    //   'o'      in how many ways parts[1] is parts[0]. After these come its indices, each 'v' and with all but the
    //            first the relation to the one before: a part '<' or '~' for <=, or none
    // A series also has 'x', 'A' a sequence, 'Y' the unknown A(x) of an equation, '@' A of something else, and
    //   '&' '$'  a sum or product over an index that starts at parts[0] and has no end
    //   'X'      a product over an index that starts at parts[0], for a Dirichlet series
    //   'z'      the coefficient of x^parts[0] of A
    char kind;
    Num number;  // for '0', 'A', 'a' and ','. For an index, and for sums and products, the place in INDEX_NAMES
    vector<Node> parts;
    bool has_x = false;  // is it a series in x? If not, it is a number that depends on the indices at most
    // The next two are only for a formula in n:
    bool is_real = false;    // is it a real number, outside a floor, round or ceiling?
    bool is_simple = false;  // is it a whole number that is hardly larger than its indices, such as 2*n+1 or (-1)^k?
};

struct FunctionName {
    string opening;  // with the bracket, such as "floor("
    char kind;
    string separators = "";  // what is between the arguments: "," if there are two
    bool of_x = false;       // is it a series in x even if its arguments aren't?
};

// They can have whole numbers, n and the other indices, n!, + - * / ^ % and brackets, sums and products, A000045(n) for a
// term of a sequence, and these functions. A formula in n also has pi, and a(n-1) for an earlier term of the sequence
// itself, and conditions such as n<=5. A series also has x, A000045 for the series of a sequence, and A or A(x^2) for the
// unknown series of an equation, with a(n) for its coefficients.
// Throws a runtime_error if the text is anything else.
Node read_expression(const string &text, const vector<FunctionName> &functions, bool series = false);

// formulas.cpp
extern const vector<FunctionName> NUMBER_FUNCTIONS;   // floor, binomial, F and L
extern const vector<FunctionName> FORMULA_FUNCTIONS;  // these and more, only for formulas in n
struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};
Fraction calculate(const Node &node, const Indices &indices, Limits &limits);  // a number in a series, without x
