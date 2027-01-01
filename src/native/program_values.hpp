#pragma once

// What the functions of a program can have as arguments and results: exact numbers, polynomials in x and 1/x, and lists of
// these. Only for programs.cpp.

#include <compare>

#include "native/fractions.hpp"

class Value {
public:
    Value(Num number = 0): number(std::move(number)) {}
    Value(ll number): number(number) {}
    Value(int number): number(number) {}
    Value(const Fraction &fraction, Limits &limits);
    static Value list(vector<Value> items);
    // bottom != 0. terms[0] belongs to x^low
    static Value polynomial(ll low, vector<Num> terms, Num bottom, Limits &limits);
    static Value power_of_x(ll exponent);

    bool is_whole() const { return !more; }
    bool is_number() const { return !more || more->kind == Kind::Fraction; }
    bool is_polynomial() const { return more && more->kind == Kind::Polynomial; }  // with an x in it
    bool is_list() const { return more && more->kind == Kind::List; }

    // These throw an EvalError if it is something else
    const Num &whole() const;
    ll small() const;  // a whole number that fits
    Fraction fraction() const;
    const vector<Value> &items() const;
    bool is_true() const;  // isn't it 0?

    // For a polynomial or a number. The degree of 0 is -1, and its lowest exponent 0
    ll degree() const;
    ll lowest() const;
    Value coefficient(ll exponent, Limits &limits) const;
    Value derivative(Limits &limits) const;
    Value at(const Value &x, Limits &limits) const;  // with something else in place of x

    ll size() const;  // about how many limbs it has
    void write_key(string &key) const;  // different for different values

    friend Value add(Value a, const Value &b, Limits &limits);
    friend Value multiply(const Value &a, const Value &b, Limits &limits);
    friend Value divide(const Value &a, const Value &b, Limits &limits);  // polynomials only without a remainder
    friend Value negative(const Value &a, Limits &limits);
    friend Value power(const Value &a, const Value &exponent, Limits &limits);
    friend bool equal(const Value &a, const Value &b);
    friend strong_ordering compare(const Value &a, const Value &b);  // of numbers, or of lists like words in a dictionary

private:
    enum class Kind { Fraction, Polynomial, List };
    // What isn't a whole number. It is only changed while nobody else has it.
    struct More {
        Kind kind;
        Num bottom = 1;         // of the fraction, or of all terms. It is positive
        ll low = 0;             // the exponent of the first term
        vector<Num> terms = {};  // the first and the last one aren't 0
        vector<Value> items = {};
    };
    struct Terms {  // a number or polynomial, as a polynomial
        ll low;
        const Num *terms;
        size_t count;
        Num bottom;
    };
    Terms as_terms() const;
    static Value remainder_free(const Value &a, const Value &b, Limits &limits);

    Num number;  // the whole number, or the top of the fraction
    shared_ptr<More> more;
};

Value add(Value a, const Value &b, Limits &limits);
Value multiply(const Value &a, const Value &b, Limits &limits);
Value divide(const Value &a, const Value &b, Limits &limits);
Value negative(const Value &a, Limits &limits);
Value power(const Value &a, const Value &exponent, Limits &limits);
bool equal(const Value &a, const Value &b);
strong_ordering compare(const Value &a, const Value &b);
Num floor_of(const Value &a, Limits &limits);
