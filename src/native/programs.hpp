#pragma once

// Programs as text, for what is defined with helper functions that call themselves, such as the partitions of n into parts
// up to i, and x for each part:
//
//   b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^j*b(n-i*j,i-1))));coef(b(n,n),k)
//
// Definitions, each with a ; after it, and then what T(n,k) is. Each function remembers all of its values. So it is the same
// as filling in a table, but only with the entries that are needed. Only for use in src/native.
//
// Values are exact numbers, polynomials in x and 1/x, and lists such as [1,0,x^2]. A condition is 1 or 0. There are
//   + - * / ^ %        % is never negative. Lists are added and multiplied one item at a time, and a number with each item
//   = <> < <= > >=  and(a,b)  or(a,b)  not(a)
//   if(c,a,b)          only calculates the one that is needed, as do "and" and "or"
//   let(p=c,a)         a, where p stands for c
//   n!  binomial(n,k)  stirling1(n,k)  stirling2(n,k)  floor  ceiling  abs  sign  gcd  lcm  numerator  denominator
//   isqrt(n)           floor(sqrt(n))
//   ilog(n,b)          the largest e with b^e <= n
//   isprime(n)  bitand(a,b)  bitor(a,b)  xor(a,b)
//   min(a,b,...)  max  also of the items of lists
//   sum(j=a,b,c)       c for j = a to floor(b), added up. sum(d:l,c) is for the items d of a list l
//   product  list      the same, but multiplied, or as a list
//   filter(d:l,c)      the items for which c isn't 0
//   first(j=a,c)       the first j from a on for which c isn't 0
//   coef(p,k)  degree(p)  lowest(p)    of a polynomial: the coefficient of x^k, and the largest and smallest exponent
//   coefs(p)  poly(l)  diff(p)  at(p,c)    the list of all coefficients from x^0 on, a polynomial from that, its derivative,
//                      and its value for x = c
//   l[i]  len(l)       the items count from 1, and l[-1] is the last one
//   join(l,...)  slice(l,a,b)  reverse(l)  sort(l)  set(l)  replace(l,i,c)  remove(l,i)  has(l,c)  count(l,c)
//   pad(l,m)           l + m, where the shorter one gets zeros at the end
//   flat(l)            the items of its items in one list
//   divisors(n)  factors(n)  digits(n,b)    lists. factors has [p,e] for each prime power, digits the lowest digit first
//   A000041(n)  A007318(n,k)    a term of another sequence, which is 0 before its offset, or an entry of a triangle

#include "native/native.hpp"

class Program {
public:
    explicit Program(const string &text, const FindSequence &find = find_native);  // throws a runtime_error if it can't be read
    Program(const Program &other);  // without what the other one remembers
    Program &operator=(const Program &other);
    ~Program();

    static bool is_one(const string &text) { return text.find(';') != string::npos; }

    // It remembers what the next values can use, so each thread needs its own
    Num at(ll n, ll k, Limits &limits) const;

private:
    struct Code;
    struct Memory;
    shared_ptr<const Code> code;
    FindSequence find;
    unique_ptr<Memory> memory;
};
