#pragma once

// The language for partitions and compositions with a rule for their parts, such as "parts=1 mod 2;each=1". partitions.cpp
// counts them. A rule has these, with a semicolon between them:
//
//     parts=    which numbers can be a part, see below. Without it, all of them
//     kinds=    how many kinds of the parts 1, 2, 3, ... there are; the last number holds for all larger parts. Or a
//               formula in k for the part k, such as k*(k+1)/2
//     each=     how often a part, of one kind, can be used: 1 for distinct parts. Without it, as often as it fits
//     times=    a formula in m and k instead: in how many ways the part k can be used m times. times=m<>1 stands for "not
//               exactly once", and times=m<=k for "the part k at most k times". It has to be 1 for m = 0, other than for
//               parts=1,2,5 and other lists, where times=m>=1 stands for "each of them at least once"
//     count=    exactly this many parts, or count<= at most, or count>= at least. Or even, or odd, or a formula in j and
//               n that isn't 0 if j parts are allowed, such as n%j=0
//     with=     these parts have to be there, each at least once: with=3 and parts=if k>=3 if the least part is 3
//     least=    a formula in k and n that isn't 0 if the least part can be k. greatest= is the same for the greatest
//     order=    partition (the default), or composition, where the order of the parts matters
//     zeros=1   parts can also be 0. Only for compositions with a count
//     gcd=1     only those whose parts have no common factor, or gcd=common only the others
//     of=       partitions of this instead of n, a formula in n such as n^2
//     empty=    the number of partitions of 0, if it isn't the one by the rule: some entries don't count the empty one
//
// The parts can be
//
//     all                    1, 2, 3, ...
//     1,5,10                 a list. A number that is twice in it comes in two kinds
//     1,4 mod 5              those that leave these remainders
//     primes
//     k^3 or 2^k             the cubes, or the powers 1, 2, 4, ...
//     divisors               the divisors of n
//     if <formula>           the k for which a formula in k and n isn't 0, such as "if isprime(k)+(k=1)"
//     values 1 k*(k+1)/2     the values of a formula in k and n for k = 1, 2, 3, ... They can't decrease
//     A000045                the terms above 0 of another sequence, each once. They can't decrease after the first few
//     not <parts>            all others
//     <parts> or <parts>     those in any of these sets
//     <parts> where <formula>        those of all that is before it for which a formula in k and n isn't 0
//     <parts> and <parts>    those in any of these sets, and each set has to have a part in the partition
//
// "where" goes before "or", and "or" before "and". A formula can have all that formulas.cpp knows.

#include "native/tools.hpp"

struct PartRule {
    struct Atom {  // one set of parts, such as "not A000217 where k%2=1"
        string text, where;
        bool negated = false;
    };
    vector<vector<Atom>> groups;  // the sets joined by "or", for each part of an "and"

    vector<ll> kinds;  // of the parts 1, 2, 3, ...; empty for one kind each
    string kinds_formula;
    ll each = 0;       // 0 for any number
    string times;

    enum class Count { Any, Exactly, AtMost, AtLeast, Even, Odd, Formula };
    Count count_rule = Count::Any;
    ll count = 0;
    string count_formula;

    vector<ll> with;
    string least, greatest;
    bool composition = false, zeros = false;
    bool coprime = false, common_factor = false;
    string of;
    optional<ll> empty;

    explicit PartRule(const string &text);  // throws a runtime_error if it can't be read

    bool each_term_alone() const;       // does the rule depend on n, other than in "of"?
    optional<vector<ll>> listed() const;  // the parts, if they are only a list
    bool is_fraction() const;           // is the generating function a fraction of two polynomials? See partitions.cpp
    // Rules such as "parts=primes where k^2<=n", where n only says how large the parts can be
    struct Bound;
    optional<Bound> bound() const;

    bool is_plain() const;              // are these all partitions, of n or of the number that "of" says?
    vector<int> sources() const;        // the other sequences in "parts"

    // How many kinds of each part k from 0 to last there are for the term n, for each part of an "and"
    vector<vector<ll>> kinds_up_to(ll n, ll last, const FindSequence &find, Limits &limits) const;
};

// The parts are those of the base with left <= right, or < if it is strict, such as k^2 <= n. Left only has k, and right only n
struct PartRule::Bound {
    PartRule base;
    string left, right;
    bool strict;
};
