#pragma once

// The numbers that are sums of a fixed number of terms g(n), such as squares, in some number of ways. The order of the
// terms doesn't matter. Only for searches, see number_table.cpp.

#include "native/tools.hpp"

struct SumRule {
    int count;              // how many terms
    bool distinct;          // do they have to be different?
    ll least_ways, most_ways;  // LLONG_MAX for any number of ways
    ll first;               // the first n for g(n). From there on, g has to increase, and can't be negative
    string formula;         // for g(n)
};

SumRule read_sum_rule(const string &text);  // "2 any 1 - 0 n^2" for sums of two squares, see number_table.cpp

class SumsOfTerms {
public:
    SumsOfTerms(const SumRule &rule, Limits &limits);
    ~SumsOfTerms();

    // The numbers in [low, high) that are such sums, in increasing order. Each call has to go on after the last one.
    vector<ll> between(ll low, ll high);
    // The next numbers, at least one, and up to where these are all: for going through them without knowing how rare they are
    vector<ll> next(ll &low, ll &high);
    // Can it test one number without looking at all the numbers around it? Then "contains" does so
    bool can_test_one() const;
    bool contains(ll value);

private:
    class Terms;
    void find_more(ll least_high);
    void enumerate(ll high);
    void tabulate(ll high);
    void fill_smaller(ll high);

    SumRule rule;
    Limits &limits;
    shared_ptr<Terms> terms;
    int most_counted;              // more ways than this don't matter
    vector<ll> found;              // the sums in [low, high)
    ll low = 0, high = 0;
    double density = 1;            // the sums in each stretch of numbers, with all their ways
    vector<char> smaller;          // which numbers are sums of one term less, for contains
    unique_ptr<SumsOfTerms> of_smaller;
};
