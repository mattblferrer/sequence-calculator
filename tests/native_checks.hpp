#pragma once

// Helpers to compare native sequences with direct calculations.

#include <numeric>

#include "check.hpp"
#include "native/native.hpp"
#include "num/a_number.hpp"
#include "num/big_math.hpp"

inline Limits no_limits;

inline Num term(int id, const Num &n) { return compute_native(*find_native(id), n, no_limits); }

// compares a(first), a(first + 1), ... with values from a direct calculation, and the list of all terms if there is one
inline void check_terms(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    vector<Num> listed;
    if (sequence.list) listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    const ComputeOne several = compute_several(sequence);
    for (size_t i = 0; i < expected.size(); i++) {
        const Num value = term(id, sequence.offset + (ll)i);
        if (value != expected[i]) cerr << a_number(id) << " at n = " << sequence.offset + (ll)i << "\n";
        CHECK_EQUAL(value.to_string(), expected[i].to_string());
        if (sequence.remembering) CHECK_EQUAL(several(sequence.offset + (ll)i, no_limits).to_string(), expected[i].to_string());
        if (sequence.list) CHECK_EQUAL(listed.at(i).to_string(), expected[i].to_string());
    }
}

// the first terms of a function
inline void check_function(int id, ll last, const function<Num(ll n)> &definition) {
    vector<Num> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_terms(id, expected);
}

// the numbers up to a bound that have a property
inline void check_search(int id, ll first, ll bound, const function<bool(ll n)> &belongs) {
    vector<Num> expected;
    for (ll n = first; n <= bound; n++)
        if (belongs(n)) expected.push_back(n);
    check_terms(id, expected);
}

// For a long list, where each term alone computes the list again: the list, and a few terms alone
inline void check_list(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
        if (listed[i] != expected[i]) {
            cerr << a_number(id) << " at n = " << sequence.offset + (ll)i << "\n";
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
            break;
        }
    for (size_t i = expected.size(); i > 0; i /= 2)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i - 1).to_string(), expected[i - 1].to_string());
}

// For a sequence where a term alone takes about as long as the list of all: the list, and a few terms alone
inline void check_all_terms(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const ll last = sequence.offset + (ll)expected.size() - 1;
    vector<Num> listed;
    if (sequence.list) listed = sequence.list(last, no_limits);
    else
        for (ll n = sequence.offset; n <= last; n++) listed.push_back(term(id, n));
    CHECK_EQUAL(listed.size(), expected.size());
    ll wrong = 0;
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++) wrong += listed[i] != expected[i];
    if (wrong) cerr << a_number(id) << ": " << wrong << " wrong\n";
    CHECK_EQUAL(wrong, 0);
    for (size_t i = 0; i < expected.size(); i += expected.size() / 7 + 1)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i).to_string(), expected[i].to_string());
}

// all numbers up to the bound that belong to the sequence
inline void check_all_up_to(int id, ll bound, const function<bool(ll n)> &belongs, ll first = 1) {
    vector<Num> expected;
    for (ll n = first; n <= bound; n++)
        if (belongs(n)) expected.push_back(n);
    check_list(id, expected);
}

inline vector<ll> divisors_of(ll n) {
    vector<ll> divisors;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0) divisors.push_back(d);
    return divisors;
}

inline ll divisor_total(ll n, const function<ll(ll d)> &f) {
    ll sum = 0;
    for (ll d : divisors_of(n)) sum += f(d);
    return sum;
}

inline bool prime(ll n) {
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return n > 1;
}

inline vector<ll> prime_factors_of(ll n) {  // with repeats, in increasing order
    vector<ll> factors;
    for (ll p = 2; n > 1; p++)
        for (; n % p == 0; n /= p) factors.push_back(p);
    return factors;
}

inline ll prime_index(ll p) {
    ll count = 0;
    for (ll q = 2; q <= p; q++) count += prime(q);
    return count;
}

inline vector<BigInt> pascal_row(int n) {
    vector<BigInt> row{1};
    for (int i = 0; i < n; i++) {
        row.push_back(0);
        for (size_t j = row.size() - 1; j > 0; j--) row[j] += row[j - 1];
    }
    return row;
}

// Is a(count) the last one up to the bound?
inline void check_count(int id, ll count, ll bound) {
    CHECK(term(id, count) <= Num(bound));
    CHECK(term(id, count + 1) > Num(bound));
}

// main for a test program with many tests. usage: test_x [part] [parts]    runs all of them, or only part 0, 1, ...
inline int run_part(const vector<void (*)()> &tests, int argc, char **argv) {
    const size_t part = argc == 3 ? stoul(argv[1]) : 0, parts = argc == 3 ? stoul(argv[2]) : 1;
    for (size_t i = part; i < tests.size(); i += parts) tests[i]();
    return test_result();
}

inline void check_error(const function<void()> &action, const string &part_of_message) {
    try {
        action();
        CHECK(false);
    }
    catch (const exception &error) {
        if (string(error.what()).find(part_of_message) == string::npos) cerr << "    got " << error.what() << "\n";
        CHECK(string(error.what()).find(part_of_message) != string::npos);
    }
}
