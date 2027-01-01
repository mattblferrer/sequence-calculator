#pragma once

// Permutations and words, the family PW. Only for use in src/native.

#include <map>

#include "native/native.hpp"

// words.cpp: words and permutations with a condition, such as "letters=0..1;length=n;where=count(001)=count(010)"
NativeSequence word_sequence(int id, ll offset, ll largest, const string &rule);

// The parts of a rule, such as letters=0..1 and length=n in "letters=0..1;length=n", for all kinds of rules here
class RuleParts {
public:
    explicit RuleParts(const string &text);
    bool has(const string &name) const { return parts.count(name) > 0; }
    string take(const string &name);  // what it says, or nothing if it isn't there. Each one can only be taken once
    void finish() const;              // throws an error if a part is left that nothing has taken

private:
    map<string, string> parts;
};

// slope * n + shift, from a text such as n, 2n+1, -n or 7
struct Linear {
    ll slope = 0, shift = 0;
    ll operator()(ll n) const { return slope * n + shift; }
};
Linear read_linear(const string &text);

// number_strings.cpp: strings of numbers with a given sum, trace or growth, such as "numbers=0..2;length=n;sum=i^2*x;total=2*n^2"
NativeSequence number_strings(ll offset, ll largest, const string &rule);
// word_collections.cpp: sets and multisets of words, such as "words=prefix;letters=3;collection=sets"
NativeSequence word_collections(ll offset, ll largest, const string &rule);
// substitutions.cpp: words made by replacing letters, such as "word=0->1, 1->0 1 1 1;start=0;limit=0"
NativeSequence substitution_word(ll offset, ll largest, const string &rule, const FindSequence &find);

vector<NativeSequence> permutation_counts();  // permutation_counts.cpp
vector<NativeSequence> word_counts();         // word_counts.cpp
vector<NativeSequence> string_states();       // string_states.cpp
