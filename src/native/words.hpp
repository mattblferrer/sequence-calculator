#pragma once

// Permutations and words, the family PW. Only for use in src/native.

#include "native/native.hpp"

// words.cpp: words and permutations with a condition, such as "letters=0..1;length=n;where=count(001)=count(010)"
NativeSequence word_sequence(int id, ll offset, ll largest, const string &rule);

vector<NativeSequence> permutation_counts();  // permutation_counts.cpp
vector<NativeSequence> word_counts();         // word_counts.cpp
vector<NativeSequence> string_states();       // string_states.cpp
