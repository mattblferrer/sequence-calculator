#pragma once

// What prime_table.cpp and number_table.cpp share: a search is a line of text such as "primes; mod 4 1; prime 2*p+1",
// which has parts with a semicolon between them, and each part starts with its name. Only for use in src/native.

#include "native/tools.hpp"

ll read_ll(const string &text);           // the whole text has to be a number
int read_a_number(const string &name);    // 45 for A000045

struct SearchPart {
    string name, text;  // text is all after the name

    vector<ll> numbers(size_t least, size_t most = SIZE_MAX) const;  // the text, if it is this many whole numbers
};

vector<SearchPart> read_search(const string &line);  // at least one part
string without_spaces_around(const string &text);

// Is it prime? If only the Baillie-PSW test says so, which isn't a proof, this is an error, except with "unproven".
bool certain_prime(const Num &value, bool unproven, Limits &limits);

// For "mod 8 1 3": which of 0, 1, ..., m - 1 are among the numbers after m
vector<char> wanted_residues(const vector<ll> &numbers);
inline ll positive_rest(ll a, ll m) { return (a % m + m) % m; }
