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

// The tests for primes in one calculation. Above 3.3 * 10^24, the Baillie-PSW test is quick, but a proof takes about 10 to 1000
// times as long. So proofs wait until a number passes everything else. With "unproven", there are none.
class PrimeTests {
public:
    PrimeTests(bool unproven, Limits &limits): unproven(unproven), limits(limits) {}

    // False is certain, and true may have to wait for proven(). The hint is a number that the value is calculated from, see
    // prove_prime in tools.hpp.
    bool prime(const Num &value, const Num &hint);
    bool composite(const Num &value);  // certain; also false for numbers below 2
    bool proven();                     // proves those that wait. If it returns false, one of them isn't prime
    void forget() { waiting.clear(); }

private:
    bool unproven;
    Limits &limits;
    vector<pair<Num, ll>> waiting;  // with the hints
};

// For "mod 8 1 3": which of 0, 1, ..., m - 1 are among the numbers after m
vector<char> wanted_residues(const vector<ll> &numbers);
inline ll positive_rest(ll a, ll m) { return (a % m + m) % m; }
