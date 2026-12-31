#pragma once

// Numbers modulo a prime, to compare sequences with a second method that goes further than their b-files.

#include "native_checks.hpp"

namespace {  // so that power() is the one below, and not that of native/tools.hpp

constexpr ll P = 1000000007;

struct Mod {  // a number modulo P
    ll v = 0;
    Mod(ll x = 0): v((x % P + P) % P) {}
    Mod &operator+=(const Mod &o) {
        v += o.v;
        if (v >= P) v -= P;
        return *this;
    }
    Mod operator+(const Mod &o) const { return Mod(*this) += o; }
    Mod operator-(const Mod &o) const { return Mod(v - o.v); }
    Mod operator*(const Mod &o) const { return Mod(v * o.v); }
    bool operator==(const Mod &o) const { return v == o.v; }
};

inline Mod power(Mod base, ll exponent) {
    Mod result = 1;
    for (; exponent; exponent /= 2, base = base * base)
        if (exponent % 2) result = result * base;
    return result;
}

inline Mod inverse(const Mod &x) { return power(x, P - 2); }

inline Mod choose(ll n, ll k) {
    static vector<Mod> factorial{1}, inverted{1};
    if (k < 0 || k > n) return 0;
    while ((ll)factorial.size() <= n) {
        factorial.push_back(factorial.back() * (ll)factorial.size());
        inverted.push_back(inverse(factorial.back()));
    }
    return factorial[n] * inverted[k] * inverted[n - k];
}

// The first terms of a sequence, from its list, modulo P against the expected ones: a(offset), a(offset + 1), ...
inline void check_modulo(int id, const vector<Mod> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const ll last = sequence.offset + (ll)expected.size() - 1;
    vector<Num> terms;
    if (sequence.list) terms = sequence.list(last, no_limits);
    else {
        const ComputeOne several = compute_several(sequence);
        for (ll n = sequence.offset; n <= last; n++) terms.push_back(several(n, no_limits));
    }
    CHECK_EQUAL(terms.size(), expected.size());
    ll wrong = 0;
    for (size_t i = 0; i < min(terms.size(), expected.size()); i++)
        if (!(Mod((terms[i] % Num(P)).small()) == expected[i])) wrong++;
    if (wrong) cerr << a_number(id) << ": " << wrong << " wrong modulo " << P << "\n";
    CHECK_EQUAL(wrong, 0);
}

inline void check_modulo(int id, ll last, const function<Mod(ll n)> &definition) {
    vector<Mod> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_modulo(id, expected);
}

}  // namespace
