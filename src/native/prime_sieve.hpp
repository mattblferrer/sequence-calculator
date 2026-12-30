#pragma once

// The primes from any number on, in order, for searches that go through them. Only for use in src/native.

#include "native/tools.hpp"

// A sieve of Eratosthenes that takes one stretch after the other. A byte stands for 30 numbers and has a bit for each of
// the 8 that 2, 3 and 5 don't divide, so 10^9 numbers take about 0.3 seconds.
class PrimeSieve {
public:
    explicit PrimeSieve(ll start, Limits &limits);  // start >= 0

    // Calls visit(p) for each prime p >= start, in increasing order, until it returns false.
    template <class Visit>
    void visit(Visit visit) {
        for (ll p : {2, 3, 5})
            if (p >= start && !visit(p)) return;
        while (true) {
            next();
            for (size_t i = 0; i < marks.size(); i++)
                for (unsigned bits = marks[i]; bits; bits &= bits - 1) {
                    const ll p = 30 * (first + (ll)i) + RESIDUES[__builtin_ctz(bits)];
                    if (p >= start && !visit(p)) return;
                }
        }
    }

    // How many primes there are up to each of the numbers, which increase. The start has to be 0.
    vector<ll> counts(const vector<ll> &up_to);

private:
    static constexpr ll RESIDUES[8] = {1, 7, 11, 13, 17, 19, 23, 29};
    static constexpr ll LARGEST_SIZE = 1 << 16;  // bytes, so that it fits in the cache
    struct Striker {
        ll p;
        ll next[8];             // the byte of the next multiple of p for each residue of the other factor
        unsigned char keep[8];  // the byte without its bit
    };

    void next();  // the next stretch
    void add_strikers(ll most);

    Limits &limits;
    ll start, first, size = 1 << 10;  // the stretch starts at 30 * first
    ll known = 6;                     // the strikers are the primes above 5 up to here
    vector<Striker> strikers;
    vector<unsigned char> marks;
};
