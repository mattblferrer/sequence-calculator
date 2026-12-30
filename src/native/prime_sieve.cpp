#include "native/prime_sieve.hpp"

#include <bit>

PrimeSieve::PrimeSieve(ll start, Limits &limits): limits(limits), start(start), first(start / 30) {}

// adds the primes up to "most" that aren't there yet. The multiples below p^2 have a smaller factor.
void PrimeSieve::add_strikers(ll most) {
    if (most <= known) return;
    most = max(most, 2 * known);  // so that this is rare
    for (ll p : primes_between(known + 1, most, limits)) {
        Striker striker{p, {}, {}};
        const ll least = max(p, (30 * first + p - 1) / p);
        for (int i = 0; i < 8; i++) {
            const ll factor = least + ((RESIDUES[i] - least) % 30 + 30) % 30, multiple = p * factor;
            const auto bit = find(begin(RESIDUES), end(RESIDUES), multiple % 30) - begin(RESIDUES);
            striker.next[i] = multiple / 30;
            striker.keep[i] = (unsigned char)~(1 << bit);
        }
        strikers.push_back(striker);
    }
    known = most;
}

void PrimeSieve::next() {
    if (!marks.empty()) {
        first += (ll)marks.size();
        size = min(2 * size, LARGEST_SIZE);
    }
    const ll after = first + size;
    add_strikers(isqrt(30 * after));
    limits.tick(8 * size + 8 * (ll)strikers.size());
    marks.assign(size, 0xff);
    if (first == 0) marks[0] = 0xfe;  // 1 isn't prime
    for (Striker &striker : strikers) {
        if (striker.p * striker.p >= 30 * after) break;
        for (int i = 0; i < 8; i++) {
            ll at = striker.next[i];
            const unsigned char keep = striker.keep[i];
            for (; at < after; at += striker.p) marks[at - first] &= keep;
            striker.next[i] = at;
        }
    }
}

vector<ll> PrimeSieve::counts(const vector<ll> &up_to) {
    vector<ll> found;
    ll before = 3;  // 2, 3, 5 and the primes before the byte "at"
    size_t at = 0;
    for (ll x : up_to) {
        if (x < 7) {
            found.push_back((x >= 2) + (x >= 3) + (x >= 5));
            continue;
        }
        while (first + (ll)marks.size() <= x / 30 || marks.empty()) {
            for (; at < marks.size(); at++) before += popcount(marks[at]);
            next();
            at = 0;
        }
        for (; first + (ll)at < x / 30; at++) before += popcount(marks[at]);
        ll here = 0;
        for (int i = 0; i < 8; i++) here += (marks[at] >> i & 1) && RESIDUES[i] <= x % 30;
        found.push_back(before + here);
    }
    return found;
}
