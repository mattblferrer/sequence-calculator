// Sequences that describe themselves, or where each step depends on the numbers left by the steps before.

#include "native/tools.hpp"

// A000002, Kolakoski sequence, of 1s and 2s, which lists the lengths of its own runs: https://oeis.org/A000002
// It is made by reading an earlier place of itself, which reads an even earlier one, and so on. Each level only needs two
// bits, which are kept in x and y, so it needs no list. The method is David Eppstein's, from
// https://11011110.github.io/blog/2016/10/14/kolakoski-sequence-via.html
static Num kolakoski(const Num &n, Limits &limits) {
    ll x = -1, y = -1;
    for (ll i = 1; i < n.small(); i++) {
        ll flip = y & ~(y + 1);  // the levels that are at the end of a run
        x ^= flip;
        y = (y + 1) | (flip & (x >> 1));
        if (i % 65536 == 0) limits.tick(65536);
    }
    return x & 1 ? 1 : 2;
}

// A001462, Golomb's sequence, where n occurs a(n) times: https://oeis.org/A001462
// a(n) is the smallest k with a(1) + ... + a(k) >= n. The k with a(k) = v are a run of a(v) places that adds v a(v), so
// it can go through the values v, and only needs the sequence up to there, about n^0.38 terms.
static Num golomb(const Num &n, Limits &limits) {
    vector<int> a{0, 1};
    ll sum = 0, places = 0;
    for (ll v = 1;; v++) {
        if (v > 1) a.push_back(1 + a[v - a[a[v - 1]]]);  // Colin Mallows, see "Formula" there
        limits.tick(2);
        if (sum + v * a[v] >= n.small()) return places + (n.small() - sum + v - 1) / v;
        sum += v * a[v];
        places += a[v];
    }
}

// Numbers 1 to size, from which the k-th one that is left can be taken away. A Fenwick tree.
class Remaining {
public:
    explicit Remaining(ll size): left(size), tree(size + 1) {
        for (ll i = 1; i <= size; i++) tree[i] = (int)(i & -i);
        while (top * 2 <= size) top *= 2;
    }
    ll count() const { return left; }
    ll find(ll k) const {
        ll at = 0;
        for (ll step = top; step; step /= 2)
            if (at + step < (ll)tree.size() && tree[at + step] < k) at += step, k -= tree[at];
        return at + 1;
    }
    void remove(ll number) {
        for (left--; number < (ll)tree.size(); number += number & -number) tree[number]--;
    }

private:
    ll left, top = 1;
    vector<int> tree;
};

// The lucky numbers up to a bound: from the odd numbers, take away every third one, because 3 is the second one left. The
// third one left is 7, so take away every seventh, and so on.
static vector<ll> luckies_up_to(ll bound, Limits &limits) {
    Remaining odd((bound + 1) / 2);  // k stands for 2k - 1
    for (ll i = 2; i <= odd.count(); i++) {
        ll lucky = 2 * odd.find(i) - 1;
        if (lucky > odd.count()) break;
        for (ll place = lucky; place <= odd.count(); place += lucky - 1) {  // one less, because one is gone
            odd.remove(odd.find(place));
            limits.tick(40);
        }
    }
    vector<ll> result;
    for (ll i = 1; i <= odd.count(); i++) result.push_back(2 * odd.find(i) - 1);
    limits.tick(20 * odd.count());
    return result;
}

// A000959: https://oeis.org/A000959
// Goes backward: the number in place k after taking away every m-th one was in place k + floor((k - 1) / (m - 1)) before.
// Only the lucky numbers m up to n matter.
static Num lucky(const Num &n, Limits &limits) {
    vector<ll> luckies = luckies_up_to(n.small(), limits);
    ll place = n.small();
    for (size_t i = luckies.size(); i-- > 1;) place += (place - 1) / (luckies[i] - 1);
    return 2 * place - 1;
}

static vector<Num> lucky_list(ll n, Limits &limits) {
    vector<ll> luckies = luckies_up_to(lucky(n, limits).small(), limits);
    return {luckies.begin(), luckies.end()};
}

vector<NativeSequence> greedy_sequences() {
    return {
        {2, 1, 2000000000, kolakoski,
         "Goes through the sequence once. Eppstein's method keeps two bits for each level at which it reads itself."},
        {1462, 1, 1000000000000000000, golomb,
         "Finds the first k with a(1) + ... + a(k) >= n, by adding up whole runs of equal terms."},
        {.id = 959, .offset = 1, .largest = 10000000, .compute = lucky,
         .method = "Lists the lucky numbers up to n, then follows place n backward through each round of the sieve.",
         .list = lucky_list},
    };
}
