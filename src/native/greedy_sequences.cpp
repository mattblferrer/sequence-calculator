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

// A005132, Recaman's sequence: https://oeis.org/A005132
// Each step goes n down if that is a new number above 0, and n up otherwise.
static vector<Num> recaman_list(ll n, Limits &limits) {
    vector<bool> used(1, true);
    vector<Num> terms{0};
    ll at = 0;
    for (ll i = 1; i <= n; i++) {
        at = at - i > 0 && !used[at - i] ? at - i : at + i;
        if (at >= (ll)used.size()) used.resize(2 * at + 1);
        used[at] = true;
        terms.push_back(at);
        limits.tick(4);
    }
    return terms;
}

static Num recaman(const Num &n, Limits &limits) {  // the same, without keeping the terms
    vector<bool> used(1, true);
    ll at = 0;
    for (ll i = 1; i <= n.small(); i++) {
        at = at - i > 0 && !used[at - i] ? at - i : at + i;
        if (at >= (ll)used.size()) used.resize(at + at / 2 + 1);
        used[at] = true;
        limits.tick(4);
    }
    return at;
}

// A064413, EKG sequence: 1, 2, and then always the smallest new number that has a common factor with the last one:
// https://oeis.org/A064413
// For each prime, it keeps the smallest multiple that is still unused. The next term is the smallest of those for the
// primes of the last term.
static vector<int> ekg_terms(ll n, Limits &limits) {
    for (ll bound = 2 * n + 100;; bound *= 2) {  // starts again if a number above the bound comes up
        vector<int> prime_of(bound + 1), multiple(bound + 1);  // a prime factor of each number; the multiples
        for (ll p = 2; p <= bound; p++) {
            if (prime_of[p]) continue;
            multiple[p] = (int)p;
            limits.tick(bound / p);
            for (ll m = p; m <= bound; m += p) prime_of[m] = (int)p;
        }
        vector<char> used(bound + 1);
        used[1] = used[2] = 1;
        vector<int> terms{1, 2};
        while ((ll)terms.size() < n) {
            ll next = bound + 1;
            for (int rest = terms.back(); rest > 1;) {
                const int p = prime_of[rest];
                while (rest % p == 0) rest /= p;
                ll m = multiple[p];
                while (m <= bound && used[m]) m += p;
                multiple[p] = (int)m;
                next = min(next, m);
                limits.tick(8);
            }
            if (next > bound) break;
            used[next] = 1;
            terms.push_back((int)next);
        }
        if ((ll)terms.size() < n) continue;
        terms.resize(n);
        return terms;
    }
}

static Num ekg(const Num &n, Limits &limits) { return ekg_terms(n.small(), limits).back(); }

static vector<Num> ekg_list(ll n, Limits &limits) {
    vector<int> terms = ekg_terms(n, limits);
    return {terms.begin(), terms.end()};
}

// A003044 and A003045: after the first terms, each is the next number that is a sum of two different earlier terms in
// exactly "ways" ways: https://oeis.org/A003044
template <int WAYS>
static vector<Num> sums_in_some_ways(ll n, Limits &limits) {
    static constexpr ll GIVEN = 2 * WAYS;  // 1, 2, 3, 4 for two ways, and up to 6 for three
    vector<ll> a;
    vector<unsigned short> ways(1);  // for each number, how many pairs have this sum
    while ((ll)a.size() < n) {
        ll next = a.empty() ? 1 : a.back() + 1;
        if ((ll)a.size() >= GIVEN) {
            while (next < (ll)ways.size() && ways[(size_t)next] != WAYS) next++;
            // Up to twice the last term there are sums. If none of them fits, then there is no next term.
            if (next >= (ll)ways.size()) throw EvalError(Failure::Internal, "no number is such a sum");
        }
        ways.resize((size_t)(2 * next + 1));
        for (ll earlier : a) ways[(size_t)(earlier + next)]++;
        a.push_back(next);
        limits.tick((ll)a.size() + 10);
    }
    return {a.begin(), a.end()};
}

// A004978, a(1) = 1, a(2) = 2, and then the smallest step that isn't a difference of two earlier terms:
// https://oeis.org/A004978
// The steps only get longer. So it only marks differences up to a bound that is doubled when the steps get there.
static vector<Num> new_steps_list(ll n, Limits &limits) {
    vector<ll> a{1, 2};
    vector<char> used;
    const auto mark = [&](size_t j) {  // the differences with all terms before a[j]
        for (size_t k = j; k-- > 0 && a[j] - a[k] < (ll)used.size();) used[(size_t)(a[j] - a[k])] = true, limits.tick();
    };
    const auto mark_all = [&](size_t bound) {
        used.assign(bound, false);
        for (size_t j = 1; j < a.size(); j++) mark(j);
    };
    mark_all(1024);
    ll step = 1;
    while ((ll)a.size() < n) {
        while (used[(size_t)step]) {
            if (++step == (ll)used.size()) mark_all(2 * used.size());
            limits.tick();
        }
        a.push_back(a.back() + step);
        mark(a.size() - 1);
    }
    a.resize((size_t)n);
    return {a.begin(), a.end()};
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
        {.id = 5132, .offset = 0, .largest = 100000000, .compute = recaman,
         .method = "Goes n down if that number is new, and n up otherwise, and remembers which numbers were used.",
         .list = recaman_list},
        {.id = 64413, .offset = 1, .largest = 10000000, .compute = ekg,
         .method = "Keeps the smallest unused multiple of every prime, and takes the smallest one for the primes of the last "
                   "term.",
         .list = ekg_list},
        from_list(3044, 1, 50000, sums_in_some_ways<2>, "Counts in how many ways each number is a sum of two terms."),
        from_list(3045, 1, 50000, sums_in_some_ways<3>, "Counts in how many ways each number is a sum of two terms."),
        from_list(4978, 1, 1000000, new_steps_list, "Marks the differences of all terms so far that could be next."),
    };
}
