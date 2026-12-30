// The sequences of PT-1, the first batch of partitions, that aren't in partition_counts.cpp: rules for the engine in
// partitions.cpp, generating functions, and sums of roots such as sqrt(x1) + sqrt(x2) <= n. See docs/families/15-partitions.md.

#include <cmath>
#include <numeric>

#include "native/generating_functions.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"
#include "num/real.hpp"

static vector<Num> to_nums(const vector<BigInt> &values) { return {values.begin(), values.end()}; }

// ---- sums of roots ----

namespace {

// x^(p/q): sqrt for p/q = 1/2, and the square of the cube root for 2/3
struct Root {
    int p, q;
    double of(ll x) const { return q == 2 ? sqrt((double)x) : cbrt((double)x * (double)x); }
    // the largest x with x^(p/q) at most r, roughly
    ll inverse(double r) const { return r <= 0 ? 0 : (ll)floor(q == 2 ? r * r : r * sqrt(r)); }
    // k if x = k^q, otherwise 0
    ll whole_root(ll x) const {
        ll k = q == 2 ? isqrt(x) : (ll)llround(cbrt((double)x));
        while (k > 0 && power(k, q) > x) k--;
        while (power(k + 1, q) <= x) k++;
        return power(k, q) == x ? k : 0;
    }
};

// Close to a whole number, the sums are compared exactly. Doubles are off by less than 1e-12 here.
constexpr double TOLERANCE = 1e-9;

// Is the sum of x^(p/q) over the numbers at most n? If it is n exactly, all x are q-th powers, because the roots of
// numbers without q-th powers in them are linearly independent over the rationals (Besicovitch, J. London Math. Soc.
// 15, 1940). Otherwise it differs from n, and enough places show by how much.
bool exactly_at_most(const vector<ll> &xs, Root kind, ll n, Limits &limits) {
    ll whole = 0;
    bool all_whole = true;
    for (ll x : xs) {
        const ll k = kind.whole_root(x);
        if (!k) all_whole = false;
        whole += power(k, kind.p);
    }
    if (all_whole) return whole <= n;
    for (ll places = 40; places <= 2560; places *= 2) {
        const Precision precision = Precision::at_least(places, limits);
        Real sum(-n, precision);
        for (ll x : xs) sum = sum + root(Real(power(x, kind.p), precision), kind.q);
        if (sum.least_size() > 0) return sum.value.sign < 0;
    }
    throw EvalError(Failure::Internal, "a sum of roots is too close to a whole number");
}

// The number of x from "from" on that still fit after the numbers in xs, whose roots add up to about "sum"
ll how_many_fit(vector<ll> &xs, double sum, ll from, Root root, ll n, Limits &limits) {
    auto fits = [&](ll x) {
        const double difference = sum + root.of(x) - (double)n;
        if (fabs(difference) > TOLERANCE) return difference < 0;
        xs.push_back(x);
        const bool result = exactly_at_most(xs, root, n, limits);
        xs.pop_back();
        return result;
    };
    ll last = root.inverse((double)n - sum);
    while (fits(last + 1)) last++;
    while (last >= from && !fits(last)) last--;
    return max(0LL, last - from + 1);
}

// The number of ways to choose "parts" numbers x1 <= x2 <= ... (or x1 < x2 < ...) with x1^(p/q) + x2^(p/q) + ... <= n
ll fixed_count(ll n, ll parts, bool distinct, Root root, vector<ll> &xs, double sum, ll from, Limits &limits) {
    const ll left = parts - (ll)xs.size();
    if (left == 1) return how_many_fit(xs, sum, from, root, n, limits);
    ll total = 0;
    for (ll x = from; sum + (double)left * root.of(x) <= (double)n + TOLERANCE; x++) {
        xs.push_back(x);
        total += fixed_count(n, parts, distinct, root, xs, sum + root.of(x), distinct ? x + 1 : x, limits);
        xs.pop_back();
        limits.tick(4);
    }
    return total;
}

// sum of floor((a i + b) / m) for i from 0 to count - 1, with a, b >= 0 and m > 0 (by Euclid's algorithm on a and m)
i128 floor_sum(i128 count, i128 m, i128 a, i128 b) {
    i128 total = 0;
    while (true) {
        if (a >= m) total += count * (count - 1) / 2 * (a / m), a %= m;
        if (b >= m) total += count * (b / m), b %= m;
        const i128 top = a * count + b;
        if (top < m) return total;
        count = top / m, b = top % m;
        swap(m, a);
    }
}

i128 isqrt128(i128 n) {
    i128 r = (i128)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

}  // namespace

// A000339, the pairs x1 <= x2 with sqrt(x1) + sqrt(x2) <= n: https://oeis.org/A000339
// For x1 <= M = floor(n^2 / 4), x2 goes from x1 to floor((n - sqrt(x1))^2) = n^2 + x1 - ceil(2 n sqrt(x1)). So the number
// is M (n^2 + 1) minus the sum of ceil(2n sqrt(x)) for x from 1 to M. That sum is M + U M minus the sum of
// floor(u^2 / (2n)^2) for u from 1 to U = floor(sqrt(4 n^2 M - 1)), and with u = 2n t + r, that is a sum of t^2 and of
// floor((4n r t + r^2) / (2n)^2), which Euclid's algorithm adds up for each r. All of it is exact.
static Num root_pairs(const Num &index, Limits &limits) {
    const i128 n = index.small(), m = n * n / 4, width = 2 * n;
    if (m == 0) return 0;
    const i128 last = isqrt128(4 * n * n * m - 1);
    i128 squares = 0;  // the sum of floor(u^2 / width^2) for u from 0 to last
    for (i128 r = 0; r < width && r <= last; r++) {
        const i128 count = (last - r) / width + 1;  // of t
        squares += (count - 1) * count * (2 * count - 1) / 6 + floor_sum(count, width * width, 2 * width * r, r * r);
        limits.tick(20);
    }
    return to_num(m * (n * n + 1) - (m + last * m - squares));
}

// A000263, the same with x1 < x2: without the M pairs with x1 = x2: https://oeis.org/A000263
static Num distinct_root_pairs(const Num &n, Limits &limits) {
    return root_pairs(n, limits) - Num(n.small() * n.small() / 4);
}

static NativeSequence root_sum(int id, ll offset, ll largest, ll parts, bool distinct, Root root) {
    const string power = root.q == 2 ? "x^(1/2)" : "x^(2/3)";
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) -> Num {
                vector<ll> xs;
                return fixed_count(n.small(), parts, distinct, root, xs, 0, 1, limits);
            },
            .method = "Goes through all x1 " + string(distinct ? "<" : "<=") + " x2 " + (distinct ? "<" : "<=") +
                      " ... and counts the last x at once, from the largest that fits. The sums of " + power +
                      " are compared in floating point, and exactly where they are close to n."};
}

// ---- sums of roots with any number of parts ----

namespace {

// Each x is k^q s, where s has no q-th powers in it, so x^(p/q) = k^p s^(p/q). Gathered by s, a solution is m_s s^(p/q)
// for each s, where m_s is a sum of p-th powers k^p: weights[m] says in how many ways. The roots of different s are
// linearly independent, so different m give different sums, and only s = 1 can give a whole number.
struct RootClasses {
    Root root;
    bool distinct;
    vector<Num> weights;            // the ways to write m as a sum of p-th powers, distinct or not
    vector<pair<ll, double>> units;  // s and s^(p/q) for each s > 1 that fits, the smallest first
};

RootClasses classes_up_to(ll n, Root root, bool distinct, Limits &limits) {
    RootClasses classes{root, distinct, vector<Num>(n + 1), {}};
    classes.weights[0] = 1;
    for (ll k = 1; power(k, root.p) <= n; k++) {  // partitions into p-th powers
        const ll part = power(k, root.p);
        if (distinct)
            for (ll m = n; m >= part; m--) classes.weights[m] = classes.weights[m] + classes.weights[m - part];
        else
            for (ll m = part; m <= n; m++) classes.weights[m] = classes.weights[m] + classes.weights[m - part];
    }
    for (ll s = 2; root.of(s) <= (double)n; s++) {
        bool free = true;  // of q-th powers
        for (ll d = 2; power(d, root.q) <= s && free; d++) free = s % power(d, root.q) != 0;
        if (free) classes.units.push_back({s, root.of(s)});
        limits.tick(4);
    }
    return classes;
}

// Is the sum of m_s s^(p/q) below the whole number k? It is never equal, because the roots are linearly independent and
// there is at least one s.
bool exactly_below(const RootClasses &classes, const vector<pair<ll, ll>> &parts, ll k, Limits &limits) {
    for (ll places = 40; places <= 2560; places *= 2) {
        const Precision precision = Precision::at_least(places, limits);
        Real sum(-k, precision);
        for (auto [s, m] : parts) sum = sum + root(Real(power(s, classes.root.p), precision), classes.root.q) * m;
        if (sum.least_size() > 0) return sum.value.sign < 0;
    }
    throw EvalError(Failure::Internal, "a sum of roots is too close to a whole number");
}

// The choices of m_s for the smallest s, which have the most multiples, in one list sorted by their sums. Each one comes
// from an earlier one with one more s, so that its m_s can be found again.
struct SmallChoices {
    struct Choice {
        double sum;
        unsigned long long ways;
        uint32_t from;
        uint32_t unit, times;  // m_s = times for the unit with this index
    };
    vector<Choice> made;              // in the order they were made; made[0] is the choice of nothing
    vector<double> sums;              // sorted
    vector<uint32_t> order;           // sums[i] is that of made[order[i]]
    vector<unsigned __int128> below;  // the ways of the first i in sorted order
    size_t units = 0;                 // the number of the smallest s in here
    double scale = 1;                 // buckets per unit of the sums
    vector<uint32_t> bucket;          // bucket[k] is the first i with sums[i] >= k / scale

    size_t count_up_to(double v) const {  // the number of sums <= v
        if (v < 0) return 0;
        const size_t k = min((size_t)(v * scale), bucket.size() - 1);
        size_t i = bucket[k];
        while (i < sums.size() && sums[i] <= v) i++;
        return i;
    }

    void parts_of(uint32_t i, const RootClasses &classes, vector<pair<ll, ll>> &parts) const {
        for (; i != 0; i = made[i].from) parts.push_back({classes.units[made[i].unit].first, made[i].times});
    }
};

constexpr size_t MOST_SMALL_CHOICES = 1000000;

SmallChoices small_choices(const RootClasses &classes, const vector<unsigned long long> &weights, ll n, Limits &limits) {
    SmallChoices small;
    small.made = {{0, 1, 0, 0, 0}};
    const double most = (double)n + TOLERANCE;
    for (; small.units < classes.units.size(); small.units++) {
        const double unit = classes.units[small.units].second;
        const size_t before = small.made.size();
        for (size_t i = 0; i < before && small.made.size() <= MOST_SMALL_CHOICES; i++)
            for (ll m = 1; small.made[i].sum + (double)m * unit <= most; m++)
                if (weights[m])
                    small.made.push_back({small.made[i].sum + (double)m * unit, small.made[i].ways * weights[m], (uint32_t)i,
                                          (uint32_t)small.units, (uint32_t)m});
        if (small.made.size() > MOST_SMALL_CHOICES) {  // this s and the larger ones are for ChoiceCounter
            small.made.resize(before);
            break;
        }
        limits.tick((ll)(small.made.size() - before) + 1);
    }
    vector<pair<double, uint32_t>> sorted;
    for (uint32_t i = 0; i < small.made.size(); i++) sorted.push_back({small.made[i].sum, i});
    sort(sorted.begin(), sorted.end());
    limits.tick(25 * (ll)sorted.size());
    small.below.resize(sorted.size() + 1);
    for (size_t i = 0; i < sorted.size(); i++) {
        small.sums.push_back(sorted[i].first);
        small.order.push_back(sorted[i].second);
        small.below[i + 1] = small.below[i] + small.made[sorted[i].second].ways;
    }
    // about one sum in each bucket, so that count_up_to only looks at a few
    small.scale = max(1.0, (double)small.sums.size() / ((double)n + 1));
    small.bucket.resize((size_t)(small.scale * ((double)n + 2)) + 1);
    size_t i = 0;
    for (size_t k = 0; k < small.bucket.size(); k++) {
        while (i < small.sums.size() && small.sums[i] < (double)k / small.scale) i++;
        small.bucket[k] = (uint32_t)i;
    }
    return small;
}

// Goes through every choice of m_s > 0 for some of the larger s, with a sum of m_s s^(p/q) at most n. Each is found once,
// because the s are taken in order. With each, the small choices that fit below y are found by bisection, for each y.
struct ChoiceCounter {
    const RootClasses &classes;
    const SmallChoices &small;
    const vector<unsigned long long> &weights;
    ll n;
    Limits &limits;
    vector<unsigned __int128> at_most;  // the ways with a sum of at most y, for each y
    vector<pair<ll, ll>> parts;         // s and m_s of the current choice of larger s

    void add(double sum, unsigned long long ways) {
        for (ll y = max(0LL, (ll)floor(sum)); y <= n; y++) {
            const double room = (double)y - sum;
            const size_t fit = small.count_up_to(room + TOLERANCE);
            unsigned __int128 found = small.below[fit];
            // those that are close: decide exactly, unless both choices are of nothing, which is exact
            for (size_t j = fit; j > 0 && small.sums[j - 1] >= room - TOLERANCE; j--) {
                const uint32_t i = small.order[j - 1];
                if (i == 0 && parts.empty()) continue;
                vector<pair<ll, ll>> all = parts;
                small.parts_of(i, classes, all);
                if (!exactly_below(classes, all, y, limits)) found -= small.made[i].ways;
            }
            at_most[y] += found * ways;
        }
        limits.tick(4 * (n + 1));
    }

    void visit(size_t first, double sum, unsigned long long ways) {
        const double most = (double)n + TOLERANCE;
        for (size_t u = first; u < classes.units.size(); u++) {
            const auto [s, unit] = classes.units[u];
            if (sum + unit > most) break;  // and so are the larger ones
            for (ll m = 1; sum + (double)m * unit <= most; m++) {
                if (!weights[m]) continue;
                parts.push_back({s, m});
                add(sum + (double)m * unit, ways * weights[m]);
                visit(u + 1, sum + (double)m * unit, ways * weights[m]);
                parts.pop_back();
            }
        }
    }
};

}  // namespace

// The number of nonempty choices of x1 <= x2 <= ... (or x1 < x2 < ...) with the sum of x^(p/q) at most n, for each n up
// to the given one: the sum over the whole part j, for s = 1, of the choices for the s > 1 with a sum up to n - j.
static vector<Num> root_sums(ll n, bool distinct, Root root, ll offset, Limits &limits) {
    const RootClasses classes = classes_up_to(n, root, distinct, limits);
    vector<unsigned long long> weights;
    for (const Num &w : classes.weights) weights.push_back((unsigned long long)w.small());
    const SmallChoices small = small_choices(classes, weights, n, limits);
    ChoiceCounter counter{classes, small, weights, n, limits, vector<unsigned __int128>(n + 1), {}};
    counter.add(0, 1);
    counter.visit(small.units, 0, 1);
    vector<Num> result;
    for (ll m = offset; m <= n; m++) {
        Num total = -1;  // without the choice of nothing
        for (ll j = 0; j <= m; j++) total = total + classes.weights[j] * to_num((i128)counter.at_most[m - j]);
        result.push_back(total);
    }
    return result;
}

static NativeSequence any_root_sum(int id, ll offset, ll largest, bool distinct, Root root) {
    const string p = std::to_string(root.p), q = std::to_string(root.q);
    return from_list(id, offset, largest,
                     [=](ll n, Limits &limits) { return root_sums(n, distinct, root, offset, limits); },
                     "Writes each x as k^" + q + " s, where s has no " + q + "-th power in it, so that x^(" + p + "/" + q +
                         ") = k^" + p + " s^(" + p + "/" + q + "). The whole parts, for s = 1, are counted with partitions. "
                         "The others are gone through one by one, and their sums are rounded up, exactly where they are "
                         "close to a whole number.");
}

// ---- other sequences ----

// A000680, (2n)! / 2^n: https://oeis.org/A000680
static Num double_factorial_pairs(const Num &n, Limits &limits) {
    return factorial(n * 2, limits) / big_pow(2, n.small(), limits);
}

// a(n) = (2n - 1) x a(n - 1) + a(n - 2), with a(0) = 1 and a(1) = 1 + x: the Bessel polynomial y_n(x) at a whole x
// (Krall and Frink, Trans. Amer. Math. Soc. 65, 1949)
static vector<Num> bessel_values(ll n, ll x, Limits &limits) {
    vector<BigInt> y{1, 1 + x};
    for (ll k = 2; k <= n; k++) {
        y.push_back(y[k - 1] * ((2 * k - 1) * x) + y[k - 2]);
        limits.tick(1 + (ll)y.back().a.size());
        limits.check_digits((double)y.back().size());
    }
    y.resize(n + 1);
    return to_nums(y);
}

// A001144, the largest a1^a2^...^ak with a1 + ... + ak = n: https://oeis.org/A001144
// With a first part b, the rest of the tower is the exponent, and for b >= 2 the largest exponent gives the largest
// power. So a(n) is the largest b^a(n - b) for b from 1 to n, with a(0) = 1.
static vector<Num> largest_towers(ll n, Limits &limits) {
    vector<Num> a{1};
    for (ll m = 1; m <= n; m++) {
        Num best = 1;
        for (ll b = 2; b <= m; b++) {
            const Num &e = a[m - b];
            if (!e.is_small()) throw EvalError(Failure::TooLarge, "the exponent has too many digits");
            limits.check_digits((double)e.small() * log10((double)b));
            const Num candidate = big_pow(b, e.small(), limits);
            if (candidate > best) best = candidate;
        }
        a.push_back(best);
    }
    return vector<Num>(a.begin() + 1, a.end());
}

// A000630: https://oeis.org/A000630
// The generating function A(x) = 1 / (1 - the sum of a(k) x^(2^k)) means a(m) is the sum of a(k) a(m - 2^k) for 2^k <= m.
static vector<Num> powers_of_two_operator(ll n, Limits &limits) {
    limits.check_digits(0.273 * (double)n - 10);  // it grows like 1.8745^n
    vector<BigInt> a{1};
    for (ll m = 1; m <= n; m++) {
        BigInt sum;
        for (ll k = 0; (1LL << k) <= m; k++) {
            sum += a[k] * a[m - (1LL << k)];
            limits.tick(2 + (ll)(a[k].a.size() * a[m - (1LL << k)].a.size()));
        }
        a.push_back(sum);
    }
    return to_nums(a);
}

// ---- the table ----

// Multiset partitions of n white objects and k black ones, as a generating function in x for the white ones: the blocks
// with no black object are a partition of white ones, so 1/eta(x). Those with j black objects are as many as j is in a
// partition of k, and their white objects are a multiset of that size, so 1/((1-x)(1-x^2)...(1-x^size)).
static string bipartite(int black) {
    vector<vector<int>> partitions;  // of black, as multiplicities of 1, 2, 3, ...
    function<void(int, int, vector<int>)> each = [&](int left, int largest, vector<int> counts) {
        if (left == 0) return partitions.push_back(counts);
        for (int part = min(left, largest); part >= 1; part--) {
            vector<int> more = counts;
            more.resize(max((int)more.size(), part));
            more[part - 1]++;
            each(left - part, part, more);
        }
    };
    each(black, black, {});
    string sum;
    for (const vector<int> &counts : partitions) {
        string term = "1";
        for (int c : counts)
            for (int i = 1; i <= c; i++) term += "/(1-x^" + std::to_string(i) + ")";
        sum += (sum.empty() ? "" : "+") + term;
    }
    return "(" + sum + ")/eta(x)";
}

vector<NativeSequence> partition_table() {
    const Root square_root{1, 2}, two_thirds{2, 3};
    // The A-number, offset, largest n and rule; see partitions.cpp. Each rule is the name of the entry, https://oeis.org/A...
    const vector<tuple<int, ll, ll, string>> rules{
        {97, 0, 100000, "kinds=2,2,1"},
        {98, 0, 100000, "kinds=2,2,2,1"},
        {710, 0, 100000, "kinds=2,2,2,2,1"},
        {711, 0, 100000, "kinds=3,3,3,3,2"},
        {712, 0, 100000, "kinds=2"},
        {714, 0, 100000, "kinds=3,3,2"},
        {715, 0, 100000, "kinds=3,3,3,2"},
        {716, 0, 100000, "kinds=3"},
        {990, 0, 100000, "kinds=1,2"},  // also plane partitions with at most two rows (MacMahon)
        {991, 0, 100000, "kinds=1,2,3"},
        {1452, 0, 100000, "kinds=1,2,3,4,5"},
        {726, 0, 100000, "parts=1,2 mod 3"},
        {700, 0, 100000, "parts=1 mod 2;each=1"},
        {586, 0, 100000, "parts=primes;each=1"},
        {607, 0, 100000, "parts=primes"},
        {1156, 0, 100000, "parts=k^2"},
        {164, 0, 100000, "parts=k^2;count<=3"},  // "allowing part zero" is at most 3 parts
        {174, 0, 100000, "parts=k^2;count<=5"},
        {177, 0, 100000, "parts=k^2;count<=6"},
        {837, 0, 100000, "gcd=1"},
        {741, 1, 100000, "order=composition;count=3;gcd=1"},
        {742, 4, 100000, "order=composition;count=4;gcd=1"},
        {743, 5, 100000, "order=composition;count=5;gcd=1"},
        {1300, 0, 0, "parts=1,5,10,25,50"},
        {1302, 0, 0, "parts=1,2,5,10,25,50"},
        {1306, 0, 0, "parts=1,5,10,20,50,100"},
        {1310, 0, 0, "parts=1,2,4,10,20,40,100"},
        {1312, 0, 0, "parts=1,2,5,10,50,100"},
        {1313, 0, 0, "parts=1,2,5,10,20,50"},
        {1314, 0, 0, "parts=2,5,5,10,20,50"},  // two kinds of 5
        {1319, 0, 0, "parts=2,5,10,20,50"},
        {1343, 0, 0, "parts=5,10,20,50,100"},
        {1364, 0, 0, "parts=1,2,4,12,24,48,96,120"},
    };
    // The A-number, offset, largest n and generating function, then 1 if it is exponential, and step and shift as in
    // power_series.cpp. Each is the one in the entry, except for the bipartite partitions.
    const vector<GeneratingFunction> series{
        {132, 0, 100000, "theta(x,x)^5"},
        {144, 0, 100000, "theta(x,x)^10"},
        {145, 0, 100000, "theta(x,x)^12"},
        {152, 0, 100000, "theta(x,x)^16"},
        {156, 0, 100000, "theta(x,x)^24"},
        // half of those that aren't self-conjugate, which are as many as those into distinct odd parts
        {701, 0, 100000, "(1/eta(x)-eta(x^2)^2/(eta(x)*eta(x^4)))/2"},
        {1522, 0, 100000, "1+sum(k=1,-(-1)^k*x^(k*(k+1)/2))/eta(x)"},
        {1523, 0, 100000, "1+sum(k=1,-(-1)^k*x^(k*(k+1)/2))/eta(x)^2"},
        {296, 0, 3000, "exp(exp(x)-1-x)", 1},
        {629, 0, 3000, "exp(x)/(2-exp(x))", 1},
        {1005, 0, 5000, "reverse(x/(1+x^2+x^3))", 0, 1, 1},
        {291, 0, 50000, bipartite(2)},
        {412, 0, 50000, bipartite(3)},
        {465, 0, 50000, bipartite(4)},
        {491, 0, 50000, bipartite(5)},
    };
    vector<NativeSequence> all;
    for (const auto &[id, offset, largest, rule] : rules) all.push_back(partition_sequence(id, offset, largest, rule));
    for (const GeneratingFunction &row : series) all.push_back(from_generating_function(row));
    const vector<NativeSequence> others{
        root_sum(148, 2, 100000, 2, false, two_thirds),
        root_sum(327, 3, 100000, 2, true, two_thirds),
        root_sum(158, 3, 1000, 3, false, two_thirds),
        root_sum(160, 4, 200, 4, false, two_thirds),
        root_sum(345, 3, 300, 3, false, square_root),
        root_sum(397, 5, 300, 3, true, square_root),
        root_sum(347, 4, 100, 4, false, square_root),
        {339, 2, 1000000, root_pairs,
         "Counts the x2 for each x1 with a formula, and adds those up with Euclid's algorithm in steps of 2n. All of it is "
         "exact."},
        {263, 3, 1000000, distinct_root_pairs,
         "The pairs x1 <= x2, from a formula and Euclid's algorithm, minus the floor(n^2/4) pairs with x1 = x2."},
        any_root_sum(135, 1, 60, true, two_thirds),
        any_root_sum(234, 1, 60, false, two_thirds),
        any_root_sum(298, 1, 40, true, square_root),
        {680, 0, nullopt, double_factorial_pairs, "(2n)! / 2^n, with the factorial multiplied in halves."},
        from_list(1515, 0, 20000, [](ll n, Limits &limits) { return bessel_values(n, 1, limits); },
                  "The recurrence of the Bessel polynomials: a(n) = (2n - 1) a(n - 1) + a(n - 2)."),
        from_list(1517, 0, 20000, [](ll n, Limits &limits) { return bessel_values(n, 2, limits); },
                  "The recurrence of the Bessel polynomials at 2: a(n) = (4n - 2) a(n - 1) + a(n - 2)."),
        from_list(1144, 1, 9, largest_towers,
                  "The largest b^a(n - b) for b from 2 to n, compared by their logarithms and exactly where they are small."),
        from_list(630, 0, 20000, powers_of_two_operator,
                  "a(m) is the sum of a(k) a(m - 2^k) for 2^k <= m, from the generating function 1 / (1 - the sum of a(k) "
                  "x^(2^k))."),
    };
    all.insert(all.end(), others.begin(), others.end());
    return all;
}
