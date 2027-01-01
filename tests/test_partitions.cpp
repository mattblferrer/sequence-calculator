// The sequences of PT-1 against direct calculations from their definitions: partitions and compositions counted one by
// one or with a plain table, exactly up to a few hundred and modulo a prime further than their b-files go. The engine
// works with power series modulo many primes, or with linear recurrences. The comparison with the published terms is in
// tools/check_native.cpp.
//
// usage: test_partitions [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <cmath>
#include <functional>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

constexpr ll P = 1000000007;

// a number modulo P, with only what a table of ways needs
struct Mod {
    ll v = 0;
    Mod(ll x = 0): v((x % P + P) % P) {}
    Mod &operator+=(const Mod &o) { v = (v + o.v) % P; return *this; }
    Mod operator+(const Mod &o) const { return Mod(*this) += o; }
    Mod operator-(const Mod &o) const { return Mod(v - o.v); }
    Mod operator*(const Mod &o) const { return Mod((ll)((i128)v * o.v % P)); }
    bool operator==(const Mod &o) const { return v == o.v; }
};

Mod mod_of(const Num &x) { return Mod((x % Num(P)).small()); }

// The first terms of a sequence, from its list, modulo P against the expected ones: a(offset), a(offset + 1), ...
void check_modulo(int id, const vector<Mod> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    ll wrong = 0;
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++) wrong += !(mod_of(listed[i]) == expected[i]);
    if (wrong) cerr << a_number(id) << ": " << wrong << " wrong modulo " << P << "\n";
    CHECK_EQUAL(wrong, 0);
}

template <class T> vector<Num> to_nums(const vector<T> &values, size_t from = 0) {
    vector<Num> result;
    for (size_t i = from; i < values.size(); i++) result.push_back(Num(values[i]));
    return result;
}

vector<Num> to_nums(const vector<i128> &values, size_t from = 0) {
    vector<Num> result;
    for (size_t i = from; i < values.size(); i++) result.push_back(to_num(values[i]));
    return result;
}

// ---- partitions with a table of ways, one part after the other ----

// The partitions of 0 to last, with kinds[k] kinds of the part k, each kind used at most once (distinct) or any number
// of times: for each kind, a(m) += a(m - k) going up (any number) or down (at most once). The kinds are in one list,
// because GCC 15.2 with -O3 got a loop over the kinds inside the loop over k wrong, with three kinds or more.
template <class T> vector<T> knapsack(const vector<int> &kinds, bool distinct, ll last) {
    vector<ll> parts;  // each kind of each part
    for (ll k = 1; k <= last; k++) parts.insert(parts.end(), kinds[k], k);
    vector<T> ways(last + 1);
    ways[0] = T(1);
    for (ll k : parts) {
        if (distinct)
            for (ll m = last; m >= k; m--) ways[m] += ways[m - k];
        else
            for (ll m = k; m <= last; m++) ways[m] += ways[m - k];
    }
    return ways;
}

// the kinds of 1, 2, 3, ..., the last for all larger parts
vector<int> kinds_from(const vector<int> &first, ll last) {
    vector<int> kinds(last + 1);
    for (ll k = 1; k <= last; k++) kinds[k] = first[min((size_t)k, first.size()) - 1];
    return kinds;
}

vector<int> kinds_where(ll last, const function<bool(ll k)> &is_part) {
    vector<int> kinds(last + 1);
    for (ll k = 1; k <= last; k++) kinds[k] = is_part(k);
    return kinds;
}

bool is_prime(ll n) {
    if (n < 2) return false;
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return true;
}

bool is_square(ll n) {
    const ll r = (ll)llround(sqrt((double)n));
    return r * r == n;
}

// exactly to 600 with BigInt, and modulo P to 12,000, beyond the 10,001 terms of the b-files
void check_kinds(int id, const function<vector<int>(ll last)> &kinds, bool distinct = false) {
    check_list(id, to_nums(knapsack<BigInt>(kinds(600), distinct, 600)));
    check_modulo(id, knapsack<Mod>(kinds(12000), distinct, 12000));
}

void check_kinds_of_small_parts(const vector<pair<int, vector<int>>> &rows) {
    for (const auto &[id, first] : rows) check_kinds(id, [&](ll last) { return kinds_from(first, last); });
}

void test_two_kinds() {
    check_kinds_of_small_parts({{97, {2, 2, 1}}, {98, {2, 2, 2, 1}}, {710, {2, 2, 2, 2, 1}}, {712, {2}}, {990, {1, 2}}});
}

void test_three_kinds() {
    check_kinds_of_small_parts({{711, {3, 3, 3, 3, 2}}, {714, {3, 3, 2}}, {715, {3, 3, 3, 2}}, {716, {3}},
                                {991, {1, 2, 3}}, {1452, {1, 2, 3, 4, 5}}});
}

void test_sets_of_parts() {
    check_kinds(726, [](ll last) { return kinds_where(last, [](ll k) { return k % 3 != 0; }); });
    check_kinds(700, [](ll last) { return kinds_where(last, [](ll k) { return k % 2 == 1; }); }, true);
    check_kinds(586, [](ll last) { return kinds_where(last, is_prime); }, true);
    check_kinds(607, [](ll last) { return kinds_where(last, is_prime); });
    check_kinds(1156, [](ll last) { return kinds_where(last, is_square); });
}

// A000164, A000174, A000177: at most 3, 5 or 6 positive squares, which is exactly that many with 0 allowed. A table of
// ways[j][m] for j squares, to 20,000.
void test_few_squares() {
    const ll last = 20000;
    for (auto [id, most] : vector<pair<int, int>>{{164, 3}, {174, 5}, {177, 6}}) {
        vector<vector<ll>> ways(most + 1, vector<ll>(last + 1));
        ways[0][0] = 1;
        for (ll s = 1; s * s <= last; s++)
            for (int j = 1; j <= most; j++)
                for (ll m = s * s; m <= last; m++) ways[j][m] += ways[j - 1][m - s * s];
        vector<ll> at_most(last + 1);
        for (int j = 0; j <= most; j++)
            for (ll m = 0; m <= last; m++) at_most[m] += ways[j][m];
        check_list(id, to_nums(at_most));
    }
}

// all partitions of n, one by one, largest part first; visit gets the parts
void each_partition(ll n, ll largest, vector<ll> &parts, const function<void(const vector<ll> &)> &visit) {
    if (n == 0) return visit(parts);
    for (ll k = min(n, largest); k >= 1; k--) {
        parts.push_back(k);
        each_partition(n - k, k, parts, visit);
        parts.pop_back();
    }
}

// A000837, partitions into parts without a common factor: one by one to 50, and modulo P to 12,000 from the sum of a(d)
// over the divisors d of n, which is p(n), because those with the common factor n / d are those of d times n / d.
void test_relatively_prime_parts() {
    vector<Num> expected;
    for (ll n = 0; n <= 50; n++) {
        ll count = 0;
        vector<ll> parts;
        each_partition(n, n, parts, [&](const vector<ll> &ps) {
            ll g = 0;
            for (ll k : ps) g = std::gcd(g, k);
            count += g == 1;
        });
        if (n == 0) count = 1;  // the empty partition, as in the entry
        expected.push_back(count);
    }
    check_list(837, expected);
    const ll last = 12000;
    const vector<Num> a = find_native(837)->list(last, no_limits);
    const vector<Mod> p = knapsack<Mod>(kinds_from({1}, last), false, last);
    ll wrong = 0;
    for (ll n = 1; n <= last; n++) {
        Mod sum;
        for (ll d = 1; d * d <= n; d++)
            if (n % d == 0) {
                sum += mod_of(a[d]);
                if (d * d != n) sum += mod_of(a[n / d]);
            }
        wrong += !(sum == p[n]);
    }
    CHECK_EQUAL(wrong, 0);
}

// A000741, A000742, A000743: compositions into 3, 4 or 5 parts without a common factor. One by one to 40, and exactly to
// 100,000 from the sum of a(d) over the divisors d of n, which is C(n - 1, K - 1), all compositions into K parts.
void test_relatively_prime_compositions() {
    for (auto [id, count] : vector<pair<int, int>>{{741, 3}, {742, 4}, {743, 5}}) {
        const NativeSequence &sequence = *find_native(id);
        vector<Num> expected;
        for (ll n = sequence.offset; n <= 40; n++) {
            ll found = 0;
            function<void(ll, int, ll)> each = [&](ll left, int parts, ll g) {
                if (parts == 0) return void(found += left == 0 && g == 1);
                for (ll k = 1; k <= left; k++) each(left - k, parts - 1, std::gcd(g, k));
            };
            each(n, count, 0);
            expected.push_back(found);
        }
        check_list(id, expected);
        const ll last = 100000;
        const vector<Num> a = sequence.list(last, no_limits);
        auto at = [&](ll n) { return n < sequence.offset ? Num(0) : a[n - sequence.offset]; };
        ll wrong = 0;
        for (ll n = 1; n <= last; n++) {
            Num sum = 0;
            for (ll d = 1; d * d <= n; d++)
                if (n % d == 0) sum = sum + at(d) + (d * d != n ? at(n / d) : Num(0));
            i128 all = 1;  // C(n - 1, count - 1)
            for (int i = 1; i < count; i++) all = all * (n - i) / i;
            wrong += sum != to_num(all);
        }
        CHECK_EQUAL(wrong, 0);
    }
}

// The coins: a table of ways with i128, to 50,000 for all terms and to 1,000,000 for the last one
void test_coins() {
    const vector<pair<int, vector<ll>>> rows{
        {1300, {1, 5, 10, 25, 50}},         {1302, {1, 2, 5, 10, 25, 50}},    {1306, {1, 5, 10, 20, 50, 100}},
        {1310, {1, 2, 4, 10, 20, 40, 100}}, {1312, {1, 2, 5, 10, 50, 100}},   {1313, {1, 2, 5, 10, 20, 50}},
        {1314, {2, 5, 5, 10, 20, 50}},      {1319, {2, 5, 10, 20, 50}},       {1343, {5, 10, 20, 50, 100}},
        {1364, {1, 2, 4, 12, 24, 48, 96, 120}},
    };
    for (const auto &[id, coins] : rows) {
        const ll last = id == 1300 || id == 1364 ? 1000000 : 50000;
        vector<i128> ways(last + 1);
        ways[0] = 1;
        for (ll c : coins)
            for (ll m = c; m <= last; m++) ways[m] += ways[m - c];
        CHECK_EQUAL(term(id, last).to_string(), to_num(ways[last]).to_string());
        ways.resize(50001);
        check_list(id, to_nums(ways));
    }
}

// ---- sums of squares ----

// r_k(n) for k from 1 to the most, by multiplying with theta(x) = 1 + 2x + 2x^4 + ... one after the other
template <class T> vector<vector<T>> squares_powers(int most, ll last) {
    vector<vector<T>> r(most + 1, vector<T>(last + 1));
    r[0][0] = T(1);
    for (int k = 1; k <= most; k++)
        for (ll m = 0; m <= last; m++) {
            if (r[k - 1][m] == T(0)) continue;
            r[k][m] += r[k - 1][m];
            for (ll s = 1; m + s * s <= last; s++) r[k][m + s * s] += r[k - 1][m] * T(2);
        }
    return r;
}

void test_theta_powers() {
    const vector<pair<int, int>> rows{{132, 5}, {144, 10}, {145, 12}, {152, 16}, {156, 24}};
    const vector<vector<BigInt>> exact = squares_powers<BigInt>(24, 300);
    const vector<vector<Mod>> modular = squares_powers<Mod>(24, 12000);
    for (auto [id, k] : rows) {
        check_list(id, to_nums(exact[k]));
        check_modulo(id, modular[k]);
    }
}

// A000118, A000141, A000143 from Jacobi's formulas, against the table to 30,000, and as convolutions at 100,000
void test_four_six_eight_squares() {
    const vector<vector<ll>> r = squares_powers<ll>(8, 30000);
    for (auto [id, k] : vector<pair<int, int>>{{118, 4}, {141, 6}, {143, 8}}) check_terms(id, to_nums(r[k]));
    for (ll n : {99999LL, 100000LL}) {
        Num eight = 0, six = 0;
        for (ll m = 0; m <= n; m++) eight = eight + term(118, m) * term(118, n - m);
        for (ll a = -isqrt(n); a <= isqrt(n); a++)
            for (ll b = -isqrt(n - a * a); b <= isqrt(n - a * a); b++) six = six + term(118, n - a * a - b * b);
        CHECK_EQUAL(term(143, n).to_string(), eight.to_string());
        CHECK_EQUAL(term(141, n).to_string(), six.to_string());
    }
}

// A000925, ordered (a, b) with a, b >= 0 and a^2 + b^2 = n: one by one, also for some large n
void test_two_squares() {
    auto count = [](ll n) {
        ll found = 0;
        for (ll a = 0; a * a <= n; a++) found += isqrt(n - a * a) * isqrt(n - a * a) == n - a * a;
        return found;
    };
    check_function(925, 20000, count);
    for (ll n : {1000000000000LL, 95367431640625LL /* 5^20 */, 446265625LL * 13 * 13 /* 5^6 13^4 */, 999999999989LL})
        CHECK_EQUAL(term(925, n).to_string(), std::to_string(count(n)));
}

// ---- bipartite partitions ----

// A000291, A000412, A000465, A000491: the partitions of the pair (n, k) into pairs (i, j) other than (0, 0), with a
// table of ways[j][m] for each part (i, j), to n = 1,500 modulo P and to 150 exactly
template <class T> vector<vector<T>> bipartite_ways(int black, ll last) {
    vector<vector<T>> ways(black + 1, vector<T>(last + 1));
    ways[0][0] = T(1);
    for (int j = 0; j <= black; j++)
        for (ll i = j ? 0 : 1; i <= last; i++)
            for (int b = j; b <= black; b++)
                for (ll m = i; m <= last; m++) ways[b][m] += ways[b - j][m - i];
    return ways;
}

void test_bipartite() {
    const vector<vector<BigInt>> exact = bipartite_ways<BigInt>(5, 150);
    const vector<vector<Mod>> modular = bipartite_ways<Mod>(5, 1500);
    for (auto [id, black] : vector<pair<int, int>>{{291, 2}, {412, 3}, {465, 4}, {491, 5}}) {
        check_list(id, to_nums(exact[black]));
        check_modulo(id, modular[black]);
    }
}

// ---- conjugates and stacks ----

vector<ll> conjugate(const vector<ll> &parts) {
    vector<ll> result;
    for (ll i = 1; !parts.empty() && i <= parts[0]; i++) {
        ll count = 0;
        for (ll k : parts) count += k >= i;
        result.push_back(count);
    }
    return result;
}

// A000701: half of those that aren't their own conjugate, one by one to 45. Modulo P to 12,000, as (p(n) - those into
// distinct odd parts) / 2, since those are as many as the self-conjugate ones (A000700, checked above).
void test_not_self_conjugate() {
    vector<Num> expected;
    for (ll n = 0; n <= 45; n++) {
        ll count = 0;
        vector<ll> parts;
        each_partition(n, n, parts, [&](const vector<ll> &ps) { count += conjugate(ps) != ps; });
        expected.push_back(count / 2);
    }
    check_list(701, expected);
    const ll last = 12000;
    const vector<Mod> p = knapsack<Mod>(kinds_from({1}, last), false, last);
    const vector<Mod> odd = knapsack<Mod>(kinds_where(last, [](ll k) { return k % 2 == 1; }), true, last);
    vector<Mod> half;
    for (ll n = 0; n <= last; n++) half.push_back((p[n] - odd[n]) * Mod((P + 1) / 2));
    check_modulo(701, half);
}

// A001523, weakly unimodal compositions: all compositions of n, one by one to 22
void test_stacks() {
    vector<Num> expected{1};
    for (ll n = 1; n <= 22; n++) {
        ll count = 0;
        for (ll mask = 0; mask < (1LL << (n - 1)); mask++) {  // a cut after position i + 1 where bit i is set
            vector<ll> parts{1};
            for (ll i = 0; i < n - 1; i++)
                if (mask >> i & 1) parts.push_back(1);
                else parts.back()++;
            size_t top = 0;
            while (top + 1 < parts.size() && parts[top + 1] >= parts[top]) top++;
            while (top + 1 < parts.size() && parts[top + 1] <= parts[top]) top++;
            count += top + 1 == parts.size();
        }
        expected.push_back(count);
    }
    check_list(1523, expected);
}

// A001522: a(n) = sum of (-1)^(k+1) p(n - k(k+1)/2) for k >= 1 (Auluck 1951), with p from a table, exactly to 600
// and modulo P to 12,000
void test_receding_stacks() {
    auto from = [](const auto &p, ll last) {
        using T = std::decay_t<decltype(p[0])>;
        vector<T> a(last + 1);
        a[0] = T(1);
        for (ll n = 1; n <= last; n++)
            for (ll k = 1; k * (k + 1) / 2 <= n; k++)
                a[n] = k % 2 ? a[n] + p[n - k * (k + 1) / 2] : a[n] - p[n - k * (k + 1) / 2];
        return a;
    };
    check_list(1522, to_nums(from(knapsack<BigInt>(kinds_from({1}, 600), false, 600), 600)));
    check_modulo(1522, from(knapsack<Mod>(kinds_from({1}, 12000), false, 12000), 12000));
}

// ---- set partitions and others with exponential generating functions ----

// A000296: the block of n + 1 has s >= 1 others, so a(n + 1) = sum over s of C(n, s) a(n - s).
// A000629: a(n) = sum of C(n, k) F(k), with the ordered set partitions F(k) = sum over j >= 1 of C(k, j) F(k - j).
void test_set_partitions() {
    const int last = 400;
    vector<vector<BigInt>> c;
    for (int n = 0; n <= last; n++) c.push_back(pascal_row(n));
    vector<BigInt> a{1}, f{1}, b;
    for (int n = 0; n < last; n++) {
        BigInt next = 0, ordered = 0;
        for (int s = 1; s <= n; s++) next += c[n][s] * a[n - s];
        for (int j = 1; j <= n + 1; j++) ordered += c[n + 1][j] * f[n + 1 - j];
        a.push_back(next);
        f.push_back(ordered);
    }
    for (int n = 0; n <= last; n++) {
        BigInt sum = 0;
        for (int k = 0; k <= n; k++) sum += c[n][k] * f[k];
        b.push_back(sum);
    }
    check_list(296, to_nums(a));
    check_list(629, to_nums(b));
}

// A001005: by Lagrange inversion, the coefficient of x^m in the reversion of x / (1 + x^2 + x^3) is the coefficient of
// t^(m - 1) in (1 + t^2 + t^3)^m, over m. Also one by one to 12: the partitions of a circle of n points into blocks of
// 2 and 3 that don't cross, where the block of point 0 cuts the others into arcs that are partitioned alone.
void test_circle_blocks() {
    const int last = 300;
    vector<Num> expected;
    for (int n = 0; n <= last; n++) {
        const int m = n + 1;
        vector<BigInt> power{1};
        for (int i = 0; i < m; i++) {
            vector<BigInt> next(power.size() + 3);
            for (size_t j = 0; j < power.size(); j++) {
                next[j] += power[j];
                next[j + 2] += power[j];
                next[j + 3] += power[j];
            }
            power = next;
        }
        expected.push_back(Num(power[m - 1] / m));
    }
    check_list(1005, expected);
    // one by one: choose the blocks of the points, and keep those where no two cross
    for (int n = 0; n <= 12; n++) {
        ll count = 0;
        vector<int> block(n, -1);
        vector<vector<int>> blocks;
        auto crossing = [&]() {
            for (size_t i = 0; i < blocks.size(); i++)
                for (size_t j = 0; j < blocks.size(); j++)
                    if (i != j)  // a < b < c < d with a, c in one block and b, d in the other
                        for (int a : blocks[i])
                            for (int c : blocks[i])
                                for (int b : blocks[j])
                                    for (int d : blocks[j])
                                        if (a < b && b < c && c < d) return true;
            return false;
        };
        function<void(int)> place = [&](int point) {
            while (point < n && block[point] >= 0) point++;
            if (point == n) return void(count += !crossing());
            for (int size : {2, 3}) {  // the block of the first free point, with the others in order
                function<void(int, int)> grow = [&](int from, int left) {
                    if (left == 0) {
                        place(point + 1);
                        return;
                    }
                    for (int q = from; q < n; q++)
                        if (block[q] < 0) {
                            block[q] = (int)blocks.size() - 1;
                            blocks.back().push_back(q);
                            grow(q + 1, left - 1);
                            blocks.back().pop_back();
                            block[q] = -1;
                        }
                };
                blocks.push_back({point});
                block[point] = (int)blocks.size() - 1;
                grow(point + 1, size - 1);
                block[point] = -1;
                blocks.pop_back();
            }
        };
        place(0);
        CHECK_EQUAL(term(1005, n).to_string(), std::to_string(count));
    }
}

// ---- sums of roots ----

// x^(p/q) for 1/2 and 2/3
long double root_of(ll x, int q) { return q == 2 ? sqrtl((long double)x) : cbrtl((long double)x * (long double)x); }

bool is_power(ll x, int q) {
    const ll k = q == 2 ? isqrt(x) : (ll)llroundl(cbrtl((long double)x));
    return k * k * (q == 3 ? k : 1) == x;
}

// Is the sum of x^(p/q) at most n? Exactly if all are q-th powers, otherwise in long double, which is enough here.
bool fits(const vector<ll> &xs, int q, ll n) {
    ll whole = 0;
    long double sum = 0;
    bool all = true;
    for (ll x : xs) {
        all = all && is_power(x, q);
        sum += root_of(x, q);
        if (all) whole += q == 2 ? isqrt(x) : (ll)llroundl(cbrtl((long double)x * (long double)x));
    }
    return all ? whole <= n : sum < (long double)n;
}

// the choices of x1 <= x2 <= ... (or <) with the sum at most n, with exactly "parts" of them or (parts = 0) any number
ll root_choices(ll n, int q, int parts, bool distinct, vector<ll> &xs, ll from) {
    ll count = parts == 0 && !xs.empty();
    if (parts && (int)xs.size() == parts) return 1;
    for (ll x = from;; x++) {
        xs.push_back(x);
        // with all the parts still to come at least x
        vector<ll> lowest = xs;
        while (parts && (int)lowest.size() < parts) lowest.push_back(x);
        const bool any = fits(lowest, q, n);
        if (any) count += root_choices(n, q, parts, distinct, xs, distinct ? x + 1 : x);
        xs.pop_back();
        if (!any) return count;
    }
}

void check_roots(int id, int q, int parts, bool distinct, ll last) {
    const ll offset = find_native(id)->offset;
    vector<Num> expected;
    for (ll n = offset; n <= last; n++) {
        vector<ll> xs;
        expected.push_back(root_choices(n, q, parts, distinct, xs, 1));
    }
    check_terms(id, expected);
}

void test_two_roots() {
    check_roots(148, 3, 2, false, 60);
    check_roots(327, 3, 2, true, 60);
    check_roots(339, 2, 2, false, 40);
    check_roots(263, 2, 2, true, 40);
}

void test_more_roots() {
    check_roots(158, 3, 3, false, 22);
    check_roots(160, 3, 4, false, 13);
    check_roots(345, 2, 3, false, 14);
    check_roots(397, 2, 3, true, 14);
    check_roots(347, 2, 4, false, 8);
}

void test_any_number_of_roots() {
    check_roots(135, 3, 0, true, 16);
    check_roots(234, 3, 0, false, 13);
    check_roots(298, 2, 0, true, 9);
}

// A000339 at large n: for each x1 up to n^2 / 4, the x2 >= x1 with sqrt(x2) <= n - sqrt(x1) are those up to
// n^2 + x1 - ceil(2n sqrt(x1)), with the ceiling from an integer square root
void test_root_pairs_far() {
    for (ll n : {3000LL, 8000LL, 8001LL}) {
        i128 total = 0;
        for (ll x1 = 1; x1 <= n * n / 4; x1++) {
            const ll s = 4 * n * n * x1;
            ll r = isqrt(s);
            if (r * r < s) r++;
            const ll top = n * n + x1 - r;
            if (top >= x1) total += top - x1 + 1;
        }
        CHECK_EQUAL(term(339, n).to_string(), to_num(total).to_string());
        CHECK_EQUAL(term(263, n).to_string(), to_num(total - n * n / 4).to_string());
    }
}

// ---- the others ----

// A001515, A001517: the Bessel polynomial y_n(x) is the sum of (n + k)! / ((n - k)! k!) (x / 2)^k (Krall and Frink)
void test_bessel() {
    for (auto [id, x] : vector<pair<int, ll>>{{1515, 1}, {1517, 2}}) {
        vector<Num> expected;
        for (ll n = 0; n <= 300; n++) {
            BigInt sum = 0, term = 1;  // (n + k)! / ((n - k)! k! 2^k), times x^k
            for (ll k = 0; k <= n; k++) {
                if (k > 0) term = term * (n + k) * (n - k + 1) / (2 * k);
                BigInt with_x = term;
                for (ll i = 0; i < k; i++) with_x *= x;
                sum += with_x;
            }
            expected.push_back(Num(sum));
        }
        check_list(id, expected);
    }
}

// A001144: the towers a1^(a2^(...^ak)) over all compositions of n, to 9
void test_towers() {
    for (ll n = 1; n <= 9; n++) {
        BigInt best = 0;
        for (ll mask = 0; mask < (1LL << (n - 1)); mask++) {
            vector<ll> parts{1};
            for (ll i = 0; i < n - 1; i++)
                if (mask >> i & 1) parts.push_back(1);
                else parts.back()++;
            BigInt value = parts.back();  // from the top of the tower down
            for (size_t i = parts.size() - 1; i-- > 0;) {
                if (parts[i] == 1) {
                    value = 1;
                    continue;
                }
                CHECK(value <= BigInt(100000));  // the exponent: at most 2^16 here
                value = big_pow(parts[i], stoll(value.to_string()), no_limits);
            }
            if (value > best) best = value;
        }
        CHECK_EQUAL(term(1144, n).to_string(), best.to_string());
    }
}

// A000630: the sum, over all ways to write n as 2^k1 + 2^k2 + ... in order, of a(k1) a(k2) ..., one by one to 20
void test_powers_of_two_operator() {
    const vector<Num> a = find_native(630)->list(20, no_limits);
    CHECK_EQUAL(a[0].to_string(), "1");
    for (ll n = 1; n <= 20; n++) {
        function<Num(ll)> ways = [&](ll left) -> Num {
            if (left == 0) return 1;
            Num total = 0;
            for (ll k = 0; (1LL << k) <= left; k++) total = total + a[k] * ways(left - (1LL << k));
            return total;
        };
        CHECK_EQUAL(a[n].to_string(), ways(n).to_string());
    }
}

// A000680 = the product of k (2k - 1) for k from 1 to n, and the partition numbers in A000065, A000070, A001255, A001560
void test_from_partition_numbers() {
    vector<Num> products{1};
    BigInt product = 1;
    for (ll k = 1; k <= 300; k++) products.push_back(Num(product *= k * (2 * k - 1)));
    check_terms(680, products);
    const vector<BigInt> p = knapsack<BigInt>(kinds_from({1}, 1500), false, 1500);
    vector<Num> less, sums, squares, even;
    BigInt sum = 0;
    for (ll n = 0; n <= 1500; n++) {
        less.push_back(Num(p[n] - BigInt(1)));
        sums.push_back(Num(sum += p[n]));
        squares.push_back(Num(p[n] * p[n]));
        if (n > 0 && p[n] % BigInt(2) == BigInt(0)) even.push_back(n);
    }
    check_list(65, less);
    check_list(70, sums);
    check_list(1255, squares);
    check_list(1560, even);
}

// A000751 and A000733, Boustrophedon transforms: b(n) = sum of C(n, k) a(k) E(n - k), with the up/down numbers E from
// 2 E(n + 1) = sum of C(n, k) E(k) E(n - k) for n >= 1 (Millar, Sloane and Young, J. Combin. Theory A 76, 1996)
void test_boustrophedon() {
    const int last = 300;
    vector<vector<BigInt>> c;
    for (int n = 0; n <= last; n++) c.push_back(pascal_row(n));
    vector<BigInt> e{1, 1};
    for (int n = 1; n < last; n++) {
        BigInt sum = 0;
        for (int k = 0; k <= n; k++) sum += c[n][k] * e[k] * e[n - k];
        e.push_back(sum / 2);
    }
    const vector<BigInt> p = knapsack<BigInt>(kinds_from({1}, last), false, last);
    vector<BigInt> one_then_p{1};
    one_then_p.insert(one_then_p.end(), p.begin(), p.end() - 1);
    for (auto [id, a] : vector<pair<int, const vector<BigInt> *>>{{751, &p}, {733, &one_then_p}}) {
        vector<Num> expected;
        for (int n = 0; n <= last; n++) {
            BigInt sum = 0;
            for (int k = 0; k <= n; k++) sum += c[n][k] * (*a)[k] * e[n - k];
            expected.push_back(Num(sum));
        }
        check_list(id, expected);
    }
}

// ---- the engine, with rules that aren't rows of PT-1 ----

vector<Num> first_terms(const NativeSequence &sequence, ll last) {
    if (sequence.list) return sequence.list(last, no_limits);
    vector<Num> terms;
    for (ll n = sequence.offset; n <= last; n++) terms.push_back(sequence.compute(n, no_limits));
    return terms;
}

// The partitions or compositions of n, one by one: parts[i] with its kind, each kind at most "each" times (0 for any),
// with the number of parts in "counts" (empty for any)
ll count_directly(ll n, const vector<ll> &parts, ll each, const vector<ll> &counts, bool composition) {
    ll found = 0;
    vector<ll> used(parts.size());
    function<void(ll, size_t, ll)> choose = [&](ll left, size_t from, ll number) {
        if (left == 0 && (counts.empty() || find(counts.begin(), counts.end(), number) != counts.end())) {
            if (!composition) found++;
            else {  // as many orders as the multinomial coefficient
                ll orders = 1, placed = 0;
                for (size_t i = 0; i < parts.size(); i++)
                    for (ll j = 1; j <= used[i]; j++) orders = orders * ++placed / j;
                found += orders;
            }
        }
        for (size_t i = from; i < parts.size(); i++)
            if (parts[i] <= left && (!each || used[i] < each)) {
                used[i]++;
                choose(left - parts[i], i, number + 1);
                used[i]--;
            }
    };
    choose(n, 0, 0);
    return found;
}

void check_rule(const string &rule, const vector<ll> &parts, ll each, const vector<ll> &counts, bool composition) {
    const NativeSequence sequence = partition_sequence(0, 0, 1000, rule);
    const vector<Num> terms = first_terms(sequence, 30);
    for (ll n = 0; n <= 30; n++)
        CHECK_EQUAL(rule + ": " + terms[n].to_string(),
                    rule + ": " + std::to_string(count_directly(n, parts, each, counts, composition)));
}

vector<ll> parts_up_to(ll last, const function<int(ll k)> &kinds) {
    vector<ll> parts;
    for (ll k = 1; k <= last; k++)
        for (int i = 0; i < kinds(k); i++) parts.push_back(k);
    return parts;
}

void test_rules() {
    const vector<ll> all = parts_up_to(30, [](ll) { return 1; });
    check_rule("parts=all", all, 0, {}, false);
    check_rule("each=1", all, 1, {}, false);
    check_rule("each=2;kinds=1,2", parts_up_to(30, [](ll k) { return k == 1 ? 1 : 2; }), 2, {}, false);
    check_rule("count=3;each=1", all, 1, {3}, false);
    check_rule("count<=4;parts=1,2 mod 5", parts_up_to(30, [](ll k) { return k % 5 == 1 || k % 5 == 2; }), 0,
               {0, 1, 2, 3, 4}, false);
    check_rule("parts=2^k;each=3", parts_up_to(30, [](ll k) { return (k & (k - 1)) == 0; }), 3, {}, false);
    check_rule("parts=k^3", parts_up_to(30, [](ll k) { return k == 1 || k == 8 || k == 27; }), 0, {}, false);
    check_rule("parts=1,3,3,7", {1, 3, 3, 7}, 0, {}, false);
    check_rule("parts=1,3,3,7;each=2", {1, 3, 3, 7}, 2, {}, false);
    check_rule("parts=1,3,3,7;count=4", {1, 3, 3, 7}, 0, {4}, false);
    check_rule("order=composition", all, 0, {}, true);
    check_rule("order=composition;parts=1,2", {1, 2}, 0, {}, true);
    check_rule("order=composition;count<=3;kinds=2,1", parts_up_to(30, [](ll k) { return k == 1 ? 2 : 1; }), 0,
               {0, 1, 2, 3}, true);
    check_rule("order=composition;parts=primes;count=2", parts_up_to(30, [](ll k) { return is_prime(k); }), 0, {2},
               true);
    // a list of parts is a linear recurrence, also for n far away: compositions of 1 and 2 are Fibonacci numbers
    const NativeSequence fibonacci = partition_sequence(0, 0, 0, "order=composition;parts=1,2");
    CHECK(!fibonacci.largest);
    CHECK_EQUAL(fibonacci.compute(Num(299), no_limits).to_string(), term(45, 300).to_string());
}

// Each partition of n, one by one, as (part, how many times), with the largest part first
void visit_partitions(ll n, ll largest, vector<pair<ll, ll>> &chosen, const function<void()> &visit) {
    if (n == 0) return visit();
    for (ll k = min(n, largest); k >= 1; k--)
        for (ll m = 1; m * k <= n; m++) {
            chosen.emplace_back(k, m);
            visit_partitions(n - m * k, k - 1, chosen, visit);
            chosen.pop_back();
        }
}

using Chosen = vector<pair<ll, ll>>;

ll number_of_parts(const Chosen &chosen) {
    ll count = 0;
    for (const auto &[k, m] : chosen) count += m;
    return count;
}

ll common_factor(const Chosen &chosen) {
    ll g = 0;
    for (const auto &[k, m] : chosen) g = gcd(g, k);
    return g;
}

bool all_parts(const Chosen &chosen, const function<bool(ll k, ll m)> &fine) {
    return all_of(chosen.begin(), chosen.end(), [&](const auto &part) { return fine(part.first, part.second); });
}

bool has_part(const Chosen &chosen, const function<bool(ll k)> &wanted) {
    return any_of(chosen.begin(), chosen.end(), [&](const auto &part) { return wanted(part.first); });
}

// A000217 is only in the tables
const NativeSequence *find_for_test(int id) {
    static const NativeSequence triangular = from_list(217, 0, 1000, [](ll n, Limits &) {
        vector<Num> terms;
        for (ll k = 0; k <= n; k++) terms.push_back(k * (k + 1) / 2);
        return terms;
    }, "");
    return id == 217 ? &triangular : find_native(id);
}

// Against all partitions of n, each counted this often. The weight can depend on n.
void check_weights(const string &rule, const function<ll(const Chosen &chosen, ll n)> &weight, ll last = 24) {
    const NativeSequence sequence = partition_sequence(0, 0, 1000, rule, find_for_test);
    const vector<Num> terms = first_terms(sequence, last);
    for (ll n = 0; n <= last; n++) {
        ll expected = 0;
        Chosen chosen;
        visit_partitions(n, n, chosen, [&] { expected += weight(chosen, n); });
        const string name = rule + " at " + std::to_string(n) + ": ";
        CHECK_EQUAL(name + terms[n].to_string(), name + std::to_string(expected));
        CHECK_EQUAL(name + sequence.compute(n, no_limits).to_string(), name + std::to_string(expected));
    }
}

ll orders_of(const Chosen &chosen) {
    ll orders = 1, placed = 0;
    for (const auto &[k, m] : chosen)
        for (ll j = 1; j <= m; j++) orders = orders * ++placed / j;
    return orders;
}

bool is_triangular(ll k) { return is_square(8 * k + 1); }
bool is_fibonacci(ll k) { return is_square(5 * k * k + 4) || is_square(5 * k * k - 4); }

void test_sets() {
    const auto only = [](const function<bool(ll k)> &part) {
        return [=](const Chosen &c, ll) { return (ll)all_parts(c, [&](ll k, ll) { return part(k); }); };
    };
    check_weights("parts=if k%3<>1", only([](ll k) { return k % 3 != 1; }));
    check_weights("parts=values 0 k*(k+1)/2", only(is_triangular));
    check_weights("parts=A000217", only(is_triangular));
    check_weights("parts=not A000217", only([](ll k) { return !is_triangular(k); }));
    check_weights("parts=A000045", only(is_fibonacci));  // 1 is there twice, but is only one kind of part
    check_weights("parts=k^2 where k%2=1 or primes", only([](ll k) { return (k % 2 && is_square(k)) || is_prime(k); }));
    check_weights("parts=1 or primes where k>2", only([](ll k) { return k == 1 || (k > 2 && is_prime(k)); }));
    check_weights("parts=divisors", [](const Chosen &c, ll n) { return all_parts(c, [&](ll k, ll) { return n % k == 0; }); });
    check_weights("parts=all where gcd(k,n)=1;each=1", [](const Chosen &c, ll n) {
        return all_parts(c, [&](ll k, ll m) { return gcd(k, n) == 1 && m == 1; });
    });
    check_weights("parts=0 mod 3 and 1 mod 3", [](const Chosen &c, ll) {
        return all_parts(c, [](ll k, ll) { return k % 3 != 2; }) && has_part(c, [](ll k) { return k % 3 == 0; }) &&
               has_part(c, [](ll k) { return k % 3 == 1; });
    });
    check_weights("parts=primes and 1 and k^2 where k>1;each=1", [](const Chosen &c, ll) {
        return all_parts(c, [](ll k, ll m) { return m == 1 && (is_prime(k) || is_square(k)); }) &&
               has_part(c, [](ll k) { return is_prime(k); }) && has_part(c, [](ll k) { return k == 1; }) &&
               has_part(c, [](ll k) { return k > 1 && is_square(k); });
    });
    check_weights("kinds=k*(k+1)/2", [](const Chosen &c, ll) {  // m of c kinds: binomial(c + m - 1, m) ways
        ll ways = 1;
        for (const auto &[k, m] : c) {
            BigInt choose = 1;
            for (ll i = 1; i <= m; i++) choose = choose * (k * (k + 1) / 2 + i - 1) / i;
            ways *= choose.to_ll();
        }
        return ways;
    }, 14);
}

void test_times() {
    check_weights("times=m<>1", [](const Chosen &c, ll) { return all_parts(c, [](ll, ll m) { return m != 1; }); });
    check_weights("times=m<=k", [](const Chosen &c, ll) { return all_parts(c, [](ll k, ll m) { return m <= k; }); });
    check_weights("times=if(m=0,1,m+k)", [](const Chosen &c, ll) {
        ll ways = 1;
        for (const auto &[k, m] : c) ways *= m + k;
        return ways;
    }, 16);
    check_weights("parts=1,2,5;times=m>=1", [](const Chosen &c, ll) {
        return c.size() == 3 && all_parts(c, [](ll k, ll) { return k == 1 || k == 2 || k == 5; });
    });
    check_weights("parts=1,3,4;times=if(k=3,m>=2,m<=2)", [](const Chosen &c, ll) {
        return has_part(c, [](ll k) { return k == 3; }) &&
               all_parts(c, [](ll k, ll m) { return k == 3 ? m >= 2 : (k == 1 || k == 4) && m <= 2; });
    });
    check_weights("times=m<>1;count=5", [](const Chosen &c, ll) {
        return number_of_parts(c) == 5 && all_parts(c, [](ll, ll m) { return m != 1; });
    });
    check_weights("times=(m<3)*(1+m);count=odd", [](const Chosen &c, ll) {
        ll ways = number_of_parts(c) % 2;
        for (const auto &[k, m] : c) ways *= m < 3 ? 1 + m : 0;
        return ways;
    });
}

void test_counts() {
    const auto distinct = [](const Chosen &c) { return all_parts(c, [](ll, ll m) { return m == 1; }); };
    for (const string each : {"", ";each=1", ";each=2"}) {
        const ll most = each.empty() ? LLONG_MAX : each[6] - '0';
        const auto with = [&](const function<bool(ll j, ll n)> &wanted) {
            return [=](const Chosen &c, ll n) {
                return (ll)(wanted(number_of_parts(c), n) && all_parts(c, [&](ll, ll m) { return m <= most; }));
            };
        };
        check_weights("count=even" + each, with([](ll j, ll) { return j % 2 == 0; }));
        check_weights("count=odd" + each, with([](ll j, ll) { return j % 2 == 1; }));
        check_weights("count>=3" + each, with([](ll j, ll) { return j >= 3; }));
        check_weights("count<=3" + each, with([](ll j, ll) { return j <= 3; }));
        check_weights("count=isprime(j)" + each, with([](ll j, ll) { return is_prime(j); }));
        check_weights("count=j=floor(n/3)" + each, with([](ll j, ll n) { return j == n / 3; }));
    }
    check_weights("order=composition;each=1", [&](const Chosen &c, ll) { return distinct(c) ? orders_of(c) : 0; });
    check_weights("order=composition;each=2", [](const Chosen &c, ll) {
        return all_parts(c, [](ll, ll m) { return m <= 2; }) ? orders_of(c) : 0;
    }, 20);
    check_weights("order=composition;times=m<>1;kinds=2;count=even", [](const Chosen &c, ll) {
        // two kinds of k: the sum over i and m - i, where neither is 1, of the ways to choose which ones are of the first kind
        ll ways = number_of_parts(c) % 2 ? 0 : orders_of(c);
        for (const auto &[k, m] : c) {
            ll choices = 0;
            for (ll i = 0, choose = 1; i <= m; choose = choose * (m - i) / (i + 1), i++)
                if (i != 1 && m - i != 1) choices += choose;
            ways *= choices;
        }
        return ways;
    }, 14);
    check_weights("order=composition;each=1;count=odd", [&](const Chosen &c, ll) {
        return distinct(c) && c.size() % 2 ? orders_of(c) : 0;
    });
    check_weights("order=composition;each=1;count>=3;with=2", [&](const Chosen &c, ll) {
        return distinct(c) && c.size() >= 3 && has_part(c, [](ll k) { return k == 2; }) ? orders_of(c) : 0;
    });
    check_weights("order=composition;count=even", [](const Chosen &c, ll) {
        return number_of_parts(c) % 2 ? 0 : orders_of(c);
    }, 20);
    check_weights("order=composition;count=isprime(j);parts=primes", [](const Chosen &c, ll) {
        return is_prime(number_of_parts(c)) && all_parts(c, [](ll k, ll) { return is_prime(k); }) ? orders_of(c) : 0;
    });
    check_weights("order=composition;count>=4;gcd=1", [](const Chosen &c, ll n) {
        return number_of_parts(c) >= 4 && (n == 0 || common_factor(c) == 1) ? orders_of(c) : 0;
    }, 20);
    // with 0 as a part: the zeros go between the others in binomial(4, j) ways
    check_weights("order=composition;count=4;zeros=1;parts=k^2", [](const Chosen &c, ll) {
        const ll j = number_of_parts(c);
        return j <= 4 && all_parts(c, [](ll k, ll) { return is_square(k); }) ? orders_of(c) * vector<ll>{1, 4, 6, 4, 1}[j] : 0;
    });
}

void test_required_parts() {
    check_weights("with=3", [](const Chosen &c, ll) { return has_part(c, [](ll k) { return k == 3; }); });
    check_weights("with=2,5;count=even;each=1", [](const Chosen &c, ll) {
        return has_part(c, [](ll k) { return k == 2; }) && has_part(c, [](ll k) { return k == 5; }) &&
               number_of_parts(c) % 2 == 0 && all_parts(c, [](ll, ll m) { return m == 1; });
    });
    check_weights("least=k%2=0;empty=0", [](const Chosen &c, ll) { return !c.empty() && c.back().first % 2 == 0; });
    check_weights("least=n%k=0;each=1", [](const Chosen &c, ll n) {
        return all_parts(c, [](ll, ll m) { return m == 1; }) && (c.empty() || n % c.back().first == 0);
    });
    check_weights("greatest=isprime(k);count=odd;times=m<>2", [](const Chosen &c, ll) {
        return !c.empty() && is_prime(c[0].first) && number_of_parts(c) % 2 && all_parts(c, [](ll, ll m) { return m != 2; });
    });
    check_weights("greatest=k>=n/2;kinds=2", [](const Chosen &c, ll n) {
        ll ways = c.empty() || 2 * c[0].first >= n;
        for (const auto &[k, m] : c) ways *= m + 1;
        return ways;
    }, 16);
}

void test_common_factors() {
    const auto coprime = [](const Chosen &c, ll n) { return n == 0 || common_factor(c) == 1; };
    check_weights("gcd=1", coprime);
    check_weights("gcd=common", [&](const Chosen &c, ll n) { return !coprime(c, n); });
    check_weights("gcd=1;each=1;count=3", [&](const Chosen &c, ll n) {
        return c.size() == 3 && number_of_parts(c) == 3 && coprime(c, n);
    });
    check_weights("gcd=1;parts=not primes", [&](const Chosen &c, ll n) {
        return coprime(c, n) && all_parts(c, [](ll k, ll) { return !is_prime(k); });
    });
    check_weights("gcd=1;least=k%2=0;times=m<=k", [&](const Chosen &c, ll n) {
        return coprime(c, n) && (c.empty() || c.back().first % 2 == 0) && all_parts(c, [](ll k, ll m) { return m <= k; });
    });
    check_weights("gcd=1;parts=if k>1;with=6", [&](const Chosen &c, ll n) {
        return coprime(c, n) && has_part(c, [](ll k) { return k == 6; }) && all_parts(c, [](ll k, ll) { return k > 1; });
    }, 30);
}

// Partitions of another number than n
void test_positions() {
    const NativeSequence all = partition_sequence(0, 0, 100, "parts=all"), squares = partition_sequence(0, 0, 100, "of=n^2");
    const NativeSequence coins = partition_sequence(0, 0, 100, "parts=1,2,5;of=10^n");
    const NativeSequence slow_coins = partition_sequence(0, 0, 100000, "parts=1 or 2 or 5;of=10^n");
    const vector<Num> terms = first_terms(squares, 12);
    for (ll n = 0; n <= 12; n++) CHECK_EQUAL(terms[n].to_string(), all.compute(n * n, no_limits).to_string());
    for (ll n = 0; n <= 5; n++)
        CHECK_EQUAL(coins.compute(n, no_limits).to_string(), slow_coins.compute(n, no_limits).to_string());
    // round((m + 4)^2 / 20) ways for coins of 1, 2 and 5, and m = 10^50
    const BigInt m = BigInt(string("1") + string(50, '0'));
    CHECK_EQUAL(coins.compute(50, no_limits).to_string(), (((m + 4) * (m + 4) + 10) / 20).to_string());
    // n^2 into n parts of at most n: the parts depend on n, and the number of them too
    const NativeSequence boxed = partition_sequence(0, 0, 100, "parts=if k<=n;count=j=n;of=n*(n+1)/2");
    for (ll n = 0; n <= 7; n++) {
        ll expected = 0;
        Chosen chosen;
        visit_partitions(n * (n + 1) / 2, n, chosen, [&] { expected += number_of_parts(chosen) == n; });
        CHECK_EQUAL(boxed.compute(n, no_limits).to_string(), std::to_string(expected));
    }
}

// A list calculates these in one pass over the parts, and a single term only for its own parts
void test_bounds() {
    for (const string rule : {"parts=if k<=n;of=n^2", "parts=if k^2<=n", "parts=if k<n;of=n^2", "parts=primes where k^2<=n;each=2",
                              "parts=if (k>1)*(2*k<=n)", "parts=if k<=A000010(n+1);each=1", "parts=if 2^k<=n;kinds=2;empty=0",
                              "parts=if 1-k<=n", "parts=if k<=n-k", "parts=1,2,3 where k<=n;of=2*n",
                              "parts=if k<=n;times=if(k=2,m<=1,1)", "parts=if k*k<=n;count=even", "parts=if k<=n;order=composition"}) {
        const NativeSequence sequence = partition_sequence(0, 0, 100, rule, find_for_test);
        const vector<Num> terms = first_terms(sequence, 40);
        for (ll n = 0; n <= 40; n++) CHECK_EQUAL(terms[n].to_string(), sequence.compute(n, no_limits).to_string());
    }
    // parts up to n in a partition of n^2: as many as with at most n parts
    const NativeSequence bounded = partition_sequence(0, 0, 100, "parts=if k<=n;of=n^2");
    for (ll n = 0; n <= 6; n++) {
        ll expected = 0;
        Chosen chosen;
        visit_partitions(n * n, n * n, chosen, [&] { expected += number_of_parts(chosen) <= n; });
        CHECK_EQUAL(bounded.compute(n, no_limits).to_string(), std::to_string(expected));
    }
}

// Numbers so far away that their terms come from other methods, against the series and other rules
void test_far_numbers() {
    const auto compare = [](const string &rule, const string &other, const vector<ll> &at) {
        const NativeSequence a = partition_sequence(0, 0, 100000, rule), b = partition_sequence(0, 0, 100000, other);
        for (ll n : at) CHECK_EQUAL(a.compute(n, no_limits).to_string(), b.compute(n, no_limits).to_string());
    };
    for (const string base : {"2", "3", "7", "10"})  // the same parts twice: only one of each counts, but it isn't a power
        compare("parts=" + base + "^k;of=n^3+n", "parts=" + base + "^k or " + base + "^k;of=n^3+n", {0, 9, 10, 11, 20, 31, 36});
    compare("parts=n^k;of=n^5", "parts=5^k;of=5^5", {5});
    compare("parts=n^k;of=7^n", "parts=all;count=j=0;empty=1;of=0", {0, 1});
    compare("parts=if k<=n;of=10^n", "parts=1,2,3,4,5,6,7;of=10^7", {7});
    compare("parts=primes where k<n;of=10^n;each=2", "parts=2,3,5,7;of=10^8;each=2", {8});
    compare("parts=if (k>1)*(k<=n);of=10^n", "parts=2,3,4,5,6,7,8,9;of=10^9", {9});
    compare("parts=if k<=n;of=700000+n", "parts=1,2,3,4,5,6;of=700006", {6});
    // in a list, the near ones come from the series and the others don't
    for (const string rule : {"parts=2^k;of=n^3", "parts=n^k;of=n^3", "parts=if k<=n;of=3^n"}) {
        const NativeSequence sequence = partition_sequence(0, 0, 100, rule);
        const vector<Num> terms = first_terms(sequence, 16);
        for (ll n = 0; n <= 16; n++) CHECK_EQUAL(terms[n].to_string(), sequence.compute(n, no_limits).to_string());
    }
    // A002577: partitions of 2^n into powers of 2
    const vector<string> binary{"1", "2", "4", "10", "36", "202", "1828", "27338", "692004", "30251722", "2320518948", "316359580362"};
    const NativeSequence powers = partition_sequence(2577, 0, 100, "parts=2^k;of=2^n");
    for (size_t n = 0; n < binary.size(); n++) CHECK_EQUAL(powers.compute((ll)n, no_limits).to_string(), binary[n]);
}

void test_errors() {
    for (const string rule :
         {"parts", "parts=0,1", "parts=1,2;kinds=2", "gcd=2", "count<=0", "zeros=1;order=composition;each=1;count=2",
          "times=m<2;each=1", "times=n", "times=m>1", "zeros=1", "zeros=1;order=composition;count=odd",
          "least=k>2;count=3", "least=k>2;order=composition", "least=k>1;greatest=k>3", "parts<=3", "count>2", "count=k",
          "parts=if", "parts=if k+", "parts=values k^2", "parts=values 1 5-k", "parts=primes or", "parts=A00045",
          "parts=all where k<3 where k>1", "of=", "of=n-5", "empty=x", "with=x", "kinds=k-2", "order=sideways", "each<=2", "size=3", "parts=k^0", "parts=1^k",
          "parts=3 mod 3", "parts=1 mod 0", "parts=squares", "count=x", "kinds=-1"}) {
        bool refused = false;
        try {
            const NativeSequence sequence = partition_sequence(0, 0, 100, rule);
            first_terms(sequence, 10);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
}

// The kind "partition" in web/data/tables: the largest n in the coefficients, and the rule in the formula
void test_table_rows() {
    const NativeSequence change = read_table_row("A001300,0,partition,,1000000,,\"parts=1,5,10,25,50\"");
    CHECK_EQUAL(change.compute(Num(100), no_limits).to_string(), "292");  // ways to change a dollar
    const NativeSequence binary = read_table_row("A018819,0,partition,,5000,,parts=2^k");
    CHECK_EQUAL(*binary.largest, 5000);
    CHECK_EQUAL(first_terms(binary, 10).back().to_string(), "14");
    for (const string line : {"A018819,0,partition,,,,parts=2^k", "A018819,0,partition,,1 2,,parts=2^k",
                              "A018819,0,partition,Unproven,100,,parts=2^k", "A018819,0,partition,,100,1 1,parts=2^k",
                              "A018819,5,partition,,3,,parts=2^k"}) {
        bool refused = false;
        try {
            read_table_row(line);
        }
        catch (const exception &) {
            refused = true;
        }
        CHECK(refused);
    }
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_two_kinds,
                                   test_three_kinds,
                                   test_sets_of_parts,
                                   test_few_squares,
                                   test_relatively_prime_parts,
                                   test_relatively_prime_compositions,
                                   test_coins,
                                   test_theta_powers,
                                   test_four_six_eight_squares,
                                   test_two_squares,
                                   test_bipartite,
                                   test_not_self_conjugate,
                                   test_stacks,
                                   test_receding_stacks,
                                   test_set_partitions,
                                   test_circle_blocks,
                                   test_two_roots,
                                   test_more_roots,
                                   test_any_number_of_roots,
                                   test_root_pairs_far,
                                   test_bessel,
                                   test_towers,
                                   test_powers_of_two_operator,
                                   test_from_partition_numbers,
                                   test_boustrophedon,
                                   test_rules,
                                   test_sets,
                                   test_times,
                                   test_counts,
                                   test_required_parts,
                                   test_common_factors,
                                   test_positions, test_bounds, test_far_numbers,
                                   test_errors,
                                   test_table_rows};
    return run_part(tests, argc, argv);
}
