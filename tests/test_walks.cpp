// The sequences of WL-1 against direct calculations from their definitions: walks, paths and sets counted one by one or with
// a plain table, or with a second formula modulo a prime further than their b-files go. The comparison with the published
// terms is in tools/check_native.cpp.
//
// usage: test_walks [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <random>
#include <set>

#include "native/tools.hpp"
#include "native/walks.hpp"
#include "native_checks.hpp"

namespace {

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

Mod power(Mod base, ll exponent) {
    Mod result = 1;
    for (; exponent; exponent /= 2, base = base * base)
        if (exponent % 2) result = result * base;
    return result;
}

Mod inverse(const Mod &x) { return power(x, P - 2); }

Mod choose(ll n, ll k) {
    static vector<Mod> factorial{1}, inverted{1};
    if (k < 0 || k > n) return 0;
    while ((ll)factorial.size() <= n) {
        factorial.push_back(factorial.back() * (ll)factorial.size());
        inverted.push_back(inverse(factorial.back()));
    }
    return factorial[n] * inverted[k] * inverted[n - k];
}

Mod catalan(ll n) { return choose(2 * n, n) - choose(2 * n, n - 1); }

// The first terms of a sequence, from its list, modulo P against the expected ones: a(offset), a(offset + 1), ...
void check_modulo(int id, const vector<Mod> &expected) {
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

void check_modulo(int id, ll last, const function<Mod(ll n)> &definition) {
    vector<Mod> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_modulo(id, expected);
}

// ---- any walk, with a map of all points ----

using Point = array<int, 3>;
struct Step {
    Point by;
    int length = 1;
};

// ways[length][point]
vector<map<Point, i128>> all_walks(const vector<Step> &steps, int longest, const Point &start,
                                   const function<bool(const Point &p)> &inside) {
    vector<map<Point, i128>> ways(longest + 1);
    ways[0][start] = 1;
    for (int length = 1; length <= longest; length++)
        for (const Step &step : steps) {
            if (step.length > length) continue;
            for (const auto &[p, count] : ways[length - step.length]) {
                const Point q{p[0] + step.by[0], p[1] + step.by[1], p[2] + step.by[2]};
                if (inside(q)) ways[length][q] += count;
            }
        }
    return ways;
}

i128 total(const map<Point, i128> &ways, const function<bool(const Point &p)> &belongs) {
    i128 sum = 0;
    for (const auto &[p, count] : ways)
        if (belongs(p)) sum += count;
    return sum;
}

bool anywhere(const Point &) { return true; }
bool at_origin(const Point &p) { return p == Point{}; }

vector<Step> unit_steps(int dimensions) {
    vector<Step> steps;
    for (int i = 0; i < dimensions; i++)
        for (int sign : {1, -1}) {
            Point by{};
            by[i] = sign;
            steps.push_back({by});
        }
    return steps;
}

// ---- walks on a line, and above a plane ----

// Walks with steps up, level and down that stay at 0 or above, from 0 to k: choose the level steps, then a path of the
// others, by the reflection principle
Mod motzkin(ll n, ll k) {
    Mod sum = 0;
    for (ll downs = 0; 2 * downs + k <= n; downs++) {
        const ll m = 2 * downs + k;
        sum += choose(n, m) * (choose(m, downs) - choose(m, downs - 1));
    }
    return sum;
}

void test_motzkin_columns() {
    const vector<Step> steps{{{1}}, {{0}}, {{-1}}};
    const auto ways = all_walks(steps, 40, {}, [](const Point &p) { return p[0] >= 0; });
    for (const auto &[id, k] : vector<pair<int, int>>{{2026, 1}, {5322, 2}, {5323, 3}, {5324, 4}, {5325, 5}}) {
        check_function(id, 40, [&](ll n) { return to_num(total(ways[n], [&](const Point &p) { return p[0] == k; })); });
        check_modulo(id, k == 1 ? 2200 : 1100, [&](ll n) { return motzkin(n, k); });
    }
}

void test_above_a_plane() {
    const auto ways = all_walks(unit_steps(3), 14, {}, [](const Point &p) { return p[2] >= 0; });
    check_function(5572, 14, [&](ll n) { return to_num(total(ways[n], [](const Point &p) { return p[2] == 0; })); });
    check_function(5573, 14, [&](ll n) { return to_num(total(ways[n], anywhere)); });
    // Choose the steps that go up or down. They are a path that never goes below 0, which ends there or anywhere.
    auto sum = [](ll n, const function<Mod(ll m)> &paths) {
        Mod sum = 0;
        for (ll m = 0; m <= n; m++) sum += choose(n, m) * power(4, n - m) * paths(m);
        return sum;
    };
    check_modulo(5572, 1100, [&](ll n) { return sum(n, [](ll m) { return m % 2 ? Mod(0) : catalan(m / 2); }); });
    check_modulo(5573, 1100, [&](ll n) { return sum(n, [](ll m) { return choose(m, m / 2); }); });
}

// ---- paths of knight moves ----

// How many go from one height to another without going below "lowest"? By their length, with the last step first.
vector<Mod> knight_paths(int from, int to, int lowest, int longest) {
    const int height = 2 * longest + 4;
    vector<vector<Mod>> ways(longest + 1, vector<Mod>(height + 4));  // ways[length][height + 2]
    ways[0][from + 2] = 1;
    for (int length = 1; length <= longest; length++)
        for (int h = lowest; h <= height; h++) {
            Mod sum = 0;
            for (int up : {2, -2})
                if (h - up >= 0 && h - up <= height) sum += ways[length - 1][h - up + 2];
            for (int up : {1, -1})
                if (length >= 2 && h - up >= 0) sum += ways[length - 2][h - up + 2];
            ways[length][h + 2] = sum;
        }
    vector<Mod> result;
    for (const auto &row : ways) result.push_back(row[to + 2]);
    return result;
}

void test_knight_paths() {
    const vector<Step> steps{{{2}, 1}, {{1}, 2}, {{-1}, 2}, {{-2}, 1}};
    auto exact = [&](int from, int to) {
        vector<Num> result;
        for (const auto &ways : all_walks(steps, 50, {from}, [](const Point &p) { return p[0] >= 0; }))
            result.push_back(to_num(total(ways, [&](const Point &p) { return p[0] == to; })));
        return result;
    };
    const vector<tuple<int, int, int>> rows{{5220, 0, 0}, {5221, 0, 1}, {5222, 1, 1}};  // from the height, and to
    for (const auto &[id, from, to] : rows) {
        check_terms(id, exact(from, to));
        check_modulo(id, knight_paths(from, to, 0, 1050));
    }
    // A005223: those from 0 to 0 that are above 0 in between. The first and the last step are 2 up and 2 down, or 1 up and
    // 1 down with the length 2, or one of each.
    const vector<Mod> from_1_to_1 = knight_paths(1, 1, 1, 1050), from_1_to_2 = knight_paths(1, 2, 1, 1050),
                      from_2_to_2 = knight_paths(2, 2, 1, 1050);
    check_modulo(5223, 1050, [&](ll n) {
        Mod sum = 0;
        if (n >= 2) sum += from_2_to_2[n - 2];
        if (n >= 3) sum += from_1_to_2[n - 3] * 2;
        if (n >= 4) sum += from_1_to_1[n - 4];
        return sum;
    });
}

// ---- Schroeder paths ----

void test_schroeder_paths() {
    constexpr int LAST = 1050;
    // Paths from (x, 0) to (n, n), for each n, with steps to the right, up and diagonal that never go above the line y = x
    auto paths_from = [](int start) {
        vector<vector<Mod>> ways(LAST + 1, vector<Mod>(LAST + 1));
        ways[start][0] = 1;
        for (int x = start; x <= LAST; x++)
            for (int y = 0; y <= x; y++) {
                if (x > 0) ways[x][y] += ways[x - 1][y];
                if (x > 0 && y > 0) ways[x][y] += ways[x - 1][y - 1];
                if (y > 0) ways[x][y] += ways[x][y - 1];
            }
        vector<Mod> ends;
        for (int n = 0; n <= LAST; n++) ends.push_back(ways[n][n]);
        return ends;
    };
    vector<Mod> right_first = paths_from(1);
    right_first[0] = 1;  // the path without a step
    check_modulo(6319, right_first);
    // three or four paths, one after the other
    auto convolution = [](const vector<Mod> &a, const vector<Mod> &b) {
        vector<Mod> c(a.size());
        for (size_t i = 0; i < a.size(); i++)
            for (size_t j = 0; i + j < a.size(); j++) c[i + j] += a[i] * b[j];
        return c;
    };
    const vector<Mod> one = paths_from(0), two = convolution(one, one);
    check_modulo(6320, convolution(two, one));
    check_modulo(6321, convolution(two, two));
}

// ---- walks that come back ----

void test_closed_walks() {
    auto closed = [](const vector<Step> &steps, int n) { return all_walks(steps, n, {}, anywhere); };
    auto every_second = [&](int id, const vector<Step> &there, int last) {
        // on a lattice with two kinds of points, where one has the steps "there" and the other one the opposite steps
        vector<Step> pairs;
        for (const Step &a : there)
            for (const Step &b : there) pairs.push_back({{a.by[0] - b.by[0], a.by[1] - b.by[1], a.by[2] - b.by[2]}});
        const auto ways = closed(pairs, last);
        check_function(id, last, [&](ll n) { return to_num(total(ways[n], at_origin)); });
    };
    every_second(2893, {{{0, 0, 0}}, {{1, 0, 0}}, {{0, 1, 0}}}, 14);                  // honeycomb
    every_second(2895, {{{0, 0, 0}}, {{1, 0, 0}}, {{0, 1, 0}}, {{0, 0, 1}}}, 9);  // diamond
    const auto cubic = closed(unit_steps(3), 16);
    check_function(2896, 8, [&](ll n) { return to_num(total(cubic[2 * n], at_origin)); });
    vector<Step> hexagonal, centered;  // the steps along two axes: (1, 0), (0, 1), (1, -1) and back; and (+-1, +-1, 0) and so on
    for (int x = -1; x <= 1; x++)
        for (int y = -1; y <= 1; y++) {
            if (x != y) hexagonal.push_back({{x, y, 0}});
            for (int z = -1; z <= 1; z++)
                if (abs(x) + abs(y) + abs(z) == 2) centered.push_back({{x, y, z}});
        }
    const auto flat = closed(hexagonal, 24), dense = closed(centered, 12);
    check_function(2898, 24, [&](ll n) { return to_num(total(flat[n], at_origin)); });
    check_function(2899, 12, [&](ll n) { return to_num(total(dense[n], at_origin)); });

    constexpr ll LAST = 1060;
    vector<Mod> honeycomb, diamond, cubes;
    for (ll n = 0; n <= LAST; n++) {
        Mod h = 0, d = 0;
        for (ll k = 0; k <= n; k++) {
            const Mod square = choose(n, k) * choose(n, k) * choose(2 * k, k);
            h += square;
            d += square * choose(2 * (n - k), n - k);
        }
        honeycomb.push_back(h);
        diamond.push_back(d);
        cubes.push_back(choose(2 * n, n) * h);
    }
    check_modulo(2893, honeycomb);
    check_modulo(2895, diamond);
    check_modulo(2896, cubes);
    // The points of one kind are a hexagonal or a face-centered cubic lattice, and two steps are one step there, or none in 3 or
    // 4 ways
    auto without_returns = [&](const vector<Mod> &pairs, ll ways) {
        return [&pairs, ways](ll n) {
            Mod sum = 0;
            for (ll k = 0; k <= n; k++) sum += choose(n, k) * power(-ways, n - k) * pairs[k];
            return sum;
        };
    };
    check_modulo(2898, LAST, without_returns(honeycomb, 3));
    check_modulo(2899, LAST, without_returns(diamond, 4));
}

// ---- walks in a quadrant ----

void test_quadrant() {
    constexpr int LAST = 1010;
    // ways[x + 1][y + 1], with zeros around the quadrant
    vector<vector<Mod>> ways(LAST + 3, vector<Mod>(LAST + 3)), next = ways;
    ways[1][1] = 1;
    vector<vector<Mod>> columns(5);
    vector<Mod> everywhere, back_two, on_two;  // back_two: n + 4 steps to x + y = n; on_two: 2n steps to x + y = 2
    for (int n = 0; n <= LAST; n++) {
        if (n) {
            for (int x = 1; x <= n + 1; x++)
                for (int y = 1; x + y <= n + 2; y++) next[x][y] = ways[x - 1][y] + ways[x + 1][y] + ways[x][y - 1] + ways[x][y + 1];
            swap(ways, next);
        }
        Mod all = 0, near = 0, two = 0;
        vector<Mod> column(5);
        // The table still has the points of another length where x + y - n is odd.
        for (int x = 0; x <= n; x++)
            for (int y = 0; x + y <= n; y++) {
                if ((n - x - y) % 2) continue;
                const Mod here = ways[x + 1][y + 1];
                all += here;
                if (y < 5) column[y] += here;
                if (x + y == n - 4) near += here;
                if (x + y == 2) two += here;
            }
        everywhere.push_back(all);
        for (int k = 0; k < 5; k++)
            if (n >= k) columns[k].push_back(column[k]);
        if (n >= 4) back_two.push_back(near);
        if (n >= 2 && n % 2 == 0) on_two.push_back(two);
    }
    for (int k = 0; k < 5; k++) check_modulo(5558 + k, columns[k]);
    check_modulo(5566, everywhere);
    check_modulo(5567, back_two);
    check_modulo(5569, on_two);
}

void test_octant() {
    // Closed walks with steps in 4 directions in 0 <= y <= x
    constexpr int LAST = 210;
    vector<vector<Mod>> ways(2 * LAST + 3, vector<Mod>(2 * LAST + 3)), next = ways;
    ways[1][1] = 1;
    vector<Mod> closed;
    for (int n = 0; n <= 2 * LAST; n++) {
        if (n) {
            for (int x = 1; x <= 2 * LAST + 1; x++)
                for (int y = 1; y <= x; y++)  // the points outside stay 0
                    next[x][y] = ways[x - 1][y] + ways[x + 1][y] + ways[x][y - 1] + ways[x][y + 1];
            swap(ways, next);
        }
        if (n % 2 == 0) closed.push_back(ways[1][1]);
    }
    check_modulo(5700, closed);
}

void test_three_dimensional_catalan() {
    // Words with a letters x, b letters y and c letters z, where each beginning has a >= b >= c: A005789 is for a = b = c
    constexpr int LAST = 705;
    vector<vector<unsigned>> ways(LAST + 1);  // ways[b][c], for one a after the other
    for (int b = 0; b <= LAST; b++) ways[b].assign(b + 1, 0);
    ways[0][0] = 1;
    vector<Mod> diagonal{1};
    for (int a = 1; a <= LAST; a++) {
        for (int b = 1; b <= a; b++) {
            unsigned left = 0;
            for (int c = 0; c <= b; c++) {
                unsigned sum = ways[b][c] + left;
                if (sum >= P) sum -= P;
                if (c < b) sum += ways[b - 1][c];
                if (sum >= P) sum -= P;
                ways[b][c] = left = sum;
            }
        }
        diagonal.push_back(ways[a][a]);
    }
    check_modulo(5789, diagonal);
}

// ---- tuples of Dyck paths ----

void test_dyck_tuples() {
    auto determinant = [](vector<vector<Mod>> m) {
        Mod result = 1;
        for (size_t i = 0; i < m.size(); i++) {
            size_t pivot = i;
            while (pivot < m.size() && m[pivot][i] == Mod(0)) pivot++;
            if (pivot == m.size()) return Mod(0);
            if (pivot != i) swap(m[pivot], m[i]), result = Mod(0) - result;
            result = result * m[i][i];
            for (size_t j = i + 1; j < m.size(); j++) {
                const Mod factor = m[j][i] * inverse(m[i][i]);
                for (size_t k = i; k < m.size(); k++) m[j][k] = m[j][k] - factor * m[i][k];
            }
        }
        return result;
    };
    for (const auto &[id, paths, last] : vector<tuple<int, int, ll>>{{6149, 3, 600}, {6150, 4, 450}, {6151, 5, 220}}) {
        check_function(id, 7, [&](ll n) {  // the heights of all paths, step by step
            map<vector<int>, i128> ways{{vector<int>(paths), 1}};
            for (int step = 0; step < 2 * n; step++) {
                map<vector<int>, i128> next;
                for (const auto &[heights, count] : ways)
                    for (int ups = 0; ups < 1 << paths; ups++) {
                        vector<int> after = heights;
                        for (int i = 0; i < paths; i++) after[i] += ups >> i & 1 ? 1 : -1;
                        if (after[0] >= 0 && is_sorted(after.begin(), after.end())) next[after] += count;
                    }
                ways = std::move(next);
            }
            return to_num(ways[vector<int>(paths)]);
        });
        check_modulo(id, last, [&](ll n) {  // Lindstroem, Gessel and Viennot
            vector<vector<Mod>> m(paths, vector<Mod>(paths));
            for (int i = 0; i < paths; i++)
                for (int j = 0; j < paths; j++) m[i][j] = catalan(n + i + j);
            return determinant(m);
        });
    }
}

// A006859: numbers a_i <= b_i and a_i <= c_i from 0 to n for i = 1, 2, 3, where a, b and c never go down. (Kreweras and
// Niederhausen count them by paths.) That is a polynomial of degree 9 in n, so 10 terms prove the formula.
void test_order_preserving_maps() {
    check_function(6859, 22, [](ll n) {
        const int size = (int)n + 1;
        vector<ll> ways(size * size * size, 1);
        auto at = [&](int a, int b, int c) -> ll & { return ways[(a * size + b) * size + c]; };
        auto outside = [&](int a, int b, int c) { return a > b || a > c; };
        for (int i = 1; i <= 3; i++) {
            if (i > 1)  // add up over all smaller a, b and c
                for (int axis = 0; axis < 3; axis++)
                    for (int a = 0; a < size; a++)
                        for (int b = 0; b < size; b++)
                            for (int c = 0; c < size; c++) {
                                if (axis == 0 && a) at(a, b, c) += at(a - 1, b, c);
                                if (axis == 1 && b) at(a, b, c) += at(a, b - 1, c);
                                if (axis == 2 && c) at(a, b, c) += at(a, b, c - 1);
                            }
            for (int a = 0; a < size; a++)
                for (int b = 0; b < size; b++)
                    for (int c = 0; c < size; c++)
                        if (outside(a, b, c)) at(a, b, c) = 0;
        }
        return Num(accumulate(ways.begin(), ways.end(), 0LL));
    });
}

// ---- colors of a path ----

// A006670: a path with n points and k colors is a walk with n points in the complete graph with loops that uses no edge twice.
void test_colors_of_a_path() {
    vector<int> longest{0};  // points of the longest one, by the number of colors
    for (int k = 1; k <= 6; k++) {  // all sets of edges, and where the walk can be after it used them
        vector<pair<int, int>> edges;
        for (int a = 0; a < k; a++)
            for (int b = a; b < k; b++) edges.push_back({a, b});
        vector<unsigned char> ends(1u << edges.size());
        ends[0] = (unsigned char)((1 << k) - 1);
        int most = 0;
        for (unsigned used = 0; used < ends.size(); used++) {
            if (!ends[used]) continue;
            most = max(most, __builtin_popcount(used));
            for (size_t e = 0; e < edges.size(); e++) {
                const auto [a, b] = edges[e];
                if (used >> e & 1) continue;
                if (ends[used] >> a & 1) ends[used | 1u << e] |= (unsigned char)(1 << b);
                if (ends[used] >> b & 1) ends[used | 1u << e] |= (unsigned char)(1 << a);
            }
        }
        longest.push_back(most + 1);
    }
    // More colors: only two points can have an odd number of edges, so for even k, leave out k / 2 - 1 edges without a common
    // point. The rest is connected, so Hierholzer's algorithm finds a walk with all of it.
    for (int k = 7; k <= 40; k++) {
        vector<vector<char>> joined(k, vector<char>(k, 1));
        if (k % 2 == 0)
            for (int a = 2; a < k; a += 2) joined[a][a + 1] = joined[a + 1][a] = 0;
        vector<int> open{0}, walk;
        while (!open.empty()) {
            const int a = open.back();
            const auto b = find(joined[a].begin(), joined[a].end(), 1) - joined[a].begin();
            if (b == k) walk.push_back(a), open.pop_back();
            else joined[a][b] = joined[b][a] = 0, open.push_back((int)b);
        }
        CHECK_EQUAL((int)walk.size(), k * (k + 1) / 2 + 1 - (k % 2 ? 0 : k / 2 - 1));
        longest.push_back((int)walk.size());
    }
    check_function(6670, longest.back(), [&](ll n) {
        return Num((ll)(find_if(longest.begin(), longest.end(), [&](int points) { return points >= n; }) - longest.begin()));
    });
}

// ---- marks in Dyck paths, and others with a generating function ----

void test_marks_in_paths() {
    // A001558: the descents to 0 with an even length, in all Dyck paths with n + 2 steps up
    constexpr int LAST = 1010;
    struct Ways {
        Mod paths, marks;
        Ways &operator+=(const Ways &o) { return paths += o.paths, marks += o.marks, *this; }
    };
    // by the height, and the last steps: 0 for up, 1 or 2 for an odd or even number of steps down
    vector<array<Ways, 3>> ways(2 * LAST + 8), next = ways;
    ways[0][0].paths = 1;
    vector<Mod> expected;
    for (int step = 1; step <= 2 * (LAST + 2); step++) {
        for (int h = 0; h <= 2 * LAST + 6; h++) {
            next[h] = {};
            if (h > 0)
                for (const Ways &w : ways[h - 1]) next[h][0] += w;
            next[h][1] += ways[h + 1][0];
            next[h][1] += ways[h + 1][2];
            next[h][2] += ways[h + 1][1];
        }
        next[0][2].marks += next[0][2].paths;
        swap(ways, next);
        if (step % 2 == 0 && step >= 4) expected.push_back(ways[0][1].marks + ways[0][2].marks + ways[0][0].marks);
    }
    check_modulo(1558, expected);
    // A005554: two Motzkin numbers, M(n - 1) + M(n - 2)
    check_modulo(5554, 1050, [](ll n) { return motzkin(n - 1, 0) + (n > 1 ? motzkin(n - 2, 0) : Mod(0)); });
    check_modulo(1451, 250, [](ll n) { return choose(5 * n, n) * choose(4 * n, n); });
}

// A003584: planar maps with a root and an Eulerian path or cycle.
void test_unicursal_maps() {
    // Label both ends of each edge, 2i and 2i + 1. A map is a permutation of them: the next one around the same point. Each map
    // with a root has (2n - 1)! ways to label the others, and there are (2n - 1)!! ways to pair them.
    check_function(3584, 4, [](ll n) {
        if (n == 0) return Num(1);
        const int size = 2 * (int)n;
        vector<int> around(size);
        iota(around.begin(), around.end(), 0);
        auto cycles = [&](const function<int(int)> &next, bool only_odd) {
            vector<char> seen(size);
            int count = 0;
            for (int i = 0; i < size; i++) {
                int length = 0;
                for (int j = i; !seen[j]; j = next(j)) seen[j] = 1, length++;
                count += only_odd ? length % 2 : length > 0;
            }
            return count;
        };
        ll maps = 0;
        do {
            if (cycles([&](int i) { return around[i]; }, true) > 2) continue;
            vector<int> open{0};
            vector<char> reached(size);
            reached[0] = 1;
            for (size_t i = 0; i < open.size(); i++)
                for (int j : {around[open[i]], open[i] ^ 1})
                    if (!reached[j]) reached[j] = 1, open.push_back(j);
            const int points = cycles([&](int i) { return around[i]; }, false),
                      faces = cycles([&](int i) { return around[i ^ 1]; }, false);
            maps += (int)open.size() == size && points - (int)n + faces == 2;
        } while (next_permutation(around.begin(), around.end()));
        ll labels = 1;
        for (ll i = 2; i < 2 * n; i += 2) labels *= i;  // (2n - 1)! / (2n - 1)!!
        return Num(maps) / Num(labels);
    });
    // Tutte, "A census of slicings", Canad. J. Math. 14 (1962), 708: with v points of the degrees d_i, where at most two are odd,
    // one edge marked at each point and names for the points, there are (n - 1)! / (n - v + 2)! times the product of f(d_i), with
    // f(2k) = (2k)! / (k! (k - 1)!) and f(2k + 1) = (2k + 1)! / k!^2. That is the number of maps with a root times v! and all d_i,
    // over 2n.
    constexpr int LAST = 60;
    // sums[v][odd][d]: over v points with a total degree d, one point after the other, so all orders are counted
    vector<vector<vector<Mod>>> sums(LAST + 2, vector<vector<Mod>>(3, vector<Mod>(2 * LAST + 1)));
    sums[0][0][0] = 1;
    for (int v = 1; v <= LAST + 1; v++)
        for (int d = 1; d <= 2 * LAST; d++) {
            const int k = d / 2;
            // f(d) / d
            const Mod factor = d % 2 ? choose(2 * k, k) : choose(2 * k - 1, k);
            for (int odd = d % 2; odd <= 2; odd++)
                for (int before = 0; before + d <= 2 * LAST; before++)
                    sums[v][odd][before + d] += sums[v - 1][odd - d % 2][before] * factor;
        }
    auto factorial = [](ll n) {
        Mod result = 1;
        for (ll i = 2; i <= n; i++) result = result * i;
        return result;
    };
    check_modulo(3584, LAST, [&](ll n) {
        if (n == 0) return Mod(1);
        Mod sum = 0;
        for (ll v = 1; v <= n + 1; v++)
            sum += (sums[v][0][2 * n] + sums[v][2][2 * n]) * inverse(factorial(v) * factorial(n - v + 2));
        return sum * (2 * n) * factorial(n - 1);
    });
}

// A007555: ways to build a composition of n, adding 1 to a part or a new part 1 in each step. Two ways that give the same
// composition are one.
void test_compositions() {
    // The bits of a composition say whether each place between two of the n ones is a cut. Adding 1 to a part is a new 0
    // anywhere, and a new part 1 is a new 1 next to another one, or at an end.
    vector<i128> ways{1};
    vector<Num> expected{1, 1};
    for (int n = 2; n <= 21; n++) {
        const int places = n - 2;  // so far
        vector<i128> next(1u << (n - 1));
        for (unsigned c = 0; c < ways.size(); c++) {
            vector<unsigned> after;
            for (int i = 0; i <= places; i++) {
                const unsigned low = c & ((1u << i) - 1), rest = (c >> i) << (i + 1);
                after.push_back(rest | low);
                const bool beside = i == 0 || i == places || (c >> i & 1) || (c >> (i - 1) & 1);
                if (beside) after.push_back(rest | low | 1u << i);
            }
            sort(after.begin(), after.end());
            after.erase(unique(after.begin(), after.end()), after.end());
            for (unsigned a : after) next[a] += ways[c];
        }
        ways = std::move(next);
        i128 sum = 0;
        for (i128 x : ways) sum += x;
        expected.push_back(to_num(sum));
    }
    check_terms(7555, expected);
}

// ---- independent sets in a path ----

void test_independent_sets() {
    struct Row {
        int id, k;
        bool strict;
    };
    const vector<Row> rows{{7380, 5, false}, {7381, 7, false}, {7382, -1, true}, {7383, 1, true}, {7384, 3, true}, {7385, 5, true}, {7386, 7, true}};
    // From the definition: is there no larger set that differs in at most k points?
    for (const auto &[id, k, strict] : rows)
        check_function(id, 14, [&, k = k, strict = strict](ll n) {
            vector<unsigned> sets;
            for (unsigned s = 0; s < 1u << n; s++)
                if (!(s & s >> 1)) sets.push_back(s);
            ll count = 0;
            for (unsigned s : sets) {
                bool maximal = true, maximum = true;
                for (unsigned t : sets) {
                    if (__builtin_popcount(t) <= __builtin_popcount(s)) continue;
                    maximum = false;
                    if (__builtin_popcount(s ^ t) <= k) maximal = false;
                }
                count += maximal && !(strict && maximum) && !(k == -1 && s == 0);
            }
            return Num(count);
        });
    // Between two points of a set, there are 1 or more others: say 1 + s. The same goes for both ends, with a point just outside
    // the path. A window with j points of the set, and all others between the next ones, has room for one more if the j + 1
    // values s in it add up to 2 or more, and this changes 2j + 1 points. So for order k, any (k + 1) / 2 values in a row have
    // a sum of at most 1. The set is a maximum if that is true for all of them.
    constexpr int LAST = 400;
    for (const auto &[id, k, strict] : rows) {
        const int apart = (k + 1) / 2;
        // sets[length][ones][last]: ones: how many s so far, at most 2; last: how many values ago the last one was, at most "apart"
        using Table = array<vector<Num>, 3>;
        vector<Table> sets(LAST + 4, Table{vector<Num>(apart + 1), vector<Num>(apart + 1), vector<Num>(apart + 1)});
        sets[0][0][apart] = 1;
        if (k > 0)
            for (int length = 0; length <= LAST + 3; length++)
                for (int ones = 0; ones <= 2; ones++)
                    for (int last = 0; last <= apart; last++) {
                        const Num &ways = sets[length][ones][last];
                        if (ways.is_zero()) continue;
                        if (length + 2 <= LAST + 3) {
                            Num &to = sets[length + 2][ones][min(last + 1, apart)];
                            to = to + ways;
                        }
                        if (length + 3 <= LAST + 3 && last == apart) {  // the last apart - 1 values are 0
                            Num &to = sets[length + 3][min(ones + 1, 2)][min(1, apart)];
                            to = to + ways;
                        }
                    }
        vector<Num> all{1, 2};  // all independent sets, for k = -1
        for (int n = 2; n <= LAST; n++) all.push_back(all[n - 1] + all[n - 2]);
        check_function(id, LAST, [&, k = k, strict = strict](ll n) {
            if (k < 0) return all[n] - Num(n % 2 ? 1 : n / 2 + 1) - Num(1);
            Num sum = 0;
            for (int ones = strict ? 2 : 0; ones <= 2; ones++)
                for (const Num &x : sets[n + 3][ones]) sum = sum + x;
            return sum;
        });
    }
}

// ---- paths in graphs, one edge after the other ----

// Cycles in a graph with the points 0, 1, ..., by their number of edges, up to "longest". The edges have to be sorted, so that
// all edges of a point come before those that are only between later ones; "stays" is a point that all others can be joined to.
// If "all" is set, they have to visit every point, and otherwise have the first edge. For each set of edges so far, only
// what is at the other end of each part matters (Knuth's algorithm Simpath).
vector<Mod> cycles(int points, const vector<pair<int, int>> &edges, bool all, int longest) {
    constexpr int INSIDE = -1;
    using State = vector<int>;  // for each point from "first" on, up to "seen", then the point that stays
    vector<int> last_edge(points);
    for (size_t e = 0; e < edges.size(); e++) last_edge[edges[e].first] = last_edge[edges[e].second] = (int)e;
    const int stays = points - 1;
    vector<Mod> result(longest + 1);
    map<State, vector<Mod>> states;
    vector<Mod> one(longest + 1);
    one[0] = 1;
    states[{stays}] = one;
    int first = 0, seen = 0;  // the state has the points first, ..., seen - 1
    for (size_t e = 0; e < edges.size(); e++) {
        const int a = min(edges[e].first, edges[e].second), b = max(edges[e].first, edges[e].second);
        const int need = b == stays ? a : b;
        map<State, vector<Mod>> next;
        const int old_first = first, old_seen = seen;
        seen = max(seen, need + 1);
        int leaving = first;
        while (leaving < seen && last_edge[leaving] <= (int)e) leaving++;
        first = leaving;
        for (const auto &[state, counts] : states) {
            State wide(state.begin(), state.end() - 1);
            for (int v = old_seen; v < seen; v++) wide.push_back(v);
            wide.push_back(state.back());
            auto mate = [&](State &s, int v) -> int & { return v == stays ? s.back() : s[v - old_first]; };
            auto keep = [&](const State &s, int more) {
                for (int v = old_first; v < first; v++) {  // the points that leave
                    const int m = s[v - old_first];
                    if (m != INSIDE && (m != v || all)) return;
                }
                auto &to = next.try_emplace(State(s.begin() + (first - old_first), s.end()), longest + 1).first->second;
                for (int i = 0; i + more <= longest; i++) to[i + more] += counts[i];
            };
            if (all || e > 0) keep(wide, 0);
            const int end_a = mate(wide, a), end_b = mate(wide, b);
            if (end_a == INSIDE || end_b == INSIDE) continue;
            if (end_a == b) {  // closes a cycle
                bool complete = !all || seen == stays;
                for (int v = old_first; v <= seen; v++) {
                    const int u = v == seen ? stays : v, m = mate(wide, u);
                    if (u != a && u != b && m != INSIDE && (m != u || all)) complete = false;
                }
                if (complete)
                    for (int i = 0; i < longest; i++) result[i + 1] += counts[i];
                continue;
            }
            State joined = wide;
            if (end_a != a) mate(joined, a) = INSIDE;
            if (end_b != b) mate(joined, b) = INSIDE;
            mate(joined, end_a) = end_b;
            mate(joined, end_b) = end_a;
            keep(joined, 1);
        }
        states = std::move(next);
    }
    return result;
}

struct Strip {
    int id, points;
    vector<pair<int, int>> edges;
    ll far;  // further than the b-file, or than the entry
};
const vector<Strip> STRIPS{
    {3685, 3, {{0, 1}, {1, 2}}, 510},
    {3732, 5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}, 60},
    {3744, 5, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}}, 105},
    {3760, 4, {{0, 1}, {1, 2}, {2, 0}, {0, 3}}, 100},
    {3766, 4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}}, 100},
    {3778, 5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}}, 210},
};

// The edges of G x P_n, with one more point that is joined to all others, so that a cycle through it is a path without it
vector<pair<int, int>> strip_edges(int points, const vector<pair<int, int>> &edges, int layers) {
    vector<pair<int, int>> result;
    for (int layer = 0; layer < layers; layer++) {
        for (const auto &[a, b] : edges) result.push_back({layer * points + a, layer * points + b});
        for (int v = 0; v < points; v++) {
            result.push_back({layer * points + v, layers * points});
            if (layer + 1 < layers) result.push_back({layer * points + v, (layer + 1) * points + v});
        }
    }
    return result;
}

void test_hamiltonian_paths() {
    for (const auto &[id, points, edges, far] : STRIPS)
        check_function(id, 12 / points, [&, points = points](ll n) {  // one by one
            const int size = points * (int)n;
            vector<vector<int>> next(size);
            for (const auto &[a, b] : strip_edges(points, edges, (int)n))
                if (b < size) next[a].push_back(b), next[b].push_back(a);
            vector<char> seen(size);
            ll count = 0;
            function<void(int, int)> walk = [&](int v, int steps) {
                if (steps == size) {
                    count++;
                    return;
                }
                seen[v] = 1;
                for (int u : next[v])
                    if (!seen[u]) walk(u, steps + 1);
                seen[v] = 0;
            };
            for (int v = 0; v < size; v++) walk(v, 1);
            return Num(count / 2);  // without a direction
        });
}

template <int WHICH> void test_strip() {
    const auto &[id, points, edges, far] = STRIPS[WHICH];
    for (ll n : {1LL, 2LL, 7LL, far}) {
        const int size = points * (int)n + 1;
        const vector<Mod> counts = cycles(size, strip_edges(points, edges, (int)n), true, size);
        CHECK_EQUAL(Mod((term(id, n) % Num(P)).small()).v, counts[size].v);
    }
}

void test_walks_in_a_strip() {
    constexpr int LAST = 42;  // steps, in a part of the strip that they can't leave
    const int layers = 2 * LAST + 1, size = 3 * layers + 1, start = 3 * LAST + 1;
    vector<pair<int, int>> edges = strip_edges(3, {{0, 1}, {1, 2}}, layers);
    // The edge from the start to the extra point comes first. Then a cycle with it is a walk from the start to somewhere else.
    erase(edges, pair{start, size - 1});
    edges.insert(edges.begin(), {start, size - 1});
    vector<Mod> counts = cycles(size, edges, false, LAST + 2);
    vector<Mod> expected{1};
    for (int n = 1; n <= LAST; n++) expected.push_back(counts[n + 2]);
    check_modulo(7825, expected);
}

// ---- cycles without the edges of a path ----

void test_cycles_without_a_path() {
    check_function(6184, 9, [](ll n) {  // one by one: from the smallest point of each, in both directions
        ll count = 0;
        vector<char> seen(n);
        for (int first = 0; first < n; first++) {
            function<void(int, int)> walk = [&](int v, int points) {
                if (points >= 3 && v - first != 1) count++;
                seen[v] = 1;
                for (int u = first + 1; u < n; u++)
                    if (!seen[u] && abs(u - v) != 1) walk(u, points + 1);
                seen[v] = 0;
            };
            walk(first, 1);
        }
        return Num(count / 2);
    });
    // One point of the path after the other: put it anywhere into a cycle so far, or leave it out. ways[points][bad][last]: bad is
    // how many neighbors in the cycle are neighbors in the path too, and last says whether the last point of the path is in
    // the cycle (1), also with the one before next to it (2), or not (0). A cycle with 3 points starts each one.
    constexpr int LAST = 210;
    using Row = vector<array<Mod, 3>>;
    vector<Row> ways(LAST + 2, Row(LAST + 2)), next = ways;
    vector<Mod> expected{0};
    for (int n = 1; n <= LAST; n++) {
        for (int points = 3; points <= n; points++) fill(next[points].begin(), next[points].end(), array<Mod, 3>{});
        for (int points = 3; points < n; points++)
            for (int bad = 0; bad <= points; bad++) {
                const auto &w = ways[points][bad];
                next[points][bad][0] += w[0] + w[1] + w[2];
                auto &more = next[points + 1];
                if (bad) more[bad - 1][1] += w[0] * bad + w[1] * bad + w[2] * (bad - 1);
                more[bad][1] += w[0] * (points - bad);
                more[bad][1] += w[1] * (points - 2 - bad) + w[2] * (points - 2 - (bad - 1));
                more[bad + 1][2] += w[1] * 2 + w[2];
                more[bad][2] += w[2];
            }
        if (n >= 3) {  // the triangles whose largest point is n
            const Mod apart = choose(n - 2, 2) - (n - 3), joined = n - 3;  // both others below n - 1: not next to each other, or so
            next[3][0][1] += apart;
            next[3][1][1] += joined;
            next[3][1][2] += n - 3;  // n - 1 and one below n - 2
            next[3][2][2] += 1;
        }
        swap(ways, next);
        Mod sum = 0;
        for (int points = 3; points <= n; points++)
            for (const Mod &w : ways[points][0]) sum += w;
        expected.push_back(sum);
    }
    check_modulo(6184, expected);
}

// ---- series-parallel networks ----

void test_networks() {
    // All of them as text, by the longest path and the largest cut: "e" is an edge, (...) in parallel and [...] in series
    constexpr int LAST = 4;
    using Lists = vector<vector<vector<string>>>;
    Lists parallel(LAST + 1, vector<vector<string>>(LAST + 1)), series = parallel;
    struct Part {
        string text;
        int size, other;
    };
    for (int both = 2; both <= 2 * LAST; both++)
        for (int path = max(1, both - LAST); path <= min(LAST, both - 1); path++) {
            const int cut = both - path;
            for (const bool side_by_side : {true, false}) {
                const Lists &others = side_by_side ? series : parallel;
                const int sum = side_by_side ? cut : path, most = side_by_side ? path : cut;
                vector<Part> parts{{"e", 1, 1}};
                for (int p = 1; p <= LAST; p++)
                    for (int c = 1; c <= LAST; c++) {
                        const int size = side_by_side ? c : p, other = side_by_side ? p : c;
                        if (size >= sum || other > most) continue;
                        for (const string &text : others[p][c]) parts.push_back({text, size, other});
                    }
                auto &found = (side_by_side ? parallel : series)[path][cut];
                // two or more parts of the other kind, in the order of the list: their sizes add up to "sum", and the largest
                // of the other numbers is "most"
                function<void(size_t, int, int, int, const string &)> add = [&](size_t from, int left, int largest, int count, const string &text) {
                    if (left == 0) {
                        if (count >= 2 && largest == most) found.push_back((side_by_side ? "(" : "[") + text + (side_by_side ? ")" : "]"));
                        return;
                    }
                    for (size_t i = from; i < parts.size(); i++)
                        if (parts[i].size <= left)
                            add(i, left - parts[i].size, max(largest, parts[i].other), count + 1, text + parts[i].text);
                };
                add(0, sum, 0, 0, "");
            }
        }
    check_function(7803, LAST, [&](ll n) {
        set<string> all{"e"};
        for (int p = 1; p <= n; p++)
            for (int c = 1; c <= n; c++)
                for (const Lists *kind : {&parallel, &series}) all.insert((*kind)[p][c].begin(), (*kind)[p][c].end());
        return Num((ll)all.size());
    });

    // Further, modulo P: those in parallel with paths up to l are a product over the cuts w of 1 / (1 - x^w)^s, where s is the
    // number of parts with this cut. products[l] has the factors up to w - 1 when the coefficient of x^w is needed.
    constexpr int FAR = 66;
    vector<vector<Mod>> products(FAR + 1, vector<Mod>(FAR + 1)), up_to(FAR + 1, vector<Mod>(FAR + 1));  // up_to[l][w]
    for (auto &row : products) row[0] = 1;
    for (int both = 2; both <= 2 * FAR; both++) {
        for (int l = max(1, both - FAR); l <= min(FAR, both - 1); l++) {
            const int w = both - l;
            up_to[l][w] = up_to[l][w - 1] + (w == 1 ? Mod(1) : products[l][w]);
        }
        for (int l = max(1, both - FAR); l <= min(FAR, both - 1); l++) {
            const int w = both - l;
            const Mod parts = up_to[w][l] - up_to[w - 1][l];
            vector<Mod> after = products[l];
            Mod choices = 1;  // of i parts with repeats: parts (parts + 1) ... (parts + i - 1) / i!
            for (int i = 1; i * w <= FAR; i++) {
                choices = choices * (parts + (i - 1)) * inverse(i);
                for (int rest = 0; rest + i * w <= FAR; rest++) after[rest + i * w] += products[l][rest] * choices;
            }
            products[l] = after;
        }
    }
    check_modulo(7803, FAR, [&](ll n) { return up_to[n][n] * 2 - 1; });
}

// ---- walks that are counted one by one ----

// Goes through all walks with up to n steps, where next(walk) lists the points that can come next
void all_paths(ll n, const Point &start, const function<vector<Point>(const vector<Point> &walk)> &next,
               const function<void(const vector<Point> &walk)> &visit) {
    vector<Point> walk{start};
    function<void()> go = [&] {
        visit(walk);
        if ((ll)walk.size() > n) return;
        for (const Point &p : next(walk)) {
            walk.push_back(p);
            go();
            walk.pop_back();
        }
    };
    go();
}

Point plus(const Point &a, const Point &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
const vector<Point> HEXAGONAL{{1, 0, 0}, {0, 1, 0}, {-1, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {1, -1, 0}};  // by their angle
const vector<Point> SQUARE{{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}};

bool visited(const vector<Point> &walk, const Point &p) { return find(walk.begin(), walk.end(), p) != walk.end(); }

vector<Num> count_by_steps(ll n, const function<vector<Point>(const vector<Point> &walk)> &next, ll from, ll divisor) {
    vector<ll> counts(n + 1);
    all_paths(n, {}, next, [&](const vector<Point> &walk) { counts[walk.size() - 1]++; });
    vector<Num> result;
    for (ll i = from; i <= n; i++) result.push_back(Num(counts[i] / divisor));
    return result;
}

void test_repeated_visits() {
    for (const auto &[id, most] : vector<pair<int, int>>{{7274, 2}, {7275, 3}})
        check_terms(id, count_by_steps(7, [most = most](const vector<Point> &walk) {
            vector<Point> next;
            for (const Point &by : HEXAGONAL)
                if (const Point p = plus(walk.back(), by); count(walk.begin(), walk.end(), p) < most) next.push_back(p);
            return next;
        }, 0, 1));
}

void test_trails() {
    check_terms(6819, count_by_steps(7, [](const vector<Point> &walk) {
        vector<Point> next;
        for (const Step &step : unit_steps(3)) {
            const Point p = walk.back(), q = plus(p, step.by);
            bool used = false;
            for (size_t i = 0; i + 1 < walk.size(); i++)
                used |= (walk[i] == p && walk[i + 1] == q) || (walk[i] == q && walk[i + 1] == p);
            if (!used) next.push_back(q);
        }
        return next;
    }, 0, 1));
}

void test_spirals() {  // A000511
    check_terms(511, count_by_steps(40, [](const vector<Point> &walk) {
        if (walk.size() == 1) return vector<Point>{HEXAGONAL[0]};
        const Point a = walk[walk.size() - 2], b = walk.back(), by{b[0] - a[0], b[1] - a[1], 0};
        const auto direction = find(HEXAGONAL.begin(), HEXAGONAL.end(), by) - HEXAGONAL.begin();
        vector<Point> next;
        for (int turn : {0, 2})
            if (const Point p = plus(b, HEXAGONAL[(direction + turn) % 6]); !visited(walk, p)) next.push_back(p);
        return next;
    }, 0, 1));
}

void test_manhattan_walks() {  // A006745
    constexpr int LAST = 16;
    auto streets = [](const Point &p) {
        return vector<Point>{plus(p, {p[1] % 2 ? -1 : 1, 0, 0}), plus(p, {0, p[0] % 2 ? -1 : 1, 0})};
    };
    check_terms(6745, count_by_steps(LAST, [&](const vector<Point> &walk) {
        vector<Point> next;
        for (const Point &p : streets(walk.back())) {
            if (visited(walk, p)) continue;
            vector<Point> open{p};  // all points that can be reached from p. More than those near the walk: it can go on
            set<Point> reached{p};
            bool free = false;
            for (size_t i = 0; i < open.size() && !free; i++) {
                free = abs(open[i][0]) > LAST + 1 || abs(open[i][1]) > LAST + 1;
                for (const Point &q : streets(open[i]))
                    if (!visited(walk, q) && reached.insert(q).second) open.push_back(q);
            }
            if (free) next.push_back(p);
        }
        return next;
    }, 1, 2));
}

void test_linked_walks() {  // A006816 and A006814
    constexpr int LAST = 9;
    vector<ll> links(LAST + 1), needed(LAST + 1);
    auto next = [](const vector<Point> &walk) {
        vector<Point> next;
        for (const Point &by : SQUARE)
            if (const Point p = plus(walk.back(), by); !visited(walk, p)) next.push_back(p);
        return next;
    };
    all_paths(LAST, {}, next, [&](const vector<Point> &walk) {
        const int points = (int)walk.size();
        vector<pair<int, int>> joined;
        for (int i = 0; i < points; i++)
            for (int j = i + 1; j < points; j++)
                if (abs(walk[i][0] - walk[j][0]) + abs(walk[i][1] - walk[j][1]) == 1) joined.push_back({i, j});
        links[points - 1] += (ll)joined.size();
        for (const auto &without : joined) {  // can the last point still be reached?
            vector<char> reached(points);
            reached[0] = 1;
            for (int round = 0; round < points; round++)
                for (const auto &link : joined)
                    if (link != without && (reached[link.first] || reached[link.second])) reached[link.first] = reached[link.second] = 1;
            needed[points - 1] += !reached[points - 1];
        }
    });
    check_function(6816, LAST, [&](ll n) { return Num(links[n] / 4); });
    check_function(6814, LAST, [&](ll n) { return Num(needed[n] / 4); });
}

// ---- rules that aren't rows ----

void check_rule(const string &rule, ll offset, const vector<Num> &expected) {
    const NativeSequence sequence = walk_sequence(0, offset, 1000, rule);
    const vector<Num> listed = sequence.list(offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++) {
        if (listed[i] != expected[i]) cerr << rule << " at n = " << offset + (ll)i << "\n";
        CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
        if (i % 5 == 0) CHECK_EQUAL(sequence.compute(Num(offset + (ll)i), no_limits).to_string(), expected[i].to_string());
    }
}

void test_rules() {
    struct Rule {
        string text;
        vector<Step> steps;
        Point start;
        function<bool(const Point &p)> inside;
        function<bool(const Point &p, ll n)> ends;
        ll last, per_n = 1, shift = 0;
    };
    auto quadrant = [](const Point &p) { return p[0] >= 0 && p[1] >= 0; };
    auto any_end = [](const Point &, ll) { return true; };
    const vector<Rule> rules{
        {"steps=1,0 -1,0 0,1 0,-1", unit_steps(2), {}, anywhere, any_end, 20},
        {"steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0;end=x+y=n", unit_steps(2), {}, quadrant,
         [](const Point &p, ll n) { return p[0] + p[1] == n; }, 25},
        {"steps=-1,0 0,1 1,-1;region=x>=0 y>=0", {{{-1, 0}}, {{0, 1}}, {{1, -1}}}, {}, quadrant, any_end, 38},
        {"steps=-1,-1 -1,1 1,0 1,1;region=x>=0 y>=0;end=y=0", {{{-1, -1}}, {{-1, 1}}, {{1, 0}}, {{1, 1}}}, {}, quadrant,
         [](const Point &p, ll) { return p[1] == 0; }, 38},
        {"steps=1,0 -1,0 0,1 0,-1;region=x>=y y>=0;start=2,1;end=x-y<=3", unit_steps(2), {2, 1},
         [](const Point &p) { return p[0] >= p[1] && p[1] >= 0; }, [](const Point &p, ll) { return p[0] - p[1] <= 3; }, 35},
        // a condition on 2x - y only, so one dimension is enough
        {"steps=1,0 -1,0 0,1 0,-1;region=2x-y>=-1;end=2x-y<4", unit_steps(2), {}, [](const Point &p) { return 2 * p[0] - p[1] >= -1; },
         [](const Point &p, ll) { return 2 * p[0] - p[1] < 4; }, 30},
        {"steps=1,0,0 -1,0,0 0,1,0 0,-1,0 0,0,1 0,0,-1;region=x>=0 y>=0 z>=0", unit_steps(3), {},
         [](const Point &p) { return p[0] >= 0 && p[1] >= 0 && p[2] >= 0; }, any_end, 20},
        {"steps=1,0,0 -1,0,0 0,1,0 0,-1,0 0,0,1 0,0,-1;region=x+y+z>=0 x-y<=2;end=x+y+z=1", unit_steps(3), {},
         [](const Point &p) { return p[0] + p[1] + p[2] >= 0 && p[0] - p[1] <= 2; },
         [](const Point &p, ll) { return p[0] + p[1] + p[2] == 1; }, 17},
        {"steps=-1,-1,-1 -1,0,1 0,1,0 1,0,0;region=x>=0 y>=0 z>=0;end=z=0",
         {{{-1, -1, -1}}, {{-1, 0, 1}}, {{0, 1, 0}}, {{1, 0, 0}}}, {},
         [](const Point &p) { return p[0] >= 0 && p[1] >= 0 && p[2] >= 0; }, [](const Point &p, ll) { return p[2] == 0; }, 22},
        // kinds and lengths of steps
        {"steps=1 3*0@2 -1;region=x>=0 x<=4;end=x=0;length=2n", {{{1}}, {{0}, 2}, {{0}, 2}, {{0}, 2}, {{-1}}}, {},
         [](const Point &p) { return p[0] >= 0 && p[0] <= 4; }, [](const Point &p, ll) { return p[0] == 0; }, 20, 2},
        {"steps=3@3 -2 2*-1@2;region=x>-3;start=1;length=2n+1", {{{3}, 3}, {{-2}}, {{-1}, 2}, {{-1}, 2}}, {1},
         [](const Point &p) { return p[0] > -3; }, any_end, 15, 2, 1},
        // no walk at all, from a start outside
        {"steps=1 -1;region=x>=0;start=-1", {{{1}}, {{-1}}}, {-1}, [](const Point &) { return false; },
         [](const Point &, ll) { return false; }, 10},
    };
    for (const Rule &rule : rules) {
        const auto ways = all_walks(rule.steps, (int)(rule.per_n * rule.last + rule.shift), rule.start, rule.inside);
        vector<Num> expected;
        for (ll n = 0; n <= rule.last; n++)
            expected.push_back(to_num(total(ways[rule.per_n * n + rule.shift], [&](const Point &p) { return rule.ends(p, n); })));
        check_rule(rule.text, 0, expected);
    }
    // more than 64 bits, against powers
    vector<Num> powers{1};
    for (int n = 1; n <= 60; n++) powers.push_back(powers.back() * Num(7));
    check_rule("steps=1,0 5*0,1 -1,-1", 0, powers);
}

// Random steps, regions, starts and ends, which use what the table leaves out in many combinations: conditions that follow
// from others, points that are too far away, and those that can't be reached after a length.
void test_random_rules() {
    mt19937 random(9);
    auto pick = [&](int low, int high) { return low + (int)(random() % (unsigned)(high - low + 1)); };
    struct Condition {
        Point factors;
        int least;  // factors * point >= least, or = least for some ends
        bool exact;
        bool holds(const Point &p) const {
            const int value = factors[0] * p[0] + factors[1] * p[1] + factors[2] * p[2];
            return exact ? value == least : value >= least;
        }
    };
    int with_walks = 0;
    for (int round = 0; round < 400; round++) {
        const int dimensions = pick(1, 3), widest = pick(0, 3) ? 1 : 2, longest_step = pick(0, 3) ? 1 : 3;
        auto text_of = [&](const Point &p) {
            string text;
            for (int i = 0; i < dimensions; i++) text += (i ? "," : "") + std::to_string(p[i]);
            return text;
        };
        auto random_point = [&](int most) {
            Point p{};
            for (int i = 0; i < dimensions; i++) p[i] = pick(-most, most);
            return p;
        };
        auto condition_text = [&](const Condition &c) {
            string text;
            for (int i = 0; i < dimensions; i++)
                if (c.factors[i]) text += (c.factors[i] < 0 ? "-" : text.empty() ? "" : "+") + std::to_string(abs(c.factors[i])) + "xyz"[i];
            return text + (c.exact ? "=" : ">=") + std::to_string(c.least);
        };
        string text = "steps=";
        vector<Step> steps;
        for (int count = pick(1, 6); count > 0; count--) {
            steps.push_back({random_point(widest), pick(1, longest_step)});
            text += text_of(steps.back().by) + "@" + std::to_string(steps.back().length) + " ";
        }
        vector<Condition> region, end;
        for (int i = 0; i < dimensions; i++)  // the quadrant or octant, or a part of it
            if (pick(0, 4)) region.push_back({{}, -pick(0, 1), false}), region.back().factors[i] = 1;
        for (int count = max(0, pick(-2, 2)); count > 0; count--)
            if (const Point p = random_point(2); p != Point{}) region.push_back({p, -pick(0, 3), false});
        for (int count = max(0, pick(-1, dimensions)); count > 0; count--) {
            Point p{};
            if (pick(0, 2)) p[pick(0, dimensions - 1)] = pick(0, 1) ? 1 : -1;
            else p = random_point(1);
            if (p != Point{}) end.push_back({p, pick(-2, 2), pick(0, 1) == 1});
        }
        const Point start = pick(0, 2) ? Point{} : random_point(1);
        text += ";region=";
        for (const Condition &c : region) text += condition_text(c) + " ";
        text += ";start=" + text_of(start) + ";end=";
        for (const Condition &c : end) text += condition_text(c) + " ";
        const int per_n = pick(1, 2), shift = pick(0, 2);
        text += ";length=" + std::to_string(per_n) + "n+" + std::to_string(shift);

        const int last = (dimensions == 3 ? 12 : dimensions == 2 ? 24 : 40) / per_n;  // the longest have more than 2^63 walks
        auto inside = [&](const Point &p) { return all_of(region.begin(), region.end(), [&](const Condition &c) { return c.holds(p); }); };
        auto ways = all_walks(steps, per_n * last + shift, start, inside);
        if (!inside(start)) for (auto &level : ways) level.clear();
        vector<Num> expected;
        for (int n = 0; n <= last; n++)
            expected.push_back(to_num(total(ways[per_n * n + shift], [&](const Point &p) {
                return all_of(end.begin(), end.end(), [&](const Condition &c) { return c.holds(p); });
            })));
        with_walks += expected[last] != Num(0);
        check_rule(text, 0, expected);
    }
    CHECK(with_walks > 100);
}

void test_errors() {
    for (const string rule : {"", "region=x>=0", "steps=", "steps=1 1,0", "steps=1,0,0,0", "steps=1;start=1,2", "steps=a", "steps=0*1",
                              "steps=1@0", "steps=1@", "steps=1;region=y>=0", "steps=1;region=x", "steps=1;region=x=0", "steps=1;region=x>=n",
                              "steps=1;region=>=0", "steps=1;end=x==0", "steps=1;end=x!0", "steps=1;length=5", "steps=1;length=x",
                              "steps=1;length=n-1", "steps=1;speed=2", "steps=99999999999999999999"}) {
        bool refused = false;
        try {
            walk_sequence(0, 0, 100, rule);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
    // a table that is too large
    const NativeSequence cubes = walk_sequence(0, 0, 5000, "steps=1,1,1 1,-1,0 -1,0,1 0,1,-1;region=x>=0 y>=0 z>=0");
    check_error([&] { cubes.compute(Num(5000), no_limits); }, "too large");
}

// The kind "walk" in web/data/tables: the largest n in the coefficients, and the rule in the formula
void test_table_rows() {
    const NativeSequence walks = read_table_row("A005566,0,walk,,1000,,\"steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0\"");
    CHECK_EQUAL(*walks.largest, 1000);
    CHECK(!walks.from_oeis);
    for (ll n : {0, 1, 2, 10, 60}) CHECK_EQUAL(walks.compute(Num(n), no_limits).to_string(), term(5566, n).to_string());
    for (const string line : {"A005566,0,walk,,,,steps=1 -1", "A005566,0,walk,,1 2,,steps=1 -1", "A005566,0,walk,Unproven,100,,steps=1 -1",
                              "A005566,0,walk,,100,1 1,steps=1 -1", "A005566,5,walk,,3,,steps=1 -1"}) {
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
    const vector<void (*)()> tests{test_motzkin_columns,
                                   test_above_a_plane,
                                   test_knight_paths,
                                   test_schroeder_paths,
                                   test_closed_walks,
                                   test_quadrant,
                                   test_octant,
                                   test_three_dimensional_catalan,
                                   test_dyck_tuples,
                                   test_order_preserving_maps,
                                   test_colors_of_a_path,
                                   test_marks_in_paths,
                                   test_unicursal_maps,
                                   test_compositions,
                                   test_independent_sets,
                                   test_hamiltonian_paths,
                                   test_strip<0>,
                                   test_strip<1>,
                                   test_strip<2>,
                                   test_strip<3>,
                                   test_strip<4>,
                                   test_strip<5>,
                                   test_walks_in_a_strip,
                                   test_cycles_without_a_path,
                                   test_networks,
                                   test_repeated_visits,
                                   test_trails,
                                   test_spirals,
                                   test_manhattan_walks,
                                   test_linked_walks,
                                   test_rules,
                                   test_random_rules,
                                   test_errors,
                                   test_table_rows};
    return run_part(tests, argc, argv);
}
