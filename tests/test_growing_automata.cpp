// Cellular automata in the plane and in space (polynomial_automata.cpp, automaton_sums.cpp, plane_growth.cpp and
// toothpick_automata.cpp), against slow calculations from their definitions: every cell of every stage, by itself.
// The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_growing_automata [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <iterator>
#include <map>
#include <set>

#include "native_checks.hpp"

namespace {

using Cell = pair<int, int>;
using Cells = vector<Cell>;

const Cells SIDES{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}, CORNERS{{-1, -1}, {-1, 1}, {1, -1}, {1, 1}};
Cells joined(Cells a, const Cells &b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}
const Cells EIGHT = joined(SIDES, CORNERS), HEXAGON = joined(SIDES, {{-1, 1}, {1, -1}});

// a(offset), a(offset + 1), ... from a function of n
void check(int id, ll last, const function<Num(ll n)> &definition) {
    vector<Num> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_all_terms(id, expected);
}

vector<Num> sums_of(const vector<Num> &terms) {
    vector<Num> sums;
    Num sum = 0;
    for (const Num &term : terms) sums.push_back(sum = sum + term);
    return sums;
}
vector<Num> changes_of(const vector<Num> &terms) {  // the first term stays
    vector<Num> changes{terms[0]};
    for (size_t i = 1; i < terms.size(); i++) changes.push_back(terms[i] - terms[i - 1]);
    return changes;
}

// ---- odd rules: a cell is ON if an odd number of cells in its neighborhood were ----

// A cell or an offset as one number. The coordinates are small, and can be negative.
constexpr ll WIDE = 4096;
ll at(ll x, ll y = 0, ll z = 0, ll w = 0) { return x + WIDE * (y + WIDE * (z + WIDE * w)); }

vector<ll> odd_step(const vector<ll> &cells, const vector<ll> &neighborhood) {
    vector<ll> all;
    for (ll cell : cells)
        for (ll offset : neighborhood) all.push_back(cell + offset);
    sort(all.begin(), all.end());
    vector<ll> next;
    for (size_t i = 0, j; i < all.size(); i = j) {
        for (j = i; j < all.size() && all[j] == all[i]; j++) {}
        if ((j - i) % 2) next.push_back(all[i]);
    }
    return next;
}

vector<Num> odd_counts(const vector<ll> &neighborhood, int last) {
    vector<Num> counts;
    vector<ll> cells{0};
    for (int stage = 0; stage <= last; stage++) {
        counts.push_back((ll)cells.size());
        cells = odd_step(cells, neighborhood);
    }
    return counts;
}

vector<ll> block(int dimensions, bool with_middle) {  // of side 3
    vector<ll> offsets;
    const int size = array{1, 3, 9, 27, 81}[dimensions];
    for (int i = 0; i < size; i++) {
        const ll offset = at(i % 3 - 1, i / 3 % 3 - 1, dimensions > 2 ? i / 9 % 3 - 1 : 0, dimensions > 3 ? i / 27 - 1 : 0);
        if (offset != 0 || with_middle) offsets.push_back(offset);
    }
    return offsets;
}

vector<ll> octal_rule(int octal) {  // three rows of three cells, one digit for each
    vector<ll> offsets;
    for (int i = 0; i < 9; i++)
        if (octal >> i & 1) offsets.push_back(at(i % 3, i / 3));
    return offsets;
}

vector<ll> without(vector<ll> offsets, const vector<ll> &missing) {
    for (ll offset : missing) erase(offsets, offset);
    return offsets;
}

void check_count(int id, const vector<ll> &neighborhood, int last) { check_all_terms(id, odd_counts(neighborhood, last)); }

void check_all_ones(int id, const vector<ll> &neighborhood, int last) {  // the stages 2^n - 1
    const vector<Num> counts = odd_counts(neighborhood, (1 << last) - 1);
    check(id, last, [&](ll n) { return counts[(1 << n) - 1]; });
}

const vector<ll> ONE_TO_FIVE{at(-2), at(-1), at(0), at(1), at(2)};
const vector<ll> SIX{at(1, 0), at(-1, 0), at(0, 1), at(0, -1), at(1, -1), at(-1, 1)};
vector<ll> seven() {
    vector<ll> offsets = SIX;
    offsets.push_back(0);
    return offsets;
}

void test_odd_counts() {
    const int last = 140;  // the entries go to about 80
    check_count(160239, block(2, false), last);
    check_count(246035, block(2, true), last);
    check_count(247640, SIX, last);
    check_count(247666, seven(), last);
    check_count(247649, ONE_TO_FIVE, 600);
    check_count(246037, octal_rule(0707), last);
    check_count(246039, octal_rule(0727), last);
    check_count(253104, octal_rule(0577), last);
    // the polynomials in the names of the entries
    check_count(253064, {at(-1), at(0), at(1), at(0, 1)}, last);
    check_count(253065, {at(0), at(1), at(2), at(2, 1), at(2, -1)}, last);
    check_count(253066, {at(-1), at(0), at(1), at(0, -1), at(-1, 1), at(1, 1)}, last);
    check_count(253069, {at(-1), at(0), at(1), at(1, -1), at(-1, 1), at(1, 1)}, last);
    check_count(253071, {at(-1, -1), at(-1), at(0, -1), at(0, 1), at(1, -1), at(1), at(1, 1)}, last);
    check_count(253100, {at(-1, -1), at(-1), at(-1, 1), at(0, -1), at(1), at(1, 1)}, last);
}

void test_odd_counts_without_cells() {
    const vector<ll> all = block(2, true);
    const ll corner = at(-1, 1);
    const int last = 140;
    check_count(255275, without(all, {corner}), last);
    check_count(255277, without(all, {corner, at(0, 1)}), last);
    check_count(255279, without(all, {corner, at(1, 1)}), last);
    check_count(255281, without(all, {corner, at(1, 0)}), last);
    check_count(255283, without(all, {at(1), at(0, 1)}), last);
    check_all_terms(255428, sums_of(odd_counts(without(all, {at(1), at(0, 1)}), last)));
    check_all_ones(255276, without(all, {corner}), 8);
    check_all_ones(255278, without(all, {corner, at(0, 1)}), 8);
    check_all_ones(255280, without(all, {corner, at(1, 1)}), 8);
    check_all_ones(255282, without(all, {corner, at(1, 0)}), 8);
}

void test_odd_rules_at_powers() {
    for (auto [id, octal] : vector<pair<int, int>>{{255299, 0143}, {255444, 0147}, {255447, 0165}, {255449, 0345},
                                                   {255451, 0166}, {255453, 0156}, {255455, 0153}, {255461, 0517},
                                                   {255469, 0157}, {255476, 0173}, {253105, 0577}})
        check_all_ones(id, octal_rule(octal), 8);
}

void test_large_neighborhoods() {
    // A246034: x^4 y^4 + x^4 y^3 + ...
    const Cells exponents{{4, 4}, {4, 3}, {3, 4}, {4, 2}, {2, 4}, {4, 1}, {3, 2}, {2, 3}, {1, 4}, {4, 0}, {2, 2},
                          {0, 4}, {3, 0}, {2, 1}, {1, 2}, {0, 3}, {2, 0}, {0, 2}, {1, 0}, {0, 1}, {0, 0}};
    vector<ll> offsets;
    for (auto [x, y] : exponents) offsets.push_back(at(x, y));
    check_count(246034, offsets, 100);
    check_count(246031, block(3, false), 34);
    check_count(253102, block(3, true), 40);
    check_count(255477, block(4, false), 10);
    check_all_ones(246032, block(3, false), 5);
    check_all_ones(255478, block(4, false), 3);
    check_all_terms(255364, sums_of(odd_counts(block(3, false), 34)));
}

void test_odd_sums() {
    const vector<Num> replicator = odd_counts(block(2, false), 200), five = odd_counts(ONE_TO_FIVE, 1200);
    check_all_terms(245542, sums_of(replicator));
    const vector<Num> sums = sums_of(replicator);
    check(245540, 200, [&](ll n) { return (sums[n] - 1) / 8; });
    check_all_terms(253767, sums_of(odd_counts(seven(), 150)));
    check_all_terms(255654, sums_of(five));
    vector<Num> expected;  // A253085: at the odd numbers whose binary digits have no 00
    for (size_t n = 0; n < five.size(); n++) {
        bool belongs = n % 2;
        for (size_t rest = n; rest > 3; rest /= 2) belongs = belongs && rest % 4 != 0;
        if (belongs) expected.push_back(five[n]);
    }
    check_all_terms(253085, expected);
}

// A275667: a triangle has three neighbors, and is ON if an odd number of them were
void test_triangles() {
    set<array<int, 3>> on{{0, 0, 0}};  // x, y, and does it point down?
    vector<Num> counts;
    for (int stage = 0; stage <= 150; stage++) {
        counts.push_back((ll)on.size());
        map<array<int, 3>, int> seen;
        for (auto [x, y, down] : on) {
            const int sign = down ? 1 : -1;
            for (array<int, 3> cell : vector<array<int, 3>>{{x, y, !down}, {x + sign, y, !down}, {x, y + sign, !down}})
                seen[cell]++;
        }
        on.clear();
        for (auto [cell, count] : seen)
            if (count % 2) on.insert(cell);
    }
    check_all_terms(275667, counts);
}

// A244643 and A244642: the second row of two states, where the new cell is the sum of its four neighbors and of itself two
// stages ago
void test_second_order() {
    const vector<ll> sides{at(1), at(-1), at(0, 1), at(0, -1)};
    vector<ll> cells{0}, before;
    vector<Num> ones{0}, both;
    for (int stage = 0; stage <= 130; stage++) {
        ones.push_back((ll)cells.size());
        both.push_back((ll)(cells.size() + before.size()));
        vector<ll> next = odd_step(cells, sides), sum;
        sort(before.begin(), before.end());
        set_symmetric_difference(next.begin(), next.end(), before.begin(), before.end(), back_inserter(sum));
        before = std::move(cells), cells = std::move(sum);
    }
    check_all_terms(244643, ones);
    check_all_terms(244642, both);
}

// ---- any rule on a grid, cell by cell ----

struct Pattern {
    vector<char> cells;
    int width;
    bool operator()(int row, int column) const { return cells[row * width + column]; }
    ll count(char state) const { return std::count(cells.begin(), cells.end(), state); }
};

// "after" says how a cell changes, from its state and how many neighbors in two groups are ON. All cells far away have the
// same state. Visits the stages 0 to last.
void simulate(const Cells &start, int last, const Cells &first, const Cells &second, const function<bool(int, int, int)> &after,
              const function<void(int stage, const Pattern &, char outside)> &visit) {
    int reach = 1;
    for (auto [down, right] : joined(first, second)) reach = max({reach, abs(down), abs(right)});
    const int margin = reach * (last + 2), width = 2 * margin + 8;
    Pattern now{vector<char>(width * width), width};
    for (auto [row, column] : start) now.cells[(margin + row) * width + margin + column] = 1;
    char outside = 0;
    for (int stage = 0;; stage++) {
        visit(stage, now, outside);
        if (stage == last) return;
        const char new_outside = after(outside, outside * (int)first.size(), outside * (int)second.size());
        Pattern next{vector<char>(width * width, new_outside), width};
        const int edge = max(reach, margin - reach * (stage + 1));
        for (int row = edge; row < width - edge; row++)
            for (int column = edge; column < width - edge; column++) {
                int a = 0, b = 0;
                for (auto [down, right] : first) a += now(row + down, column + right);
                for (auto [down, right] : second) b += now(row + down, column + right);
                next.cells[row * width + column] = after(now(row, column), a, b);
            }
        now = std::move(next), outside = new_outside;
    }
}

vector<Num> populations(const Cells &start, int last, const Cells &first, const Cells &second, const function<bool(int, int, int)> &after) {
    vector<Num> all;
    simulate(start, last, first, second, after, [&](int, const Pattern &p, char) { all.push_back(p.count(1)); });
    return all;
}

const Cells ONE{{0, 0}};

function<bool(int, int, int)> coded(int code) {
    return [code](int own, int a, int) -> bool { return code >> (2 * a + own) & 1; };
}
bool born_with_one(int own, int a, int) { return own || a == 1; }
bool born_with_two(int own, int a, int) { return own || a == 2; }

void test_two_groups() {
    const int last = 110;
    check_all_terms(122108, populations(ONE, last, SIDES, {}, [](int, int a, int) { return a == 1 || a == 2; }));
    check_all_terms(164982, populations(ONE, last, {{-1, -1}, {-1, 1}, {1, 0}}, {{-1, 0}, {1, -1}, {1, 1}},
                                        [](int, int a, int b) { return a == 1 || b == 3; }));
    check_all_terms(165345, populations(ONE, last, SIDES, CORNERS, [](int own, int a, int b) { return own || a == 1 || b == 3; }));
    check_all_terms(189007, populations(ONE, last, {{0, -1}, {0, 1}}, {{-1, 0}, {1, 0}},
                                        [](int, int a, int b) { return a == 1 || b == 1; }));
    check_all_terms(194601, populations(ONE, last, SIDES, CORNERS, [](int, int a, int b) { return a == 1 || b == 1; }));
    check_all_terms(213178, populations(ONE, 70, EIGHT, {}, [](int, int a, int) { return a == 1; }));
    Cells nine = EIGHT;
    nine.push_back({0, 0});
    check_all_terms(164032, populations(ONE, 70, nine, {}, [](int, int a, int) { return a == 1; }));
}

void test_eight_neighbors() {
    const int last = 100;
    check_all_terms(246308, populations(ONE, last, EIGHT, {}, [](int, int a, int) { return a >= 1 && a <= 3; }));
    check_all_terms(246309, populations(ONE, last, EIGHT, {}, [](int, int a, int) { return a == 1 || a == 2 || a == 4; }));
    check_all_terms(246310, populations(ONE, last, EIGHT, {}, [](int, int a, int) { return a == 1 || a == 4; }));
    check_all_terms(246311, populations(ONE, last, EIGHT, {}, [](int, int a, int) { return a == 1 || a == 2; }));
    for (auto [id, sums, code] : {array{253088, 255048, 750}, array{253089, 255601, 510}, array{253090, 255603, 614}}) {
        const vector<Num> counts = populations(ONE, last, EIGHT, {}, coded(code));
        check_all_terms(id, counts);
        check_all_terms(sums, sums_of(counts));
    }
    check_all_terms(254731, populations({{0, 0}, {0, 1}, {1, 0}, {1, 1}}, 130, EIGHT, {}, [](int, int a, int) { return a > 0 && a % 2 == 0; }));
    Cells seven_in_a_row;
    for (int i = 0; i < 7; i++) seven_in_a_row.push_back({0, i});
    check_all_terms(253075, populations(seven_in_a_row, last, EIGHT, {}, coded(175850)));
}

void test_life() {
    Cells start;
    const vector<string> rows{"00000010", "00001011", "00001010", "00001000", "00100000", "10100000"};
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 8; j++)
            if (rows[i][j] == '1') start.push_back({i, j});
    check_all_terms(164936, populations(start, 150, EIGHT, {}, [](int own, int a, int) { return a == 3 || (own && a == 2); }));
    check_all_terms(249668, populations({{0, 0}, {0, 2}, {1, 1}}, 150, EIGHT, {}, [](int own, int a, int) { return own || a == 3; }));
    auto after_an_empty_stage = [](vector<Num> counts) {
        counts.insert(counts.begin(), 0);
        return counts;
    };
    auto odd = [](int own, int a, int) { return own || a % 2; };
    check_all_terms(335796, after_an_empty_stage(populations(ONE, 100, EIGHT, {}, odd)));
    check_all_terms(335794, after_an_empty_stage(populations(ONE, 100, HEXAGON, {}, odd)));
}

void test_blinking_background() {
    vector<Num> even, odd, part;
    simulate(ONE, 141, SIDES, {}, coded(493), [&](int stage, const Pattern &p, char) {
        (stage % 2 ? odd : even).push_back(p.count(stage % 2 ? 0 : 1));
    });
    check_all_terms(246334, even);
    check_all_terms(246335, odd);
    simulate(ONE, 100, SIDES, {}, coded(489), [&](int, const Pattern &p, char outside) { part.push_back((p.count(!outside) - 1) / 4); });
    check_all_terms(253080, part);
}

// The totals after 0, 1, 2, ... stages, where the start is stage 1
vector<Num> growth(const Cells &start, int last, const Cells &neighbors, const function<bool(int, int, int)> &after) {
    vector<Num> all = populations(start, last - 1, neighbors, {}, after);
    all.insert(all.begin(), 0);
    return all;
}

void test_hexagons() {
    const vector<Num> on = growth(ONE, 150, HEXAGON, born_with_one), added = changes_of(on);
    check_all_terms(151723, on);
    check(169779, 140, [&](ll n) { return (on[n + 2] - 1) / 6; });
    check(169780, 140, [&](ll n) { return n ? (on[n] - 1) / 6 + n : Num(0); });
    check(170905, 140, [&](ll n) { return n < 2 ? Num(n) : added[n] / 6 + 1; });
    check(256138, 140, [&](ll n) { return (on[n] - 1) / 3 * 2 + 1; });
    check(256139, 140, [&](ll n) { return n ? added[n + 1] / 3 * 2 : Num(1); });
    const vector<Num> from_two = growth({{0, 0}, {0, 1}}, 150, HEXAGON, born_with_two);
    check_all_terms(338097, from_two);
    check_all_terms(338098, changes_of(from_two));
}

void test_king_and_knight() {
    check_all_terms(151725, growth(ONE, 130, EIGHT, born_with_one));
    check_all_terms(151731, growth({{0, 0}, {0, 1}}, 130, EIGHT, born_with_two));
    check_all_terms(319018, growth(ONE, 70, {{1, 2}, {1, -2}, {-1, 2}, {-1, -2}, {2, 1}, {2, -1}, {-2, 1}, {-2, -1}}, born_with_one));
}

void test_one_or_two() {
    vector<Num> on{0}, groups{0};
    Pattern before{{}, 0};
    simulate(ONE, 100, EIGHT, {}, [](int own, int a, int) { return own || a == 1 || a == 2; }, [&](int, const Pattern &p, char) {
        on.push_back(p.count(1));
        set<Cell> added;
        for (int row = 0; row < p.width; row++)
            for (int column = 0; column < p.width; column++)
                if (p(row, column) && (before.width == 0 || !before(row, column))) added.insert({row, column});
        before = p;
        ll count = 0;
        for (; !added.empty(); count++) {
            vector<Cell> waiting{*added.begin()};
            added.erase(added.begin());
            while (!waiting.empty()) {
                const auto [row, column] = waiting.back();
                waiting.pop_back();
                for (auto [down, right] : EIGHT)
                    if (added.erase({row + down, column + right})) waiting.push_back({row + down, column + right});
            }
        }
        groups.push_back(count);
    });
    const vector<Num> added = changes_of(on);
    check_all_terms(350632, on);
    check_all_terms(350633, added);
    check(350727, 100, [&](ll n) { return (on[n] - 1) / 4; });
    check(350728, 100, [&](ll n) { return added[n] / 4; });
    check_all_terms(350639, groups);
}

// ---- cells in sets ----

template <class Place>
vector<Num> growth_in_sets(set<Place> on, int last, const function<vector<Place>(const Place &)> &neighbors) {  // exactly one
    vector<Num> all{0, (ll)on.size()};
    while ((int)all.size() <= last) {
        map<Place, int> seen;
        for (const Place &place : on)
            for (const Place &other : neighbors(place)) seen[other]++;
        for (const auto &[place, count] : seen)
            if (count == 1) on.insert(place);
        all.push_back((ll)on.size());
    }
    return all;
}

void test_face_centered() {
    using Point = array<int, 3>;
    check_all_terms(151776, growth_in_sets<Point>({{0, 0, 0}}, 26, [](const Point &p) {
        vector<Point> all;
        for (int x = -1; x <= 1; x++)
            for (int y = -1; y <= 1; y++)
                for (int z = -1; z <= 1; z++)
                    if (abs(x) + abs(y) + abs(z) == 2) all.push_back({p[0] + x, p[1] + y, p[2] + z});
        return all;
    }));
}

void test_growing_triangles() {
    using Triangle = array<int, 3>;  // as for A275667
    const function<vector<Triangle>(const Triangle &)> neighbors = [](const Triangle &t) {
        const auto [x, y, down] = t;
        const int sign = down ? 1 : -1;
        return vector<Triangle>{{x, y, !down}, {x + sign, y, !down}, {x, y + sign, !down}};
    };
    const vector<Num> on = growth_in_sets<Triangle>({{0, 0, 0}}, 130, neighbors);
    check_all_terms(161644, on);
    check_all_terms(161645, changes_of(on));
    check(182632, 130, [&](ll n) { return n ? on[n] * 2 + 1 : Num(0); });
    // the three triangles that point up around the corner between (0, 0), (-1, 0) and (0, -1)
    check_all_terms(250300, growth_in_sets<Triangle>({{0, 0, 0}, {-1, 0, 0}, {0, -1, 0}}, 130, neighbors));
}

// A151895, A170896 and A267190, with sets: see plane_growth.cpp for the rules
void test_outer_cells() {
    enum Kind { Considered, Schrandt, All };
    for (Kind kind : {Considered, Schrandt, All}) {
        set<Cell> on{{0, 0}}, considered, latest = on;
        vector<Num> counts{0, 1};
        for (int stage = 2; stage <= 130; stage++) {
            map<Cell, Cell> candidates;  // with the direction from the new cell
            set<Cell> touched;
            for (auto [row, column] : latest)
                for (auto [down, right] : SIDES) {
                    const Cell cell{row + down, column + right};
                    if (on.count(cell)) continue;
                    touched.insert(cell);
                    int next_to = 0;
                    for (auto [d, r] : SIDES) next_to += (int)on.count({cell.first + d, cell.second + r});
                    if (next_to == 1) candidates[cell] = {down, right};
                }
            auto outer_in = [&](const Cell &cell, const auto &cells) {
                const auto [down, right] = candidates.at(cell);
                return cells.count({cell.first + down + right, cell.second + right + down}) ||
                       cells.count({cell.first + down - right, cell.second + right - down});
            };
            map<Cell, Cell> allowed;
            for (const auto &candidate : candidates)
                if (!(kind == Considered ? outer_in(candidate.first, considered) : outer_in(candidate.first, on))) allowed.insert(candidate);
            latest.clear();
            for (const auto &[cell, direction] : allowed)
                if (!outer_in(cell, kind == Schrandt ? allowed : candidates)) latest.insert(cell);
            considered.insert(touched.begin(), touched.end());
            on.insert(latest.begin(), latest.end());
            counts.push_back((ll)on.size());
        }
        const vector<Num> added = changes_of(counts);
        const int id = array{151895, 170896, 267190}[kind];
        check_all_terms(id, counts);
        check(id + 1, 130, [&](ll n) { return added[n]; });
        check(array{266534, 266536, 293392}[kind], 129, [&](ll n) { return (counts[n + 1] - 1) / 4; });
    }
}

// A188343: at even stages, all neighbors of the last cells turn ON. At odd ones, only those next to one of them.
void test_alternating() {
    set<Cell> on{{0, 0}}, latest = on;
    vector<Num> counts{0, 1};
    for (int stage = 2; stage <= 100; stage++) {
        map<Cell, int> seen;
        for (auto [row, column] : latest)
            for (auto [down, right] : EIGHT) seen[{row + down, column + right}]++;
        latest.clear();
        for (auto [cell, count] : seen)
            if (!on.count(cell) && (stage % 2 == 0 || count == 1)) latest.insert(cell);
        on.insert(latest.begin(), latest.end());
        counts.push_back((ll)on.size());
    }
    check_all_terms(188343, counts);
}

// A cell of the Ulam-Warburton automaton turns ON if one of its four neighbors is. The others are poisoned, or surrounded.
void test_never_on() {
    vector<Num> poisoned{0}, surrounded{0};
    simulate(ONE, 129, SIDES, {}, born_with_one, [&](int, const Pattern &p, char) {
        ll two = 0, four = 0;
        for (int row = 1; row < p.width - 1; row++)
            for (int column = 1; column < p.width - 1; column++) {
                if (p(row, column)) continue;
                int count = 0;
                for (auto [down, right] : SIDES) count += p(row + down, column + right);
                two += count >= 2, four += count == 4;
            }
        poisoned.push_back(two), surrounded.push_back(four);
    });
    check_all_terms(264039, poisoned);
    check_all_terms(260490, changes_of(poisoned));
    check_all_terms(264768, surrounded);
    check_all_terms(264769, changes_of(surrounded));
}

void test_oscillators() {
    auto period = [](int side, const function<bool(int, int)> &after) {
        set<Cell> on;
        for (int i = 0; i < side; i++)
            for (int j = 0; j < side; j++) on.insert({i, j});
        map<set<Cell>, int> seen;
        for (int stage = 0;; stage++) {
            const auto [found, is_new] = seen.insert({on, stage});
            if (!is_new) return stage - found->second;
            map<Cell, int> counts;
            for (auto [row, column] : on)
                for (auto [down, right] : EIGHT) counts[{row + down, column + right}]++;
            set<Cell> next;
            for (auto [cell, count] : counts)
                if (after((int)on.count(cell), count)) next.insert(cell);
            on = next;
        }
    };
    check(178699, 12, [&](ll n) { return period(2 * (int)n, [](int own, int a) { return own ? a >= 4 && a <= 7 : a >= 3 && a <= 5; }); });
    check(178880, 17, [&](ll n) { return period((int)n, [](int own, int a) { return own ? a >= 2 && a <= 5 : a >= 4; }); });
}

// ---- toothpicks ----

// Toothpicks with a length of 2, 4 or 6 on a square grid: a new one has its middle at every end that touches no other one.
// Gives how many there are after each stage, and how many points are on them.
pair<vector<Num>, vector<Num>> long_toothpicks(int half, int last) {
    map<Cell, int> touching;  // only ends and middles, because the others never meet a new end
    set<Cell> points;
    Cells ends{{0, 0}};
    vector<Num> counts{0}, covered{0};
    ll count = 0;
    for (int stage = 1; stage <= last; stage++) {
        Cells next;
        for (auto [row, column] : ends) {
            count++;
            for (int i = -half; i <= half; i++) {
                const Cell point = stage % 2 ? Cell{row + i, column} : Cell{row, column + i};
                points.insert(point);
                touching[point]++;
                if (abs(i) == half) next.push_back(point);
            }
        }
        ends.clear();
        for (const Cell &end : next)
            if (touching[end] == 1) ends.push_back(end);
        counts.push_back(count), covered.push_back((ll)points.size());
    }
    return {counts, covered};
}

void test_points_of_toothpicks() {
    const vector<Num> two = long_toothpicks(1, 130).second;
    check(162625, 130, [&](ll n) { return two[n] - two[n - 1]; });
    // these start with 0 points
    check_all_terms(160420, long_toothpicks(2, 110).second);
    check_all_terms(160422, long_toothpicks(3, 110).second);
}

vector<Num> ulam_warburton(int last) { return growth(ONE, last, SIDES, born_with_one); }

void test_toothpicks() {
    const int last = 260;
    const vector<Num> all = long_toothpicks(1, last).first, on = ulam_warburton(131);
    vector<Num> rule_750 = populations(ONE, 130, SIDES, {}, coded(750));  // A169707 has stage 1 first
    rule_750.insert(rule_750.begin(), 0);
    vector<Num> parallel{0};  // those of the odd stages
    for (int n = 1; 2 * n <= last; n++) parallel.push_back(parallel.back() + all[2 * n - 1] - all[2 * n - 2]);
    check_all_terms(139250, all);
    check(160164, 250, [&](ll n) { return all[n] * 2; });
    check(153000, 250, [&](ll n) { return (all[n + 2] - 3) / 4; });
    check(162793, 130, [&](ll n) { return all[2 * n - 1] - all[2 * n - 2]; });
    check(255737, 129, [&](ll n) { return (parallel[n + 1] - 1) / 4; });
    check(288775, 130, [&](ll n) { return parallel[n] - on[n]; });
    check(255166, 130, [&](ll n) { return all[n] * 2 - on[n]; });
    // A187220, the gullwings, are 1 + 2 A139250(n - 1)
    check(187223, 130, [&](ll n) { return n ? on[n] - 1 - all[n - 1] * 2 : Num(0); });
    check(187564, 130, [&](ll n) { return all[n - 1] * 2 + 1 - on[n - 1]; });
    check(390468, 130, [&](ll n) { return (all[n] + on[n]) / 2; });
    check(255263, 130, [&](ll n) { return rule_750[n] - parallel[n]; });
    check(255366, 130, [&](ll n) { return (rule_750[n] + on[n]) / 2; });
}

// A160552: a(0) = 0, a(1) = 1, a(2^i + j) = 2 a(j) + a(j + 1). A151548 is what its rows start with.
void test_branches() {
    vector<ll> branch{0, 1};
    for (ll row = 2; row <= 8192; row *= 2)
        for (ll j = 0; j < row; j++) branch.push_back(2 * branch[j] + (row + j + 1 == 2 * row ? 1 : branch[j + 1]));
    vector<Num> sums{0};
    for (size_t i = 1; i < branch.size(); i++) sums.push_back(sums.back() + branch[i]);
    auto long_row = [&](ll n) { return branch[8192 + n]; };
    check_all_terms(255747, {sums.begin(), sums.begin() + 1000});
    check(255049, 1000, [&](ll n) { return 2 * branch[n]; });
    check(255045, 1000, [&](ll n) { return (branch[n] + 1) / 2; });
    check(255046, 1000, [&](ll n) { return (long_row(n) + 1) / 2; });
    check(246336, 500, [&](ll n) {
        ll sum = 0;
        for (ll k = 0; k <= n; k++) sum += long_row(k);
        return sum;
    });
    vector<Num> twice;
    for (ll n = 0; n < 300; n++) twice.push_back(branch[n]), twice.push_back(branch[n]);
    check_all_terms(266530, sums_of(twice));
    // A153006: x (1 + x) / (1 - x) times the product of 1 + x^(2^k - 1) + 2 x^(2^k)
    vector<Num> series(301);
    series[1] = 1;
    for (int k = 1; k < 10; k++) {
        vector<Num> next = series;
        for (int i = 0; i <= 300; i++) {
            if (i >= (1 << k) - 1) next[i] = next[i] + series[i - (1 << k) + 1];
            if (i >= 1 << k) next[i] = next[i] + series[i - (1 << k)] * 2;
        }
        series = next;
    }
    const vector<Num> summed = sums_of(series);
    check(153006, 300, [&](ll n) { return summed[n] + (n ? summed[n - 1] : Num(0)); });
}

// Pieces on a triangular grid. Places are in a slanted grid with these six directions, one after the other.
const Cells TURNING{{0, 1}, {1, 0}, {1, -1}, {0, -1}, {-1, 0}, {-1, 1}};

vector<Num> e_toothpicks(int last, const vector<int> &start) {
    map<Cell, int> ends;  // how many E have an end there
    vector<pair<Cell, int>> latest;
    for (int direction : start) latest.push_back({{0, 0}, direction});
    vector<Num> counts{0};
    auto ends_of = [](const pair<Cell, int> &e) {
        vector<pair<Cell, int>> all;
        for (int turn : {-1, 0, 1}) {
            const int direction = (e.second + turn + 6) % 6;
            all.push_back({{e.first.first + TURNING[direction].first, e.first.second + TURNING[direction].second}, direction});
        }
        return all;
    };
    for (int stage = 1; stage <= last; stage++) {
        counts.push_back(counts.back() + (ll)latest.size());
        for (const auto &e : latest)
            for (const auto &[place, direction] : ends_of(e)) ends[place]++;
        vector<pair<Cell, int>> next;
        for (const auto &e : latest)
            for (const auto &end : ends_of(e)) {
                bool fits = ends[end.first] == 1;
                for (const auto &[place, direction] : ends_of(end)) fits = fits && !ends.count(place);
                if (fits) next.push_back(end);
            }
        latest = next;
    }
    return counts;
}

void test_pieces() {
    check_all_terms(161328, e_toothpicks(120, {0}));
    const vector<Num> snowflake = e_toothpicks(121, {0, 3});
    check_all_terms(161330, snowflake);
    check(220478, 120, [&](ll n) { return n ? (snowflake[n + 1] - 2) / 6 + n : Num(0); });
    check(211964, 120, [&](ll n) { return n ? ((snowflake[n + 1] - 2) / 6 + n) / 2 : Num(0); });

    // Y-toothpicks: all have ends in the same three directions
    map<Cell, int> touching;
    Cells latest{{0, 0}};
    vector<Num> counts{0};
    for (int stage = 1; stage <= 120; stage++) {
        counts.push_back(counts.back() + (ll)latest.size());
        Cells ends, next;
        for (auto [row, column] : latest) {
            touching[{row, column}]++;
            for (int direction : {0, 2, 4}) {
                ends.push_back({row + TURNING[direction].first, column + TURNING[direction].second});
                touching[ends.back()]++;
            }
        }
        for (const Cell &end : ends)
            if (touching[end] == 1) next.push_back(end);
        latest = next;
    }
    check_all_terms(160120, counts);
    check(253770, 120, [&](ll n) { return counts[n] * 6; });
    check(253771, 120, [&](ll n) { return n ? (counts[n] - counts[n - 1]) * 6 : Num(0); });
}

// A351837: two toothpicks of length 1 at each free end, at right angles, but not to where an old one is
void test_right_angles() {
    map<Cell, int> touching{{{0, 0}, 1}, {{0, 1}, 1}};
    Cells latest{{0, 0}, {0, 1}};
    vector<Num> counts{0, 1};
    for (int stage = 2; stage <= 130; stage++) {
        Cells next;
        for (const Cell &end : latest)
            for (int sign : {-1, 1}) {
                const Cell other = stage % 2 ? Cell{end.first, end.second + sign} : Cell{end.first + sign, end.second};
                if (touching[end] == 1 && !touching.count(other)) next.push_back(other);
            }
        for (const Cell &end : next) touching[end]++;
        counts.push_back(counts.back() + (ll)next.size());
        latest = next;
    }
    check_all_terms(351837, counts);
    check_all_terms(351838, changes_of(counts));
}

// A182840: toothpicks on a net of hexagons. Every end that only one touches gets two more. The points of the net are the
// triangles of A161644, and there is a place for a toothpick between neighbors.
void test_hexagonal_net() {
    using Point = array<int, 3>;
    set<set<Point>> placed{{{0, 0, 0}, {0, 0, 1}}};
    vector<Num> counts{0, 1};
    for (int stage = 2; stage <= 90; stage++) {
        map<Point, int> touching;
        for (const auto &toothpick : placed)
            for (const Point &end : toothpick) touching[end]++;
        for (const auto &[end, count] : touching) {
            if (count != 1) continue;
            const auto [x, y, down] = end;
            const int sign = down ? 1 : -1;
            for (Point other : vector<Point>{{x, y, !down}, {x + sign, y, !down}, {x, y + sign, !down}}) placed.insert({end, other});
        }
        counts.push_back((ll)placed.size());
    }
    check_all_terms(182840, counts);
    check_all_terms(182841, changes_of(counts));
}

// ---- sums ----

ll ones(ll n) { return popcount((uint64_t)n); }
Num powered(ll base, ll exponent) { return Num(big_pow(base, exponent, no_limits)); }

void test_powers_of_ones() {
    const ll last = 300;
    check(102376, last, [](ll n) { return powered(4, ones(n)); });
    check(161343, last, [](ll n) { return powered(7, ones(n)); });
    check(256257, last, [](ll n) { return powered(2, ones(n)) * 6; });
    check(159913, last, [](ll n) { return powered(2, ones(n) + 1) - 1; });
    check(302451, last, [](ll n) { return powered(n, ones(n)); });
    auto over_runs = [](ll n, const vector<ll> &factors) {
        Num product = 1;
        ll run = 0;
        for (; n || run; n /= 2) {
            if (n % 2) run++;
            else product = product * factors[run], run = 0;
        }
        return product;
    };
    check(246028, 600, [&](ll n) { return over_runs(n, {1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89}); });
    check(246029, 600, [&](ll n) { return over_runs(n, {1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29}); });
}

Num sum_to(ll n, ll base, ll from = 0) {  // of base^ones(k) for from <= k < n
    Num sum = 0;
    for (ll k = from; k < n; k++) sum = sum + powered(base, ones(k));
    return sum;
}

void test_sums_of_powers() {
    const ll last = 300;
    const vector<Num> on = ulam_warburton(140);
    check(147562, 140, [&](ll n) { return on[n]; });
    check(116520, last, [](ll n) { return sum_to(n, 4); });
    check(161342, last, [](ll n) { return sum_to(n, 7); });
    check(160428, last, [](ll n) { return sum_to(n, 7) * 8; });
    check(160410, last, [](ll n) { return sum_to(n, 3) * 4; });
    check(160412, last, [](ll n) { return sum_to(n, 3) * 3; });
    check(256256, last, [](ll n) { return sum_to(n, 2) * 6; });
    check(159912, last, [](ll n) { return sum_to(n, 2) * 2 - n; });
    check(160722, last, [](ll n) { return sum_to(n, 2) * 3 - Num(n) * 2; });
    check(267700, last, [](ll n) { return sum_to(n + 1, 2) - n - 1; });
    check(245550, last, [](ll n) { return n ? sum_to(n, 2) - sum_to((n - 1) / 2, 2) * 2 : Num(0); });
    auto wedges = [](ll n) { return n < 2 ? Num(n) : sum_to(n, 3, 1) * 2 / 3 + 1; };
    check(151914, last, [&](ll n) { return wedges(n) * 4; });
    check(151917, last, wedges);
    check(151920, last, [](ll n) { return sum_to(n + 2, 3, 1) / 3; });
    auto half = [&](ll n) { return n ? (on[n] - 1) / 2 + n : Num(0); };
    check(183060, 140, half);
    check(183061, 140, [&](ll n) { return n ? half(n) - half(n - 1) : Num(0); });
    auto half_of_cubes = [](ll n) { return n ? sum_to(n, 5, 1) * 4 / 5 + n : Num(0); };
    check(186410, last, half_of_cubes);
    check(186411, last, [&](ll n) { return n ? half_of_cubes(n) - half_of_cubes(n - 1) : Num(0); });
    vector<Num> at_few_ones;
    for (ll n = 1; n <= 140; n++)
        if (ones(n) <= 2) at_few_ones.push_back(on[n]);
    check_all_terms(255264, at_few_ones);
    auto outward = [](ll n) { return n ? (sum_to(n, 2) * 2 - Num(n) * 2) * 2 + 1 : Num(0); };  // 1 + 4 A267700(n - 1)
    check(160720, last, outward);
    auto outward_y = [](ll n) { return n ? (sum_to(n, 2) - n) * 3 + 1 : Num(0); };
    check(266532, last, outward_y);
    check(266533, last, [&](ll n) { return outward_y(n) - outward_y(n - 1); });
    auto garden = [&](ll n) { return on[n / 2] * 3 + (n % 2 ? on[n] - on[n - 1] : Num(0)); };
    check(323650, 140, garden);
    check(323651, 140, [&](ll n) { return garden(n) - garden(n - 1); });
}

// A160118: at even stages, all neighbors of the last cells turn ON, and at odd ones the cells that have one ON cell at a corner
// and none at a side. A160119 is the same with cubes, where a new one shares only a corner with one.
template <int dimensions>
vector<Num> peninsulas(int last) {
    using Point = array<int, dimensions>;
    vector<Point> around;
    for (int i = 0; i < (dimensions == 2 ? 9 : 27); i++) {
        Point p;
        int zeros = 0;
        for (int d = 0, rest = i; d < dimensions; d++, rest /= 3) p[d] = rest % 3 - 1, zeros += p[d] == 0;
        if (zeros < dimensions) around.push_back(p);
    }
    auto moved = [](Point p, const Point &by) {
        for (int d = 0; d < dimensions; d++) p[d] += by[d];
        return p;
    };
    set<Point> on{Point{}}, latest = on;
    vector<Num> counts{0, 1};
    for (int stage = 2; stage <= last; stage++) {
        set<Point> next;
        for (const Point &cell : latest)
            for (const Point &by : around) {
                const Point other = moved(cell, by);
                if (on.count(other)) continue;
                int corners = 0, others = 0;
                for (const Point &step : around)
                    if (on.count(moved(other, step))) (count(step.begin(), step.end(), 0) ? others : corners)++;
                if (stage % 2 == 0 || (corners == 1 && others == 0)) next.insert(other);
            }
        on.insert(next.begin(), next.end());
        latest = next;
        counts.push_back((ll)on.size());
    }
    return counts;
}

void test_peninsulas() {
    const vector<Num> squares = peninsulas<2>(130);
    check_all_terms(160118, squares);
    check(160415, 130, [&](ll n) { return squares[n] - squares[n - 1]; });
    check(160796, 130, [&](ll n) { return n < 2 ? Num(n) : (squares[n] - 1) * 3 / 4 + 2; });
    check_all_terms(160119, peninsulas<3>(34));
}

// Squares of four cells and of one: every corner that sticks out turns ON the three cells around it. A160414 starts with one
// cell, and A161340 with one cube, with the seven cubes around each corner.
template <int dimensions>
vector<Num> around_corners(int last) {
    using Point = array<int, dimensions>;
    set<Point> on{Point{}};
    vector<Num> counts{0, 1};
    for (int stage = 2; stage <= last; stage++) {
        map<Point, int> corners;  // the corner at the lower end of a cell has its coordinates
        for (const Point &cell : on)
            for (int i = 0; i < 1 << dimensions; i++) {
                Point corner = cell;
                for (int d = 0; d < dimensions; d++) corner[d] += i >> d & 1;
                corners[corner]++;
            }
        for (const auto &[corner, count] : corners)
            if (count == 1)
                for (int i = 0; i < 1 << dimensions; i++) {
                    Point cell = corner;
                    for (int d = 0; d < dimensions; d++) cell[d] -= i >> d & 1;
                    on.insert(cell);
                }
        counts.push_back((ll)on.size());
    }
    return counts;
}

void test_corners() {
    check_all_terms(160414, around_corners<2>(120));
    check_all_terms(161340, around_corners<3>(36));
}

void test_arrays() {
    // by antidiagonals upwards: the row goes down while the column goes up
    auto check_array = [](int id, ll first, const function<Num(ll row, ll column)> &cell) {
        vector<Num> expected;
        for (ll d = 0; d < 30; d++)
            for (ll column = 0; column <= d; column++) expected.push_back(cell(first + d - column, first + column));
        check_all_terms(id, expected);
    };
    auto from_one = [](ll n, ll k) { return k == 1 ? Num(1) : powered(n - 2, ones(k - 1) - 1) * (n - 1); };
    check_array(255740, 1, from_one);
    check_array(255741, 1, [&](ll n, ll k) {
        Num sum = 0;
        for (ll i = 1; i <= k; i++) sum = sum + from_one(n, i);
        return sum;
    });
    check_array(256140, 0, [](ll n, ll k) { return powered(n, ones(k)); });
    check_array(256141, 0, [](ll n, ll k) { return sum_to(k + 1, n); });
    check_array(296612, 0, [](ll n, ll k) {  // the columns start at 1
        ll compositions = n == 0;
        for (ll parts = 1; parts <= n; parts++) {  // binomial(n - 1, parts - 1)
            ll binomial = 1;
            for (ll i = 1; i < parts; i++) binomial = binomial * (n - i) / i;
            compositions += binomial;
        }
        return compositions * (k + 1);
    });
    vector<Num> columns;  // A177990
    for (ll row = 0; row < 40; row++)
        for (ll column = 0; column <= row; column++) columns.push_back(row == column || column % 2);
    check_all_terms(177990, columns);
}

void test_layers() {
    const ll last = 1000;
    auto highest = [](ll n) {
        ll power = 1;
        while (power * 2 <= n) power *= 2;
        return power;
    };
    vector<Num> survivors{0};  // the Josephus problem: every second one of n has to leave
    for (ll n = 1; n <= last; n++) {
        vector<ll> circle(n);
        iota(circle.begin(), circle.end(), 1);
        for (size_t i = 0; circle.size() > 1; i = (i + 1) % circle.size()) {
            i = (i + 1) % circle.size();
            circle.erase(circle.begin() + (ll)i);
            i = (i + circle.size() - 1) % circle.size();
        }
        survivors.push_back(circle[0]);
    }
    const vector<Num> sums = sums_of(survivors);
    check_all_terms(256249, sums);
    check(256250, last, [&](ll n) { return sums[n - 1] * 4 + 1; });
    check(256251, last, [&](ll n) { return n ? survivors[n] * 4 : Num(1); });
    check(266535, last, [&](ll n) { return sums[n] + (n ? sums[n - 1] : Num(0)); });
    // the loops in the entries of A256530 and A256534
    vector<Num> odd{0}, even{0};
    for (ll i = 1; i <= 10; i++)
        for (ll j = 0; j < 1 << (i - 1); j++) {
            const ll side = (1LL << i) - 1, more = 3 * (2 * j) * (2 * j);
            odd.push_back(side * side + more), even.push_back((side + 1) * (side + 1) + more);
        }
    check_all_terms(256530, odd), check_all_terms(256531, changes_of(odd));
    check_all_terms(256534, even), check_all_terms(261695, changes_of(even));
    // A080079, down from a power of 2 to 1 in every block
    vector<Num> missing{0};
    for (ll n = 1; n <= last; n++) missing.push_back(2 * highest(n) - n);
    const vector<Num> triangles = sums_of(missing);
    check(255748, last, [&](ll n) { return triangles[n]; });
    check(256266, last, [&](ll n) { return triangles[n] * 6; });
    check(262617, last, [&](ll n) { return missing[n] * 6; });
    vector<Num> rows{0};  // row n of the wedge has 2n - 1 cells at powers of 2, and otherwise two fewer than the one before
    for (ll n = 1; n <= last; n++) rows.push_back(ones(n) == 1 ? Num(2 * n - 1) : rows.back() - 2);
    const vector<Num> wedge = sums_of(rows);
    check_all_terms(261692, wedge), check_all_terms(261693, rows);
    check(262620, last, [&](ll n) { return wedge[n] * 4 + 1; });
    check(262621, last, [&](ll n) { return n ? rows[n] * 4 : Num(1); });
    // A256263: 0, then rows with 2k - 1 for a power of 2, and 5, 11, 17, ... between those
    vector<Num> canonical{0};
    for (ll length = 1; length <= 512; length *= 2)
        for (ll k = 1; k <= length; k++) canonical.push_back(ones(k) == 1 ? 2 * k - 1 : 6 * (k - highest(k)) - 1);
    const vector<Num> added = sums_of(canonical);
    check_all_terms(256263, canonical), check_all_terms(256264, added);
    check(256260, last, [&](ll n) { return added[n - 1] * 4 + 1; });
    check(256261, last, [&](ll n) { return n ? canonical[n] * 4 : Num(1); });
    check(266510, last, [&](ll n) { return added[(n - 1) / 2] + (n > 1 ? added[n / 2 - 1] : Num(0)); });
}

void test_formulas() {
    // A269696: exactly one of a cell and its four neighbors, at stage 2^n - 1
    Cells five = SIDES;
    five.push_back({0, 0});
    const vector<Num> rule_6 = populations(ONE, 127, five, {}, [](int, int a, int) { return a == 1; });
    check(269696, 7, [&](ll n) { return rule_6[(1 << n) - 1]; });
    vector<Num> jacobsthal{0, 1};
    while (jacobsthal.size() < 80) jacobsthal.push_back(jacobsthal.back() + jacobsthal[jacobsthal.size() - 2] * 2);
    check(253103, 79, [&](ll n) { return jacobsthal[n] * jacobsthal[n] * jacobsthal[n]; });
    // A254460: all boards where every 3 X 3 cells have an odd sum
    check(254460, 4, [](ll n) {
        ll count = 0;
        for (int board = 0; board < 1 << (n * n); board++) {
            bool all_on = true;
            for (int cell = 0; cell < n * n && all_on; cell++) {
                int sum = 0;
                for (int other = 0; other < n * n; other++)
                    if (abs(cell / n - other / n) <= 1 && abs(cell % n - other % n) <= 1) sum += board >> other & 1;
                all_on = sum % 2;
            }
            count += all_on;
        }
        return count;
    });
    check(254460, 24, [](ll n) {  // the free cells, with Gauss
        const ll size = n * n;
        vector<vector<char>> rows(size, vector<char>(size));
        for (ll a = 0; a < size; a++)
            for (ll b = 0; b < size; b++) rows[a][b] = abs(a / n - b / n) <= 1 && abs(a % n - b % n) <= 1;
        ll rank = 0;
        for (ll column = 0; column < size; column++) {
            ll pivot = rank;
            while (pivot < size && !rows[pivot][column]) pivot++;
            if (pivot == size) continue;
            swap(rows[pivot], rows[rank]);
            for (ll row = rank + 1; row < size; row++)
                if (rows[row][column])
                    for (ll k = column; k < size; k++) rows[row][k] ^= rows[rank][k];
            rank++;
        }
        return powered(2, size - rank);
    });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_odd_counts,      test_odd_counts_without_cells, test_odd_rules_at_powers, test_large_neighborhoods,
                                   test_odd_sums,        test_triangles,      test_second_order,    test_two_groups,
                                   test_eight_neighbors, test_life,           test_blinking_background, test_hexagons,
                                   test_king_and_knight, test_one_or_two,     test_face_centered,   test_growing_triangles,
                                   test_outer_cells,     test_alternating,    test_never_on,        test_oscillators,
                                   test_points_of_toothpicks, test_toothpicks, test_branches,       test_pieces,
                                   test_right_angles,    test_hexagonal_net,  test_powers_of_ones,  test_sums_of_powers,
                                   test_peninsulas,      test_corners,        test_arrays,          test_layers,
                                   test_formulas};
    return run_part(tests, argc, argv);
}
