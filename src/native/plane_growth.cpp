// Cellular automata on the square grid and other lattices that are simulated stage by stage, from a few ON cells.

#include <array>
#include <bit>

#include "native/tools.hpp"

namespace {

using Word = uint64_t;
using Offsets = vector<pair<int, int>>;  // (down, right)

const Offsets SIDES{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}, CORNERS{{-1, -1}, {-1, 1}, {1, -1}, {1, 1}};
const Offsets ALL_EIGHT{{-1, 0}, {1, 0}, {0, -1}, {0, 1}, {-1, -1}, {-1, 1}, {1, -1}, {1, 1}};
const Offsets HEXAGON{{-1, 0}, {1, 0}, {0, -1}, {0, 1}, {-1, 1}, {1, -1}};  // the six neighbors in a slanted grid

// ---- any rule for the eight cells around ----

// The next state of a cell, from its own and from how many cells are ON in two groups of its neighbors
struct Rule {
    Offsets first, second;
    bool (*turns_on)(int own, int first, int second);
};

// Runs a rule, 64 cells at a time. The state outside can change too: then the cells here say what is different from it.
class Plane {
public:
    Plane(const Rule &rule, const vector<string> &pattern, ll last, Limits &limits)
        : rule(rule), limits(limits), words(2 * (last / 64) + 7), rows((ll)pattern.size() + 2 * last + 4), cells(rows * words),
          next_cells(rows * words) {
        top = last + 2, bottom = top + (ll)pattern.size() - 1, left = right = words / 2;
        for (size_t i = 0; i < pattern.size(); i++)
            for (size_t j = 0; j < pattern[i].size(); j++)
                if (pattern[i][j] == '1') cells[(top + (ll)i) * words + left] |= Word(1) << (20 + j);
    }

    ll population() const {
        ll sum = 0;
        for (ll row = top; row <= bottom; row++)
            for (ll i = left; i <= right; i++) sum += popcount(cells[row * words + i]);
        return sum;
    }

    void next() {
        const int in_first = (int)rule.first.size(), in_second = (int)rule.second.size();
        const bool after = rule.turns_on(outside, outside * in_first, outside * in_second);
        vector<array<int, 3>> cases;  // when a cell is different from the outside
        for (int own : {0, 1})
            for (int a = 0; a <= in_first; a++)
                for (int b = 0; b <= in_second; b++) {
                    const bool on = outside ? rule.turns_on(!own, in_first - a, in_second - b) : rule.turns_on(own, a, b);
                    if (on != after) cases.push_back({own, a, b});
                }
        outside = after;
        ll new_top = LLONG_MAX, new_bottom = 0, new_left = words, new_right = 0;
        for (ll row = top - 1; row <= bottom + 1; row++)
            for (ll i = left - 1; i <= right + 1; i++) {
                const Word result = new_word(row, i, cases);
                next_cells[row * words + i] = result;
                if (result) {
                    new_top = min(new_top, row), new_bottom = row;
                    new_left = min(new_left, i), new_right = max(new_right, i);
                }
            }
        limits.tick((bottom - top + 3) * (right - left + 3) * 12);
        // the old cells have to be cleared where the next stage won't write over them
        cells.swap(next_cells);
        for (ll row = top; row <= bottom; row++) fill_n(next_cells.begin() + row * words + left, right - left + 1, 0);
        if (new_top == LLONG_MAX) return;  // nothing is left, so the bounds don't matter
        top = new_top, bottom = new_bottom, left = new_left, right = new_right;
    }

    // the ON cells and where they are. The state outside has to be OFF.
    vector<Word> state() const {
        vector<Word> all{(Word)top, (Word)left, (Word)right};
        for (ll row = top; row <= bottom; row++)
            for (ll i = left; i <= right; i++) all.push_back(cells[row * words + i]);
        return all;
    }

private:
    Word new_word(ll row, ll i, const vector<array<int, 3>> &cases) const {
        const Word own = cells[row * words + i];
        const array<Word, 9> first = with_count(rule.first, row, i), second = with_count(rule.second, row, i);
        Word result = 0;
        for (const auto &[state, a, b] : cases) result |= (state ? own : ~own) & first[a] & second[b];
        return result;
    }

    // entry k says which of the 64 cells have k of these neighbors ON
    array<Word, 9> with_count(const Offsets &neighbors, ll row, ll i) const {
        const array<Word, 4> digits = count(neighbors, row, i);
        array<Word, 9> with{};
        for (size_t k = 0; k <= neighbors.size(); k++) {
            with[k] = ~Word(0);
            for (int bit = 0; bit < 4; bit++) with[k] &= k >> bit & 1 ? digits[bit] : ~digits[bit];
        }
        return with;
    }

    // how many of these neighbors are ON, as four binary digits for each of the 64 cells
    array<Word, 4> count(const Offsets &neighbors, ll row, ll i) const {
        array<Word, 4> digits{};
        for (auto [down, along] : neighbors) {
            const Word *line = &cells[(row + down) * words + i];
            Word carry = along == 0 ? *line : along < 0 ? *line << 1 | line[-1] >> 63 : *line >> 1 | line[1] << 63;
            for (Word &digit : digits) {
                const Word both = digit & carry;
                digit ^= carry, carry = both;
            }
        }
        return digits;
    }

    const Rule &rule;
    Limits &limits;
    ll words, rows;
    vector<Word> cells, next_cells;
    ll top, bottom, left, right;  // the rows and words with ON cells
    bool outside = false;
};

// How a sequence comes from the populations p(0), p(1), ... of the stages
struct Reading {
    ll offset, first_stage;  // a(offset) is the first one for this stage
    ll step = 1;             // how many stages from one term to the next
    enum { Count, Sum } kind = Count;
    ll zeros = 0;  // how many terms are 0 at the start, before that
    ll less = 0, divisor = 1;
};

vector<Num> read_populations(const Reading &r, ll n, const function<ll()> &population, const function<void()> &next) {
    vector<Num> all(min(r.zeros, n - r.offset + 1));
    ll stage = 0, sum = 0;
    while ((ll)all.size() < n - r.offset + 1) {
        const ll target = r.first_stage + ((ll)all.size() - r.zeros) * r.step;
        for (;; stage++, next()) {
            const ll own = population();
            if (stage >= r.first_stage || r.kind == Reading::Sum) sum += own;
            if (stage == target) {
                const ll value = r.kind == Reading::Sum ? sum : own;
                all.push_back((value - r.less) / r.divisor);
                stage++;
                if ((ll)all.size() < n - r.offset + 1) next();
                break;
            }
        }
    }
    return all;
}

NativeSequence run(int id, const Rule &rule, const vector<string> &pattern, const Reading &reading, ll last_stage,
                   const string &what) {
    auto list = [=](ll n, Limits &limits) {
        const ll stages = max(0LL, reading.first_stage + (n - reading.offset - reading.zeros) * reading.step);
        Plane plane(rule, pattern, stages, limits);
        return read_populations(reading, n, [&] { return plane.population(); }, [&] { plane.next(); });
    };
    const ll largest = reading.offset + reading.zeros + (last_stage - reading.first_stage) / reading.step;
    return from_list(id, reading.offset, largest, list, "Runs the automaton stage by stage, 64 cells at a time. " + what);
}

// A square of ON cells that becomes an oscillator: how many stages are there until it comes back? Compares each stage with one
// that is moved on after 1, 2, 4, 8, ... more stages (Brent).
Num period_of_square(const Rule &rule, ll side, Limits &limits) {
    const ll room = 2 * side + 64;  // on every side. In practice, the patterns grow by much less than that
    Plane plane(rule, vector<string>(side, string(side, '1')), room, limits);
    vector<Word> compared = plane.state();
    for (ll period = 1, until = 1;; period++) {
        plane.next();
        vector<Word> now = plane.state();
        if (now == compared) return period;
        if ((ll)now[0] < 4) throw EvalError(Failure::NotAvailable, "the pattern doesn't stay small");
        if (period == until) compared = std::move(now), period = 0, until *= 2;
    }
}

// ---- cells that stay ON ----

// Two bits for each cell of a grid
class Marks {
public:
    explicit Marks(ll size): words(size / 32 + 1) {}
    int operator[](ll i) const { return (int)(words[i / 32] >> (i % 32 * 2) & 3); }
    void set(ll i, int value) {
        Word &word = words[i / 32];
        word = (word & ~(Word(3) << (i % 32 * 2))) | Word(value) << (i % 32 * 2);
    }

private:
    vector<Word> words;
};

// Cells that turn ON as soon as exactly "wanted" (1 or 2) neighbors are ON, and stay ON. After each stage, a cell knows how
// many ON neighbors it has, or has the mark DONE: it is ON, or has too many. "neighbors" calls a function for each one.
template <class Neighbors>
class Growth {
public:
    Growth(ll cells, int wanted, const vector<ll> &start, Neighbors neighbors, Limits &limits)
        : marks(cells), wanted(wanted), latest(start), neighbors(std::move(neighbors)), limits(limits) {
        for (ll cell : start) marks.set(cell, DONE);
    }
    void next() {
        vector<ll> reached;
        for (ll cell : latest)
            neighbors(cell, [&](ll other) {
                const int mark = marks[other];
                if (mark == DONE) return;
                marks.set(other, mark == wanted ? DONE : mark + 1);
                if (mark + 1 == wanted) reached.push_back(other);
            });
        limits.tick(8 * (ll)latest.size() + 1);
        latest.clear();
        for (ll cell : reached)
            if (marks[cell] == wanted) latest.push_back(cell), marks.set(cell, DONE);
    }
    const vector<ll> &added() const { return latest; }

private:
    static constexpr int DONE = 3;
    Marks marks;
    int wanted;
    vector<ll> latest;
    Neighbors neighbors;
    Limits &limits;
};

// The cells added at stage 1, 2, ..., last
using Added = vector<ll> (*)(ll last, Limits &limits);

template <class Neighbors>
vector<ll> added_cells(ll last, ll cells, int wanted, const vector<ll> &start, Neighbors neighbors, Limits &limits) {
    if (last < 1) return {};
    Growth growth(cells, wanted, start, neighbors, limits);
    vector<ll> added{(ll)start.size()};
    while ((ll)added.size() < last) growth.next(), added.push_back((ll)growth.added().size());
    return added;
}

// on a grid where every cell has the same neighbors, from cells in one row
vector<ll> grow_on_grid(ll last, const Offsets &offsets, int wanted, int start_cells, Limits &limits) {
    int reach = 1;
    for (auto [down, right] : offsets) reach = max({reach, abs(down), abs(right)});
    const ll radius = reach * max(last, 1LL) + 2, width = 2 * radius + start_cells;
    vector<ll> start, steps;
    for (int i = 0; i < start_cells; i++) start.push_back(radius * width + radius + i);
    for (auto [down, right] : offsets) steps.push_back(down * width + right);
    return added_cells(last, width * (2 * radius + 1), wanted, start,
                       [steps](ll cell, auto visit) {
                           for (ll step : steps) visit(cell + step);
                       },
                       limits);
}

vector<ll> hexagons(ll last, Limits &limits) { return grow_on_grid(last, HEXAGON, 1, 1, limits); }
vector<ll> hexagons_with_two(ll last, Limits &limits) { return grow_on_grid(last, HEXAGON, 2, 2, limits); }
vector<ll> king_moves(ll last, Limits &limits) { return grow_on_grid(last, ALL_EIGHT, 1, 1, limits); }

// A151731, from two cells next to each other in a row. The pattern is the same above and below that row, and on the left and
// right of the line between the two. So this has only a quarter: that row, those below, and the columns on the right.
vector<ll> king_moves_with_two(ll last, Limits &limits) {
    if (last < 1) return {};
    const ll width = last + 3;
    Growth growth(width * width, 2, {0},
                  [=](ll cell, auto visit) {
                      const ll row = cell / width, column = cell % width;
                      auto three_cells = [&](ll in_row) {  // and the mirror image of this cell, if that is next to column 0
                          visit(in_row + column), visit(in_row + column + 1);
                          if (column > 0) visit(in_row + column - 1);
                          else visit(in_row);
                      };
                      three_cells((row + 1) * width);
                      if (row > 0) three_cells((row - 1) * width);
                      if (row == 1) three_cells(0);  // from the mirror image above
                      visit(cell + 1), visit(column > 0 ? cell - 1 : cell);
                  },
                  limits);
    vector<ll> added;
    for (;; growth.next()) {
        ll cells = 0;
        for (ll cell : growth.added()) cells += cell < width ? 2 : 4;
        added.push_back(cells);
        if ((ll)added.size() == last) return added;
    }
}
vector<ll> knight_moves(ll last, Limits &limits) {
    return grow_on_grid(last, {{1, 2}, {1, -2}, {-1, 2}, {-1, -2}, {2, 1}, {2, -1}, {-2, 1}, {-2, -1}}, 1, 1, limits);
}

// A151776, on the points of the cubic lattice with an even sum, each with 12 neighbors: https://oeis.org/A151776
vector<ll> face_centered(ll last, Limits &limits) {
    const ll radius = max(last, 1LL) + 1, width = 2 * radius + 1;
    vector<ll> steps;
    for (ll one : {-1, 1})
        for (ll other : {-1, 1})
            for (auto [a, b] : vector<pair<ll, ll>>{{1, width}, {1, width * width}, {width, width * width}})
                steps.push_back(one * a + other * b);
    return added_cells(last, width * width * width, 1, {width * width * width / 2},
                       [steps](ll cell, auto visit) {
                           for (ll step : steps) visit(cell + step);
                       },
                       limits);
}

// Triangles in rows. Every other one in a row points up. Those next to a triangle are on its left and right, and one below
// if it points up, or above if it points down. The pattern has a vertical axis through the middle of a triangle, so this
// only looks at the cells on the axis, in column 0, and on its right.
vector<ll> grow_on_triangles(ll last, bool around_a_corner, Limits &limits) {
    if (last < 1) return {};
    const ll height = last + 4, width = last + 4 + last % 2;  // even, so that the row and column say what points up
    const ll middle = (height / 2) * width;
    auto points_up = [](ll row, ll column) { return (row + column) % 2 == 0; };
    // Six triangles meet in a corner: three in a row and three below them. These are the first and third of the row, and the
    // middle one below, so they only share that corner. The axis goes through the one below.
    const bool up = points_up(height / 2, 0);
    vector<ll> start{middle};
    if (around_a_corner) start.push_back(up ? middle - width + 1 : middle + width + 1);
    Growth growth(height * width, 1, start,
                  [=](ll cell, auto visit) {
                      const ll row = cell / width, column = cell % width;
                      visit(cell + 1);
                      if (column > 0) visit(cell - 1);
                      if (column == 1) visit(cell - 1);  // the axis also has the mirror image of this one next to it
                      visit(points_up(row, column) ? cell + width : cell - width);
                  },
                  limits);
    vector<ll> added;
    for (;; growth.next()) {
        ll cells = 0;
        for (ll cell : growth.added()) cells += cell % width ? 2 : 1;
        added.push_back(cells);
        if ((ll)added.size() == last) return added;
    }
}
vector<ll> triangles_from_one(ll last, Limits &limits) { return grow_on_triangles(last, false, limits); }
vector<ll> triangles_from_three(ll last, Limits &limits) { return grow_on_triangles(last, true, limits); }

// A151895, A170896 and A267190: cells that were just turned ON try to turn their neighbors ON. A cell is a candidate if only
// one ON cell is next to it, and that is a new one. Its outer cells share only a corner with it, on the side away from that
// new cell. An outer cell stops a candidate if a cell tried to turn it ON before (A151895), or if it is ON (the others). Of
// two candidates where one is an outer cell of the other, that also stops the other one, but in A170896 only if nothing
// stopped the first. The definitions can be read in other ways. This one gives all the published terms.
enum class Outer { WasTried, IsOn, IsOnAndStopped };
vector<ll> with_outer_cells(ll last, Outer rule, Limits &limits) {
    if (last < 1) return {};
    constexpr char ON = 1, TRIED = 2, TOUCHED = 4, TWICE = 8, RIVAL = 16;  // TRIED is for earlier stages
    const char barrier = rule == Outer::WasTried ? TRIED : ON;
    const ll radius = last + 3, width = 2 * radius + 1;
    vector<char> cells(width * width);
    vector<ll> latest{radius * width + radius}, added{1};
    cells[latest[0]] = ON | TRIED;
    struct Candidate {
        ll cell, one, other;  // with its two outer cells
    };
    while ((ll)added.size() < last) {
        vector<Candidate> touched;
        for (ll cell : latest)
            for (ll direction : {1LL, -1LL, width, -width}) {
                const ll q = cell + direction, across = direction == 1 || direction == -1 ? width : 1;
                if (cells[q] & ON) continue;
                if (cells[q] & TOUCHED) cells[q] |= TWICE;
                else cells[q] |= TOUCHED, touched.push_back({q, q + direction + across, q + direction - across});
            }
        vector<Candidate> allowed;
        for (const Candidate &c : touched) {
            if (cells[c.cell] & (TWICE | TRIED)) continue;
            const bool stopped = (cells[c.one] | cells[c.other]) & barrier;
            if (!stopped) allowed.push_back(c);
            if (!stopped || rule != Outer::IsOnAndStopped) cells[c.cell] |= RIVAL;
        }
        latest.clear();
        for (const Candidate &c : allowed)
            if (!((cells[c.one] | cells[c.other]) & RIVAL)) latest.push_back(c.cell);
        for (const Candidate &c : touched) {
            cells[c.cell] &= ~(TOUCHED | TWICE | RIVAL);
            cells[c.cell] |= TRIED;
        }
        for (ll cell : latest) cells[cell] |= ON;
        added.push_back((ll)latest.size());
        limits.tick(20 * (ll)touched.size() + 1);
    }
    return added;
}
vector<ll> considered_once(ll last, Limits &limits) { return with_outer_cells(last, Outer::WasTried, limits); }
vector<ll> schrandt_ulam(ll last, Limits &limits) { return with_outer_cells(last, Outer::IsOnAndStopped, limits); }
vector<ll> all_candidates_count(ll last, Limits &limits) { return with_outer_cells(last, Outer::IsOn, limits); }

// A188343: even stages turn ON all neighbors of the last cells, and odd ones those with one of them: https://oeis.org/A188343
vector<ll> alternating(ll last, Limits &limits) {
    if (last < 1) return {};
    const ll radius = last + 2, width = 2 * radius + 1;
    vector<char> cells(width * width);  // the last cells that are next to it, or 9 if it is ON
    vector<ll> latest{radius * width + radius}, added{1};
    cells[latest[0]] = 9;
    for (ll stage = 2; stage <= last; stage++) {
        vector<ll> touched;
        for (ll cell : latest)
            for (auto [down, right] : ALL_EIGHT) {
                const ll other = cell + down * width + right;
                if (cells[other] == 9) continue;
                if (cells[other]++ == 0) touched.push_back(other);
            }
        limits.tick(10 * (ll)latest.size() + 1);
        latest.clear();
        for (ll cell : touched) {
            const bool turns_on = stage % 2 == 0 || cells[cell] == 1;
            cells[cell] = turns_on ? 9 : 0;
            if (turns_on) latest.push_back(cell);
        }
        added.push_back((ll)latest.size());
    }
    return added;
}

// A350632: cells turn ON if one or two of their eight neighbors are, and stay ON: https://oeis.org/A350632. A cell that has
// more when the first ones turn ON never does. "visit" gets the new cells of each stage, and the width of the grid.
template <class Visit>
void one_or_two_neighbors(ll last, Limits &limits, const Visit &visit) {
    const ll radius = max(last, 1LL) + 2, width = 2 * radius + 1;
    constexpr char DECIDED = 9;
    vector<char> counts(width * width);  // the ON cells next to it
    vector<ll> latest{radius * width + radius};
    counts[latest[0]] = DECIDED;
    for (ll stage = 1; stage <= last; stage++) {
        if (stage > 1) {
            vector<ll> touched;
            for (ll cell : latest)
                for (auto [down, right] : ALL_EIGHT) {
                    const ll other = cell + down * width + right;
                    if (counts[other] == DECIDED) continue;
                    if (counts[other]++ == 0) touched.push_back(other);
                }
            limits.tick(10 * (ll)latest.size());
            latest.clear();
            for (ll cell : touched) {
                if (counts[cell] <= 2) latest.push_back(cell);
                counts[cell] = DECIDED;
            }
        }
        visit(latest, width);
    }
}
vector<ll> one_or_two(ll last, Limits &limits) {
    vector<ll> added;
    one_or_two_neighbors(last, limits, [&](const vector<ll> &latest, ll) { added.push_back((ll)latest.size()); });
    return added;
}

// https://oeis.org/A350639: how many groups of cells next to each other the new ones make, also across corners
vector<ll> new_components(ll last, Limits &limits) {
    vector<ll> components;
    vector<char> marks;
    one_or_two_neighbors(last, limits, [&](const vector<ll> &latest, ll width) {
        marks.resize(width * width);
        for (ll cell : latest) marks[cell] = 1;
        ll count = 0;
        for (ll start : latest) {
            if (!marks[start]) continue;
            count++;
            vector<ll> waiting{start};
            marks[start] = 0;
            while (!waiting.empty()) {
                const ll cell = waiting.back();
                waiting.pop_back();
                for (auto [down, right] : ALL_EIGHT) {
                    const ll other = cell + down * width + right;
                    if (marks[other]) marks[other] = 0, waiting.push_back(other);
                }
            }
        }
        limits.tick(10 * (ll)latest.size());
        components.push_back(count);
    });
    return components;
}

// Cells that never turn ON in the Ulam-Warburton automaton, where a cell turns ON if exactly one of its four neighbors is. A
// cell is poisoned when two or more are: https://oeis.org/A260490, and surrounded when all four are:
// https://oeis.org/A264769. This runs one quadrant with its two boundaries. A cell on a boundary has the mirror image of the
// one next to it on the other side.
vector<ll> never_on(ll last, bool surrounded, Limits &limits) {
    if (last < 1) return {};
    const ll width = last + 3;
    constexpr char ON = 5, POISONED = 8;
    vector<char> counts(width * width);  // the ON cells next to it, with POISONED added
    vector<ll> latest{0}, all;
    counts[0] = ON;
    for (ll stage = 1; stage <= last; stage++) {
        vector<ll> touched;
        for (ll cell : latest) {
            const ll x = cell % width, y = cell / width;
            auto touch = [&](ll other, char times) {
                if (counts[other] == ON) return;
                counts[other] += times;
                touched.push_back(other);
            };
            touch(cell + 1, 1), touch(cell + width, 1);
            if (x > 0) touch(cell - 1, x == 1 ? 2 : 1);
            if (y > 0) touch(cell - width, y == 1 ? 2 : 1);
        }
        limits.tick(8 * (ll)latest.size() + 1);
        sort(touched.begin(), touched.end());
        touched.erase(unique(touched.begin(), touched.end()), touched.end());
        latest.clear();
        ll found = 0;
        for (ll cell : touched) {
            const ll images = (cell % width ? 2 : 1) * (cell / width ? 2 : 1);
            const bool poisoned = counts[cell] & POISONED;
            if (counts[cell] == 1) latest.push_back(cell);
            else if (surrounded ? counts[cell] % POISONED == 4 : !poisoned) found += images;
            if (counts[cell] > 1) counts[cell] |= POISONED;
        }
        all.push_back(found);
        for (ll cell : latest) counts[cell] = ON;
    }
    return all;
}

vector<ll> poisoned_cells(ll last, Limits &limits) { return never_on(last, false, limits); }
vector<ll> surrounded_cells(ll last, Limits &limits) { return never_on(last, true, limits); }

// ---- toothpicks on a grid ----

// The points on the first toothpicks of A139250, which are 2 long: https://oeis.org/A147614
// A new toothpick has its middle at an end that no other toothpick touches, and is at a right angle.
struct Points {
    vector<ll> all, toothpicks;  // after 0, 1, ..., last stages
};
Points toothpick_points(ll last, Limits &limits) {
    const ll radius = last + 3, width = 2 * radius + 1;
    vector<char> touching(width * width);  // the toothpicks that have an end or their middle at a point
    vector<ll> ends{radius * width + radius};  // where the next middles are
    Points points{{0}, {0}};
    ll covered = 0, count = 0;
    for (ll stage = 1; stage <= last; stage++) {
        const ll along = stage % 2 ? 1 : width;
        vector<ll> next;
        for (ll middle : ends)
            for (ll point : {middle, middle - along, middle + along}) {
                if (touching[point] == 0) covered++;
                if (touching[point] < 2) touching[point]++;
                if (point != middle) next.push_back(point);
            }
        count += (ll)ends.size();
        limits.tick(6 * (ll)ends.size());
        ends.clear();
        for (ll point : next)
            if (touching[point] == 1) ends.push_back(point);
        points.all.push_back(covered), points.toothpicks.push_back(count);
    }
    return points;
}

// Points for toothpicks that are 2 + longer: each covers so many more points that no other one does
template <int longer>
vector<Num> covered_points(ll n, Limits &limits) {
    const Points points = toothpick_points(n, limits);
    vector<Num> all;
    for (size_t i = 0; i < points.all.size(); i++) all.push_back(points.all[i] + longer * points.toothpicks[i]);
    return all;
}
vector<Num> new_points(ll n, Limits &limits) {
    const Points points = toothpick_points(n, limits);
    vector<Num> all;
    for (size_t i = 1; i < points.all.size(); i++) all.push_back(points.all[i] - points.all[i - 1]);
    return all;
}

// A182840, toothpicks on the edges of a net of hexagons: https://oeis.org/A182840
// Every end that no other toothpick touches gets two more. The points are cells of a grid where every other one has a
// neighbor above, and the others one below, as for the triangles. Each edge belongs to two points.
vector<ll> hexagonal_net(ll last, Limits &limits) {
    if (last < 1) return {};
    const ll height = 2 * last + 8, width = 2 * height + 1, middle = (height / 2) * width + width / 2;
    vector<char> edges(height * width);  // of each point: 1 to the left, 2 to the right, 4 up or down
    auto other_end = [&](ll point, int edge) {
        return edge == 1 ? point - 1 : edge == 2 ? point + 1 : point % 2 ? point + width : point - width;
    };
    edges[middle] = 2, edges[middle + 1] = 1;
    vector<ll> ends{middle, middle + 1}, added{1};
    while ((ll)added.size() < last) {
        vector<pair<ll, int>> free;  // first find all of them, because two can be next to each other
        for (ll end : ends)
            for (int edge : {1, 2, 4})
                if (!(edges[end] & edge)) free.push_back({end, edge});
        vector<ll> reached;
        ll count = 0;
        for (auto [end, edge] : free) {
            if (edges[end] & edge) continue;  // the other end has added it
            const ll other = other_end(end, edge);
            edges[end] |= (char)edge, edges[other] |= (char)(edge == 4 ? 4 : 3 - edge);
            reached.push_back(other), count++;
        }
        ends.clear();
        for (ll point : reached)
            if (has_single_bit((unsigned)edges[point])) ends.push_back(point);
        added.push_back(count);
        limits.tick(20 * (ll)free.size() + 1);
    }
    return added;
}

// ---- making the entries ----

// a(n) = factor (s(n + stages) - less) / divisor + slope n + plus for the cells s that are ON, or that are new, after so many stages.
// Where no stage has started, it is 0.
struct Scale {
    ll offset = 0, stages = 0;  // n + stages is the stage
    bool is_new = false;
    ll less = 0, factor = 1, divisor = 1, slope = 0, plus = 0;
};

NativeSequence grown(int id, Added added, ll last_stage, const Scale &scale, const string &what) {
    auto list = [=](ll n, Limits &limits) {
        const vector<ll> cells = added(n + scale.stages, limits);
        vector<Num> all;
        ll sum = 0;
        for (ll stage = 1; stage < scale.offset + scale.stages; stage++) sum += cells[stage - 1];
        for (ll k = scale.offset; k <= n; k++) {
            const ll stage = k + scale.stages;
            if (stage < 1) {
                all.push_back(0);
                continue;
            }
            sum += cells[stage - 1];
            const ll value = scale.is_new ? cells[stage - 1] : sum;
            all.push_back((value - scale.less) * scale.factor / scale.divisor + scale.slope * k + scale.plus);
        }
        return all;
    };
    return from_list(id, scale.offset, last_stage - scale.stages, list, what);
}

bool odd_neighbors(int own, int a, int) { return own || a % 2; }
bool life(int own, int a, int) { return a == 3 || (own && a == 2); }

// The code of an outer totalistic rule: the new cell is bit 2 a + own for a neighbors that are ON
template <int code>
bool by_code(int own, int a, int) {
    return code >> (2 * a + own) & 1;
}

}  // namespace

vector<NativeSequence> plane_growth() {
    constexpr ll LAST = 1000;  // up to 2 seconds
    const string counts = "Counts the ON cells.", sums = "Adds up the ON cells of all stages.";
    const Offsets hybrid{{-1, 0}, {-1, 1}, {0, -1}, {0, 1}, {1, -1}, {1, 0}};  // A335794: without two opposite corners
    vector<NativeSequence> all{
        // https://oeis.org/A122108: ON if one or two of its four neighbors were
        run(122108, {SIDES, {}, [](int, int a, int) { return a == 1 || a == 2; }}, {"1"}, {1, 0}, LAST, counts),
        // https://oeis.org/A164982: exactly one of NW, NE and S, or all of N, SW and SE
        run(164982, {{{-1, -1}, {-1, 1}, {1, 0}}, {{-1, 0}, {1, -1}, {1, 1}}, [](int, int a, int b) { return a == 1 || b == 3; }},
            {"1"}, {1, 0}, LAST, counts),
        // https://oeis.org/A165345: it was ON, or one of its sides or three of its corners were
        run(165345, {SIDES, CORNERS, [](int own, int a, int b) { return own || a == 1 || b == 3; }}, {"1"}, {1, 0}, LAST, counts),
        // https://oeis.org/A189007: exactly one of left and right, or exactly one of above and below
        run(189007, {{{0, -1}, {0, 1}}, {{-1, 0}, {1, 0}}, [](int, int a, int b) { return a == 1 || b == 1; }}, {"1"}, {1, 0}, LAST,
            counts),
        // https://oeis.org/A194601: one of its sides, or one of its corners
        run(194601, {SIDES, CORNERS, [](int, int a, int b) { return a == 1 || b == 1; }}, {"1"}, {1, 0}, LAST, counts),
        // https://oeis.org/A246308 and the next three
        run(246308, {ALL_EIGHT, {}, [](int, int a, int) { return a >= 1 && a <= 3; }}, {"1"}, {0, 0}, LAST, counts),
        run(246309, {ALL_EIGHT, {}, [](int, int a, int) { return a == 1 || a == 2 || a == 4; }}, {"1"}, {0, 0}, LAST, counts),
        run(246310, {ALL_EIGHT, {}, [](int, int a, int) { return a == 1 || a == 4; }}, {"1"}, {0, 0}, LAST, counts),
        run(246311, {ALL_EIGHT, {}, [](int, int a, int) { return a == 1 || a == 2; }}, {"1"}, {0, 0}, LAST, counts),
        // https://oeis.org/A253088 to A253090 and their sums
        run(253088, {ALL_EIGHT, {}, by_code<750>}, {"1"}, {0, 0}, LAST, counts),
        run(253089, {ALL_EIGHT, {}, by_code<510>}, {"1"}, {0, 0}, LAST, counts),
        run(253090, {ALL_EIGHT, {}, by_code<614>}, {"1"}, {0, 0}, LAST, counts),
        run(255048, {ALL_EIGHT, {}, by_code<750>}, {"1"}, {0, 0, 1, Reading::Sum}, LAST, sums),
        run(255601, {ALL_EIGHT, {}, by_code<510>}, {"1"}, {0, 0, 1, Reading::Sum}, LAST, sums),
        run(255603, {ALL_EIGHT, {}, by_code<614>}, {"1"}, {0, 0, 1, Reading::Sum}, LAST, sums),
        // https://oeis.org/A253075
        run(253075, {ALL_EIGHT, {}, by_code<175850>}, {"1111111"}, {0, 0}, LAST, counts),
        // https://oeis.org/A164936 and A249668, Life and Life without Death
        run(164936, {ALL_EIGHT, {}, life}, {"00000010", "00001011", "00001010", "00001000", "00100000", "10100000"}, {0, 0},
            2 * LAST, counts),
        run(249668, {ALL_EIGHT, {}, [](int own, int a, int) { return own || a == 3; }}, {"101", "010"}, {0, 0}, 3 * LAST, counts),
        // https://oeis.org/A335794 and A335796: an OFF cell turns ON if an odd number of its neighbors are
        run(335794, {hybrid, {}, odd_neighbors}, {"1"}, {.offset = 0, .first_stage = 0, .zeros = 1}, LAST, counts),
        run(335796, {ALL_EIGHT, {}, odd_neighbors}, {"1"}, {.offset = 0, .first_stage = 0, .zeros = 1}, LAST, counts),
        // https://oeis.org/A246333 and A253079: with Rules 493 and 489, the cells outside are ON in every other stage
        run(246334, {SIDES, {}, by_code<493>}, {"1"}, {0, 0, 2}, LAST, "Counts the ON cells at stage 2n."),
        run(246335, {SIDES, {}, by_code<493>}, {"1"}, {0, 1, 2}, LAST + 1, "Counts the OFF cells at stage 2n + 1."),
        // https://oeis.org/A254731, an even number of neighbors, but not 0. Its term for n = 99 is wrong in the OEIS, see D35
        run(254731, {ALL_EIGHT, {}, [](int, int a, int) { return a > 0 && a % 2 == 0; }}, {"11", "11"}, {0, 0}, LAST, counts),
        // https://oeis.org/A178699 and A178880, squares of ON cells in two automata like Life. The term of A178699 for n = 5 is
        // wrong in the OEIS, see D35
        {178699, 1, 18,
         [](const Num &n, Limits &limits) {
             return period_of_square({ALL_EIGHT, {}, [](int own, int a, int) { return own ? a >= 4 && a <= 7 : a >= 3 && a <= 5; }},
                                     2 * n.small(), limits);
         },
         "Runs the automaton until the same pattern comes back."},
        {178880, 1, 24,
         [](const Num &n, Limits &limits) {
             return period_of_square({ALL_EIGHT, {}, [](int own, int a, int) { return own ? a >= 2 && a <= 5 : a >= 4; }}, n.small(),
                                     limits);
         },
         "Runs the automaton until the same pattern comes back."},
        run(253080, {SIDES, {}, by_code<489>}, {"1"}, {.offset = 0, .first_stage = 0, .less = 1, .divisor = 4}, LAST,
            "Counts the cells that are different from those outside, in one of four parts."),
    };

    const string once = "Runs the automaton stage by stage. As ON cells stay ON, only cells next to the last ones can change. ";
    const vector<NativeSequence> more{
        // https://oeis.org/A151723, hexagons, and parts of it: https://oeis.org/A169780 has the formulas
        grown(151723, hexagons, 5000, {}, once + counts),
        grown(169779, hexagons, 5000, {.stages = 2, .less = 1, .divisor = 6}, once + "Counts one of six parts."),
        grown(169780, hexagons, 5000, {.less = 1, .divisor = 6, .slope = 1}, once + "Counts one of six parts with both boundaries."),
        grown(256138, hexagons, 5000, {.offset = 1, .less = -1, .factor = 2, .divisor = 3}, once + "Counts two of three parts."),
        // https://oeis.org/A151725, all eight neighbors
        grown(151725, king_moves, 4000, {}, once + counts),
        grown(151731, king_moves_with_two, 8200, {}, once + counts),
        grown(338097, hexagons_with_two, 8200, {}, once + counts),
        grown(338098, hexagons_with_two, 8200, {.is_new = true}, once + "Counts the new cells."),
        // https://oeis.org/A319018
        grown(319018, knight_moves, 2500, {}, once + counts),
        grown(151776, face_centered, 200, {}, once + counts),
        // https://oeis.org/A161644, triangles, and A182632, toothpicks on a net of hexagons with the same structure
        grown(161644, triangles_from_one, 16500, {}, once + counts),
        grown(161645, triangles_from_one, 16500, {.is_new = true}, once + "Counts the new cells."),
        grown(182632, triangles_from_one, 16500, {.factor = 2, .plus = 1}, once + "Two toothpicks for each cell, and one more."),
        grown(250300, triangles_from_three, 16500, {}, once + counts),
        // https://oeis.org/A151895, A170896 and A267190, their differences, and one of four parts
        grown(151895, considered_once, 4000, {}, once + counts),
        grown(151896, considered_once, 4000, {.is_new = true}, once + "Counts the new cells."),
        grown(266534, considered_once, 4000, {.stages = 1, .less = 1, .divisor = 4}, once + "Counts one of four parts."),
        grown(170896, schrandt_ulam, 4000, {}, once + counts),
        grown(170897, schrandt_ulam, 4000, {.is_new = true}, once + "Counts the new cells."),
        grown(266536, schrandt_ulam, 4000, {.stages = 1, .less = 1, .divisor = 4}, once + "Counts one of four parts."),
        grown(267190, all_candidates_count, 4000, {}, once + counts),
        grown(267191, all_candidates_count, 4000, {.offset = 1, .is_new = true}, once + "Counts the new cells."),
        grown(293392, all_candidates_count, 4000, {.stages = 1, .less = 1, .divisor = 4}, once + "Counts one of four parts."),
        grown(188343, alternating, 4000, {}, once + counts),
        // https://oeis.org/A350632, its differences, and both for one of four parts
        grown(350632, one_or_two, 4000, {}, once + counts),
        grown(350633, one_or_two, 4000, {.is_new = true}, once + "Counts the new cells."),
        grown(350727, one_or_two, 4000, {.offset = 1, .less = 1, .divisor = 4}, once + "Counts one of four parts."),
        grown(350728, one_or_two, 4000, {.offset = 2, .is_new = true, .divisor = 4}, once + "Counts the new cells in one of four parts."),
        grown(350639, new_components, 4000, {.is_new = true}, once + "Counts the groups of new cells."),
        // https://oeis.org/A264039 and A264768, which add up the others
        grown(264039, poisoned_cells, 10100, {}, once + "Counts the cells where two or more neighbors turned ON."),
        grown(260490, poisoned_cells, 10100, {.is_new = true}, once + "Counts the cells where two or more neighbors turned ON."),
        grown(264768, surrounded_cells, 10100, {}, once + "Counts the OFF cells where all four neighbors turned ON."),
        grown(264769, surrounded_cells, 10100, {.is_new = true}, once + "Counts the OFF cells where all four neighbors turned ON."),
        // https://oeis.org/A256139: two thirds of the new cells of A151724, a multiple of 6 but for the first one, which
        // counts as 1. Adding 1 and rounding down gives both.
        grown(256139, hexagons, 5000, {.stages = 1, .is_new = true, .less = -1, .factor = 2, .divisor = 3}, once + "Takes two of three parts."),
        // https://oeis.org/A170905: a wedge of 60 degrees with both boundaries. Each boundary gets one new cell at every stage.
        from_list(170905, 0, 5000,
                  [](ll n, Limits &limits) {
                      const vector<ll> added = hexagons(n, limits);
                      vector<Num> all{0};
                      for (size_t i = 0; i < added.size(); i++) all.push_back(i ? added[i] / 6 + 1 : 1);
                      return all;
                  },
                  once + "Counts one of six parts of the new cells, with both boundaries."),
        grown(182840, hexagonal_net, 4000, {}, "Adds two toothpicks at every free end, stage by stage, and counts them."),
        grown(182841, hexagonal_net, 4000, {.is_new = true}, "Adds two toothpicks at every free end, stage by stage, and counts the new ones."),
        // https://oeis.org/A160420 and A160422: toothpicks 4 and 6 long have 2 and 4 points of their own more
        from_list(160420, 0, 4000, covered_points<2>, "Places the toothpicks stage by stage, and counts the points on them."),
        from_list(160422, 0, 4000, covered_points<4>, "Places the toothpicks stage by stage, and counts the points on them."),
        from_list(162625, 1, 4000, new_points, "Places the toothpicks stage by stage, and counts the new points on them."),
    };
    all.insert(all.end(), more.begin(), more.end());
    return all;
}
