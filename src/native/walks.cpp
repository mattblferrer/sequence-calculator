// The family WL: walks on a lattice with a given set of steps. One engine reads a rule such as
//
//     steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0        walks with n steps in the first quadrant
//     steps=1 4*0 -1;region=x>=0;end=x=0              4 kinds of level steps, back at height 0
//     steps=2 1@2 -2 -1@2;region=x>=0;end=x=0         paths of knight moves, where some steps have the length 2
//     steps=1 -1 0@2;region=x>=0;end=x=2;length=2n+2
//
// and the rows of WL-1 that it computes are rules for it, in walk_table() in walk_sequences.cpp. The same rules can be rows
// of web/data/tables, with the kind "walk": see read_walk. What each part of a rule means:
//
//     steps=    the steps, in 1, 2 or 3 dimensions. 4*0 is a step that comes in 4 kinds, and 1@2 one that has the length 2
//     region=   what has to hold for each point of the walk, with the coordinates x, y and z: x>=0, y<=x or x+y>2. All of
//               them have to, if there are several. Without it, the walk can go anywhere
//     start=    the first point. Without it, that is the origin
//     end=      the same for the last point only, where = is allowed too, and also n, as in x+y=n
//     length=   how long the walk of a(n) is, such as 2n+1. Without it, n. If all steps have the length 1, this is how many
//
// How it calculates: a table with the number of ways to each point that can be reached with the length 0, 1, 2, ... Before
// that, it makes the table as small as it can:
//   - A condition that no step can break is dropped, such as x >= 0 if no step goes to the left.
//   - So is one that follows from the others. If each step to the left goes down by at most 1, and each one to the right goes
//     up by at least 1, then y >= x, so y >= 0 follows from x >= 0.
//   - Only what the other conditions are about matters. If those are fewer than the dimensions, they are the coordinates of
//     the table. So walks on a cubic lattice above the plane z = 0 only need the height z, where 4 steps don't change it.
// And while it fills the table, it leaves out points that don't matter:
//   - Those that are too far from where the walk has to end. If it ends at 0, that is up to three quarters of them.
//   - Those that are too far from the start in some direction, such as those with x + y > n if no step raises x + y by more
//     than 1. In space, that can be five of six points.
//   - Those that no walk of this length can be at, such as every other point for steps up, down, left and right. See Lattice.
// Numbers that fit into 64 bits are exact. If they could be larger, the table is made modulo many primes.

#include <array>
#include <cmath>
#include <numeric>
#include <optional>
#include <sstream>

#include "native/modular_series.hpp"
#include "native/walks.hpp"

namespace {

constexpr int MOST_DIMENSIONS = 3;
using Point = array<ll, MOST_DIMENSIONS>;

struct Step {
    Point by{};
    ll kinds = 1, length = 1;
};

// factors * point + constant + per_n n, which has to be at least 0, or exactly 0
struct Condition {
    Point factors{};
    ll constant = 0, per_n = 0;
    bool exact = false;
};

struct Walk {
    int dimensions = 0;
    vector<Step> steps;
    Point start{};
    vector<Condition> region, end;
    ll per_n = 1, shift = 0;  // the length for a(n) is per_n n + shift

    ll length(ll n) const { return per_n * n + shift; }
};

ll dot(const Point &a, const Point &b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// ---- reading a rule ----

ll read_whole(const string &text) {
    size_t used = 0;
    ll value = 0;
    try {
        value = stoll(text, &used);
    }
    catch (const exception &) {
        used = 0;
    }
    if (used == 0 || used != text.size() || value > 1000000 || value < -1000000) throw runtime_error("not a small number: " + text);
    return value;
}

vector<string> split(const string &text, char separator) {
    vector<string> parts;
    istringstream items(text);
    for (string item; getline(items, item, separator);)
        if (!item.empty()) parts.push_back(item);
    return parts;
}

Point read_point(const string &text, int &dimensions) {
    const vector<string> numbers = split(text, ',');
    if (numbers.empty() || numbers.size() > MOST_DIMENSIONS) throw runtime_error("a point needs 1 to 3 coordinates: " + text);
    if (dimensions && dimensions != (int)numbers.size()) throw runtime_error("points with different dimensions");
    dimensions = (int)numbers.size();
    Point point{};
    for (size_t i = 0; i < numbers.size(); i++) point[i] = read_whole(numbers[i]);
    return point;
}

Step read_step(string text, int &dimensions) {
    Step step;
    if (const size_t at = text.find('@'); at != string::npos) {
        step.length = read_whole(text.substr(at + 1));
        text.resize(at);
    }
    if (const size_t times = text.find('*'); times != string::npos) {
        step.kinds = read_whole(text.substr(0, times));
        text = text.substr(times + 1);
    }
    if (step.length < 1 || step.length > 100 || step.kinds < 1) throw runtime_error("a step needs a length and a number of kinds from 1 on");
    step.by = read_point(text, dimensions);
    return step;
}

// Adds sign times a sum such as 2x-y+3 or 2n+1 to the condition.
void add_sum(const string &text, ll sign, int dimensions, Condition &condition) {
    size_t i = 0;
    if (text.empty()) throw runtime_error("one side of a condition is empty");
    while (i < text.size()) {
        ll factor = sign;
        if (text[i] == '+' || text[i] == '-') factor = text[i++] == '-' ? -sign : sign;
        else if (i > 0) throw runtime_error("no + or - in " + text);
        const size_t digits = i;
        while (i < text.size() && isdigit((unsigned char)text[i])) i++;
        const bool number = i > digits;
        if (number) factor *= read_whole(text.substr(digits, i - digits));
        if (i < text.size() && text[i] == 'n') condition.per_n += factor, i++;
        else if (i < text.size() && text[i] >= 'x' && text[i] <= 'z') {
            if (text[i] - 'x' >= dimensions) throw runtime_error("the steps have no " + text.substr(i, 1));
            condition.factors[text[i++] - 'x'] += factor;
        }
        else if (number) condition.constant += factor;
        else throw runtime_error("can't read " + text);
    }
}

Condition read_condition(const string &text, int dimensions) {
    const size_t sign = text.find_first_of("<>=");
    if (sign == string::npos) throw runtime_error("no <, > or = in " + text);
    const bool or_equal = text[sign] != '=' && text.compare(sign + 1, 1, "=") == 0;
    const string left = text.substr(0, sign), right = text.substr(sign + (or_equal ? 2 : 1));
    Condition condition;
    const ll direction = text[sign] == '<' ? -1 : 1;  // left - right >= 0, or right - left >= 0
    add_sum(left, direction, dimensions, condition);
    add_sum(right, -direction, dimensions, condition);
    condition.exact = text[sign] == '=';
    if (!condition.exact && !or_equal) condition.constant--;
    return condition;
}

Walk read_walk_rule(const string &text) {
    Walk walk;
    string region, start, end, length;
    for (const string &item : split(text, ';')) {
        const size_t sign = item.find('=');
        const string key = item.substr(0, sign), value = sign == string::npos ? "" : item.substr(sign + 1);
        if (key == "steps")
            for (const string &step : split(value, ' ')) walk.steps.push_back(read_step(step, walk.dimensions));
        else if (key == "region") region = value;
        else if (key == "start") start = value;
        else if (key == "end") end = value;
        else if (key == "length") length = value;
        else throw runtime_error("unknown part of a rule: " + item);
    }
    if (walk.steps.empty()) throw runtime_error("a walk needs steps");
    if (!start.empty()) walk.start = read_point(start, walk.dimensions);
    for (const string &item : split(region, ' ')) {
        walk.region.push_back(read_condition(item, walk.dimensions));
        if (walk.region.back().exact || walk.region.back().per_n) throw runtime_error("a region can't have = or n: " + item);
    }
    for (const string &item : split(end, ' ')) walk.end.push_back(read_condition(item, walk.dimensions));
    if (!length.empty()) {
        Condition sum;
        add_sum(length, 1, 0, sum);
        if (sum.per_n < 1) throw runtime_error("the length has to grow with n");
        walk.per_n = sum.per_n;
        walk.shift = sum.constant;
    }
    return walk;
}

// ---- making it smaller ----

// Does it hold at the start, and can no step break it?
bool always_holds(const Walk &walk, const Condition &c) {
    return dot(c.factors, walk.start) + c.constant >= 0 &&
           all_of(walk.steps.begin(), walk.steps.end(), [&](const Step &s) { return dot(c.factors, s.by) >= 0; });
}

// Is the condition a sum of others, up to 3 times each, and of one that always holds? Then it follows from them.
bool follows_from(const Walk &walk, const Condition &c, const vector<Condition> &others, size_t next = 0) {
    static constexpr int MOST_TIMES = 3;
    if (next == others.size()) return always_holds(walk, c);
    Condition rest = c;
    for (int times = 0; times <= MOST_TIMES; times++) {
        if (follows_from(walk, rest, others, next + 1)) return true;
        for (int i = 0; i < MOST_DIMENSIONS; i++) rest.factors[i] -= others[next].factors[i];
        rest.constant -= others[next].constant;
    }
    return false;
}

void drop_harmless(Walk &walk) {
    erase_if(walk.region, [&](const Condition &c) { return always_holds(walk, c); });
    static constexpr size_t MOST_CONDITIONS = 6;  // for more, trying all sums would take long
    if (walk.region.size() > MOST_CONDITIONS) return;
    for (size_t i = walk.region.size(); i-- > 0;) {
        vector<Condition> others = walk.region;
        others.erase(others.begin() + (ptrdiff_t)i);
        if (follows_from(walk, walk.region[i], others)) walk.region = others;
    }
}

ll minor_of(const Point &a, const Point &b, int i, int j) { return a[i] * b[j] - a[j] * b[i]; }

// Writes the vector g with the one or two independent vectors in "basis": bottom g = the sum of top[i] basis[i], with
// bottom > 0. False if that isn't possible.
bool combine(const Point &g, const vector<Point> &basis, Point &top, ll &bottom) {
    top = {};
    bottom = 0;
    if (g == Point{}) {
        bottom = 1;
        return true;
    }
    if (basis.size() == 1) {
        for (int i = 0; i < MOST_DIMENSIONS && !bottom; i++)
            if (basis[0][i]) bottom = basis[0][i], top[0] = g[i];
    }
    else if (basis.size() == 2) {  // Cramer's rule, with two coordinates for which the determinant isn't 0
        for (int i = 0; i < MOST_DIMENSIONS && !bottom; i++)
            for (int j = i + 1; j < MOST_DIMENSIONS && !bottom; j++)
                if ((bottom = minor_of(basis[0], basis[1], i, j))) {
                    top[0] = minor_of(g, basis[1], i, j);
                    top[1] = minor_of(basis[0], g, i, j);
                }
    }
    if (bottom < 0) {
        bottom = -bottom;
        for (ll &t : top) t = -t;
    }
    for (int i = 0; i < MOST_DIMENSIONS && bottom; i++) {
        ll sum = 0;
        for (size_t k = 0; k < basis.size(); k++) sum += top[k] * basis[k][i];
        if (sum != bottom * g[i]) return false;
    }
    return bottom != 0;
}

// Uses what the conditions are about as the coordinates, if that is fewer than there are now.
void use_fewer_coordinates(Walk &walk) {
    vector<Point> basis;
    vector<Condition *> all;
    for (Condition &c : walk.region) all.push_back(&c);
    for (Condition &c : walk.end) all.push_back(&c);
    Point top;
    ll bottom;
    for (const Condition *c : all) {
        if (combine(c->factors, basis, top, bottom)) continue;
        basis.push_back(c->factors);
        if ((int)basis.size() >= walk.dimensions) return;
    }
    for (Condition *c : all) {
        combine(c->factors, basis, top, bottom);
        c->factors = top;
        c->constant *= bottom;
        c->per_n *= bottom;
    }
    auto project = [&](const Point &p) {
        Point result{};
        for (size_t i = 0; i < basis.size(); i++) result[i] = dot(basis[i], p);
        return result;
    };
    walk.start = project(walk.start);
    for (Step &step : walk.steps) step.by = project(step.by);
    walk.dimensions = max(1, (int)basis.size());
}

void join_equal_steps(Walk &walk) {
    vector<Step> joined;
    for (const Step &step : walk.steps) {
        auto same = find_if(joined.begin(), joined.end(),
                            [&](const Step &s) { return s.by == step.by && s.length == step.length; });
        if (same == joined.end()) joined.push_back(step);
        else same->kinds += step.kinds;
    }
    walk.steps = joined;
}

// ---- where a walk can be after a given length ----

ll divide_down(ll a, ll b) {
    if (b == 1) return a;
    return a >= 0 ? a / b : -((-a + b - 1) / b);  // floor(a / b), for b > 0
}

// The sums of multiples of the vectors (length, x, y, z) of all steps. A walk can only be at a point if the vector from its
// start to there is one of them. For steps up, down, left and right, these are the ones where length + x + y is even.
class Lattice {
public:
    explicit Lattice(const Walk &walk): start(walk.start), row(walk.dimensions - 1) {
        vector<Vector> left;
        for (const Step &step : walk.steps) left.push_back({step.length, step.by[0], step.by[1], step.by[2]});
        for (size_t i = 0; i < basis.size(); i++) {  // Euclid's algorithm, until only one vector has a coordinate i that isn't 0
            for (Vector &v : left) {
                while (v[i]) {
                    subtract(basis[i], v, basis[i][i] / v[i]);
                    swap(basis[i], v);
                }
            }
            if (basis[i][i] < 0)
                for (ll &x : basis[i]) x = -x;
        }
        static constexpr ll LONGEST_PERIOD = 12;
        while (period <= LONGEST_PERIOD && !contains({period, 0, 0, 0})) period++;
        if (period > LONGEST_PERIOD) {  // not worth it: use all points
            period = 1;
            return;
        }
        if (const ll distance = basis[(size_t)row + 1][(size_t)row + 1]) apart = distance;
        uses_all = true;
        for (size_t i = 0; i <= (size_t)row + 1; i++) uses_all &= basis[i][i] == 1;
    }

    ll apart = 1;   // the points of a row that can be reached have this distance
    ll period = 1;  // for a length that is larger by this, the same points can be reached, if they are in the region

    // For the row of p, where only the last coordinate changes: the remainder of that modulo "apart", for the points that a
    // walk of this length can be at. Nothing if there are none.
    optional<ll> remainder(ll length, const Point &p) const {
        if (uses_all) return 0;
        Vector v{length, p[0] - start[0], p[1] - start[1], p[2] - start[2]};
        v[(size_t)row + 1] = -start[(size_t)row];
        for (size_t i = 0; i <= (size_t)row; i++) {
            if (v[i] == 0) continue;
            if (basis[i][i] == 0 || v[i] % basis[i][i]) return nullopt;
            subtract(v, basis[i], v[i] / basis[i][i]);
        }
        const ll x = -v[(size_t)row + 1];
        return x - divide_down(x, apart) * apart;
    }

private:
    using Vector = array<ll, MOST_DIMENSIONS + 1>;
    array<Vector, MOST_DIMENSIONS + 1> basis{};  // the first i coordinates of basis[i] are 0
    Point start;
    int row;
    bool uses_all = true;  // also points that can't be reached, or there are none

    bool contains(Vector v) const {
        for (size_t i = 0; i < v.size(); i++) {
            if (v[i] == 0) continue;
            if (basis[i][i] == 0 || v[i] % basis[i][i]) return false;
            subtract(v, basis[i], v[i] / basis[i][i]);
        }
        return true;
    }

    static void subtract(Vector &from, const Vector &v, ll times) {
        for (size_t i = 0; i < v.size(); i++) from[i] -= times * v[i];
    }
};

// Takes the coordinate as the last one where the points of a row are closest to each other. The rows are then as long as
// possible, and there are fewer of them.
void use_long_rows(Walk &walk) {
    const size_t last = (size_t)walk.dimensions - 1;
    auto exchange = [&](size_t i) {
        swap(walk.start[i], walk.start[last]);
        for (Step &step : walk.steps) swap(step.by[i], step.by[last]);
        for (Condition &c : walk.region) swap(c.factors[i], c.factors[last]);
        for (Condition &c : walk.end) swap(c.factors[i], c.factors[last]);
    };
    size_t best = last;
    ll least = Lattice(walk).apart;
    for (size_t i = 0; i < last; i++) {
        exchange(i);
        if (const ll apart = Lattice(walk).apart; apart < least) least = apart, best = i;
        exchange(i);
    }
    exchange(best);
}

// ---- the table ----

struct Range {
    ll low, high;  // both included
    bool empty() const { return low > high; }
};

// Leaves the values v of a coordinate for which factor v + rest is at least 0, or exactly 0
void narrow(Range &range, ll factor, ll rest, bool exact) {
    if (factor < 0) {
        if (exact) factor = -factor, rest = -rest;
        else {
            range.high = min(range.high, divide_down(rest, -factor));
            return;
        }
    }
    if (factor == 0) {
        if (exact ? rest != 0 : rest < 0) range = {0, -1};
        return;
    }
    const ll low = -divide_down(rest, factor);  // the least v with factor v >= -rest
    range.low = max(range.low, low);
    if (exact) range.high = min(range.high, low * factor == -rest ? low : low - 1);
}

// Whole numbers modulo 2^64, where the results are known to be smaller
struct Exact {
    using Value = ull;
    // to = the sum of the rows
    static void set_to_sum(ull *to, const ull *const *rows, size_t row_count, ll count) {
        fill(to, to + count, 0);
        for (size_t i = 0; i < row_count; i++) add_multiple(to, rows[i], count, 1);
    }
    static void add_multiple(ull *to, const ull *from, ll count, ll kinds) {
        for (ll i = 0; i < count; i++) to[i] += from[i] * (ull)kinds;
    }
    static ull sum(const ull *row, ll count) { return accumulate(row, row + count, 0ULL); }
    static ull add(ull a, ull b) { return a + b; }
    static ull one() { return 1; }
};

struct Modular {
    using Value = Residue;
    const Field &f;
    void set_to_sum(Residue *to, const Residue *const *rows, size_t row_count, ll count) const {
        sum_of_rows(to, rows, row_count, (size_t)count, f.p);
    }
    void add_multiple(Residue *to, const Residue *from, ll count, ll kinds) const {
        const Residue factor = f.from(kinds);
        for (ll i = 0; i < count; i++) to[i] = f.add(to[i], f.mul(from[i], factor));
    }
    Residue sum(const Residue *row, ll count) const { return (Residue)(sum_of_numbers(row, (size_t)count) % f.p); }
    Residue add(Residue a, Residue b) const { return f.add(a, b); }
    Residue one() const { return f.one(); }
};

// The numbers of ways to all points, for the last few lengths. A row has the points that only differ in the last coordinate,
// so that rows are long. Around all points, there is a border as wide as the longest step, where the numbers stay 0. So a
// step can be used for a whole row, also if it comes from outside for some of its points.
//
// Nothing has to be cleared: a place is only ever used for one point, and one that is outside the region or too far away
// for a length has never had another number than 0.
class Table {
public:
    Table(const Walk &walk, ll longest): walk(walk), row(walk.dimensions - 1), longest(longest), lattice(walk), region(walk.region) {
        for (const Step &step : walk.steps) {
            most_length = max(most_length, step.length);
            for (int i = 0; i < MOST_DIMENSIONS; i++) border[i] = max(border[i], abs(step.by[i]));
        }
        for (int i = 0; i < MOST_DIMENSIONS; i++) {
            Point axis{};
            axis[i] = 1;
            up[i] = most_growth(axis);
            axis[i] = -1;
            down[i] = most_growth(axis);

            box[i] = end[i] = {-LLONG_MAX, LLONG_MAX};
            for (const Condition &c : region)  // those about this coordinate only
                if (about_one_coordinate(c, i)) narrow(box[i], c.factors[i], c.constant, false);
            erase_if(region, [&](const Condition &c) { return about_one_coordinate(c, i); });
            for (const Condition &c : walk.end)
                if (about_one_coordinate(c, i) && c.per_n == 0) narrow(end[i], c.factors[i], c.constant, c.exact);
            Range all{LLONG_MAX, -LLONG_MAX};
            for (ll length = 0; length <= longest; length++)
                if (const Range range = reachable(i, length); !range.empty())
                    all = {min(all.low, range.low), max(all.high, range.high)};
            box[i] = all;
            empty |= all.empty();
        }
        if (empty) return;
        find_directions();
        // So many lengths are kept that a place always stands for the same point: see Lattice::period
        kept = (most_length / lattice.period + 1) * lattice.period;
        cells = 1;
        for (int i = 0; i < MOST_DIMENSIONS; i++) {
            size[i] = (box[i].high - box[i].low + 2 * border[i]) / (i == row ? lattice.apart : 1) + 1;
            if (size[i] > MOST_CELLS / kept / cells)
                throw EvalError(Failure::TooLarge, "the table of all points that the walk can reach is too large");
            cells *= size[i];
        }
        plan_rows();
    }

    // a(first), ..., a(last)
    template <class Numbers>
    vector<typename Numbers::Value> count(const Numbers &numbers, ll first, ll last, Limits &limits) const {
        using Value = typename Numbers::Value;
        vector<Value> result;
        if (empty || !inside(walk.start)) return vector<Value>((size_t)(last - first + 1));
        vector<vector<Value>> levels((size_t)kept, vector<Value>((size_t)cells));  // the last few lengths, by length % kept
        levels[0][(size_t)index(walk.start)] = numbers.one();
        ll n = first;
        for (ll length = 0;; length++) {
            const bool counts = n <= last && walk.length(n) == length;
            Value sum = length ? 0 : numbers.one();
            if (length) sum = fill_level(numbers, levels, length, counts && walk.end.empty(), limits);
            if (counts) {
                result.push_back(walk.end.empty() ? sum : total(numbers, levels[(size_t)(length % kept)], length, n));
                n++;
            }
            if (n > last) return result;
        }
    }

private:
    static constexpr ll MOST_CELLS = 100000000, MOST_PLANNED = 8000000;
    const Walk &walk;
    const int row;  // the last coordinate that is used
    const ll longest;
    const Lattice lattice;
    vector<Condition> region;  // the conditions that "box" doesn't have
    bool empty = false;
    ll most_length = 1, kept = 1, cells = 0;
    Point down{}, up{};  // how far a coordinate can go down and up for each unit of length
    Point border{}, size{};
    array<Range, MOST_DIMENSIONS> box, end;  // for all points, and for the last one

    // factors * point grows by at most "most" for each unit of length
    struct Direction {
        Point factors;
        ll most;
    };
    vector<Direction> directions;

    // Never below 0. So what is too far after some length was too far before, and its place in the table is still 0.
    ll most_growth(const Point &factors) const {
        ll most = 0;
        for (const Step &step : walk.steps) most = max(most, -divide_down(-dot(factors, step.by), step.length));
        return most;
    }

    // Those with factors -1, 0 and 1 that say more than their parts do
    void find_directions() {
        for (int code = 0; code < 27; code++) {
            Point factors{};
            for (int i = 0, rest = code; i < MOST_DIMENSIONS; i++, rest /= 3) factors[i] = rest % 3 - 1;
            const ll most = most_growth(factors);
            bool useful = std::count(factors.begin(), factors.end(), 0) <= 1;
            for (int i = walk.dimensions; i < MOST_DIMENSIONS; i++) useful &= factors[i] == 0;
            for (int part = 1; part < 7 && useful; part++) {  // two parts with different coordinates
                Point first{}, second{};
                for (int i = 0; i < MOST_DIMENSIONS; i++) (part >> i & 1 ? first : second)[i] = factors[i];
                if (first != Point{} && second != Point{}) useful = most < most_growth(first) + most_growth(second);
            }
            if (useful) directions.push_back({factors, most});
        }
    }

    static bool about_one_coordinate(const Condition &c, int i) {
        for (int j = 0; j < MOST_DIMENSIONS; j++)
            if (j != i && c.factors[j]) return false;
        return c.factors[i] != 0;
    }

    // The values of a coordinate after this length. From there, the walk must still be able to get to its end.
    Range reachable(int i, ll length) const {
        Range range{max(box[i].low, walk.start[i] - down[i] * length), min(box[i].high, walk.start[i] + up[i] * length)};
        if (end[i].low != -LLONG_MAX) range.low = max(range.low, end[i].low - up[i] * (longest - length));
        if (end[i].high != LLONG_MAX) range.high = min(range.high, end[i].high + down[i] * (longest - length));
        return range;
    }

    bool inside(const Point &p) const {
        for (int i = 0; i < MOST_DIMENSIONS; i++)
            if (p[i] < box[i].low || p[i] > box[i].high) return false;
        return all_of(region.begin(), region.end(), [&](const Condition &c) { return dot(c.factors, p) + c.constant >= 0; });
    }

    ll from_border(const Point &p, int i) const { return p[i] - box[i].low + border[i]; }

    ll index(const Point &p) const {
        ll at = 0;
        for (int i = 0; i < MOST_DIMENSIONS; i++) at = at * size[i] + from_border(p, i) / (i == row ? lattice.apart : 1);
        return at;
    }

    // Calls visit(p, count) for each row with points that belong to the table. All conditions together leave one range of
    // the row, with so many points that can be reached, from p on.
    template <class Visit> void for_each_row(ll length, const vector<Condition> &conditions, ll n, Visit visit) const {
        array<Range, MOST_DIMENSIONS> reach;
        for (int i = 0; i < MOST_DIMENSIONS; i++) reach[i] = reachable(i, length);
        Point p = walk.start;
        for (p[0] = reach[0].low; p[0] <= (row > 0 ? reach[0].high : reach[0].low); p[0]++)
            for (p[1] = reach[1].low; p[1] <= (row > 1 ? reach[1].high : reach[1].low); p[1]++) {
                p[row] = 0;
                if (const optional<ll> remainder = lattice.remainder(length, p)) {
                    Range range = reach[row];
                    for (const Condition &c : conditions)
                        narrow(range, c.factors[row], dot(c.factors, p) + c.constant + c.per_n * n, c.exact);
                    for (const Direction &d : directions)
                        narrow(range, -d.factors[row], dot(d.factors, walk.start) + d.most * length - dot(d.factors, p), false);
                    if (!range.empty()) {
                        p[row] = *remainder - divide_down(*remainder - range.low, lattice.apart) * lattice.apart;
                        if (p[row] <= range.high) visit(p, (range.high - p[row]) / lattice.apart + 1);
                    }
                }
                if (row < 2) p[row] = reach[row].low;
            }
    }

    // A part of the table to calculate. "first" is its place, and "side" what is left of its distance from the border.
    struct Row {
        uint32_t first, count, side;
    };
    vector<vector<Row>> plan;  // for each length, because all primes need the same rows. Empty if that would be too many

    vector<Row> rows_for(ll length) const {
        vector<Row> rows;
        for_each_row(length, region, 0, [&](const Point &p, ll count) {
            rows.push_back({(uint32_t)index(p), (uint32_t)count, (uint32_t)(from_border(p, row) % lattice.apart)});
        });
        return rows;
    }

    void plan_rows() {
        ll planned = 0;
        for (ll length = 0; length <= longest; length++) {
            plan.push_back(rows_for(length));
            planned += (ll)plan.back().size();
            if (planned <= MOST_PLANNED) continue;
            plan.clear();
            return;
        }
    }

    // Calculates the numbers for one length from those for smaller ones. Returns their sum, if it is wanted.
    template <class Numbers, class Levels>
    typename Numbers::Value fill_level(const Numbers &numbers, Levels &levels, ll length, bool with_sum, Limits &limits) const {
        using Value = typename Numbers::Value;
        struct Source {
            const Value *level;
            vector<ll> back;  // for each "side": how far before a place the one is where the step comes from
            ll kinds;
        };
        vector<Source> once, often;
        for (const Step &step : walk.steps) {
            if (step.length > length) continue;
            ll rows = 0;
            for (int i = 0; i < row; i++) rows = rows * size[i] + step.by[i];
            Source source{levels[(size_t)((length - step.length) % kept)].data(), {}, step.kinds};
            for (ll side = 0; side < lattice.apart; side++)
                source.back.push_back(rows * size[row] - divide_down(side - step.by[row], lattice.apart));
            (step.kinds == 1 ? once : often).push_back(source);
        }
        Value *to = levels[(size_t)(length % kept)].data();
        vector<const Value *> from(once.size());
        Value sum = 0;
        ll work = 0;
        const vector<Row> own = plan.empty() ? rows_for(length) : vector<Row>{};
        for (const auto &[first, count, side] : plan.empty() ? own : plan[(size_t)length]) {
            for (size_t i = 0; i < once.size(); i++) from[i] = once[i].level + ((ll)first - once[i].back[side]);
            numbers.set_to_sum(to + first, from.data(), from.size(), count);
            for (const Source &source : often)
                numbers.add_multiple(to + first, source.level + ((ll)first - source.back[side]), count, source.kinds);
            if (with_sum) sum = numbers.add(sum, numbers.sum(to + first, count));
            work += 1 + (ll)walk.steps.size() * (1 + count / 8);
        }
        limits.tick(1 + work);
        return sum;
    }

    // the sum over the points where the walk may end
    template <class Numbers, class Level>
    auto total(const Numbers &numbers, const Level &level, ll length, ll n) const {
        typename Numbers::Value sum = 0;
        vector<Condition> conditions = region;
        conditions.insert(conditions.end(), walk.end.begin(), walk.end.end());
        for_each_row(length, conditions, n, [&](const Point &p, ll count) {
            sum = numbers.add(sum, numbers.sum(level.data() + index(p), count));
        });
        return sum;
    }
};

vector<Num> count_walks(const Walk &walk, ll first, ll last, Limits &limits) {
    const ll longest = walk.length(last);
    const Table table(walk, longest);
    double kinds = 0;
    for (const Step &step : walk.steps) kinds += (double)step.kinds;
    // At most kinds^length walks, if no step is shorter than 1. Below 2^63, they are exact with 64 bits.
    if ((double)longest * log2(kinds) < 63) {
        vector<Num> result;
        for (ull x : table.count(Exact{}, first, last, limits)) result.push_back(Num((ll)x));
        return result;
    }
    const auto remainders = [&](const Field &f) { return table.count(Modular{f}, first, last, limits); };
    vector<Num> result;
    for (BigInt &x : whole_numbers((size_t)(last - first + 1), 16, remainders, limits)) result.push_back(Num(std::move(x)));
    return result;
}

string describe(const Walk &walk, const string &text) {
    return "Counts the walks with the rule " + text + " with a table of the number of ways to each point, for one length after "
           "the other" +
           (walk.dimensions == 1 ? ". Only one number for each point matters, so the table has one dimension"
                                 : ", in " + std::to_string(walk.dimensions) + " dimensions") +
           ". Large numbers are calculated modulo many primes, and put back together.";
}

}  // namespace

NativeSequence walk_sequence(int id, ll offset, ll largest, const string &rule) {
    Walk walk = read_walk_rule(rule);
    if (walk.length(offset) < 0) throw runtime_error("the first walk has a length below 0");
    drop_harmless(walk);
    use_fewer_coordinates(walk);
    join_equal_steps(walk);
    use_long_rows(walk);
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = offset;
    sequence.largest = largest;
    sequence.compute = [walk](const Num &n, Limits &limits) { return count_walks(walk, n.small(), n.small(), limits)[0]; };
    sequence.list = [walk, offset](ll n, Limits &limits) { return count_walks(walk, offset, n, limits); };
    sequence.slow_alone = true;
    sequence.method = describe(walk, rule);
    return sequence;
}

// A row such as A005566,0,walk,,1000,,"steps=1,0 -1,0 0,1 0,-1;region=x>=0 y>=0": the largest n, and the rule
NativeSequence read_walk(const TableRow &row) {
    if (!row.status.empty() || !row.first_terms.empty()) throw runtime_error("a walk has no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 1 || !numbers[0].is_small() || numbers[0] < Num(row.offset))
        throw runtime_error("a walk needs its largest n");
    return walk_sequence(0, row.offset, numbers[0].small(), row.formula);
}
