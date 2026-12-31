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
//   - Only what the other conditions are about matters. If those are fewer than the dimensions, they are the coordinates of
//     the table. So walks on a cubic lattice above the plane z = 0 only need the height z, where 4 steps don't change it.
// Numbers that fit into 64 bits are exact. If they could be larger, the table is made modulo many primes.

#include <array>
#include <cmath>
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

// Conditions that hold at the start and that no step can break. Leaves the others.
void drop_harmless(Walk &walk) {
    erase_if(walk.region, [&](const Condition &c) {
        return dot(c.factors, walk.start) + c.constant >= 0 &&
               all_of(walk.steps.begin(), walk.steps.end(), [&](const Step &s) { return dot(c.factors, s.by) >= 0; });
    });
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

// ---- the table ----

struct Range {
    ll low, high;  // both included
    bool empty() const { return low > high; }
};

ll divide_down(ll a, ll b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }  // floor(a / b), for b > 0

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
    static void add_row(ull *to, const ull *from, ll count, ll kinds) {
        if (kinds == 1)
            for (ll i = 0; i < count; i++) to[i] += from[i];
        else
            for (ll i = 0; i < count; i++) to[i] += from[i] * (ull)kinds;
    }
    static ull add(ull a, ull b) { return a + b; }
    static ull one() { return 1; }
};

struct Modular {
    using Value = Residue;
    const Field &f;
    void add_row(Residue *to, const Residue *from, ll count, ll kinds) const {
        const Residue p = f.p;
        if (kinds == 1) {  // written so that the compiler can do several at once: a + b - p wraps around if a + b < p
            for (ll i = 0; i < count; i++) {
                const Residue sum = to[i] + from[i], less = sum - p;
                to[i] = less < sum ? less : sum;
            }
            return;
        }
        const Residue factor = f.from(kinds);
        for (ll i = 0; i < count; i++) to[i] = f.add(to[i], f.mul(from[i], factor));
    }
    Residue add(Residue a, Residue b) const { return f.add(a, b); }
    Residue one() const { return f.one(); }
};

class Table {
public:
    Table(const Walk &walk, ll longest): walk(walk) {
        for (const Step &step : walk.steps) {
            most_length = max(most_length, step.length);
            for (int i = 0; i < MOST_DIMENSIONS; i++) {
                down[i] = max(down[i], (max(0LL, -step.by[i]) + step.length - 1) / step.length);
                up[i] = max(up[i], (max(0LL, step.by[i]) + step.length - 1) / step.length);
            }
        }
        cells = 1;
        for (int i = 0; i < MOST_DIMENSIONS; i++) {
            box[i] = {-LLONG_MAX, LLONG_MAX};
            for (const Condition &c : walk.region)  // those about this coordinate only
                if (all_of_others_are_zero(c.factors, i)) narrow(box[i], c.factors[i], c.constant, false);
            box[i] = reachable(i, longest);
            if (box[i].empty()) cells = 0;
            else if (cells && box[i].high - box[i].low >= MOST_CELLS / cells)
                throw EvalError(Failure::TooLarge, "the table of all points that the walk can reach is too large");
            else cells *= box[i].high - box[i].low + 1;
        }
        if (cells * (most_length + 1) > MOST_CELLS)
            throw EvalError(Failure::TooLarge, "the table of all points that the walk can reach is too large");
    }

    // a(first), ..., a(last)
    template <class Numbers>
    vector<typename Numbers::Value> count(const Numbers &numbers, ll first, ll last, Limits &limits) const {
        using Value = typename Numbers::Value;
        vector<Value> result;
        if (!cells) return vector<Value>((size_t)(last - first + 1));
        const size_t kept = (size_t)most_length + 1;
        vector<vector<Value>> levels(kept, vector<Value>((size_t)cells));  // the last few lengths, by length % kept
        if (inside(walk.start)) levels[0][(size_t)index(walk.start)] = numbers.one();
        ll n = first;
        for (ll length = 0;; length++) {
            if (length) fill_level(numbers, levels, length, limits);
            while (n <= last && walk.length(n) == length) result.push_back(total(numbers, levels[length % kept], length, n++));
            if (n > last) return result;
        }
    }

private:
    static constexpr ll MOST_CELLS = 100000000;
    const Walk &walk;
    ll most_length = 1, cells;
    Point down{}, up{};  // how far a coordinate can go down and up for each unit of length
    array<Range, MOST_DIMENSIONS> box;

    static bool all_of_others_are_zero(const Point &factors, int i) {
        for (int j = 0; j < MOST_DIMENSIONS; j++)
            if (j != i && factors[j]) return false;
        return factors[i] != 0;
    }

    Range reachable(int i, ll length) const {
        return {max(box[i].low, walk.start[i] - down[i] * length), min(box[i].high, walk.start[i] + up[i] * length)};
    }

    bool inside(const Point &p) const {
        for (int i = 0; i < MOST_DIMENSIONS; i++)
            if (p[i] < box[i].low || p[i] > box[i].high) return false;
        return all_of(walk.region.begin(), walk.region.end(),
                      [&](const Condition &c) { return dot(c.factors, p) + c.constant >= 0; });
    }

    ll index(const Point &p) const {
        ll at = 0;
        for (int i = 0; i < MOST_DIMENSIONS; i++) at = at * (box[i].high - box[i].low + 1) + p[i] - box[i].low;
        return at;
    }

    // The rows of the table go along the last coordinate that is used, so that they are long. All conditions together
    // leave one range of each row.
    template <class Visit> void for_each_row(ll length, const vector<Condition> &conditions, ll n, Visit visit) const {
        const int row = walk.dimensions - 1;
        array<Range, MOST_DIMENSIONS> reach;
        for (int i = 0; i < MOST_DIMENSIONS; i++) reach[i] = reachable(i, length);
        Point p = walk.start;
        for (p[0] = reach[0].low; p[0] <= (row > 0 ? reach[0].high : reach[0].low); p[0]++)
            for (p[1] = reach[1].low; p[1] <= (row > 1 ? reach[1].high : reach[1].low); p[1]++) {
                p[row] = 0;
                Range range = reach[row];
                for (const Condition &c : conditions)
                    narrow(range, c.factors[row], dot(c.factors, p) + c.constant + c.per_n * n, c.exact);
                if (!range.empty()) visit(p, range);
                if (row < 2) p[row] = reach[row].low;
            }
    }

    template <class Numbers, class Levels>
    void fill_level(const Numbers &numbers, Levels &levels, ll length, Limits &limits) const {
        const int row = walk.dimensions - 1;
        auto &to = levels[length % levels.size()];
        ll work = 0;
        for_each_row(length, walk.region, 0, [&](Point p, const Range &range) {
            p[row] = range.low;
            const ll start = index(p);
            fill(to.begin() + start, to.begin() + start + (range.high - range.low + 1), 0);
            for (const Step &step : walk.steps) {
                if (step.length > length) continue;
                Point from = p;
                bool possible = true;
                for (int i = 0; i < MOST_DIMENSIONS; i++) {
                    from[i] -= step.by[i];
                    if (i != row) possible &= from[i] >= box[i].low && from[i] <= box[i].high;
                }
                if (!possible) continue;
                const ll skipped = max(0LL, box[row].low - from[row]);
                const ll count = min(range.high - step.by[row], box[row].high) - from[row] + 1 - skipped;
                if (count <= 0) continue;
                from[row] += skipped;
                const auto &source = levels[(length - step.length) % levels.size()];
                numbers.add_row(to.data() + start + skipped, source.data() + index(from), count, step.kinds);
                work += 1 + count / 8;
            }
        });
        limits.tick(1 + work);
    }

    template <class Numbers, class Level>
    auto total(const Numbers &numbers, const Level &level, ll length, ll n) const {
        typename Numbers::Value sum = 0;
        vector<Condition> conditions = walk.region;
        conditions.insert(conditions.end(), walk.end.begin(), walk.end.end());
        const int row = walk.dimensions - 1;
        for_each_row(length, conditions, n, [&](Point p, const Range &range) {
            p[row] = range.low;
            const ll start = index(p);
            for (ll i = start; i <= start + range.high - range.low; i++) sum = numbers.add(sum, level[i]);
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
