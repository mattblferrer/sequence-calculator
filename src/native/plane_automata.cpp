// Cellular automata on the square grid.

#include <bit>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using Word = uint64_t;

// ---- counts from n in binary ----

// A072272, the ON cells of Rule 614, where a cell is ON if an odd number of itself and its four neighbors were:
// https://oeis.org/A072272
// The product of S(k) over the runs of k ones in n, with S(0) = 1, S(1) = 5 and S(k) = 3 S(k - 1) + 2 S(k - 2). This is
// the recurrence there (N. J. A. Sloane).
Num parity_of_five(const Num &n, Limits &) {
    Num product = 1;
    for (ll rest = n.small(); rest > 0;) {
        rest >>= countr_zero((Word)rest);
        const int run = countr_one((Word)rest);
        rest >>= run;
        Num before = 1, count = 5;
        for (int i = 1; i < run; i++) {
            const Num next = count * 3 + before * 2;
            before = count, count = next;
        }
        product = product * count;
    }
    return product;
}

// A253908, partial sums of A072272 (Rule 614): https://oeis.org/A253908
// Extending a run of r ones with state (S(r), S(r - 1)) by a 1 gives (3 S(r) + 2 S(r - 1), S(r)), and by a 0 gives
// (S(r), S(r)). Both steps are linear, so summing over 0 <= k <= n tracks prefixes strictly below n and equal to n.
Num sum_parity_of_five(const Num &n, Limits &) {
    const ll v = n.small();
    Num less_a = 0, less_b = 0, eq_a = 1, eq_b = 1;
    const int bits = v > 0 ? 64 - countl_zero((Word)v) : 0;
    for (int i = bits - 1; i >= 0; i--) {
        Num next_a = less_a * 4 + less_b * 2, next_b = less_a * 2;
        if (v >> i & 1) {
            next_a = next_a + eq_a;
            next_b = next_b + eq_a;
            const Num next_eq = eq_a * 3 + eq_b * 2;
            eq_b = eq_a, eq_a = next_eq;
        }
        else eq_b = eq_a;
        less_a = next_a, less_b = next_b;
    }
    return less_a + eq_a;
}

// 3^(ones of k in binary), added up over k < n. For the highest one of n in place i, the numbers below 2^i add 4^i, and
// the others are those below n - 2^i with one more one each.
Num sum_of_powers_of_3(ll n, Limits &limits) {
    Num sum = 0;
    ll ones = 0;
    for (int i = 62; i >= 0; i--)
        if (n >> i & 1) sum = sum + Num(big_pow(3, ones++, limits)) * Num(big_pow(4, i, limits));
    return sum;
}

// A079314, the cells of a quadrant that the Holladay-Ulam automaton turns ON at stage n: https://oeis.org/A079314
Num holladay_ulam(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    return Num(big_pow(3, binary_ones(n, limits).small() - 1, limits)) + 1;
}

// The automaton of A079317, where cells with exactly one ON neighbor change their state: https://oeis.org/A079317
// With the formulas in A079315, the cells turned ON at the odd stage 2m + 1 are 4 * 3^(ones(m) - 1) for m > 0, and 1 for
// m = 0. They stay ON. Those turned ON at the even stage 2m are 4 + 8/3 (3^ones(1) + ... + 3^ones(m - 1)), and the next
// stage turns all of them OFF.
Num turned_on(const Num &stage, Limits &limits) {  // A079315
    const ll m = stage.small() / 2;
    if (stage.is_odd()) return m ? Num(big_pow(3, binary_ones(m, limits).small() - 1, limits)) * 4 : Num(1);
    return m ? (sum_of_powers_of_3(m, limits) - 1) * 8 / 3 + 4 : Num(0);
}

Num on_after(const Num &n, Limits &limits) {  // A079317, where n = 0 is stage 1
    const ll m = n.small() / 2;               // the stages 1, 3, ..., 2m + 1 are over
    const Num staying = (sum_of_powers_of_3(m + 1, limits) - 1) * 4 / 3 + 1;
    return n.is_odd() ? staying + turned_on(n + 1, limits) : staying;
}

// A079316, the same in one quadrant with its two boundaries: https://oeis.org/A079316
// Of the ON cells on each half-axis, those at an even distance from the center stay ON. Another one is at the end after an
// even stage. The others have two ON neighbors on the axis, so they stay OFF.
Num on_in_quadrant(const Num &n, Limits &limits) {
    const Num on_axis = (n + 1) / 2;
    return (on_after(n, limits) - 1) / 4 + on_axis + 1;
}

// https://oeis.org/A151921, the first differences of A079317
Num net_gain(const Num &n, Limits &limits) {
    if (n.is_zero()) return 0;
    return on_after(n - 1, limits) - (n == Num(1) ? Num(0) : on_after(n - 2, limits));
}

// ---- Seeds ----

// The automaton "Seeds" (/2): a cell is ON if it was OFF and exactly two of its eight neighbors were ON. The populations
// from a pattern, whose rows are given in binary.
vector<Num> seeds(const vector<Word> &pattern, ll last, Limits &limits) {
    // each stage reaches one cell further, so this has room for all, with more than a word around it
    const ll rows = (ll)pattern.size() + 2 * last + 4, words = 2 * (last / 64) + 7;
    const ll middle = words / 2, top = last + 2;
    vector<Word> cells(rows * words), next(rows * words);
    for (size_t i = 0; i < pattern.size(); i++) cells[(top + (ll)i) * words + middle] = pattern[i] << 30;
    vector<Num> populations;
    for (ll stage = 0;; stage++) {
        const ll first_row = top - stage - 1, last_row = top + (ll)pattern.size() + stage;
        const ll first = max(middle - (stage + 64) / 64 - 1, 1LL), end = min(middle + (stage + 64) / 64 + 2, words - 1);
        ll population = 0;
        for (ll row = first_row + 1; row < last_row; row++)
            for (ll i = first; i < end; i++) population += popcount(cells[row * words + i]);
        populations.push_back(population);
        if (stage == last) return populations;
        for (ll row = first_row; row <= last_row; row++) {
            const Word *own = &cells[row * words], *above = own - words, *below = own + words;
            Word *out = &next[row * words];
            for (ll i = first; i < end; i++) {
                Word one = 0, two = 0, more = 0;  // are at least 1, 2 or 3 of the neighbors so far ON?
                auto add = [&](Word neighbor) {
                    more |= two & neighbor;
                    two |= one & neighbor;
                    one |= neighbor;
                };
                for (const Word *line : {above, own, below}) {
                    add(line[i] << 1 | line[i - 1] >> 63);
                    add(line[i] >> 1 | line[i + 1] << 63);
                }
                add(above[i]), add(below[i]);
                out[i] = two & ~more & ~own[i];
            }
        }
        limits.tick((last_row - first_row) * (end - first) * 4);
        cells.swap(next);
    }
}

NativeSequence seeds_from(int id, const vector<Word> &pattern) {
    auto list = [pattern](ll n, Limits &limits) { return seeds(pattern, n, limits); };
    return from_list(id, 0, 3000, list, "Runs the automaton stage by stage, 64 cells at a time, and counts the ON cells.");
}

// ---- an ant ----

// ---- the Schrandt-Ulam automaton in a strip ----

// Each cell that was just turned ON tries to turn its neighbors ON. That works for a cell Q if only one of the new cells
// is next to it, and if its two "outer cells" are OFF: the neighbors, on the other side, of the cells beside Q. Also, Q
// must not be an outer cell of another one that could be turned ON at the same stage. See https://oeis.org/A170896
class Strip {
public:
    explicit Strip(int width): width(width), cells(3 * width) {
        turn_on({0, 0});
    }

    void next(Limits &limits) {
        cells.resize((highest + 4) * width);
        candidates.clear();
        for (auto [row, column] : latest)
            for (int direction = 0; direction < 4; direction++) {
                const Cell q{row + DOWN[direction], column + RIGHT[direction]};
                if (q.row < 0 || q.column < 0 || q.column >= width || cells[index(q)] & ON) continue;
                if (!(cells[index(q)] & TOUCHED)) candidates.push_back({q, direction}), cells[index(q)] |= TOUCHED;
                else cells[index(q)] |= TWICE;
            }
        prospects.clear();
        for (const Candidate &c : candidates)
            if (!(cells[index(c.cell)] & TWICE) && !is_on(outer(c, 1)) && !is_on(outer(c, -1))) prospects.push_back(c);
        for (const Candidate &c : prospects)
            for (int side : {1, -1})
                if (const Cell o = outer(c, side); inside(o)) cells[index(o)] |= OUTER;
        latest.clear();
        for (const Candidate &c : prospects)
            if (!(cells[index(c.cell)] & OUTER)) latest.push_back(c.cell);
        for (const Candidate &c : prospects)
            for (int side : {1, -1})
                if (const Cell o = outer(c, side); inside(o)) cells[index(o)] &= ON;
        for (const Candidate &c : candidates) cells[index(c.cell)] &= ON;
        const vector<Cell> added = latest;
        for (Cell cell : added) cells[index(cell)] |= ON;
        lowest = LLONG_MAX;
        for (Cell cell : added) lowest = min(lowest, cell.row), highest = max(highest, cell.row);
        limits.tick(20 * (ll)candidates.size() + 10);
    }

    bool finished() const { return latest.empty(); }
    ll lowest_new() const { return lowest; }  // the first row with a new cell

    // the new cells, and all cells from "depth" rows above the first new one on
    vector<ll> state(ll depth) const {
        const ll first = lowest - depth;
        vector<ll> all;
        for (Cell cell : latest) all.push_back((cell.row - lowest) * width + cell.column);
        sort(all.begin(), all.end());
        all.push_back(-1);
        for (ll row = max(first, 0LL); row <= highest; row++)
            for (ll column = 0; column < width; column++)
                if (cells[row * width + column] & ON) all.push_back((row - lowest) * width + column);
        return all;
    }
    size_t new_cells() const { return latest.size(); }

private:
    struct Cell {
        ll row, column;
    };
    struct Candidate {
        Cell cell;
        int direction;  // away from the new cell that is next to it
    };
    static constexpr int DOWN[]{1, -1, 0, 0}, RIGHT[]{0, 0, 1, -1};
    static constexpr char ON = 1, TOUCHED = 2, TWICE = 4, OUTER = 8;

    ll index(Cell c) const { return c.row * width + c.column; }
    bool inside(Cell c) const { return c.row >= 0 && c.column >= 0 && c.column < width; }
    bool is_on(Cell c) const { return inside(c) && cells[index(c)] & ON; }
    static Cell outer(const Candidate &c, int side) {
        const int down = DOWN[c.direction], right = RIGHT[c.direction];
        return {c.cell.row + down + side * right, c.cell.column + right + side * down};
    }
    void turn_on(Cell cell) {
        cells[index(cell)] |= ON;
        latest = {cell};
    }

    ll width, lowest = 0, highest = 0;
    vector<char> cells;  // row after row
    vector<Cell> latest;
    vector<Candidate> candidates, prospects;
};

// A006447, the period of this structure in a strip of n columns, from a cell in its corner: https://oeis.org/A006447
// The entry has a(25) = 62, but that is only the period of the 15 columns on the left (D33).
// If the new cells and those near them are the same as "period" stages before, only further down, then so is everything
// from then on, as long as no new cell in between was so far back that it touches a row that wasn't compared.
Num strip_period(const Num &n, Limits &limits) {
    const int width = (int)n.small();
    const ll depth = 4 * width + 10;
    Strip strip(width);
    vector<ll> saved;
    size_t saved_new = 0;
    ll saved_lowest = 0, lowest_since = 0;
    for (ll stage = 0, next_save = 64, since = 0;; stage++) {
        strip.next(limits);
        if (strip.finished()) throw EvalError(Failure::Internal, "the structure stopped growing");
        since++;
        lowest_since = min(lowest_since, strip.lowest_new());
        if (stage > 64 && strip.new_cells() == saved_new && strip.state(depth) == saved) {
            if (lowest_since - 3 < saved_lowest - depth) throw EvalError(Failure::Internal, "the strip needs more rows");
            return since;
        }
        if (stage == next_save) {
            saved = strip.state(depth), saved_new = strip.new_cells();
            saved_lowest = lowest_since = strip.lowest_new();
            since = 0, next_save *= 2;
        }
        limits.tick(saved_new == strip.new_cells() ? depth * width : 1);
    }
}

// A094867, the steps after which the cells that the ant of A102127 left in a state other than 0 are a square, all in the
// same state: https://oeis.org/A094867
// It turns right on the states 0 and 1, left on 2 and 3, and adds 1 to the state, modulo 4. The entry says that there are
// six such squares. The one after the first step isn't counted.
vector<Num> ant_squares(ll n, Limits &limits) {
    constexpr int SIZE = 512;  // the last square is after 832 steps
    vector<char> cells(SIZE * SIZE);
    int x = SIZE / 2, y = SIZE / 2, direction = 0;
    int left = x, right = x, top = y, bottom = y;
    ll count[4]{};
    vector<Num> found;
    for (ll step = 1; (ll)found.size() <= n; step++) {
        limits.tick(5);
        char &cell = cells[y * SIZE + x];
        count[(int)cell]--;
        direction = (direction + (cell < 2 ? 1 : 3)) % 4;
        cell = (char)((cell + 1) % 4);
        count[(int)cell]++;
        left = min(left, x), right = max(right, x), top = min(top, y), bottom = max(bottom, y);
        const ll all = count[1] + count[2] + count[3], side = isqrt(all);
        const bool one_state = all > 0 && (count[1] == all || count[2] == all || count[3] == all);
        if (step > 1 && one_state && side * side == all) {
            // the bounds of these cells, because some were left in state 0
            int from_x = right, to_x = left, from_y = bottom, to_y = top;
            for (int j = top; j <= bottom; j++)
                for (int i = left; i <= right; i++)
                    if (cells[j * SIZE + i]) {
                        from_x = min(from_x, i), to_x = max(to_x, i);
                        from_y = min(from_y, j), to_y = max(to_y, j);
                    }
            if (to_x - from_x + 1 == side && to_y - from_y + 1 == side) found.push_back(step);
        }
        x += direction == 0 ? 1 : direction == 2 ? -1 : 0;
        y += direction == 1 ? 1 : direction == 3 ? -1 : 0;
    }
    return found;
}

}  // namespace

vector<NativeSequence> plane_automata() {
    return {
        {72272, 0, ANY_64_BIT, parity_of_five,
         "Multiplies S(k) over the runs of k ones of n in binary, where S(k) = 3 S(k - 1) + 2 S(k - 2)."},
        {253908, 0, ANY_64_BIT, sum_parity_of_five,
         "Sums A072272(k) over 0 <= k <= n from the binary digits of n, tracking (S(r), S(r - 1)) across runs of ones."},
        {79314, 0, nullopt, holladay_ulam, "3 to one less than the number of ones of n in binary, plus 1."},
        {79315, 0, ANY_64_BIT / 2, turned_on, "Adds up 3^(ones of k in binary) for all k up to n / 2, in blocks of 2^i."},
        {79316, 0, ANY_64_BIT / 2, on_in_quadrant,
         "The ON cells of the whole grid, from sums of 3^(ones of k in binary), and those on the axes."},
        {79317, 0, ANY_64_BIT / 2, on_after,
         "Adds up the cells that stay ON and those of the last stage, as sums of 3^(ones of k in binary)."},
        {151921, 0, ANY_64_BIT / 2, net_gain, "The difference of two sums of 3^(ones of k in binary), with the cells of the last stage."},
        // https://oeis.org/A151922: A079316(2n)
        {151922, 0, ANY_64_BIT / 4, [](const Num &n, Limits &limits) { return on_in_quadrant(n * 2, limits); },
         "The ON cells of the whole grid, from sums of 3^(ones of k in binary), and those on the axes."},
        seeds_from(97981, {3, 3}),
        seeds_from(97995, {31}),
        seeds_from(97996, {15, 1}),
        {6447, 1, 60, strip_period,
         "Runs the automaton until the new cells and those near them are the same as at an earlier stage, only further down."},
        from_list(94867, 0, 5, ant_squares, "Follows the ant step by step, and checks when its cells are a square."),
    };
}
