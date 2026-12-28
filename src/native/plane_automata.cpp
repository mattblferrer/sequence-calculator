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
        {79314, 0, nullopt, holladay_ulam, "3 to one less than the number of ones of n in binary, plus 1."},
        {79315, 0, ANY_64_BIT / 2, turned_on, "Adds up 3^(ones of k in binary) for all k up to n / 2, in blocks of 2^i."},
        {79316, 0, ANY_64_BIT / 2, on_in_quadrant,
         "The ON cells of the whole grid, from sums of 3^(ones of k in binary), and those on the axes."},
        {79317, 0, ANY_64_BIT / 2, on_after,
         "Adds up the cells that stay ON and those of the last stage, as sums of 3^(ones of k in binary)."},
        seeds_from(97981, {3, 3}),
        seeds_from(97995, {31}),
        seeds_from(97996, {15, 1}),
        from_list(94867, 0, 5, ant_squares, "Follows the ant step by step, and checks when its cells are a square."),
    };
}
