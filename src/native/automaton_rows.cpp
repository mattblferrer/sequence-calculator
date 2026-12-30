// More about the rows of one-dimensional cellular automata, mostly of Rule 30: its columns, runs and diagonals, and how it
// differs from other rules. Below are also automata with other neighborhoods, and rules that aren't elementary.

#include <cmath>

#include "native/cell_rows.hpp"
#include "num/big_math.hpp"

namespace {

// bits shifted to the left by 0 <= shift < 64, only word i of the result
Word shifted(const Bits &bits, size_t i, int shift) {
    const Word word = i < bits.size() ? bits[i] : 0, before = i && i <= bits.size() ? bits[i - 1] : 0;
    return shift ? word << shift | before >> (64 - shift) : word;
}

Num in_binary(const Bits &bits, ll count, Limits &limits) {  // the lowest "count" bits as decimal digits
    limits.check_digits((double)count);
    string text;
    for (ll place = count - 1; place >= 0; place--) text += bit(bits, place) ? '1' : '0';
    return Num(text);
}

// ---- cells in one place of every row ----

Num middle_off(const Rows &rows, Limits &) { return !rows.cell(rows.number()); }
Num right_of_middle(const Rows &rows, Limits &) { return rows.cell(rows.number() - 1); }
Num two_right_of_middle(const Rows &rows, Limits &) { return rows.cell(rows.number() - 2); }
Num left_of_middle(const Rows &rows, Limits &) { return rows.cell(rows.number() + 1); }
Num row_in_binary(const Rows &rows, Limits &limits) { return in_binary(rows.all(), 2 * rows.number() + 1, limits); }

// The middle column of Rule 30, https://oeis.org/A051023: visit(row, cell) says when to stop.
template <class Visit>
void middle_column(Limits &limits, const Visit &visit) {
    for (Rows rows(30, limits);; rows.next())
        if (!visit(rows.number(), rows.cell(rows.number()))) return;
}

// https://oeis.org/A327984 and A327985: the rows where it has this state. Or from one of them to the next, for
// https://oeis.org/A327980 and A327981.
template <bool state, bool distances>
vector<Num> rows_with(ll n, Limits &limits) {
    vector<Num> all;
    ll last = -1;
    middle_column(limits, [&](ll row, bool cell) {
        if (cell != state) return true;
        if (!distances) all.push_back(row);
        else if (last >= 0) all.push_back(row - last);
        last = row;
        return (ll)all.size() < n;
    });
    return all;
}

// https://oeis.org/A327983: the lengths of its runs
vector<Num> runs_in_middle(ll n, Limits &limits) {
    vector<Num> all;
    ll start = 0;
    bool state = true;
    middle_column(limits, [&](ll row, bool cell) {
        if (cell == state) return true;
        all.push_back(row - start);
        start = row, state = cell;
        return (ll)all.size() < n;
    });
    return all;
}

// https://oeis.org/A365254: the digits of the number that has this column behind the point in binary
vector<Num> middle_as_constant(ll n, Limits &limits) {
    const ll digits = n + 1;  // the first one, for n = 0, is behind the point
    for (ll rows = (ll)ceil((double)digits / log10(2.0)) + 64;; rows += 64) {
        Bits bits(rows / 64 + 1);  // the first row is the highest bit
        middle_column(limits, [&](ll row, bool cell) {
            const ll place = rows - 1 - row;
            bits[place / 64] |= Word(cell) << (place % 64);
            return row < rows - 1;
        });
        // the constant is between number / 2^rows and (number + 1) / 2^rows
        const Num number = as_number(bits, limits), scale = Num(big_pow(10, digits, limits)), all = Num(big_pow(2, rows, limits));
        const Num low = number * scale / all, high = (number + 1) * scale / all;
        if (low != high) continue;
        string text = low.to_string();
        text.insert(0, digits - (ll)text.size(), '0');
        vector<Num> result;
        for (char digit : text) result.push_back(digit - '0');
        return result;
    }
}

// ---- runs in a row ----

// Runs of cells with the same state, from left to right. Row n starts and ends with an ON cell for the rules here.
vector<ll> runs_of(const Bits &row, ll cells) {
    vector<ll> runs;
    ll start = cells - 1;
    for (ll place = cells - 2; place >= -1; place--)
        if (place < 0 || bit(row, place) != bit(row, start)) runs.push_back(start - place), start = place;
    return runs;
}

// blocks of ON cells: https://oeis.org/A110266
ll blocks_of(const Rows &rows) {
    const Bits row = rows.all();
    ll starts = 0;
    for (size_t i = 0; i < row.size(); i++) starts += popcount(row[i] & ~shifted(row, i, 1));
    return starts;
}
Num on_blocks(const Rows &rows, Limits &) { return blocks_of(rows); }
Num gaps(const Rows &rows, Limits &) { return blocks_of(rows) - 1; }
Num all_runs(const Rows &rows, Limits &) { return 2 * blocks_of(rows) - 1; }

// https://oeis.org/A100053: the longest run of OFF cells between ON cells. Shrinks all runs by one until none is left.
Num longest_gap(const Rows &rows, Limits &limits) {
    Bits off = rows.all();
    for (Word &word : off) word = ~word;
    off = part_of(off, 0, 2 * rows.number() + 1);
    for (ll length = 0;; length++) {
        limits.tick((ll)off.size());
        if (ones_in(off) == 0) return length;
        for (size_t i = off.size(); i-- > 0;) off[i] &= shifted(off, i, 1);
    }
}

// The runs of all rows, one row after the other: all of them for https://oeis.org/A226481 (Rule 30), or only those of OFF
// cells for https://oeis.org/A185587 (Rule 18). Those of a row before the one with the term are only counted.
NativeSequence run_table(int id, ll offset, int rule, bool only_off, ll largest) {
    const ComputeAll last_ones = [=](ll n, Limits &limits) {  // the terms from the first one of a row to a(n)
        ll left = n - offset + 1;
        for (Rows rows(rule, limits);; rows.next()) {
            const ll blocks = blocks_of(rows), count = only_off ? blocks - 1 : 2 * blocks - 1;
            if (count < left) {
                left -= count;
                continue;
            }
            vector<Num> terms;
            const vector<ll> runs = runs_of(rows.all(), 2 * rows.number() + 1);
            for (size_t i = only_off; (ll)terms.size() < left; i += only_off ? 2 : 1) terms.push_back(runs[i]);
            return terms;
        }
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        vector<Num> all;
        for (Rows rows(rule, limits);; rows.next()) {
            const vector<ll> runs = runs_of(rows.all(), 2 * rows.number() + 1);
            limits.tick(2 * rows.number());
            for (size_t i = only_off; i < runs.size(); i += only_off ? 2 : 1) {
                all.push_back(runs[i]);
                if ((ll)all.size() == n - offset + 1) return all;
            }
        }
    };
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) { return last_ones(n.small(), limits).back(); },
            .method = "Runs Rule " + std::to_string(rule) + " from a single cell, 64 cells at a time, counts the runs of each row, and "
                      "lists those of the row with the term.",
            .list = list, .list_up_to = 10000000};
}

// ---- Rule 30 next to another rule ----

// Which cells are different between row n of Rule 30 and row n - delay of another rule, with the middles below each other
struct Comparison {
    int rule;
    ll delay;
};

Bits differences(const Rows &rule_30, const Rows &other) {
    Bits cells = rule_30.all();
    const Bits others = other.all();
    const int delay = (int)(rule_30.number() - other.number());
    for (size_t i = 0; i < cells.size(); i++) cells[i] ^= shifted(others, i, delay);
    return cells;
}

NativeSequence comparison(int id, const Comparison &c, Num (*read)(const Bits &cells, ll row, Limits &limits), const string &what) {
    const string method = "Runs Rule 30 and Rule " + std::to_string(c.rule) + " from a single cell, 64 cells at a time, " +
                          (c.delay ? "the second one a step behind, " : "") + "and " + what + ".";
    const ComputeOne one = [=](const Num &n, Limits &limits) {
        Rows rows(30, limits), other(c.rule, limits);
        rows.go_to(n.small()), other.go_to(n.small() - c.delay);
        return read(differences(rows, other), n.small(), limits);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        vector<Num> all;
        Rows rows(30, limits), other(c.rule, limits);
        for (ll row = c.delay; row <= n; row++) {
            rows.go_to(row), other.go_to(row - c.delay);
            all.push_back(read(differences(rows, other), row, limits));
        }
        return all;
    };
    return {.id = id, .offset = c.delay, .largest = LAST_ROW / 2, .compute = one, .method = method, .list = list, .slow_alone = true};
}

Num as_cells(const Bits &cells, ll, Limits &limits) { return as_number(cells, limits); }
Num how_many(const Bits &cells, ll, Limits &) { return ones_in(cells); }
Num in_the_middle(const Bits &cells, ll row, Limits &) { return bit(cells, row); }

// https://oeis.org/A328104: a row together with itself, one place to the left
Bits with_neighbors(const Rows &rows) {
    Bits row = rows.all();
    row.push_back(0);
    for (size_t i = row.size(); i-- > 0;) row[i] |= shifted(row, i, 1);
    return row;
}
Num with_neighbors_number(const Rows &rows, Limits &limits) { return as_number(with_neighbors(rows), limits); }
Num with_neighbors_count(const Rows &rows, Limits &) { return ones_in(with_neighbors(rows)); }

// ---- diagonals of Rule 30 ----

// Cell p of a row, from an end that moves outward by one cell in every row. Row r has the cells 0 to 2r, so diagonal p
// starts in row ceil(p / 2). A table has diagonal n = p + 1 and its k-th cell, by antidiagonals: T(d, 1), T(d - 1, 2), ...,
// T(1, d). https://oeis.org/A363343 is from the right, and https://oeis.org/A363344 from the left.
struct Cell {
    ll row, place;
};
Cell on_diagonal(ll n) {
    const ll before = (isqrt(8 * n - 7) - 1) / 2;  // how many antidiagonals are complete
    const ll k = n - before * (before + 1) / 2, p = before + 1 - k;
    return {(p + 1) / 2 + k - 1, p};
}

NativeSequence diagonal_table(int id, bool from_left) {
    const ComputeOne one = [=](const Num &n, Limits &limits) -> Num {
        const Cell cell = on_diagonal(n.small());
        Rows rows(30, limits);
        rows.go_to(cell.row);
        return rows.cell(from_left ? 2 * cell.row - cell.place : cell.place);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        vector<Bits> all_rows;
        vector<Num> all;
        Rows rows(30, limits);
        for (ll i = 1; i <= n; i++) {
            const Cell cell = on_diagonal(i);
            while ((ll)all_rows.size() <= cell.row) rows.go_to((ll)all_rows.size()), all_rows.push_back(rows.all());
            all.push_back(bit(all_rows[cell.row], from_left ? 2 * cell.row - cell.place : cell.place));
        }
        limits.tick(20 * n);
        return all;
    };
    return {.id = id, .offset = 1, .largest = LAST_ROW * (LAST_ROW + 1) / 2, .compute = one,
            .method = "Runs Rule 30 from a single cell, 64 cells at a time, up to the row of the term.", .list = list,
            .list_up_to = 10000000};
}

// Diagonal p from the left: https://oeis.org/A363345. Its next cell is L(p, r + 1) = L(p - 2, r) xor (L(p - 1, r) or
// L(p, r)). If the two before it repeat after q rows from row t on, then what q steps do to L(p) is one function of its state
// at the start. That is one of the four functions from {0, 1} to {0, 1}, so L(p) repeats after q or 2q rows from row t + q on.
struct Diagonal {
    ll first_row = 0, start = 0, period = 1;  // it repeats from the row "start" on. Both are as small as possible
    vector<char> cells = {0};                 // from the first row to the end of the first period
    bool operator()(ll row) const {
        if (row < first_row) return false;
        return cells[(row < start ? row : start + (row - start) % period) - first_row];
    }
};

Diagonal next_diagonal(ll p, const Diagonal &two_before, const Diagonal &before, Limits &limits) {
    Diagonal next;
    next.first_row = (p + 1) / 2;
    const ll common = max(two_before.period, before.period);  // they are powers of 2
    const ll from = max({two_before.start, before.start, next.first_row}) + common;
    next.cells.clear();
    bool cell = p == 0;  // the ON cell at the start is alone in its row
    if (p > 0) cell = two_before(next.first_row - 1) != before(next.first_row - 1);
    for (ll row = next.first_row; row < from + 2 * common; row++) {
        next.cells.push_back(cell);
        cell = p == 0 || two_before(row) != (before(row) || cell);
    }
    limits.tick(4 * (ll)next.cells.size());
    next.start = from, next.period = 2 * common;
    auto at = [&](ll row) { return next.cells[row - next.first_row]; };
    auto repeats = [&](ll period) {
        for (ll row = from; row < from + period; row++)
            if (at(row) != at(row + period)) return false;
        return true;
    };
    while (next.period > 1 && repeats(next.period / 2)) next.period /= 2;
    while (next.start > next.first_row && at(next.start - 1) == at(next.start - 1 + next.period)) next.start--;
    next.cells.resize(next.start + next.period - next.first_row);
    return next;
}

Num bits_as_number(const vector<char> &cells, ll first, ll count, Limits &limits) {  // the first one is the highest
    Bits bits(count / 64 + 1);
    for (ll i = 0; i < count; i++) bits[(count - 1 - i) / 64] |= Word(cells[first + i]) << ((count - 1 - i) % 64);
    return as_number(bits, limits);
}

Num diagonal_period(const Diagonal &d, Limits &) { return d.period; }
Num diagonal_transient(const Diagonal &d, Limits &) { return d.start - d.first_row; }
Num periodic_part(const Diagonal &d, Limits &limits) { return bits_as_number(d.cells, d.start - d.first_row, d.period, limits); }
Num transient_part(const Diagonal &d, Limits &limits) {
    return d.start == d.first_row ? Num(-1) : bits_as_number(d.cells, 0, d.start - d.first_row, limits);
}

NativeSequence of_diagonals(int id, Num (*read)(const Diagonal &, Limits &), const string &what) {
    auto list = [=](ll n, Limits &limits) {
        vector<Num> all;
        Diagonal two_before, before;
        for (ll p = 0; p < n; p++) {
            Diagonal next = next_diagonal(p, two_before, before, limits);
            all.push_back(read(next, limits));
            two_before = std::move(before), before = std::move(next);
        }
        return all;
    };
    return from_list(id, 1, 20000, list, "Follows each diagonal from the left of Rule 30 until it has to repeat, and " + what + ".");
}

// Diagonal p from the right: https://oeis.org/A364773. Its next cell is R(p, r + 1) = R(p, r) xor (R(p - 1, r) or
// R(p - 2, r)). The cells R(0, r), ..., R(p, r) decide those in row r + 1, and the other way around, so the diagonals repeat
// from the start. If the last two repeat after q rows, this one does after q or 2q.
vector<Num> right_periods(ll n, bool as_digits, Limits &limits) {
    vector<Num> all;
    vector<char> two_before{0}, before{0};  // from row 0 on, or from the first row of the diagonal
    ll two_before_row = 0, before_row = 0;
    auto cell_of = [](const vector<char> &cells, ll first_row, ll row) {
        return row >= first_row && cells[(row - first_row) % (ll)cells.size()];
    };
    for (ll p = 0; p < n; p++) {
        const ll first_row = (p + 1) / 2, common = max((ll)two_before.size(), (ll)before.size());
        limits.check_digits((as_digits ? 1 : 0.30103) * (double)common);
        auto changes = [&](ll row) { return cell_of(before, before_row, row) || cell_of(two_before, two_before_row, row); };
        vector<char> cells{p == 0 || changes(first_row - 1)};
        while ((ll)cells.size() < 2 * common)
            cells.push_back(cells.back() != changes(first_row + (ll)cells.size() - 1));
        limits.tick(20 * common);
        while (cells.size() > 1 && equal(cells.begin(), cells.begin() + (ll)cells.size() / 2, cells.begin() + (ll)cells.size() / 2))
            cells.resize(cells.size() / 2);
        if (as_digits) {
            string text;
            for (char cell : cells) text += cell ? '1' : '0';
            all.push_back(Num(text));
        } else all.push_back(bits_as_number(cells, 0, (ll)cells.size(), limits));
        two_before = std::move(before), two_before_row = before_row;
        before = std::move(cells), before_row = first_row;
    }
    return all;
}

// ---- Rule 90 and Rule 150, from polynomials ----

// Row n of Rule 60, Pascal's triangle modulo 2, is (1 + x)^n. https://oeis.org/A101692 has the coefficients 0 to n of row
// 2n + 2, and https://oeis.org/A245191 the others from n + 2 on: with Rule 90 and an OFF cell that never changes at the edge,
// the pattern is half of the one from two ON cells, on both sides of that cell.
Bits even_row_of_pascal(const Num &n, Limits &limits) {
    limits.check_digits(n.is_small() ? 0.30103 * (double)n.small() : 1e30);
    return times_power({1}, {0, 1}, 2 * n.small() + 2, limits);
}
Num modular_binomial_sum(const Num &n, Limits &limits) {
    const Bits row = even_row_of_pascal(n, limits);
    return as_number(part_of(row, 0, n.small() + 1), limits);
}
Num one_sided_rule_90(const Num &n, Limits &limits) {
    const Bits row = even_row_of_pascal(n, limits);
    return as_number(part_of(row, n.small() + 2, n.small() + 1), limits);
}

// https://oeis.org/A118110: row n is (1 + x + x^2)^n modulo 2
Num rule_150_in_binary(const Num &n, Limits &limits) {
    limits.check_digits(n.is_small() ? 2 * (double)n.small() + 1 : 1e30);
    return in_binary(times_power({1}, {0, 1, 2}, n.small(), limits), 2 * n.small() + 1, limits);
}

// ---- other automata, row by row ----

// "next" makes row + 1 from the row, with the rightmost cell of row r in place 0. row 0 is a single ON cell.
using NextRow = void (*)(Bits &cells, Bits &above, ll row);
using ReadRow = Num (*)(const Bits &cells, ll row, Limits &limits);

NativeSequence other_rows(int id, NextRow next, ReadRow read, const string &method) {
    auto list = [=](ll n, Limits &limits) {
        vector<Num> all;
        Bits cells{1}, above{0};
        for (ll row = 0;; row++) {
            all.push_back(read(cells, row, limits));
            if (row == n) return all;
            next(cells, above, row);
            limits.tick(3 * (ll)cells.size());
        }
    };
    const ComputeOne one = [=](const Num &n, Limits &limits) {
        Bits cells{1}, above{0};
        for (ll row = 0; row < n.small(); row++) next(cells, above, row), limits.tick(3 * (ll)cells.size());
        return read(cells, n.small(), limits);
    };
    return {.id = id, .offset = 0, .largest = LAST_ROW / 2, .compute = one, .method = method, .list = list, .slow_alone = true};
}

Num ones_there(const Bits &cells, ll, Limits &) { return ones_in(cells); }
Num as_decimal(const Bits &cells, ll, Limits &limits) { return as_number(cells, limits); }
Num as_binary(const Bits &cells, ll, Limits &limits) {
    ll count = 64 * (ll)cells.size();
    while (count > 1 && !bit(cells, count - 1)) count--;
    return in_binary(cells, count, limits);
}

// The reversible automata RCA(1), RCA(2) and RCA(3) of https://oeis.org/A284247, A284234 and A284209. The new row is the sum
// of the one before, for so many neighbors above each cell, and of the one two before, modulo 2. As polynomials,
// g(n + 1) = (1 + ... + x^(neighbors - 1)) g(n) + x^2 g(n - 1). The first one keeps the places of the cells above.
template <int neighbors>
void next_reversible(Bits &cells, Bits &above, ll row) {
    const size_t words = 2 * (row + 1) / 64 + 1;
    Bits next(words);
    for (size_t i = 0; i < words; i++) {
        next[i] = shifted(above, i, 2);
        for (int shift = 0; shift < neighbors; shift++) next[i] ^= shifted(cells, i, shift);
    }
    above = std::move(cells), cells = std::move(next);
}

// https://oeis.org/A393631, Code 10: ON if 1 or 3 of the five cells above it are. So an odd number, but not all five.
void next_code_10(Bits &cells, Bits &, ll row) {
    Bits next(4 * (row + 1) / 64 + 1);
    for (size_t i = 0; i < next.size(); i++) {
        Word odd = 0, all = ~Word(0);
        for (int shift = 0; shift < 5; shift++) odd ^= shifted(cells, i, shift), all &= shifted(cells, i, shift);
        next[i] = odd & ~all;
    }
    cells = std::move(next);
}

// https://oeis.org/A393632: the OFF cells around the middle. The rows are symmetric.
Num gap_around_middle(const Bits &cells, ll row, Limits &) {
    ll place = 2 * row;
    while (!bit(cells, place)) place--;
    const ll off = 2 * row - place;
    return max(2 * off - 1, 0LL);
}

NativeSequence code_10_triangle() {  // row r has 4r + 1 cells, so r (2r - 1) before it
    const ComputeOne one = [](const Num &n, Limits &limits) -> Num {
        ll row = 0;
        for (Bits cells{1}, unused;; row++) {
            if (n.small() < (row + 1) * (2 * row + 1)) return bit(cells, n.small() - row * (2 * row - 1));
            next_code_10(cells, unused, row);
            limits.tick(5 * (ll)cells.size());
        }
    };
    const ComputeAll list = [](ll n, Limits &limits) {
        vector<Num> all;
        Bits cells{1}, unused;
        for (ll row = 0;; row++) {
            limits.tick(4 * row + 1);
            for (ll place = 0; place <= 4 * row; place++) {
                all.push_back(bit(cells, place));
                if ((ll)all.size() == n + 1) return all;
            }
            next_code_10(cells, unused, row);
        }
    };
    return {.id = 393631, .offset = 0, .largest = 20000000000, .compute = one,
            .method = "Runs the automaton from a single cell, 64 cells at a time. Each row lists all its cells.", .list = list,
            .list_up_to = 10000000};
}

// https://oeis.org/A309441: a new cell is between the second and third of the four above it, and is ON for 1100, 0100, 0011
// and 0010. So exactly one of the middle two is ON: the second one with the fourth OFF, or the third one with the first OFF.
void next_honeycomb(Bits &cells, Bits &, ll row) {
    Bits next((row + 2) / 64 + 1);
    for (size_t i = 0; i < next.size(); i++) {
        // the new cell in place i is between the old ones in place i - 1 (third) and i (second)
        const Word second = shifted(cells, i, 0), third = shifted(cells, i, 1), fourth = shifted(cells, i, 2);
        const Word after = i + 1 < cells.size() ? cells[i + 1] : 0;
        const Word first = second >> 1 | after << 63;
        next[i] = (second & ~third & ~fourth) | (third & ~second & ~first);
    }
    cells = std::move(next);
}

// https://oeis.org/A263175: an OFF cell turns ON if exactly one of its two neighbors is. An ON cell stays ON if the number of
// its neighbors that are ON is even in an even place, and odd in an odd one. Place 0 there is the middle, so place r in row r.
void next_with_places(Bits &cells, Bits &, ll row) {
    Bits next(2 * (row + 1) / 64 + 1);
    const Word even = (row + 1) % 2 ? 0xaaaaaaaaaaaaaaaa : 0x5555555555555555;
    for (size_t i = 0; i < next.size(); i++) {
        const Word own = shifted(cells, i, 1), one_neighbor = shifted(cells, i, 0) ^ shifted(cells, i, 2);
        next[i] = one_neighbor ^ (own & even);
    }
    cells = std::move(next);
}

// https://oeis.org/A253091 and A255285: the coefficients of (1 + 2x)^n modulo 3 as digits, from the constant term on, or from
// the other end. That of x^k is 2^k binomial(n, k), and binomials modulo 3 are products over the digits in base 3 (Lucas).
template <bool from_the_end>
Num powers_modulo_3(const Num &n, Limits &limits) {
    limits.check_digits(n.is_small() ? (double)n.small() + 1 : 1e30);
    constexpr int SMALL[3][3]{{1, 0, 0}, {1, 1, 0}, {1, 2, 1}};
    string text;
    for (ll k = 0; k <= n.small(); k++) {
        int value = k % 2 ? 2 : 1;
        for (ll row = n.small(), place = k; row; row /= 3, place /= 3) value = value * SMALL[row % 3][place % 3] % 3;
        text += (char)('0' + value);
        limits.tick(20);
    }
    if (from_the_end) reverse(text.begin(), text.end());
    return Num(text);
}

// https://oeis.org/A300997: one cell has the mass n. In each step, every cell gives half of its mass, rounded down, to the one
// on its right. How many steps are there until no cell has more than 1?
Num steps_of_mass(const Num &n, Limits &limits) {
    vector<ll> mass(n.small() + 2);
    mass[0] = n.small();
    ll first = 0, last = 0;  // the cells with more than 1 are among these
    for (ll steps = 0;; steps++) {
        while (first <= last && mass[first] <= 1) first++;
        if (first > last) return steps;
        ll given = 0;
        for (ll i = first; i <= last || given; i++) {
            const ll gives = mass[i] / 2;
            mass[i] += given - gives;
            given = gives, last = max(last, i);
        }
        limits.tick(last - first + 1);
    }
}

// ---- diffusion ----

// https://oeis.org/A359303: ON cells on the left and OFF cells on the right mix. A cell that is ON goes to an OFF neighbor on
// one side if the other neighbor is ON. If two want to go to the same cell, neither does. Bits are from left to right here.
class Diffusion {
public:
    Diffusion(ll last, Limits &limits): limits(limits), middle(last + 66), cells(2 * middle / 64 + 2) {
        for (ll place = 0; place < middle; place++) cells[place / 64] |= Word(1) << (place % 64);
    }
    void next() {
        // both ends stay the same, so the words there don't have to be right
        Bits after = cells;
        Word go_right_before = 0;  // of the word before
        for (size_t i = 1; i + 1 < cells.size(); i++) {
            const Word right = moving_right(i), left = moving_left(i);
            const Word from_left = right << 1 | go_right_before >> 63, from_right = left >> 1 | moving_left(i + 1) << 63;
            const Word both = from_left & from_right;  // these cells stay OFF, and those next to them stay ON
            const Word next_both = both_into(i + 1), last_both = both_into(i - 1);
            const Word leaving = (right & ~(both >> 1 | next_both << 63)) | (left & ~(both << 1 | last_both >> 63));
            after[i] = (cells[i] & ~leaving) | (from_left ^ from_right);
            go_right_before = right;
        }
        limits.tick(6 * (ll)cells.size());
        cells = std::move(after);
    }
    Num right_half() const { return as_number(part_of(cells, middle, 64 * (ll)cells.size() - middle), limits); }
    Num left_half() const {  // the OFF cells there, from the middle on
        Bits bits(middle / 64 + 1);
        for (ll i = 0; i < middle; i++) bits[i / 64] |= Word(!bit(cells, middle - 1 - i)) << (i % 64);
        return as_number(bits, limits);
    }
    Num after_first_off() const {
        ll place = 0;
        while (bit(cells, place)) place++;
        return as_number(part_of(cells, place + 1, 64 * (ll)cells.size() - place - 1), limits);
    }

private:
    Word word(size_t i) const { return i < cells.size() ? cells[i] : 0; }
    Word left_of(size_t i) const { return word(i) << 1 | (i ? word(i - 1) >> 63 : 1); }  // the neighbors on the left
    Word right_of(size_t i) const { return word(i) >> 1 | word(i + 1) << 63; }
    Word moving_right(size_t i) const { return word(i) & left_of(i) & ~right_of(i); }
    Word moving_left(size_t i) const { return word(i) & right_of(i) & ~left_of(i); }
    Word both_into(size_t i) const {
        const Word from_left = moving_right(i) << 1 | (i ? moving_right(i - 1) >> 63 : 0);
        return from_left & (moving_left(i) >> 1 | moving_left(i + 1) << 63);
    }

    Limits &limits;
    ll middle;  // the first cell that was OFF
    Bits cells;
};

NativeSequence diffusion(int id, ll offset, Num (Diffusion::*read)() const) {
    auto list = [=](ll n, Limits &limits) {
        Diffusion state(n, limits);
        vector<Num> all;
        for (ll step = 0; step <= n; step++) {
            if (step) state.next();
            if (step >= offset) all.push_back((state.*read)());
        }
        return all;
    };
    return from_list(id, offset, 10000, list, "Moves the cells step by step, 64 at a time.");
}

// ---- automata where cells have numbers, or that aren't on a line ----

// https://oeis.org/A323179: the pattern of Rule 30, but an ON cell has the sum of the three above it.
vector<Num> accumulating_rule_30(ll n, Limits &limits) {
    vector<Num> all, row{1};
    while (true) {
        for (const Num &cell : row) {
            all.push_back(cell);
            if ((ll)all.size() == n + 1) return all;
        }
        vector<Num> next;
        auto above = [&](ll i) { return i >= 0 && i < (ll)row.size() ? row[i] : Num(0); };
        const Num zero = 0;
        for (ll i = 0; i < (ll)row.size() + 2; i++) {
            const Num left = above(i - 2), middle = above(i - 1), right = above(i);
            const bool stays = left == zero || (middle == zero && right == zero);
            next.push_back(stays ? left + middle + right : zero);
        }
        limits.tick(20 * (ll)next.size());
        row = std::move(next);
    }
}

// https://oeis.org/A323110: a cell of the square grid gets the sum of itself and its four neighbors, or 0 if that is even. The
// term is the sum of all cells.
vector<Num> even_becomes_zero(ll n, Limits &limits) {
    const ll width = 2 * n + 3;
    vector<Num> cells(width * width), next = cells, all{1};
    const ll middle = width * width / 2;
    cells[middle] = 1;
    for (ll stage = 1; stage <= n; stage++) {
        Num sum = 0;
        for (ll down = -stage; down <= stage; down++)
            for (ll right = -(stage - abs(down)); right <= stage - abs(down); right += 1) {
                const ll cell = middle + down * width + right;
                Num value = cells[cell] + cells[cell - 1] + cells[cell + 1] + cells[cell - width] + cells[cell + width];
                if (!value.is_odd()) value = 0;
                sum = sum + value;
                next[cell] = value;
            }
        limits.tick(40 * stage * stage);
        swap(cells, next);
        all.push_back(sum);
    }
    return all;
}

// https://oeis.org/A138276 and A138277: Rule 150 on a tree where every node has 3 or 4 neighbors. A new node is the sum of
// itself and its neighbors modulo 2. All nodes at the same distance from the first one have the same state, and there are
// k (k - 1)^(d - 1) at the distance d.
template <int neighbors>
vector<Num> on_tree(ll n, Limits &limits) {
    vector<char> states(n + 3);
    states[0] = 1;
    vector<Num> all;
    for (ll stage = 0;; stage++) {
        Num sum = 0;
        for (ll d = stage; d > 0; d--) sum = sum * (neighbors - 1) + states[d];
        all.push_back(sum * neighbors + states[0]);
        if (stage == n) return all;
        vector<char> next(states.size());
        next[0] = (states[0] + neighbors * states[1]) % 2;
        for (ll d = 1; d <= stage + 1; d++) next[d] = (states[d] + states[d - 1] + (neighbors - 1) * states[d + 1]) % 2;
        states = std::move(next);
        limits.tick(20 * stage + 1);
    }
}

}  // namespace

vector<NativeSequence> automaton_rows() {
    const string column = "Runs Rule 30 from a single cell, 64 cells at a time, and looks at the middle column.";
    return {
        // https://oeis.org/A226474, 1 where the middle cell of Rule 30 is OFF, and the columns next to it
        row_function(226474, 0, 0, 30, middle_off, "says if the middle cell is OFF"),
        row_function(328100, 2, 0, 30, two_right_of_middle, "reads the cell two places to the right of the middle"),
        row_function(328101, 1, 0, 30, right_of_middle, "reads the cell on the right of the middle"),
        row_function(328102, 1, 0, 30, left_of_middle, "reads the cell on the left of the middle"),
        from_list(327980, 1, 140000, rows_with<false, true>, column),
        from_list(327981, 1, 140000, rows_with<true, true>, column),
        from_list(327984, 1, 140000, rows_with<true, false>, column),
        from_list(327985, 1, 140000, rows_with<false, false>, column),
        from_list(327983, 1, 140000, runs_in_middle, column),
        from_list(365254, 0, 80000, middle_as_constant, "Runs Rule 30, and converts the middle column from binary to decimal."),
        // rows of Rule 30: https://oeis.org/A245549, https://oeis.org/A226482
        row_function(245549, 0, 0, 30, row_in_binary, "writes the cells of the row as digits"),
        row_function(110266, 1, 1, 30, on_blocks, "counts the blocks of ON cells"),
        row_function(226482, 0, 0, 30, all_runs, "counts the runs of cells with the same state"),
        row_function(319611, 0, 0, 30, gaps, "counts the gaps between ON cells"),
        row_function(100053, 0, 0, 30, longest_gap, "finds the longest run of OFF cells between ON cells"),
        run_table(226481, 0, 30, false, 40000000000),
        run_table(185587, 1, 18, true, 380000000),
        // https://oeis.org/A327971 to A327976, https://oeis.org/A328103, and how many cells they have
        comparison(327971, {86, 0}, as_cells, "takes the cells that differ as a number"),
        comparison(327972, {150, 0}, as_cells, "takes the cells that differ as a number"),
        comparison(328103, {124, 0}, as_cells, "takes the cells that differ as a number"),
        comparison(327973, {30, 1}, as_cells, "takes the cells that differ as a number"),
        comparison(327976, {86, 1}, as_cells, "takes the cells that differ as a number"),
        comparison(327974, {30, 1}, in_the_middle, "says if the middle cells differ"),
        comparison(328106, {86, 0}, how_many, "counts the cells that differ"),
        comparison(328109, {124, 0}, how_many, "counts the cells that differ"),
        comparison(328107, {30, 1}, how_many, "counts the cells that differ"),
        comparison(328108, {86, 1}, how_many, "counts the cells that differ"),
        row_function(328104, 0, 0, 30, with_neighbors_number, "turns ON the left neighbors of all ON cells"),
        row_function(328105, 0, 0, 30, with_neighbors_count, "counts the ON cells and their left neighbors"),
        // diagonals of Rule 30
        diagonal_table(363343, false),
        diagonal_table(363344, true),
        of_diagonals(363345, diagonal_period, "takes the period"),
        of_diagonals(363346, diagonal_transient, "counts the cells before the first period"),
        of_diagonals(364240, periodic_part, "takes the first period as a number"),
        of_diagonals(364241, transient_part, "takes the cells before the first period as a number"),
        from_list(364773, 1, 50, [](ll n, Limits &limits) { return right_periods(n, true, limits); },
                  "Follows each diagonal from the right of Rule 30 for one period."),
        from_list(364774, 1, 54, [](ll n, Limits &limits) { return right_periods(n, false, limits); },
                  "Follows each diagonal from the right of Rule 30 for one period."),
        {118110, 0, nullopt, rule_150_in_binary, "Calculates (1 + x + x^2)^n modulo 2 from n in binary."},
        {101692, 0, nullopt, modular_binomial_sum, "Calculates (1 + x)^(2n + 2) modulo 2 from n in binary, and takes one half."},
        {245191, 0, nullopt, one_sided_rule_90, "Calculates (1 + x)^(2n + 2) modulo 2 from n in binary, and takes one half."},
        // reversible automata: https://oeis.org/A284247, https://oeis.org/A283324, https://oeis.org/A284208
        other_rows(284247, next_reversible<1>, as_binary, "Runs the automaton row by row, 64 cells at a time."),
        other_rows(283324, next_reversible<2>, ones_there, "Runs the automaton row by row, 64 cells at a time, and counts the ON cells."),
        other_rows(284232, next_reversible<2>, as_binary, "Runs the automaton row by row, 64 cells at a time."),
        other_rows(284234, next_reversible<2>, as_decimal, "Runs the automaton row by row, 64 cells at a time."),
        other_rows(284208, next_reversible<3>, as_binary, "Runs the automaton row by row, 64 cells at a time."),
        other_rows(284209, next_reversible<3>, as_decimal, "Runs the automaton row by row, 64 cells at a time."),
        code_10_triangle(),
        other_rows(393632, next_code_10, gap_around_middle, "Runs the automaton row by row, 64 cells at a time, and measures the gap in the middle."),
        other_rows(309441, next_honeycomb, ones_there, "Runs the automaton row by row, 64 cells at a time, and counts the ON cells."),
        other_rows(263175, next_with_places, ones_there, "Runs the automaton row by row, 64 cells at a time, and counts the ON cells."),
        // https://oeis.org/A360141 and A360142
        diffusion(359303, 1, &Diffusion::after_first_off),
        diffusion(360141, 0, &Diffusion::right_half),
        diffusion(360142, 0, &Diffusion::left_half),
        {253091, 0, nullopt, powers_modulo_3<false>, "Calculates the binomials modulo 3 from their digits in base 3."},
        {255285, 0, nullopt, powers_modulo_3<true>, "Calculates the binomials modulo 3 from their digits in base 3."},
        {300997, 1, 20000, steps_of_mass, "Moves the masses step by step."},
        from_list(323179, 0, 250000, accumulating_rule_30, "Adds up the three cells above where Rule 30 turns a cell ON."),
        from_list(323110, 0, 150, even_becomes_zero, "Adds up the neighbors of each cell on the grid, stage by stage."),
        // The term of A138276 for n = 12 is wrong in the OEIS, see D35
        from_list(138276, 0, 3000, on_tree<3>, "Runs the automaton for one node at each distance from the first one, and counts them all."),
        from_list(138277, 0, 3000, on_tree<4>, "Runs the automaton for one node at each distance from the first one, and counts them all."),
    };
}
