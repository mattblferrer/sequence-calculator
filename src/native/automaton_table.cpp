// Table-driven cellular automata for web/data/tables (kind "automaton").
//
// Each row gives one of three families in its "coefficients" column:
//   1d <rule> <reading> [shift]   elementary 1D automaton (rule 0..255) from a single cell
//   2d <rule> <reading> [shift]   2D 5-neighbor outer totalistic automaton (rule 0..1023) from a single ON cell
//   odd <mask>                    2D 3x3 parity ("OddRule") automaton (9-bit mask 0..511) from a single ON cell

#include <array>
#include <bit>
#include <sstream>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using Word = uint64_t;
using Bits = vector<Word>;

constexpr ll LAST_ROW_1D = 300000;   // 2 to 5 seconds for a 1D elementary automaton
constexpr ll LAST_STAGE_2D = 2500;   // about 1 to 3 seconds for a 2D outer totalistic automaton

Word tail_mask(ll count) {
    const int tail = (int)(count % 64);
    return tail ? (Word(1) << tail) - 1 : ~Word(0);
}

bool get_bit(const Bits &bits, ll index) { return bits[index / 64] >> (index % 64) & 1; }

// Bits [0, count) read as a base-10 integer of 0 and 1 digits.
// msb_first = true reads bit 0 as the leading digit; false reads bit (count - 1) as the leading digit.
Num bits_as_decimal(const Bits &bits, ll count, bool msb_first, Limits &limits) {
    ll first = -1;
    if (msb_first) {
        for (ll i = 0; i < count; i++)
            if (get_bit(bits, i)) {
                first = i;
                break;
            }
        if (first < 0) return 0;
        limits.check_digits((double)(count - first));
        string text;
        text.reserve((size_t)(count - first));
        for (ll i = first; i < count; i++) text += get_bit(bits, i) ? '1' : '0';
        return Num(text);
    }
    for (ll i = count - 1; i >= 0; i--)
        if (get_bit(bits, i)) {
            first = i;
            break;
        }
    if (first < 0) return 0;
    limits.check_digits((double)(first + 1));
    string text;
    text.reserve((size_t)(first + 1));
    for (ll i = first; i >= 0; i--) text += get_bit(bits, i) ? '1' : '0';
    return Num(text);
}

// Bits [0, count) read as a base-2 integer.
// msb_first = true puts bit 0 as the highest bit; false puts bit (count - 1) as the highest bit.
Num bits_as_binary(const Bits &bits, ll count, bool msb_first, Limits &limits) {
    if (count <= 0) return 0;
    Bits ordered((size_t)((count + 63) / 64));
    ll highest = -1;
    if (msb_first) {
        for (ll i = 0; i < count; i++)
            if (get_bit(bits, i)) {
                const ll pos = count - 1 - i;
                ordered[pos / 64] |= Word(1) << (pos % 64);
                highest = max(highest, pos);
            }
    }
    else {
        const size_t full = (size_t)((count + 63) / 64);
        for (size_t i = 0; i < full; i++) ordered[i] = bits[i];
        ordered.back() &= tail_mask(count);
        for (size_t i = full; i > 0; i--)
            if (ordered[i - 1]) {
                highest = (ll)(i - 1) * 64 + 63 - countl_zero(ordered[i - 1]);
                break;
            }
    }
    if (highest < 0) return 0;
    limits.check_digits(0.30103 * (double)(highest + 1));
    const size_t used = (size_t)(highest / 64 + 1);
    vector<ll> halves;
    halves.reserve(2 * used);
    for (size_t i = 0; i < used; i++) {
        halves.push_back((ll)(ordered[i] & 0xffffffff));
        halves.push_back((ll)(ordered[i] >> 32));
    }
    if (halves.back() == 0) halves.pop_back();
    return from_base(halves, 1LL << 32, limits);
}

// ---- 1D elementary cellular automata (rules 0..255) ----

// Row r has 2r + 1 cells. Bit 0 is the rightmost cell and bit 2r is the leftmost cell.
class LineAutomaton {
public:
    LineAutomaton(int rule, bool inverted, Limits &limits): limits(limits), cells{inverted ? ~Word(1) : Word(1)},
                                                            outside(inverted ? ~Word(0) : Word(0)) {
        for (int i = 0; i < 8; i++) {
            bool odd = false;
            for (int j = 0; j < 8; j++) odd ^= (i & j) == j && (rule >> j & 1);
            product[i] = odd ? ~Word(0) : Word(0);
        }
    }

    void next() {
        row++;
        const size_t words = (size_t)(2 * row / 64 + 1);
        cells.resize(words, outside);
        above.swap(cells);
        cells.resize(words);
        for (size_t i = 0; i < words; i++) {
            const Word before = i ? above[i - 1] : outside;
            cells[i] = step(above[i], above[i] << 1 | before >> 63, above[i] << 2 | before >> 62);
        }
        outside = step(outside, outside, outside);
        limits.tick((ll)words);
    }

    ll number() const { return row; }
    bool cell(ll place) const { return get_bit(cells, place); }  // 0 is rightmost, row is middle, 2*row is leftmost
    bool middle() const { return cell(row); }
    const Bits &raw() const { return cells; }

    ll count_on() const {
        const ll width = 2 * row + 1;
        const size_t words = (size_t)((width + 63) / 64);
        ll ones = 0;
        for (size_t i = 0; i + 1 < words; i++) ones += popcount(cells[i]);
        return ones + popcount(cells[words - 1] & tail_mask(width));
    }

private:
    Word step(Word left, Word mid, Word right) const {
        return product[0] ^ (product[1] & right) ^ (mid & (product[2] ^ (product[3] & right))) ^
               (left & (product[4] ^ (product[5] & right) ^ (mid & (product[6] ^ (product[7] & right)))));
    }

    Limits &limits;
    array<Word, 8> product;
    ll row = 0;
    Bits cells, above;
    Word outside = 0;
};

enum class Read1D { Triangle, TriangleInv, RowBin, RowDec, On, Off, SumOn, SumOff, DiffOn, Mid, MidBin, MidDec, SumMid };

Read1D parse_read_1d(const string &name) {
    if (name == "triangle") return Read1D::Triangle;
    if (name == "triangle_inv") return Read1D::TriangleInv;
    if (name == "row_bin") return Read1D::RowBin;
    if (name == "row_dec") return Read1D::RowDec;
    if (name == "on") return Read1D::On;
    if (name == "off") return Read1D::Off;
    if (name == "sum_on") return Read1D::SumOn;
    if (name == "sum_off") return Read1D::SumOff;
    if (name == "diff_on") return Read1D::DiffOn;
    if (name == "mid") return Read1D::Mid;
    if (name == "mid_bin") return Read1D::MidBin;
    if (name == "mid_dec") return Read1D::MidDec;
    if (name == "sum_mid") return Read1D::SumMid;
    throw runtime_error("unknown 1d reading " + name);
}

string describe_1d(int rule, Read1D reading) {
    const string prefix = "Runs elementary Rule " + std::to_string(rule) + " from a single cell, 64 cells at a time, and ";
    switch (reading) {
        case Read1D::Triangle: return prefix + "lists all cells of each row.";
        case Read1D::TriangleInv: return prefix + "lists all cells of each row, starting from an OFF cell in an ON background.";
        case Read1D::RowBin: return prefix + "reads the row as binary digits in base 10.";
        case Read1D::RowDec: return prefix + "reads the row in binary.";
        case Read1D::On: return prefix + "counts the ON cells.";
        case Read1D::Off: return prefix + "counts the OFF cells.";
        case Read1D::SumOn: return prefix + "adds up the ON cells over all rows so far.";
        case Read1D::SumOff: return prefix + "adds up the OFF cells over all rows so far.";
        case Read1D::DiffOn: return prefix + "takes the change in ON cells to the next row.";
        case Read1D::Mid: return prefix + "reads the middle cell.";
        case Read1D::MidBin: return prefix + "reads the middle column as binary digits in base 10.";
        case Read1D::MidDec: return prefix + "reads the middle column in binary.";
        case Read1D::SumMid: return prefix + "counts the ON cells in the middle column.";
    }
    return prefix + "reads the row.";
}

NativeSequence make_1d(ll offset, int rule, Read1D reading, ll shift) {
    if (rule < 0 || rule > 255) throw runtime_error("1d rule out of range");
    const string method = describe_1d(rule, reading);
    if (reading == Read1D::Triangle || reading == Read1D::TriangleInv) {
        const bool inverted = reading == Read1D::TriangleInv;
        const ComputeOne one = [=](const Num &n, Limits &limits) -> Num {
            const ll index = n.small() - offset;
            const ll row = isqrt(index), col = index - row * row;
            LineAutomaton line(rule, inverted, limits);
            while (line.number() < row) line.next();
            return line.cell(2 * row - col);
        };
        const ComputeAll list = [=](ll n, Limits &limits) {
            const size_t count = (size_t)(n - offset + 1);
            vector<Num> all;
            all.reserve(count);
            for (LineAutomaton line(rule, inverted, limits);; line.next()) {
                const ll width = 2 * line.number() + 1;
                limits.tick(width);
                for (ll col = 0; col < width; col++) {
                    all.push_back(line.cell(width - 1 - col));
                    if (all.size() == count) return all;
                }
            }
        };
        const ll rows = LAST_ROW_1D + 1;
        return {.offset = offset, .largest = offset + rows * rows - 1, .compute = one, .method = method,
                .list = list, .list_up_to = 10000000};
    }

    auto run = [=](ll from_n, ll to_n, bool keep_all, Limits &limits) {
        const ll last_row = to_n - shift + (reading == Read1D::DiffOn ? 1 : 0);
        if (reading == Read1D::RowBin) limits.check_digits((double)(2 * max(last_row, 0LL) + 1));
        else if (reading == Read1D::RowDec) limits.check_digits(0.30103 * (double)(2 * max(last_row, 0LL) + 1));
        else if (reading == Read1D::MidBin) limits.check_digits((double)(max(last_row, 0LL) + 1));
        else if (reading == Read1D::MidDec) limits.check_digits(0.30103 * (double)(max(last_row, 0LL) + 1));

        LineAutomaton line(rule, false, limits);
        Bits middle_bits((size_t)(max(last_row, 0LL) / 64 + 1));
        ll total = 0, prev_on = 0;
        vector<Num> out;
        if (keep_all) out.reserve((size_t)(to_n - from_n + 1));

        auto record = [&](ll r) -> Num {
            if (r < 0) return 0;
            const ll width = 2 * r + 1;
            switch (reading) {
                case Read1D::RowBin: return bits_as_decimal(line.raw(), width, false, limits);
                case Read1D::RowDec: return bits_as_binary(line.raw(), width, false, limits);
                case Read1D::On: return line.count_on();
                case Read1D::Off: return width - line.count_on();
                case Read1D::SumOn:
                case Read1D::SumOff:
                case Read1D::SumMid: return total;
                case Read1D::DiffOn: return line.count_on() - prev_on;
                case Read1D::Mid: return line.middle();
                case Read1D::MidBin: return bits_as_decimal(middle_bits, r + 1, true, limits);
                case Read1D::MidDec: return bits_as_binary(middle_bits, r + 1, true, limits);
                default: return 0;
            }
        };

        // Process row 0 before advancing
        auto update_state = [&](ll r) {
            if (reading == Read1D::SumOn) total += line.count_on();
            else if (reading == Read1D::SumOff) total += (2 * r + 1) - line.count_on();
            else if (reading == Read1D::SumMid) total += line.middle();
            else if (reading == Read1D::MidBin || reading == Read1D::MidDec) {
                if (line.middle()) middle_bits[r / 64] |= Word(1) << (r % 64);
            }
        };

        if (last_row >= 0) update_state(0);
        ll current = 0;
        for (ll n = from_n; n <= to_n; n++) {
            const ll target = n - shift + (reading == Read1D::DiffOn ? 1 : 0);
            while (current < target) {
                if (reading == Read1D::DiffOn) prev_on = line.count_on();
                line.next();
                current++;
                update_state(current);
            }
            if (keep_all || n == to_n) {
                if (reading == Read1D::DiffOn && target == 0) prev_on = 0;
                out.push_back(record(target));
            }
        }
        return out;
    };

    const bool big_terms = reading == Read1D::RowBin || reading == Read1D::RowDec ||
                           reading == Read1D::MidBin || reading == Read1D::MidDec;
    const ComputeOne one = [=](const Num &n, Limits &limits) { return run(n.small(), n.small(), false, limits)[0]; };
    const ComputeAll list = [=](ll n, Limits &limits) { return run(offset, n, true, limits); };
    return {.offset = offset, .largest = shift + LAST_ROW_1D, .compute = one, .method = method,
            .list = list, .list_up_to = big_terms ? 2000 : LLONG_MAX, .slow_alone = true};
}

// ---- 2D 5-neighbor outer totalistic cellular automata (rules 0..1023) ----

// Simulates the first quadrant (x >= 0, y >= 0) using 4-fold symmetry: cell(-x, y) = cell(x, y) and cell(x, -y) = cell(x, y).
// Invariant: at stage s, rows[0..s] has words = s/64 + 1 words per row, and every bit x > s in the last word holds "outside".
class GridAutomaton {
public:
    GridAutomaton(int rule, Limits &limits): rule(rule), limits(limits), rows{{Word(1)}}, next_rows(1) {
        for (int k = 0; k < 5; k++) {
            off_mask[k] = (rule >> (2 * k) & 1) ? ~Word(0) : Word(0);
            on_mask[k] = (rule >> (2 * k + 1) & 1) ? ~Word(0) : Word(0);
        }
    }

    void next() {
        const ll ns = stage + 1;
        const size_t nwords = (size_t)(ns / 64 + 1);
        const bool next_outside = (rule >> (outside ? 9 : 0) & 1) != 0;
        const Word out_w = outside ? ~Word(0) : Word(0);
        const Word next_out_w = next_outside ? ~Word(0) : Word(0);
        const Word mask = tail_mask(ns + 1);

        next_rows.resize((size_t)(ns + 1));
        for (ll y = 0; y <= ns; y++) {
            next_rows[y].resize(nwords);
            const size_t y_up = (size_t)(y == 0 ? 1 : y - 1);
            const size_t y_dn = (size_t)(y + 1);
            const bool has_up = (ll)y_up <= stage;
            const bool has_c = y <= stage;
            const bool has_dn = (ll)y_dn <= stage;
            Word prev_c = 0;
            for (size_t w = 0; w < nwords; w++) {
                const bool in_w = w < words;
                const Word u = has_up && in_w ? rows[y_up][w] : out_w;
                const Word c = has_c && in_w ? rows[y][w] : out_w;
                const Word d = has_dn && in_w ? rows[y_dn][w] : out_w;
                const Word next_c = has_c && w + 1 < words ? rows[y][w + 1] : out_w;
                const Word l = w ? (c << 1 | prev_c >> 63) : (c << 1 | (c >> 1 & Word(1)));
                const Word r = c >> 1 | next_c << 63;
                next_rows[y][w] = step_word(c, u, d, l, r);
                prev_c = c;
            }
            next_rows[y][nwords - 1] = (next_rows[y][nwords - 1] & mask) | (next_out_w & ~mask);
        }
        rows.swap(next_rows);
        stage = ns;
        words = nwords;
        outside = next_outside;
        limits.tick((ns + 1) * (ll)nwords * 4);
    }

    ll number() const { return stage; }

    // Active cells in [-stage, stage] x [-stage, stage]
    ll count_on() const {
        const Word mask = tail_mask(stage + 1);
        auto row_ones = [&](ll y) {
            ll ones = 0;
            for (size_t w = 0; w + 1 < words; w++) ones += popcount(rows[y][w]);
            return ones + popcount(rows[y][words - 1] & mask);
        };
        const ll c00 = (ll)(rows[0][0] & 1);
        const ll axis = row_ones(0) - c00;
        ll interior = 0;
        for (ll y = 1; y <= stage; y++) interior += row_ones(y) - (ll)(rows[y][0] & 1);
        return c00 + 4 * axis + 4 * interior;
    }

    const Bits &x_axis() const { return rows[0]; }

    Bits diagonal() const {
        Bits diag(words);
        for (ll i = 0; i <= stage; i++)
            if (rows[i][i / 64] >> (i % 64) & 1) diag[i / 64] |= Word(1) << (i % 64);
        return diag;
    }

private:
    Word step_word(Word c, Word u, Word d, Word l, Word r) const {
        // 4-input bit-parallel adder producing 3-bit neighbor count (b2, b1, b0) in 0..4
        const Word s0 = u ^ d, c0 = u & d;
        const Word s1 = l ^ r, c1 = l & r;
        const Word b0 = s0 ^ s1;
        const Word k1 = s0 & s1;
        const Word b1 = c0 ^ c1 ^ k1;
        const Word b2 = (c0 & c1) | (k1 & (c0 ^ c1));
        const Word nb0 = ~b0, nb1 = ~b1, nb2 = ~b2;
        const Word m0 = nb2 & nb1 & nb0;
        const Word m1 = nb2 & nb1 & b0;
        const Word m2 = nb2 & b1 & nb0;
        const Word m3 = nb2 & b1 & b0;
        const Word m4 = b2;
        const Word if_on = (on_mask[0] & m0) | (on_mask[1] & m1) | (on_mask[2] & m2) | (on_mask[3] & m3) | (on_mask[4] & m4);
        const Word if_off = (off_mask[0] & m0) | (off_mask[1] & m1) | (off_mask[2] & m2) | (off_mask[3] & m3) | (off_mask[4] & m4);
        return (c & if_on) | (~c & if_off);
    }

    int rule;
    Limits &limits;
    array<Word, 5> off_mask, on_mask;
    vector<Bits> rows, next_rows;
    ll stage = 0;
    size_t words = 1;
    bool outside = false;
};

enum class Read2D { On, On2n, AltOnOff, Sum, Diff, XInBin, XOutBin, XInDec, XOutDec, DInBin, DOutBin, DInDec, DOutDec };

Read2D parse_read_2d(const string &name) {
    if (name == "on") return Read2D::On;
    if (name == "on_2n") return Read2D::On2n;
    if (name == "alt_on_off") return Read2D::AltOnOff;
    if (name == "sum") return Read2D::Sum;
    if (name == "diff") return Read2D::Diff;
    if (name == "x_in_bin") return Read2D::XInBin;
    if (name == "x_out_bin") return Read2D::XOutBin;
    if (name == "x_in_dec") return Read2D::XInDec;
    if (name == "x_out_dec") return Read2D::XOutDec;
    if (name == "d_in_bin") return Read2D::DInBin;
    if (name == "d_out_bin") return Read2D::DOutBin;
    if (name == "d_in_dec") return Read2D::DInDec;
    if (name == "d_out_dec") return Read2D::DOutDec;
    throw runtime_error("unknown 2d reading " + name);
}

string describe_2d(int rule, Read2D reading) {
    const string prefix = "Runs 2D 5-neighbor outer totalistic Rule " + std::to_string(rule) +
                          " in one quadrant using 4-fold symmetry, 64 cells at a time, and ";
    switch (reading) {
        case Read2D::On: return prefix + "counts the ON cells.";
        case Read2D::On2n: return prefix + "counts the ON cells at stage 2n.";
        case Read2D::AltOnOff: return prefix + "counts ON cells at even stages and OFF cells at odd stages.";
        case Read2D::Sum: return prefix + "adds up the ON cells over all stages so far.";
        case Read2D::Diff: return prefix + "takes the change in ON cells to the next stage.";
        case Read2D::XInBin: return prefix + "reads the x-axis from the edge to the origin as binary digits in base 10.";
        case Read2D::XOutBin: return prefix + "reads the x-axis from the origin to the edge as binary digits in base 10.";
        case Read2D::XInDec: return prefix + "reads the x-axis from the edge to the origin in binary.";
        case Read2D::XOutDec: return prefix + "reads the x-axis from the origin to the edge in binary.";
        case Read2D::DInBin: return prefix + "reads the diagonal from the corner to the origin as binary digits in base 10.";
        case Read2D::DOutBin: return prefix + "reads the diagonal from the origin to the corner as binary digits in base 10.";
        case Read2D::DInDec: return prefix + "reads the diagonal from the corner to the origin in binary.";
        case Read2D::DOutDec: return prefix + "reads the diagonal from the origin to the corner in binary.";
    }
    return prefix + "reads the grid.";
}

NativeSequence make_2d(ll offset, int rule, Read2D reading, ll shift) {
    if (rule < 0 || rule > 1023) throw runtime_error("2d rule out of range");
    const string method = describe_2d(rule, reading);
    auto stage_for = [=](ll n) {
        const ll s = n - shift;
        if (reading == Read2D::On2n) return 2 * s;
        if (reading == Read2D::Diff) return s + 1;
        return s;
    };

    auto run = [=](ll from_n, ll to_n, bool keep_all, Limits &limits) {
        GridAutomaton grid(rule, limits);
        ll total = grid.count_on(), prev_on = 0;
        vector<Num> out;
        if (keep_all) out.reserve((size_t)(to_n - from_n + 1));

        auto read_current = [&](ll s) -> Num {
            if (s < 0) return 0;
            switch (reading) {
                case Read2D::On:
                case Read2D::On2n: return grid.count_on();
                case Read2D::AltOnOff: {
                    const ll on = grid.count_on();
                    return s % 2 == 0 ? Num(on) : Num((2 * s + 1) * (2 * s + 1) - on);
                }
                case Read2D::Sum: return total;
                case Read2D::Diff: return grid.count_on() - prev_on;
                case Read2D::XInBin: return bits_as_decimal(grid.x_axis(), s + 1, false, limits);
                case Read2D::XOutBin: return bits_as_decimal(grid.x_axis(), s + 1, true, limits);
                case Read2D::XInDec: return bits_as_binary(grid.x_axis(), s + 1, false, limits);
                case Read2D::XOutDec: return bits_as_binary(grid.x_axis(), s + 1, true, limits);
                case Read2D::DInBin: return bits_as_decimal(grid.diagonal(), s + 1, false, limits);
                case Read2D::DOutBin: return bits_as_decimal(grid.diagonal(), s + 1, true, limits);
                case Read2D::DInDec: return bits_as_binary(grid.diagonal(), s + 1, false, limits);
                case Read2D::DOutDec: return bits_as_binary(grid.diagonal(), s + 1, true, limits);
            }
            return 0;
        };

        for (ll n = from_n; n <= to_n; n++) {
            const ll target = stage_for(n);
            while (grid.number() < target) {
                if (reading == Read2D::Diff) prev_on = grid.count_on();
                grid.next();
                if (reading == Read2D::Sum) total += grid.count_on();
            }
            if (keep_all || n == to_n) {
                if (reading == Read2D::Diff && target == 0) prev_on = 0;
                out.push_back(read_current(target));
            }
        }
        return out;
    };

    const ll largest = reading == Read2D::On2n ? shift + LAST_STAGE_2D / 2 : shift + LAST_STAGE_2D;
    const ComputeOne one = [=](const Num &n, Limits &limits) { return run(n.small(), n.small(), false, limits)[0]; };
    const ComputeAll list = [=](ll n, Limits &limits) { return run(offset, n, true, limits); };
    return {.offset = offset, .largest = largest, .compute = one, .method = method, .list = list, .slow_alone = true};
}

// ---- 2D 3x3 parity ("OddRule") automata (mask 0..511) ----

// For a 3x3 polynomial P(x, y) mod 2, Q(x, y) * P(x, y)^(2m + b) = (Q * P^b) * P(x^2, y^2)^m (mod 2).
// If Q has degree <= 1 in x and y (a 4-bit mask), then R = Q * P^b has degree <= 3, so its 4 parity cosets
// (even/odd in x and y) again have degree <= 1 in X = x^2 and Y = y^2 and never overlap. This gives an exact
// O(log n) transition on 15 nonzero 2x2 masks.
struct OddRule {
    array<array<vector<int>, 16>, 2> transitions;

    explicit OddRule(int mask) {
        int P[3][3]{};
        for (int y = 0; y < 3; y++) {
            const int row_bits = mask >> (6 - 3 * y) & 7;
            for (int x = 0; x < 3; x++) P[y][x] = row_bits >> (2 - x) & 1;
        }
        for (int b : {0, 1}) {
            for (int q = 1; q < 16; q++) {
                int R[4][4]{};
                if (b == 0) {
                    for (int y = 0; y < 2; y++)
                        for (int x = 0; x < 2; x++) R[y][x] = q >> (2 * y + x) & 1;
                }
                else {
                    for (int qy = 0; qy < 2; qy++)
                        for (int qx = 0; qx < 2; qx++)
                            if (q >> (2 * qy + qx) & 1)
                                for (int py = 0; py < 3; py++)
                                    for (int px = 0; px < 3; px++) R[qy + py][qx + px] ^= P[py][px];
                }
                for (int ry : {0, 1})
                    for (int rx : {0, 1}) {
                        int sub = 0;
                        for (int v : {0, 1})
                            for (int u : {0, 1})
                                if (R[2 * v + ry][2 * u + rx]) sub |= 1 << (2 * v + u);
                        if (sub) transitions[b][q].push_back(sub);
                    }
            }
        }
    }

    Num count(ll n) const {
        array<Num, 16> counts{};
        counts[1] = 1;
        for (ll m = n; m > 0; m >>= 1) {
            const int b = (int)(m & 1);
            array<Num, 16> next{};
            for (int q = 1; q < 16; q++)
                if (!counts[q].is_zero())
                    for (int sub : transitions[b][q]) next[sub] = next[sub] + counts[q];
            counts = std::move(next);
        }
        Num total = 0;
        for (int q = 1; q < 16; q++)
            if (!counts[q].is_zero()) total = total + counts[q] * popcount((unsigned)q);
        return total;
    }
};

NativeSequence make_odd(ll offset, int mask) {
    if (mask < 0 || mask > 511) throw runtime_error("odd rule mask out of range");
    const auto rule = make_shared<OddRule>(mask);
    string octal(3, '0');
    octal[0] = (char)('0' + (mask >> 6 & 7));
    octal[1] = (char)('0' + (mask >> 3 & 7));
    octal[2] = (char)('0' + (mask & 7));
    return {.offset = offset, .largest = ANY_64_BIT,
            .compute = [rule](const Num &n, Limits &) { return rule->count(n.small()); },
            .method = "Counts the ON cells of OddRule " + octal +
                      " from the binary digits of n, by splitting P(x, y)^n modulo 2 into four parity classes."};
}

}  // namespace

NativeSequence read_automaton(const TableRow &row) {
    istringstream parts(row.coefficients);
    string kind;
    if (!(parts >> kind)) throw runtime_error("missing automaton kind");
    if (kind == "1d") {
        int rule = 0;
        string reading;
        ll shift = 0;
        if (!(parts >> rule >> reading)) throw runtime_error("1d needs a rule and a reading");
        if (parts >> shift) {
        }
        else if (!parts.eof()) throw runtime_error("bad shift");
        return make_1d(row.offset, rule, parse_read_1d(reading), shift);
    }
    if (kind == "2d") {
        int rule = 0;
        string reading;
        ll shift = 0;
        if (!(parts >> rule >> reading)) throw runtime_error("2d needs a rule and a reading");
        if (parts >> shift) {
        }
        else if (!parts.eof()) throw runtime_error("bad shift");
        return make_2d(row.offset, rule, parse_read_2d(reading), shift);
    }
    if (kind == "odd") {
        int mask = 0;
        if (!(parts >> mask)) throw runtime_error("odd needs a 9-bit mask");
        return make_odd(row.offset, mask);
    }
    throw runtime_error("unknown automaton kind " + kind);
}
