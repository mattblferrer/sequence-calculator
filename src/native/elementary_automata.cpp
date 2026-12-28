// Elementary cellular automata: a row of cells, where each new cell depends on the three above it. The rule number has
// the new cell for left, middle and right at bit 4 left + 2 middle + right: https://oeis.org/wiki/Index_to_Elementary_Cellular_Automata
// They start with a single ON cell. Below are also sequences that have to do with the rows of these automata.

#include <array>
#include <bit>
#include <cmath>
#include <numeric>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using Word = uint64_t;
using Bits = vector<Word>;  // bit 0 is the rightmost cell

constexpr ll LAST_ROW = 300000;  // that takes 2 to 5 seconds

bool bit(const Bits &bits, ll place) { return bits[place / 64] >> (place % 64) & 1; }

// bits first to first + count - 1
Bits part_of(const Bits &bits, ll first, ll count) {
    Bits part((count + 63) / 64);
    for (size_t i = 0; i < part.size(); i++) {
        const size_t from = first / 64 + i;
        part[i] = bits[from] >> (first % 64);
        if (first % 64 && from + 1 < bits.size()) part[i] |= bits[from + 1] << (64 - first % 64);
    }
    if (count % 64) part.back() &= (Word(1) << (count % 64)) - 1;
    return part;
}

ll ones_in(const Bits &bits) {
    ll ones = 0;
    for (Word word : bits) ones += popcount(word);
    return ones;
}

Num as_number(const Bits &bits, Limits &limits) {
    limits.check_digits(19.3 * (double)bits.size() - 19);
    vector<ll> halves;
    for (Word word : bits) halves.push_back(word & 0xffffffff), halves.push_back(word >> 32);
    return from_base(halves, 1LL << 32, limits);
}

// ---- any rule, row by row ----

// The rows of a rule from a single ON cell. Row n has 2n + 1 cells. All cells outside have the same state.
class Rows {
public:
    Rows(int rule, Limits &limits): limits(limits) {
        // the rule as a polynomial modulo 2, with a coefficient for each product of left, middle and right
        for (int i = 0; i < 8; i++) {
            bool odd = false;
            for (int j = 0; j < 8; j++) odd ^= (i & j) == j && (rule >> j & 1);
            product[i] = odd ? ~Word(0) : 0;
        }
    }

    void next() {
        row++;
        const size_t words = 2 * row / 64 + 1;
        cells.resize(words, outside);
        above.swap(cells);
        cells.resize(words);
        for (size_t i = 0; i < words; i++) {
            const Word before = i ? above[i - 1] : outside;
            cells[i] = new_cells(above[i], above[i] << 1 | before >> 63, above[i] << 2 | before >> 62);
        }
        outside = new_cells(outside, outside, outside);
        limits.tick((ll)words);
    }
    void go_to(ll n) {
        while (row < n) next();
    }

    ll number() const { return row; }
    bool cell(ll place) const { return bit(cells, place); }  // 0 is the rightmost one, "row" the middle, 2 row the last
    Bits all() const { return part_of(cells, 0, 2 * row + 1); }
    Bits left_half() const { return part_of(cells, row, row + 1); }  // with the middle

private:
    Word new_cells(Word left, Word middle, Word right) const {
        return product[0] ^ (product[1] & right) ^ (middle & (product[2] ^ (product[3] & right))) ^
               (left & (product[4] ^ (product[5] & right) ^ (middle & (product[6] ^ (product[7] & right)))));
    }

    Limits &limits;
    array<Word, 8> product;
    ll row = 0;
    Bits cells{1}, above;
    Word outside = 0;
};

// Which cells of a row a triangle lists, from left to right
enum class Part { All, Left, Right };  // the halves include the middle

struct Place {
    ll row, column;
};

Place place_in(Part part, ll i) {  // i = 0, 1, 2, ...
    if (part == Part::All) {
        const ll row = isqrt(i);
        return {row, i - row * row};
    }
    const ll row = (isqrt(8 * i + 1) - 1) / 2;
    return {row, i - row * (row + 1) / 2};
}

ll length_of(Part part, ll row) { return part == Part::All ? 2 * row + 1 : row + 1; }

bool cell_of(const Rows &rows, Part part, ll column) {
    return rows.cell((part == Part::Right ? rows.number() : 2 * rows.number()) - column);
}

string cells_text(Part part) {
    if (part == Part::All) return "all its cells";
    return part == Part::Left ? "the cells up to the middle" : "the cells from the middle on";
}

NativeSequence cell_triangle(int id, ll offset, int rule, Part part) {
    const ComputeOne one = [=](const Num &n, Limits &limits) -> Num {
        const Place place = place_in(part, n.small() - offset);
        Rows rows(rule, limits);
        rows.go_to(place.row);
        return cell_of(rows, part, place.column);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        const size_t count = n - offset + 1;
        vector<Num> all;
        for (Rows rows(rule, limits);; rows.next()) {
            limits.tick(length_of(part, rows.number()));
            for (ll column = 0; column < length_of(part, rows.number()); column++) {
                all.push_back(cell_of(rows, part, column));
                if (all.size() == count) return all;
            }
        }
    };
    const ll rows = LAST_ROW + 1, cells = part == Part::All ? rows * rows : rows * (rows + 1) / 2;
    return {.id = id, .offset = offset, .largest = offset + cells - 1, .compute = one,
            .method = "Runs Rule " + std::to_string(rule) + " from a single cell, 64 cells at a time, up to the row of the "
                      "term. Each row lists " + cells_text(part) + ".",
            .list = list, .list_up_to = 10000000};
}

// a(n) is a function of row n - first.
NativeSequence row_function(int id, ll offset, ll first, int rule, Num (*read)(const Rows &rows, Limits &limits),
                            const string &what) {
    const ComputeOne one = [=](const Num &n, Limits &limits) {
        Rows rows(rule, limits);
        rows.go_to(n.small() - first);
        return read(rows, limits);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        vector<Num> all;
        Rows rows(rule, limits);
        for (ll k = offset; k <= n; k++) {
            rows.go_to(k - first);
            all.push_back(read(rows, limits));
        }
        return all;
    };
    return {.id = id, .offset = offset, .largest = first + LAST_ROW, .compute = one,
            .method = "Runs Rule " + std::to_string(rule) + " from a single cell, 64 cells at a time, and " + what + ".",
            .list = list, .slow_alone = true};
}

Num ones(const Rows &rows, Limits &) { return ones_in(rows.all()); }
Num zeros_up_to_middle(const Rows &rows, Limits &) { return rows.number() + 1 - ones_in(rows.left_half()); }
Num ones_up_to_middle(const Rows &rows, Limits &) { return ones_in(rows.left_half()); }
Num middle(const Rows &rows, Limits &) { return rows.cell(rows.number()); }
Num left_number(const Rows &rows, Limits &limits) { return as_number(rows.left_half(), limits); }

Num complement(const Rows &rows, Limits &limits) {
    Bits bits = rows.all();
    for (Word &word : bits) word = ~word;
    return as_number(part_of(bits, 0, 2 * rows.number() + 1), limits);
}

// ---- the additive rules 60, 90, 102 and 150 ----

// Row n is the polynomial P^n modulo 2, for P = 1 + x with Rule 60 and 102, 1 + x^2 with Rule 90, and 1 + x + x^2 with
// Rule 150. As P(x)^2 = P(x^2) modulo 2, P^n is the product of P(x^(2^i)) over the ones in place i of n.
const vector<ll> RULE_60{0, 1}, RULE_90{0, 2}, RULE_150{0, 1, 2};  // the exponents in P

Bits times(const Bits &bits, const vector<ll> &exponents, ll scale, Limits &limits) {
    const ll longest = exponents.back() * scale;
    Bits product(bits.size() + longest / 64 + 1);
    for (ll exponent : exponents) {
        const ll shift = exponent * scale, words = shift / 64, rest = shift % 64;
        for (size_t i = 0; i < bits.size(); i++) {
            product[i + words] ^= bits[i] << rest;
            if (rest) product[i + words + 1] ^= bits[i] >> (64 - rest);
        }
    }
    while (product.size() > 1 && product.back() == 0) product.pop_back();
    limits.tick((ll)product.size());
    return product;
}

Bits times_power(Bits bits, const vector<ll> &exponents, ll n, Limits &limits) {
    for (ll scale = 1; scale <= n; scale *= 2)
        if (n & scale) bits = times(bits, exponents, scale, limits);
    return bits;
}

// a number with so many bits won't fit, so the polynomial isn't calculated
ll exponent_for(const Num &n, ll bits_each, Limits &limits) {
    limits.check_digits(n.is_small() ? 0.30103 * (double)bits_each * (double)n.small() : 1e30);
    return n.small();
}

ComputeOne additive_row(const vector<ll> &exponents) {
    return [&exponents](const Num &n, Limits &limits) {
        return as_number(times_power({1}, exponents, exponent_for(n, exponents.back(), limits), limits), limits);
    };
}

// A006943, the rows of Pascal's triangle modulo 2 in binary, read as decimal numbers: https://oeis.org/A006943
Num pascal_in_binary(const Num &n, Limits &limits) {
    limits.check_digits(n.is_small() ? (double)n.small() + 1 : 1e30);
    const Bits bits = times_power({1}, RULE_60, n.small(), limits);
    string text;
    for (ll place = n.small(); place >= 0; place--) text += bit(bits, place) ? '1' : '0';
    return Num(text);
}

// A038185, the row of Rule 150 up to the middle: https://oeis.org/A038185
Num left_of_rule_150(const Num &n, Limits &limits) {
    const ll row = exponent_for(n, 1, limits);
    return as_number(part_of(times_power({1}, RULE_150, row, limits), row, row + 1), limits);
}

// row i of Rule 90, then j steps of Rule 150
Num both_rules(ll i, ll j, Limits &limits) {
    return as_number(times_power(times_power({1}, RULE_90, i, limits), RULE_150, j, limits), limits);
}

// A048709, n steps of both: https://oeis.org/A048709
Num diagonal_of_both(const Num &n, Limits &limits) {
    const ll steps = exponent_for(n, 4, limits);
    return both_rules(steps, steps, limits);
}

// A048710, the array of i steps of Rule 90 and j of Rule 150, by antidiagonals, from j = 0 on: https://oeis.org/A048710
Num array_of_both(const Num &n, Limits &limits) {
    const Place place = place_in(Part::Left, n.small());
    limits.check_digits(0.60206 * (double)place.row);
    return both_rules(place.row - place.column, place.column, limits);
}

// A048705, the numbers of the rules that are p steps of Rule 150 and q of Rule 90 at once: https://oeis.org/A048705
// (p, q) is (0, 1), (1, 0), then all coprime p, q > 0 by their sum, then by p. A rule for 2 (p + q) + 1 cells has a bit
// for each state of them, the parity of the cells that are in the polynomial. Each cell that is added doubles the bits:
// the new half is the same, or its complement if the cell counts.
Num combined_rule(ll n, bool without_middle, Limits &limits) {
    ll p = n - 1, q = 2 - n;
    if (n > 2) {
        n -= 2;
        ll sum = 2;
        for (;; sum++) {
            for (p = 1; p < sum; p++)
                if (gcd(p, sum) == 1 && --n == 0) break;
            if (n == 0) break;
        }
        q = sum - p;
    }
    const ll radius = p + q, cells = 2 * radius + 1;
    limits.check_digits(0.30103 * ldexp(1.0, (int)min(cells, 1000LL)));
    Bits pattern = times_power(times_power({1}, RULE_90, q, limits), RULE_150, p, limits);
    if (without_middle) pattern[0] ^= Word(1) << radius;
    Word word = 0;
    for (ll state = 0; state < 64; state++) word |= Word(popcount(Word(state) & pattern[0]) & 1) << state;
    if (cells < 6) return as_number(part_of({word}, 0, 1LL << cells), limits);
    Bits rule{word};
    for (ll cell = 6; cell < cells; cell++) {
        const size_t half = rule.size();
        const Word flip = bit(pattern, cell) ? ~Word(0) : 0;
        for (size_t i = 0; i < half; i++) rule.push_back(rule[i] ^ flip);
        limits.tick((ll)half);
    }
    return as_number(rule, limits);
}

// A047999, Pascal's triangle modulo 2: binomial(n, k) is odd if every one of k in binary is also in n (Lucas):
// https://oeis.org/A047999
bool odd_binomial(ll n, ll k) { return k >= 0 && (n & k) == k; }

// Is the coefficient of x^k in (1 + x + x^2)^n odd? For A071036: https://oeis.org/A071036
// Modulo 2, the power is Q(x^2) for even n and Q(x^2) (1 + x + x^2) for odd n, where Q is the power for floor(n / 2). So
// the coefficients at k and k - 1 follow from those of Q at floor(k / 2) and the place before.
bool odd_trinomial(ll n, ll k) {
    bool here = true, before = false;  // is the coefficient at k part of the sum, and the one at k - 1?
    for (; n > 0; n /= 2, k /= 2) {
        const bool odd = n % 2;
        if (k % 2 == 0) before = odd && here != before;
        else {
            const bool both = before != (odd && here);
            before = odd && before;
            here = both;
        }
    }
    return (here && k == 0) || (before && k == 1);
}

NativeSequence additive_triangle(int id, Part part, bool (*cell)(ll row, ll column), const string &method) {
    const ComputeOne one = [=](const Num &n, Limits &) -> Num {
        const Place place = place_in(part, n.small());
        return cell(place.row, place.column);
    };
    return {.id = id, .offset = 0, .largest = HUGE_ROWS, .compute = one, .method = method};
}

// ---- counts in the rows, from n in binary ----

Num power_for_ones(ll base, const Num &n, Limits &limits) {  // base^(ones of n in binary)
    return big_pow(base, binary_ones(n, limits).small(), limits);
}

// A001316, the odd numbers in row n of Pascal's triangle: https://oeis.org/A001316
Num odd_binomials(const Num &n, Limits &limits) { return power_for_ones(2, n, limits); }

// A038573: https://oeis.org/A038573
Num odd_binomials_less_1(const Num &n, Limits &limits) { return odd_binomials(n, limits) - 1; }

// A048883: https://oeis.org/A048883
Num power_of_3(const Num &n, Limits &limits) { return power_for_ones(3, n, limits); }

// A071042, the zeros in row n of Rule 90, which has the ones of Pascal's triangle: https://oeis.org/A071042
Num zeros_of_rule_90(const Num &n, Limits &limits) { return n * 2 + 1 - odd_binomials(n, limits); }

// A071044, the ones in row n of Rule 22: 2^(ones of n), and half more if n is odd (N. J. A. Sloane):
// https://oeis.org/A071044
Num ones_of_rule_22(const Num &n, Limits &limits) {
    const Num power = odd_binomials(n, limits);
    return n.is_odd() ? power / 2 * 3 : power;
}
Num zeros_of_rule_22(const Num &n, Limits &limits) { return n * 2 + 1 - ones_of_rule_22(n, limits); }  // A071043

// A071051, the ones in row n of Rule 126: twice as many as for Rule 90, and one less if n is 2^i - 1 (N. J. A. Sloane):
// https://oeis.org/A071051
Num ones_of_rule_126(const Num &n, Limits &limits) {
    const bool all_ones = binary_ones(n + 1, limits) == Num(1);
    return odd_binomials(n, limits) * 2 - (all_ones ? 1 : 0);
}
Num zeros_of_rule_126(const Num &n, Limits &limits) { return n * 2 + 1 - ones_of_rule_126(n, limits); }  // A071050

// A071053, the odd numbers in row n of the trinomial triangle: the product of J(k + 2) over the runs of k ones in n, with
// the Jacobsthal numbers J (Sillke): https://oeis.org/A071053
Num ones_of_rule_150(const Num &n, Limits &) {
    Num product = 1;
    for (ll rest = n.small(); rest > 0;) {
        rest >>= countr_zero((Word)rest);
        const int run = countr_one((Word)rest);
        rest >>= run;
        product = product * Num(((1LL << (run + 1)) * 2 + (run % 2 ? 1 : -1)) / 3);  // J(m) = (2^m - (-1)^m) / 3
    }
    return product;
}
Num zeros_of_rule_150(const Num &n, Limits &limits) { return n * 2 + 1 - ones_of_rule_150(n, limits); }  // A071052

// A071055, the zeros in row n of Rule 182: https://oeis.org/A071055
// As the entry says, these are the pairs of neighbors in row n of Pascal's triangle of which one is odd. Their sums are
// the odd numbers in row n + 1, without the two at its ends.
Num zeros_of_rule_182(const Num &n, Limits &limits) { return odd_binomials(n + 1, limits) - 2; }

// ---- other ways to run a rule ----

// Rule 30 on numbers, but the cells to the right of the first one stay OFF, for A074890: https://oeis.org/A074890
// The number x becomes (x or 2x) xor floor(x / 2).
template <class Read>
void run_leftward(ll steps, Limits &limits, const Read &read) {
    Bits cells{1};
    for (ll step = 0;; step++) {
        read(step, cells);
        if (step == steps) return;
        cells.resize((step + 1) / 64 + 1);
        Word below = 0;
        for (size_t i = 0; i < cells.size(); i++) {
            const Word old = cells[i], above = i + 1 < cells.size() ? cells[i + 1] : 0;
            cells[i] = (old | old << 1 | below >> 63) ^ (old >> 1 | above << 63);
            below = old;
        }
        limits.tick((ll)cells.size());
    }
}
Num leftward_rule_30(const Num &n, Limits &limits) {
    Num last;
    run_leftward(n.small(), limits, [&](ll step, const Bits &cells) {
        if (step == n.small()) last = as_number(cells, limits);
    });
    return last;
}
vector<Num> leftward_rule_30_list(ll n, Limits &limits) {
    vector<Num> all;
    run_leftward(n, limits, [&](ll, const Bits &cells) { all.push_back(as_number(cells, limits)); });
    return all;
}

// The automaton RCA(3), where a new cell is the sum of the three above it and of the one two rows above it, modulo 2.
// It gives Pascal's rhombus modulo 2: https://oeis.org/A059318
class Rhombus {
public:
    explicit Rhombus(Limits &limits): limits(limits) {}
    void next() {
        row++;
        const size_t words = 2 * row / 64 + 1;
        cells.resize(words), above.resize(words);
        Word before = 0, two_before = 0;
        for (size_t i = 0; i < words; i++) {
            const Word old = cells[i], older = above[i];
            cells[i] = old ^ (old << 1 | before >> 63) ^ (old << 2 | before >> 62) ^ (older << 2 | two_before >> 62);
            above[i] = before = old;
            two_before = older;
        }
        limits.tick(2 * (ll)words);
    }
    void go_to(ll n) {
        while (row < n) next();
    }
    Num ones() const { return ones_in(cells); }
    ll number() const { return row; }
    bool cell(ll place) const { return bit(cells, place); }  // the rows are symmetric

private:
    Limits &limits;
    ll row = 0;
    Bits cells{1}, above{0};
};
Num rhombus_cell(const Num &n, Limits &limits) {
    const Place place = place_in(Part::All, n.small());
    Rhombus rows(limits);
    rows.go_to(place.row);
    return rows.cell(place.column);
}
vector<Num> rhombus_cells(ll n, Limits &limits) {
    vector<Num> all;
    for (Rhombus rows(limits);; rows.next())
        for (ll column = 0; column <= 2 * rows.number(); column++) {
            all.push_back(rows.cell(column));
            if ((ll)all.size() > n) return all;
        }
}
vector<Num> rhombus_ones(ll n, Limits &limits) {  // A059319
    vector<Num> all;
    Rhombus rows(limits);
    for (ll k = 0; k <= n; k++) rows.go_to(k), all.push_back(rows.ones());
    return all;
}

// A094603, the ON cells at the right end of row n of Rule 30, before the first OFF one: https://oeis.org/A094603
// The last 64 cells of a row only depend on the last 64 of the one above. From the right, x becomes x xor (2x or 4x).
template <class Read>
void run_right_edge(ll steps, Limits &limits, const Read &read) {
    Word cells = 1;
    for (ll step = 0;; step++) {
        read(step, countr_one(cells));
        if (step == steps) return;
        cells ^= cells << 1 | cells << 2;
        if (step % 65536 == 0) limits.tick(65536);
    }
}
Num right_run(const Num &n, Limits &limits) {
    ll last = 0;
    run_right_edge(n.small() - 1, limits, [&](ll, int run) { last = run; });
    return last;
}
vector<Num> right_runs(ll n, Limits &limits) {
    vector<Num> all;
    run_right_edge(n - 1, limits, [&](ll, int run) { all.push_back(run); });
    return all;
}

// A094605, the periods of the diagonals of Rule 30, from the right: https://oeis.org/A094605
// If D(t) is the cell of a diagonal in row t, and E and F are the two diagonals to the right of it, then
// D(t + 1) = D(t) xor (E(t) or F(t)), with D(0) = 0. So if E and F have a period P, a power of 2, D has the period P, or
// 2P if E or F is ON an odd number of times in P rows. Then the least period is P / 2 for as long as both halves are equal.
class Diagonal {
public:
    explicit Diagonal(bool on): cells{on ? ~Word(0) : 0} {}
    Diagonal(const Diagonal &e, const Diagonal &f, Limits &limits) {
        const size_t words = max(e.cells.size(), f.cells.size());
        cells.resize(2 * words);
        Word last = 0;  // all ones if the cell before this word is ON
        for (size_t i = 0; i < cells.size(); i++) {
            const Word change = e.cells[i % e.cells.size()] | f.cells[i % f.cells.size()];
            Word sums = change << 1;  // the sum of the changes before each place
            for (int shift = 1; shift < 64; shift *= 2) sums ^= sums << shift;
            cells[i] = sums ^ last;
            if (popcount(change) % 2) last = ~last;
        }
        limits.tick(8 * (ll)cells.size());
        while (cells.size() > 1 && equal(cells.begin(), cells.begin() + (ll)cells.size() / 2, cells.begin() + (ll)cells.size() / 2))
            cells.resize(cells.size() / 2);
    }
    ll period() const {
        ll bits = 64 * (ll)cells.size();
        if (bits > 64) return bits;
        while (bits > 1 && ((cells[0] ^ cells[0] >> (bits / 2)) & ((Word(1) << (bits / 2)) - 1)) == 0) bits /= 2;
        return bits;
    }

private:
    Bits cells;  // for t = 0, 1, 2, ..., up to a period of 64 or more
};
vector<Num> diagonal_periods(ll n, Limits &limits) {
    Diagonal before(false), last(true);
    vector<Num> all{last.period()};
    while ((ll)all.size() < n) {
        Diagonal next(last, before, limits);
        before = std::move(last), last = std::move(next);
        all.push_back(last.period());
    }
    return all;
}

// The transform of the primes by a rule: k belongs to it if the rule turns the cells k - 2, k - 1 and k ON, where the
// primes are ON at the start. This is the PARI program in https://oeis.org/A093510
NativeSequence rule_on_primes(int id, int rule, ll largest) {
    auto in_block = [rule](ll low, ll high, Limits &limits) {
        vector<char> is_prime(high - low + 2);  // from low - 2 on
        for (ll p : primes_between(max(low - 2, 2LL), high - 1, limits)) is_prime[p - low + 2] = 1;
        vector<char> marks(high - low);
        for (size_t i = 0; i < marks.size(); i++)
            marks[i] = rule >> (4 * is_prime[i] + 2 * is_prime[i + 1] + is_prime[i + 2]) & 1;
        return marks;
    };
    return {.id = id, .offset = 1, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) -> Num {
                return nth_by_sweep(n.small(), 1, [&](ll low, ll high) { return in_block(low, high, limits); }, limits);
            },
            .method = "Sieves the primes, and looks up in Rule " + std::to_string(rule) +
                      " which of k - 2, k - 1 and k are prime, for k = 1, 2, 3, ...",
            .list = [=](ll n, Limits &limits) {
                return list_by_sweep(n, 1, [&](ll low, ll high) { return in_block(low, high, limits); }, limits);
            }};
}

// ---- blocks that a cell never goes through ----

// The blocks of n states that one cell of a rule can go through, for A095950: https://oeis.org/A095950
// They depend on the n - 1 cells on each side. After each step, those that can still matter are one less. For the states
// of the cell so far, this keeps which cells can be on the left and on the right, as pairs of sets: any row of the first
// set goes with any of the second.
class TimeSeries {
public:
    TimeSeries(int rule, int length, Limits &limits)
        : rule(rule), length(length), limits(limits), possible(size_t(1) << length), seen(size_t(1) << (length - 1)) {
        vector<int> any(size_t(1) << (length - 1));
        iota(any.begin(), any.end(), 0);
        for (int cell : {0, 1}) follow({{any, any}}, cell, cell, length - 1);
    }

    // The blocks that are impossible although they are possible without the first state, and without the last one
    ll excluded() const {
        const size_t half = possible.size() / 2;
        vector<char> shorter(half);
        for (size_t block = 0; block < possible.size(); block++) shorter[block / 2] |= possible[block];
        ll count = 0;
        for (size_t block = 0; block < possible.size(); block++)
            count += !possible[block] && shorter[block / 2] && shorter[block % half];
        return count;
    }

private:
    struct Sides {
        vector<int> left, right;  // bit 0 is the cell next to the middle
    };

    bool turns_on(int left, int middle, int right) const { return rule >> (4 * left + 2 * middle + right) & 1; }

    // "side" has the rows of "width" cells on one side of a cell. Their next state, for those that start with an allowed cell
    vector<int> next(const vector<int> &side, bool is_left, int cell, const array<bool, 2> &allowed, int width) {
        vector<int> found;
        for (int row : side) {
            if (!allowed[row & 1]) continue;
            int changed = 0;
            for (int i = 0; i + 1 < width; i++) {
                const int inner = i ? row >> (i - 1) & 1 : cell, own = row >> i & 1, outer = row >> (i + 1) & 1;
                if (is_left ? turns_on(outer, own, inner) : turns_on(inner, own, outer)) changed |= 1 << i;
            }
            if (!seen[changed]) seen[changed] = 1, found.push_back(changed);
        }
        for (int row : found) seen[row] = 0;
        limits.tick((ll)side.size() * width);
        return found;
    }

    void follow(const vector<Sides> &choices, int cell, size_t block, int width) {
        if (width == 0) {
            possible[block] = 1;
            return;
        }
        for (int state : {0, 1}) {  // the next state of the cell
            vector<Sides> after;
            array<array<bool, 2>, 2> lefts;  // for the cell on the right, which ones on the left give that state
            for (int right : {0, 1})
                for (int left : {0, 1}) lefts[right][left] = turns_on(left, cell, right) == (state == 1);
            for (const Sides &sides : choices)
                for (int right : {0, 1}) {
                    const bool same = lefts[0] == lefts[1];
                    if (same && right) continue;
                    vector<int> new_right = next(sides.right, false, cell, {same || !right, same || right}, width);
                    if (new_right.empty()) continue;
                    vector<int> new_left = next(sides.left, true, cell, lefts[right], width);
                    if (!new_left.empty()) after.push_back({std::move(new_left), std::move(new_right)});
                }
            if (!after.empty()) follow(after, state, 2 * block + state, width - 1);
        }
    }

    int rule, length;
    Limits &limits;
    vector<char> possible, seen;
};

NativeSequence excluded_blocks(int id, ll offset, ll largest, int rule) {
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [rule](const Num &n, Limits &limits) -> Num {
                return TimeSeries(rule, (int)n.small(), limits).excluded();
            },
            .method = "Follows every sequence of n states of a cell under Rule " + std::to_string(rule) + ", with the sets of "
                      "cells on each side that allow it. Counts the impossible ones that contain no shorter impossible one."};
}

// ---- sequences that are also part of an automaton ----

// A005369, is n = m (m + 1)?: https://oeis.org/A005369
Num is_oblong(const Num &n, Limits &) {
    const ll m = isqrt(n.small());
    return m * (m + 1) == n.small();
}

// A048645, the numbers with one or two ones in binary: https://oeis.org/A048645
// a(1) = 1. Then there are i + 1 with the highest one in place i: 2^i, 2^i + 1, 2^i + 2, 2^i + 4, ..., 2^i + 2^(i - 1).
Num one_or_two_ones(const Num &n, Limits &limits) {
    const Place place = place_in(Part::Left, n.small() - 1);
    const BigInt high = big_pow(2, place.row, limits);
    return place.column ? Num(high) + Num(big_pow(2, place.column - 1, limits)) : Num(high);
}

// A052551, 2^(floor(n / 2) + 1) - 1: https://oeis.org/A052551
Num doubled_mersenne(const Num &n, Limits &limits) {
    const Num half = n / 2 + 1;
    limits.check_digits(half.is_small() ? 0.30103 * (double)half.small() : 1e30);
    return Num(big_pow(2, half.small(), limits)) - 1;
}

// A056219, the partitions of n that the sand pile model reaches: https://oeis.org/A056219
// The generating function there, from Vladeta Jovovic, is the sum of x^(k (k + 1) / 2) times the product of
// x + 1 / (1 - x^i) for i = 1 to k. From the inside out, F_k = x^k (x + 1 / (1 - x^k)) (1 + F_(k + 1)), and it is F_1.
vector<Num> sand_piles(ll n, Limits &limits) {
    vector<Num> f(n + 1);
    for (ll k = (isqrt(8 * n + 1) - 1) / 2; k >= 1; k--) {
        f[0] = f[0] + 1;
        vector<Num> next(n + 1), quotient = f;
        for (ll i = k; i <= n; i++) quotient[i] = quotient[i] + quotient[i - k];
        for (ll i = k; i <= n; i++) next[i] = quotient[i - k] + (i > k ? f[i - k - 1] : Num(0));
        for (ll i = 0; i <= n; i += 100) limits.tick(300 * quotient[i].limbs());
        f = std::move(next);
    }
    f.erase(f.begin());
    return f;
}

// A065803, sigma_2(n) modulo 2 times sigma_2(n) modulo 5: https://oeis.org/A065803
Num residue_product(const Num &n, Limits &limits) {
    ll sigma = 1;  // modulo 10
    for (auto [p, exponent] : factorize(n.small(), limits)) {
        ll sum = 1, square = (p % 10) * (p % 10) % 10;
        for (int i = 0; i < exponent; i++) sum = (sum * square + 1) % 10;
        sigma = sigma * sum % 10;
    }
    return sigma % 2 * (sigma % 5);
}

}  // namespace

vector<NativeSequence> elementary_automata() {
    vector<NativeSequence> all;
    // the triangles of cells
    for (auto [id, rule] : vector<pair<int, int>>{{70950, 30}, {71028, 50}, {71029, 22}, {71030, 54}, {71031, 62},
                                                  {71032, 86}, {71034, 118}, {71035, 126}, {71037, 158}, {71038, 182},
                                                  {71040, 214}, {71041, 246}, {75437, 110}})
        all.push_back(cell_triangle(id, 0, rule, Part::All));
    for (auto [id, rule] : vector<pair<int, int>>{{71022, 70}, {71023, 78}, {71027, 230}})
        all.push_back(cell_triangle(id, 0, rule, Part::Left));
    for (auto [id, rule] : vector<pair<int, int>>{{70909, 28}, {71024, 92}, {71025, 124}, {71026, 188}})
        all.push_back(cell_triangle(id, 0, rule, Part::Right));
    all.push_back(cell_triangle(70887, 1, 110, Part::Left));
    const string lucas = "Finds the row and column. By Lucas's theorem, a binomial coefficient is odd if every one of the lower "
                         "number in binary is also in the upper one.";
    all.push_back(additive_triangle(47999, Part::Left, odd_binomial, lucas));
    all.push_back(additive_triangle(70886, Part::All, [](ll n, ll k) { return k % 2 == 0 && odd_binomial(n, k / 2); }, lucas));
    all.push_back(additive_triangle(75438, Part::All, [](ll n, ll k) { return odd_binomial(n, k - n); }, lucas));
    all.push_back(additive_triangle(75439, Part::All, [](ll n, ll k) { return odd_binomial(n, n - k); }, lucas));
    all.push_back(additive_triangle(71036, Part::All, odd_trinomial,
                                    "Finds the row and column, then the coefficient of (1 + x + x^2)^n modulo 2 from n and "
                                    "the column in binary."));
    // functions of a row
    all.push_back(row_function(70952, 0, 0, 30, ones, "counts the ON cells"));
    all.push_back(row_function(71048, 0, 0, 110, zeros_up_to_middle, "counts the OFF cells up to the middle"));
    all.push_back(row_function(71049, 0, 0, 110, ones_up_to_middle, "counts the ON cells"));
    all.push_back(row_function(51023, 0, 0, 30, middle, "reads the middle cell"));
    all.push_back(row_function(6977, 0, 0, 230, left_number, "reads the cells up to the middle in binary"));
    all.push_back(row_function(6978, 1, 1, 110, left_number, "reads the cells up to the middle in binary"));
    all.push_back(row_function(78176, 1, 0, 225, complement, "reads the row in binary, with ones for the OFF cells"));

    const string squares = "Row n is a power of a polynomial modulo 2, so it is a product with one factor for each one of n in "
                           "binary.";
    const vector<NativeSequence> more{
        {1317, 0, nullopt, additive_row(RULE_60), squares},
        {38183, 0, nullopt, additive_row(RULE_90), squares},
        {38184, 0, nullopt, additive_row(RULE_150), squares},
        {38185, 0, nullopt, left_of_rule_150, squares},
        {6943, 0, nullopt, pascal_in_binary, squares},
        {48709, 0, nullopt, diagonal_of_both, squares},
        {48710, 0, HUGE_ROWS, array_of_both, squares},
        {48705, 1, 33, [](const Num &n, Limits &limits) { return combined_rule(n.small(), false, limits); },
         "Finds the two numbers of steps, multiplies the rules as polynomials modulo 2, and writes a bit for each state of "
         "the cells that the result looks at."},
        {48706, 1, 33, [](const Num &n, Limits &limits) { return combined_rule(n.small(), true, limits); },
         "The rule of A048705, but with a new cell that is flipped where the old one was ON."},
        {1316, 0, nullopt, odd_binomials, "2 to the number of ones of n in binary."},
        {38573, 0, nullopt, odd_binomials_less_1, "2 to the number of ones of n in binary, minus 1."},
        {48883, 0, nullopt, power_of_3, "3 to the number of ones of n in binary."},
        {71042, 0, nullopt, zeros_of_rule_90, "2n + 1 minus 2 to the number of ones of n in binary."},
        {71043, 0, nullopt, zeros_of_rule_22, "2n + 1 minus the ON cells, which follow from the ones of n in binary."},
        {71044, 0, nullopt, ones_of_rule_22, "2 to the number of ones of n in binary, and half more if n is odd."},
        {71050, 0, nullopt, zeros_of_rule_126, "2n + 1 minus the ON cells, which follow from the ones of n in binary."},
        {71051, 0, nullopt, ones_of_rule_126,
         "Twice 2 to the number of ones of n in binary, and 1 less if n is 2^i - 1."},
        {71052, 0, ANY_64_BIT / 4, zeros_of_rule_150, "2n + 1 minus the ON cells, which follow from the runs of ones of n in binary."},
        {71053, 0, ANY_64_BIT / 4, ones_of_rule_150,
         "Multiplies the Jacobsthal numbers J(k + 2) over the runs of k ones of n in binary."},
        {71055, 0, nullopt, zeros_of_rule_182, "2 to the number of ones of n + 1 in binary, minus 2."},
        {.id = 74890, .offset = 0, .largest = LAST_ROW, .compute = leftward_rule_30,
         .method = "Runs Rule 30 on n in binary, 64 cells at a time, where the cells to the right of the first one stay OFF.",
         .list = leftward_rule_30_list, .slow_alone = true},
        {.id = 59318, .offset = 0, .largest = (LAST_ROW + 1) * (LAST_ROW + 1) - 1, .compute = rhombus_cell,
         .method = "Runs the automaton from the two rows above each row, 64 cells at a time, up to the row of the term.",
         .list = rhombus_cells, .list_up_to = 10000000},
        from_list(59319, 0, LAST_ROW, rhombus_ones,
                  "Runs the automaton from the two rows above each row, 64 cells at a time, and counts the ON cells."),
        {.id = 94603, .offset = 1, .largest = 3000000000, .compute = right_run,
         .method = "Runs Rule 30 on the last 64 cells of each row, which don't depend on the others.", .list = right_runs},
        from_list(94605, 1, 70, diagonal_periods,
                  "Goes from one diagonal to the next: each cell is the one before, flipped if one of the two to the right "
                  "of it is ON. The period stays the same or doubles."),
        {5369, 0, 9000000000000000000 - 1, is_oblong, "Tries m = floor(sqrt(n))."},
        {48645, 1, HUGE_ROWS, one_or_two_ones, "Finds the places of the two ones, as the row and column of a triangle."},
        {52551, 0, nullopt, doubled_mersenne, "2^(floor(n / 2) + 1) - 1."},
        from_list(56219, 1, 30000, sand_piles,
                  "Multiplies out the generating function in the OEIS, from the inside out: a sum of products of "
                  "x + 1 / (1 - x^i)."),
        {65803, 1, ANY_64_BIT, residue_product, "Factors n with Pollard's rho, then calculates sigma_2(n) modulo 10."},
    };
    all.insert(all.end(), more.begin(), more.end());
    for (auto [id, rule] : vector<pair<int, int>>{
             {93510, 30}, {93511, 45}, {93512, 73}, {93513, 89}, {93514, 90}, {93516, 137}, {93517, 225}})
        all.push_back(rule_on_primes(id, rule, 100000000));
    all.push_back(excluded_blocks(95950, 5, 22, 110));
    all.push_back(excluded_blocks(95951, 7, 22, 41));
    return all;
}
