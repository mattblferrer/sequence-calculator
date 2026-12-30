// Cellular automata with a formula from the ones of n in binary: Ulam-Warburton and others that grow in the same way, and
// toothpicks. Most add b^(ones of n) cells at stage n, for some b, times a constant.
// See Applegate, Pol and Sloane, The Toothpick Sequence and Other Sequences from Cellular Automata: https://arxiv.org/abs/1004.3036

#include <bit>
#include <map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

int ones(ll n) { return popcount((ull)n); }
int highest_place(ll n) { return 63 - countl_zero((ull)n); }  // n > 0

Num power_of(ll base, ll exponent, Limits &limits) { return Num(big_pow(base, exponent, limits)); }  // 0^0 = 1

// The sum of b^(ones of k) over 0 <= k < n. For the highest one of n in place i, the k below 2^i add (b + 1)^i, and the
// others are those below n - 2^i with one more one each.
Num sum_of_powers(ll b, ll n, Limits &limits) {
    Num sum = 0;
    ll before = 0;
    for (int i = 62; i >= 0; i--)
        if (n >> i & 1) sum = sum + power_of(b, before++, limits) * power_of(b + 1, i, limits);
    return sum;
}

// ---- Ulam-Warburton: a cell is turned ON if exactly one of its four neighbors is ON ----

// A147562: stage n + 1 adds 4 * 3^(ones(n) - 1) cells: https://oeis.org/A147562 (Singmaster)
Num ulam_warburton(ll n, Limits &limits) { return n ? (sum_of_powers(3, n, limits) - 1) * 4 / 3 + 1 : Num(0); }

// A183060 on half of the grid: half of the cells and the rest of the line in the middle: https://oeis.org/A183060
Num on_half(ll n, Limits &limits) { return n ? (ulam_warburton(n, limits) - 1) / 2 + n : Num(0); }

// A186410, the same on half of the cubic lattice, where the whole one adds 6 * 5^(ones - 1) (Johnston):
// https://oeis.org/A186410
Num on_half_of_cubic(ll n, Limits &limits) { return n ? (sum_of_powers(5, n, limits) - 1) * 4 / 5 + n : Num(0); }

Num two_wedges(ll n, Limits &limits) { return n ? (sum_of_powers(3, n, limits) - 1) * 2 / 3 + 1 : Num(0); }  // A151917

// A048645(n), the numbers with one or two ones: 2^i, then 2^i + 2^j for j < i. A255264: https://oeis.org/A255264
Num at_one_or_two_ones(ll n, Limits &limits) {
    const ll row = (isqrt(8 * n - 7) - 1) / 2, column = n - 1 - row * (row + 1) / 2;
    if (row > 61) throw EvalError(Failure::TooLarge, "the stage doesn't fit in 64 bits");
    return ulam_warburton((1LL << row) + (column ? 1LL << (column - 1) : 0), limits);
}

// A160720, where only neighbors that aren't further from the origin count: https://oeis.org/A160720
// Each quadrant is Sierpinski's triangle.
Num outward(ll n, Limits &limits) { return n ? (sum_of_powers(2, n, limits) - n) * 4 + 1 : Num(0); }

// A323650, the flower garden, from A147562 as its entry says: https://oeis.org/A323650
Num flower_garden(ll n, Limits &limits) {
    const Num half = ulam_warburton(n / 2, limits) * 3;
    return n % 2 ? half + ulam_warburton(n, limits) - ulam_warburton(n - 1, limits) : half;
}

// ---- squares and cubes that grow at their corners ----

// A160118 for d = 2 and A160119 for d = 3: stage 2m turns ON all neighbors of the last cells, and stage 2m + 1 those that
// only share a corner with one cell. https://oeis.org/A160119 has the formula for every d (Johnston).
Num peninsulas(int d, ll n, Limits &limits) {
    if (n < 2) return n;
    const ll q = (1LL << d) - 1, cube = d == 2 ? 9 : 27;
    auto corners = [&](ll m) { return (sum_of_powers(q, m + 1, limits) - 1) / q; };  // q^(ones(k) - 1) for k = 1 to m
    const ll m = n / 2;
    if (n % 2) return corners(m) * (q + 1) + corners(m - 1) * ((q + 1) * (cube - 2)) + cube;
    return corners(m - 1) * ((q + 1) * (cube - 1)) + cube;
}

// A160796, three of the four quadrants of A160118: https://oeis.org/A160796
Num three_quadrants(ll n, Limits &limits) { return n < 2 ? Num(n) : (peninsulas(2, n, limits) - 1) * 3 / 4 + 2; }

// The powers of 2 from 2 to n, added up
Num powers_of_2_up_to(ll n) { return n ? Num(1LL << highest_place(n)) * 2 - 2 : Num(0); }

// A160414: 4 * 3^ones(k - 1) cells at stage k > 1, but 2k fewer if k is a power of 2: https://oeis.org/A160414 (Mathar)
Num squares_from_one(ll n, Limits &limits) {
    return n ? sum_of_powers(3, n, limits) * 4 - 3 - powers_of_2_up_to(n) * 2 : Num(0);
}

// A161340, with cubes. It is like A160428, but a cube of side 2k, where k is a power of 2, has the side 2k - 1 here. So
// 8 k^3 - (2k - 1)^3 cells are missing until the next power of 2: https://oeis.org/A161340, with A161341
Num cubes_from_one(ll n, Limits &limits) {
    if (n == 0) return 0;
    const Num k = 1LL << highest_place(n), side = k * 2 - 1;
    return sum_of_powers(7, n, limits) * 8 - k * k * k * 8 + side * side * side;
}

// ---- layers of odd lengths ----

// A256249, the sum of J(1) + ... + J(n), where J(2^i + j) = 2j + 1 (the Josephus problem): https://oeis.org/A256249
Num josephus_sum(ll n, Limits &limits) {
    if (n <= 0) return 0;
    const int i = highest_place(n);
    const Num j = n - (1LL << i) + 1;
    return (power_of(4, i, limits) - 1) / 3 + j * j;
}

// A256530: as A160414, squares that grow in layers from the corners. With n = 2^(i - 1) + j for 0 <= j < 2^(i - 1), it is
// (2^i - 1)^2 + 3 (2j)^2: https://oeis.org/A256530
Num odd_square_layers(ll n, Limits &) {
    if (n == 0) return 0;
    const Num power = 1LL << highest_place(n), side = power * 2 - 1, j = (Num(n) - power) * 2;
    return side * side + j * j * 3;
}

// A256534, the same with squares of side 2^i: https://oeis.org/A256534
Num even_square_layers(ll n, Limits &) {
    if (n == 0) return 0;
    const Num power = 1LL << highest_place(n), side = power * 2, j = (Num(n) - power) * 2;
    return side * side + j * j * 3;
}

// A080079(n) = 2^(i + 1) - n for 2^i <= n < 2^(i + 1): how far it is to the next power of 2. This adds them up, A255748:
// https://oeis.org/A255748
ll to_next_power(ll n) { return n ? 2 * (1LL << highest_place(n)) - n : 0; }
Num sum_to_next_power(ll n, Limits &limits) {
    if (n == 0) return 0;
    const int i = highest_place(n);
    const Num rows = n - (1LL << i) + 1;  // from 2^i down to 2^i - rows + 1. Each power 2^k before had 1 + ... + 2^k
    const Num whole = ((power_of(4, i, limits) - 1) / 3 + power_of(2, i, limits) - 1) / 2;
    return whole + (Num(1LL << i) * 2 - rows + 1) * rows / 2;
}
Num wedge(ll n, Limits &limits) { return sum_to_next_power(n, limits) * 2 - n; }  // A261692: 2 A080079(k) - 1 in row k

// A256263: rows with 1, 1, 2, 4, 8, ... terms, where place k has 2k - 1 if k is a power of 2 and 6 (k - 2^i) - 1 for
// 2^i < k < 2^(i + 1): https://oeis.org/A256263
Num sum_in_row(ll k, Limits &limits) {  // of the first k terms of a row
    Num sum = 0;
    for (int i = 0; k >> i; i++) {
        const Num rest = min(k - (1LL << i), (1LL << i) - 1);
        sum = sum + power_of(2, i + 1, limits) - 1 + rest * (rest + 1) * 3 - rest;
    }
    return sum;
}
Num canonical_sum(ll n, Limits &limits) {  // A256264
    Num sum = 0;
    for (int i = 0; n >> i; i++) sum = sum + sum_in_row(min(n - (1LL << i) + 1, 1LL << i), limits);
    return sum;
}

// ---- toothpicks ----

// The sums of a sequence that has c(2^i + j) = 2 c(j) + c(j + 1), for some j. They come in the same way from the sums up to
// n - 2^i and n - 2^i + 1, so two of them for each binary digit of n are enough.
class Toothpicks {
public:
    explicit Toothpicks(Limits &limits): limits(limits) {}

    // A139250, the toothpicks after n stages: https://oeis.org/A139250. With p = 2^i <= n < 2p, it is
    // (2 p^2 + 1) / 3 + 2 a(n - p) + a(n - p + 1) - 1 (Corneth, from the recurrence of Applegate, Pol and Sloane).
    Num all(ll n) {
        if (n < 2) return n;
        if (const auto known = all_known.find(n); known != all_known.end()) return known->second;
        const int i = highest_place(n);
        const ll rest = n - (1LL << i);
        const Num sum = (power_of(4, i, limits) * 2 + 1) / 3 - 1 + all(rest) * 2 + all(rest + 1);
        return all_known[n] = sum;
    }

    // The toothpicks from the odd stages up to n alone, for A162795. A139251(2^i) = 2^i and, for 0 < j < 2^i,
    // A139251(2^i + j) = 2 A139251(j) + A139251(j + 1) (Sloane). A stage 2^i + j has the parity of j. So the odd ones add
    // 2 odd(j) + even(j + 1), and the even ones 2^i + 2 even(j) + odd(j + 1), where stage 1 has to be left out.
    Num odd(ll n) {
        if (n < 2) return n;
        if (const auto known = odd_known.find(n); known != odd_known.end()) return known->second;
        const ll p = 1LL << highest_place(n), rest = n - p;
        const Num sum = odd(p - 1) + odd(rest) * 2 + (all(rest + 1) - odd(rest + 1));
        return odd_known[n] = sum;
    }
    Num parallel(ll n) { return n ? odd(2 * n - 1) : Num(0); }  // A162795

    // A160552: b(0) = 0, b(1) = 1 and b(2^i + j) = 2 b(j) + b(j + 1) for 0 <= j < 2^i: https://oeis.org/A160552
    Num branch(ll n) {
        if (n < 2) return n;
        const ll rest = n - (1LL << highest_place(n));
        if (const auto known = branch_known.find(n); known != branch_known.end()) return known->second;
        const Num value = branch(rest) * 2 + branch(rest + 1);
        return branch_known[n] = value;
    }
    // A255747, its sums. Those up to 2^i - 1 are (4^i - 1) / 3: https://oeis.org/A255747
    Num branch_sum(ll n) {
        if (n < 2) return max(n, 0LL);
        if (const auto known = sums_known.find(n); known != sums_known.end()) return known->second;
        const int i = highest_place(n);
        const ll rest = n - (1LL << i);
        const Num sum = (power_of(4, i, limits) - 1) / 3 + branch_sum(rest) * 2 + branch_sum(rest + 1);
        return sums_known[n] = sum;
    }

    // A151548 is what the rows of A160552 become: its term n is the one in place n of any row that is long enough, because
    // b(2^k + 2^i + j) = 2 b(2^i + j) + b(2^i + j + 1) for every k > i: https://oeis.org/A151548
    ll in_long_row(ll n) const { return n + 2 * (1LL << highest_place(n + 1)); }

private:
    Limits &limits;
    map<ll, Num> all_known, odd_known, branch_known, sums_known;
};

using FromToothpicks = Num (*)(Toothpicks &t, ll n, Limits &limits);

NativeSequence toothpicks(int id, ll offset, FromToothpicks read, const string &method) {
    const ComputeOne one = [read](const Num &n, Limits &limits) {
        Toothpicks t(limits);
        return read(t, n.small(), limits);
    };
    const auto remembering = [read]() -> ComputeOne {
        // the terms that are kept don't depend on the limits, which only count the work
        auto shared = make_shared<pair<Limits, optional<Toothpicks>>>();
        shared->second.emplace(shared->first);
        return [read, shared](const Num &n, Limits &limits) {
            limits.tick(100);
            return read(*shared->second, n.small(), limits);
        };
    };
    return {.id = id, .offset = offset, .largest = ANY_64_BIT / 16, .compute = one,
            .method = "Splits off the highest binary digit of n again and again, by the recurrence of the toothpicks. " + method,
            .remembering = remembering};
}

// ---- making the entries ----

using OfIndex = Num (*)(ll n, Limits &limits);

NativeSequence of_index(int id, ll offset, OfIndex f, const string &method, ll largest = ANY_64_BIT / 4) {
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [f](const Num &n, Limits &limits) { return f(n.small(), limits); }, .method = method};
}

NativeSequence change_of(int id, ll offset, OfIndex f, const string &what) {  // f(n) - f(n - 1), where f(-1) = 0
    return {.id = id, .offset = offset, .largest = ANY_64_BIT / 4,
            .compute = [f](const Num &n, Limits &limits) {
                return n.is_zero() ? f(0, limits) : f(n.small(), limits) - f(n.small() - 1, limits);
            },
            .method = "The difference of two sums over all numbers up to n. Each comes from n in binary: " + what + "."};
}

// a square array by antidiagonals upwards: term i = 0, 1, 2, ... is T(row, column) with row + column = 0, 0 + 1, ...
NativeSequence array_of(int id, ll offset, Num (*cell)(ll row, ll column, Limits &limits), const string &method) {
    return {.id = id, .offset = offset, .largest = HUGE_ROWS,
            .compute = [=](const Num &n, Limits &limits) {
                const ll i = n.small() - offset, diagonal = (isqrt(8 * i + 1) - 1) / 2, column = i - diagonal * (diagonal + 1) / 2;
                return cell(diagonal - column, column, limits);
            },
            .method = method};
}

// a(n) = the product of S(k) over the runs of k ones of n in binary
NativeSequence over_runs(int id, Num (*value)(int k), const string &method) {
    return {.id = id, .offset = 0, .largest = ANY_64_BIT,
            .compute = [value](const Num &n, Limits &) {
                Num product = 1;
                for (ll rest = n.small(); rest > 0;) {
                    rest >>= countr_zero((ull)rest);
                    const int run = countr_one((ull)rest);
                    rest >>= run;
                    product = product * value(run);
                }
                return product;
            },
            .method = method};
}

Num fibonacci_after(int k) {  // F(k + 1)
    ll before = 1, own = 1;
    for (int i = 1; i < k; i++) before = exchange(own, own + before);
    return own;
}
Num small_prime(int k) {
    int p = 1;
    while (k > 0)
        if (is_prime(++p)) k--;
    return p;
}

// https://oeis.org/A254460: a new cell on an n X n board is the sum of the 3 X 3 cells around it, modulo 2. How many boards
// have all cells ON afterwards? The step is the product of the same step in one dimension along the rows and along the
// columns, with the matrix T that adds up to three neighbors in a line. A row x with T x = 0 has x_2 = x_1, x_3 = 0, x_4 =
// x_5 = x_1, x_6 = 0, ..., and the end only fits if n = 2 modulo 3. So the rank of T is n - 1 then, and n otherwise. That of
// the step is the square of it, which leaves n^2 - (n - 1)^2 free cells. There is a solution, because the solution of T x = 0
// has an even number of ones, 2 (n + 1) / 3, so T y = (1, ..., 1) has a solution y, and y_i y_j is one on the board.
Num predecessors_of_all_ones(const Num &n, Limits &limits) {
    if (!(n % 3 == Num(2))) return 1;
    limits.check_digits(n.is_small() ? 0.60206 * (double)n.small() : 1e30);
    return power_of(2, 2 * n.small() - 1, limits);
}

// Automata where a cell is ON if exactly one cell of its neighborhood was, with all eight neighbors. Stage 2^k has four ON
// cells at the distance 2^k along the diagonals, for the same reason as A269696 in polynomial_automata.cpp. So for
// 0 <= j < 2^k and k > 0, stage 2^k + j is four copies of stage j, which don't touch yet. Stage 1 is a block of cells.
Num copies_of_four(const Num &n, ll block, Limits &limits) {
    const Num ones = binary_ones(n, limits);
    return n.is_odd() ? power_of(4, ones.small() - 1, limits) * block : power_of(4, ones.small(), limits);
}

NativeSequence power_for_ones(int id, ll offset, ll factor, ll base) {  // factor * base^(ones of n)
    return {.id = id, .offset = offset, .largest = nullopt,
            .compute = [=](const Num &n, Limits &limits) {
                return power_of(base, binary_ones(n, limits).small(), limits) * factor;
            },
            .method = std::to_string(base) + " to the number of ones of n in binary" +
                      (factor > 1 ? ", times " + std::to_string(factor) : "") + "."};
}

}  // namespace

vector<NativeSequence> automaton_sums() {
    const string powers = "Adds up a power for the ones of k in binary, for all k below n, in blocks of 2^i numbers. ";
    const string formula = "A formula from the highest binary digit of n and the rest. ";
    vector<NativeSequence> all{
        // powers of the ones of n
        power_for_ones(102376, 0, 1, 4),
        power_for_ones(161343, 0, 1, 7),
        power_for_ones(256257, 0, 6, 2),
        {159913, 0, nullopt,
         [](const Num &n, Limits &limits) { return power_of(2, binary_ones(n, limits).small() + 1, limits) - 1; },
         "2 to one more than the number of ones of n in binary, minus 1."},
        {302451, 0, ANY_64_BIT,
         [](const Num &n, Limits &limits) { return power_of(n.small(), ones(n.small()), limits); },
         "n to the number of ones of n in binary: only one product of different powers of 2 gives x^n."},
        {213178, 0, nullopt, [](const Num &n, Limits &limits) { return copies_of_four(n, 8, limits); },
         "Every one of n in binary stands for four copies, but 8 cells for the last digit."},
        {164032, 1, nullopt, [](const Num &n, Limits &limits) { return copies_of_four(n - 1, 9, limits); },
         "Every one of n - 1 in binary stands for four copies, but 9 cells for the last digit."},
        over_runs(246028, fibonacci_after, "Multiplies the Fibonacci numbers F(k + 1) over the runs of k ones of n in binary."),
        over_runs(246029, small_prime, "Multiplies the k-th primes over the runs of k ones of n in binary."),
        // sums of them
        of_index(116520, 0, [](ll n, Limits &l) { return sum_of_powers(4, n, l); }, powers),
        of_index(161342, 0, [](ll n, Limits &l) { return sum_of_powers(7, n, l); }, powers),
        of_index(160428, 0, [](ll n, Limits &l) { return sum_of_powers(7, n, l) * 8; }, powers),
        of_index(160410, 0, [](ll n, Limits &l) { return sum_of_powers(3, n, l) * 4; }, powers),
        of_index(160412, 0, [](ll n, Limits &l) { return sum_of_powers(3, n, l) * 3; }, powers),
        of_index(256256, 0, [](ll n, Limits &l) { return sum_of_powers(2, n, l) * 6; }, powers),
        of_index(159912, 0, [](ll n, Limits &l) { return sum_of_powers(2, n, l) * 2 - n; }, powers),
        of_index(160722, 0, [](ll n, Limits &l) { return sum_of_powers(2, n, l) * 3 - Num(n) * 2; }, powers),
        of_index(267700, 0, [](ll n, Limits &l) { return sum_of_powers(2, n + 1, l) - n - 1; }, powers),
        of_index(245550, 0,
                 [](ll n, Limits &l) { return n ? sum_of_powers(2, n, l) - sum_of_powers(2, (n - 1) / 2, l) * 2 : Num(0); },
                 powers),
        of_index(147562, 0, ulam_warburton, powers),
        of_index(151914, 0, [](ll n, Limits &l) { return two_wedges(n, l) * 4; }, powers),
        of_index(151917, 0, two_wedges, powers),
        of_index(151920, 0, [](ll n, Limits &l) { return (sum_of_powers(3, n + 2, l) - 1) / 3; }, powers),
        of_index(183060, 0, on_half, powers),
        change_of(183061, 0, on_half, "sums of 3^(ones of k)"),
        of_index(186410, 0, on_half_of_cubic, powers),
        change_of(186411, 0, on_half_of_cubic, "sums of 5^(ones of k)"),
        of_index(255264, 1, at_one_or_two_ones, "Finds the n-th number with one or two ones in binary, then the cells at that stage.", 1953),
        of_index(160720, 0, outward, powers),
        of_index(266532, 0, [](ll n, Limits &l) { return n ? (outward(n, l) - 1) * 3 / 4 + 1 : Num(0); }, powers),
        change_of(266533, 1, [](ll n, Limits &l) { return n ? (outward(n, l) - 1) * 3 / 4 + 1 : Num(0); }, "sums of 2^(ones of k)"),
        of_index(323650, 0, flower_garden, powers),
        change_of(323651, 1, flower_garden, "sums of 3^(ones of k)"),
        of_index(160118, 0, [](ll n, Limits &l) { return peninsulas(2, n, l); }, powers),
        change_of(160415, 1, [](ll n, Limits &l) { return peninsulas(2, n, l); }, "sums of 3^(ones of k)"),
        of_index(160119, 0, [](ll n, Limits &l) { return peninsulas(3, n, l); }, powers),
        of_index(160796, 0, three_quadrants, powers),
        of_index(160414, 0, squares_from_one, powers),
        of_index(161340, 0, cubes_from_one, powers),
        array_of(256140, 0, [](ll row, ll column, Limits &l) { return power_of(row, ones(column), l); },
                 "Finds the row n and the column k, then n to the number of ones of k in binary."),
        array_of(256141, 0, [](ll row, ll column, Limits &l) { return sum_of_powers(row, column + 1, l); },
                 "Finds the row and the column. " + powers),
        array_of(255740, 1,
                 [](ll row, ll column, Limits &l) {  // both from 0 on here
                     return column ? power_of(row - 1, ones(column) - 1, l) * row : Num(1);
                 },
                 "Finds the row n and the column k, then (n - 1) (n - 2)^(ones of k - 1 in binary, less one)."),
        array_of(255741, 1,
                 [](ll row, ll column, Limits &l) {
                     if (row == 0) return Num(1);
                     if (row == 1) return Num(column ? highest_place(column) + 2 : 1);  // only powers of 2 add 0^0 = 1
                     return (sum_of_powers(row - 1, column + 1, l) - 1) / (row - 1) * row + 1;
                 },
                 "Finds the row and the column. " + powers),
        // layers
        of_index(256249, 0, josephus_sum, formula, ANY_64_BIT),
        of_index(256250, 1, [](ll n, Limits &l) { return josephus_sum(n - 1, l) * 4 + 1; }, formula),
        change_of(256251, 0, [](ll n, Limits &l) { return josephus_sum(n, l) * 4 + 1; }, "squares of odd layers"),
        of_index(266535, 0, [](ll n, Limits &l) { return josephus_sum(n, l) + josephus_sum(n - 1, l); }, formula),
        of_index(256530, 0, odd_square_layers, formula),
        change_of(256531, 0, odd_square_layers, "squares and their layers"),
        of_index(256534, 0, even_square_layers, formula),
        change_of(261695, 0, even_square_layers, "squares and their layers"),
        of_index(255748, 1, sum_to_next_power, formula),
        of_index(256266, 0, [](ll n, Limits &l) { return sum_to_next_power(n, l) * 6; }, formula),
        of_index(262617, 0, [](ll n, Limits &) { return Num(to_next_power(n)) * 6; }, "Six times what is missing to the next power of 2."),
        of_index(261692, 0, wedge, formula),
        change_of(261693, 0, wedge, "layers that get shorter"),
        of_index(262620, 0, [](ll n, Limits &l) { return wedge(n, l) * 4 + 1; }, formula),
        change_of(262621, 0, [](ll n, Limits &l) { return wedge(n, l) * 4 + 1; }, "layers that get shorter"),
        change_of(256263, 0, canonical_sum, "sums of arithmetic progressions between powers of 2"),
        of_index(256264, 0, canonical_sum, "Adds up arithmetic progressions between powers of 2."),
        of_index(256260, 1, [](ll n, Limits &l) { return canonical_sum(n - 1, l) * 4 + 1; },
                 "Adds up arithmetic progressions between powers of 2."),
        change_of(256261, 0, [](ll n, Limits &l) { return canonical_sum(n, l) * 4 + 1; },
                  "sums of arithmetic progressions between powers of 2"),
        of_index(266510, 1, [](ll n, Limits &l) { return canonical_sum((n - 1) / 2, l) + canonical_sum(max(n / 2 - 1, 0LL), l); },
                 "Adds up arithmetic progressions between powers of 2."),
        // toothpicks
        toothpicks(139250, 0, [](Toothpicks &t, ll n, Limits &) { return t.all(n); }, ""),
        toothpicks(160164, 0, [](Toothpicks &t, ll n, Limits &) { return t.all(n) * 2; }, "Each I-toothpick is two of them."),
        toothpicks(153000, 0, [](Toothpicks &t, ll n, Limits &) { return (t.all(n + 2) - 3) / 4; }, "One of four quadrants."),
        toothpicks(162793, 1, [](Toothpicks &t, ll n, Limits &) { return t.all(2 * n - 1) - t.all(2 * n - 2); }, "Those of round 2n - 1."),
        toothpicks(255737, 0, [](Toothpicks &t, ll n, Limits &) { return (t.parallel(n + 1) - 1) / 4; }, "Only those of odd rounds."),
        toothpicks(288775, 1, [](Toothpicks &t, ll n, Limits &l) { return t.parallel(n) - ulam_warburton(n, l); },
                   "Then takes away the cells of the Ulam-Warburton automaton."),
        toothpicks(255166, 0, [](Toothpicks &t, ll n, Limits &l) { return t.all(n) * 2 - ulam_warburton(n, l); },
                   "Then takes away the cells of the Ulam-Warburton automaton."),
        // A187220, the gullwings after n stages, are 1 + 2 A139250(n - 1): https://oeis.org/A187220 (Johnston)
        toothpicks(187223, 0, [](Toothpicks &t, ll n, Limits &l) { return n ? ulam_warburton(n, l) - 1 - t.all(n - 1) * 2 : Num(0); },
                   "There are 2 A139250(n - 1) + 1 gullwings."),
        toothpicks(187564, 1, [](Toothpicks &t, ll n, Limits &l) { return t.all(n - 1) * 2 + 1 - ulam_warburton(n - 1, l); },
                   "There are 2 A139250(n - 1) + 1 gullwings."),
        toothpicks(390468, 0, [](Toothpicks &t, ll n, Limits &l) { return (t.all(n) + ulam_warburton(n, l)) / 2; },
                   "Then takes the average with the cells of the Ulam-Warburton automaton."),
        toothpicks(255747, 0, [](Toothpicks &t, ll n, Limits &) { return t.branch_sum(n); }, "The sums of A160552."),
        toothpicks(255049, 0, [](Toothpicks &t, ll n, Limits &) { return t.branch(n) * 2; }, "Twice A160552."),
        toothpicks(255045, 1, [](Toothpicks &t, ll n, Limits &) { return (t.branch(n) + 1) / 2; }, "From A160552."),
        toothpicks(255046, 0, [](Toothpicks &t, ll n, Limits &) { return (t.branch(t.in_long_row(n)) + 1) / 2; }, "From a long row of A160552."),
        toothpicks(246336, 0,
                   [](Toothpicks &t, ll n, Limits &) { return t.branch_sum(t.in_long_row(n)) - t.branch_sum(t.in_long_row(n) - n - 1); },
                   "The sums of a long row of A160552."),
        // The generating functions in the entries give 4 a(n) + 1 = T(n + 1) + 2 T(n) for the toothpicks T of A139250.
        toothpicks(153006, 0, [](Toothpicks &t, ll n, Limits &) { return (t.all(n + 1) + t.all(n) * 2 - 1) / 4; },
                   "Three of four quadrants."),
        toothpicks(266530, 1,
                   [](Toothpicks &t, ll n, Limits &) { return t.branch_sum((n - 1) / 2) + t.branch_sum(n / 2 - 1); },
                   "The sums of A160552, each of its terms twice."),
        // A169707, the cells of Rule 750, has a formula with A246336, which makes them 1 + 4 A255747(n - 1).
        toothpicks(255263, 1,
                   [](Toothpicks &t, ll n, Limits &) { return t.branch_sum(n - 1) * 4 + 1 - t.parallel(n); },
                   "The cells of Rule 750 are 1 + 4 times the sum of A160552."),
        // https://oeis.org/A255366, two wedges of the Ulam-Warburton automaton and two of Rule 750
        toothpicks(255366, 1,
                   [](Toothpicks &t, ll n, Limits &l) { return (t.branch_sum(n - 1) * 4 + 1 + ulam_warburton(n, l)) / 2; },
                   "The cells of Rule 750 are 1 + 4 times the sum of A160552, and this is the average with the Ulam-Warburton automaton."),
        // https://oeis.org/A177990: the columns are 1, 0, 0, ... and 1, 1, 1, ... in turn
        {177990, 1, HUGE_ROWS,
         [](const Num &n, Limits &) -> Num {
             const ll i = n.small() - 1, row = (isqrt(8 * i + 1) - 1) / 2, column = i - row * (row + 1) / 2;
             return column == row || column % 2 == 1;
         },
         "Finds the row and column. Odd columns have only ones, and even ones a single one at the top."},
        // https://oeis.org/A296612: T(n, k) = k times the compositions of n, which are 2^(n - 1), by antidiagonals upwards
        {296612, 0, HUGE_ROWS,
         [](const Num &n, Limits &limits) -> Num {
             const ll d = (isqrt(8 * n.small() + 1) - 1) / 2, column = n.small() - d * (d + 1) / 2, row = d - column;
             limits.check_digits(0.30103 * (double)row);
             return power_of(2, max(row - 1, 0LL), limits) * (column + 1);
         },
         "Finds the row and column, and calculates k 2^(n - 1)."},
        {254460, 1, nullopt, predecessors_of_all_ones, "The rank of a matrix modulo 2 follows from n modulo 3."},
    };
    return all;
}
