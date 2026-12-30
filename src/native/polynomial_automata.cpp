// Odd-rule cellular automata: a cell is ON if an odd number of the cells in its neighborhood were ON. If a polynomial f has
// a term for each cell of the neighborhood, stage n from a single ON cell is f^n modulo 2, so a(n) is the number of odd
// coefficients of f^n. The automata for one row or a plane with a 3 x 3 neighborhood are in automaton_table.cpp.
// See Ekhad, Sloane and Zeilberger, Odd-Rule Cellular Automata on the Square Grid: https://arxiv.org/abs/1503.04249

#include <array>
#include <bit>
#include <map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// The exponents of x, y, z and w, in 6 bits each. Only sums of small ones are needed, so they don't run over.
using Term = int;
using Polynomial = vector<Term>;  // sorted

constexpr Term term_of(int x, int y = 0, int z = 0, int w = 0) { return x | y << 6 | z << 12 | w << 18; }
constexpr Term LOWEST_BITS = term_of(1, 1, 1, 1);

Polynomial times(const Polynomial &a, const Polynomial &b) {  // modulo 2
    Polynomial products, odd;
    for (Term s : a)
        for (Term t : b) products.push_back(s + t);
    sort(products.begin(), products.end());
    for (size_t i = 0; i < products.size();) {
        size_t end = i;
        while (end < products.size() && products[end] == products[i]) end++;
        if ((end - i) % 2) odd.push_back(products[i]);
        i = end;
    }
    return odd;
}

// divided by the largest power of x, y, z and w that divides all terms
Polynomial shifted(Polynomial p) {
    Term lowest = 0;
    for (int place = 0; place < 24; place += 6) {
        int least = 63;
        for (Term t : p) least = min(least, t >> place & 63);
        lowest |= least << place;
    }
    for (Term &t : p) t -= lowest;
    return p;
}

// Modulo 2, f(x, y)^2 = f(x^2, y^2). So with n = 2m + b, q f^n is (q f^b)(x, y) f(x^2, y^2)^m. Its terms with an even
// exponent of x and an odd one of y are x^0 y^1 r(x^2, y^2) f(x^2, y^2)^m for some r, and so on for the other parities.
// So the number of terms of q f^n is a sum of those of r f^m for a few r. Only a few polynomials q ever come up.
class Powers {
public:
    Powers(Polynomial f, Limits &limits): f(std::move(f)), limits(limits) {}

    int state(const Polynomial &q) {  // the number of q in "states"
        const auto [found, is_new] = numbers.try_emplace(shifted(q), (int)states.size());
        if (is_new) states.push_back(found->first), next.push_back({});
        return found->second;
    }

    Num count(ll n, const Polynomial &start = {0}) {  // the terms of start f^n
        vector<Num> counts = single(state(start));
        for (ll rest = n; rest > 0; rest /= 2) counts = step(counts, (int)(rest % 2));
        return total(counts);
    }

    // The sum of count(k) for 0 <= k <= n. It goes through the bits of all k at once, from the lowest one, and keeps
    // apart those where the bits so far are a larger number than those of n.
    Num sum(ll n) {
        array<vector<Num>, 2> counts{single(state({0})), {}};
        for (ll rest = n; rest > 0; rest /= 2) {
            array<vector<Num>, 2> after;
            for (int larger : {0, 1})
                for (int bit : {0, 1}) {
                    const int own = (int)(rest % 2);
                    add(after[bit == own ? larger : bit > own], step(counts[larger], bit));
                }
            counts = std::move(after);
        }
        return total(counts[0]);
    }

    vector<Num> at_all_ones(ll n) {  // the terms of f^(2^k - 1) for k = 0 to n
        vector<Num> counts = single(state({0})), all{total(counts)};
        for (ll k = 0; k < n; k++) all.push_back(total(counts = step(counts, 1)));
        return all;
    }

private:
    static vector<Num> single(int number) {
        vector<Num> counts(number + 1);
        counts[number] = 1;
        return counts;
    }
    static void add(vector<Num> &sum, const vector<Num> &more) {
        if (sum.size() < more.size()) sum.resize(more.size());
        for (size_t i = 0; i < more.size(); i++) sum[i] = sum[i] + more[i];
    }

    const vector<int> &parts(int number, int bit) {  // the numbers of all r for this q and b
        optional<vector<int>> &known = next[number][bit];
        if (!known) {
            map<Term, Polynomial> by_parity;
            for (Term t : bit ? times(states[number], f) : states[number]) {
                const Term parity = t & LOWEST_BITS;
                by_parity[parity].push_back((t - parity) >> 1);
            }
            limits.tick(10 * (ll)(states[number].size() * f.size()));
            vector<int> found;
            for (const auto &[parity, part] : by_parity) found.push_back(state(part));
            next[number][bit] = std::move(found);
        }
        return *next[number][bit];
    }

    vector<Num> step(const vector<Num> &counts, int bit) {
        vector<Num> after;
        for (size_t i = 0; i < counts.size(); i++) {
            if (counts[i].is_zero()) continue;
            for (int part : parts((int)i, bit)) {
                if (after.size() < states.size()) after.resize(states.size());
                after[part] = after[part] + counts[i];
            }
            limits.tick(8 * counts[i].limbs());
        }
        return after;
    }

    Num total(const vector<Num> &counts) const {
        Num sum = 0;
        for (size_t i = 0; i < counts.size(); i++)
            if (!counts[i].is_zero()) sum = sum + counts[i] * (ll)states[i].size();
        return sum;
    }

    const Polynomial f;
    Limits &limits;
    vector<Polynomial> states;
    map<Polynomial, int> numbers;
    vector<array<optional<vector<int>>, 2>> next;
};

// ---- neighborhoods ----

// all cells at most 1 away in each direction, with or without the cell itself
Polynomial block(int dimensions, bool with_middle) {
    Polynomial f{0};
    for (int d = 0; d < dimensions; d++) f = times(f, {0, 1 << (6 * d), 2 << (6 * d)});
    if (!with_middle) erase(f, term_of(1, dimensions > 1, dimensions > 2, dimensions > 3));
    return f;
}

// A neighborhood of 3 x 3 cells as three octal digits, one for each row, as in the names of the OEIS
Polynomial odd_rule(int octal) {
    Polynomial f;
    for (int y = 0; y < 3; y++)
        for (int x = 0; x < 3; x++)
            if (octal >> (6 - 3 * y) >> (2 - x) & 1) f.push_back(term_of(x, y));
    return f;
}

// from pairs of exponents
Polynomial plane(const vector<pair<int, int>> &cells) {
    Polynomial f;
    for (auto [x, y] : cells) f.push_back(term_of(x, y));
    sort(f.begin(), f.end());
    return f;
}

const string METHOD = "The number of odd coefficients of f^n. As f(x)^2 = f(x^2) modulo 2, it follows from those for n / 2, times "
                      "a few other polynomials: one step for each binary digit of n.";

// a(n) from a function that uses the same Powers for all terms
NativeSequence from_powers(int id, ll offset, optional<ll> largest, const Polynomial &f,
                           Num (*read)(Powers &powers, ll n, Limits &limits), const string &method) {
    const ComputeOne one = [=](const Num &n, Limits &limits) {
        Powers powers(f, limits);
        return read(powers, n.small(), limits);
    };
    const ComputeAll list = [=](ll n, Limits &limits) {
        Powers powers(f, limits);
        vector<Num> all;
        for (ll k = offset; k <= n; k++) all.push_back(read(powers, k, limits));
        return all;
    };
    return {.id = id, .offset = offset, .largest = largest, .compute = one, .method = method, .list = list, .list_up_to = 1000000};
}

NativeSequence count_of(int id, const Polynomial &f) {
    return from_powers(id, 0, ANY_64_BIT, f, [](Powers &powers, ll n, Limits &) { return powers.count(n); }, METHOD);
}

NativeSequence sum_of(int id, const Polynomial &f) {
    return from_powers(id, 0, ANY_64_BIT, f, [](Powers &powers, ll n, Limits &) { return powers.sum(n); },
                       "Adds up the odd coefficients of f^k for all k up to n at once, one binary digit of k after the other. "
                       "Modulo 2, f(x)^2 = f(x^2).");
}

NativeSequence at_all_ones(int id, const Polynomial &f, ll largest = 3000) {
    auto list = [f](ll n, Limits &limits) { return Powers(f, limits).at_all_ones(n); };
    return from_list(id, 0, largest, list,
                     "The number of odd coefficients of f^(2^n - 1), from n steps that each halve the exponent. Modulo 2, "
                     "f(x)^2 = f(x^2).");
}

// ---- others ----

// A245540, partial sums of A160239(n) / 8 from n = 1 on: https://oeis.org/A245540
Num eighth_of_sum(Powers &powers, ll n, Limits &) { return (powers.sum(n) - 1) / 8; }

// A247647, the n-th binary number that begins and ends with 1 and has no two zeros in a row: https://oeis.org/A247647
// There are F(k) of k digits, a Fibonacci number: after a first 1 there is another such number, or a 0 and one.
ll without_double_zeros(ll n) {
    vector<ll> count{0, 1, 1};
    size_t digits = 1;
    while (n > count[digits]) {
        n -= count[digits++];
        if (digits == count.size()) count.push_back(count[digits - 1] + count[digits - 2]);
    }
    ll number = 1;
    while (digits > 1) {  // those that go on with 01 come first
        const ll with_zero = digits > 2 ? count[digits - 2] : 0;
        if (n <= with_zero) number = 4 * number + 1, digits -= 2;
        else n -= with_zero, number = 2 * number + 1, digits--;
    }
    return number;
}

// A253085, at the odd numbers without two zeros in a row in binary: https://oeis.org/A253085
Num at_those_numbers(Powers &powers, ll n, Limits &) { return powers.count(without_double_zeros(n)); }

// A275667, the odd rule on triangles, where a cell has three neighbors: https://oeis.org/A275667
// The triangles that point up are at (x, y), and next to those that point down at (x, y), (x - 1, y) and (x, y - 1). So the
// steps multiply by g = 1 + x + y and by h = 1 + 1/x + 1/y in turn. Here f = x y g h, and stage n is (g h)^(n / 2), times g
// for an odd n.
Num on_triangles(Powers &powers, ll n, Limits &) {
    return n % 2 ? powers.count(n / 2, plane({{0, 0}, {1, 0}, {0, 1}})) : powers.count(n / 2);
}

// A269696, Rule 6 on the square grid at stage 2^n - 1: https://oeis.org/A269696
// There, a cell is ON if exactly one of itself and its four neighbors was. From one cell, stage 1 has 5 ON cells, and stage
// 2^k has only the four at distance 2^k along the axes: by induction, stage 2^(k - 1) has four cells, which grow without
// touching for 2^(k - 1) - 1 stages more. In the next one, a cell that only sees ON cells of one of the four parts is ON
// where that part alone turns it ON: at its four ends. The ends on the inside are seen by two or four parts, so they are
// OFF. So stage 2^n - 1 is four copies of stage 2^(n - 1) - 1, and a(n) = 5 * 4^(n - 1).
Num rule_6_at_powers(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    limits.check_digits(n.is_small() ? 0.60206 * (double)n.small() : 1e30);
    return Num(big_pow(4, n.small() - 1, limits)) * 5;
}

// A253103, the cubes of the Jacobsthal numbers (2^n - (-1)^n) / 3: https://oeis.org/A253103
Num jacobsthal_cubed(const Num &n, Limits &limits) {
    limits.check_digits(n.is_small() ? 0.9031 * (double)n.small() : 1e30);
    const Num j = (Num(big_pow(2, n.small(), limits)) + (n.is_odd() ? 1 : -1)) / 3;
    return j * j * j;
}

// A244643, the cells in state 1 of a reversible automaton in the plane: https://oeis.org/A244643
// a(2m + 1) = 4 a(m) and a(2m + 2) = a(m + 1) + a(m), with a(-1) = 0 and a(0) = 1. Going through the binary digits of
// n from the first one, m is the number that the digits so far make, and this keeps the terms at m - 1 and m.
pair<Num, Num> reversible_pair(ll n) {  // a(n - 1) and a(n), for n >= 0
    Num before = 0, own = 1;            // for m = 0
    for (int i = 63 - countl_zero((ull)n | 1); i >= 0; i--) {
        const Num even = own + before;  // the term at 2m
        if (n >> i & 1) own = own * 4, before = even;  // 2m + 1 and the one before
        else before = before * 4, own = even;               // 2m and the one before
    }
    return {before, own};
}
Num in_state_1(const Num &n, Limits &) { return n.sign() < 0 ? Num(0) : reversible_pair(n.small()).second; }

// A244642, those that aren't in state 0. State 2 has as many cells as state 1 a stage before: https://oeis.org/A244642
Num in_states_1_and_2(const Num &n, Limits &) {
    const auto [before, own] = reversible_pair(n.small());
    return before + own;
}

}  // namespace

vector<NativeSequence> polynomial_automata() {
    const Polynomial ring = block(2, false);
    const Polynomial hexagon = plane({{0, 1}, {2, 1}, {1, 0}, {1, 2}, {2, 0}, {0, 2}});  // 1/x + x + 1/y + y + x/y + y/x
    Polynomial full_hexagon = hexagon;
    full_hexagon.push_back(term_of(1, 1));
    sort(full_hexagon.begin(), full_hexagon.end());
    const Polynomial five{0, 1, 2, 3, 4};

    vector<NativeSequence> all{
        count_of(160239, ring),
        sum_of(245542, ring),
        from_powers(245540, 1, ANY_64_BIT, ring, eighth_of_sum, "Sums the ON cells of stages 1 to n at once from n in binary, over 8."),
        count_of(246031, block(3, false)),
        at_all_ones(246032, block(3, false)),
        sum_of(255364, block(3, false)),
        count_of(246034, plane({{4, 4}, {4, 3}, {3, 4}, {4, 2}, {2, 4}, {4, 1}, {3, 2}, {2, 3}, {1, 4}, {4, 0}, {2, 2},
                                {0, 4}, {3, 0}, {2, 1}, {1, 2}, {0, 3}, {2, 0}, {0, 2}, {1, 0}, {0, 1}, {0, 0}})),
        count_of(246035, block(2, true)),
        count_of(246037, odd_rule(0707)),
        count_of(246039, odd_rule(0727)),
        count_of(247640, hexagon),
        count_of(247666, full_hexagon),
        sum_of(253767, full_hexagon),
        count_of(247649, five),
        sum_of(255654, five),
        from_powers(253085, 1, 1000000000000, five, at_those_numbers,
                    "Finds the n-th odd number without two zeros in a row in binary from Fibonacci numbers, then counts the odd "
                    "coefficients of that power of 1 + x + x^2 + x^3 + x^4."),
        count_of(253064, plane({{0, 0}, {1, 0}, {2, 0}, {1, 1}})),
        count_of(253065, plane({{0, 1}, {1, 1}, {2, 1}, {2, 2}, {2, 0}})),
        count_of(253066, plane({{0, 1}, {1, 1}, {2, 1}, {1, 0}, {0, 2}, {2, 2}})),
        count_of(253069, plane({{0, 1}, {1, 1}, {2, 1}, {2, 0}, {0, 2}, {2, 2}})),
        count_of(253071, plane({{0, 0}, {0, 1}, {1, 0}, {1, 2}, {2, 0}, {2, 1}, {2, 2}})),
        count_of(253100, plane({{0, 0}, {0, 1}, {0, 2}, {1, 0}, {2, 1}, {2, 2}})),
        count_of(253102, block(3, true)),
        count_of(253104, odd_rule(0577)),
        at_all_ones(253105, odd_rule(0577)),
        count_of(255477, block(4, false)),
        at_all_ones(255478, block(4, false), 50),
        from_powers(275667, 0, ANY_64_BIT, full_hexagon, on_triangles,
                    "Two steps on triangles are one step on a grid of hexagons with seven cells. Counts the odd coefficients of "
                    "a power of that polynomial from n in binary."),
        {269696, 0, nullopt, rule_6_at_powers, "5 * 4^(n - 1): stage 2^n - 1 is four copies of stage 2^(n - 1) - 1."},
        {253103, 2, nullopt, jacobsthal_cubed, "((2^n - (-1)^n) / 3)^3."},
        {244643, -1, ANY_64_BIT - 1, in_state_1, "a(2m + 1) = 4 a(m) and a(2m + 2) = a(m + 1) + a(m), along n in binary."},
        {244642, 0, ANY_64_BIT - 1, in_states_1_and_2, "Adds two neighboring terms of A244643, which follow from n in binary."},
    };
    // f = (1/x + 1 + x) (1/y + 1 + y) without one or two cells
    auto without = [](const vector<Term> &missing) {
        Polynomial f = block(2, true);
        for (Term t : missing) erase(f, t);
        return f;
    };
    const Term corner = term_of(0, 2);  // y / x
    for (auto [id, missing] : vector<pair<int, vector<Term>>>{{255275, {corner}},
                                                              {255277, {corner, term_of(1, 2)}},
                                                              {255279, {corner, term_of(2, 2)}},
                                                              {255281, {corner, term_of(2, 1)}}}) {
        all.push_back(count_of(id, without(missing)));
        all.push_back(at_all_ones(id + 1, without(missing)));
    }
    all.push_back(count_of(255283, without({term_of(2, 1), term_of(1, 2)})));
    all.push_back(sum_of(255428, without({term_of(2, 1), term_of(1, 2)})));
    for (auto [id, octal] : vector<pair<int, int>>{{255299, 0143}, {255444, 0147}, {255447, 0165}, {255449, 0345},
                                                   {255451, 0166}, {255453, 0156}, {255455, 0153}, {255461, 0517},
                                                   {255469, 0157}, {255476, 0173}})
        all.push_back(at_all_ones(id, odd_rule(octal)));
    return all;
}
