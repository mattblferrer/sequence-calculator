// The permutations of PW-1, https://oeis.org/A... Most are rows of a table: formulas, generating functions, and rules for
// words.cpp. Those with an algorithm of their own come first. tests/test_permutations.cpp compares all of them with permutations
// that are counted one by one, or with a second method.

#include "native/generating_functions.hpp"
#include "native/tools.hpp"
#include "native/words.hpp"

namespace {

// ---- permutations with a given number of hits ----

// Counting the ways to choose some of the hits, and then any permutation that has them, gives all permutations by the
// number of their hits (inclusion and exclusion): each chosen hit has the weight t - 1, and what stays free can be in any
// order. So the number of permutations of n with h hits is the sum of m! [x^n z^m t^h] N / D over m, for two polynomials in x,
// z (one for each block that moves freely) and u = t - 1 (one for each chosen hit).
struct Term {
    int x, z, u;  // the exponents
    int factor;
};
struct HitRule {
    vector<Term> numerator, denominator;  // the 1 of the denominator is left out
};

// Blocks of following numbers that go up or down, where each pair of neighbors is a hit: 1 / (1 - z y) with the blocks
// y = x + 2 u x^2 + 2 u^2 x^3 + ... = x (1 + u x) / (1 - u x). Riordan, "A recurrence for permutations without rising or falling
// successions", Ann. Math. Statist. 36 (1965), 708
const HitRule SUCCESSIONS{{{0, 0, 0, 1}, {1, 0, 1, -1}}, {{1, 0, 1, -1}, {1, 1, 0, -1}, {2, 1, 1, -1}}};

// Blocks a, a + 1, a + 2, ..., where each three of them in a row are a hit. The hits that were chosen have to cover the block:
// y = x + u x^3 / (1 - u (x + x^2)) (the cluster method of Goulden and Jackson, J. London Math. Soc. 20, 1979, 567)
const HitRule THREE_IN_A_ROW{{{0, 0, 0, 1}, {1, 0, 1, -1}, {2, 0, 1, -1}},
                             {{1, 0, 1, -1}, {2, 0, 1, -1}, {1, 1, 0, -1}, {2, 1, 1, 1}}};

// The longest blocks a, a + 1, ..., where each one of at least 2 is a hit. With all blocks, B = x + (1 + u) x^2 / (1 - x), a
// permutation would be counted for each way to cut its longest blocks. So y = B / (1 + B).
const HitRule LONGEST_BLOCKS{{{0, 0, 0, 1}, {2, 0, 1, 1}}, {{2, 0, 1, 1}, {1, 1, 0, -1}, {2, 1, 1, -1}}};

// Hits are p(i) = i, i + 1 or i + 2 modulo n. The generating function of the rook polynomials is in the entry of A000380:
// (1 - 2 t^2 u^2 - 2 t^2 (1 + t) u^3 + 3 t^4 u^4) / ((1 - t u) (1 - (1 + 2t) u - t u^2 + t^3 u^3)), where a rook has the weight t and
// a row u. Each row without a rook is a z here.
const HitRule DISCORDANT{{{0, 0, 0, 1}, {2, 0, 2, -2}, {3, 1, 2, -2}, {3, 0, 3, -2}, {4, 0, 4, 3}},
                         // the product of 1 - u x and 1 - x z - 2 u x - u x^2 z + u^3 x^3, without the 1
                         {{1, 0, 1, -3}, {1, 1, 0, -1}, {2, 0, 2, 2}, {3, 0, 3, 1}, {3, 1, 2, 1}, {4, 0, 4, -1}}};

// For 0, 1, ..., n
vector<BigInt> count_hits(const HitRule &rule, int hits, ll n, Limits &limits) {
    const size_t powers = (size_t)hits + 1;  // of t, as far as they matter
    return whole_numbers((size_t)n + 1, n + 2, [&](const Field &f) {
        vector<vector<Residue>> rows((size_t)n + 1);  // rows[i][m powers + h] for x^i z^m t^h
        Series result((size_t)n + 1);
        vector<Residue> value(powers);
        // adds from * factor * (t - 1)^u to the value
        const auto add = [&](vector<Residue> from, int u, int factor) {
            for (; u > 0; u--)
                for (size_t h = powers; h-- > 0;) from[h] = f.sub(h ? from[h - 1] : 0, from[h]);
            for (size_t h = 0; h < powers; h++)
                for (int i = 0; i < abs(factor); i++) value[h] = factor > 0 ? f.add(value[h], from[h]) : f.sub(value[h], from[h]);
        };
        vector<Residue> from(powers), unit(powers);
        unit[0] = f.one();
        for (ll i = 0; i <= n; i++) {
            limits.tick((i + 1) * (ll)(powers * rule.denominator.size()) * 2);
            rows[i].resize((size_t)(i + 1) * powers);
            Residue total = 0;
            for (ll m = 0; m <= i; m++) {
                fill(value.begin(), value.end(), 0);
                for (const Term &term : rule.numerator)
                    if (term.x == i && term.z == m) add(unit, term.u, term.factor);
                for (const Term &term : rule.denominator) {
                    if (term.x > i || term.z > m || m - term.z > i - term.x) continue;
                    const Residue *start = &rows[i - term.x][(size_t)(m - term.z) * powers];
                    copy(start, start + powers, from.begin());
                    add(from, term.u, -term.factor);
                }
                copy(value.begin(), value.end(), rows[i].begin() + (ptrdiff_t)((size_t)m * powers));
                total = f.add(total, f.mul(f.factorial(m), value[(size_t)hits]));
            }
            result[i] = total;
            if (i >= 4) vector<Residue>().swap(rows[i - 4]);  // no exponent of x is above 4
        }
        return result;
    }, limits);
}

struct HitRow {
    int id;
    ll offset, largest;
    const HitRule &rule;
    int hits;
    bool half = false;
    ll given = 0;  // so many terms are 0 by convention, because the hits are only different from each other for larger n
};
const vector<HitRow> HITS{
    // rising or falling successions: 12, 23, ... or 21, 32, ... Turning all of it around halves the number
    {130, 0, 800, SUCCESSIONS, 1, true},
    {349, 0, 700, SUCCESSIONS, 2, true},
    {1267, 0, 600, SUCCESSIONS, 3, true},
    {1268, 0, 600, SUCCESSIONS, 4, true},
    // three numbers a, a + 1, a + 2 in a row
    {2628, 0, 800, THREE_IN_A_ROW, 0},
    {2629, 1, 700, THREE_IN_A_ROW, 1},
    {2630, 1, 600, THREE_IN_A_ROW, 2},
    // the number of the longest blocks a, a + 1, ... with at least two numbers, as in A136123
    {1277, 2, 700, LONGEST_BLOCKS, 1},
    {1278, 4, 600, LONGEST_BLOCKS, 2},
    {1279, 6, 600, LONGEST_BLOCKS, 3},
    {1280, 8, 500, LONGEST_BLOCKS, 4},
    // n diners around a table, none of them on their own chair or next to it, and then those with some on such a chair
    {183, 1, 700, DISCORDANT, 0, false, 3},
    {476, 5, 500, DISCORDANT, 1},
    {388, 4, 400, DISCORDANT, 2},
    {380, 3, 400, DISCORDANT, 3},
    {440, 4, 300, DISCORDANT, 4},
    {470, 5, 300, DISCORDANT, 5},
    {492, 6, 300, DISCORDANT, 6},
    {500, 7, 300, DISCORDANT, 7},
};

NativeSequence hit_sequence(const HitRow &row) {
    return from_list(row.id, row.offset, row.largest, [row](ll n, Limits &limits) {
        const vector<BigInt> counts = count_hits(row.rule, row.hits, n, limits);
        vector<Num> terms;
        for (ll i = row.offset; i <= n; i++) {
            if (i < row.offset + row.given) terms.push_back(0);
            else terms.push_back(row.half ? Num(counts[(size_t)i]) / 2 : Num(counts[(size_t)i]));
        }
        return terms;
    }, "Inclusion and exclusion: chooses some of the places that the condition is about, and then any order for what stays free. That is "
       "one table for all n, modulo many primes.");
}

// ---- longest increasing subsequences ----

// Gessel, "Symmetric functions and P-recursiveness", J. Combin. Theory A 53 (1990), 257: the permutations of n whose longest
// increasing subsequence has at most k numbers are n!^2 times the coefficient of x^(2n) in the determinant of the k x k matrix
// I(|i - j|), where I(j) is the sum of x^(2m + j) / (m! (m + j)!). Levinson's recursion for such a matrix, where each entry only
// depends on i - j, gives the determinants for k = 1, 2, 3, ... as products E(0) E(1) ... E(k - 1) with about k^2 products of
// series. I(j) and the j-th coefficient there are x^j times a series in y = x^2, so those are what it calculates.
//
// visit(k, the numbers for 0, 1, ..., n divided by n!^2) is called for k = 1, 2, ..., most
template <class Visit>
void increasing_subsequences(const Field &f, ll n, ll most, Visit visit) {
    const size_t size = (size_t)n + 1;
    const auto entry = [&](ll j) {
        Series series(size);
        for (ll m = 0; m + j < f.size() && m <= n; m++) series[m] = f.mul(f.inverse_factorial(m), f.inverse_factorial(m + j));
        return series;
    };
    vector<Series> entries{entry(0)}, a{Series()};  // a[j] for 0 < j < k
    Series error = entries[0], determinant = error;
    visit(1, determinant);
    for (ll k = 1; k < most; k++) {
        entries.push_back(entry(k));
        Series sum = entries[(size_t)k];
        for (ll j = 1; j < k; j++) sum = subtract(f, sum, multiply(f, a[j], entries[(size_t)(k - j)]));
        const Series last = divide(f, sum, error);
        const auto shifted = [&](const Series &series, ll by) {  // times y^by
            Series result(size);
            for (size_t i = (size_t)by; i < size; i++) result[i] = series[i - (size_t)by];
            return result;
        };
        vector<Series> next = a;
        for (ll j = 1; j < k; j++) next[j] = subtract(f, a[j], shifted(multiply(f, last, a[k - j]), k - j));
        next.push_back(last);
        a = std::move(next);
        error = subtract(f, error, multiply(f, error, shifted(multiply(f, last, last), k)));
        determinant = multiply(f, determinant, error);
        visit(k + 1, determinant);
    }
}

enum class Longest { AT_MOST, EXACTLY };

// A001454 to A001458, permutations whose longest increasing subsequence has k numbers, and A005802 with at most 3
NativeSequence subsequence_sequence(int id, ll offset, ll largest, Longest kind, int k) {
    return from_list(id, offset, largest, [=](ll n, Limits &limits) {
        const vector<BigInt> counts = whole_numbers((size_t)(n - offset) + 1, n + k + 1, [&](const Field &f) {
            Series result((size_t)(n - offset) + 1);
            increasing_subsequences(f, n, k, [&](ll length, const Series &numbers) {
                if (length < k - 1 || (length == k - 1 && kind == Longest::AT_MOST)) return;
                for (ll i = offset; i <= n; i++) {
                    const Residue number = f.mul(numbers[i], f.mul(f.factorial(i), f.factorial(i)));
                    Residue &to = result[i - offset];
                    to = length == k ? f.add(to, number) : f.sub(to, number);
                }
            });
            return result;
        }, limits);
        return vector<Num>(counts.begin(), counts.end());
    }, "Gessel's determinant of Bessel functions, as power series modulo many primes, with Levinson's recursion.");
}

// A003316, the sum of these lengths: https://oeis.org/A003316
// A permutation whose longest one has the length L isn't among those with at most k for k = 0, 1, ..., L - 1. So it is the sum of n! -
// (those with at most k) over k < n.
vector<Num> subsequence_lengths(ll n, Limits &limits) {
    const vector<BigInt> sums = whole_numbers((size_t)n, 2 * n + 2, [&](const Field &f) {
        Series result((size_t)n);
        for (ll i = 1; i <= n; i++) result[i - 1] = f.factorial(i);  // for k = 0
        if (n > 1)
            increasing_subsequences(f, n, n - 1, [&](ll k, const Series &numbers) {
                for (ll i = k + 1; i <= n; i++) {
                    const Residue most = f.mul(numbers[i], f.mul(f.factorial(i), f.factorial(i)));
                    result[i - 1] = f.add(result[i - 1], f.sub(f.factorial(i), most));
                }
            });
        return result;
    }, limits);
    return vector<Num>(sums.begin(), sums.end());
}

// ---- spread ----

// A004206 and A004246, permutations p of 0, 1, ..., n - 1 where the sum of i p(i) is s modulo n (Graham and Lehmer, J. Austral.
// Math. Soc. 21, 1976, 487). For each set of up to half of the numbers, it counts the orders on the places 0, 1, ... by their sum.
// The other places take the rest: with i = n - 1 - j, the sum of i p(i) over them is -(the sum of these p(i)) - (the sum of j p(i))
// modulo n, so the same table has them too.
Num permutations_with_spread(ll n, ll s, Limits &limits) {
    const size_t sets = (size_t)1 << n, width = (size_t)n;
    const int first_half = (int)((n + 1) / 2);
    vector<uint32_t> place(sets);  // where the table of a set starts, for those with up to half of the numbers
    uint32_t count = 0;
    for (size_t set = 0; set < sets; set++)
        if (__builtin_popcountll(set) <= first_half) place[set] = count++;
    vector<ll> ways((size_t)count * width);  // at most 12! for 24 numbers
    ways[0] = 1;
    for (size_t set = 1; set < sets; set++) {
        const int size = __builtin_popcountll(set);
        if (size > first_half) continue;
        limits.tick(size * n);
        ll *to = &ways[place[set] * width];
        for (size_t left = set; left; left &= left - 1) {
            const int number = __builtin_ctzll(left);
            const ll *from = &ways[place[set ^ ((size_t)1 << number)] * width];
            const size_t by = (size_t)((size - 1) * number % n);
            for (size_t i = 0; i < width - by; i++) to[i + by] += from[i];
            for (size_t i = width - by; i < width; i++) to[i + by - width] += from[i];
        }
    }
    i128 total = 0;
    for (size_t set = 0; set < sets; set++) {
        if (__builtin_popcountll(set) != first_half) continue;
        const size_t rest = (sets - 1) ^ set;
        ll sum = 0;
        for (size_t left = rest; left; left &= left - 1) sum += __builtin_ctzll(left);
        limits.tick(n);
        const ll *low = &ways[place[set] * width], *high = &ways[place[rest] * width];
        // a + (-sum - b) = s modulo n
        for (ll a = 0; a < n; a++) total += (i128)low[a] * high[(((a - sum - s) % n) + n) % n];
    }
    return to_num(total);
}

NativeSequence spread_sequence(int id, ll offset, ll spread) {
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = offset;
    sequence.largest = 24;
    sequence.compute = [spread](const Num &n, Limits &limits) { return permutations_with_spread(n.small(), spread, limits); };
    sequence.method = "Counts the orders of each set of half of the numbers by their sum modulo n, and puts two halves together.";
    return sequence;
}

// ---- formulas ----

struct FormulaRow {
    int id;
    ll offset, largest;
    string formula;
    vector<Num> first = {};  // the terms before the formula starts
};

// k pairs a, a + 1 that follow each other: which of the n - 1 these are, and then an order of n - k blocks without such a pair,
// which there are D(n - k) + D(n - k - 1) of, for the derangements D
string ascending_pairs(int k) {
    const string m = "n-" + std::to_string(k);
    return "if(n>" + std::to_string(k) + ",binomial(n-1," + std::to_string(k) + ")*(A000166(" + m + ")+A000166(" + m + "-1)),0)";
}

const vector<FormulaRow> FORMULAS{
    // the sum of (-1)^(fixed points): the exponential generating function is exp(-2x) / (1 - x)
    {23, 0, 10000, "n*a(n-1)+(-2)^n", {1}},
    {274, 1, 5000, ascending_pairs(2)},
    {313, 1, 5000, ascending_pairs(3)},
    {1260, 1, 5000, ascending_pairs(4)},
    {1261, 1, 5000, ascending_pairs(5)},
    // No rising or falling successions: Riordan's recurrence, and half of it
    {2464, 0, 10000, "(n+1)*a(n-1)-(n-2)*a(n-2)-(n-5)*a(n-3)+(n-3)*a(n-4)", {1, 1, 0, 0}},
    {1266, 2, 10000, "(n+1)*a(n-1)-(n-2)*a(n-2)-(n-5)*a(n-3)+(n-3)*a(n-4)", {0, 0, 1, 7}},

    // n = 2m + k numbers in m cycles of at least 2. The cycles that are longer than 2 have k numbers more than that together, so
    // they are few. With b = (2m + k)! / ((m - 1)! 2^(m - 1)), one cycle of k + 2 gives b / (k + 2), and so on
    {907, 1, 5000, "(2*n+2)!/((n-1)!*2^(n-1))*(1/4+(n-1)/9)"},
    {1784, 0, 5000, "(2*n+3)!/((n-1)!*2^(n-1))*(1/5+(n-1)/6+2*(n-1)*(n-2)/81)", {1}},
    {1785, 0, 5000, "(2*n+4)!/((n-1)!*2^(n-1))*(1/6+47*(n-1)/240+(n-1)*(n-2)/18+(n-1)*(n-2)*(n-3)/243)", {1}},

    // squares of permutations that are the identity, by the number of pairs: an even one, an odd one, or at least one
    {704, 0, 3000, "sum(k=0,floor(n/4),n!/((2*k)!*(n-4*k)!*4^k))"},
    {1465, 0, 3000, "sum(k=0,floor((n-2)/4),n!/((2*k+1)!*(n-4*k-2)!*2^(2*k+1)))"},
    {1189, 1, 10000, "a(n-1)+(n-1)*(a(n-2)+1)", {0, 1}},
    // orders that divide 3 or 4: the cycle of the last number has the length 1, 2, 3 or 4
    {1470, 0, 10000, "a(n-1)+(n-1)*(n-2)*a(n-3)", {1, 1, 1}},
    {1471, 0, 3000, "sum(k=1,floor(n/3),n!/(k!*(n-3*k)!*3^k))"},
    {1472, 0, 10000, "a(n-1)+(n-1)*a(n-2)+(n-1)*(n-2)*(n-3)*a(n-4)", {1, 1, 2, 4}},
    {5225, 1, 5000, "sumdiv(k,n,n!/(k!*(n/k)^k))"},  // all cycles of the same length

    // Baxter permutations: Chung, Graham, Hoggatt and Kleiman, J. Combin. Theory A 24 (1978), 382, as a recurrence
    {1181, 0, 10000, "((7*n^2+7*n-2)*a(n-1)+8*(n-1)*(n-2)*a(n-2))/((n+2)*(n+3))", {1, 1}},
    {1540, 1, 10000, "n*a(n-1)+n-n%2", {0}},
    // The game of Mousetrap: of the (n - 2) (n - 2)! permutations where 2 is the first hit, those without another one, and the
    // others. Mundfrom, European J. Combin. 15 (1994), 555
    {2469, 2, 5000, "(n-3)*A000166(n-2)+(n-4)*A000166(n-3)", {0, 0}},
    {2468, 1, 5000, "(n-2)*(n-2)!-(n-3)*A000166(n-2)-(n-4)*A000166(n-3)", {0, 0, 1}},
    {3221, 0, 5000, "(A000166(n)-(-1)^n*(n-1))/2"},  // even minus odd derangements are a determinant, (-1)^(n-1) (n - 1)
};

// ---- generating functions ----

// A005772, permutations with cycles of exactly 2 lengths: https://oeis.org/A005772
// The sum of (exp(x^r / r) - 1) (exp(x^s / s) - 1) over r < s is half of the square of the sum, without the squares
Series two_cycle_lengths(const Field &f, ll size) {
    Series sum(size), squares(size);
    for (ll r = 1; r < size; r++) {
        Residue power = f.inverse(r), both = f.from(2);  // 1 / r^j and 2^j
        for (ll j = 1; r * j < size; j++) {
            const Residue term = f.mul(power, f.inverse_factorial(j));
            sum[r * j] = f.add(sum[r * j], term);
            squares[r * j] = f.add(squares[r * j], f.mul(term, f.sub(both, f.from(2))));
            power = f.mul(power, f.inverse(r));
            both = f.add(both, both);
        }
        f.limits.tick(4 * (size / r));
    }
    return scale(f, subtract(f, multiply(f, sum, sum), squares), f.inverse(2));
}

const vector<GeneratingFunction> SERIES{
    {483, 6, 3000, "(-log(1-x)-x)^3/6", 1},
    {1250, 0, 4000, "2*(tan(x)+1/cos(x))-1-x", 1},
    {1473, 1, 5000, "exp(x+x^2/2+x^4/4)-exp(x+x^2/2)", 1},
    {1758, 2, 3000, "3+2*x+(tan(x)+1/cos(x))^2-4*(tan(x)+1/cos(x))", 1},
    // Squares of permutations: an even number of cycles of each even length. Blum, J. Combin. Theory A 17 (1974), 156
    {3483, 0, 2000, "sqrt((1+x)/(1-x))*product(n=1,cosh(x^(2*n)/(2*n)))", 1},
    {5388, 0, 5000, "exp(sum(n=1,x^(2^(n-1))/2^(n-1)))", 1},
    {5772, 3, 5000, "sum of (exp(x^r/r)-1)*(exp(x^s/s)-1) over r < s", 1, 1, 0, two_cycle_lengths},
};

// ---- runs ----

// Permutations whose longest run has k numbers that go up or down: no k steps in the same direction, but k - 1 of them
string longest_run(int k) {
    const string longer = "count(" + string((size_t)k, 'u') + ")+count(" + string((size_t)k, 'd') + ")=0";
    return "steps=n;where=" + longer + " & count(" + string((size_t)k - 1, 'u') + ")+count(" + string((size_t)k - 1, 'd') + ")>0";
}

}  // namespace

vector<NativeSequence> permutation_counts() {
    vector<NativeSequence> all;
    for (const HitRow &row : HITS) all.push_back(hit_sequence(row));
    for (const FormulaRow &row : FORMULAS) {
        NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
        sequence.id = row.id;
        sequence.largest = row.largest;
        all.push_back(std::move(sequence));
    }
    for (const GeneratingFunction &row : SERIES) all.push_back(from_generating_function(row));
    for (int k = 3; k <= 7; k++) all.push_back(subsequence_sequence(1451 + k, k, 3000, Longest::EXACTLY, k));
    all.push_back(subsequence_sequence(5802, 0, 3000, Longest::AT_MOST, 3));
    all.push_back(from_list(3316, 1, 200, subsequence_lengths,
                            "n! minus the permutations whose longest increasing subsequence has at most k numbers, for each k, from Gessel's determinant."));
    for (int k = 3; k <= 5; k++) all.push_back(word_sequence(1248 + k, 1, 800, longest_run(k)));
    all.push_back(spread_sequence(4206, 3, 2));
    all.push_back(spread_sequence(4246, 4, 3));
    return all;
}
