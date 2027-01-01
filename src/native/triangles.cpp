// Triangles read by rows: finds the row and column of the n-th entry, then computes that entry alone. And sums of rows.

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>

#include "native/generating_functions.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

struct Place {
    ll row, column;  // both from 0 on, column <= row
};

static Place place_of(ll index) {  // index 0 is the top
    ll row = (isqrt(8 * index + 1) - 1) / 2;
    return {row, index - row * (row + 1) / 2};
}

// ---- triangles where each entry comes from the two above it ----

using Factor2 = ll (*)(ll i, ll j);

// Row "row", columns 0 to last, of the triangle with T(0, 0) = 1 and T(i, j) = a(i, j) T(i - 1, j) + b(i, j) T(i - 1, j -
// 1). Columns below "first" may be wrong.
static vector<BigInt> row_of(ll row, ll first, ll last, Factor2 a, Factor2 b, Limits &limits) {
    vector<BigInt> entries(last + 1);
    entries[0] = 1;
    for (ll i = 1; i <= row; i++) {
        for (ll j = min(i, last); j >= max(first - (row - i), 0LL); j--) {
            entries[j] *= a(i, j);
            if (j > 0) entries[j] += entries[j - 1] * b(i, j);
            limits.tick(4 * (1 + (ll)entries[j].a.size()));
        }
    }
    return entries;
}

// for a triangle that starts with row 1 and column 1, at n = 1
static Num entry_from_1(const Num &n, Factor2 a, Factor2 b, Limits &limits) {
    auto [row, column] = place_of(n.small() - 1);
    return row_of(row + 1, column + 1, column + 1, a, b, limits).back();
}

static BigInt sum_of(const vector<BigInt> &entries) {
    BigInt sum;
    for (const BigInt &entry : entries) sum += entry;
    return sum;
}

// and for one with a row and a column 0, at n = 0
static Num entry_from_0(const Num &n, Factor2 a, Factor2 b, Limits &limits) {
    auto [row, column] = place_of(n.small());
    return row_of(row, column, column, a, b, limits).back();
}

static ll always_1(ll, ll) { return 1; }
static ll stirling_1_factor(ll i, ll) { return 1 - i; }
static ll stirling_2_factor(ll, ll j) { return j; }

// A008275 and A048994, Stirling numbers of the first kind, with signs: https://oeis.org/A008275
static Num stirling_1(const Num &n, Limits &limits) { return entry_from_1(n, stirling_1_factor, always_1, limits); }
static Num stirling_1_from_0(const Num &n, Limits &limits) {
    return entry_from_0(n, stirling_1_factor, always_1, limits);
}

// A008277 and A048993, Stirling numbers of the second kind: https://oeis.org/A008277
static Num stirling_2(const Num &n, Limits &limits) { return entry_from_1(n, stirling_2_factor, always_1, limits); }
static Num stirling_2_from_0(const Num &n, Limits &limits) {
    return entry_from_0(n, stirling_2_factor, always_1, limits);
}

// A008292, Eulerian numbers: https://oeis.org/A008292
static Num eulerian(const Num &n, Limits &limits) {
    return entry_from_1(n, [](ll, ll j) { return j; }, [](ll i, ll j) { return i - j + 1; }, limits);
}

// A000670, Fubini numbers: https://oeis.org/A000670
// The sum over k of k! S(n, k), and T(n, k) = k! S(n, k) = k (T(n - 1, k) + T(n - 1, k - 1)).
static Num fubini(const Num &n, Limits &limits) {
    auto j = [](ll, ll j) { return j; };
    return sum_of(row_of(n.small(), 0, n.small(), j, j, limits));
}

// A000311, Schroeder's fourth problem: https://oeis.org/A000311
// Row n - 1 of the Ward numbers W(i, j) = j W(i - 1, j) + (i + j - 1) W(i - 1, j - 1) summed up (see A134991): the trees
// with n labeled leaves and j inner nodes, none with only one child.
static Num schroeder_4(const Num &n, Limits &limits) {
    ll row = n.small() - 1;
    if (row < 0) return 0;
    return sum_of(row_of(row, 0, row, [](ll, ll j) { return j; }, [](ll i, ll j) { return i + j - 1; }, limits));
}

// ---- triangles with a formula for each entry ----

// A007318, Pascal's triangle: https://oeis.org/A007318
static Num pascal(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small());
    return binomial(row, column, limits);
}

// A008279, row! / (row - column)!: https://oeis.org/A008279
static Num falling_factorial(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small());
    if (column == 0) return 1;
    limits.check_digits((double)column * log10((double)row / exp(1.0)) - 1);  // it is at least (row / e)^column
    return product_range(row - column + 1, column, limits);
}

// A049310, coefficients of Chebyshev's S polynomials: https://oeis.org/A049310
// 0 if row and column aren't both even or both odd. Otherwise binomial((row + column) / 2, column), with alternating
// signs.
static Num chebyshev_s(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small());
    if ((row - column) % 2) return 0;
    BigInt value = binomial((row + column) / 2, column, limits);
    return (row - column) / 2 % 2 ? -value : value;
}

// A217831, 1 where row and column have no common divisor: https://oeis.org/A217831
static Num euclid(const Num &n, Limits &) {
    auto [row, column] = place_of(n.small());
    return gcd(row, column) == 1;
}

// T(row, column) = binomial(row, column) binomial(row + 1, column) / (column + 1), if both count from 0
// A001263, Narayana numbers: https://oeis.org/A001263
static Num narayana(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small() - 1);
    return Num(big_mul(binomial(row, column, limits), binomial(row + 1, column, limits), limits)) / (column + 1);
}

// A053120, coefficients of Chebyshev's T polynomials: https://oeis.org/A053120, "Formula"
// 0 if row and column aren't both even or both odd. Otherwise 2^(column - 1) row binomial((row + column) / 2 - 1, column -
// 1) / column, with alternating signs.
static Num chebyshev_t(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small());
    if ((row - column) % 2) return 0;
    Num value = 1;
    if (column > 0) {
        BigInt choices = binomial((row + column) / 2 - 1, column - 1, limits);
        value = Num(big_mul(big_mul(big_pow(2, column - 1, limits), choices, limits), row, limits)) / column;
    }
    return (row - column) / 2 % 2 ? -value : value;
}

// A002260, 1; 1, 2; 1, 2, 3; ...: https://oeis.org/A002260
static Num counting_up(const Num &n, Limits &) { return place_of(n.small() - 1).column + 1; }

// A004736, 1; 2, 1; 3, 2, 1; ...: https://oeis.org/A004736
static Num counting_down(const Num &n, Limits &) {
    auto [row, column] = place_of(n.small() - 1);
    return row - column + 1;
}

// A051731, 1 where the column divides the row: https://oeis.org/A051731
static Num does_divide(const Num &n, Limits &) {
    auto [row, column] = place_of(n.small() - 1);
    return (row + 1) % (column + 1) == 0;
}

// A048720, products in binary without carries, by antidiagonals: https://oeis.org/A048720
static Num product_without_carries(const Num &n, Limits &) {
    auto [row, column] = place_of(n.small());
    ll x = column, y = row - column, product = 0;  // both are below 2^31, so the product is below 2^62
    for (; y > 0; y /= 2, x *= 2)
        if (y % 2) product ^= x;
    return product;
}

// A027907, trinomial coefficients, of x^column in (1 + x + x^2)^row: https://oeis.org/A027907
// Row n has 2n + 1 entries. With x^2 from j of the factors and x from column - 2j of the others, there are row! / (j! (column
// - 2j)! (row - column + j)!) ways, and each of these numbers comes from the one before.
static Num trinomial(const Num &n, Limits &limits) {
    const ll row = isqrt(n.small()), place = n.small() - row * row, column = min(place, 2 * row - place);  // symmetric
    BigInt ways = binomial(row, column, limits), sum = ways;
    for (ll j = 0; 2 * j + 2 <= column; j++) {
        ways *= (column - 2 * j) * (column - 2 * j - 1);
        ways /= (j + 1) * (row - column + j + 1);
        sum += ways;
        limits.tick(4 * (1 + (ll)ways.a.size()));
    }
    return sum;
}

// A008284, partitions of n into k parts: https://oeis.org/A008284
// One less in each part leaves a partition of n - k into at most k parts. Those are as many as with parts up to k, and that
// is like counting change with the coins 1 to k.
static Num partitions_into_parts(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small() - 1);
    const ll rest = row - column;
    vector<Num> ways(rest + 1);
    ways[0] = 1;
    for (ll coin = 1; coin <= min(column + 1, rest); coin++) {
        limits.tick(4 * rest);
        for (ll sum = coin; sum <= rest; sum++) ways[sum] = ways[sum] + ways[sum - coin];
    }
    return ways[rest];
}

// A084938: https://oeis.org/A084938, "Formula"
// Column k has the coefficients of g(x)^k, where g(x) is the sum of j! x^j. If p is that power, then g p' = k g' p, so m p(m)
// is the sum of (j k - (m - j)) j! p(m - j) for j from 1 to m.
static Num factorial_convolution(const Num &n, Limits &limits) {
    auto [row, column] = place_of(n.small());
    vector<BigInt> factorials{1}, power{1};
    for (ll m = 1; m <= row - column; m++) {
        factorials.push_back(factorials.back() * m);
        SumOfProducts sum;
        for (ll j = 1; j <= m; j++) sum.add(factorials[j], power[m - j] * (j * column - (m - j)), limits);
        power.push_back(sum.value() / m);
    }
    return power.back();
}

// ---- the binary digits of 0, 1, 2, 3, ... one after the other ----

// A030308, the lowest digit first: https://oeis.org/A030308
static Num binary_digits(const Num &n, Limits &) {
    ll place = n.small();
    if (place == 0) return 0;  // the number 0 has one digit
    place--;
    int length = 1;
    for (; place >= length * (1LL << (length - 1)); length++) place -= length * (1LL << (length - 1));
    const ll number = (1LL << (length - 1)) + place / length;
    return number >> (place % length) & 1;
}

// A066099, compositions: https://oeis.org/A066099
// The m-th composition, for m = 1, 2, 3, ..., is m in binary, where each part is a 1 with the zeros after it: 6 is 110, so
// 1 + 2. So the n-th part belongs to the n-th 1 in all these numbers together, from left to right.
static Num composition_parts(const Num &n, Limits &) {
    ll place = n.small() - 1, number = 0, ones = 0;  // place: how many ones to skip, from "number" on
    for (int k = 57; k >= 0; k--) {  // finds the binary digits of the number from left to right
        // the next 2^k numbers have the ones found so far, and k / 2 more on average
        const ll here = (ones << k) + (k ? k * (1LL << (k - 1)) : 0);
        if (place < here) continue;
        place -= here;
        number += 1LL << k;
        ones++;
    }
    int here = 64 - __builtin_clzll(number), next = here;
    for (; place >= 0; place--) {  // from one 1 to the next, or to the end
        here = next;
        for (next = here - 1; next > 0 && !(number >> (next - 1) & 1);) next--;
    }
    return here - next;
}

// ---- fractions ----

// The n-th fraction (n >= 1) of 1/1, 1/2, 1/3, 2/3, 1/4, 3/4, 1/5, ..., all in lowest terms and at most 1. There are
// phi(d) with the denominator d, so it adds those up to find d.
static pair<ll, ll> fraction_up_to_1(ll n, Limits &limits) {
    ll size = (ll)(sqrt((double)n * 3.3)) + 10;  // phi(1) + ... + phi(d) is about 3 d^2 / pi^2
    vector<ll> primes;
    vector<int> phi;
    ll d = 0;
    for (;; size *= 2, d = 0) {
        ll left = n;
        phi.assign(size + 1, 0);
        iota(phi.begin(), phi.end(), 0);
        for (ll p = 2; p <= size; p++) {
            if (phi[p] != p) continue;
            limits.tick(size / p);
            for (ll m = p; m <= size; m += p) phi[m] -= phi[m] / (int)p;
        }
        while (d < size && left > 0) left -= phi[++d];
        if (left > 0) continue;
        left += phi[d];  // the left-th number that has no common divisor with d
        vector<char> shares(d + 1);
        for (auto [p, e] : factorize(d, limits))
            for (ll m = p; m <= d; m += p) shares[m] = 1;
        for (ll k = 1;; k++)
            if (!shares[k] && --left == 0) return {k, d};
    }
}

// A038566: https://oeis.org/A038566
static Num numerators(const Num &n, Limits &limits) { return fraction_up_to_1(n.small(), limits).first; }

// A038567, which starts at 0: https://oeis.org/A038567
static Num denominators(const Num &n, Limits &limits) { return fraction_up_to_1(n.small() + 1, limits).second; }

// All positive fractions, in the order of 1/1, 1/2, 2/1, 1/3, 3/1, 2/3, 3/2, ...: those above and their inverses, from n
// = 0
static pair<ll, ll> positive_fraction(ll n, Limits &limits) {
    auto [top, bottom] = fraction_up_to_1((n + 1) / 2 + 1, limits);
    return n % 2 ? make_pair(top, bottom) : make_pair(bottom, top);
}

// A038568 and A038569: https://oeis.org/A038568
static Num positive_numerators(const Num &n, Limits &limits) { return positive_fraction(n.small(), limits).first; }
static Num positive_denominators(const Num &n, Limits &limits) { return positive_fraction(n.small(), limits).second; }

// A020652 and A020653: https://oeis.org/A020652
// All positive fractions in the order of numerator + denominator: from k/d above, k/(d - k). There is none for d = 1.
static Num diagonal_numerators(const Num &n, Limits &limits) { return fraction_up_to_1(n.small() + 1, limits).first; }
static Num diagonal_denominators(const Num &n, Limits &limits) {
    auto [k, d] = fraction_up_to_1(n.small() + 1, limits);
    return d - k;
}

vector<NativeSequence> triangles() {
    static const string FRACTIONS =
     "Adds up Euler's phi to find the denominator, then the numerators that have no common divisor with it.";
    vector<NativeSequence> all{
        {7318, 0, HUGE_ROWS, pascal, "Finds the row and column, then computes that binomial coefficient."},
        {8279, 0, HUGE_ROWS, falling_factorial,
         "Finds the row and column, then multiplies that many numbers down from the row."},
        {49310, 0, HUGE_ROWS, chebyshev_s,
         "Finds the row and column, then computes one binomial coefficient and its sign."},
        {217831, 0, HUGE_ROWS, euclid, "Finds the row and column, then their greatest common divisor."},
        {8275, 1, 2001000, stirling_1,
         "Finds the row and column, then goes down to that row: s(i, j) = s(i-1, j-1) - (i-1) s(i-1, j)."},
        {8277, 1, 2001000, stirling_2,
         "Finds the row and column, then goes down to that row: S(i, j) = S(i-1, j-1) + j S(i-1, j)."},
        {8292, 1, 2001000, eulerian,
         "Finds the row and column, then goes down to that row: T(i, j) = j T(i-1, j) + (i-j+1) T(i-1, j-1)."},
        {.id = 670, .offset = 0, .largest = 2000, .compute = fubini,
         .method = "The sum of k! S(n, k) over k, with Stirling numbers of the second kind. For several terms, n! times the "
                   "coefficients of x^n in 1/(2-exp(x)).",
         .list = list_from_series("1/(2-exp(x))", 1, 0), .slow_alone = true},
        // the leaf alone, or a set of at least two smaller trees: A = x + exp(A) - 1 - A
        {.id = 311, .offset = 0, .largest = 2000, .compute = schroeder_4,
         .method = "Counts the trees by their number of inner nodes, one row of the Ward numbers after the other. For several "
                   "terms, n! times the coefficients of x^n in the A(x) with 1+2*A-exp(A) = x.",
         .list = list_from_series("reverse(1+2*x-exp(x))", 1, 0), .slow_alone = true},
        {48994, 0, 2001000, stirling_1_from_0,
         "Finds the row and column, then goes down to that row: s(i, j) = s(i-1, j-1) - (i-1) s(i-1, j)."},
        {48993, 0, 2001000, stirling_2_from_0,
         "Finds the row and column, then goes down to that row: S(i, j) = S(i-1, j-1) + j S(i-1, j)."},
        {1263, 1, HUGE_ROWS, narayana, "Finds the row and column, then multiplies two binomial coefficients."},
        {53120, 0, HUGE_ROWS, chebyshev_t,
         "Finds the row and column, then computes one binomial coefficient, a power of 2 and the sign."},
        {2260, 1, HUGE_ROWS, counting_up, "Finds the row and column. The entry is the column."},
        {4736, 1, HUGE_ROWS, counting_down, "Finds the row and column, and counts the columns from there to the end."},
        {51731, 1, HUGE_ROWS, does_divide, "Finds the row and column, then divides one by the other."},
        {48720, 0, HUGE_ROWS, product_without_carries,
         "Finds the row and column, then multiplies them in binary with xor in place of +."},
        {27907, 0, 10000000000, trinomial,
         "Finds the row and column, then adds up multinomial coefficients, each from the one before."},
        {8284, 1, 12502500, partitions_into_parts,
         "Finds the row and column, then counts the partitions of the row minus the column into parts up to the column."},
        {84938, 0, 125250, factorial_convolution,
         "Finds the row and column, then computes a power of the series 1! x + 2! x^2 + ... up to that place."},
        {30308, 0, HUGE_ROWS, binary_digits, "Counts the digits of all numbers of each length to find the right number."},
        {66099, 1, HUGE_ROWS, composition_parts,
         "Counts ones in binary to find the composition, which is a number in binary: each part is a 1 with the zeros "
         "after it."},
        {38566, 1, 100000000000000, numerators, FRACTIONS},
        {38567, 0, 99999999999999, denominators, FRACTIONS},
        {38568, 0, 100000000000000, positive_numerators, FRACTIONS},
        {38569, 0, 100000000000000, positive_denominators, FRACTIONS},
        {20652, 1, 99999999999999, diagonal_numerators, FRACTIONS},
        {20653, 1, 99999999999999, diagonal_denominators, FRACTIONS},
    };
    // so that others can use their entries
    static const map<string, vector<int>> LAYOUTS{
        {"rows 0 0 n", {7318, 8279, 48993, 48994, 49310, 53120, 84938}},
        {"rows 1 1 n", {1263, 2260, 4736, 8275, 8277, 8284, 8292, 51731}},
        {"rows 0 0 2*n", {27907}},
        {"down 0 0", {48720}},
    };
    for (NativeSequence &sequence : all)
        for (const auto &[layout, ids] : LAYOUTS)
            if (find(ids.begin(), ids.end(), sequence.id) != ids.end()) sequence.layout = layout;
    return all;
}
