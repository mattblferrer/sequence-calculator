// Triangles read by rows: finds the row and column of the n-th entry, then computes that entry alone. And sums of rows.

#include <cmath>
#include <numeric>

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

// A008275, Stirling numbers of the first kind, with signs: https://oeis.org/A008275
static Num stirling_1(const Num &n, Limits &limits) {
    return entry_from_1(n, [](ll i, ll) { return 1 - i; }, [](ll, ll) { return 1LL; }, limits);
}

// A008277, Stirling numbers of the second kind: https://oeis.org/A008277
static Num stirling_2(const Num &n, Limits &limits) {
    return entry_from_1(n, [](ll, ll j) { return j; }, [](ll, ll) { return 1LL; }, limits);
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
    return {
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
        {670, 0, 2000, fubini, "The sum of k! S(n, k) over k, with Stirling numbers of the second kind."},
        {311, 0, 2000, schroeder_4,
         "Counts the trees by their number of inner nodes, one row of the Ward numbers after the other."},
        {38566, 1, 100000000000000, numerators, FRACTIONS},
        {38567, 0, 99999999999999, denominators, FRACTIONS},
        {38568, 0, 100000000000000, positive_numerators, FRACTIONS},
        {38569, 0, 100000000000000, positive_denominators, FRACTIONS},
        {20652, 1, 99999999999999, diagonal_numerators, FRACTIONS},
        {20653, 1, 99999999999999, diagonal_denominators, FRACTIONS},
    };
}
