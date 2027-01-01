// The sequences of GT-1 with an algorithm of their own: lines in a grid, bishops, Latin rectangles, matrices of whole numbers
// with equal sums, spanning trees and alternating sign matrices. tests/test_grids.cpp compares them with direct
// calculations.

#include <cmath>
#include <map>
#include <numeric>

#include "native/grids.hpp"
#include "native/modular_series.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

vector<Num> to_nums(vector<BigInt> numbers) {
    vector<Num> result;
    for (BigInt &x : numbers) result.push_back(Num(std::move(x)));
    return result;
}

// ---- lines through the points of an n x n grid ----

// The sum of n - x over the multiples x of d with 0 < x < n
i128 steps_along(ll n, ll d) {
    const ll q = (n - 1) / d;
    return (i128)q * n - (i128)d * q * (q + 1) / 2;
}

// Euler's phi and the Moebius function for 1, ..., n
vector<int> phi_up_to(ll n, Limits &limits) {
    vector<int> phi((size_t)n + 1);
    iota(phi.begin(), phi.end(), 0);
    limits.tick(4 * n);
    for (ll p = 2; p <= n; p++)
        if (phi[p] == p)
            for (ll m = p; m <= n; m += p) phi[m] -= phi[m] / (int)p;
    return phi;
}

vector<signed char> moebius_up_to(ll n, Limits &limits) {
    vector<signed char> mu((size_t)n + 1, 1);
    limits.tick(4 * n);
    for (ll p : primes_up_to(n, limits)) {
        for (ll m = p; m <= n; m += p) mu[m] = (signed char)-mu[m];
        if (p <= n / p)
            for (ll m = p * p; m <= n; m += p * p) mu[m] = 0;
    }
    return mu;
}

// A000938: three points on a line. Two of them that are x and y apart have gcd(x, y) - 1 points between them, so the number
// is the sum of (n - x) (n - y) (gcd(x, y) - 1) over all steps up to direction, and gcd(x, y) is the sum of phi(d) over the d
// that divide both.
Num collinear_triples(ll n, const vector<int> &phi, Limits &limits) {
    i128 slanted = 0, straight = 0;  // steps with x, y > 0, and with y = 0
    limits.tick(n);
    for (ll d = 1; d < n; d++) {
        const i128 sum = steps_along(n, d);
        slanted += phi[d] * sum * sum;
    }
    const i128 all = steps_along(max(n, 1LL), 1);
    slanted -= all * all;
    for (ll x = 1; x < n; x++) straight += (i128)(n - x) * n * (x - 1);
    return to_num(2 * (slanted + straight));
}

// Pairs of points of the grid that are k (x, y) apart, for x and y without a common factor. The pairs with y = 0 or x = 0
// have x or y = 1, and the others are counted for each d that divides x and y, with the Moebius function.
i128 pairs_apart(ll n, ll k, const vector<signed char> &mu, Limits &limits) {
    if (k >= n) return 0;
    i128 slanted = 0;
    limits.tick(n / k);
    for (ll d = 1; d * k < n; d++) {
        if (!mu[d]) continue;
        const i128 sum = steps_along(n, d * k);
        slanted += mu[d] * sum * sum;
    }
    return 2 * ((i128)n * (n - k) + slanted);
}

// Lines through exactly k points, or through at least 2 for k = 0. A line with m points has m - k pairs that are k steps
// apart, so the second difference of these numbers of pairs belongs to one m only.
Num lines_through(ll n, ll k, const vector<signed char> &mu, Limits &limits) {
    if (k == 0) return to_num(pairs_apart(n, 1, mu, limits) - pairs_apart(n, 2, mu, limits));
    return to_num(pairs_apart(n, k - 1, mu, limits) - 2 * pairs_apart(n, k, mu, limits) + pairs_apart(n, k + 1, mu, limits));
}

// For a term that needs a table of an arithmetic function up to n, which all others use too
template <class Table, class Value>
NativeSequence with_table(int id, ll offset, ll largest, Table table, Value value, const string &method) {
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = offset;
    sequence.largest = largest;
    sequence.compute = [=](const Num &n, Limits &limits) {
        return value(n.small(), table(max(n.small(), 1LL), limits), limits);
    };
    sequence.list = [=](ll n, Limits &limits) {
        const auto values = table(max(n, 1LL), limits);
        vector<Num> result;
        for (ll i = offset; i <= n; i++) result.push_back(value(i, values, limits));
        return result;
    };
    sequence.list_up_to = 10000;  // the list takes about n^2 steps, and a term n
    sequence.method = method;
    return sequence;
}

vector<NativeSequence> lines_in_grids() {
    vector<NativeSequence> all;
    all.push_back(with_table(938, 1, 10000000, phi_up_to, collinear_triples,
                             "Adds up phi(d) times the steps between two points that are multiples of d in both directions."));
    for (int k = 0; k <= 10; k++) {
        if (k == 1) continue;
        all.push_back(with_table(
            k ? 18807 + k : 18808, 0, 10000000, moebius_up_to,
            [k](ll n, const vector<signed char> &mu, Limits &limits) { return lines_through(n, k, mu, limits); },
            "Counts the pairs of points that are a fixed number of steps apart on a line, with the Moebius function. The second "
            "difference of these numbers gives the lines."));
    }
    return all;
}

// ---- bishops ----

// A002465: n bishops on an n x n board. Those on the two colors don't meet. The diagonals of one color in one direction are
// the rows of a board for rooks, and each contains the ones that are shorter: a row of length l has l - r free squares if r
// shorter rows are taken. A bigger board has one more row of each kind, so all n share the calculation.
vector<Num> bishops(ll last, Limits &limits) {
    vector<BigInt> one{1}, other{1};  // ways to place 0, 1, ... bishops on each color
    auto add_row = [&](vector<BigInt> &ways, ll length) {
        ways.push_back(0);
        for (ll r = (ll)ways.size() - 1; r > 0; r--)
            if (length >= r) ways[r] += ways[r - 1] * (length - r + 1), limits.tick(2 + 2 * (ll)ways[r].a.size());
    };
    vector<Num> result{1};
    for (ll n = 1; n <= last; n++) {
        // The color without the long diagonal has rows of length ..., n - 3, n - 3, n - 1, n - 1, and the other one those of
        // the last board, which had no long diagonal of this color, and one of length n
        swap(one, other);
        add_row(one, n);
        BigInt sum;
        for (ll k = 0; k <= n; k++)
            if (k < (ll)one.size() && n - k < (ll)other.size()) sum += big_mul(one[k], other[n - k], limits);
        limits.check_digits((double)sum.size());
        result.push_back(Num(sum));
        add_row(one, n);  // the next board has two rows of this length
    }
    return result;
}

// ---- Latin rectangles with 4 rows ----

// A003170: the first row is 1, 2, ..., n. Like Gessel's formula for 3 rows ("Counting Latin rectangles", 1987).
//
// Take a variable z_B for each set B of rows. Whether the entries of a column are different is a sum over the ways to split
// its rows into sets of equal ones, with the Moebius function of the set partitions:
//   f = z1 z2 z3 z4 - (6 terms z12 z3 z4) + (3 terms z12 z34) + 2 (4 terms z123 z4) - 6 z1234.
// Each number is once in every row, so it splits the rows into sets too: g is the same with only plus signs. Every set of a
// column has to be one of its number, which can be paired in m! ways if there are m of the same B. So the number of
// rectangles is n!^2 times the coefficient of s^n u^n in <exp(s f), exp(u g)>, where <z^m, z^m> = m!, and other products
// are 0. These products are integrals over exp(-|z|^2), and with w = s u and r_i = |z_i|^2, doing them one after the other
// gives, for the pairs, the triples and the set of all four rows,
//   (1 - w)^-3 exp(-w e2(r) / (1 - w)),   exp(2 w e1(r)),   exp(-6 w),
// where e1 and e2 are the elementary symmetric polynomials. For k terms z1 z2 z3 z4 from each side, the pairs also turn the
// factor w^k into w^k ((1 + 2w) / (1 - w))^(2k). What is left is an integral over r of e4^k / k!^2 times exp(-(1 - 2w) e1)
// and the factor with e2. In it, M(k, m) is the integral of e4^k e2^m exp(-e1).
class LatinRectangles {
public:
    LatinRectangles(const Field &f, ll n): f(f), size((size_t)n + 1) {
        const Series minus_w = power(1, -1, 1);        // 1 - w
        const Series scale = power(1, -2, -1);         // 1 / (1 - 2w)
        const Series pair = multiply(f, power(1, -1, -1), multiply(f, scale, scale));
        // each e2 brings -w / (1 - w) / (1 - 2w)^2, and each e4 w ((1 + 2w) / (1 - w))^2 / (1 - 2w)^4
        Series ratio = multiply(f, multiply(f, power(1, 2, 1), power(1, -1, -1)), multiply(f, scale, scale));
        ratio = multiply(f, ratio, ratio);
        Series start((size_t)n + 1);  // exp(-6 w) (1 - w)^-3 (1 - 2w)^-4
        for (ll i = 0; i <= n; i++) start[i] = f.mul(f.power(f.from(-6), i), f.inverse_factorial(i));
        for (int i = 0; i < 3; i++) start = multiply(f, start, power(1, -1, -1));
        for (int i = 0; i < 4; i++) start = multiply(f, start, scale);
        total.assign(size, 0);
        Series factor = start;  // for k and m = 0, without w^k
        vector<Series> with_pairs{Series(size)};
        with_pairs[0][0] = f.one();
        for (ll m = 1; m <= n; m++) with_pairs.push_back(multiply(f, with_pairs.back(), pair));
        for (ll k = 0; k <= n; k++) {
            Series inner(size);  // the sum over m of M(k, m) (-w)^m / m! pair^m
            const Series moments = moments_with(k, n - k);
            for (ll m = 0; k + m <= n; m++) {
                Residue c = moments[m];
                if (m % 2) c = f.negative(c);
                for (ll i = 0; k + m + i <= n; i++) inner[m + i] = f.add(inner[m + i], f.mul(c, with_pairs[m][i]));
            }
            f.limits.tick((n - k) * (n - k) / 2);
            inner = multiply(f, inner, factor);
            const Residue c = f.mul(f.inverse_factorial(k), f.inverse_factorial(k));
            for (ll i = 0; k + i <= n; i++) total[k + i] = f.add(total[k + i], f.mul(c, inner[i]));
            factor = multiply(f, factor, ratio);
        }
    }

    Series with_first_row() const {  // in order, for each n
        Series result = total;
        for (size_t n = 0; n < size; n++) result[n] = f.mul(result[n], f.factorial((ll)n));
        return result;
    }

private:
    const Field &f;
    size_t size;
    Series total;

    // (a + b w)^exponent for exponent 1 or -1
    Series power(ll a, ll b, int exponent) const {
        Series series(size);
        series[0] = f.from(a);
        if (size > 1) series[1] = f.from(b);
        if (exponent > 0) return series;
        Series one(size);
        one[0] = f.one();
        return divide(f, one, series);
    }

    // M(k, m) / m! for m = 0, ..., last: the integral of (r1 r2 r3 r4)^k e2^m exp(-r1 - r2 - r3 - r4) from 0 to infinity. With
    // x = r1 + r2 and y = r3 + r4, e2 is r1 r2 + r3 r4 + x y, and the integral of (r1 r2)^j over r1 + r2 = x is
    // x^(2j + 1) j!^2 / (2j + 1)!. So it is a sum over the powers a, b and c of these three, with a + b + c = m.
    Series moments_with(ll k, ll last) const {
        Series result((size_t)last + 1);
        for (ll c = 0; c <= last; c++) {
            const size_t length = (size_t)(last - c) + 1;
            Series factor(length);  // for a, and the same for b
            for (size_t a = 0; a < length; a++) {
                const ll j = k + (ll)a;
                factor[a] = f.mul(f.mul(half(j), f.inverse_factorial((ll)a)), f.factorial(2 * j + 1 + c));
            }
            for (size_t sum = 0; sum < length; sum++) {
                const Residue both = f.reversed_products(factor.data(), factor.data(), sum + 1);
                result[sum + (size_t)c] = f.add(result[sum + (size_t)c], f.mul(both, f.inverse_factorial(c)));
            }
            f.limits.tick(1 + (ll)(length * length) / 16);
        }
        return result;
    }

    Residue half(ll j) const { return f.mul(f.mul(f.factorial(j), f.factorial(j)), f.inverse_factorial(2 * j + 1)); }
};

// The same for 3 rows, which gives Gessel's formula: n! times the coefficient of w^n in the sum over k of
// k! w^k exp(2w) / (1 + w)^(3k + 3). A000186 has these numbers for n = 0, 1, ...
Series latin_rectangles_with_3_rows(const Field &f, ll last) {
    const size_t size = (size_t)last + 1;
    Series cube(size), factor(size), total(size);  // 1 / (1 + w)^3, and exp(2w) / (1 + w)^(3k + 3)
    for (ll i = 0; i <= last; i++) {
        cube[i] = f.mul(f.mul(f.factorial(i + 2), f.inverse_factorial(i)), f.inverse(2));
        if (i % 2) cube[i] = f.negative(cube[i]);
        factor[i] = f.mul(f.power(f.from(2), i), f.inverse_factorial(i));
    }
    for (ll k = 0; k <= last; k++) {
        factor = multiply(f, factor, cube);
        for (ll i = 0; k + i <= last; i++) total[k + i] = f.add(total[k + i], f.mul(f.factorial(k), factor[i]));
        factor.resize((size_t)max(1LL, last - k));  // the later ones start with a higher power of w
        cube.resize(factor.size());
    }
    f.limits.tick(4 * last * last);
    for (ll n = 0; n <= last; n++) total[n] = f.mul(total[n], f.factorial(n));
    return total;
}

// If the first column is in order too, there are (n - 1)! / (n - rows)! times fewer.
vector<Num> latin_rectangles(int rows, ll first, ll last, bool reduced, Limits &limits) {
    limits.check_digits((rows - 1) * lgamma((double)last + 1) / std::log(10.0) - 5);
    const auto remainders = [&](const Field &f) {
        const Series all = rows == 3 ? latin_rectangles_with_3_rows(f, last) : LatinRectangles(f, last).with_first_row();
        Series result;
        for (ll n = first; n <= last; n++) {
            Residue value = all[n];
            for (ll row = 1; row < rows && reduced; row++) value = f.mul(value, f.inverse(n - row));
            result.push_back(value);
        }
        return result;
    };
    return to_nums(whole_numbers((size_t)(last - first + 1), 4 * last + 8, remainders, limits));
}

// ---- matrices with all row and column sums 3 ----

// A001500, with entries from 0 on, and A001501, with 0 and 1. Each row is one of three kinds: three units in any columns,
// a unit and a pair in the same column, or three units in the same one. With p(i) for the i-th power sum of the columns, a row
// is (p1^3 + 3 p1 p2 + 2 p3) / 6, or with a minus before 3 for 0 and 1. For k rows and columns of the third kind, j of the
// second and l of the first, there are n!^2 / (k! j! l!^2 6^(n + l)) 2^k (+-3)^j (3l + j)! ways.
vector<Num> sums_of_three(ll last, bool zero_one, Limits &limits) {
    limits.check_digits(lgamma(3 * (double)last + 1) / std::log(10.0) - 2 * (double)last * log10(6.0) - 5);
    const auto remainders = [&](const Field &f) {
        const size_t size = (size_t)last + 1;
        const Residue sixth = f.inverse(6), three = f.from(zero_one ? -3 : 3);
        Series units(size), pairs(size), triples(size);
        for (ll i = 0; i <= last; i++) {
            units[i] = f.mul(f.power(sixth, i), f.mul(f.inverse_factorial(i), f.inverse_factorial(i)));
            pairs[i] = f.mul(f.power(three, i), f.inverse_factorial(i));
            triples[i] = f.mul(f.power(f.from(2), i), f.inverse_factorial(i));
        }
        Series sums(size);
        for (ll l = 0; l <= last; l++)
            for (ll j = 0; l + j <= last; j++)
                sums[l + j] = f.add(sums[l + j], f.mul(f.mul(units[l], pairs[j]), f.factorial(3 * l + j)));
        f.limits.tick(last * last);
        Series result = multiply(f, sums, triples);
        for (ll n = 0; n <= last; n++)
            result[n] = f.mul(f.mul(result[n], f.power(sixth, n)), f.mul(f.factorial(n), f.factorial(n)));
        return result;
    };
    return to_nums(whole_numbers((size_t)last + 1, 3 * last + 8, remainders, limits));
}

// ---- matrices of whole numbers with equal sums ----

// n x n matrices with entries from 0 on where every row and column has the sum r. The upper and the lower half of the rows only
// have to fit together in the column sums, and the order of the columns doesn't matter. So for each half, this lists the
// numbers of matrices with given column sums in decreasing order, one column after the other. All ways to begin a list share
// the work for these columns.
class HalfMatrices {
public:
    HalfMatrices(int rows, int columns, int r, Limits &limits): rows(rows), columns(columns), r(r), limits(limits) {
        cells = 1;
        for (int row = 0; row < rows; row++) cells *= (size_t)r + 1;
        add_columns({1}, 0, r);
    }

    vector<pair<vector<int>, ull>> lists;  // the column sums, and the number of matrices

private:
    const int rows, columns, r;
    Limits &limits;
    size_t cells;  // one for each way that the row sums can be so far, from 0 to r each
    vector<int> sums;

    // calls visit(cell, total) for each cell, where total is the sum of its row sums
    template <class Visit> void for_each_cell(Visit visit) const {
        vector<int> row_sums((size_t)rows);
        int total = 0;
        for (size_t cell = 0; cell < cells; cell++) {
            visit(cell, total);
            for (size_t row = 0; row < row_sums.size(); row++) {
                total++;
                if (++row_sums[row] <= r) break;
                total -= r + 1;
                row_sums[row] = 0;
            }
        }
    }

    // "ways" has the numbers for the columns so far, only for the cells with the right total, in their order. No other
    // column has a larger sum than "largest".
    void add_columns(const vector<ull> &ways, int total, int largest) {
        vector<ull> table(cells);
        if (sums.empty()) table[0] = 1;
        else {
            size_t next = 0;
            for_each_cell([&](size_t cell, int t) {
                if (t == total) table[cell] = ways[next++];
            });
        }
        // Adding up along each row sum allows any entries for the next column. Its sum is what the total has gained.
        for (size_t step = 1; step < cells; step *= (size_t)r + 1)
            for (size_t block = 0; block < cells; block += step * ((size_t)r + 1))
                for (size_t cell = block + step; cell < block + step * ((size_t)r + 1); cell++) table[cell] += table[cell - step];
        limits.tick((ll)cells * (rows + 2) / 2);

        const int left = rows * r - total, columns_left = columns - (int)sums.size();
        const auto possible = [&](int sum) { return sum <= min(largest, left) && left - sum <= sum * (columns_left - 1); };
        vector<vector<ull>> next((size_t)r + 1);
        vector<ull> all((size_t)r + 1);
        for_each_cell([&](size_t cell, int t) {
            const int sum = t - total;
            if (sum < 0 || !possible(sum)) return;
            if (columns_left > 2) next[(size_t)sum].push_back(table[cell]);
            else all[(size_t)sum] += table[cell];  // the last column has what is left in each row
        });
        for (int sum = 0; sum <= r; sum++) {
            if (!possible(sum)) continue;
            sums.push_back(sum);
            if (columns_left > 2) add_columns(next[(size_t)sum], total + sum, sum);
            else {
                sums.push_back(left - sum);
                lists.push_back({sums, all[(size_t)sum]});
                sums.pop_back();
            }
            sums.pop_back();
        }
    }
};

i128 equal_sum_matrices(int n, int r, Limits &limits) {  // for n >= 3
    const HalfMatrices upper(n / 2, n, r, limits), lower(n - n / 2, n, r, limits);
    map<vector<int>, ull> matching;
    for (auto [sums, ways] : lower.lists) {
        for (int &x : sums) x = r - x;  // what this leaves for the upper half
        reverse(sums.begin(), sums.end());
        matching[sums] = ways;
    }
    i128 result = 0;
    for (const auto &[sums, ways] : upper.lists) {
        i128 orders = 1;  // n! / (the factorials of how often each sum comes)
        for (size_t i = 0, same = 0; i < sums.size(); i++) {
            same = i && sums[i] == sums[i - 1] ? same + 1 : 1;
            orders = orders * (ll)(i + 1) / (ll)same;
        }
        const auto found = matching.find(sums);
        if (found != matching.end()) result += orders * ways * found->second;
    }
    return result;
}

// For a fixed n, their number is a polynomial H in r of degree (n - 1)^2, with H(-1) = ... = H(1 - n) = 0 and
// H(-n - r) = (-1)^(n - 1) H(r): Stanley, Duke Math. J. 40 (1973), 607. So the first values give all others.
struct SumPolynomial {
    ll first;                // the r where the known values start
    vector<Num> differences;  // H(first), and its first, second, ... differences there
};

SumPolynomial equal_sums(int n, Limits &limits) {
    const int degree = (n - 1) * (n - 1), needed = (degree + 1 - (n - 1) + 1) / 2;
    vector<Num> values((size_t)n - 1);  // the zeros
    for (int r = 0; r < needed; r++) {
        const Num value = to_num(equal_sum_matrices(n, r, limits));
        values.push_back(value);
        values.insert(values.begin(), n % 2 ? value : -value);
    }
    SumPolynomial result{-(n - 1) - needed, {}};
    while (!values.empty()) {
        result.differences.push_back(values[0]);
        for (size_t i = 0; i + 1 < values.size(); i++) values[i] = values[i + 1] - values[i];
        values.pop_back();
    }
    return result;
}

Num evaluate(const SumPolynomial &polynomial, const Num &r, Limits &limits) {
    const BigInt x = (r - Num(polynomial.first)).to_big();
    BigInt sum, binomial = 1;
    for (size_t k = 0; k < polynomial.differences.size(); k++) {
        sum += big_mul(binomial, polynomial.differences[k].to_big(), limits);
        binomial = big_mul(binomial, x - BigInt((ll)k), limits) / (ll)(k + 1);
    }
    return Num(sum);
}

NativeSequence equal_sums_sequence(int id, int n) {
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = 0;
    sequence.compute = [n](const Num &r, Limits &limits) { return evaluate(equal_sums(n, limits), r, limits); };
    sequence.list = [n](ll last, Limits &limits) {
        const SumPolynomial polynomial = equal_sums(n, limits);
        vector<Num> result;
        for (ll r = 0; r <= last; r++) result.push_back(evaluate(polynomial, r, limits));
        return result;
    };
    sequence.slow_alone = true;
    sequence.method = "A polynomial in n of degree " + std::to_string((n - 1) * (n - 1)) +
                      ". Its first values come from the upper and the lower half of the matrix, which have to fit together in the "
                      "column sums.";
    return sequence;
}

// ---- determinants and Pfaffians ----

using Matrix = vector<Series>;

Residue determinant(const Field &f, Matrix m) {
    Residue result = f.one();
    const size_t n = m.size();
    f.limits.tick((ll)(n * n * n) / 4 + 1);
    for (size_t i = 0; i < n; i++) {
        size_t pivot = i;
        while (pivot < n && !m[pivot][i]) pivot++;
        if (pivot == n) return 0;
        if (pivot != i) swap(m[pivot], m[i]), result = f.negative(result);
        result = f.mul(result, m[i][i]);
        const Residue inverse = f.invert(m[i][i]);
        for (size_t row = i + 1; row < n; row++) {
            if (!m[row][i]) continue;
            const Residue factor = f.mul(m[row][i], inverse);
            for (size_t k = i; k < n; k++) m[row][k] = f.sub(m[row][k], f.mul(factor, m[i][k]));
        }
    }
    return result;
}

// A007341: the matrix-tree theorem gives the product of 4 - 2 cos(pi i / n) - 2 cos(pi j / n) over all i, j = 0, ..., n - 1
// but 0, 0, divided by n^2. Those with i = 0 or j = 0 have the product n^2. The others are the values of the Chebyshev
// polynomial U at (4 - x) / 2, of degree n - 1, for the eigenvalues x of a path with n - 1 points, so a determinant.
Residue spanning_trees(const Field &f, ll n) {
    const size_t size = (size_t)n - 1;
    Matrix last(size, Series(size)), now = last;  // U of degree -1 and 0
    for (size_t i = 0; i < size; i++) now[i][i] = f.one();
    const Residue four = f.from(4);
    for (ll degree = 1; degree < n; degree++) {  // U_k = (4 - path) U_(k - 1) - U_(k - 2)
        Matrix next(size, Series(size));
        for (size_t i = 0; i < size; i++)
            for (size_t j = 0; j < size; j++) {
                Residue value = f.sub(f.mul(four, now[i][j]), last[i][j]);
                if (i > 0) value = f.sub(value, now[i - 1][j]);
                if (i + 1 < size) value = f.sub(value, now[i + 1][j]);
                next[i][j] = value;
            }
        last = std::move(now);
        now = std::move(next);
        f.limits.tick((ll)(size * size) + 1);
    }
    return determinant(f, now);
}

// A005163: Behrend, Fischer and Koutschan, "Diagonally symmetric alternating sign matrices" (arXiv 2309.08446, 2023),
// Theorem 1: the Pfaffian of the matrix with the coefficient of u^i v^j in (v - u) (2 + u v) / ((1 - u v) (1 - u - v)), for i
// and j from 0 (n even) or 1 (n odd) to n - 1. Eliminating two rows and columns after the other gives those for all n.
Series symmetric_sign_matrices(const Field &f, ll last) {
    const size_t size = (size_t)last;
    Matrix sums(size, Series(size)), entries = sums;  // sums: of binomial(i + j - 2k, i - k) for k >= 0
    for (size_t i = 0; i < size; i++)
        for (size_t j = 0; j < size; j++) {
            sums[i][j] = f.mul(f.factorial((ll)(i + j)), f.mul(f.inverse_factorial((ll)i), f.inverse_factorial((ll)j)));
            if (i && j) sums[i][j] = f.add(sums[i][j], sums[i - 1][j - 1]);
        }
    auto fraction = [&](size_t i, size_t j) {
        const Residue twice = f.add(sums[i][j], sums[i][j]);
        return i && j ? f.add(twice, sums[i - 1][j - 1]) : twice;
    };
    for (size_t i = 0; i < size; i++)
        for (size_t j = 0; j < size; j++)
            entries[i][j] = f.sub(j ? fraction(i, j - 1) : 0, i ? fraction(i - 1, j) : 0);
    Series result(size + 1);
    result[0] = f.one();
    for (size_t start : {0, 1}) {  // a(n) for n = start + 2, start + 4, ...
        Matrix m = entries;
        Residue pfaffian = f.one();
        if (start == 1) result[1] = pfaffian;
        for (size_t i = start; i + 1 < size; i += 2) {
            const Residue pivot = m[i][i + 1];
            if (!pivot) throw UnusablePrime{};
            pfaffian = f.mul(pfaffian, pivot);
            result[i + 2] = pfaffian;
            const Residue inverse = f.invert(pivot);
            for (size_t row = i + 2; row < size; row++) {
                const Residue a = f.mul(m[row][i], inverse), b = f.mul(m[row][i + 1], inverse);
                for (size_t k = i + 2; k < size; k++)
                    m[row][k] = f.add(m[row][k], f.sub(f.mul(b, m[k][i]), f.mul(a, m[k][i + 1])));
            }
            f.limits.tick((ll)((size - i) * (size - i)));
        }
    }
    return result;
}

vector<Num> all_spanning_trees(ll last, Limits &limits) {
    return to_nums(whole_numbers((size_t)last, last + 2, [&](const Field &f) {
        Series result;
        for (ll n = 1; n <= last; n++) result.push_back(spanning_trees(f, n));
        return result;
    }, limits));
}

vector<Num> all_symmetric_sign_matrices(ll last, Limits &limits) {
    return to_nums(whole_numbers((size_t)last, 2 * last + 2, [&](const Field &f) {
        const Series all = symmetric_sign_matrices(f, last);
        return Series(all.begin() + 1, all.end());
    }, limits));
}

}  // namespace

vector<NativeSequence> matrix_counts() {
    vector<NativeSequence> all = lines_in_grids();
    all.push_back(from_list(2465, 0, 700, bishops,
                            "The bishops on the two colors don't meet. Each color is a board for rooks, whose rows are the diagonals."));
    struct Rectangles {
        int id, rows;
        ll offset, largest;
        bool reduced;
    };
    for (const auto &[id, rows, offset, largest, reduced] :
         vector<Rectangles>{{186, 3, 0, 800, false}, {1623, 3, 3, 800, true}, {3170, 4, 4, 200, false}, {573, 4, 4, 200, true}})
        all.push_back(from_list(id, offset, largest, [=](ll n, Limits &limits) { return latin_rectangles(rows, offset, n, reduced, limits); },
                                "Gessel's formula for Latin rectangles with 3 rows, or one like it for 4 rows. It comes from the Moebius "
                                "function of the ways to split the rows into sets. Calculated modulo many primes."));
    for (bool zero_one : {false, true})
        all.push_back(from_list(zero_one ? 1501 : 1500, 0, 1500, [zero_one](ll n, Limits &limits) { return sums_of_three(n, zero_one, limits); },
                                "A sum over how many rows have three units in different columns, a pair in one, or all three in one. "
                                "Calculated modulo many primes."));
    for (const auto &[id, n] : vector<pair<int, int>>{{3438, 5}, {3439, 6}, {8552, 7}}) all.push_back(equal_sums_sequence(id, n));
    NativeSequence trees = from_list(7341, 1, 90, all_spanning_trees,
                                     "The matrix-tree theorem, as a determinant with n - 1 rows. Calculated modulo many primes.");
    trees.slow_alone = false;
    trees.compute = [](const Num &n, Limits &limits) {
        const auto remainders = [&](const Field &f) { return Series{spanning_trees(f, n.small())}; };
        return Num(whole_numbers(1, n.small() + 2, remainders, limits)[0]);
    };
    all.push_back(trees);
    all.push_back(from_list(5163, 1, 250, all_symmetric_sign_matrices,
                            "The Pfaffian of Behrend, Fischer and Koutschan. Calculated modulo many primes."));
    return all;
}
