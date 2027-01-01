// Matrices of 0 and 1 up to permutations of the rows and columns, in the family GT.
//
// Burnside's lemma: the average number of matrices that a permutation of the rows and one of the columns leave as they are.
// A cycle of i rows and one of k columns share gcd(i, k) orbits of entries, each with one free choice. So for fixed cycles of
// the rows, a cycle of k columns has w(k) choices, 2 to the power of the sum of all gcd(i, k), and the sum over all
// permutations of m columns is the coefficient of x^m in exp(the sum of w(k) x^k / k).
//
// If rows or columns can also be complemented, half of the cycles have an odd number of complements. For a cycle of i rows and
// one of k columns, an entry is back after lcm(i, k) steps, so it goes through the cycle with the complements lcm(i, k) / i or
// lcm(i, k) / k times, and that has to be even.
//
// 50 rows have 204,226 types of permutations, and the result has 624 digits, so this has to be fast:
//   - It calculates modulo 8 primes at once, which the compiler turns into vector instructions.
//   - Most types have few cycles and add little. For r rows with c cycles and m columns, all of them together add less than
//     2^(c m), and r! m! times that is whole. So these numbers are kept apart for each c, and those with a small c need fewer
//     primes.

#include <array>
#include <cmath>
#include <numeric>

#include "native/grids.hpp"
#include "native/modular_series.hpp"
#include "num/big_math.hpp"

namespace {

enum class Complement { None, Rows, Columns };

constexpr size_t LANES = 8;           // primes at once
using Lanes = array<uint32_t, LANES>;  // a number modulo each of them, in Montgomery form

inline uint32_t reduce(ull a, uint32_t p, uint32_t minus_inverse) {  // a / 2^32 mod p, for a < 2^32 p
    const uint32_t q = (uint32_t)a * minus_inverse, result = (uint32_t)((a + (ull)q * p) >> 32);
    return result >= p ? result - p : result;
}

// What stays the same for all types of rows
struct SeriesTables {
    Lanes p, minus_inverse;
    vector<Lanes> inverses, shifted_inverses;  // 1 / k, and 2^32 / k
};

// The coefficients of exp(w(1) x + w(2) x^2 / 2 + ... + w(longest) x^longest / longest) up to x^columns, where series[0] is
// there already. Nearly all of the time is spent here: m series[m] = w(1) series[m - 1] + w(2) series[m - 2] + ...
__attribute__((always_inline)) inline void exponential(const SeriesTables &t, const Lanes *choices, Lanes *series, ll columns, ll longest) {
    static constexpr ll AT_ONCE = 15;  // so many products of numbers below 2^30 fit in 64 bits
    for (ll m = 1; m <= columns; m++) {
        array<ull, LANES> low{}, high{};
        const ll last = min(m, longest);
        for (ll k = 1; k <= last; k += AT_ONCE) {
            array<ull, LANES> sum{};
            for (ll j = k; j <= min(last, k + AT_ONCE - 1); j++)
                for (size_t l = 0; l < LANES; l++) sum[l] += (ull)series[m - j][l] * choices[j][l];
            for (size_t l = 0; l < LANES; l++) low[l] += (uint32_t)sum[l], high[l] += sum[l] >> 32;
        }
        for (size_t l = 0; l < LANES; l++) {
            const uint32_t a = reduce(low[l], t.p[l], t.minus_inverse[l]), b = reduce(high[l], t.p[l], t.minus_inverse[l]);
            series[m][l] = reduce((ull)a * t.inverses[m][l] + (ull)b * t.shifted_inverses[m][l], t.p[l], t.minus_inverse[l]);
        }
    }
}

// The same function twice, because processors with AVX2 can do 4 products at once instead of 2
void exponential_plain(const SeriesTables &t, const Lanes *choices, Lanes *series, ll columns, ll longest) {
    exponential(t, choices, series, columns, longest);
}
#if defined(__x86_64__) && defined(__GNUC__)
__attribute__((target("avx2"))) void exponential_avx2(const SeriesTables &t, const Lanes *choices, Lanes *series, ll columns, ll longest) {
    exponential(t, choices, series, columns, longest);
}
const auto best_exponential = __builtin_cpu_supports("avx2") ? exponential_avx2 : exponential_plain;
#else
const auto best_exponential = exponential_plain;
#endif

class UpToPermutations {
public:
    // Only the types with at least "least_cycles" cycles of rows. all_columns: also for fewer columns than these
    UpToPermutations(const vector<Field> &fields, ll rows, ll columns, Complement complement, ll least_cycles, bool all_columns)
        : columns(columns), complement(complement), least_cycles(least_cycles), exponents((size_t)columns + 1),
          choices((size_t)columns + 1), series((size_t)columns + 1), by_cycles((size_t)rows + 1),
          by_columns(all_columns ? (size_t)columns + 1 : 0) {
        const auto lanes = [&](const auto &value) {
            Lanes result;
            for (size_t l = 0; l < LANES; l++) result[l] = value(fields[l]);
            return result;
        };
        tables.p = lanes([](const Field &f) { return f.p; });
        tables.minus_inverse = lanes([](const Field &f) {
            uint32_t x = f.p;  // 3 bits of the inverse modulo 2^32 are right, and each step doubles that
            for (int i = 0; i < 4; i++) x *= 2 - f.p * x;
            return 0 - x;
        });
        const Lanes one = lanes([](const Field &f) { return f.one(); }), two = lanes([](const Field &f) { return f.from(2); });
        half = lanes([](const Field &f) { return f.invert(f.from(2)); });
        powers.push_back(one);
        for (ll i = 0; i < rows * columns; i++) powers.push_back(multiply(powers.back(), two));
        for (ll k = 0; k <= max(rows, columns); k++) {
            tables.inverses.push_back(lanes([k](const Field &f) { return k ? f.inverse(k) : 0; }));
            tables.shifted_inverses.push_back(lanes([k](const Field &f) { return k ? f.from((ll)f.inverse(k)) : 0; }));
        }
        for (ll i = 0; i <= rows; i++) {
            common.emplace_back();
            for (ll k = 0; k <= columns; k++) common.back().push_back((int)gcd(i, k));
        }
        series[0] = one;
        choose({rows, rows, false, 0, 0, one, 64, -1}, fields[0].limits);
    }

    // The numbers divided by (rows)! (columns)!, before dividing by the number of permutations
    const Lanes &with_cycles(ll c) const { return by_cycles[(size_t)c]; }   // the types with c cycles of rows
    const Lanes &with_columns(ll m) const { return by_columns[(size_t)m]; }  // all types, for m columns

private:
    const ll columns;
    const Complement complement;
    const ll least_cycles;
    SeriesTables tables;
    Lanes half;
    vector<Lanes> powers;        // of 2
    vector<vector<int>> common;  // gcd(i, k)
    vector<int> exponents;       // the free choices for a cycle of k columns
    vector<Lanes> choices;       // w(k)
    vector<Lanes> series, by_cycles, by_columns;

    Lanes multiply(const Lanes &a, const Lanes &b) const {
        Lanes result;
        for (size_t l = 0; l < LANES; l++) result[l] = reduce((ull)a[l] * b[l], tables.p[l], tables.minus_inverse[l]);
        return result;
    }

    void add(Lanes &a, const Lanes &b) const {
        for (size_t l = 0; l < LANES; l++) a[l] = a[l] + b[l] >= tables.p[l] ? a[l] + b[l] - tables.p[l] : a[l] + b[l];
    }

    // Some cycles of rows
    struct Cycles {
        ll left;            // rows that aren't in a cycle yet
        ll length;          // of the last cycle. The next ones aren't longer
        bool odd;           // does it have an odd number of complements?
        ll same, count;     // how many are like the last one, and all
        Lanes weight;       // 1 / (the number of permutations of the rows that commute with one of this type)
        int least_twos;     // factors 2 in the lengths: the least number of them,
        int most_of_odd;    // and the most for those with an odd number of complements
    };

    void choose(const Cycles &c, Limits &limits) {
        if (c.left == 0) {
            add_type(c);
            limits.tick(columns * columns + 50);
            return;
        }
        // the other rows can be in cycles of length 1 at best
        for (ll i = min({c.left, c.length, c.count + 1 + c.left - least_cycles}); i >= 1; i--) {
            const int twos = __builtin_ctzll((ull)i);
            for (ll k = 1; k <= columns; k++) exponents[k] += common[i][k];
            for (bool odd : {false, true}) {
                if (odd && complement != Complement::Rows) continue;
                if (i == c.length && c.odd && !odd) continue;  // the ones with an odd number come last
                const ll same = i == c.length && odd == c.odd ? c.same + 1 : 1;
                Lanes weight = multiply(c.weight, multiply(tables.inverses[i], tables.inverses[same]));
                if (complement == Complement::Rows) weight = multiply(weight, half);
                choose({c.left - i, i, odd, same, c.count + 1, weight, min(c.least_twos, twos), odd ? max(c.most_of_odd, twos) : c.most_of_odd},
                       limits);
            }
            for (ll k = 1; k <= columns; k++) exponents[k] -= common[i][k];
        }
    }

    void add_type(const Cycles &c) {
        for (ll k = 1; k <= columns; k++) {
            const int twos = __builtin_ctzll((ull)k);
            const bool halved = complement == Complement::Columns && twos >= c.least_twos;  // not for an odd number of complements
            choices[k] = twos <= c.most_of_odd ? Lanes{} : powers[exponents[k] - halved];
        }
        // If only the last coefficient matters, cycles longer than half of the columns come at most once.
        const ll longest = by_columns.empty() ? columns / 2 : columns;
        best_exponential(tables, choices.data(), series.data(), columns, longest);
        for (ll k = longest + 1; k <= columns; k++)
            add(series[columns], multiply(multiply(choices[k], tables.inverses[k]), series[columns - k]));
        add(by_cycles[c.count], multiply(c.weight, series[columns]));
        for (size_t m = 0; m < by_columns.size(); m++) add(by_columns[m], multiply(c.weight, series[m]));
    }
};

// Whole numbers as in whole_numbers, for a calculation that does LANES primes at once: batch(fields, first) makes it, where
// "first" says how many primes there were before, and value(f, result, i, lane) gives its number i modulo
// the prime of f, which is in that lane.
template <class Batch, class Value>
vector<BigInt> whole_numbers_in_lanes(size_t count, ll size, Batch batch, Value value, Limits &limits) {
    size_t calls = 0;
    vector<Field> fields;
    optional<UpToPermutations> result;
    return whole_numbers(count, size, [&](const Field &f) {
        const size_t lane = calls % LANES;
        if (lane == 0) {
            result.reset();
            fields.clear();
            fields.reserve(LANES);
            for (uint32_t prime = f.p; fields.size() < LANES; prime = Field::prime_for(size, prime))
                fields.emplace_back(prime, size, limits);
            result.emplace(batch(fields, (ll)calls));
        }
        if (fields[lane].p != f.p) throw EvalError(Failure::Internal, "the primes have another order");
        calls++;
        Series values;
        for (size_t i = 0; i < count; i++) values.push_back(value(f, *result, (ll)i, lane));
        return values;
    }, limits);
}

// rows x columns matrices
Num matrices(ll rows, ll columns, Complement complement, Limits &limits) {
    const auto log2_factorial = [](ll n) { return lgamma((double)n + 1) / log(2.0); };
    const double factorials = log2_factorial(rows) + log2_factorial(columns);
    limits.check_digits(((double)(rows * columns) - factorials) * log10(2.0) - 5);
    const auto batch = [&](const vector<Field> &fields, ll primes) {
        // A number is known when it is smaller than the product of all primes but 3, which are all above 2^29
        ll least = 0;
        while (least < rows && (double)(least * columns) + factorials + 1 < 29.0 * (double)(primes - 3)) least++;
        return UpToPermutations(fields, rows, columns, complement, least, false);
    };
    const BigInt permutations = product_range(1, rows, limits) * product_range(1, columns, limits);
    const auto part = [&](const Field &f, const UpToPermutations &result, ll cycles, size_t lane) {
        return f.mul(result.with_cycles(cycles)[lane], f.mul(f.factorial(rows), f.factorial(columns)));
    };
    const vector<BigInt> parts = whole_numbers_in_lanes((size_t)rows + 1, rows + columns + 8, batch, part, limits);
    BigInt sum;
    for (const BigInt &part : parts) sum += part;
    return Num(sum / permutations);
}

// 4 x n matrices for each n up to the last one
vector<Num> matrices_with_4_rows(ll last, Complement complement, Limits &limits) {
    const auto batch = [&](const vector<Field> &fields, ll) { return UpToPermutations(fields, 4, last, complement, 0, true); };
    const auto number = [](const Field &, const UpToPermutations &result, ll n, size_t lane) { return result.with_columns(n)[lane]; };
    vector<Num> result;
    for (BigInt &x : whole_numbers_in_lanes((size_t)last + 1, last + 8, batch, number, limits)) result.push_back(Num(std::move(x)));
    return result;
}

}  // namespace

vector<NativeSequence> matrices_up_to_permutations() {
    const string method = "Burnside's lemma, with a sum over the cycles of the rows and a power series for those of the columns. "
                          "Calculated modulo many primes.";
    struct Square {
        int id;
        ll more_columns;
        Complement complement;
    };
    vector<NativeSequence> all;
    for (const auto &[id, more, complement] :
         vector<Square>{{2724, 0, Complement::None}, {2725, 1, Complement::None}, {2728, 2, Complement::None}, {6383, 0, Complement::Columns}}) {
        NativeSequence sequence;
        sequence.id = id;
        sequence.offset = 0;
        sequence.largest = 50;
        sequence.compute = [=](const Num &n, Limits &limits) { return matrices(n.small(), n.small() + more, complement, limits); };
        sequence.method = method;
        all.push_back(sequence);
    }
    for (const auto &[id, complement] : vector<pair<int, Complement>>{{6148, Complement::None}, {6382, Complement::Rows}})
        all.push_back(from_list(id, 0, 10000, [=](ll n, Limits &limits) { return matrices_with_4_rows(n, complement, limits); }, method));
    return all;
}
