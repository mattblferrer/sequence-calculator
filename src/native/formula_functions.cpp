// The sequences of the family FM that a formula as text can't describe well, each with its own few lines.

#include <cmath>
#include <map>
#include <numeric>

#include "native/reals.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

// ---- Bessel functions ----

// The nearest integers to K_0(z), ..., K_n(z), for the modified Bessel functions of the second kind.
// Abramowitz and Stegun 9.6.13: K_0(z) = -(log(z/2) + gamma) I_0(z) + the sum over k >= 1 of H_k q^k / k!^2, where
// q = z^2 / 4 and H_k = 1 + 1/2 + ... + 1/k. I_0(z) and I_1(z) are the sums of q^k / k!^2 and (z/2) q^k / (k! (k+1)!).
// The Wronskian I_0 K_1 + I_1 K_0 = 1/z (9.6.15) gives K_1, and K_(k+1) = K_(k-1) + (2k/z) K_k (9.6.26) the others.
// x top / bottom for small top, bottom > 0, which is much faster than a product of two balls. The division errs by < 1.
static Ball scaled(const Ball &x, ll top, ll bottom) {
    return {x.center * top / BigInt(bottom), x.radius * top / BigInt(bottom) + BigInt(1)};
}

static vector<Num> rounded_bessel_k(ll z, ll n, Limits &limits) {
    // K_n(z) is about (n - 1)! (2/z)^n / 2, and the recurrence loses no precision: K grows, so it is the dominant solution
    const double digits = n > 1 ? std::lgamma((double)n) / std::log(10.0) + (double)n * std::log10(2.0 / (double)z) : 0;
    limits.check_digits(digits);
    for (int limbs = (int)(std::max(digits, 0.0) / 9) + 3;; limbs *= 2) {
        const Reals reals(limbs, limits);
        auto ratio = [&](ll top, ll bottom) { return reals.fraction(top, bottom); };
        // term = q^k / k!^2 and with_harmonic = H_k q^k / k!^2, which is with_harmonic q / (k+1)^2 + term / (k+1) next
        Ball i0{0, 0}, i1{0, 0}, harmonic_sum{0, 0}, term = ratio(1, 1), with_harmonic{0, 0};
        ll k = 0;
        for (;; k++) {
            i0 = reals.plus(i0, term);
            harmonic_sum = reals.plus(harmonic_sum, with_harmonic);
            i1 = reals.plus(i1, scaled(term, 1, k + 1));
            term = scaled(term, z * z, 4 * (k + 1) * (k + 1));
            with_harmonic = reals.plus(scaled(with_harmonic, z * z, 4 * (k + 1) * (k + 1)), scaled(term, 1, k + 1));
            limits.tick(1 + (ll)term.center.a.size());
            // The radius grows by a few units each step, so stop when the next term is at most 16 units.
            if (k > 4 * z * z && term.center.abs_val() + term.radius <= BigInt(16)) break;
        }
        // From here on, each term is less than half the one before, so the rest of I_0 and I_1 is below 2 terms. With
        // H_(k+1+m) <= H_(k+1) + m <= k + 2 + m, the rest of the sum with H is below 2 (k + 3) terms.
        const BigInt next_term = term.center.abs_val() + term.radius;
        const Ball rest{0, next_term * 2}, harmonic_rest{0, next_term * (2 * (k + 3))};
        i0 = reals.plus(i0, rest), i1 = reals.times(reals.plus(i1, rest), ratio(z, 2));
        harmonic_sum = reals.plus(harmonic_sum, harmonic_rest);
        const Ball log_term = reals.plus(reals.log(ratio(z, 2)), reals.euler_constant());
        const Ball k0 = reals.minus(harmonic_sum, reals.times(log_term, i0));
        const Ball k1 = reals.divided(reals.minus(ratio(1, z), reals.times(i1, k0)), i0);

        vector<Num> rounded;
        Ball before = k0, now = k1;
        const Ball half = ratio(1, 2);
        for (ll k = 0; k <= n; k++) {
            const optional<BigInt> value = reals.floor(reals.plus(k == 0 ? k0 : now, half));
            if (!value) break;
            rounded.push_back(*value);
            if (k == 0) continue;
            Ball next = reals.plus(before, scaled(now, 2 * k, z));
            limits.tick(1 + (ll)now.center.a.size());
            before = std::move(now);
            now = std::move(next);
        }
        if ((ll)rounded.size() == n + 1) return rounded;
        limits.check_time();
    }
}

// A000155, A000167, A000249: https://oeis.org/A000155
static NativeSequence bessel_k(int id, ll z, ll largest) {
    return from_list(id, 0, largest, [z](ll n, Limits &limits) { return rounded_bessel_k(z, n, limits); },
                     "K_0(" + std::to_string(z) + ") and K_1 from their series, with a bound on the error, then the "
                     "recurrence K_(n+1) = K_(n-1) + (2n/z) K_n, rounded.");
}

// ---- counting up to symmetry ----

// A000616, the 2-colorings of the corners of an n-dimensional cube, up to its symmetries: https://oeis.org/A000616
// The comments say that these are the classes of Boolean functions, and the column k = 2 of A361870.
//
// Burnside: the number of classes is the average of 2^(cycles of g) over the group. g permutes the n coordinates and
// flips some of them, so it is a product of signed cycles: a cycle of length l is negative if it flips an odd number of
// times. Its class has 2^n n! / z elements, with z the product of (2l)^count count! over the lengths and signs (Carter,
// "Conjugacy classes in the Weyl group", 1972, for the hyperoctahedral group). The corners are the products of the
// corners of the cycles, and two cycles of lengths a and b on them make gcd(a, b) cycles of length lcm(a, b).
using CycleCounts = map<ll, BigInt>;  // length -> how many

static CycleCounts corner_cycles(int length, bool negative) {  // of one signed cycle, by following each corner
    const int size = 1 << length;
    vector<char> seen(size);
    CycleCounts counts;
    for (int start = 0; start < size; start++) {
        ll steps = 0;
        for (int x = start; !seen[x]; steps++) {
            seen[x] = 1;
            x = ((x << 1) | (x >> (length - 1))) & (size - 1);  // rotate
            if (negative) x ^= 1;
        }
        if (steps) counts[steps] += BigInt(1);
    }
    return counts;
}

static CycleCounts combine(const CycleCounts &a, const CycleCounts &b, Limits &limits) {
    CycleCounts both;
    for (auto &[x, many_x] : a)
        for (auto &[y, many_y] : b) {
            const ll common = gcd(x, y);
            both[x / common * y] += many_x * many_y * common;
            limits.tick();
        }
    return both;
}

static Num cube_colorings(const Num &index, Limits &limits) {
    const int n = (int)index.small();
    if (n < 0) return 1;
    limits.check_digits((double)(1LL << min(n, 40)) * 0.30103 - 2.0 * n);
    // all signed cycle types, as (length, negative) for each cycle, in increasing order
    BigInt total;  // the sum of 2^cycles over the group
    const BigInt group = big_mul(product_range(1, n, limits), big_pow(2, n, limits), limits);
    map<pair<int, bool>, CycleCounts> cycle_of;
    auto visit = [&](auto &&self, int left, pair<int, bool> smallest, CycleCounts counts, BigInt centralizer,
                     map<pair<int, bool>, int> used) -> void {
        if (left == 0) {
            BigInt cycles;
            for (auto &[length, many] : counts) cycles += many;
            total += big_mul(group / centralizer, big_pow(2, cycles.to_ll(), limits), limits);
            return;
        }
        for (int length = smallest.first; length <= left; length++)
            for (bool negative : {false, true}) {
                if (pair(length, negative) < smallest) continue;
                auto &cycle = cycle_of[{length, negative}];
                if (cycle.empty()) cycle = corner_cycles(length, negative);
                const int count = ++used[{length, negative}];
                self(self, left - length, pair(length, negative), combine(counts, cycle, limits),
                     centralizer * (2 * length) * count, used);
                used[{length, negative}]--;
            }
    };
    visit(visit, n, {1, false}, CycleCounts{{1, 1}}, 1, {});
    return total / group;
}

// ---- other sequences ----

// A000790, the least composite c with n^c = n (mod c): https://oeis.org/A000790
// 561, a Carmichael number, always works.
static Num primary_pretender(const Num &n, Limits &limits) {
    for (ll c = 4;; c++) {
        if (is_prime(c)) continue;
        limits.tick();
        ll base = (n % Num(c)).small(), power = 1;
        if (base < 0) base += c;
        for (ll e = c, b = base; e > 0; e /= 2, b = b * b % c)
            if (e % 2) power = power * b % c;
        if (power == base) return c;
    }
}

// A000800, the sums of the upward diagonals of the Eulerian triangle A173018: https://oeis.org/A000800
// "Formula": a(n) = the sum of A173018(n - k, k). The rows of the triangle come from E(m, k) = (k + 1) E(m - 1, k) +
// (m - k) E(m - 1, k - 1), and each entry is added to the term of its diagonal.
static vector<Num> eulerian_diagonals(ll n, Limits &limits) {
    vector<BigInt> sums(n + 1), row{1};
    for (ll m = 0; m <= n; m++) {
        if (m > 0) {
            vector<BigInt> next(m + 1);
            for (ll k = 0; k <= m; k++) {
                if (k < m) next[k] = row[k] * (k + 1);
                if (k > 0) next[k] += row[k - 1] * (m - k);
                limits.tick(1 + (ll)next[k].a.size());
            }
            row = std::move(next);
        }
        for (ll k = 0; k <= m && m + k <= n; k++) sums[m + k] += row[k];
    }
    return {sums.begin(), sums.end()};
}

// A000955 and A000956, where (a(2n+1) + 1)^3 is the sum of a(1)^3, ..., a(2n+1)^3: https://oeis.org/A000955
// "Formula", Sean A. Irvine: a(2n+2) = 3 x^2 + 8 x + 6 and a(2n+3) = 3 x^3 + 12 x^2 + 17 x + 8, for x = a(2n+1).
static vector<Num> cube_sums(const vector<ll> &start, ll n, Limits &limits) {
    vector<Num> terms(start.begin(), start.end());
    while ((ll)terms.size() < n) {
        const BigInt x = terms.back().to_big(), x_squared = big_mul(x, x, limits);
        terms.push_back(x_squared * 3 + x * 8 + BigInt(6));
        terms.push_back(big_mul(x_squared, x, limits) * 3 + x_squared * 12 + x * 17 + BigInt(8));
    }
    terms.resize(n);
    return terms;
}

// A001031, the ways to write 2n as p + q with p <= q, where both are prime or 1: https://oeis.org/A001031
static ll goldbach(ll n, const vector<char> &noncomposite) {
    ll count = 0;
    for (ll p = 1; p <= n; p++) count += noncomposite[p] && noncomposite[2 * n - p];
    return count;
}

static vector<char> noncomposite_up_to(ll top, Limits &limits) {
    vector<char> table(top + 1);
    table[1] = 1;
    for (ll p : primes_up_to(top, limits)) table[p] = 1;
    return table;
}

static Num goldbach_term(const Num &n, Limits &limits) {
    return goldbach(n.small(), noncomposite_up_to(2 * n.small(), limits));
}

static vector<Num> goldbach_list(ll n, Limits &limits) {
    const vector<char> table = noncomposite_up_to(2 * n, limits);
    vector<Num> terms;
    for (ll m = 1; m <= n; m++) {
        terms.push_back(goldbach(m, table));
        limits.tick(m);
    }
    return terms;
}

// A000099, the n where |A(n) - pi n| sets a record, with A(n) the points (i, j) with i^2 + j^2 <= n:
// https://oeis.org/A000099
//
// A(n) is 1 plus the sum of r(m) for m <= n, and r(m) = 4 (the divisors 1 mod 4 of m - those 3 mod 4), by Jacobi. These are
// counted in blocks. pi n is exact to 10^-20 here, and that is enough to compare: two numbers |A - pi n| for n up to 10^8
// differ by |p - pi q| for some whole p and 0 < q <= 2 10^8, and that is more than 10^-9. The best fractions p / q for pi
// are its convergents, and the one with the next denominator, 340262731, is still that far off.
static vector<Num> lattice_records(ll count, Limits &limits) {
    const i128 PI = (i128)314159265358979323LL * 100000000000LL + 84626433833LL;  // pi 10^28, rounded down
    const i128 SCALE = (i128)10000000000000LL * 1000000000000000LL;              // 10^28
    const ll BLOCK = 1 << 22;
    vector<Num> records;
    i128 best = -1;
    ll points = 1;  // A(m)
    vector<int> r(BLOCK);
    for (ll low = 1; (ll)records.size() < count; low += BLOCK) {
        if (low > 100000000) throw EvalError(Failure::TooLarge, "the search went too far");
        const ll high = low + BLOCK;  // the block is [low, high)
        fill(r.begin(), r.end(), 0);
        for (ll d = 1; d < high; d += 2) {
            const ll sign = d % 4 == 1 ? 4 : -4;
            for (ll m = (low + d - 1) / d * d; m < high; m += d) r[m - low] += sign;
            limits.tick(1 + BLOCK / d);
        }
        for (ll m = low; m < high && (ll)records.size() < count; m++) {
            points += r[m - low];
            i128 difference = (i128)points * SCALE - (i128)m * PI;
            if (difference < 0) difference = -difference;
            if (difference > best) {
                best = difference;
                records.push_back(m);
            }
        }
    }
    return records;
}

// ---- recurrences from the entry ----

// A000805, the permanent of the n X n circulant with 6 ones in each row: https://oeis.org/A000805
// "Formula", Sean A. Irvine: a(n) = 96 + 2 a(n-1) + 2 a(n-2) + a(n-3) - 4 a(n-5) - 18 a(n-6) - 16 a(n-7) - 12 a(n-8)
// - 10 a(n-9) - 4 a(n-10) + 4 a(n-11) + 3 a(n-12) + 2 a(n-13) + 2 a(n-14) + a(n-15) for n >= 21. Subtracting the same
// for n - 1 removes the 96, which gives a linear recurrence of order 16 from n = 22 on.
static NativeSequence circulant_permanents() {
    TableRow row{0, "proven", "3 0 -1 -1 -4 -14 2 4 2 6 8 -1 -1 0 -1 -1",
                 "1 1 2 6 24 120 720 1854 4738 12072 30818 79118 204448 528950 1370674 3557408 9244418 24043990 "
                 "62573616 162925614 424377730 1105703640",
                 ""};
    NativeSequence sequence = read_linear_recurrence(row);
    sequence.id = 805;
    sequence.offset = 0;
    sequence.from_oeis = true;
    return sequence;
}

vector<NativeSequence> formula_functions() {
    NativeSequence goldbach_pairs{1031, 1, 10000000, goldbach_term, "Sieves the primes up to 2n, and counts the pairs."};
    goldbach_pairs.list = goldbach_list;
    return {
        bessel_k(155, 1, 5000),
        bessel_k(167, 2, 5000),
        bessel_k(249, 5, 3500),
        {616, -1, 17, cube_colorings,
         "Burnside's lemma over the classes of signed permutations of the coordinates, with the cycles they make on the "
         "corners."},
        {790, 0, nullopt, primary_pretender, "Tries the composite numbers c from 4 on, with n^c mod c by repeated squaring."},
        from_list(800, 0, 2000, eulerian_diagonals,
                  "Builds the Eulerian triangle row by row, and adds each entry to the term of its diagonal."),
        from_list(955, 1, 18, [](ll n, Limits &limits) { return cube_sums({1, 6, 8}, n, limits); },
                  "From each odd term, the next two by Irvine's formulas."),
        from_list(956, 1, 18, [](ll n, Limits &limits) { return cube_sums({2, 17, 40}, n, limits); },
                  "From each odd term, the next two by Irvine's formulas."),
        goldbach_pairs,
        from_list(99, 1, 250, lattice_records,
                  "Adds up the points on each circle with Jacobi's formula, in blocks, and compares with pi n exactly to "
                  "10^-20."),
        circulant_permanents(),
    };
}
