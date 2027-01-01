// Counting sequences, all exact.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// A000984, binomial(2n, n): https://oeis.org/A000984
Num central_binomial(const Num &n, Limits &limits) { return binomial((n * 2).to_big(), n.small(), limits); }

// A000108, binomial(2n, n) / (n + 1): https://oeis.org/A000108
Num catalan(const Num &n, Limits &limits) { return central_binomial(n, limits) / (n + 1); }

// A000110: https://oeis.org/A000110
// The Bell triangle: a row starts with the last number of the row before, and each next number is the one to its left
// plus the one above that. Row n starts with Bell(n).
Num bell(const Num &n, Limits &limits) {
    vector<BigInt> row{1};
    for (ll i = 0; i < n.small(); i++) {
        BigInt carry = row.back();
        for (BigInt &entry : row) {
            limits.tick(1 + (ll)carry.a.size());
            swap(entry, carry);  // the new row, one place at a time
            carry += entry;
        }
        row.push_back(std::move(carry));
        limits.check_digits(row[0].size());
    }
    return row[0];
}

// A000142: https://oeis.org/A000142
Num factorial(const Num &n, Limits &limits) {
    if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    double k = (double)n.small();
    limits.check_digits(k * log10((k + 1) / exp(1.0)) - 1);  // n! is at least (n/e)^n
    return product_range(1, n.small(), limits);
}

// n^(n - below)
static Num self_power(const Num &n, ll below, Limits &limits) {
    if (n <= Num(below)) return 1;
    if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    limits.check_digits((double)(n.small() - below) * log10((double)n.small()));
    return big_pow(n.to_big(), n.small() - below, limits);
}

// A000312: https://oeis.org/A000312
static Num functions(const Num &n, Limits &limits) { return self_power(n, 0, limits); }

// A000169, labeled rooted trees: https://oeis.org/A000169
static Num labeled_rooted_trees(const Num &n, Limits &limits) { return self_power(n, 1, limits); }

// A000272, labeled trees, by Cayley's formula: https://oeis.org/A000272
static Num labeled_trees(const Num &n, Limits &limits) { return self_power(n, 2, limits); }

// n (n - 2) (n - 4) ... down to 1 or 2
static BigInt every_second(ll n, Limits &limits) {
    if (n < 1) return 1;
    if (n % 2 == 0) {
        limits.check_digits((double)(n / 2) * log10(((double)n / 2 + 1) / exp(1.0) * 2) - 1);
        return big_mul(product_range(1, n / 2, limits), big_pow(2, n / 2, limits), limits);
    }
    limits.check_digits((double)(n / 2) * log10((double)n / exp(1.0)) - 1);
    vector<ll> numbers;
    for (ll k = 1; k <= n; k += 2) numbers.push_back(k);
    return product_of(numbers, limits);
}

// A006882, double factorials: https://oeis.org/A006882
static Num double_factorial(const Num &n, Limits &limits) { return every_second(n.small(), limits); }

// A001147, 1 * 3 * 5 * ... * (2n - 1): https://oeis.org/A001147
static Num odd_double_factorial(const Num &n, Limits &limits) { return every_second(2 * n.small() - 1, limits); }

// A001405: https://oeis.org/A001405
static Num middle_binomial(const Num &n, Limits &limits) { return binomial(n.to_big(), n.small() / 2, limits); }

// A001700, binomial(2n + 1, n + 1): https://oeis.org/A001700
static Num odd_middle_binomial(const Num &n, Limits &limits) {
    return binomial((n * 2 + 1).to_big(), n.small(), limits);
}

// A001764, ternary trees: https://oeis.org/A001764
static Num ternary_trees(const Num &n, Limits &limits) {
    return Num(binomial((n * 3).to_big(), n.small(), limits)) / (n * 2 + 1);
}

// A005036, dissections of a polygon into n quadrilaterals, up to rotation and reflection: https://oeis.org/A005036
// "Formula" has the generating function (3 G(z) - G(z)^2 + 6 G(z^2) + 5z G(z^2)^2 + 2z G(z^4)) / 8, where G is that of
// the ternary trees. The coefficients of G^2 are binomial(3n + 1, n) / (n + 1).
static Num quadrilateral_dissections(const Num &n, Limits &limits) {
    auto pairs = [&](const Num &k) { return Num(binomial((k * 3 + 1).to_big(), k.small(), limits)) / (k + 1); };
    Num sum = ternary_trees(n, limits) * 3 - pairs(n);
    if (!n.is_odd()) sum = sum + ternary_trees(n / 2, limits) * 6;
    else sum = sum + pairs(n / 2) * 5;
    if (n % 4 == Num(1)) sum = sum + ternary_trees(n / 4, limits) * 2;
    return sum / 8;
}

// A003418, lcm(1, 2, ..., n): https://oeis.org/A003418
// Each prime up to n, as often as its powers fit into n.
static Num lcm_up_to(const Num &n, Limits &limits) {
    ll m = n.small();
    limits.check_digits(0.3 * (double)m - 3);  // it is at least 2^(n - 1)
    vector<ll> powers;
    for (ll p : primes_up_to(m, limits)) {
        ll q = p;
        while (q <= m / p) q *= p;
        powers.push_back(q);
    }
    return product_of(powers, limits);
}

// A005130, alternating sign matrices: https://oeis.org/A005130
// The product of (3k + 1)! / (n + k)! for k < n, by Zeilberger's proof. Legendre's formula gives the exponent of each
// prime.
static Num alternating_sign_matrices(const Num &n, Limits &limits) {
    ll m = n.small();
    limits.check_digits(0.1136 * (double)m * (double)m - 10);  // (27/16)^(n^2 / 2)
    vector<ll> powers;
    for (ll p : primes_up_to(max(3 * m, 2LL), limits)) {
        ll exponent = 0;
        for (ll q = p; q <= 3 * m; q *= p)
            for (ll k = 0; k < m; k++) exponent += (3 * k + 1) / q - (m + k) / q;
        limits.tick(m + exponent);
        for (; exponent > 0; exponent--) powers.push_back(p);
    }
    return product_of(powers, limits);
}

// The quotient of two terms that follow each other is binomial(3n - 2, n - 1) / binomial(2n - 2, n - 1).
struct Matrices {
    Num value;
};
static Matrices sign_matrices_at(ll n, Limits &limits) { return {alternating_sign_matrices(n, limits)}; }
static void next_sign_matrices(Matrices &last, ll n, Limits &limits) {
    limits.check_digits(0.1136 * (double)n * (double)n - 10);
    last.value = Num(big_mul(last.value.to_big(), binomial(3 * n - 2, n - 1, limits), limits)) /
                 binomial(2 * n - 2, n - 1, limits);
}

// A000140, Kendall-Mann numbers, the most permutations of n with the same number of inversions: https://oeis.org/A000140
// The numbers for all counts of inversions are the coefficients of (1 + x)(1 + x + x^2) ... (1 + x + ... + x^(n - 1)).
// They rise up to the middle and are symmetric, so only the first half is kept.
static vector<Num> kendall_mann(ll n, Limits &limits) {
    vector<Num> middle;
    vector<BigInt> row{1};  // row[j] permutations of m elements have j inversions, for j up to the middle
    for (ll m = 1; m <= n; m++) {
        const ll top_before = (m - 1) * (m - 2) / 2, top = m * (m - 1) / 2;
        auto before = [&](ll j) -> const BigInt & { return row[min(j, top_before - j)]; };
        vector<BigInt> next(top / 2 + 1);
        BigInt sum;
        for (ll j = 0; j <= top / 2; j++) {
            if (j <= top_before) sum += before(j);
            if (j >= m) sum -= before(j - m);
            limits.tick(4 + (ll)sum.a.size());
            next[j] = sum;
        }
        row = std::move(next);
        middle.push_back(row.back());
    }
    return middle;
}

vector<NativeSequence> products_and_permutations() {
    return {
        {312, 0, nullopt, functions, "n to the power n, by repeated squaring."},
        {169, 1, nullopt, labeled_rooted_trees, "n to the power n - 1, by repeated squaring."},
        {272, 0, nullopt, labeled_trees, "Cayley's formula: n to the power n - 2, by repeated squaring."},
        {6882, 0, 10000000, double_factorial, "Multiplies every second number up to n, in halves of similar size."},
        {1147, 0, 10000000, odd_double_factorial, "Multiplies the odd numbers below 2n, in halves of similar size."},
        {1405, 0, 20000000, middle_binomial, "binomial(n, n / 2) from its prime factors, found with Legendre's formula."},
        {1700, 0, 9999999, odd_middle_binomial,
         "binomial(2n + 1, n) from its prime factors, found with Legendre's formula."},
        {1764, 0, 6666666, ternary_trees, "binomial(3n, n) / (2n + 1), with the binomial from its prime factors."},
        {5036, 1, 6666666, quadrilateral_dissections,
         "Adds up binomials for each symmetry of the polygon, from the generating function in the OEIS."},
        {3418, 0, 20000000, lcm_up_to, "Multiplies the largest power up to n of every prime."},
        with_steps<Matrices>(
            {5130, 0, 100000, alternating_sign_matrices,
             "The product of (3k + 1)! / (n + k)!, from its prime factors, found with Legendre's formula."},
            sign_matrices_at, next_sign_matrices, 1000, 10),
        from_list(140, 1, 450, kendall_mann,
                 "Counts the permutations of 1, 2, ..., n elements by their inversions, and takes the middle one."),
    };
}
