// Counting sequences, all exact.

#include <cmath>

#include "native/native.hpp"
#include "num/big_math.hpp"

// A000041: https://oeis.org/A000041
// Euler: p(n) = p(n - 1) + p(n - 2) - p(n - 5) - p(n - 7) + ..., with the pentagonal numbers k (3k - 1) / 2 and
// k (3k + 1) / 2, and the signs in pairs. About n^1.5 additions.
Num partitions(const Num &n, Limits &limits) {
    ll size = n.small();
    // log10 p(n) is a little below pi sqrt(2n/3) / log(10), by the formula of Hardy and Ramanujan
    limits.check_digits(1.1 * sqrt((double)size) - 10 - log10((double)size + 1));
    vector<BigInt> p(size + 1);
    p[0] = 1;
    for (ll m = 1; m <= size; m++) {
        BigInt plus, minus;
        for (ll k = 1; k * (3 * k - 1) / 2 <= m; k++) {
            BigInt &sum = k % 2 ? plus : minus;
            sum += p[m - k * (3 * k - 1) / 2];
            if (k * (3 * k + 1) / 2 <= m) sum += p[m - k * (3 * k + 1) / 2];
            limits.tick(1 + (ll)sum.a.size());
        }
        p[m] = plus - minus;
    }
    return p[size];
}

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
