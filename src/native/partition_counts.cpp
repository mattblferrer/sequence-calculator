// Ways to write n as a sum.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// Multiplies sequence[m] into the product (1 - x)(1 - x^2)(1 - x^3)..., the wrong way around: Euler's pentagonal number
// theorem says that this product is the sum of (-1)^k x^(k (3k - 1) / 2) and (-1)^k x^(k (3k + 1) / 2). Returns the part
// without k = 0, so p(m) for partitions, where the whole sum has to be 0, is minus this.
static BigInt pentagonal_sum(const vector<BigInt> &sequence, ll m, Limits &limits) {
    BigInt plus, minus;
    for (ll k = 1; k * (3 * k - 1) / 2 <= m; k++) {
        BigInt &sum = k % 2 ? minus : plus;
        sum += sequence[m - k * (3 * k - 1) / 2];
        if (k * (3 * k + 1) / 2 <= m) sum += sequence[m - k * (3 * k + 1) / 2];
        limits.tick(1 + (ll)sum.a.size());
    }
    return plus - minus;
}

static vector<Num> to_nums(const vector<BigInt> &values) { return {values.begin(), values.end()}; }

// A000041: https://oeis.org/A000041
// Euler: p(n) = p(n - 1) + p(n - 2) - p(n - 5) - p(n - 7) + ... About n^1.5 additions.
static vector<Num> all_partitions(ll n, Limits &limits) {
    // log10 p(n) is a little below pi sqrt(2n/3) / log(10), by the formula of Hardy and Ramanujan
    limits.check_digits(1.1 * sqrt((double)n) - 10 - log10((double)n + 1));
    vector<BigInt> p{1};
    for (ll m = 1; m <= n; m++) p.push_back(-pentagonal_sum(p, m, limits));
    return to_nums(p);
}

Num partitions(const Num &n, Limits &limits) { return all_partitions(n.small(), limits).back(); }

// A000009, partitions into distinct parts: https://oeis.org/A000009
// The product of (1 + x^k) is that of (1 - x^(2k)) / (1 - x^k). So the same recurrence holds, but the sum is not always
// 0: it is (-1)^k at m = k (3k - 1) and k (3k + 1).
static vector<Num> distinct_partitions(ll n, Limits &limits) {
    vector<BigInt> q{1};
    for (ll m = 1; m <= n; m++) {
        q.push_back(-pentagonal_sum(q, m, limits));
        ll k = isqrt(m / 3);  // close to the k with k (3k - 1) = m or k (3k + 1) = m, if there is one
        for (ll i : {k, k + 1})
            if (i > 0 && (i * (3 * i - 1) == m || i * (3 * i + 1) == m)) q[m] += BigInt(i % 2 ? -1 : 1);
    }
    return to_nums(q);
}

// A000219, plane partitions: https://oeis.org/A000219
// From MacMahon's product of 1 / (1 - x^k)^k: n a(n) is the sum of sigma_2(k) a(n - k) for k from 1 to n.
static vector<Num> plane_partitions(ll n, Limits &limits) {
    vector<ll> sigma(n + 1);
    for (ll d = 1; d <= n; d++)
        for (ll k = d; k <= n; k += d) sigma[k] += d * d;
    vector<BigInt> a{1};
    for (ll m = 1; m <= n; m++) {
        SumOfProducts sum;
        for (ll k = 1; k <= m; k++) sum.add(a[m - k], sigma[k], limits);
        a.push_back(sum.value() / m);
        limits.check_digits(a[m].size());
    }
    return to_nums(a);
}

// 2 (a(0) + a(1) + ... + a(m)) for the binary partitions a below. The sum of P(i) a(i) for i <= m, with a polynomial P,
// can be written as such a sum for i <= m / 2, because a(i) = a(floor(0 / 2)) + ... + a(floor(i / 2)). With Q(j) = P(j) +
// ... + P(m), the new polynomial is Q(2i) + Q(2i + 1). After log2(m) steps only a(0) = 1 is left. A polynomial is kept as
// c[0] binomial(x, 0) + c[1] binomial(x, 1) + ..., which keeps everything whole and makes sums easy.
static Num twice_binary_partition_sum(ll m, Limits &limits) {
    vector<Num> c{2};
    for (; m > 0; m /= 2) {
        const int degree = (int)c.size();  // of the new polynomial
        // binomial(x, k + 1) for x from 0 to 2 * degree + 1, by Pascal's rule
        vector<vector<Num>> pascal(2 * degree + 2, vector<Num>(degree + 1));
        for (int x = 0; x <= 2 * degree + 1; x++)
            for (int k = 0; k <= degree; k++) {
                pascal[x][k] = k == 0 ? Num(1) : x == 0 ? Num(0) : pascal[x - 1][k] + pascal[x - 1][k - 1];
            }
        Num all = 0, binomial = 1;  // all: c[k] binomial(m + 1, k + 1) summed up
        for (int k = 0; k < degree; k++) {
            binomial = binomial * (Num(m) + 1 - k) / (k + 1);
            all = all + c[k] * binomial;
        }
        vector<Num> values(degree + 1);  // of the new polynomial at 0, 1, 2, ...
        for (int i = 0; i <= degree; i++) {
            values[i] = all * 2;
            for (int x : {2 * i, 2 * i + 1})
                for (int k = 0; k < degree; k++) values[i] = values[i] - c[k] * pascal[x][k + 1];
        }
        for (int round = 1; round <= degree; round++)  // Newton: the differences of the values are the new c
            for (int i = degree; i >= round; i--) values[i] = values[i] - values[i - 1];
        c = values;
        limits.tick(20 * degree * degree);
    }
    return c[0];
}

// A000123, partitions of 2n into powers of 2: https://oeis.org/A000123
// a(n) = a(n - 1) + a(floor(n / 2)), so a(n) is the sum of a(floor(i / 2)) for i from 0 to n. That has every a(j) with
// j <= n / 2 twice, except for the last one if n is even.
static Num binary_partitions(const Num &n, Limits &limits) {
    ll m = n.small();
    if (m == 0) return 1;
    Num twice = twice_binary_partition_sum(m / 2, limits);
    return m % 2 ? twice : twice - binary_partitions(m / 2, limits);
}

// A000793, Landau's function, the largest lcm of a partition of n: https://oeis.org/A000793
// It is enough to use powers of different primes as parts. best[m] is the largest product with a sum of at most m. No
// prime above 1.328 sqrt(n log n) is needed (Grantham, Math. Comp. 64, 1995, for n >= 5).
static vector<Num> landau(ll n, Limits &limits) {
    vector<Num> best(n + 1, 1);
    vector<double> logs(n + 1);  // to decide most comparisons without the exact numbers
    for (ll p : primes_up_to((ll)(1.328 * sqrt((double)n * log((double)n + 1))) + 5, limits)) {
        limits.tick(4 * n);
        for (ll m = n; m >= p; m--) {
            for (ll q = p; q <= m; q *= p) {
                double candidate = logs[m - q] + log((double)q);
                if (candidate < logs[m] - 1e-6) continue;
                Num product = best[m - q] * q;
                limits.tick(product.limbs());
                if (product <= best[m]) continue;
                best[m] = product;
                logs[m] = candidate;
            }
        }
    }
    return best;
}

// A002809, its values without repetitions: https://oeis.org/A002809
static vector<Num> values_of_landau(ll n, Limits &limits) {
    for (ll most = 4 * n;; most *= 2) {
        vector<Num> values = landau(most, limits);  // they never fall
        values.erase(unique(values.begin(), values.end()), values.end());
        if ((ll)values.size() < n) continue;
        values.resize((size_t)n);
        return values;
    }
}

// A002572, partitions of 1 into n powers of 1/2: https://oeis.org/A002572
// Elsholtz, Heuberger and Prodinger, "The number of Huffman codes, compact trees, and sums of unit fractions", IEEE
// Trans. Inform. Theory 59 (2013), theorem 1, with t = 2: the generating function is N / D, where D is the sum over j >=
// 0 of (-1)^j P_j, N that of (-1)^j x^(2^j - 1) P_j, and P_j the product of x^s / (1 - x^s) for s = 1, 3, 7, ..., 2^j -
// 1. The power of x is the number of inner nodes of the tree, n - 1.
static vector<Num> huffman_codes(ll n, Limits &limits) {
    limits.check_digits(0.25 * (double)n - 10);  // it grows like 1.794^n
    vector<Num> product(n), numerator(n), denominator(n);
    product[0] = numerator[0] = denominator[0] = 1;
    ll first = 0;  // the first power of x in the product
    int sign = -1;
    for (ll s = 1; first + s < n; s = 2 * s + 1, sign = -sign) {
        for (ll i = n - 1; i >= 0; i--) product[i] = i >= s ? product[i - s] : Num(0);
        for (ll i = s; i < n; i++) product[i] = product[i] + product[i - s];
        first += s;
        limits.tick(4 * n);
        for (ll i = 0; i < n; i++) {
            denominator[i] = denominator[i] + product[i] * sign;
            if (i >= s) numerator[i] = numerator[i] + product[i - s] * sign;
        }
    }
    vector<BigInt> divisor, a;
    for (const Num &d : denominator) divisor.push_back(-d.to_big());
    for (ll i = 0; i < n; i++) {
        SumOfProducts sum;
        for (ll k = 1; k <= i; k++) sum.add(divisor[k], a[i - k], limits);
        a.push_back(sum.value() + numerator[i].to_big());
    }
    return to_nums(a);
}

// A000065, p(n) - 1: https://oeis.org/A000065
static vector<Num> partitions_but_one(ll n, Limits &limits) {
    vector<Num> p = all_partitions(n, limits);
    for (Num &x : p) x = x - 1;
    return p;
}

// A000070, p(0) + p(1) + ... + p(n): https://oeis.org/A000070
static vector<Num> partition_sums(ll n, Limits &limits) {
    vector<Num> p = all_partitions(n, limits);
    for (size_t i = 1; i < p.size(); i++) p[i] = p[i] + p[i - 1];
    return p;
}

// A001255, p(n)^2: https://oeis.org/A001255
static vector<Num> partitions_squared(ll n, Limits &limits) {
    limits.check_digits(2.2 * sqrt((double)n) - 20);
    vector<Num> p = all_partitions(n, limits);
    for (Num &x : p) x = x * x;
    return p;
}

// The Boustrophedon transform of a(0), a(1), ...: row m of a triangle starts with a(m), and each next number in it adds
// the one before to the number of row m - 1 from the other end. The last number of row m is b(m). (Millar, Sloane and
// Young, "A new operation on sequences: the Boustrophedon transform", J. Combin. Theory A 76, 1996.)
static vector<Num> boustrophedon(const vector<Num> &a, Limits &limits) {
    vector<BigInt> row, result;
    for (const Num &start : a) {
        vector<BigInt> next{start.to_big()};
        for (size_t i = row.size(); i-- > 0;) next.push_back(next.back() + row[i]);
        limits.tick((ll)next.size() * (1 + (ll)next.back().a.size()));
        limits.check_digits((double)next.back().size());
        result.push_back(next.back());
        row = std::move(next);
    }
    return to_nums(result);
}

// A000751, of the partition numbers: https://oeis.org/A000751
static vector<Num> boustrophedon_of_partitions(ll n, Limits &limits) {
    return boustrophedon(all_partitions(n, limits), limits);
}

// A000733, of 1, p(0), p(1), p(2), ...: https://oeis.org/A000733
static vector<Num> boustrophedon_of_one_and_partitions(ll n, Limits &limits) {
    vector<Num> a{1};
    if (n > 0) {
        vector<Num> p = all_partitions(n - 1, limits);
        a.insert(a.end(), p.begin(), p.end());
    }
    return boustrophedon(a, limits);
}

// p(0), ..., p(n) modulo 2, by Euler's recurrence, one bit each
static vector<char> partition_parities(ll n, Limits &limits) {
    vector<char> odd{1};
    for (ll m = 1; m <= n; m++) {
        char bit = 0;
        for (ll k = 1; k * (3 * k - 1) / 2 <= m; k++) {
            bit ^= odd[m - k * (3 * k - 1) / 2];
            if (k * (3 * k + 1) / 2 <= m) bit ^= odd[m - k * (3 * k + 1) / 2];
        }
        odd.push_back(bit);
        limits.tick(1 + isqrt(m));
    }
    return odd;
}

// A001560, the numbers m with p(m) even: https://oeis.org/A001560
// About half of all numbers are such, so the n-th one is below 2.2 n + 100 (it is 1898 for n = 1000).
static vector<Num> even_partition_numbers(ll n, Limits &limits) {
    vector<Num> found;
    for (ll bound = 2 * n + 100;; bound *= 2) {
        const vector<char> odd = partition_parities(bound, limits);
        found.clear();
        for (ll m = 1; m <= bound && (ll)found.size() < n; m++)
            if (!odd[m]) found.push_back(m);
        if ((ll)found.size() == n) return found;
    }
}

vector<NativeSequence> partition_counts() {
    return {
        from_list(41, 0, 150000, all_partitions, "Euler's recurrence with pentagonal numbers."),
        from_list(9, 0, 130000, distinct_partitions,
                 "Euler's recurrence with pentagonal numbers, adapted to different parts."),
        from_list(219, 0, 10000, plane_partitions,
                 "MacMahon's product: n a(n) is the sum of sigma_2(k) a(n - k), where sigma_2(k) is the sum of the "
                 "squares of the divisors of k."),
        {123, 0, ANY_64_BIT, binary_partitions,
         "a(n) is a sum over all a(i) up to n / 2. Halves the range about log2(n) times, with polynomials as weights."},
        from_list(793, 0, 100000, landau,
                 "Finds the largest product of powers of different primes with a sum of at most n, one prime after the "
                 "other."),
        from_list(2809, 1, 20000, values_of_landau, "Lists Landau's function, A000793, and leaves out the values that come again."),
        from_list(65, 0, 150000, partitions_but_one, "Euler's recurrence with pentagonal numbers, then minus 1."),
        from_list(70, 0, 150000, partition_sums, "Euler's recurrence with pentagonal numbers, then the sums of p(0) to p(n)."),
        from_list(1255, 0, 150000, partitions_squared, "Euler's recurrence with pentagonal numbers, then the squares."),
        from_list(751, 0, 1500, boustrophedon_of_partitions,
                  "The Boustrophedon transform of the partition numbers, from Euler's recurrence: a triangle, row by row."),
        from_list(733, 0, 1500, boustrophedon_of_one_and_partitions,
                  "The Boustrophedon transform of 1, p(0), p(1), ..., from Euler's recurrence: a triangle, row by row."),
        from_list(1560, 1, 100000, even_partition_numbers,
                  "Euler's recurrence for the partition numbers modulo 2, then the numbers where the result is 0."),
        from_list(2572, 1, 8000, huffman_codes,
                 "Divides two power series, from the generating function of Elsholtz, Heuberger and Prodinger."),
    };
}
