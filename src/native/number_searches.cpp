// The n-th number with a property. If the numbers up to x can be counted without listing them, it searches for the right
// x. Otherwise it goes through all numbers in blocks.

#include <cmath>
#include <numeric>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// ---- the two ways to search ----

ll nth_by_count(ll n, double guess, const function<ll(ll)> &count, const function<vector<ll>(ll, ll)> &between) {
    static constexpr ll CLOSE = 2000;  // from here on, listing the rest is faster than counting again
    ll x = max((ll)guess, 1LL), counted = count(x);
    double gap = 1;  // the average distance between two of them, so each step gets much closer
    for (int i = 0; i < 100; i++) {
        gap = (double)x / (double)max(counted, 1LL);
        if (llabs(n - counted) <= CLOSE) break;
        x = max(x + (ll)((double)(n - counted) * gap), 1LL);
        counted = count(x);
    }
    const ll step = (ll)(1.5 * gap * (double)llabs(n - counted)) + 100;
    while (counted < n) {
        vector<ll> found = between(x + 1, x + step);
        if (counted + (ll)found.size() >= n) return found[n - counted - 1];
        counted += (ll)found.size();
        x += step;
    }
    while (true) {
        vector<ll> found = between(max(x - step, 0LL) + 1, x);
        counted -= (ll)found.size();  // those below this stretch
        if (counted < n) return found[n - counted - 1];
        x -= step;
    }
}

ll nth_by_sweep(ll n, ll first, const function<vector<char>(ll, ll)> &in_block, Limits &limits) {
    for (ll low = first, size = 256;; low += size, size = min(size * 2, 1LL << 20)) {
        limits.tick(size);
        vector<char> marks = in_block(low, low + size);
        ll found = accumulate(marks.begin(), marks.end(), 0LL);
        if (found < n) {
            n -= found;
            continue;
        }
        for (ll i = 0;; i++)
            if (marks[i] && --n == 0) return low + i;
    }
}

Num to_num(i128 value) {
    constexpr ll PART = 1000000000000000000;
    if (value == (ll)value) return (ll)value;
    return to_num(value / PART) * PART + (ll)(value % PART);
}

// ---- digits ----

// A000069, odious numbers, with an odd number of ones in binary: https://oeis.org/A000069
// Of 2k and 2k + 1, exactly one is odious.
static Num odious(const Num &n, Limits &limits) {
    Num k = n - 1;
    return k * 2 + 1 - binary_ones(k, limits) % 2;
}

// A001969, evil numbers, with an even number of ones: https://oeis.org/A001969
static Num evil(const Num &n, Limits &limits) {
    Num k = n - 1;
    return k * 2 + binary_ones(k, limits) % 2;
}

// A002113, palindromes: https://oeis.org/A002113
// There are 9 * 10^h of them with 2h + 1 digits, and as many with 2h + 2. The first half counts up from 10^h.
static Num palindrome(const Num &n, Limits &limits) {
    if (n == Num(1)) return 0;
    ll h = max(n.digits() - 2, 0LL);
    BigInt power = big_pow(10, h, limits);
    BigInt rest = (n - 1).to_big() - (power - BigInt(1)) * 2;  // the rest-th with more digits
    if (rest > power * 18) {
        h++;
        rest -= power * 18;
        power = power * 10;
    }
    const bool odd = rest <= power * 9;
    if (!odd) rest -= power * 9;
    string half = (power + rest - BigInt(1)).to_string(), mirrored(half.rbegin() + odd, half.rend());
    limits.check_digits((double)(half.size() + mirrored.size()));
    return Num(half + mirrored);
}

// ---- primes and factors ----

// A018252, numbers that aren't prime: https://oeis.org/A018252
// The n-th one is the smallest x with x - pi(x) = n. Going from x to n + pi(x) never passes it.
static Num nonprime(const Num &n, Limits &limits) {
    ll x = n.small();
    while (true) {
        ll next = n.small() + count_primes(x, limits);
        if (next == x) return x;
        x = next;
    }
}

// A002808, composite numbers, the same without 1: https://oeis.org/A002808
static Num composite(const Num &n, Limits &limits) { return nonprime(n + 1, limits); }

static double prime_guess(ll n) { return (double)n * log((double)n + 2); }

// A000961, 1 and the prime powers: https://oeis.org/A000961
// Up to x there are 1 + pi(x) + pi(x^(1/2)) + pi(x^(1/3)) + ...
static ll prime_power(ll n, Limits &limits) {
    auto count = [&](ll x) {
        ll sum = 1 + count_primes(x, limits);
        for (ll p : primes_up_to(isqrt(x), limits))
            for (ll q = x / p; q >= p; q /= p) sum++;
        return sum;
    };
    auto between = [&](ll low, ll high) {
        vector<ll> found = primes_between(low, high, limits);
        if (low <= 1) found.push_back(1);
        for (ll p : primes_up_to(isqrt(high), limits)) {
            ll q = p;
            while (q <= high / p) {
                q *= p;
                if (q >= low) found.push_back(q);
            }
        }
        sort(found.begin(), found.end());
        return found;
    };
    return nth_by_count(n, prime_guess(n), count, between);
}

static Num one_and_prime_powers(const Num &n, Limits &limits) { return prime_power(n.small(), limits); }

// A246655, the same without 1: https://oeis.org/A246655
static Num prime_powers(const Num &n, Limits &limits) { return prime_power(n.small() + 1, limits); }

// A001358, semiprimes: https://oeis.org/A001358
// For the i-th prime p, count the primes q with p <= q <= x / p. One calculation gives pi(x / p) for every p.
static Num semiprime(const Num &n, Limits &limits) {
    auto count = [&](ll x) {
        PrimeCounts pi(x, limits);
        ll sum = 0, before = 0;
        for (ll p : primes_up_to(isqrt(x), limits)) sum += pi(x / p) - before++;
        return sum;
    };
    auto between = [&](ll low, ll high) {
        vector<ll> rest(high - low + 1), found;
        vector<char> factors(high - low + 1);
        iota(rest.begin(), rest.end(), low);
        for (ll p : primes_up_to(isqrt(high), limits)) {
            limits.tick(1 + 3 * (high - low) / p);
            for (ll m = (low + p - 1) / p * p; m <= high; m += p)
                for (ll &left = rest[m - low]; left % p == 0; left /= p) factors[m - low]++;
        }
        for (ll m = low; m <= high; m++)
            if (factors[m - low] + (rest[m - low] > 1) == 2) found.push_back(m);
        return found;
    };
    return nth_by_count(n.small(), prime_guess(n.small()) / 2, count, between);
}

// A005117, squarefree numbers: https://oeis.org/A005117
// Up to x there are the sum of mu(d) floor(x / d^2) for d up to sqrt(x), and that is about x / 1.645.
static Num squarefree(const Num &n, Limits &limits) {
    static constexpr double RATIO = 1.6449340668482264;  // pi^2 / 6
    vector<char> mu;                                      // Moebius function
    auto sieve_mu = [&](ll size) {
        mu.assign(size + 1, 1);
        for (ll p : primes_up_to(size, limits)) {
            limits.tick(size / p);
            for (ll m = p; m <= size; m += p) mu[m] = -mu[m];
            for (ll m = p * p; m <= size; m += p * p) mu[m] = 0;
        }
    };
    auto count = [&](ll x) {
        ll root = isqrt(x), sum = 0;
        if (root >= (ll)mu.size()) sieve_mu(root + root / 100 + 10);
        limits.tick(root);
        for (ll d = 1; d <= root; d++)
            if (mu[d]) sum += mu[d] * (x / (d * d));
        return sum;
    };
    auto between = [&](ll low, ll high) {
        vector<char> has_square(high - low + 1);
        for (ll p : primes_up_to(isqrt(high), limits))
            for (ll m = (low + p * p - 1) / (p * p) * (p * p); m <= high; m += p * p) has_square[m - low] = 1;
        vector<ll> found;
        for (ll m = low; m <= high; m++)
            if (!has_square[m - low]) found.push_back(m);
        return found;
    };
    return nth_by_count(n.small(), (double)n.small() * RATIO, count, between);
}

// A001097, primes in a pair of twins: https://oeis.org/A001097
static Num twin_prime(const Num &n, Limits &limits) {
    auto in_block = [&](ll low, ll high) {
        vector<char> marks(high - low);
        ll before = 0;
        for (ll p : primes_between(max(low - 2, 2LL), high + 1, limits)) {
            if (p - before == 2) {
                if (before >= low) marks[before - low] = 1;
                if (p >= low && p < high) marks[p - low] = 1;
            }
            before = p;
        }
        return marks;
    };
    return nth_by_sweep(n.small(), 3, in_block, limits);
}

// A025487, the smallest number of each prime signature: https://oeis.org/A025487
// These are 2^a 3^b 5^c ... with a >= b >= c >= ... Lists all of them up to a bound, and raises the bound until there are
// enough.
static void add_signatures(i128 product, int prime, int most, i128 bound, vector<i128> &found, Limits &limits) {
    static const vector<ll> PRIMES{2,  3,  5,  7,  11, 13, 17, 19, 23, 29, 31, 37,  41, 43,
                                   47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103};
    limits.tick(5);
    found.push_back(product);
    for (int e = 1; e <= most && product <= bound / PRIMES[prime]; e++) {
        product *= PRIMES[prime];
        add_signatures(product, prime + 1, e, bound, found, limits);
    }
}

static Num smallest_of_signature(const Num &n, Limits &limits) {
    const ll place = n.small() - 1;
    for (i128 bound = 1000;; bound *= 30) {
        vector<i128> found;
        add_signatures(1, 0, 200, bound, found, limits);
        if ((ll)found.size() <= place) continue;
        nth_element(found.begin(), found.begin() + place, found.end());
        return to_num(found[place]);
    }
}

// ---- sums of divisors ----

// is sigma(m) - 2m above 0 (sign = 1), or below (sign = -1)?
static ll nth_by_abundance(ll n, int sign, Limits &limits) {
    auto in_block = [&](ll low, ll high) {
        vector<ll> sum(high - low);
        for (ll d = 1; d * d < high; d++) {  // d and m / d, for d <= m / d
            limits.tick(1 + (high - low) / d);
            for (ll other = max(d, (low + d - 1) / d); d * other < high; other++)
                sum[d * other - low] += other == d ? d : d + other;
        }
        vector<char> marks(high - low);
        for (ll m = low; m < high; m++) marks[m - low] = sign * (sum[m - low] - 2 * m) > 0;
        return marks;
    };
    return nth_by_sweep(n, 1, in_block, limits);
}

// A005101: https://oeis.org/A005101
static Num abundant(const Num &n, Limits &limits) { return nth_by_abundance(n.small(), 1, limits); }

// A005100: https://oeis.org/A005100
static Num deficient(const Num &n, Limits &limits) { return nth_by_abundance(n.small(), -1, limits); }

// Is 2^p - 1 prime, for a prime p > 2? Lucas-Lehmer: start with 4 and replace s by s^2 - 2, p - 2 times. It is prime if
// that ends at 0 modulo 2^p - 1. In binary the remainder is easy: the bits from p on are added to those below.
static bool is_mersenne_prime(int p, Limits &limits) {
    const int size = p / 32 + 1;
    vector<unsigned> s(size), square(2 * size);
    const int word = p / 32, bit = p % 32;  // where bit p is; bit > 0, because p is prime
    const unsigned top_bits = (1U << bit) - 1;
    auto fold_top = [&] {  // adds the bits from p on to those below
        while (ull fold = s[word] >> bit) {
            s[word] &= top_bits;
            for (int i = 0; fold; i++) {
                fold += s[i];
                s[i] = (unsigned)fold;
                fold >>= 32;
            }
        }
    };
    s[0] = 4;
    for (int round = 0; round < p - 2; round++) {
        limits.tick(size * size);
        fill(square.begin(), square.end(), 0);
        for (int i = 0; i < size; i++) {
            ull carry = 0;
            for (int j = 0; j < size; j++) {
                carry += (ull)s[i] * s[j] + square[i + j];
                square[i + j] = (unsigned)carry;
                carry >>= 32;
            }
            square[i + size] = (unsigned)carry;
        }
        ull carry = 0;
        for (int i = 0; i < size; i++) {
            const ull next = word + i + 1 < 2 * size ? square[word + i + 1] : 0;
            const unsigned above = (unsigned)((next << 32 | square[word + i]) >> bit);  // word i of square / 2^p
            carry += (ull)(i == word ? square[i] & top_bits : square[i]) + above;
            s[i] = (unsigned)carry;
            carry >>= 32;
        }
        fold_top();
        carry = 0;
        for (int i = 0; i < size; i++) {  // subtract 2, by adding 2^p - 3
            carry += (ull)s[i] + (i == word ? top_bits : 0xFFFFFFFFU) - (i == 0 ? 2 : 0);
            s[i] = (unsigned)carry;
            carry >>= 32;
        }
        fold_top();
    }
    bool all_zero = true, all_ones = true;  // 2^p - 1 is 0 too
    for (int i = 0; i < size; i++) {
        all_zero = all_zero && s[i] == 0;
        all_ones = all_ones && s[i] == (i == word ? top_bits : 0xFFFFFFFFU);
    }
    return all_zero || all_ones;
}

// A000396, perfect numbers: https://oeis.org/A000396
// Euclid and Euler: the even ones are 2^(p - 1) (2^p - 1), where 2^p - 1 is prime. An odd one would be above 10^1500
// (Ochem and Rao, Math. Comp. 81, 2012). The 17th has 1373 digits, and the 18th 1937, so nobody knows if that is the
// 18th.
static Num perfect(const Num &n, Limits &limits) {
    ll left = n.small();
    for (ll p : primes_up_to(2281, limits)) {
        if (p > 2 && !is_mersenne_prime((int)p, limits)) continue;
        if (--left == 0) return big_mul(big_pow(2, p - 1, limits), big_pow(2, p, limits) - BigInt(1), limits);
    }
    throw EvalError(Failure::Internal, "there are too few Mersenne primes");
}

// ---- values of quadratic forms ----

// the n-th number of the form x^2 + cross * x y + y^2, for cross = 0 or 1
static ll nth_form_value(ll n, int cross, Limits &limits) {
    auto in_block = [&](ll low, ll high) {
        vector<char> marks(high - low);
        auto value = [&](ll x, ll y) { return x * x + cross * x * y + y * y; };
        ll x = isqrt(low);  // for each y <= x, the first x that reaches the block; it goes down as y goes up
        for (ll y = 0; value(y, y) < high; y++) {
            while (x > 0 && value(x - 1, y) >= low) x--;
            while (value(x, y) < low) x++;
            ll i = max(x, y);
            for (; value(i, y) < high; i++) marks[value(i, y) - low] = 1;
            limits.tick(1 + i - max(x, y));
        }
        return marks;
    };
    return nth_by_sweep(n, 0, in_block, limits);
}

// A001481, sums of two squares: https://oeis.org/A001481
static Num two_square_sum(const Num &n, Limits &limits) { return nth_form_value(n.small(), 0, limits); }

// A003136, Loeschian numbers: https://oeis.org/A003136
static Num loeschian(const Num &n, Limits &limits) { return nth_form_value(n.small(), 1, limits); }

vector<NativeSequence> number_searches() {
    return {
        {69, 1, nullopt, odious,
         "Of 2k and 2k + 1, exactly one has an odd number of ones in binary. Takes the right one for k = n - 1."},
        {1969, 1, nullopt, evil,
         "Of 2k and 2k + 1, exactly one has an even number of ones in binary. Takes the right one for k = n - 1."},
        {2113, 1, nullopt, palindrome, "Counts the palindromes of each length, then mirrors the right first half."},
        {18252, 1, 100000000000, nonprime, "Repeats x -> n + (number of primes up to x) until it stays the same."},
        {2808, 1, 100000000000, composite, "Repeats x -> n + 1 + (number of primes up to x) until it stays the same."},
        {961, 1, 10000000000, one_and_prime_powers,
         "Counts the primes up to x, x^(1/2), x^(1/3), ..., and moves x to the right place."},
        {246655, 1, 10000000000, prime_powers,
         "Counts the primes up to x, x^(1/2), x^(1/3), ..., and moves x to the right place."},
        {1358, 1, 10000000000, semiprime,
         "Counts the products of two primes up to x from the numbers of primes up to x / p, and moves x to the right "
         "place."},
        {5117, 1, 1000000000000000, squarefree,
         "Counts the squarefree numbers up to x with the Moebius function, and moves x to the right place."},
        {1097, 1, 6000000, twin_prime, "Sieves the primes in blocks, and counts those that have a twin."},
        {25487, 1, 1000000, smallest_of_signature,
         "Lists the products 2^a 3^b 5^c ... with a >= b >= c >= ... up to a bound, and takes the n-th smallest."},
        {5101, 1, 20000000, abundant, "Sieves the sums of divisors in blocks, and counts those above 2m."},
        {5100, 1, 60000000, deficient, "Sieves the sums of divisors in blocks, and counts those below 2m."},
        {396, 1, 17, perfect,
          "2^(p-1) (2^p - 1) for the n-th prime 2^p - 1, found with the Lucas-Lehmer test. It is proven that no odd "
          "number of this size is perfect."},
        {1481, 1, 100000000, two_square_sum, "Marks all x^2 + y^2 in blocks, and counts the marked numbers."},
        {3136, 1, 100000000, loeschian, "Marks all x^2 + xy + y^2 in blocks, and counts the marked numbers."},
    };
}
