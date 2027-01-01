// The n-th number with a property. If the numbers up to x can be counted without listing them, it searches for the right
// x. Otherwise it goes through all numbers in blocks.

#include <cmath>
#include <numeric>
#include <set>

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

vector<Num> list_by_sweep(ll n, ll first, const function<vector<char>(ll, ll)> &in_block, Limits &limits) {
    vector<Num> found;
    for (ll low = first, size = 256;; low += size, size = min(size * 2, 1LL << 20)) {
        limits.tick(size);
        vector<char> marks = in_block(low, low + size);
        for (ll i = 0; i < size; i++) {
            if (!marks[i]) continue;
            found.push_back(low + i);
            if ((ll)found.size() == n) return found;
        }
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

// 1, the primes, and some of their powers: with squaring only p^2, p^4, p^8, ..., otherwise all.
// Up to x there are 1 + pi(x), and for each prime up to sqrt(x) those powers that fit.
static ll nth_prime_power(ll n, bool squaring, Limits &limits) {
    auto next = [&](ll q, ll p, ll most) {  // the power after q, or 0 if it is above "most"
        ll factor = squaring ? q : p;
        return q <= most / factor ? q * factor : 0;
    };
    auto count = [&](ll x) {
        ll sum = 1 + count_primes(x, limits);
        for (ll p : primes_up_to(isqrt(x), limits))
            for (ll q = next(p, p, x); q; q = next(q, p, x)) sum++;
        return sum;
    };
    auto between = [&](ll low, ll high) {
        vector<ll> found = primes_between(low, high, limits);
        if (low <= 1) found.push_back(1);
        for (ll p : primes_up_to(isqrt(high), limits))
            for (ll q = next(p, p, high); q; q = next(q, p, high))
                if (q >= low) found.push_back(q);
        sort(found.begin(), found.end());
        return found;
    };
    return nth_by_count(n, prime_guess(n), count, between);
}

// A000961, 1 and the prime powers: https://oeis.org/A000961
static Num one_and_prime_powers(const Num &n, Limits &limits) { return nth_prime_power(n.small(), false, limits); }

// A246655, the same without 1: https://oeis.org/A246655
static Num prime_powers(const Num &n, Limits &limits) { return nth_prime_power(n.small() + 1, false, limits); }

// A050376, p, p^2, p^4, p^8, ...: https://oeis.org/A050376
static Num fermi_dirac_primes(const Num &n, Limits &limits) { return nth_prime_power(n.small() + 1, true, limits); }

// A002144, primes 4k + 1: https://oeis.org/A002144
// With f(p) = 1 for these, -1 for primes 4k + 3 and f(2) = 0, the sum of f(p) over the primes up to x is the difference of
// the two kinds, and pi(x) - 1 is their sum. f is multiplicative, and f(2) + ... + f(v) is 0 or -1.
static Num prime_1_mod_4(const Num &n, Limits &limits) {
    auto f = [](ll p) -> i128 { return p % 2 ? 2 - p % 4 : 0; };
    auto total = [](ll v) -> i128 { return v % 4 == 1 || v % 4 == 2 ? 0 : -1; };
    auto count = [&](ll x) { return x < 2 ? 0 : (count_primes(x, limits) - 1 + (ll)prime_sum(x, f, total, limits)) / 2; };
    auto between = [&](ll low, ll high) {
        vector<ll> found = primes_between(low, high, limits);
        erase_if(found, [](ll p) { return p % 4 != 1; });
        return found;
    };
    return nth_by_count(n.small(), prime_guess(2 * n.small()), count, between);
}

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

static vector<char> moebius_up_to(ll size, Limits &limits) {
    vector<char> mu(size + 1, 1);
    for (ll p : primes_up_to(size, limits)) {
        limits.tick(size / p);
        for (ll m = p; m <= size; m += p) mu[m] = -mu[m];
        for (ll m = p * p; m <= size; m += p * p) mu[m] = 0;
    }
    return mu;
}

static ll root_of(ll x, int k) {  // floor of the k-th root, x >= 1
    auto fits = [&](ll r) {  // is r^k <= x?
        ll left = x;
        for (int i = 0; i < k; i++) left /= r;
        return left > 0;
    };
    ll r = max((ll)pow((double)x, 1.0 / k), 1LL);
    while (!fits(r)) r--;
    while (fits(r + 1)) r++;
    return r;
}

// The n-th number that no p^k divides, or the n-th of the others. Up to x, there are the sum of mu(d) floor(x / d^k)
// without such a divisor, for d up to the k-th root of x. That is about x / zeta(k).
static ll nth_power_free(ll n, int k, bool free, Limits &limits) {
    vector<char> mu;
    auto count = [&](ll x) {
        const ll root = root_of(x, k);
        ll sum = 0;
        if (root >= (ll)mu.size()) mu = moebius_up_to(root + root / 100 + 10, limits);
        limits.tick(root);
        for (ll d = 1; d <= root; d++)
            if (mu[d]) sum += mu[d] * (x / power(d, k));
        return free ? sum : x - sum;
    };
    auto between = [&](ll low, ll high) {
        vector<char> divided(high - low + 1);
        for (ll p : primes_up_to(root_of(high, k), limits)) {
            const ll q = power(p, k);
            for (ll m = (low + q - 1) / q * q; m <= high; m += q) divided[m - low] = 1;
        }
        vector<ll> found;
        for (ll m = low; m <= high; m++)
            if (divided[m - low] != free) found.push_back(m);
        return found;
    };
    double zeta = 1;
    for (int i = 2; i < 100; i++) zeta += pow(i, -k);
    return nth_by_count(n, (double)n * (free ? zeta : zeta / (zeta - 1)), count, between);
}

// A005117, squarefree numbers: https://oeis.org/A005117
static Num squarefree(const Num &n, Limits &limits) { return nth_power_free(n.small(), 2, true, limits); }

// A013929, the others: https://oeis.org/A013929
static Num not_squarefree(const Num &n, Limits &limits) { return nth_power_free(n.small(), 2, false, limits); }

// A004709, cubefree numbers: https://oeis.org/A004709
static Num cubefree(const Num &n, Limits &limits) { return nth_power_free(n.small(), 3, true, limits); }

// A001694, powerful numbers, where every prime divides n at least twice: https://oeis.org/A001694
// Each is a^2 b^3 for exactly one squarefree b. So up to x there are the sum of floor(sqrt(x / b^3)) over these b, which
// is about 2.17 sqrt(x).
static Num powerful(const Num &n, Limits &limits) {
    vector<char> mu;
    auto count = [&](ll x) {
        const ll root = root_of(x, 3);
        if (root >= (ll)mu.size()) mu = moebius_up_to(2 * root + 10, limits);
        limits.tick(8 * root);
        ll sum = 0;
        for (ll b = 1; b <= root; b++)
            if (mu[b]) sum += isqrt(x / (b * b * b));
        return sum;
    };
    auto between = [&](ll low, ll high) {
        const ll root = root_of(high, 3);
        if (root >= (ll)mu.size()) mu = moebius_up_to(2 * root + 10, limits);
        limits.tick(8 * root);
        vector<ll> found;
        for (ll b = 1; b <= root; b++) {
            if (!mu[b]) continue;
            const ll cube = b * b * b;
            for (ll a = isqrt((low - 1) / cube) + 1; a * a <= high / cube; a++) found.push_back(a * a * cube);
        }
        sort(found.begin(), found.end());
        return found;
    };
    return nth_by_count(n.small(), pow((double)n.small() / 2.17, 2), count, between);
}

// A001597, perfect powers, with 1: https://oeis.org/A001597
// Up to x there are floor(x^(1/k)) - 1 numbers m^k with m > 1. A number that is a 6th power is also a square and a cube, so
// the Moebius function of k takes care of those that are counted more than once.
static Num perfect_power(const Num &n, Limits &limits) {
    static constexpr ll ROOTS = 2000, PER_POWER = 20;  // the work for all roots of a number, and to list one power
    const vector<char> mu = moebius_up_to(63, limits);
    auto count = [&](ll x) {
        limits.tick(ROOTS);
        ll sum = 1;
        for (int k = 2; k <= 62; k++)
            if (mu[k]) sum -= mu[k] * (root_of(x, k) - 1);
        return sum;
    };
    auto between = [&](ll low, ll high) {
        set<ll> found;
        if (low <= 1) found.insert(1);
        for (int k = 2; k <= 62; k++) {
            const ll last = root_of(high, k), first = max(low > 1 ? root_of(low - 1, k) + 1 : 1, 2LL);
            limits.tick(PER_POWER * max(last - first + 1, 0LL));
            for (ll m = first; m <= last; m++) found.insert(power(m, k));
        }
        return vector<ll>(found.begin(), found.end());
    };
    return nth_by_count(n.small(), pow((double)n.small(), 2), count, between);
}

// A003586, 2^i 3^j: https://oeis.org/A003586
// The logarithm of 2^i 3^j to base 2 is i + 1.58... j. It counts those up to some t, and halves the stretch with the right t
// until few are left there. For the largest n here, i and j are below 600,000. Two of these logarithms are then at least 9 *
// 10^-8 apart (the continued fraction of log2(3) shows that), and the doubles are off by about 10^-10.
static Num smooth_3(const Num &n, Limits &limits) {
    const double LOG_3 = log2(3.0);
    auto up_to = [&](double t, ll j) { return (ll)floor(t - (double)j * LOG_3) + 1; };  // how many i, for t >= j log2(3)
    auto count = [&](double t) {
        const ll last = (ll)(t / LOG_3);
        limits.tick(last + 1);
        ll sum = 0;
        for (ll j = 0; j <= last; j++) sum += max(up_to(t, j), 0LL);
        return sum;
    };
    double low = -0.5, high = sqrt(2 * LOG_3 * (double)n.small()) + 1;  // there are more than t^2 / (2 log2(3))
    ll below = 0, above = count(high);
    while (above - below > 100 && high - low > 1e-6) {
        const double middle = (low + high) / 2;
        const ll counted = count(middle);
        if (counted < n.small()) low = middle, below = counted;
        else high = middle, above = counted;
    }
    vector<tuple<double, ll, ll>> found;  // the logarithm, i and j
    for (ll j = 0; j <= (ll)(high / LOG_3); j++)
        for (ll i = max(low < (double)j * LOG_3 ? 0 : up_to(low, j), 0LL); i < up_to(high, j); i++)
            found.push_back({(double)i + (double)j * LOG_3, i, j});
    sort(found.begin(), found.end());
    auto [t, i, j] = found.at(n.small() - below - 1);
    limits.check_digits(t * log10(2.0));
    return big_mul(big_pow(2, i, limits), big_pow(3, j, limits), limits);
}

// ---- by going through all numbers ----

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

// A001359, only the smaller one of each pair: https://oeis.org/A001359
static vector<char> lesser_twins(ll low, ll high, Limits &limits) {
    vector<char> marks(high - low);
    ll before = 0;
    for (ll p : primes_between(low, high + 1, limits)) {
        if (p - before == 2) marks[before - low] = 1;
        before = p;
    }
    return marks;
}

static Num lesser_twin(const Num &n, Limits &limits) {
    return nth_by_sweep(n.small(), 3, [&](ll low, ll high) { return lesser_twins(low, high, limits); }, limits);
}

static vector<Num> lesser_twin_list(ll n, Limits &limits) {
    return list_by_sweep(n, 3, [&](ll low, ll high) { return lesser_twins(low, high, limits); }, limits);
}

// A268335, numbers with only odd exponents: https://oeis.org/A268335
static Num exponentially_odd(const Num &n, Limits &limits) {
    auto in_block = [&](ll low, ll high) {
        vector<char> marks(high - low, 1);
        for (ll p : primes_up_to(isqrt(high), limits)) {
            const ll square = p * p;
            limits.tick(1 + 3 * (high - low) / square);
            for (ll m = (low + square - 1) / square * square; m < high; m += square) {
                int e = 2;
                for (ll rest = m / square; rest % p == 0; rest /= p) e++;
                if (e % 2 == 0) marks[m - low] = 0;
            }
        }
        return marks;
    };
    return nth_by_sweep(n.small(), 1, in_block, limits);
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

// A002182, highly composite numbers, with more divisors than every smaller number: https://oeis.org/A002182
//
// Finds all of them up to a bound. If r is the smallest prime that doesn't divide such a number, then all primes in it are
// below r, because a larger one could be replaced by r. So the product of the primes below r is at most the bound, which
// gives the largest possible r. For p^m > r, the exponent e of p is at most 2m - 2: with 2m - 1 or more, r in place of p^m
// would make the number smaller, and the number of divisors at least as large, 2 (e - m + 1) >= e + 1 times what p gave.
//
// It takes one prime after the other. If one product of powers of the primes so far is smaller than another and has as many
// divisors or more, then the other one is out, whatever comes after it. In the end, only the right ones are left.
struct Composite {
    BigInt number;
    Num divisors;
};

static vector<Composite> highly_composite_up_to(const BigInt &bound, Limits &limits) {
    ll r = 2;
    for (BigInt product = 2; product <= bound; product *= r) r = next_prime(r);
    vector<Composite> best{{1, 1}};
    for (ll p : primes_up_to(r - 1, limits)) {
        int m = 1;
        for (ll q = p; q <= r; q *= p) m++;
        vector<Composite> all = best;
        BigInt factor = 1;
        for (int e = 1; e <= 2 * m - 2; e++) {
            factor *= p;
            const size_t before = all.size();
            for (const Composite &c : best) {
                BigInt number = c.number * factor;
                if (number > bound) break;
                limits.tick(10 + 4 * (ll)number.a.size());
                all.push_back({std::move(number), c.divisors * (e + 1)});
            }
            inplace_merge(all.begin(), all.begin() + (ll)before, all.end(),
                          [](const Composite &x, const Composite &y) { return x.number < y.number; });
        }
        best.clear();
        for (Composite &c : all)
            if (best.empty() || c.divisors > best.back().divisors) best.push_back(std::move(c));
    }
    return best;
}

static vector<Num> highly_composite(ll n, Limits &limits) {
    for (ll digits = 20;; digits += digits / 2) {
        vector<Composite> found = highly_composite_up_to(big_pow(10, digits, limits), limits);
        if ((ll)found.size() < n) continue;
        vector<Num> numbers;
        for (ll i = 0; i < n; i++) numbers.push_back(found[i].number);
        return numbers;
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
        {50376, 1, 10000000000, fermi_dirac_primes,
         "Counts the primes up to x, x^(1/2), x^(1/4), x^(1/8), ..., and moves x to the right place."},
        {2144, 1, 1000000000, prime_1_mod_4,
         "Counts the primes 4k + 1 up to x without listing them, and moves x to the right place."},
        {13929, 1, 1000000000000000, not_squarefree,
         "Counts the squarefree numbers up to x with the Moebius function, and moves x to the right place."},
        {4709, 1, 1000000000000000000, cubefree,
         "Counts the cubefree numbers up to x with the Moebius function, and moves x to the right place."},
        {1694, 1, 1000000000, powerful,
         "Counts the products a^2 b^3 up to x, with b squarefree, and moves x to the right place."},
        {1597, 1, 1000000000, perfect_power,
         "Counts the squares, cubes, ... up to x with the Moebius function, and moves x to the right place."},
        {3586, 1, 100000000000, smooth_3,
         "Counts the products 2^i 3^j up to x with logarithms, and moves x to the right place."},
        {.id = 1359, .offset = 1, .largest = 6000000, .compute = lesser_twin,
         .method = "Sieves the primes in blocks, and counts those where p + 2 is prime too.", .list = lesser_twin_list},
        {268335, 1, 100000000, exponentially_odd,
         "Finds the exponents in blocks of numbers with a sieve, and counts the numbers where all are odd."},
        from_list(2182, 1, 16000, highly_composite,
                  "Takes one prime after the other, and keeps the products where no smaller one has as many divisors."),
    };
}
