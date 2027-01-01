// Primes, adapted from sieve, segmented_sieve and count_primes in the developer's cpp_templates/math.
// The changes to the algorithms are that they stop at the time limit, and that the primes stay in a table.

#include <atomic>
#include <cmath>
#include <mutex>

#include "native/native.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

ll isqrt(ll n) {
    ll r = (ll)sqrt((double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static vector<ll> sieve(ll n, Limits &limits) {  // Sieve of Eratosthenes
    vector<char> composite(n + 1);
    vector<ll> primes;
    for (ll i = 2; i <= n; i++) {
        if (composite[i]) continue;
        primes.push_back(i);
        if (i * i > n) continue;
        limits.tick(n / i);
        for (ll j = i * i; j <= n; j += i) composite[j] = 1;
    }
    return primes;
}

namespace {

// The primes that were needed so far, for all calculations and threads. New ones are only added at the end, and the array
// never moves. So nobody has to wait to read those that are there.
class PrimeTable {
public:
    static constexpr ll LARGEST = 1 << 24;  // enough for the first million. The array has 8.6 MB then

    PrimeTable() {
        Limits no_limits;
        for (ll p : sieve(ROOT, no_limits)) primes[count++] = p;
        known = ROOT;
    }

    // n <= LARGEST. The cost is that of a new sieve, because it must not depend on what ran before. It is counted before
    // the table grows, which takes much less than a tenth of a second.
    Primes up_to(ll n, Limits &limits) {
        for (size_t i = 0; primes[i] * primes[i] <= n; i++) limits.tick(n / primes[i]);
        if (n > known.load(memory_order_acquire)) grow(n);
        const ll *first = primes.get();
        return {first, (size_t)(upper_bound(first, first + count.load(memory_order_acquire), n) - first)};
    }

private:
    static constexpr ll ROOT = 5000;               // above the square root of LARGEST, so that the loops over p^2 end
    static constexpr size_t CAPACITY = 1077871;  // how many primes there are up to LARGEST
    static constexpr ll BLOCK = 1 << 17;         // numbers that are sieved at once, so that they fit in the cache

    void grow(ll n) {
        const lock_guard<mutex> guard(lock);
        ll done = known;
        if (n <= done) return;  // another thread did it
        const ll last = min(max(n, 2 * done), LARGEST);  // at least twice as many, so that this is rare
        size_t size = count;
        vector<char> composite;
        while (done < last) {
            const ll low = done + 1, high = min(done + BLOCK, last);
            composite.assign(high - low + 1, 0);
            for (size_t i = 0; primes[i] * primes[i] <= high; i++) {
                const ll p = primes[i];
                for (ll j = max(p * p, (low + p - 1) / p * p); j <= high; j += p) composite[j - low] = 1;
            }
            for (ll j = low; j <= high; j++)
                if (!composite[j - low]) primes[size++] = j;
            done = high;
        }
        count.store(size, memory_order_release);  // before "known", so that a thread that sees that one has the primes
        known.store(last, memory_order_release);
    }

    unique_ptr<ll[]> primes = make_unique_for_overwrite<ll[]>(CAPACITY);
    atomic<size_t> count = 0;
    atomic<ll> known = 0;  // the table has all primes up to here
    mutex lock;
};

}  // namespace

Primes primes_up_to(ll n, Limits &limits) {
    if (n > PrimeTable::LARGEST) return sieve(n, limits);
    static PrimeTable table;
    return table.up_to(n, limits);
}

// O((high - low) log log high + sqrt(high))
vector<ll> primes_between(ll low, ll high, Limits &limits) {
    low = max(low, 2LL);
    vector<ll> found;
    if (low > high) return found;
    vector<char> composite(high - low + 1);
    for (ll p : primes_up_to(isqrt(high), limits)) {
        limits.tick(1 + (high - low) / p);
        for (ll j = max(p * p, (low + p - 1) / p * p); j <= high; j += p) composite[j - low] = 1;
    }
    for (ll i = low; i <= high; i++)
        if (!composite[i - low]) found.push_back(i);
    return found;
}

// Lucy_Hedgehog's method, O(n^(3/4)) time and O(sqrt(n)) memory. low[i] and high[i] count the numbers in [2, i] and
// [2, n / i] that are left after sieving with the primes so far.
PrimeCounts::PrimeCounts(ll n, Limits &limits): n(n), r(isqrt(n)), low(r + 1), high(r + 1) {
    for (ll i = 1; i <= r; i++) {
        low[i] = i - 1;
        high[i] = n / i - 1;
    }
    for (ll p = 2; p <= r; p++) {
        if (low[p] == low[p - 1]) continue;  // p is not prime
        ll before = low[p - 1], square = p * p, top = min(r, n / square);
        limits.tick(top + max(r - square, 0LL));
        for (ll i = 1; i <= top; i++) high[i] -= (i * p <= r ? high[i * p] : low[n / (i * p)]) - before;
        for (ll i = r; i >= square; i--) low[i] -= low[i / p] - before;
    }
}

i128 prime_sum(ll n, i128 (*f)(ll p), i128 (*total)(ll v), Limits &limits) {  // the same method
    if (n < 2) return 0;
    const ll r = isqrt(n);
    vector<i128> low(r + 1), high(r + 1);
    for (ll i = 1; i <= r; i++) {
        low[i] = total(i);
        high[i] = total(n / i);
    }
    for (ll p : primes_up_to(r, limits)) {
        const i128 before = low[p - 1], factor = f(p);
        const ll square = p * p, top = min(r, n / square);
        limits.tick(2 * (top + max(r - square, 0LL)));
        for (ll i = 1; i <= top; i++) high[i] -= factor * ((i * p <= r ? high[i * p] : low[n / (i * p)]) - before);
        for (ll i = r; i >= square; i--) low[i] -= factor * (low[i / p] - before);
    }
    return high[1];
}

ll count_primes(ll n, Limits &limits) { return n < 2 ? 0 : PrimeCounts(n, limits)(n); }

static ll bound_for_primes(ll count) {  // at least the count-th prime (Rosser)
    double k = max((double)count, 6.0);
    return (ll)(k * (log(k) + log(log(k)))) + 1;
}

Primes first_primes(ll count, Limits &limits) {
    Primes primes = primes_up_to(bound_for_primes(count), limits);
    primes.keep_first(count);
    return primes;
}

// Riemann's R(x), an excellent approximation of the number of primes up to x, by the Gram series
static double riemann_r(double x) {
    double log_x = log(x), term = 1, sum = 1;
    for (int k = 1; k < 200; k++) {
        term *= log_x / k;
        double zeta = 1;  // zeta(k + 1); the tail after 20 terms is replaced by its integral
        for (int i = 2; i <= 20; i++) zeta += pow(i, -(k + 1));
        zeta += pow(20.5, -k) / k;
        sum += term / (k * zeta);
    }
    return sum;
}

// A000040: https://oeis.org/A000040
Num nth_prime(const Num &n, Limits &limits) {
    ll index = n.small();
    if (index <= 100000) return first_primes(index, limits).back();
    // solve R(x) = n; R grows by about 1 / log(x)
    double x = (double)index * log((double)index);
    for (int i = 0; i < 30; i++) x += ((double)index - riemann_r(x)) * log(x);
    ll guess = (ll)x, count = count_primes(guess, limits);
    // The guess is off by far less than sqrt(x), so only a short stretch is left to sieve.
    const ll STEP = 1 << 20;
    if (count < index) {
        for (ll low = guess + 1;; low += STEP) {
            vector<ll> primes = primes_between(low, low + STEP - 1, limits);
            if (count + (ll)primes.size() >= index) return primes[index - count - 1];
            count += (ll)primes.size();
        }
    }
    for (ll high = guess;; high -= STEP) {
        vector<ll> primes = primes_between(high - STEP + 1, high, limits);
        ll before = count - (ll)primes.size();  // primes below this stretch
        if (before < index) return primes[index - before - 1];
        count = before;
    }
}

// A000720: https://oeis.org/A000720
Num prime_count(const Num &n, Limits &limits) { return count_primes(n.small(), limits); }

// A002110, product of the first n primes: https://oeis.org/A002110
Num primorial(const Num &n, Limits &limits) {
    ll count = n.small();
    if (count == 0) return 1;
    // it is larger than n!, which is larger than (n/e)^n
    limits.check_digits((double)count * log10(max((double)count, 6.0) / exp(1.0)));
    return product_of(vector<ll>(first_primes(count, limits)), limits);
}

// ---- functions of the n-th prime ----

static constexpr ll LISTED_PRIMES = 1000000;  // a list of more takes longer than counting the primes for a few terms

// a(n) = f(prime(n)), and the list of the first n
static NativeSequence of_nth_prime(int id, Num (*f)(ll p), const string &method) {
    auto compute = [f](const Num &n, Limits &limits) { return f(nth_prime(n, limits).small()); };
    auto list = [f](ll n, Limits &limits) {
        vector<Num> terms;
        for (ll p : first_primes(n, limits)) terms.push_back(f(p));
        return terms;
    };
    return {.id = id, .offset = 1, .largest = 100000000000, .compute = compute,
            .method = "Finds the n-th prime p by counting primes" + method, .list = list, .list_up_to = LISTED_PRIMES};
}

static vector<Num> list_of_primes(ll n, Limits &limits) {
    const Primes primes = first_primes(n, limits);
    return {primes.begin(), primes.end()};
}

// A008578, 1 and the primes: https://oeis.org/A008578
static Num one_or_prime(const Num &n, Limits &limits) { return n == Num(1) ? 1 : nth_prime(n - 1, limits); }

static vector<Num> ones_and_primes(ll n, Limits &limits) {
    vector<Num> terms{1};
    for (ll p : first_primes(n - 1, limits)) terms.push_back(p);
    return terms;
}

// A007504, sum of the first n primes: https://oeis.org/A007504
static Num sum_of_primes(const Num &n, Limits &limits) {
    if (n.is_zero()) return 0;
    auto total = [](ll v) { return (i128)v * (v + 1) / 2 - 1; };
    return to_num(prime_sum(nth_prime(n, limits).small(), [](ll p) { return (i128)p; }, total, limits));
}

static vector<Num> sums_of_primes(ll n, Limits &limits) {
    vector<Num> sums{0};
    for (ll p : first_primes(n, limits)) sums.push_back(sums.back() + p);
    sums.resize(n + 1);
    return sums;
}

// A151800, the least prime above n: https://oeis.org/A151800
static Num prime_after(const Num &n, Limits &limits) {
    const ll p = next_prime(n.small());
    limits.tick(500 * max(1LL, p - n.small()));
    return p;
}

// A010051, 1 for a prime and 0 for other numbers: https://oeis.org/A010051
static Num is_it_prime(const Num &n, Limits &limits) {
    limits.tick(500);
    return is_prime(n.small());
}

// A049084, k for the k-th prime and 0 for other numbers: https://oeis.org/A049084
static Num index_if_prime(const Num &n, Limits &limits) {
    limits.tick(500);
    return is_prime(n.small()) ? count_primes(n.small(), limits) : 0;
}

// A034386, product of the primes up to n: https://oeis.org/A034386
static Num primorial_up_to(const Num &n, Limits &limits) {
    limits.check_digits(0.3 * (double)n.small() - 10);  // far below its length
    return product_of(vector<ll>(primes_up_to(n.small(), limits)), limits);
}

vector<NativeSequence> prime_functions() {
    return {
        {.id = 40, .offset = 1, .largest = 100000000000, .compute = nth_prime,
         .method = "Estimates the prime with Riemann's R function, counts the primes up to there exactly, and sieves the "
                   "rest of the way.",
         .list = list_of_primes, .list_up_to = LISTED_PRIMES},
        // A001223, prime gaps: https://oeis.org/A001223
        of_nth_prime(1223, [](ll p) -> Num { return next_prime(p) - p; }, ", and the next one, with the Miller-Rabin test."),
        // A001248: https://oeis.org/A001248
        of_nth_prime(1248, [](ll p) { return Num(p) * p; }, ", and squares it."),
        // A006093: https://oeis.org/A006093
        of_nth_prime(6093, [](ll p) -> Num { return p - 1; }, ", and subtracts 1."),
        {.id = 8578, .offset = 1, .largest = 100000000001, .compute = one_or_prime,
         .method = "1, and then the prime number n - 1, found by counting primes.", .list = ones_and_primes,
         .list_up_to = LISTED_PRIMES},
        {.id = 7504, .offset = 0, .largest = 10000000000, .compute = sum_of_primes,
         .method = "Finds the n-th prime, then adds up the primes to there without listing them, with the Lucy_Hedgehog "
                   "sieve.",
         .list = sums_of_primes, .list_up_to = LISTED_PRIMES},
        {151800, 0, 1000000000000000000, prime_after, "Tests the numbers after n with the Miller-Rabin test."},
        {10051, 1, ANY_64_BIT, is_it_prime, "The Miller-Rabin test, with bases that make it certain for 64 bits."},
        {49084, 1, 10000000000000, index_if_prime,
         "Tests n with the Miller-Rabin test. If it is prime, counts the primes up to n without listing them."},
        {34386, 0, 20000000, primorial_up_to, "Sieves the primes up to n and multiplies them in halves of similar size."},
    };
}
