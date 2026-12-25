// Primes, adapted from sieve, segmented_sieve and count_primes in the developer's cpp_templates/math.
// The only change to the algorithms is that they stop at the time limit.

#include <cmath>

#include "native/native.hpp"
#include "num/big_math.hpp"

static ll isqrt(ll n) {  // floor(sqrt(n)) for 0 <= n < 9e18
    ll r = (ll)sqrt((double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

static vector<ll> primes_up_to(ll n, Limits &limits) {  // Sieve of Eratosthenes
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

// primes in [low, high], in increasing order; O((high - low) log log high + sqrt(high))
static vector<ll> primes_between(ll low, ll high, Limits &limits) {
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
static ll count_primes(ll n, Limits &limits) {
    if (n < 2) return 0;
    ll r = isqrt(n);
    vector<ll> low(r + 1), high(r + 1);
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
    return high[1];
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
    if (index <= 100000) {
        double k = max((double)index, 6.0);
        return primes_up_to((ll)(k * (log(k) + log(log(k)))) + 1, limits)[index - 1];  // Rosser's upper bound
    }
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

static BigInt product(const vector<ll> &numbers, size_t first, size_t end, Limits &limits) {
    if (first == end) return 1;
    if (end - first == 1) return BigInt(numbers[first]);
    size_t middle = (first + end) / 2;
    return big_mul(product(numbers, first, middle, limits), product(numbers, middle, end, limits), limits);
}

// A002110, product of the first n primes: https://oeis.org/A002110
Num primorial(const Num &n, Limits &limits) {
    ll count = n.small();
    if (count == 0) return 1;
    double k = max((double)count, 6.0);
    limits.check_digits((double)count * log10(k / exp(1.0)));  // it is larger than n!, which is larger than (n/e)^n
    vector<ll> primes = primes_up_to((ll)(k * (log(k) + log(log(k)))) + 1, limits);
    return product(primes, 0, count, limits);
}
