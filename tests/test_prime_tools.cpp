// Tests for what several files in src/native/ use for primes: is_prime, the products without divisions, the sieve, and the
// tests for large primes.

#include <atomic>
#include <set>
#include <thread>

#include "native/prime_sieve.hpp"
#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

vector<ll> separate_sieve(ll n, Limits &limits) {  // with the cost that primes_up_to has to count
    vector<char> composite((size_t)n + 1);
    vector<ll> primes;
    for (ll i = 2; i <= n; i++) {
        if (composite[(size_t)i]) continue;
        primes.push_back(i);
        if (i * i > n) continue;
        limits.tick(n / i);
        for (ll j = i * i; j <= n; j += i) composite[(size_t)j] = 1;
    }
    return primes;
}

bool equal_primes(const Primes &found, const vector<ll> &primes) {
    return equal(found.begin(), found.end(), primes.begin(), primes.end());
}

// This has to run before the other tests, because they fill the table of primes.
void test_prime_table() {
    const ll largest = 1 << 24;  // of the table
    const vector<ll> all = separate_sieve(largest + 1000, no_limits);
    auto up_to = [&](ll n) { return vector<ll>(all.begin(), upper_bound(all.begin(), all.end(), n)); };
    const Primes early = primes_up_to(6000, no_limits);
#ifndef __EMSCRIPTEN__  // the web build has no threads
    atomic<int> wrong = 0;
    vector<thread> threads;
    for (int t = 0; t < 8; t++)
        threads.emplace_back([&, t] {
            Limits limits;
            for (ll n = 3000 + 777 * t; n < 3000000; n += n / 5 + t) wrong += !equal_primes(primes_up_to(n, limits), up_to(n));
        });
    for (thread &t : threads) t.join();
    CHECK_EQUAL(wrong.load(), 0);
#endif
    for (ll n : {0LL, 1LL, 2LL, 3LL, 4LL, 8LL, 9LL, 4096LL, 4999LL, 5000LL, 5003LL, 131072LL, 1000003LL, largest - 3, largest,
                 largest + 1, largest + 1000, 100LL}) {
        Limits expected, first, second;  // the work doesn't depend on what ran before
        const vector<ll> primes = separate_sieve(n, expected);
        CHECK(equal_primes(primes_up_to(n, first), primes) && equal_primes(primes_up_to(n, second), primes));
        CHECK_EQUAL(first.work(), expected.work());
        CHECK_EQUAL(second.work(), expected.work());
    }
    CHECK(equal_primes(early, up_to(6000)));  // what was given out before the table grew stays right
    for (ll count : {0LL, 1LL, 2LL, 6LL, 1000LL, 1000000LL})
        CHECK(equal_primes(first_primes(count, no_limits), vector<ll>(all.begin(), all.begin() + count)));
    const Primes large = primes_up_to(largest + 1, no_limits);  // not from the table, so it has to own them
    CHECK(equal_primes(Primes(large), up_to(largest + 1)));
}

void test_small_primes() {
    for (ll n = 0; n <= 200000; n++)
        if (is_prime(n) != prime(n)) CHECK_EQUAL(is_prime(n), prime(n));
    // the smallest numbers that pass strong tests to the first 1, 2, ..., 9 primes as bases, OEIS A014233
    for (ll n : {2047LL, 1373653LL, 25326001LL, 3215031751LL, 2152302898747LL, 3474749660383LL, 341550071728321LL,
                 3825123056546413051LL})
        CHECK(!is_prime(n));
    // the largest primes below 2^k for k = 61, 62, 63, and what is between
    for (auto [k, gap] : vector<pair<int, ll>>{{61, 1}, {62, 57}, {63, 25}}) {
        const ll power = (ll)(1ULL << k), last = (ll)((1ULL << k) - (unsigned long long)gap);
        CHECK(is_prime(last));
        for (ll below = 1; below < gap; below++)
            if (is_prime((ll)((unsigned long long)power - (unsigned long long)below))) CHECK(false);
    }
}

void check_factors(ll n, const vector<ll> &primes) {  // with repeats, in increasing order
    vector<ll> found;
    for (const auto &[p, e] : factorize(n, no_limits)) {
        CHECK(e > 0 && (found.empty() || p > found.back()));
        found.insert(found.end(), (size_t)e, p);
    }
    if (found != primes) cerr << "the factors of " << n << " are wrong\n";
    CHECK(found == primes);
}

void test_factorize() {
    for (ll n = 1; n <= 100000; n++) check_factors(n, prime_factors_of(n));
    // Around the end of the trial division, 251, and with factors that are equal, close together, or far apart
    const vector<ll> primes{2, 3, 241, 251, 257, 263, 65537, 1000003, 2147483647};
    for (ll a : primes)
        for (ll b : primes)
            for (ll c : primes) {
                vector<ll> factors{a, b, c};
                sort(factors.begin(), factors.end());
                check_factors(a, {a});
                check_factors(a * b, a < b ? vector<ll>{a, b} : vector<ll>{b, a});
                if ((i128)a * b * c <= LLONG_MAX) check_factors(a * b * c, factors);
            }
    check_factors(1LL << 62, vector<ll>(62, 2));
    check_factors(4052555153018976267, vector<ll>(39, 3));
    check_factors(LLONG_MAX, {7, 7, 73, 127, 337, 92737, 649657});
    check_factors(9223372036854775783, {9223372036854775783});          // the largest prime below 2^63
    check_factors(3037000493LL * 3037000493, {3037000493, 3037000493});  // the largest square of a prime
    check_factors(3037000453LL * 3037000493, {3037000453, 3037000493});
    // The smallest number that passes strong tests to the bases 2, 7 and 61, and the primes on both sides of it
    CHECK(!is_prime(4759123141));
    CHECK(is_prime(4759123129) && is_prime(4759123151));

    Limits first, second;  // the work doesn't depend on what ran before
    for (Limits *limits : {&first, &second}) factorize(3037000453LL * 3037000493, *limits);
    CHECK_EQUAL(first.work(), second.work());
}

void test_odd_modulus() {
    for (ll n : {3LL, 9LL, 15LL, 1000003LL, 9223372036854775807LL, 9223372036854775783LL, 4611686018427387905LL}) {
        const OddModulus mod(n);
        ll x = 1, y = n - 1;
        for (int i = 0; i < 1000; i++) {
            CHECK_EQUAL(mod.times(mod.to(x), y), (ll)((i128)x * y % n));
            x = (ll)(((i128)x * 6364136223846793005 + 12345) % n);
            y = (ll)(((i128)y * 1181783497276652981 + 777) % n);
        }
        ll power = 1 % n;
        for (ll e = 0; e < 100; e++, power = (ll)((i128)power * 2 % n))
            CHECK_EQUAL(mod.times(mod.power(mod.to(2 % n), e), 1), power);
        CHECK_EQUAL(mod.to(0), 0);
    }
}

void test_sieve() {
    vector<ll> all;
    for (ll n = 0; n <= 100000; n++)
        if (prime(n)) all.push_back(n);
    for (ll start : {0LL, 2LL, 3LL, 5LL, 6LL, 7LL, 8LL, 29LL, 30LL, 31LL, 1000LL, 30719LL, 30720LL, 99000LL}) {
        vector<ll> found;
        PrimeSieve(start, no_limits).visit([&](ll p) {
            if (p <= 100000) found.push_back(p);
            return p <= 100000;
        });
        CHECK(found == vector<ll>(lower_bound(all.begin(), all.end(), start), all.end()));
    }
    // against the count that lists no primes
    vector<ll> places{0, 1, 2, 3, 4, 5, 6, 7, 8, 29, 30, 31, 31, 900, 30720, 30721, 1000000, 2000003, 50000000};
    const vector<ll> counts = PrimeSieve(0, no_limits).counts(places);
    for (size_t i = 0; i < places.size(); i++) CHECK_EQUAL(counts[i], count_primes(places[i], no_limits));
    // far from 0
    vector<ll> found;
    PrimeSieve(1000000000000, no_limits).visit([&](ll p) { return found.push_back(p), found.size() < 100; });
    for (ll n = 1000000000000, i = 0; i < 100; n++)
        if (prime(n)) CHECK_EQUAL(found[(size_t)i++], n);
}

void test_large_primes() {
    // 2^k + above is the first prime after 2^k, and 2^k - below the last one before it: OEIS A013597 and A013603
    const vector<int> above{13, 131, 9, 3, 33, 29, 25, 11, 15, 29}, below{59, 49, 5, 19, 23, 19, 35, 231, 93, 69};
    for (int i = 0; i < 10; i++) {
        const BigInt power = big_pow(2, 64 + i, no_limits);
        for (int gap = 1; gap <= above[(size_t)i]; gap++)
            CHECK(primality(power + BigInt(gap), no_limits) == (gap == above[(size_t)i] ? Primality::Prime : Primality::Composite));
        for (int gap = 1; gap <= below[(size_t)i]; gap++)
            CHECK(primality(power - BigInt(gap), no_limits) == (gap == below[(size_t)i] ? Primality::Prime : Primality::Composite));
    }
    // the smallest composite number that passes the strong tests to the first 13 primes, and the limit of what is certain
    CHECK(primality(Num("3317044064679887385961981"), no_limits) == Primality::Composite);
    // Mersenne numbers, up to 2^700
    const set<ll> exponents{2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607};
    for (ll p = 2; p < 700; p = next_prime(p)) {
        const Primality found = primality(big_pow(2, p, no_limits) - BigInt(1), no_limits);
        CHECK(found == (!exponents.count(p) ? Primality::Composite : p > 80 ? Primality::Probable : Primality::Prime));
    }
    // products of two primes without small factors, squares, and Carmichael numbers (6k+1)(12k+1)(18k+1)
    const BigInt first = big_pow(2, 89, no_limits) - BigInt(1), second = big_pow(2, 107, no_limits) - BigInt(1);
    CHECK(primality(first * second, no_limits) == Primality::Composite);
    CHECK(primality(first * first, no_limits) == Primality::Composite);
    int carmichael = 0;
    for (ll k = 100000000; carmichael < 20; k++)
        if (is_prime(6 * k + 1) && is_prime(12 * k + 1) && is_prime(18 * k + 1)) {
            carmichael++;
            CHECK(primality(BigInt(6 * k + 1) * BigInt(12 * k + 1) * BigInt(18 * k + 1), no_limits) == Primality::Composite);
        }
}

void test_primes_with_factors() {
    for (ll n = 3; n < 3000; n++) {
        vector<ll> primes = prime_factors_of(n - 1);
        primes.erase(unique(primes.begin(), primes.end()), primes.end());
        CHECK_EQUAL(is_prime_with_factors(n, primes, no_limits), prime(n));
    }
    // 2^16 + 1 is the last known Fermat prime, and k 2^n + 1 is prime for 3 2^189 + 1 and 5 2^127 + 1 (OEIS A002253, A002254)
    for (int k = 5; k <= 9; k++) CHECK(!is_prime_with_factors(big_pow(2, 1 << k, no_limits) + BigInt(1), {2}, no_limits));
    for (auto [k, n] : vector<pair<ll, ll>>{{3, 189}, {5, 127}}) {
        CHECK(is_prime_with_factors(BigInt(k) * big_pow(2, n, no_limits) + BigInt(1), {2, k}, no_limits));
        CHECK(!is_prime_with_factors(BigInt(k) * big_pow(2, n + 1, no_limits) + BigInt(1), {2, k}, no_limits));
    }
}

}  // namespace

int main() {
    test_prime_table();
    test_small_primes();
    test_factorize();
    test_odd_modulus();
    test_sieve();
    test_large_primes();
    test_primes_with_factors();
    return test_result();
}
