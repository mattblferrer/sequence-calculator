// Tests for what several files in src/native/ use for primes: is_prime, and the products without divisions.

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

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

}  // namespace

int main() {
    test_small_primes();
    test_odd_modulus();
    return test_result();
}
