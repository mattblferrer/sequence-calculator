// Tests for the proofs that large numbers are prime. A proof can't miss a prime, and it has to fail for composite numbers.

#include "native/long_modulus.hpp"
#include "native_checks.hpp"

namespace {

BigInt power_of(ll base, ll exponent) { return big_pow(base, exponent, no_limits); }

// Arithmetic with numbers of 1 to 12 words, against BigInt
void test_long_modulus() {
    for (int bits = 40; bits < 760; bits += 37)
        for (size_t spare : {0, 6}) {
            const BigInt n = power_of(2, bits) - BigInt(2 * bits + 1);
            const LongOddModulus mod(n, no_limits, spare);
            const BigInt r = power_of(2, 64 * (ll)mod.size()) % n;
            const auto stands_for = [&](const BigInt &x) {  // x 2^(64 size) mod n
                Words words = words_of(x * r % n, no_limits);
                words.resize(mod.size());
                return words;
            };
            const BigInt a = power_of(3, bits / 2) + BigInt(5), b = n - power_of(5, bits / 5);
            CHECK(mod.times(stands_for(a), stands_for(b)) == stands_for(a * b));
            CHECK(mod.plus(stands_for(b), stands_for(a)) == stands_for((a + b) % n));
            CHECK(mod.minus(stands_for(a), stands_for(b)) == stands_for((a + n - b) % n));
            CHECK(mod.plus(mod.half(stands_for(a)), mod.half(stands_for(a))) == stands_for(a % n));
            CHECK(mod.power(stands_for(a), {5}) == stands_for(a * a % n * a % n * a % n * a % n));
            for (ll x : {0LL, 1LL, -1LL, 123456789012LL, -987654321098765432LL})
                CHECK(mod.from(x) == stands_for(((BigInt(x) % n) + n) % n));
        }
}

void test_primes() {
    // 10^k + gap is the first prime after 10^k: OEIS A033873 for k = 24, 25, ..., found by the test without a proof
    for (int k = 24; k <= 110; k += k < 50 ? 1 : 12) {
        BigInt n = power_of(10, k) + BigInt(1);
        while (primality(n, no_limits) == Primality::Composite) n += BigInt(2);
        CHECK(prove_prime(n, no_limits, 0, false));
        CHECK(prove_prime(n, no_limits));
        CHECK(is_certainly_prime(n, no_limits));
    }
}

// Numbers where the primes of n - 1 or n + 1 are enough, or nearly
void test_factors() {
    for (ll p : {89, 107, 127, 521, 607, 1279, 2203}) CHECK(is_certainly_prime(power_of(2, p) - BigInt(1), no_limits));  // OEIS A000043
    for (auto [k, n] : vector<pair<ll, ll>>{{3, 189}, {3, 201}, {5, 127}, {7, 120}, {7, 180}, {9, 162}, {3, 2208}})
        CHECK(is_certainly_prime(power_of(2, n) * BigInt(k) + BigInt(1), no_limits));  // OEIS A002253 to A002256
    // the digit 1, 317 times: OEIS A004023
    CHECK(is_certainly_prime((power_of(10, 317) - BigInt(1)) / BigInt(9), no_limits));
    // 2 * 3^30 * 7 divides n - 1 or n + 1, and the rest of it can have large primes
    for (ll sign : {-1, 1}) {
        int found = 0;
        for (ll k = 1000000007; found < 5; k++) {
            const BigInt n = power_of(3, 30) * BigInt(14) * BigInt(k) * BigInt(1000000009) + BigInt(sign);
            if (primality(n, no_limits) == Primality::Composite) continue;
            found++;
            CHECK(prove_prime(n, no_limits));
        }
    }
}

// Values of polynomials in x, with x as a hint
void test_hints() {
    const auto work = [](const function<BigInt(const BigInt &x)> &value) {  // with and without the hint
        Limits with_hint, without;
        int found = 0;
        for (ll x = 20010; found < 10; x++) {
            const BigInt n = value(x);
            if (primality(n, no_limits) == Primality::Composite) continue;
            found++;
            CHECK(prove_prime(n, with_hint, x));
            CHECK(prove_prime(n, without));
        }
        return pair{with_hint.work(), without.work()};
    };
    const auto power = [](const BigInt &x, ll e) { return big_pow(x, e, no_limits); };
    work([&](const BigInt &x) { return power(x, 16) + BigInt(1); });
    work([&](const BigInt &x) { return BigInt(2) * power(x, 12) - BigInt(1); });
    work([&](const BigInt &x) { return (power(x, 13) + BigInt(1)) / (x + BigInt(1)); });
    work([&](const BigInt &x) { return power(x, 9) + power(x, 5) + BigInt(1) - power(x, 2); });
    // here, x (x + 1) (x^2 + 1) (x^4 + 1) (x^8 + 1) = n - 1
    const auto [with_hint, without] = work([&](const BigInt &x) { return (power(x, 17) - BigInt(1)) / (x - BigInt(1)); });
    CHECK(5 * with_hint < without);
}

void test_composites() {
    // products of two primes, also those that pass many tests: (k+1)(2k+1), and Carmichael numbers (6k+1)(12k+1)(18k+1)
    vector<BigInt> numbers{power_of(2, 89) * power_of(2, 107) - power_of(2, 89) - power_of(2, 107) + BigInt(1)};
    for (ll k = 1000000000000, found = 0; found < 10; k += 2)
        if (is_prime(k + 1) && is_prime(2 * k + 1)) numbers.push_back(BigInt(k + 1) * BigInt(2 * k + 1)), found++;
    for (ll k = 100000000, found = 0; found < 20; k++)
        if (is_prime(6 * k + 1) && is_prime(12 * k + 1) && is_prime(18 * k + 1))
            numbers.push_back(BigInt(6 * k + 1) * BigInt(12 * k + 1) * BigInt(18 * k + 1)), found++;
    // Arnault's number with 397 digits passes the strong tests to all prime bases below 307 (J. Symbolic Comput. 20, 1995)
    const BigInt p("29674495668685510550154174642905332730771991799853043350995075531276838753171770199594238596428121188033664754218345562493168782883");
    numbers.push_back(p * (BigInt(313) * (p - BigInt(1)) + BigInt(1)) * (BigInt(353) * (p - BigInt(1)) + BigInt(1)));
    CHECK_EQUAL((int)numbers.back().to_string().size(), 397);
    CHECK(is_certainly_prime(p, no_limits));
    for (const BigInt &n : numbers)
        for (bool use_factors : {false, true}) {
            bool proven = false;
            try {
                proven = prove_prime(n, no_limits, 0, use_factors);
            }
            catch (const EvalError &error) {  // a^((n-1)/f) = 1 for many a, which is only possible for Carmichael numbers
                CHECK(use_factors && error.kind == Failure::Internal);
            }
            CHECK(!proven);
        }
}

// The last step alone, for n = r s with r = n^i mod m
void test_divisors() {
    const ll m = 1000003;  // a prime above sqrt(n), 3 mod 4
    int found = 0;
    for (ll r = 101; r < 3000 && found < 40; r = next_prime(r)) {
        // r = n^2 = r^2 s^2 mod m, so s^2 = 1/r mod m
        const ll square = inverse_mod(r, m), s = pow_mod(square, (m + 1) / 4, m);
        if (s * s % m != square) continue;
        for (ll cofactor : {s, m - s}) {
            if (cofactor % 2 == 0 || cofactor < r) continue;
            const BigInt n = BigInt(r) * BigInt(cofactor);
            found++;
            CHECK(!has_divisor_among_powers(n, m, 1, 2, no_limits));  // only n^0 and n^1
            CHECK(has_divisor_among_powers(n, m, 1, 3, no_limits));
        }
        // the same with c in front: r = c n^2, for c = r / (r t)^2
        const ll t = next_prime(r + 1000), c = (ll)((i128)r * pow_mod(inverse_mod(r * t % m, m), 2, m) % m);
        CHECK(has_divisor_among_powers(BigInt(r) * BigInt(t), m, c, 3, no_limits));
    }
    CHECK(found >= 40);
    CHECK(!has_divisor_among_powers(1000000007, m, 1, 1000, no_limits));
    // divisors of several words
    const BigInt r = power_of(2, 127) - BigInt(1), s = power_of(2, 521) - BigInt(1), large = power_of(3, 300);
    CHECK(has_divisor_among_powers(r * s, large, r, 1, no_limits));
    CHECK(!has_divisor_among_powers(r * s, large, r + BigInt(2), 1, no_limits));
}

void test_limits() {
    // 10^1500 + 1 is too large, and the work of a proof that is stopped is counted
    bool failed = false;
    try {
        prove_prime(power_of(10, 1500) + BigInt(1), no_limits, 0, false);
    }
    catch (const EvalError &error) {
        failed = error.kind == Failure::TooLarge && error.what() == string(NO_PROOF);
    }
    CHECK(failed);
    const Limits *self = nullptr;
    Limits limits([&self] { return self ? (double)self->work() : 0; }, 1e6, 1000000);
    self = &limits;
    failed = false;
    try {
        is_certainly_prime(power_of(10, 110) + BigInt(6 * 10 + 7), limits);
        while (true) prove_prime(power_of(2, 107) - BigInt(1), limits, 0, false);
    }
    catch (const EvalError &error) {
        failed = error.kind == Failure::Time;
    }
    CHECK(failed);
    CHECK(limits.work_of_proofs > 500000 && limits.work_of_proofs <= limits.work());
}

}  // namespace

int main() {
    test_long_modulus();
    test_primes();
    test_factors();
    test_hints();
    test_composites();
    test_divisors();
    test_limits();
    return test_result();
}
