// BigInt's traps and Num at the edges of 64 bits. The bulk of the big number tests is big_numbers_vs_python.py.

#include <array>
#include <atomic>
#include <random>
#include <thread>

#include "check.hpp"
#include "num/big_math.hpp"
#include "num/num.hpp"
#include "num/real.hpp"

static const Num MAX(LLONG_MAX), MIN(LLONG_MIN);

static void test_big_int_traps() {
    BigInt x("123456789012345678901234567890");
    CHECK_EQUAL((x / 50000000000LL).to_string(), "2469135780246913578");
    CHECK_EQUAL((x * 50000000000LL).to_string(), "6172839450617283945061728394500000000000");
    CHECK_EQUAL(x.mod_small(50000000000LL), 1234567890LL);
    CHECK_EQUAL((x / LLONG_MIN).to_string(), "-13385211885");
    CHECK_EQUAL(BigInt(LLONG_MIN).to_string(), "-9223372036854775808");
    CHECK_EQUAL(BigInt(LLONG_MAX).to_string(), "9223372036854775807");
    CHECK_EQUAL(BigInt(LLONG_MIN).to_ll(), LLONG_MIN);
    CHECK(BigInt(LLONG_MIN).fits_ll() && BigInt(LLONG_MAX).fits_ll());
    CHECK(!BigInt("9223372036854775808").fits_ll() && !BigInt("-9223372036854775809").fits_ll());
    CHECK(BigInt("100000000000000000001").is_odd() && !BigInt("100000000000000000000").is_odd());
}

static void test_adding_in_place() {
    BigInt x = 999999999;
    x += 1;
    CHECK_EQUAL(x.to_string(), "1000000000");
    x = BigInt(string(40, '9'));
    x += BigInt(1);
    CHECK_EQUAL(x.to_string(), "1" + string(40, '0'));
    x += x;  // the same object on both sides
    CHECK_EQUAL(x.to_string(), "2" + string(40, '0'));
    x = BigInt("999999999999999999");
    x += x;
    CHECK_EQUAL(x.to_string(), "1999999999999999998");
    x = 5;
    x += BigInt("123456789012345678901234567890");
    CHECK_EQUAL(x.to_string(), "123456789012345678901234567895");
    x += BigInt("-123456789012345678901234567895");
    CHECK(x.is_zero() && x.sign == 1);
    x = -7;
    x += BigInt("-9999999999");
    CHECK_EQUAL(x.to_string(), "-10000000006");
    x += BigInt(0);
    CHECK_EQUAL(x.to_string(), "-10000000006");
    // -= in place: same sign, opposite sign, crossing zero, self-subtraction, and crossing the Limbs inline boundary
    BigInt y("1000000000000000000000000000000000000000000000000000000000000000000000000000000000");  // 10^81 (> INLINE limbs)
    BigInt z = y;
    z -= BigInt(1);
    CHECK_EQUAL(z.to_string(), string(81, '9'));
    z += BigInt(1);
    CHECK(z == y);
    z -= y;
    CHECK(z.is_zero() && z.sign == 1);
    z -= z;
    CHECK(z.is_zero() && z.sign == 1);
    z = BigInt(5);
    z -= y;
    CHECK(z == -(y - BigInt(5)));
    z -= BigInt(5);
    CHECK(z == -y);
    BigInt copy = y;
    copy /= 100000;
    CHECK_EQUAL(copy.to_string(), "1" + string(76, '0'));
    CHECK_EQUAL(y.mod_small(97), 69);
    CHECK_EQUAL((-y).mod_small(97), -69);
}

// The NTT against schoolbook multiplication, on random limbs and on the largest ones, where the sums are the largest.
template <typename Integer>
static void test_ntt() {
    unsigned random = 1;
    auto limbs = [&](int count, bool largest) {
        vector<int> result(count, Integer::BASE - 1);
        for (int &limb : result)
            if (!largest) limb = (int)((random = random * 1103515245u + 12345u) % Integer::BASE);
        result.back() = max(result.back(), 1);
        return result;
    };
    // includes boundaries of Limbs::INLINE (8), the 64-bit column path (15/16), 64-limb chunks, and the NTT cutoff (100/101)
    for (int n : {1, 2, 3, 8, 9, 15, 16, 31, 32, 33, 61, 64, 65, 100, 101, 200, 513})
        for (int m : {n, n + 1, n + 64, 5 * n})
            for (bool largest : {false, true}) {
                const vector<int> x = limbs(n, largest), y = limbs(m, largest);
                CHECK(Integer::mul_ntt(x, y) == Integer::mul_simple(x, y));
                CHECK(Integer::mul_ntt(y, x) == Integer::mul_simple(y, x));
                CHECK(Integer::mul_ntt(x, x) == Integer::mul_simple(x, x));
            }
    CHECK(Integer::mul_ntt({5}, {0, 0, 7}) == Integer::mul_simple({5}, {0, 0, 7}));
}

#ifdef HAS_SIMD_NTT
// The two versions of the NTT against each other. The limbs can be any numbers below 2^30.
template <unsigned P>
static void test_simd_ntt() {
    unsigned random = 1;
    auto limbs = [&](int count, bool largest) {
        vector<int> result(count, (1 << 30) - 1);
        for (int &limb : result)
            if (!largest) limb = (int)((random = random * 1103515245u + 12345u) >> 2);
        return result;
    };
    for (int n : {1, 2, 3, 4, 5, 7, 8, 9, 16, 17, 31, 64, 65, 100, 513, 5000})
        for (int m : {1, 3, n, n + 1, 5 * n})
            for (bool largest : {false, true}) {
                const vector<int> x = limbs(n, largest), y = limbs(m, largest);
                CHECK(SimdNTT<P>::convolve(x, y) == NTT<P>::convolve(x, y));
                CHECK(SimdNTT<P>::convolve(x, x) == NTT<P>::convolve(x, x));
            }
}
#endif

#ifndef __EMSCRIPTEN__  // the web build has no threads
static void test_threads() {
    // Large products in many short threads. MinGW destroys thread_local objects after freeing their memory, so a table
    // with a destructor in BigInt crashes here now and then.
    const string nines(5000, '9'), square = string(4999, '9') + "8" + string(4999, '0') + "1";
    atomic<int> wrong = 0;
    for (int round = 0; round < 40; round++) {
        vector<thread> threads;
        for (int i = 0; i < 16; i++)
            threads.emplace_back([&] { wrong += (BigInt(nines) * BigInt(nines)).to_string() != square; });
        for (thread &t : threads) t.join();
    }
    CHECK_EQUAL((int)wrong, 0);
}
#endif

static void test_sum_of_products() {
    Limits limits;
    const BigInt a = big_pow(-7, 301, limits), b = big_pow(11, 97, limits);
    SumOfProducts sum;
    BigInt expected;
    CHECK(sum.value() == expected);
    for (ll i = -300; i <= 200; i++) {  // the sum changes its sign on the way
        sum.add(a * i, b + BigInt(i), limits);
        sum.add(b, i % 2 ? LLONG_MAX - 300 - i : LLONG_MIN + 400 + i, limits);
        expected += a * i * (b + BigInt(i)) + b * BigInt(i % 2 ? LLONG_MAX - 300 - i : LLONG_MIN + 400 + i);
        CHECK(sum.value() == expected);
    }
    SumOfProducts nothing;
    nothing.add(a, b, limits);
    nothing.add(-a, b, limits);
    CHECK(nothing.value().is_zero());
}

static void test_switching_to_big() {
    CHECK_EQUAL((MAX + 1).to_string(), "9223372036854775808");
    CHECK_EQUAL((MIN - 1).to_string(), "-9223372036854775809");
    CHECK_EQUAL((-MIN).to_string(), "9223372036854775808");
    CHECK_EQUAL((MIN / -1).to_string(), "9223372036854775808");
    CHECK_EQUAL((MIN % -1).to_string(), "0");
    CHECK_EQUAL((MAX * MAX).to_string(), "85070591730234615847396907784232501249");
    CHECK_EQUAL((MIN * MIN).to_string(), "85070591730234615865843651857942052864");
    CHECK_EQUAL(MIN.abs().to_string(), "9223372036854775808");
}

static void test_shrinking_back() {
    CHECK((MAX + 1 - 1).is_small() && MAX + 1 - 1 == MAX);
    CHECK((MIN - 1 + 1).is_small() && MIN - 1 + 1 == MIN);
    CHECK((MAX * 4 / 4).is_small() && MAX * 4 / 4 == MAX);
    CHECK((MAX * 4 % 8).is_small());
    CHECK((-(MAX + 1)).is_small() && -(MAX + 1) == MIN);
    CHECK_EQUAL((MAX * 0).to_string(), "0");
    CHECK(Num("-9223372036854775808").is_small() && !Num("9223372036854775808").is_small());
}

static void test_comparing() {
    Num above = MAX + 1, below = MIN - 1;
    CHECK(below < MIN && MIN < MAX && MAX < above && below < above);
    CHECK(!(above < above) && above == MAX + 1 && above != below && above != MAX);
    CHECK(above >= above && above <= above && above > MIN);
    CHECK(above.sign() == 1 && below.sign() == -1 && Num(0).sign() == 0);
    CHECK_EQUAL(MAX.digits(), 19);
    CHECK_EQUAL(Num(0).digits(), 0);
}

// More of this is in test_constant_digits.cpp, with whole expressions.
static void test_real_numbers() {
    Limits no_limits;
    const Precision precision = Precision::at_least(40, no_limits);
    const Real one(1, precision), two(2, precision), third = one / 3;
    auto digits = [](const Real &x, ll places) {
        const optional<BigInt> result = digits_up_to(x, 10, places);
        return result ? result->to_string() : "?";
    };
    CHECK_EQUAL(digits(third, 20), string(20, '3'));
    CHECK_EQUAL(digits(third * 3, 20), "?");  // 1 or 0.99999...
    CHECK_EQUAL(digits(one / (third - third), 0), "?");
    CHECK_EQUAL(digits(one / 8 * two, 4), "2500");  // exact
    CHECK_EQUAL(digits(root(two, 2), 30), "1414213562373095048801688724209");
    CHECK_EQUAL(digits(root(two / 1000000, 43), 20), "73699715920788541459");  // from mpmath
    CHECK_EQUAL(digits(exp(one), 30), "2718281828459045235360287471352");
    CHECK_EQUAL(digits(cos(one), 30), "540302305868139717400936607442");
    CHECK_EQUAL(digits(power(two, 70), 0), "1180591620717411303424");
    CHECK_EQUAL(digits(third.shifted(1), 0), "333333333");
    CHECK(two.whole() == 2 && !third.whole() && !root(two, 2).whole());
}

static BigInt random_number(mt19937 &random, int limbs) {
    BigInt x = 1;
    x.a.resize(limbs);
    for (int &limb : x.a) limb = (int)(random() % BigInt::BASE);
    x.a.back() = max(x.a.back(), 1);
    return x;
}

// Limbs that are often 0 or BASE - 1, where carries are long and estimates are close to the next number
template <typename Integer>
static Integer extreme_number(mt19937 &random, int limbs) {
    Integer x = 1;
    x.a.resize(limbs);
    const int kind = random() % 4;
    for (int &limb : x.a) {
        limb = (int)(random() % Integer::BASE);
        if (kind < 2 && random() % 8) limb = kind == 0 ? 0 : Integer::BASE - 1;
    }
    if (x.a.back() == 0) x.a.back() = 1;
    return x;
}

// Multiplies first, so that the quotient and the rest are known: also rests of 0, 1 and one less than the divisor, where
// the first estimate of the quotient can be wrong
template <typename Integer>
static void test_division_lengths() {
    mt19937 random(2);
    for (const int longest : {8, 60, 60, 60, 300, 1500}) {
        for (int round = 0; round < 60000 / (longest + 200); round++) {
            const Integer divisor = extreme_number<Integer>(random, 1 + (int)(random() % longest)),
                          quotient = extreme_number<Integer>(random, 1 + (int)(random() % longest));
            Integer rest;
            const int kind = random() % 4;
            if (kind == 1 && divisor > Integer(1)) rest = 1;
            if (kind == 2) rest = divisor - Integer(1);
            if (kind == 3 && divisor.a.size() > 1) rest = extreme_number<Integer>(random, (int)divisor.a.size() - 1);
            const Integer x = quotient * divisor + rest;
            CHECK(x / divisor == quotient && x % divisor == rest && -x / divisor == -quotient && -x % divisor == -rest);
            Integer q, r;  // also where the shorter methods would be used
            Integer::divmod_newton(x, divisor, q, &r);
            CHECK(q == quotient && r == rest);
            Integer same_x = x, same_divisor = divisor;
            Integer::divmod(same_x, same_divisor, same_divisor, same_x);
            CHECK(same_divisor == quotient && same_x == rest);
        }
    }
}

// How far the inverse and the products can be off, which the division relies on
static void test_inverse() {
    mt19937 random(3);
    for (int round = 0; round < 600; round++) {
        BigInt d = extreme_number<BigInt>(random, 1 + (int)(random() % (round % 20 == 0 ? 1000 : 150)));
        const int length = (int)d.a.size();
        d *= (ll)(BigInt::BASE / (d.a.back() + 1));
        const BigInt error = BigInt(1).shift(2 * length) - BigInt::inverse(d) * d;
        CHECK(error.abs_val() <= d * 2);
    }
}

static void test_long_division() {
    Limits no_limits;
    mt19937 random(1);
    // on both sides of the length from which on it uses Newton's method
    for (auto [top, bottom] : vector<pair<int, int>>{{100, 70}, {200, 65}, {1200, 500}, {1200, 501}, {749, 600}, {750, 600},
                                                     {1500, 700}, {2100, 1001}, {2600, 1100}, {64, 32}, {66, 33}, {67, 33}, {400, 9}, {400, 390},
                                                     {5000, 4990}, {9000, 100}, {20000, 9000}}) {
        const BigInt a = random_number(random, top), b = random_number(random, bottom), q = a / b, r = a % b;
        CHECK(q * b + r == a && r.sign >= 0 && r < b);
    }
    test_division_lengths<BigInt>();
    test_division_lengths<HexBigInt>();
    // "quotient" leaves out digits of b that can't matter
    for (auto [top, bottom, limbs] : vector<array<int, 3>>{{1, 5, 40}, {1, 38, 40}, {1, 45, 40}, {30, 60, 40}, {2, 300, 300}, {50, 3, 10},
                                                           {3, 90, 2}, {40, 40, 40}, {200, 230, 40}}) {
        const BigInt a = random_number(random, top), b = random_number(random, bottom);
        const BigInt difference = quotient(a, b, limbs, no_limits) - a.shift(limbs) / b;
        CHECK(difference.abs_val() <= 1);
        CHECK((quotient(-a, b, limbs, no_limits) + quotient(a, b, limbs, no_limits)).is_zero());
    }
}

// euclid_quotients against one division at a time: random numbers, some with a common factor, and some made from their
// quotients, which can be long or a row of ones.
static void test_euclid_quotients() {
    Limits no_limits;
    mt19937 random(2);
    for (int round = 0; round < 700; round++) {
        const int limbs = 1 + (int)(random() % (round % 50 ? 300 : 1500));
        BigInt a = random_number(random, limbs), b = random_number(random, round % 3 ? 1 + (int)(random() % limbs) : limbs);
        if (round % 5 == 0) {
            const BigInt factor = random_number(random, 1 + (int)(random() % 200));
            a = a * factor, b = b * factor;
        }
        if (round % 7 == 0) {
            a = 1, b = 0;
            for (int i = 0; i < 300; i++) {
                const BigInt quotient = random() % 20 == 0 ? random_number(random, 1 + (int)(random() % 60)) : BigInt(1 + (ll)(random() % 2));
                b = exchange(a, a * quotient + b);
            }
        }
        if (round % 11 == 0) a = -a;
        const vector<Num> found = euclid_quotients(a, b, SIZE_MAX, no_limits), some = euclid_quotients(a, b, 50, no_limits);
        const ll found_length = euclid_length(a, b, no_limits);
        vector<Num> expected;
        while (!b.is_zero()) {
            BigInt quotient = a / b, rest = a - quotient * b;
            if (rest.sign < 0) quotient -= BigInt(1), rest += b;
            expected.push_back(quotient);
            a = exchange(b, rest);
        }
        CHECK(found == expected);
        CHECK(found_length == (ll)expected.size());
        CHECK(some.size() >= min<size_t>(50, expected.size()) && some.size() <= expected.size());
        CHECK(equal(some.begin(), some.end(), expected.begin()));
    }
    // Edge cases for euclid_length and continued_fraction_length (small, equal, zero, negative, LLONG_MIN quotient)
    const BigInt equal_big = random_number(random, 200);
    for (auto [num, den] : vector<pair<BigInt, BigInt>>{
             {0, 5}, {5, 5}, {1, 2}, {3, 7}, {355, 113}, {-7, 3}, {-6, 3}, {-1, 2},
             {BigInt(LLONG_MIN) * BigInt(3), 3}, {BigInt(LLONG_MIN) * BigInt(3) + BigInt(1), 3},
             {equal_big, equal_big}, {equal_big, equal_big + BigInt(1)}}) {
        CHECK(continued_fraction_length(num, den, no_limits) == (ll)continued_fraction(num, den, no_limits).size());
    }
    CHECK(euclid_length(BigInt(42), BigInt(0), no_limits) == 0);
    // EuclidSteps::apply with opposite-sign inputs (as used in rational reconstruction)
    for (int round = 0; round < 50; round++) {
        const BigInt a = random_number(random, 40), b = random_number(random, 40);
        if (a < b) continue;
        const EuclidSteps steps = euclid_steps(a, b);
        if (steps.q == 0) continue;
        BigInt u = -random_number(random, 25), v = random_number(random, 25);
        const BigInt expected_u = BigInt(steps.p) * u + BigInt(steps.q) * v;
        const BigInt expected_v = BigInt(steps.r) * u + BigInt(steps.s) * v;
        steps.apply(u, v, no_limits);
        CHECK(u == expected_u && v == expected_v);
    }
}

// big_gcd and euclid_half against one division at a time, across random pairs, common factors,
// Fibonacci-like pairs, and numbers with huge quotients.
static void test_big_gcd_and_half() {
    Limits no_limits;
    mt19937 random(3);
    auto slow_gcd = [](BigInt a, BigInt b) {
        a = a.abs_val(), b = b.abs_val();
        while (!b.is_zero()) a = exchange(b, a % b);
        return a;
    };
    for (int round = 0; round < 200; round++) {
        const int limbs = 1 + (int)(random() % (round % 20 ? 500 : 1500));
        BigInt a = random_number(random, limbs), b = random_number(random, round % 3 ? 1 + (int)(random() % limbs) : limbs);
        if (round % 5 == 0) {
            const BigInt factor = random_number(random, 1 + (int)(random() % 300));
            a = a * factor, b = b * factor;
        }
        if (round % 7 == 0) {  // all quotients 1 or 2, with occasional large quotients
            a = 1, b = 0;
            for (int i = 0; i < 400; i++) {
                const BigInt q = random() % 25 == 0 ? random_number(random, 1 + (int)(random() % 80)) : BigInt(1 + (ll)(random() % 2));
                b = exchange(a, a * q + b);
            }
        }
        if (round % 11 == 0) a = -a;
        if (round % 13 == 0) b = -b;
        const BigInt expected = slow_gcd(a, b);
        CHECK(big_gcd(a, b, no_limits) == expected);

        BigInt x = a.abs_val(), y = b.abs_val();
        if (x < y) swap(x, y);
        if (x > y && !y.is_zero()) {
            BigInt ha = x, hb = y, hu = 0, hv = 1;
            euclid_half(ha, hb, hu, hv, no_limits);
            CHECK(ha >= hb && hb > BigInt(0));
            CHECK((ha - hu * y) % x == BigInt(0));
            CHECK((hb - hv * y) % x == BigInt(0));
            CHECK(big_gcd(ha, hb, no_limits) == expected);
        }
    }
    CHECK(big_gcd(BigInt(0), BigInt(0), no_limits) == BigInt(0));
    CHECK(big_gcd(BigInt(-42), BigInt(0), no_limits) == BigInt(42));
    CHECK(big_gcd(BigInt(0), BigInt(-42), no_limits) == BigInt(42));
}

int main() {
    test_big_int_traps();
    test_adding_in_place();
    test_ntt<BigInt>();
    test_ntt<HexBigInt>();
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) {
        test_simd_ntt<998244353>();
        test_simd_ntt<167772161>();
        test_simd_ntt<469762049>();
    } else {
        cout << "This processor has no AVX2, so the NTT with SIMD isn't tested.\n";
    }
#endif
#ifndef __EMSCRIPTEN__
    test_threads();
#endif
    test_sum_of_products();
    test_switching_to_big();
    test_shrinking_back();
    test_comparing();
    test_real_numbers();
    test_long_division();
    test_inverse();
    test_euclid_quotients();
    test_big_gcd_and_half();
    return test_result();
}
