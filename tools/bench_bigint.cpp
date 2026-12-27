// bench_bigint: how long BigInt takes to multiply, square and divide, by length. scripts/benchmark.py builds and runs
// it, also with the BigInt of an older commit, so it only uses what has been there from the start.
//
// Prints lines such as "multiply 9000 0.0973", with the digits and the milliseconds. The exit code is 1 if a result is
// wrong.

#include <chrono>
#include <iostream>
#include <random>

#include "num/big_integer.hpp"

static double now_ms() {
    return chrono::duration<double, milli>(chrono::steady_clock::now().time_since_epoch()).count();
}

static BigInt random_number(int limbs) {
    static mt19937 random(1);
    BigInt result;
    for (int i = 0; i < limbs; i++) result.a.push_back((int)(random() % (BigInt::BASE - 1)) + 1);
    return result;
}

// Takes the fastest of several rounds, because everything else that the computer does only makes it slower. A round
// repeats short calculations for about 3 ms, and there are rounds for 60 ms, but at least two.
template <typename Calculation>
static void measure(const string &name, int digits, Calculation calculate) {
    calculate();  // builds the tables of the NTT
    double fastest = 1e18;
    int repeats = 1;
    const double begin = now_ms();
    for (int round = 0; round < 2 || now_ms() - begin < 60; round++) {
        const double start = now_ms();
        for (int i = 0; i < repeats; i++) calculate();
        fastest = min(fastest, (now_ms() - start) / repeats);
        repeats = max(1, (int)(3 / max(fastest, 1e-4)));
    }
    cout << name << " " << digits << " " << fastest << endl;
}

// {F(n), F(n + 1)}, by doubling n
static pair<BigInt, BigInt> fibonacci(int n) {
    if (n == 0) return {0, 1};
    const auto [a, b] = fibonacci(n / 2);
    BigInt even = a * (b + b - a), odd = a * a + b * b;
    if (n % 2 == 0) return {even, odd};
    BigInt next = even + odd;
    return {odd, next};
}

// The remainders by a prime don't depend on how long numbers are multiplied.
static constexpr ll PRIME = 1000000007;

static bool is_product(const BigInt &product, const BigInt &x, const BigInt &y) {
    return product.mod_small(PRIME) == x.mod_small(PRIME) * y.mod_small(PRIME) % PRIME;
}

int main() {
    bool right = true;
    for (int limbs : {20, 61, 100, 200, 500, 1000, 3000, 10000, 55000}) {
        const int digits = limbs * BigInt::BASE_DIGITS;
        const BigInt x = random_number(limbs), y = random_number(limbs), z = random_number(2 * limbs);
        BigInt product, square, quotient;
        measure("multiply", digits, [&] { product = x * y; });
        measure("square", digits, [&] { square = x * x; });
        measure("divide", digits, [&] { quotient = z / y; });
        const BigInt rest = z - quotient * y;
        right = right && is_product(product, x, y) && is_product(square, x, x) && rest >= BigInt(0) && rest < y;
    }
    const int n = 4000000;
    BigInt value;
    measure("fibonacci", n, [&] { value = fibonacci(n).first; });
    ll a = 0, b = 1;
    for (int i = 0; i < n; i++) tie(a, b) = pair(b, (a + b) % PRIME);
    right = right && value.mod_small(PRIME) == a;
    if (!right) cerr << "a result is wrong\n";
    return right ? 0 : 1;
}
