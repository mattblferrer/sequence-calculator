// Fibonacci and Lucas numbers, by the method of fib in the developer's cpp_templates/math, but exact.

#include <cmath>

#include "native/native.hpp"
#include "num/big_math.hpp"

// {F(n), F(n + 1)}: F(2k) = F(k) (2 F(k + 1) - F(k)) and F(2k + 1) = F(k)^2 + F(k + 1)^2
static pair<BigInt, BigInt> fibonacci_pair(ll n, Limits &limits) {
    if (n == 0) return {0, 1};
    auto [a, b] = fibonacci_pair(n / 2, limits);
    BigInt even = big_mul(a, b + b - a, limits), odd = big_mul(a, a, limits) + big_mul(b, b, limits);
    if (n % 2 == 0) return {even, odd};
    return {odd, even + odd};
}

static ll checked_index(const Num &n, Limits &limits) {
    if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    limits.check_digits((double)n.small() * log10((1 + sqrt(5.0)) / 2) - 1);  // F(n) is about 1.618^n / 2.236
    return n.small();
}

// A000045: https://oeis.org/A000045
Num fibonacci(const Num &n, Limits &limits) { return fibonacci_pair(checked_index(n, limits), limits).first; }

// A000032, L(n) = F(n - 1) + F(n + 1): https://oeis.org/A000032
Num lucas(const Num &n, Limits &limits) {
    auto [a, b] = fibonacci_pair(checked_index(n, limits), limits);
    return b + b - a;
}
