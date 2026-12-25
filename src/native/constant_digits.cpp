// Decimal digits of constants. a(1) is the digit before the decimal point.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// Multiplies without a check of the length, because only one digit is the answer.
static BigInt multiply(const BigInt &a, const BigInt &b, Limits &limits) {
    limits.tick(4 * (1 + (ll)a.a.size() + (ll)b.a.size()));
    return a * b;
}

static BigInt power_of_10(ll exponent, Limits &limits) {
    limits.check_time();
    return BigInt((ll)pow(10, (double)(exponent % 9))).shift((int)(exponent / 9));
}

using Approximation = function<BigInt(ll places, Limits &limits)>;  // 10^places times the constant, off by less than 100

// The first "count" digits. The rest of the approximation shows whether its error could change them, and if so, it
// starts again with more places.
static string first_digits(const Approximation &constant, ll count, Limits &limits) {
    for (ll spare = 20;; spare *= 4) {
        BigInt value = constant(count - 1 + spare, limits);
        string low = (value - BigInt(100)).to_string(), high = (value + BigInt(100)).to_string();
        if (low.compare(0, count, high, 0, count) == 0) return low.substr(0, count);
    }
}

// A sum of fractions, for the terms from..to-1 of a series: t / q is the sum, and p / q the factor for what comes after
// it.
struct Part {
    BigInt p, q, t;
};

static Part join(const Part &left, const Part &right, Limits &limits) {
    return {multiply(left.p, right.p, limits), multiply(left.q, right.q, limits),
            multiply(left.t, right.q, limits) + multiply(left.p, right.t, limits)};
}

// A000796, pi: https://oeis.org/A000796
// The Chudnovsky brothers: 426880 sqrt(10005) / pi is the sum over k of
// (-1)^k (6k)! (13591409 + 545140134 k) / ((3k)! k!^3 640320^(3k)), with over 14 digits from each term.
static Part chudnovsky(ll from, ll to, Limits &limits) {
    if (to - from == 1) {
        const ll k = from;
        BigInt p = 1, q = 1;
        if (k > 0) {
            p = BigInt(-(6 * k - 5)) * BigInt(2 * k - 1) * BigInt(6 * k - 1);
            q = BigInt(k) * BigInt(k) * BigInt(k) * BigInt(10939058860032000LL);  // 640320^3 / 24
        }
        return {p, q, p * BigInt(13591409 + 545140134 * k)};
    }
    const ll middle = (from + to) / 2;
    return join(chudnovsky(from, middle, limits), chudnovsky(middle, to, limits), limits);
}

static BigInt pi(ll places, Limits &limits) {
    Part sum = chudnovsky(0, places / 14 + 2, limits);
    BigInt root = big_root(power_of_10(2 * places, limits) * 10005, 2, limits);
    return multiply(sum.q * 426880, root, limits) / sum.t;
}

// A001113, e, the sum of 1 / k!: https://oeis.org/A001113
static Part inverse_factorials(ll from, ll to, Limits &limits) {
    if (to - from == 1) return {1, BigInt(max(from, 1LL)), 1};
    const ll middle = (from + to) / 2;
    return join(inverse_factorials(from, middle, limits), inverse_factorials(middle, to, limits), limits);
}

static BigInt e(ll places, Limits &limits) {
    ll terms = 10;
    // until terms! > 10^places
    while ((double)terms * log10((double)terms / exp(1.0)) < (double)places + 1) terms += terms / 100 + 1;
    Part sum = inverse_factorials(0, terms, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / sum.q;
}

// A001622, the golden ratio (1 + sqrt(5)) / 2: https://oeis.org/A001622
static BigInt golden_ratio(ll places, Limits &limits) {
    return (power_of_10(places, limits) + big_root(power_of_10(2 * places, limits) * 5, 2, limits)) / 2;
}

static NativeSequence digits_of(int id, ll largest, const Approximation &constant, const string &method) {
    auto digit = [constant](const Num &n, Limits &limits) {
        return first_digits(constant, n.small(), limits).back() - '0';
    };
    auto list = [constant](ll n, Limits &limits) {
        vector<Num> digits;
        for (char c : first_digits(constant, n, limits)) digits.push_back(c - '0');
        return digits;
    };
    return {.id = id, .offset = 1, .largest = largest, .compute = digit, .method = method, .list = list};
}

vector<NativeSequence> constant_digits() {
    return {
        digits_of(796, 700000, pi,
         "The Chudnovsky series, with about 14 digits from each term, added up in halves of similar size."),
        digits_of(1113, 1000000, e, "The sum of 1 / k!, added up in halves of similar size."),
        digits_of(1622, 1000000, golden_ratio, "(1 + sqrt(5)) / 2, with the square root by Newton's method."),
    };
}
