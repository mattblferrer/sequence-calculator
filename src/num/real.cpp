#include "num/real.hpp"

#include <cmath>

// Doubles are rounded too, so every bound is made a little larger than it has to be.
static constexpr double UP = 1 + 1e-9, DOWN = 1 - 1e-9;

BigInt multiply(const BigInt &a, const BigInt &b, Limits &limits) {
    limits.tick(4 * (1 + (ll)a.a.size() + (ll)b.a.size()));
    return a * b;
}

// |value| / 10^places as a double, from its highest limbs
static double scaled(const BigInt &value, const Precision &precision) {
    double result = 0;
    const int length = (int)value.a.size();
    for (int i = length - 1; i >= max(0, length - 3); i--)
        if (value.a[i] != 0) result += value.a[i] * pow((double)BigInt::BASE, i - precision.limbs);  // 0 infinity isn't 0
    return result;
}

static double unit(const Precision &precision) { return pow(10.0, -(double)precision.places()); }

double Real::size() const { return (scaled(value, precision) + error * unit(precision)) * UP + 1e-300; }

double Real::least_size() const { return scaled(value, precision) * DOWN - error * unit(precision) * UP; }

Real Real::to(const Precision &other) const {
    const int change = other.limbs - precision.limbs;
    const double factor = pow((double)BigInt::BASE, change);
    // dropping limbs rounds it. An exact number stays exact, even if the factor is infinity
    return {value.shift(change), (error == 0 ? 0 : error * factor * UP) + (change < 0), other};
}

Real Real::shifted(int limbs) const {
    const double moved = error == 0 ? 0 : error * pow((double)BigInt::BASE, limbs) * UP;
    return {value.shift(limbs), moved + (limbs < 0), precision};
}

optional<ll> Real::whole() const {
    if (error > 0 || (int)value.a.size() > precision.limbs + 2) return nullopt;
    for (int i = 0; i < min(precision.limbs, (int)value.a.size()); i++)
        if (value.a[i] != 0) return nullopt;
    return value.shift(-precision.limbs).to_ll();
}

Real operator+(const Real &a, const Real &b) { return {a.value + b.value, (a.error + b.error) * UP, a.precision}; }
Real operator-(const Real &a, const Real &b) { return {a.value - b.value, (a.error + b.error) * UP, a.precision}; }
Real operator-(const Real &a) { return {-a.value, a.error, a.precision}; }

// Rounding down is off by less than 1, and what is left out below by less than 1 / BASE.
static const double ROUNDING = 1 + 1e-8;

// a b / BASE^limbs, off by at most ROUNDING. If b is short, the last digits of a can't matter.
static BigInt product_without(int limbs, const BigInt &a, const BigInt &b, Limits &limits) {
    if (a.a.size() < b.a.size()) return product_without(limbs, b, a, limits);
    const int unused = max(0, limbs - 1 - (int)b.a.size());
    return multiply(unused ? a.shift(-unused) : a, b, limits).shift(unused - limbs);
}

BigInt quotient(const BigInt &a, const BigInt &b, int limbs, Limits &limits) {
    const int length = max(0, (int)a.a.size() + limbs - (int)b.a.size() + 1);  // of the result, at most
    const int unused = max(0, (int)b.a.size() - length - 2);
    const ll kept = (ll)b.a.size() - unused;
    limits.tick(4 * (1 + length + kept) + min((ll)length, kept) * max((ll)length, kept) / 64);
    return a.shift(limbs - unused) / (unused ? b.shift(-unused) : b);
}

static int zeros_at_end(const BigInt &value) {
    int zeros = 0;
    while (zeros < (int)value.a.size() && value.a[zeros] == 0) zeros++;
    return zeros;
}

// The size can be infinity, but an exact number stays exact.
static double error_times(double error, const Real &x) { return error == 0 ? 0 : error * x.size(); }

// a b - a' b' = a (b - b') + (a - a') b'
Real operator*(const Real &a, const Real &b) {
    if (optional<ll> n = b.whole(); n && BigInt::is_short(*n)) return a * *n;
    if (optional<ll> n = a.whole(); n && BigInt::is_short(*n)) return b * *n;
    // whole numbers and other short ones have zeros at the end
    if (const int zeros_a = zeros_at_end(a.value), zeros_b = zeros_at_end(b.value); zeros_a + zeros_b >= a.precision.limbs) {
        const BigInt product = multiply(a.value.shift(-zeros_a), b.value.shift(-zeros_b), *a.precision.limits);
        return {product.shift(zeros_a + zeros_b - a.precision.limbs), error_times(b.error, a) + error_times(a.error, b),
                a.precision};
    }
    const double error = (error_times(b.error, a) + error_times(a.error, b)) * UP + ROUNDING;
    return {product_without(a.precision.limbs, a.value, b.value, *a.precision.limits), error, a.precision};
}

// a / b - a' / b' = ((a - a') + (a' / b') (b' - b)) / b
Real operator/(const Real &a, const Real &b) {
    if (optional<ll> n = b.whole(); n && *n != 0 && BigInt::is_short(*n)) return a / *n;
    const double least = b.least_size();
    if (!(least > 0)) return {BigInt(), INFINITY, a.precision};
    const double from_b = error_times(b.error, a) / least;
    const double error = (a.error + from_b) / least * UP + ROUNDING;
    const int zeros = min(a.precision.limbs, zeros_at_end(b.value));  // as in 1 / 2^70, where both sides end with them
    return {quotient(a.value, zeros ? b.value.shift(-zeros) : b.value, a.precision.limbs - zeros, *a.precision.limits), error,
            a.precision};
}

Real operator*(const Real &a, ll b) {
    a.precision.limits->tick(1 + (ll)a.value.a.size());
    return {a.value * b, a.error * fabs((double)b) * UP, a.precision};
}

Real operator/(const Real &a, ll b) {
    a.precision.limits->tick(1 + (ll)a.value.a.size());
    BigInt quotient = a.value / b;
    const bool exact = a.error == 0 && quotient * b == a.value;  // such as 1 / 8
    return {std::move(quotient), exact ? 0 : a.error / fabs((double)b) * UP + 1, a.precision};
}

Real power(const Real &a, ll exponent) {
    Real result(1, a.precision), square = a;
    for (; exponent > 0; exponent /= 2) {
        if (exponent % 2) result = result * square;
        if (exponent > 1) square = square * square;
    }
    return result;
}

// a times 10^exponent, rounded to another precision
static Real scale(const BigInt &a, ll exponent, const Precision &precision) {
    ll limbs = exponent / BigInt::BASE_DIGITS, rest = exponent % BigInt::BASE_DIGITS;
    if (rest < 0) rest += BigInt::BASE_DIGITS, limbs--;
    return {(a * (ll)pow(10, (double)rest)).shift((int)limbs), limbs < 0 ? 1.0 : 0.0, precision};
}

// 1 / a^(1/k) for 1 <= a < 10^k, with Newton's method. It needs no division, and each step doubles the number of right
// digits, so it starts with half of the places.
//
// If y is close and e = 1 - a y^k, the result is y (1 - e)^(-1/k). That is y (1 + e / k), off by less than 2 y e^2 for
// |e| < 1/2.
//
// The rounding of y^k is multiplied by a, so e is always wrong in its last k digits. That has to be less than half of the
// places, or this never ends.
static Real inverse_root(const Real &a, ll k) {
    const Precision &precision = a.precision;
    const int half = precision.limbs / 2 + (int)k / BigInt::BASE_DIGITS + 2;  // a y^k needs k more digits than y
    Real y(0, precision);
    if (half >= precision.limbs) {
        const double log = log10_abs(a.value) - (double)precision.places();
        y = Real((ll)(1e9 * pow(10, -log / (double)k)), precision).shifted(-1);
    }
    else y = inverse_root(a.to({half, precision.limits}), k).to(precision);
    const Real one(1, precision);
    while (true) {
        y.error = 0;  // any y near the result is fine to start from
        const Real e = one - power(y, k) * a;
        y = y + y * e / k;
        // Is e^2 below 1 / 10^places?
        if (2 * (int)e.value.a.size() <= precision.limbs) return {y.value, y.error + 3, precision};
    }
}

// The slope of the root is root / (k a), and it is steepest at the lower end.
Real root(const Real &a, ll k) {  // 10^k has to fit in a double, for the errors
    const Precision &precision = a.precision;
    if (k == 1 || (a.value.is_zero() && a.error == 0)) return a;
    if (a.value.sign < 0 && a.least_size() > 0) throw EvalError(Failure::Internal, "the root of a negative number");
    double error = 0;
    if (a.error > 0) {
        const double least = a.least_size();
        if (!(least > 0)) return {BigInt(), INFINITY, precision};
        error = a.error * pow(least, 1 / (double)k - 1) / (double)k * UP;
    }
    // a = b 10^(k shift) with 1 <= b < 10^k, so its root is that of b times 10^shift
    const ll digits = a.value.size() - 1 - precision.places();
    const ll shift = digits >= 0 ? digits / k : -((-digits + k - 1) / k);
    const Precision inner = precision.more(max(max(shift, -precision.places()) + k + BigInt::BASE_DIGITS,
                                               2 * (k + 3 * BigInt::BASE_DIGITS) - precision.places()));
    const Real b = scale(a.value, inner.places() - precision.places() - k * shift, inner);
    const Real result = b * power(inverse_root(b, k), k - 1);
    const Real scaled = scale(result.value, precision.places() - inner.places() + shift, precision);
    return {scaled.value, error + result.error * pow(10.0, (double)(precision.places() - inner.places() + shift)) * UP + 1,
            precision};
}

// How often to halve x before its series: with p places, that and the terms of the series together take about
// 4 sqrt(p) multiplications.
static int halvings_for(const Real &x) {
    return (int)(1.8 * sqrt((double)x.precision.places())) + max(0, (int)log2(x.size()) + 1);
}

// x / 2^count, with more places
static Real halve(const Real &x, int count, const Precision &precision) {
    // both factors of the error at once, because the first alone can be larger than any double
    const int limbs = precision.limbs - x.precision.limbs;
    const double factor = pow(10.0, (double)limbs * BigInt::BASE_DIGITS - count * log10(2.0));
    const double error = x.error == 0 ? 0 : x.error * factor * UP;
    return {x.value.shift(limbs) / big_pow(2, count, *precision.limits), error + 1, precision};
}

// If an error is near the largest double, the last 20 limbs contain nothing else. Without them, it is far smaller.
static void keep_error_finite(Real &x) {
    const int fewer = x.precision.limbs - 20;
    if (x.error > 1e200 && fewer > 20) x = x.to({fewer, x.precision.limits});
}

// e^x = (e^(x / 2^h))^(2^h). Each squaring doubles the error.
Real exp(const Real &x) {
    if (!(x.size() < 1e6)) throw EvalError(Failure::TooLarge, "a number got far too large");
    const int halvings = halvings_for(x);
    const Precision inner = x.precision.more((ll)(0.302 * halvings + 0.44 * x.size()) + 10);
    const Real small = halve(x, halvings, inner);
    Real term(1, inner), sum = term;
    for (ll k = 1; !term.value.is_zero(); k++) {
        term = term * small / k;
        sum = sum + term;
    }
    sum.error += 2 * term.error;  // for the rest of the series, as each term is less than half of the one before
    for (int i = 0; i < halvings; i++) {
        sum = sum * sum;
        keep_error_finite(sum);
    }
    return sum.to(x.precision);
}

// With u(x) = 1 - cos(x) = x^2 / 2! - x^4 / 4! + ..., u(2x) = 2 u(x) (2 - u(x)). So each doubling makes the error about 4
// times as large.
Real cos(const Real &x) {
    if (!(x.size() < 1e6)) throw EvalError(Failure::TooLarge, "a number got far too large");
    const int halvings = halvings_for(x);
    const Precision inner = x.precision.more((ll)(0.603 * halvings) + 10);
    const Real small = halve(x, halvings, inner), square = small * small;
    Real term = square / 2, u = term;
    for (ll k = 3; !term.value.is_zero(); k += 2) {
        term = -(term * square) / (k * (k + 1));
        u = u + term;
    }
    u.error += 2 * term.error;  // as in exp
    for (int i = 0; i < halvings; i++) {
        u = u * (Real(2, u.precision) - u) * 2;
        keep_error_finite(u);
    }
    return (Real(1, u.precision) - u).to(x.precision);
}

// base^exponent, without a check of the length like in multiply
static BigInt long_power(ll base, ll exponent, Limits &limits) {
    if (exponent == 0) return 1;
    const BigInt half = long_power(base, exponent / 2, limits), square = multiply(half, half, limits);
    return exponent % 2 ? square * base : square;
}

// A whole number that is at least x
BigInt rounded_up(double x) {
    int limbs = 0;
    for (; x >= 1e17; limbs++) x = x / (double)BigInt::BASE * UP;
    return BigInt((ll)ceil(x)).shift(limbs);
}

vector<Num> continued_fraction(const BigInt &a, const BigInt &b, Limits &limits) { return euclid_quotients(a, b, SIZE_MAX, limits); }
ll continued_fraction_length(const BigInt &a, const BigInt &b, Limits &limits) { return euclid_length(a, b, limits); }

// The numbers whose continued fractions start with the same terms have no others between them. So if both ends of an
// interval start with the same terms, all numbers in it do.
vector<Num> continued_fraction(const Real &x, size_t most) {
    if (!(x.error < 1e290)) return {};
    Limits &limits = *x.precision.limits;
    const BigInt one = BigInt(1).shift(x.precision.limbs), error = rounded_up(x.error);
    vector<Num> low = euclid_quotients(x.value - error, one, most, limits);
    const vector<Num> high = euclid_quotients(x.value + error, one, most, limits);
    size_t same = 0;
    while (same < min({low.size(), high.size(), most}) && low[same] == high[same]) same++;
    low.resize(same);
    return low;
}

optional<BigInt> digits_up_to(const Real &x, ll base, ll places) {
    if (!(x.error < 1e290)) return nullopt;
    Limits &limits = *x.precision.limits;
    BigInt value = x.value, error = rounded_up(x.error);
    if (places > 0 && base == 10) {  // only moves the digits
        const ll factor = (ll)pow(10, (double)(places % BigInt::BASE_DIGITS));
        const int limbs = (int)(places / BigInt::BASE_DIGITS);
        value = (value * factor).shift(limbs);
        error = (error * factor).shift(limbs);
    }
    else if (places > 0) {
        const BigInt factor = long_power(base, places, limits);
        value = multiply(value, factor, limits);
        error = multiply(error, factor, limits);
    }
    const BigInt one = BigInt(1).shift(x.precision.limbs), whole = value.shift(-x.precision.limbs);
    const BigInt rest = value - whole.shift(x.precision.limbs);
    if (!error.is_zero() && (rest < error || rest + error >= one)) return nullopt;  // the floor could be another number
    return places < 0 ? whole / long_power(base, -places, limits) : whole;
}
