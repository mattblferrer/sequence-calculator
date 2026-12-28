// Real numbers as balls. See reals.hpp.
//
// The functions compute their value at a few more limbs than asked, enough that the error there is far below one unit
// in the last limb asked for. Then they round to the limbs asked for, which adds at most 1, so the radius gets 2 for that.
// The error from the radius of the argument comes on top, from a bound on the derivative.

#include "native/reals.hpp"

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

Reals::Reals(int limbs, Limits &limits): limbs(limbs), one(BigInt(1).shift(limbs)), limits(limits) {
    limits.check_digits(9.0 * limbs);
}

// ---- arithmetic ----

Ball Reals::fraction(const BigInt &top, const BigInt &bottom) const {
    BigInt quotient, rest;
    BigInt::divmod(top.shift(limbs), bottom, quotient, rest);
    return {quotient, rest.is_zero() ? 0 : 1};
}

Ball Reals::plus(const Ball &a, const Ball &b) const { return {a.center + b.center, a.radius + b.radius}; }
Ball Reals::minus(const Ball &a, const Ball &b) const { return {a.center - b.center, a.radius + b.radius}; }
Ball Reals::negative(const Ball &a) const { return {-a.center, a.radius}; }

Ball Reals::times(const Ball &a, const Ball &b) const {
    const BigInt product = big_mul(a.center, b.center, limits), center = product.shift(-limbs);
    if (a.radius.is_zero() && b.radius.is_zero() && center.shift(limbs) == product) return {center, 0};
    // |x y - a b| <= |a| dy + |b| dx + dx dy
    BigInt spread = a.center.abs_val() * b.radius + b.center.abs_val() * a.radius + a.radius * b.radius;
    return {center, spread.shift(-limbs) + BigInt(2)};
}

Ball Reals::divided(const Ball &a, const Ball &b) const {
    const BigInt size = b.center.abs_val();
    if (size <= b.radius) {
        if (b.radius.is_zero()) throw EvalError(Failure::Internal, "the formula divides by 0 here");
        throw NeedsMorePrecision();
    }
    limits.tick(1 + (ll)a.center.a.size() + (ll)size.a.size());
    BigInt quotient, rest;
    BigInt::divmod(a.center.shift(limbs), b.center, quotient, rest);
    if (a.radius.is_zero() && b.radius.is_zero() && rest.is_zero()) return {quotient, 0};
    // |x / y - a / b| <= (|b| dx + |a| dy) / ((|b| - dy) |b|)
    const BigInt spread = a.radius * size + a.center.abs_val() * b.radius;
    return {quotient, spread.shift(limbs) / ((size - b.radius) * size) + BigInt(2)};
}

Ball Reals::power(const Ball &a, ll exponent) const {
    Ball result{one, 0}, base = a;
    for (; exponent > 0; exponent /= 2) {
        if (exponent % 2) result = times(result, base);
        if (exponent > 1) base = times(base, base);
    }
    return result;
}

// ---- functions ----

// how many limbs to add, so that an error of 10^digits units is far below one unit of what is asked for
static int guard_limbs(double digits) { return (int)std::ceil((std::max(digits, 0.0) + 12) / 9) + 1; }

static double log10_of(const BigInt &center, int limbs) {  // log10 |center / one|, or very negative for 0
    return center.is_zero() ? -9.0 * limbs - 1 : log10_abs(center) - 9.0 * limbs;
}

Ball Reals::sqrt(const Ball &x) const {
    const BigInt scaled = x.center.shift(limbs);  // sqrt(x) one = sqrt(x one^2)
    if (x.radius.is_zero()) {
        if (x.center.sign < 0) throw EvalError(Failure::Internal, "the formula takes the square root of a negative number");
        const BigInt root = big_root(scaled, 2, limits);
        return {root, root * root == scaled ? 0 : 1};
    }
    if (x.center <= x.radius) {
        if (x.center + x.radius < BigInt(0))
            throw EvalError(Failure::Internal, "the formula takes the square root of a negative number");
        throw NeedsMorePrecision();
    }
    const BigInt root = big_root(scaled, 2, limits), low = big_root((x.center - x.radius).shift(limbs), 2, limits);
    // |sqrt(x + d) - sqrt(x)| = |d| / (sqrt(x + d) + sqrt(x)) <= |d| / (sqrt(x - |d|) + sqrt(x))
    return {root, x.radius.shift(limbs) / (low + root) + BigInt(2)};
}

Ball Reals::root(const Ball &x, ll m) const {
    if (m < 1 || m > 1000) throw EvalError(Failure::Internal, "the formula takes a root that isn't from 1 to 1000");
    if (m == 1) return x;
    const BigInt scaled = x.center.shift(limbs * (int)(m - 1));  // x^(1/m) one = (x one^m)^(1/m)
    if (x.radius.is_zero()) {
        if (x.center.sign < 0) throw EvalError(Failure::Internal, "the formula takes a root of a negative number");
        const BigInt root = big_root(scaled, m, limits);
        return {root, big_pow(root, m, limits) == scaled ? 0 : 1};
    }
    if (x.center <= x.radius) {
        if (x.center + x.radius < BigInt(0))
            throw EvalError(Failure::Internal, "the formula takes a root of a negative number");
        throw NeedsMorePrecision();
    }
    const BigInt root = big_root(scaled, m, limits);
    const BigInt low = big_root((x.center - x.radius).shift(limbs * (int)(m - 1)), m, limits);
    if (low.is_zero()) throw NeedsMorePrecision();
    // |a^(1/m) - b^(1/m)| = |a - b| / (the sum of a^(i/m) b^((m-1-i)/m)) <= |a - b| / (m low^(m-1)), with low the
    // root of the smallest number in the ball. In units: radius one^(m-1) / (m low^(m-1)).
    const BigInt spread = x.radius.shift(limbs * (int)(m - 1)) / (big_pow(low, m - 1, limits) * m);
    return {root, spread + BigInt(2)};
}

// e^m for m >= 0, with m and the result at w limbs after the point. It halves m s times, so that the series needs few
// terms, and then squares the result s times. Each step errs by at most 1 unit, and squaring doubles the relative
// error, so the relative error is below 2^s (2 terms + s + 8) units.
static BigInt exp_fixed(const BigInt &m, int w, int s, Limits &limits) {
    const BigInt one = BigInt(1).shift(w), y = m / big_pow(2, s, limits);
    BigInt sum = one, term = one;
    for (ll k = 1; !term.is_zero(); k++) {
        term = (term * y).shift(-w) / k;
        sum += term;
        tick_product((ll)y.a.size(), (ll)term.a.size(), limits);
    }
    for (int i = 0; i < s; i++) {
        sum = (sum * sum).shift(-w);
        tick_product((ll)sum.a.size(), (ll)sum.a.size(), limits);
    }
    return sum;
}

// e at w limbs after the point, from the sum of 1 / k!, with divisions by small numbers only. Each errs by less than 1
// unit, and there are fewer than 9 w terms, so e errs by less than 9 w + 2 units.
static BigInt e_fixed(int w, Limits &limits) {
    BigInt sum = BigInt(1).shift(w), term = sum;
    for (ll k = 1; !term.is_zero(); k++) {
        term = term / k;
        sum += term;
        limits.tick(1 + (ll)term.a.size() / 8);
    }
    return sum;
}

// x^exponent for x >= 1 at w limbs, by repeated squaring. All values are at least 1, so each product adds a relative
// error of at most 1 unit, and a squaring doubles the relative error of the base. With a relative error of r units in x,
// the result has less than (exponent + 1) (r + 64) units.
static BigInt power_fixed(const BigInt &x, ll exponent, int w, Limits &limits) {
    BigInt result = BigInt(1).shift(w), base = x;
    for (; exponent > 0; exponent /= 2) {
        if (exponent % 2) result = big_mul(result, base, limits).shift(-w);
        if (exponent > 1) base = big_mul(base, base, limits).shift(-w);
    }
    return result;
}

// e^|x| = e^whole e^rest, with whole = floor(|x|) and 0 <= rest < 1. The series for e^rest needs few terms after 16
// halvings, and e^whole only needs e and a few squarings, which is much faster than the series for large |x|.
Ball Reals::exp(const Ball &x) const {
    if (x.center.is_zero() && x.radius.is_zero()) return {one, 0};
    if (x.radius > one) throw NeedsMorePrecision();
    const double size = log10_of(x.center, limbs);  // log10 |x|
    if (size > 7) throw EvalError(Failure::TooLarge, "a number got far too large");
    const double digits = std::pow(10.0, size) * std::log10(std::exp(1.0));  // of e^|x|
    limits.check_digits(digits + 9.0 * limbs);
    const ll whole = x.center.abs_val().shift(-limbs).to_ll();
    // The relative error of both parts, in units at w limbs: (whole + 1) (9 w + 66) and 2^16 (18 w + 24), see
    // exp_fixed and the functions above, plus 1 for their product. w is less than limbs + (digits + 60) / 9 + 2.
    const double most_w = limbs + (digits + 60) / 9 + 2;
    const double relative = ((double)whole + 1) * (9 * most_w + 66) + 65536.0 * (18 * most_w + 25);
    const int g = guard_limbs(digits + std::log10(relative)), w = limbs + g;
    const BigInt one_w = BigInt(1).shift(w), rest = x.center.abs_val().shift(g) - BigInt(whole) * one_w;
    BigInt value = whole > 0 ? power_fixed(e_fixed(w, limits), whole, w, limits) : one_w;
    if (!rest.is_zero()) value = big_mul(value, exp_fixed(rest, w, 16, limits), limits).shift(-w);
    if (x.center.sign < 0) value = BigInt(1).shift(2 * w) / value;  // e^-|x|, with the same relative error
    const BigInt center = value.shift(-g);
    // |e^(x + d) - e^x| <= e^x (e^|d| - 1) <= 2 e^x |d| for |d| <= 1
    const BigInt spread = ((center.abs_val() + BigInt(2)) * x.radius * 2).shift(-limbs);
    return {center, spread + BigInt(3)};
}

Ball Reals::log(const Ball &x) const {
    if (x.radius.is_zero() && x.center == one) return {0, 0};
    if (x.center <= x.radius) {
        if (x.center + x.radius <= BigInt(0))
            throw EvalError(Failure::Internal, "the formula takes the logarithm of a number that isn't positive");
        throw NeedsMorePrecision();
    }
    // x = 2^k t with t near 1, and log t = 2 artanh(u) = 2 (u + u^3/3 + u^5/5 + ...) with u = (t - 1) / (t + 1)
    const ll k = std::llround(log10_of(x.center, limbs) * std::log2(10.0));
    const int g = guard_limbs(std::log10(std::fabs((double)k) + 1) + std::log10(10.0 * (limbs + 10)) + 1);
    const int w = limbs + g;
    const BigInt one_w = BigInt(1).shift(w);
    BigInt t = x.center.shift(g);
    t = k >= 0 ? t / big_pow(2, k, limits) : t * big_pow(2, -k, limits);
    const BigInt u = (t - one_w).shift(w) / (t + one_w), u_squared = (u * u).shift(-w);
    BigInt sum, power = u;
    for (ll j = 0; !power.is_zero(); j++) {
        sum += power / (2 * j + 1);
        power = (power * u_squared).shift(-w);
        tick_product((ll)power.a.size(), (ll)u_squared.a.size(), limits);
    }
    const BigInt log_2 = log_2_digits(9LL * w + 3, limits) / 1000;
    const BigInt center = (sum * 2 + log_2 * k).shift(-g);
    // |log(x + d) - log(x)| <= |d| / (x - |d|)
    return {center, x.radius.shift(limbs) / (x.center - x.radius) + BigInt(3)};
}

pair<Ball, Ball> Reals::sine_and_cosine(const Ball &x) const {
    if (x.center.is_zero() && x.radius.is_zero()) return {{0, 0}, {one, 0}};
    const double size = log10_of(x.center, limbs);
    if (size > 1000000) throw EvalError(Failure::TooLarge, "a number got far too large");
    const int g = guard_limbs(size + std::log10(10.0 * (limbs + 10)) + 1);
    const int w = limbs + g;
    // t = x - 2 pi turns, with |t| <= pi. The error of 2 pi is below 3 units, so that of t is below 3 |turns| + 1.
    const BigInt two_pi = pi_digits(9LL * w + 3, limits) / 1000 * 2, m = x.center.shift(g);
    const BigInt turns = (m + (m.sign < 0 ? -two_pi : two_pi) / 2) / two_pi, t = m - turns * two_pi;
    const BigInt t_squared = (t * t).shift(-w);
    BigInt sine = t, cosine = BigInt(1).shift(w), sine_term = sine, cosine_term = cosine;
    for (ll j = 1; !sine_term.is_zero() || !cosine_term.is_zero(); j++) {
        cosine_term = -(cosine_term * t_squared).shift(-w) / ((2 * j - 1) * (2 * j));
        sine_term = -(sine_term * t_squared).shift(-w) / ((2 * j) * (2 * j + 1));
        cosine += cosine_term;
        sine += sine_term;
        for (const BigInt *term : {&cosine_term, &sine_term})
            tick_product((ll)term->a.size(), (ll)t_squared.a.size(), limits);
    }
    // both have derivatives of at most 1
    const BigInt radius = x.radius + BigInt(3);
    return {{sine.shift(-g), radius}, {cosine.shift(-g), radius}};
}

Ball Reals::sin(const Ball &x) const { return sine_and_cosine(x).first; }
Ball Reals::cos(const Ball &x) const { return sine_and_cosine(x).second; }

Ball Reals::pi() const { return {pi_digits(9LL * limbs + 3, limits) / 1000, 2}; }
Ball Reals::euler_constant() const { return {euler_constant_digits(9LL * limbs + 3, limits) / 1000, 2}; }

// ---- reading the result ----

static BigInt floor_of(const BigInt &value, int limbs) {
    BigInt whole = value.shift(-limbs);  // toward 0
    if (value.sign < 0 && whole.shift(limbs) != value) whole -= BigInt(1);
    return whole;
}

std::optional<BigInt> Reals::floor(const Ball &x) const {
    BigInt low = floor_of(x.center - x.radius, limbs), high = floor_of(x.center + x.radius, limbs);
    if (low != high) return std::nullopt;
    return low;
}
