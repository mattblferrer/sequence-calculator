// Terms of an infinite sum as power series in 1/k, see expansion.hpp.

#include "native/expansion.hpp"

#include <cmath>
#include <numeric>

#include "native/constants.hpp"
#include "native/terms.hpp"

static const double UP = 1 + 1e-9;

static bool is_zero(const Real &x) { return x.value.is_zero() && x.error == 0; }

// x + a b, where many are 0
static void add_product(Real &x, const Real &a, const Real &b) {
    if (!is_zero(a) && !is_zero(b)) x = x + a * b;
}

// Another one for the same k. If it starts with zeros, they are left out, so that d0 isn't 0.
Expansion Expansion::like(int order, vector<Real> known, double rest) const {
    size_t zeros = 0;
    while (zeros + 1 < known.size() && is_zero(known[zeros])) zeros++;
    known.erase(known.begin(), known.begin() + (ll)zeros);
    order += (int)zeros;
    Expansion f;
    f.order = order, f.known = std::move(known), f.rest = rest, f.m = m, f.parity = parity;
    if (f.known.empty() || !(rest < 1e100)) throw Unsuited();
    return f;
}

Expansion Expansion::index(ll m, int length, int parity, const Precision &precision) {
    Expansion f;
    f.order = -1, f.m = m, f.parity = parity;
    f.known.assign(length, Real(0, precision));
    f.known[0] = Real(m, precision);
    return f;
}

vector<double> Expansion::sizes() const {
    vector<double> result;
    for (const Real &d : known) result.push_back(is_zero(d) ? 0 : d.size());
    return result;
}

double Expansion::size(size_t from) const {
    const vector<double> each = sizes();
    return accumulate(each.begin() + (ll)min(from, each.size()), each.end(), rest) * UP;
}

Expansion Expansion::without_first() const {
    Expansion g = *this;
    g.known[0] = Real(0, known[0].precision);
    return g;
}

// What is left for the unknown ones, if all sizes add up to at most "total" and the known ones could be as large as these
static double left_of(double total, const vector<double> &sizes) {
    return max(0.0, total - accumulate(sizes.begin(), sizes.end(), 0.0)) + total * 1e-9;
}

// The d of a constant
static vector<Real> only_first(const Real &first, size_t length) {
    vector<Real> known(length, Real(0, first.precision));
    known[0] = first;
    return known;
}

Expansion operator+(const Expansion &a, const Expansion &b) {
    if (a.constant && b.constant) return *a.constant + *b.constant;
    if (a.constant) return b + a;
    if (b.constant) {
        if (is_zero(*b.constant)) return a;
        return a + a.like(0, only_first(*b.constant, a.known.size() + (size_t)max(0, a.order)), 0);
    }
    if (a.order > b.order) return b + a;
    const size_t shift = (size_t)(b.order - a.order), length = min(a.known.size(), b.known.size() + shift);
    vector<Real> known(a.known.begin(), a.known.begin() + (ll)length);
    for (size_t i = shift; i < length; i++) known[i] = known[i] + b.known[i - shift];
    double rest = a.rest + b.rest;
    const vector<double> sizes_a = a.sizes(), sizes_b = b.sizes();
    for (size_t i = length; i < sizes_a.size(); i++) rest += sizes_a[i];
    for (size_t i = length > shift ? length - shift : 0; i < sizes_b.size(); i++) rest += sizes_b[i];
    return a.like(a.order, std::move(known), rest * UP);
}

Expansion operator-(const Expansion &a) {
    if (a.constant) return -*a.constant;
    Expansion result = a;
    for (Real &d : result.known) d = -d;
    return result;
}

Expansion operator-(const Expansion &a, const Expansion &b) { return a + -b; }

Expansion operator*(const Expansion &a, const Expansion &b) {
    if (a.constant && b.constant) return *a.constant * *b.constant;
    if (a.constant) return b * a;
    if (b.constant) {
        if (is_zero(*b.constant)) return Real(0, b.constant->precision);
        Expansion result = a;
        for (Real &d : result.known)
            if (!is_zero(d)) d = d * *b.constant;
        result.rest = a.rest * b.constant->size() * UP;
        return result;
    }
    const size_t length = min(a.known.size(), b.known.size());
    vector<Real> known(length, Real(0, a.known[0].precision));
    const vector<double> sizes_a = a.sizes(), sizes_b = b.sizes();
    double rest = a.rest * b.size() + a.size() * b.rest;
    for (size_t i = 0; i < sizes_a.size(); i++) {
        for (size_t j = 0; sizes_a[i] > 0 && j < sizes_b.size(); j++) {
            if (i + j < length) add_product(known[i + j], a.known[i], b.known[j]);
            else rest += sizes_a[i] * sizes_b[j];
        }
    }
    return a.like(a.order + b.order, std::move(known), rest * UP);
}

Expansion operator/(const Expansion &a, const Expansion &b) {
    if (b.constant) {
        const Real inverse = Real(1, b.constant->precision) / *b.constant;
        return a.constant ? Expansion(*a.constant / *b.constant) : a * Expansion(inverse);
    }
    // 1 / (d0 (1 + g)) = (1 - g + g^2 - ...) / d0
    if (!(b.known[0].least_size() > 0)) throw Unsuited();
    const Real inverse = Real(1, b.known[0].precision) / b.known[0];
    const Expansion g = b.like(0, b.known, b.rest).without_first() * Expansion(inverse);
    const double size = g.size();
    if (!(size < 1 - 1e-6)) throw Unsuited();
    vector<Real> known = only_first(inverse, b.known.size());
    vector<double> sizes_g = g.sizes(), sizes(known.size(), 1);
    for (size_t n = 1; n < known.size(); n++) {
        sizes[n] = 0;
        for (size_t i = 1; i <= n; i++) {
            if (sizes_g[i] == 0) continue;
            add_product(known[n], -g.known[i], known[n - i]);
            sizes[n] += sizes_g[i] * sizes[n - i];
        }
    }
    return a * b.like(-b.order, std::move(known), left_of(1 / (1 - size), sizes) * inverse.size() * UP);
}

// exp(g), log(1+g), arctan(g), sin(g) or cos(g), for a g of order 0 where d0 is 0. Each comes from its derivative, such as
// D(f) = D(g) f for exp, with D(f) = 1 d1 (m/k) + 2 d2 (m/k)^2 + ...
Expansion of_small(const Expansion &g, const string &name) {
    const size_t length = g.known.size();
    const double size = g.size();
    const Precision &precision = g.known[0].precision;
    if (!(size < (name == "log" || name == "arctan" ? 1 - 1e-6 : 200))) throw Unsuited();
    const vector<double> sizes_g = g.sizes();
    // f for exp, cos and 1/(1+g), and "other" for the sine
    const bool circle = name == "sin" || name == "cos";
    vector<Real> f = only_first(Real(1, precision), length), other(length, Real(0, precision));
    vector<double> sizes_f(length, 0), sizes_other(length, 0);
    sizes_f[0] = 1;
    if (name == "log" || name == "arctan") {  // D(f) = D(g) h, where h = 1 / (1 + g) or 1 / (1 + g^2)
        const Expansion below = name == "log" ? g : g * g;
        const vector<double> sizes_below = below.sizes();
        vector<Real> &h = other;
        vector<double> &sizes_h = sizes_other;
        h[0] = Real(1, precision), sizes_h[0] = 1;
        f[0] = Real(0, precision), sizes_f[0] = 0;
        const size_t shift = (size_t)below.order;  // the first d of g * g can be 0
        for (size_t n = 1; n < length; n++) {
            for (size_t i = 1; i <= n; i++) {
                if (i >= shift && i - shift < sizes_below.size() && sizes_below[i - shift] > 0) {
                    add_product(h[n], -below.known[i - shift], h[n - i]);
                    sizes_h[n] += sizes_below[i - shift] * sizes_h[n - i];
                }
                if (sizes_g[i] == 0) continue;
                add_product(f[n], g.known[i] * (ll)i, h[n - i]);
                sizes_f[n] += sizes_g[i] * (double)i * sizes_h[n - i];
            }
            f[n] = f[n] / (ll)n, sizes_f[n] /= (double)n;
        }
        // -log(1 - g) and artanh(g) are the same with only +
        return g.like(0, std::move(f), left_of(name == "log" ? -log(1 - size) : atanh(size), sizes_f));
    }
    for (size_t n = 1; n < length; n++) {
        for (size_t i = 1; i <= n; i++) {
            if (sizes_g[i] == 0) continue;
            const Real slope = g.known[i] * (ll)i;
            const double slope_size = sizes_g[i] * (double)i;
            if (circle) {  // D(cos g) = -D(g) sin g, D(sin g) = D(g) cos g
                add_product(f[n], -slope, other[n - i]);
                add_product(other[n], slope, f[n - i]);
                sizes_f[n] += slope_size * sizes_other[n - i];
                sizes_other[n] += slope_size * sizes_f[n - i];
            }
            else {
                add_product(f[n], slope, f[n - i]);
                sizes_f[n] += slope_size * sizes_f[n - i];
            }
        }
        f[n] = f[n] / (ll)n, other[n] = other[n] / (ll)n;
        sizes_f[n] /= (double)n, sizes_other[n] /= (double)n;
    }
    if (name == "exp") return g.like(0, std::move(f), left_of(exp(size), sizes_f));
    if (name == "cos") return g.like(0, std::move(f), left_of(cosh(size), sizes_f));
    return g.like(0, std::move(other), left_of(sinh(size), sizes_other));
}

// With order 0, for functions that need a value at infinity. For a higher order that is 0.
Expansion from_order_0(const Expansion &x) {
    if (x.order < 0) throw Unsuited();
    Expansion f = x;
    f.known.insert(f.known.begin(), (size_t)x.order, Real(0, x.known[0].precision));
    f.order = 0;
    return f;
}

Expansion exp_of(const Expansion &x) {
    if (x.constant) return exp(*x.constant);
    const Expansion f = from_order_0(x);
    const Expansion result = of_small(f.without_first(), "exp");
    return is_zero(f.known[0]) ? result : result * Expansion(exp(f.known[0]));
}

Expansion log_of(const Expansion &x) {
    if (x.order != 0 || !(x.known[0].least_size() > 0) || x.known[0].value.sign < 0) throw Unsuited();
    const Real &first = x.known[0];
    const Expansion logarithm = of_small(x.without_first() / Expansion(first), "log");
    return first.whole() == 1 ? logarithm : logarithm + Expansion(function_at("log", first));
}

Expansion root(const Expansion &x, ll k) {
    if (x.order % k != 0 || !(x.known[0].least_size() > 0) || x.known[0].value.sign < 0) throw Unsuited();
    Expansion shape = x;
    shape.order = 0;
    const Expansion one_k(Real(1, x.known[0].precision) / k), first(x.known[0]);
    Expansion result = exp_of(log_of(shape / first) * one_k) * Expansion(root(x.known[0], k));
    result.order += x.order / (int)k;
    return result;
}

// (-1)^(a k + b), where all k are even or all are odd
Expansion sign_of(const Expansion &exponent, const Precision &precision) {
    if (exponent.parity < 0 || exponent.rest > 0 || exponent.order != -1) throw Unsuited();
    ll a = 0, b = 0;
    for (size_t i = 0; i < exponent.known.size(); i++) {
        const optional<ll> d = exponent.known[i].whole();
        if (!d || (i > 1 && *d != 0) || (i == 0 && *d % exponent.m != 0)) throw Unsuited();
        if (i == 0) a = *d / exponent.m;
        if (i == 1) b = *d;
    }
    return Real((a * exponent.parity + b) % 2 == 0 ? 1 : -1, precision);
}

Expansion power(const Expansion &x, const Expansion &exponent) {
    if (!exponent.constant) {
        const Precision &precision = exponent.known[0].precision;
        if (x.constant && x.constant->whole() == -1) return sign_of(exponent, precision);
        if (!x.constant) return exp_of(exponent * log_of(x));
        if (!(x.constant->least_size() > 0) || x.constant->value.sign < 0) throw Unsuited();
        return exp_of(exponent * Expansion(function_at("log", *x.constant)));
    }
    const Real &y = *exponent.constant;
    const Expansion one(Real(1, y.precision));
    if (const optional<ll> n = y.whole()) {
        if (abs(*n) > 1000) throw Unsuited();
        Expansion result = one, square = x;
        for (ll left = abs(*n); left > 0; left /= 2) {
            if (left % 2) result = result * square;
            if (left > 1) square = square * square;
        }
        return *n < 0 ? one / result : result;
    }
    const optional<ll> order = (y * (ll)x.order).whole();
    if (!order || !(x.known[0].least_size() > 0) || x.known[0].value.sign < 0) throw Unsuited();
    Expansion shape = x;
    shape.order = 0;
    Expansion result = exp_of(log_of(shape) * exponent);
    result.order += (int)*order;
    return result;
}

Expansion call(const string &name, const Expansion &x) {
    const Real one_number(1, x.known[0].precision);
    const Expansion one(one_number);
    auto half = [&](const Expansion &f) { return f * Expansion(one_number / 2); };
    if (name == "sqrt") return root(x, 2);
    if (name == "cbrt") return root(x, 3);
    if (name == "log") return log_of(x);
    if (name == "exp") return exp_of(x);
    if (name == "sinh") return half(exp_of(x) - exp_of(-x));
    if (name == "cosh") return half(exp_of(x) + exp_of(-x));
    if (name == "tanh") return (exp_of(x) - exp_of(-x)) / (exp_of(x) + exp_of(-x));
    if (name == "arcsinh") return log_of(x + root(x * x + one, 2));
    if (name == "arctanh") return half(log_of((one + x) / (one - x)));
    if (name == "arcsin") return call("arctan", x / root(one - x * x, 2));
    const Expansion right_angle(function_at("arctan", one_number) * 2);
    if (name == "arccos") return right_angle - call("arcsin", x);
    if (name == "arctan" && x.order < 0) {  // pi/2 - arctan(1/x), or -pi/2 - arctan(1/x) for a negative x
        const Expansion rest = call(name, one / x);
        return x.known[0].value.sign < 0 ? -right_angle - rest : right_angle - rest;
    }
    if (name != "sin" && name != "cos" && name != "tan" && name != "arctan") throw Unsuited();

    const Expansion f = from_order_0(x), g = f.without_first();
    if (name == "tan") return call("sin", x) / call("cos", x);
    const Real &c = f.known[0];
    if (is_zero(c)) return of_small(g, name);
    const Expansion constant(c);
    if (name == "arctan") {  // arctan(c + g) = arctan(c) + arctan(g / (1 + c (c + g)))
        return Expansion(function_at(name, c)) + call(name, g / (one + constant * f));
    }
    const Expansion sin_c(function_at("sin", c)), cos_c(function_at("cos", c)), sin_g = of_small(g, "sin"), cos_g = of_small(g, "cos");
    return name == "sin" ? sin_c * cos_g + cos_c * sin_g : cos_c * cos_g - sin_c * sin_g;
}

// ---- the rest of a sum ----
//
// With x = a / step, the Euler-Maclaurin formula says for s >= 2 that (m/a)^s + (m/(a + step))^s + ... is
//   (m/a)^s (x / (s - 1) + 1/2 + the sum of s (s + 1) ... (s + 2i - 2) B(2i) / (2i)! / x^(2i - 1) for i = 1, 2, ...)
// It can stop at any i, and is off by less than the next one, because all derivatives of 1/x^s have alternating signs.
// Graham, Knuth and Patashnik, "Concrete Mathematics", section 9.5.

// log2 of the size of that for i, times the largest d
static double log2_of_part(double s, double i, double x, double log2_ratio, double log2_size) {
    return log2_size - s * log2_ratio + (lgamma(s + 2 * i - 1) - lgamma(s)) / log(2) - (2 * i - 1) * log2(x) + 1.8 -
           2 * i * log2(2 * M_PI);
}

size_t bernoulli_needed(const Expansion &f, ll a, ll step) {
    if (f.constant) return 1;
    const double x = (double)a / (double)step, log2_ratio = log2((double)a / (double)f.m), log2_size = log2(f.size() + 1);
    const double limit = -(double)f.known[0].precision.places() * log2(10);
    size_t i = 1;
    for (size_t n = 0; n < f.known.size(); n++) {
        const double s = max(2.0, f.order + (double)n);
        while (log2_of_part(s, (double)i, x, log2_ratio, log2_size) > limit) {
            i++;
            if (s + 2 * (double)i > 2 * M_PI * x) throw Unsuited();  // from here on, the parts grow again
        }
    }
    return i;
}

Tail tail_of_sum(const Expansion &f, ll a, ll step, const vector<Real> &bernoulli) {
    if (f.constant) {
        if (!is_zero(*f.constant)) throw Unsuited();
        return {Real(0, f.constant->precision), Real(0, f.constant->precision)};
    }
    const Precision &precision = f.known[0].precision;
    const double x = (double)a / (double)step, log2_ratio = log2((double)a / (double)f.m), log2_size = log2(f.size() + 1);
    const double limit = -(double)precision.places() * log2(10);
    Real sum(0, precision), leading(0, precision), ratio(1, precision);  // ratio is (m/a)^s
    ll last_s = 0;
    for (size_t n = 0; n < f.known.size(); n++) {
        const Real &d = f.known[n];
        const ll s = f.order + (ll)n;
        if (is_zero(d)) continue;
        if (s <= 1) {
            if (s == 1) leading = d * f.m;
            // It converges, so the others are 0, and they are only not known exactly.
            else if (d.least_size() > 0) throw EvalError(Failure::Internal, "a sum that doesn't converge");
            continue;
        }
        for (; last_s < s; last_s++) ratio = ratio * f.m / a;
        size_t count = 0;
        while (count < bernoulli.size() && log2_of_part((double)s, (double)count + 1, x, log2_ratio, log2_size) > limit) count++;
        // The factors s (s + 1) ... (s + 2i - 2) / x^(2i - 1) from the last one back, so that each step only multiplies and
        // divides by short numbers
        Real parts(0, precision);
        for (ll i = (ll)count; i >= 1; i--) {
            parts = (parts + bernoulli[(size_t)i - 1]) * ((s + 2 * i - 2) * step) / a;
            if (i > 1) parts = parts * ((s + 2 * i - 3) * step) / a;
        }
        parts = parts + Real(1, precision) * a / (step * (s - 1)) + Real(1, precision) / 2;
        sum = sum + d * ratio * parts;
        sum.error += 1;  // what is left out of the parts
    }
    const double s = f.order + (double)f.known.size();
    if (s < 2) throw Unsuited();
    sum.error += exp2(log2(f.rest + 1e-300) - s * log2_ratio + log2(1 + x / (s - 1)) - limit) * UP;
    return {sum, leading};
}
