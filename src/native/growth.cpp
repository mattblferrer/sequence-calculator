// Bounds for the terms of infinite sums, see growth.hpp. Each rule is a short inequality, in the comment next to it.

#include "native/growth.hpp"

#include <algorithm>
#include <cmath>

static const double LOG2_E = 1 / log(2.0), LOG2_PHI = log2((1 + sqrt(5.0)) / 2);
static const Bound ZERO{-1e15, -1e6, 0};     // instead of log2(0)
static const Bound AT_MOST_ONE{0, 0, 0};  // or at least

// ---- bounds ----

// Without factorials, from (K + j)! / K! >= (K + 1)^j. The other way around there is no such bound.
static optional<Bound> linear(const optional<Bound> &bound, double first, bool upper) {
    if (!bound || (upper ? bound->factorials > 0 : bound->factorials < 0)) return nullopt;
    return Bound{bound->at, bound->slope + bound->factorials * log2(first + 1), 0};
}
static optional<Bound> times(const optional<Bound> &bound, double factor) {
    if (!bound) return nullopt;
    return Bound{bound->at * factor, bound->slope * factor, bound->factorials * factor};
}
static optional<Bound> together(const optional<Bound> &a, const optional<Bound> &b) {  // for a product
    if (!a || !b) return nullopt;
    return Bound{a->at + b->at, a->slope + b->slope, a->factorials + b->factorials};
}
static optional<Bound> raised(optional<Bound> bound, double by) {
    if (bound) bound->at += by;
    return bound;
}
static optional<Bound> of_sum(optional<Bound> a, optional<Bound> b, double first) {  // 2^a + 2^b at most
    if (!a || !b) return nullopt;
    if (a->factorials < b->factorials) a = b->factorials > 0 ? a : linear(a, first, true);
    if (b->factorials < a->factorials) b = a->factorials > 0 ? b : linear(b, first, true);
    return Bound{max(a->at, b->at) + log2(1 + exp2(-fabs(a->at - b->at))), max(a->slope, b->slope),
                 max(a->factorials, b->factorials)};
}
static bool grows_slower(const Bound &a, const Bound &b) {
    return tie(a.factorials, a.slope, a.at) < tie(b.factorials, b.slope, b.at);
}
static optional<Bound> smaller(const optional<Bound> &a, const optional<Bound> &b) {
    return !a ? b : !b ? a : grows_slower(*b, *a) ? b : a;
}
static optional<Bound> larger(const optional<Bound> &a, const optional<Bound> &b) {
    return !a ? b : !b ? a : grows_slower(*a, *b) ? b : a;
}
// Is it below 2^limit for every j?
static bool stays_below(const optional<Bound> &bound, double first, double limit) {
    const optional<Bound> line = linear(bound, first, true);
    return line && line->at <= limit && line->slope <= 0;
}

double log2_of_sum(const optional<Bound> &bound, double first) {
    const optional<Bound> line = linear(bound, first, true);
    if (!line || !(line->slope < -1e-6)) return INFINITY;
    return line->at - log2(1 - exp2(line->slope));
}

// ---- constants, and k ----

Growth::Growth(const Real &constant): constant(constant) {
    sign = constant.least_size() > 0 ? constant.value.sign : 0;
    const optional<ll> whole = constant.whole();
    const double size = constant.size(), value = whole ? (double)*whole : size * constant.value.sign;
    if (constant.value.is_zero() && constant.error == 0) {
        most = ZERO;
        off_one = AT_MOST_ONE;
        low = high = Line{0, 0};
    }
    else if (size < 1e300) {
        most = Bound{max(log2(size), -1000.0), 0, 0};
        off_one = whole == 1 ? ZERO : Bound{log2(fabs(value - 1) + 1e-12 * (size + 1)), 0, 0};
        if (sign != 0) {
            least = Bound{log2(constant.least_size()), 0, 0};
            low = high = Line{value, 0};
        }
    }
}

Growth Growth::index(ll first) {
    Growth k;
    const double start = (double)first;
    k.first = start;
    k.low = k.high = Line{start, 1};
    k.complete();
    return k;
}

// From a line above 0 to a bound for its logarithm: K + s j >= K, and K + s j <= K (1 + s / K)^j
static void use_line(const Line &low, const optional<Line> &high, Growth &f) {
    f.least = larger(f.least, Bound{log2(low.at), 0, 0});
    if (high) f.most = smaller(f.most, Bound{log2(high->at), log2(1 + max(high->slope, 0.0) / high->at), 0});
}

void Growth::complete() {
    auto minus = [](const optional<Line> &line) { return line ? optional<Line>({-line->at, -line->slope}) : nullopt; };
    if (low && low->at > 0 && low->slope >= 0) sign = 1, use_line(*low, high, *this);
    if (high && high->at < 0 && high->slope <= 0) sign = -1, use_line(*minus(high), minus(low), *this);

    // and back: 2^(a + s j) >= 2^a (1 + (2^s - 1) j)
    optional<Line> inner, outer;  // |f| is between them
    if (const optional<Bound> line = linear(least, first, false)) {
        const double size = exp2(min(line->at, 900.0));
        inner = line->slope >= 0 ? Line{size, size * (exp2(min(line->slope, 60.0)) - 1)} : Line{0, 0};
    }
    if (const optional<Bound> line = linear(most, first, true); line && line->slope <= 0 && line->at < 900)
        outer = Line{exp2(line->at), 0};
    const optional<Line> from_below = sign > 0 ? (inner ? inner : Line{0, 0}) : minus(outer);
    const optional<Line> from_above = sign < 0 ? (inner ? minus(inner) : Line{0, 0}) : outer;
    if (!low || (from_below && from_below->slope > low->slope)) low = from_below;
    if (!high || (from_above && from_above->slope < high->slope)) high = from_above;
}

// ---- operators ----

Growth operator-(const Growth &a) {
    if (a.constant) return -*a.constant;
    Growth f = a;
    f.sign = -a.sign;
    f.low = a.high ? optional<Line>({-a.high->at, -a.high->slope}) : nullopt;
    f.high = a.low ? optional<Line>({-a.low->at, -a.low->slope}) : nullopt;
    f.off_one = of_sum(a.most, AT_MOST_ONE, a.first);
    return f;
}

// |a + b| >= |a| - |b| = |a| (1 - |b| / |a|), if |b| / |a| never grows and is below 1
static bool outweighs(const Growth &a, const Growth &b, Growth &sum) {
    const optional<Bound> least = linear(a.least, sum.first, false);
    const optional<Bound> ratio = linear(together(b.most, times(a.least, -1)), sum.first, true);
    if (!least || !ratio || ratio->slope > 0 || ratio->at > -1e-3) return false;
    sum.least = raised(a.least, log2(1 - exp2(ratio->at)));
    sum.sign = a.sign;
    return true;
}

Growth operator+(const Growth &a, const Growth &b) {
    if (a.constant && b.constant) return *a.constant + *b.constant;
    Growth f;
    f.first = max(a.first, b.first);
    if (a.low && b.low) f.low = Line{a.low->at + b.low->at, a.low->slope + b.low->slope};
    if (a.high && b.high) f.high = Line{a.high->at + b.high->at, a.high->slope + b.high->slope};
    f.most = of_sum(a.most, b.most, f.first);
    f.off_one = smaller(of_sum(a.off_one, b.most, f.first), of_sum(b.off_one, a.most, f.first));
    if (a.sign == b.sign && a.sign != 0) f.sign = a.sign, f.least = larger(a.least, b.least);
    else if (!outweighs(a, b, f)) outweighs(b, a, f);
    f.complete();
    return f;
}

static bool is_one(const Growth &a) { return a.constant && a.constant->whole() == 1; }

Growth operator-(const Growth &a, const Growth &b) {
    if (a.constant && b.constant) return *a.constant - *b.constant;
    Growth f = a + -b;
    if (is_one(b)) f.most = smaller(f.most, a.off_one);
    if (is_one(a)) f.most = smaller(f.most, b.off_one);
    f.complete();
    return f;
}

Growth operator*(const Growth &a, const Growth &b) {
    if (a.constant && b.constant) return *a.constant * *b.constant;
    if (a.constant) return b * a;
    if (a.sign < 0) return -(-a * b);  // so the lines below are only for positive ones
    if (b.sign < 0 && !b.constant) return -(a * -b);
    Growth f;
    f.first = max(a.first, b.first);
    f.sign = a.sign * b.sign;
    f.least = together(a.least, b.least);
    f.most = together(a.most, b.most);
    f.off_one = of_sum(together(a.off_one, b.most), b.off_one, f.first);  // a b - 1 = (a - 1) b + (b - 1)
    if (b.constant && b.low) {
        const double factor = b.low->at;
        const optional<Line> &below = factor < 0 ? a.high : a.low, &above = factor < 0 ? a.low : a.high;
        if (below) f.low = Line{below->at * factor, below->slope * factor};
        if (above) f.high = Line{above->at * factor, above->slope * factor};
    }
    else if (a.low && b.low && min({a.low->at, a.low->slope, b.low->at, b.low->slope}) >= 0)  // without the part with j^2
        f.low = Line{a.low->at * b.low->at, a.low->at * b.low->slope + a.low->slope * b.low->at};
    f.complete();
    return f;
}

Growth operator/(const Growth &a, const Growth &b) {
    if (a.constant && b.constant) return *a.constant / *b.constant;
    if (b.constant) return a * Growth(Real(1, b.constant->precision) / *b.constant);
    Growth inverse;
    inverse.first = b.first;
    inverse.sign = b.sign;
    inverse.least = times(b.most, -1);
    inverse.most = times(b.least, -1);
    inverse.off_one = together(b.off_one, inverse.most);  // 1 / b - 1 = (1 - b) / b
    inverse.complete();
    return a * inverse;
}

Growth root(const Growth &x, ll k) {
    if (x.constant) return root(*x.constant, k);
    Growth f;
    f.first = x.first;
    f.sign = 1;
    f.least = times(x.least, 1 / (double)k);
    f.most = times(x.most, 1 / (double)k);
    f.off_one = x.off_one;  // a root is closer to 1
    f.complete();
    return f;
}

// 2^exponent, where sign says how the lines for the exponent are multiplied
static void use_exponent(const Growth &exponent, double factor, Growth &f) {
    const optional<Line> &below = factor < 0 ? exponent.high : exponent.low, &above = factor < 0 ? exponent.low : exponent.high;
    if (below) f.least = Bound{below->at * factor, below->slope * factor, 0};
    if (above) f.most = Bound{above->at * factor, above->slope * factor, 0};
}

// |e^x - 1| <= 2 |x| for |x| <= 1
static optional<Bound> exp_off_one(const optional<Bound> &x, double first) {
    return stays_below(x, first, 0) ? raised(x, 1) : nullopt;
}
// |log(x)| <= 2 |x - 1| for |x - 1| <= 1/2
static optional<Bound> log_near_one(const Growth &x) {
    return stays_below(x.off_one, x.first, -1) ? raised(x.off_one, 1) : nullopt;
}

static bool is_index(const Growth &x) {
    auto fits = [&x](const optional<Line> &line) { return line && line->at == x.first && line->slope == 1; };
    return fits(x.low) && fits(x.high);
}

Growth power(const Growth &x, const Growth &exponent) {
    Growth f;
    f.first = max(x.first, exponent.first);
    f.sign = x.sign > 0;
    if (exponent.constant && exponent.low) {
        const double n = exponent.low->at;
        f.least = times(n < 0 ? x.most : x.least, n);
        f.most = times(n < 0 ? x.least : x.most, n);
        if (n == 1) f.sign = x.sign, f.low = x.low, f.high = x.high;
        if (n > 1 && n == floor(n) && x.low && min(x.low->at, x.low->slope) >= 0)
            f.low = Line{pow(x.low->at, n), n * pow(x.low->at, n - 1) * x.low->slope};
    }
    else if (x.constant && x.low && fabs(x.low->at) == 1) f.least = f.most = Bound{0, 0, 0};  // (-1)^(k*(k+1)/2)
    else if (x.constant && x.low && x.low->at != 0) use_exponent(exponent, log2(fabs(x.low->at)), f);
    else if (exponent.low && min(exponent.low->at, exponent.low->slope) >= 0) {
        const Line &e = *exponent.low;
        const optional<Bound> below = linear(x.least, f.first, false), above = linear(x.most, f.first, true);
        if (below && min(below->at, below->slope) >= 0) f.least = Bound{e.at * below->at, e.at * below->slope + e.slope * below->at, 0};
        if (above && above->at < 0 && above->slope <= 0) f.most = Bound{e.at * above->at, e.slope * above->at, 0};
    }
    if (is_index(x) && is_index(exponent)) {  // (k + 1)^(k + 1) / k^k = (k + 1) (1 + 1 / k)^k, and that power goes up to e
        const double at = f.first * log2(f.first);
        f.least = Bound{at, f.first * log2(1 + 1 / f.first), 1};
        f.most = Bound{at, LOG2_E, 1};
    }
    optional<Bound> logarithm = log_near_one(x);
    if (x.low && x.low->at >= 1 && x.low->slope >= 0) logarithm = smaller(logarithm, x.most);  // log(x) < x
    if (x.constant && x.sign > 0) logarithm = Bound{log2(fabs(log(x.low->at)) + 1e-12), 0, 0};
    f.off_one = exp_off_one(together(logarithm, exponent.most), f.first);
    f.complete();
    return f;
}

// ---- functions ----

// n! for n = low + slope j. The logarithm of Gamma is above its tangents, and its slope at n + 1 is over log(n + 1) - 1 / (n + 1).
// For n = a k + b with a whole a it is also a product: (a (k + 1) + b)! / (a k + b)! has a factors a (k + 1) + b - m.
static Growth factorial(const Growth &n) {
    Growth f;
    f.first = n.first;
    if (!n.low || n.low->at < 0 || n.low->slope < 0) return f;
    f.sign = 1;
    const double start = n.low->at, slope = n.low->slope, at = lgamma(start + 1) * LOG2_E;
    f.least = Bound{at, max(0.0, log(start + 1) - 1 / (start + 1)) * LOG2_E * slope, 0};
    if (n.high && n.high->at == start && n.high->slope == slope && slope == floor(slope) && slope <= 100) {
        Bound least{at, slope > 0 ? slope * log2(slope) : 0, slope}, most = least;
        for (double m = 0; m < slope; m++) {  // each factor is a (K + j) (1 + off / (K + j)), and that is nearest to a K at the start
            const double off = (start - slope * n.first - m) / slope, factor = log2(1 + off / (n.first + 1));
            (factor > 0 ? most : least).slope += factor;
        }
        f.least = least, f.most = most;
    }
    f.complete();
    return f;
}

static Growth shifted(const Growth &x, double by) {
    Growth f = x;
    if (f.low) f.low->at += by;
    if (f.high) f.high->at += by;
    return f;
}

// sigma(n,s) is between n^s and zeta(s) n^s, and harmonic(n,s) between 1 and zeta(s), with zeta(s) < 2 for s >= 2
Growth call(const string &name, const Growth &x, ll s) {
    if (s < 2) return call(name, x);
    Growth f;
    f.first = x.first;
    if (!x.low || x.low->at < 1 || x.low->slope < 0) return f;
    f.sign = 1;
    f.least = name == "sigma" ? times(x.least, (double)s) : AT_MOST_ONE;
    f.most = name == "sigma" ? raised(times(x.most, (double)s), 1) : Bound{1, 0, 0};
    f.complete();
    return f;
}

Growth call(const string &name, const Growth &x) {
    if (name == "sqrt" || name == "cbrt") return root(x, name == "sqrt" ? 2 : 3);
    if (name == "factorial") return factorial(x);
    Growth f;
    f.first = x.first;
    const bool from_one = x.low && x.low->at >= 1 && x.low->slope >= 0;
    if (name == "exp") {
        f.sign = 1;
        use_exponent(x, LOG2_E, f);
        f.off_one = exp_off_one(x.most, x.first);
    }
    else if (name == "log") {
        const optional<Bound> below = linear(x.least, x.first, false), above = linear(x.most, x.first, true);
        if (below) f.low = Line{below->at / LOG2_E, below->slope / LOG2_E};
        if (above) f.high = Line{above->at / LOG2_E, above->slope / LOG2_E};
        f.most = log_near_one(x);
    }
    else if (name == "sin") f.most = smaller(AT_MOST_ONE, x.most);
    else if (name == "cos") f.most = AT_MOST_ONE, f.off_one = raised(times(x.most, 2), -1);  // 1 - cos(x) <= x^2 / 2
    else if (name == "tanh") f.most = smaller(AT_MOST_ONE, x.most), f.sign = x.sign;
    else if (name == "arctan") f.most = smaller(Bound{1, 0, 0}, x.most), f.sign = x.sign;
    else if (name == "arcsinh") f.most = x.most, f.sign = x.sign;
    // these are at most 2 |x| for |x| <= 1/2
    else if ((name == "tan" || name == "arcsin" || name == "arctanh" || name == "sinh") && stays_below(x.most, x.first, -1))
        f.most = raised(x.most, 1), f.sign = x.sign;
    else if ((name == "sinh" || name == "cosh") && from_one) {  // between 0.43 e^x and e^x
        f.sign = 1;
        use_exponent(x, LOG2_E, f);
        f.least = raised(f.least, -1.3);
    }
    else if (name == "Fibonacci" && from_one) {  // phi^(n - 2) <= F(n) <= phi^(n - 1)
        f.sign = 1;
        Growth above;
        use_exponent(shifted(x, -2), LOG2_PHI, f);
        use_exponent(shifted(x, -1), LOG2_PHI, above);
        f.most = above.most;
    }
    else if (name == "Lucas" && from_one) {  // phi^(n - 1) <= L(n) <= phi^(n + 1)
        f.sign = 1;
        Growth above;
        use_exponent(shifted(x, -1), LOG2_PHI, f);
        use_exponent(shifted(x, 1), LOG2_PHI, above);
        f.most = above.most;
    }
    else if ((name == "mu" || name == "lambda") && from_one) f.most = AT_MOST_ONE;
    else if (name == "primepi" && from_one) f.low = Line{0, 0}, f.most = x.most;
    else if ((name == "totient" || name == "tau" || name == "harmonic") && from_one) f.sign = 1, f.least = AT_MOST_ONE, f.most = x.most;  // 1 to n
    else if ((name == "sigma" || name == "prime") && from_one)  // n to n^2 + 1
        f.sign = 1, f.low = x.low, f.least = x.least, f.most = raised(times(x.most, 2), 1);
    else if (name == "zeta" && x.low && x.low->at >= 2 && x.low->slope >= 0) {  // zeta(s) - 1 < 3 / 2^s
        f.sign = 1;
        f.least = AT_MOST_ONE;
        f.most = Bound{1, 0, 0};
        f.off_one = Bound{log2(3.0) - x.low->at, -x.low->slope, 0};
    }
    f.complete();
    return f;
}
