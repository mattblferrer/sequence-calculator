// Terms of a sequence from its generating function. See generating_functions.hpp.

#include <climits>
#include <map>
#include <numeric>

#include "native/expressions.hpp"
#include "native/generating_functions.hpp"
#include "native/online_series.hpp"
#include "num/big_math.hpp"

// ---- the functions ----

static const vector<FunctionName> SERIES_FUNCTIONS{
    {"exp(", 'e'},      {"log(", 'l'},    {"sqrt(", 'q'},    {"sin(", 's'},        {"cos(", 'c'},
    {"tan(", 't'},      {"sinh(", 'S'},   {"cosh(", 'C'},    {"tanh(", 'T'},       {"arcsin(", '1'},
    {"arctan(", '2'},   {"arcsinh(", '3'}, {"arctanh(", '4'}, {"lambertw(", 'w'},  {"derivative(", 'd'},
    {"integral(", 'i'}, {"eta(", 'h'},    {"theta(", 'H', ","}, {"euler(", 'E'},   {"reverse(", 'r'},
    {"solve(", '=', "=,", true}, {"compose(", 'o', ","}, {"numerator(", 'U'}, {"denominator(", 'D'},
    {"mod(", 'M', ","}, {"at(", '>', ","},
    {"scaled(", 'W', ","}, {"zero(", 'Z', ",", true}};

// Euler: the product of 1 - y^k is 1 - y - y^2 + y^5 + y^7 - ..., with the exponents k (3k - 1) / 2 for k = 0, 1, -1,
// and so on
template <class F>
static SeriesOf<F> eta_product(const F &f, const SeriesOf<F> &y) {
    size_t degree = 0;
    for (size_t i = 0; i < y.size(); i++) {
        if (y[i] == 0) continue;
        if (degree || i == 0) throw EvalError(Failure::Internal, "eta needs a multiple of a power of x");
        degree = i;
    }
    SeriesOf<F> result(y.size());
    if (y.empty()) return result;
    result[0] = f.one();
    if (!degree) return result;
    for (ll k = 1;; k++) {
        const ll low = k * (3 * k - 1) / 2;
        if (low * (ll)degree >= (ll)y.size()) return result;
        for (ll exponent : {low, low + k}) {
            if (exponent * (ll)degree >= (ll)y.size()) continue;
            const typename F::Number value = f.power(y[degree], exponent);
            result[exponent * degree] = k % 2 ? f.negative(value) : value;
        }
    }
}

// Ramanujan's f(a, b), the sum of a^(n (n + 1) / 2) b^(n (n - 1) / 2) over all whole n, for two multiples of powers of x
template <class F>
static SeriesOf<F> theta(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    const size_t size = min(a.size(), b.size());
    auto degree = [size](const SeriesOf<F> &y) {
        size_t found = 0;
        for (size_t i = 0; i < y.size(); i++) {
            if (y[i] == 0) continue;
            if (found || i == 0) throw EvalError(Failure::Internal, "theta needs multiples of powers of x");
            found = i;
        }
        return found ? (ll)found : (ll)size;  // a power of x beyond the known coefficients
    };
    SeriesOf<F> result(size);
    if (size <= 1) return SeriesOf<F>(size, f.one());
    const ll in_a = degree(a), in_b = degree(b);
    const typename F::Number factor_a = in_a < (ll)size ? a[in_a] : 0, factor_b = in_b < (ll)size ? b[in_b] : 0;
    for (ll n = 0;; n++) {
        bool any = false;
        for (ll m : {n, -n}) {
            const ll up = m * (m + 1) / 2, down = m * (m - 1) / 2, at = up * in_a + down * in_b;
            if (at >= (ll)size || (n == 0 && any)) continue;
            result[at] = f.add(result[at], f.mul(f.power(factor_a, up), f.power(factor_b, down)));
            any = true;
        }
        if (!any) return result;
    }
}

// A000084, series-parallel networks with n unlabeled edges: https://oeis.org/A000084
// Without the last step, in series or in parallel, there are g(n) of them, the same number for both. So S = 2g - x, and
// a network is any multiset of those: 1 + S is the Euler transform of g. (Riordan and Shannon, 1942.)
// With s = 1 + S, n s(n) is the sum of c(k) s(n - k) for k = 1 to n, where c(k) is the sum of d g(d) over the divisors d
// of k. For k = n, that has n g(n) = n s(n) / 2 in it, which goes to the left side.
template <class F>
static SeriesOf<F> networks(const F &f, ll size) {
    SeriesOf<F> s((size_t)size), c((size_t)size);
    s[0] = f.one();
    for (ll n = 1; n < size; n++) {
        // c[n] is so far only from the divisors below n
        const typename F::Number sum = f.add(c[n], f.reversed_products(&c[1], &s[1], (size_t)n - 1));
        f.limits.tick(n);
        s[n] = n == 1 ? f.one() : f.mul(f.mul(sum, f.from(2)), f.inverse(n));
        const typename F::Number part = n == 1 ? f.one() : f.mul(s[n], f.mul(f.from(n), f.inverse(2)));  // n g(n)
        for (ll k = n; k < size; k += n) c[k] = f.add(c[k], part);
    }
    s[0] = 0;
    return s;
}

// ---- calculating ----

static bool is_one_of(char kind, string_view kinds) { return kinds.find(kind) != string_view::npos; }

namespace {
// The terms of the sequences in the text, at their index: 0 before the offset. They are the same for every prime, so
// they are kept.
class OtherSequences {
public:
    const vector<Num> &first(int id, ll count, Limits &limits) {  // at least so many
        vector<Num> &terms = known[id];
        if ((ll)terms.size() >= count) return terms;
        const ll before = limits.work();
        const NativeSequence *native = find_native(id);
        if (!native || native->offset < 0) throw EvalError(Failure::Internal, "a sequence in the formula isn't there");
        terms.resize(max((ll)terms.size(), min(count, native->offset)));
        if (native->list && count > native->offset) {
            terms.resize(native->offset);
            for (const Num &term : native->list(count - 1, limits)) terms.push_back(term);
        }
        while ((ll)terms.size() < count) terms.push_back(compute_native(*native, (ll)terms.size(), limits));
        shared_work += limits.work() - before;
        return terms;
    }
    // probable: how many are needed at most, unless the index grows faster than the exponent of x. Some sequences are slow,
    // so it doesn't calculate far more
    Num term(int id, ll at, ll probable, Limits &limits) {
        if (at < 0) throw EvalError(Failure::Internal, "the formula has a negative index");
        const ll count = known.count(id) ? (ll)known[id].size() : 0;
        return first(id, at < count ? count : max(at + 1, min(2 * count, probable)), limits)[at];
    }

    ll shared_work = 0;  // for the terms, which only the first prime needs

private:
    map<int, vector<Num>> known;
};

// thrown where there is no such slope, as for A(A(x)). The equation is then solved one coefficient after the other.
struct NoSlope {};

// For a Field or a SeveralField
template <class F>
struct Evaluator {
    using Residue = typename F::Number;
    using Series = SeriesOf<F>;
    using OnlineSeries = OnlineSeriesOf<F>;
    using OnlinePart = ::OnlinePart<F>;
    using Linear = LinearOf<F>;

    // A series, and how it changes with the unknown A of the equation around it: replacing A by A + e adds slope * e, for
    // small e. The slope is empty if there is no A in it. This is what Newton's method needs.
    struct Dual {
        Series value, slope = {};
    };

    const F &f;
    ll size;
    OtherSequences &sequences;
    const Series *unknown = nullptr;  // A, as far as it is known
    bool with_slope = false;
    Indices indices = {};        // in sums and products
    bool without_zeros = false;  // count factors that are 0 as 1, to see where a sum ends
    ll stride = 1;               // the series are in y = x^stride. All powers of x are multiples of it then
    ll slope_size = LLONG_MAX;   // how many coefficients of the slopes are needed

    // The last sum or product, for each place in the text, or 1 over it. The next one often only needs one more term, or
    // one less. The last index isn't used if it has no end.
    struct Partial {
        ll first, last;
        Dual result;
    };
    mutable map<pair<const Node *, bool>, Partial> partial = {};  // true: 1 over it

    static constexpr int ZEROS = 16;  // an infinite sum ends after so many terms in a row that are 0
    ll probable_terms() const { return size + ZEROS + 1; }  // of a sequence in it

    // What is known about numbers without x. It doesn't depend on the size or the stride.
    struct Numbers {
        map<const Node *, pair<ll, Residue>> partial;  // the same as above: the last index, and the result
        vector<Residue> factorials;  // of f.size(), f.size() + 1, ...
    };
    shared_ptr<Numbers> numbers = make_shared<Numbers>();

    // ---- numbers ----

    Residue number(const Node &node) const {
        const vector<Node> &parts = node.parts;
        switch (node.kind) {
            case '0': return f.from(node.number);
            case 'v': return f.from(indices[node.number.small()]);
            case '~': return f.negative(number(parts[0]));
            case '+': return f.add(number(parts[0]), number(parts[1]));
            case '-': return f.sub(number(parts[0]), number(parts[1]));
            case '*': return f.mul(number(parts[0]), number(parts[1]));
            case '/': f.limits.tick(TICKS_TO_INVERT); return f.divide(number(parts[0]), number(parts[1]));
            case 'q': return square_root(parts[0], 1);
            case 'z': {  // a coefficient of the unknown series
                if (!unknown) throw EvalError(Failure::Internal, "there is an A outside of an equation");
                if (with_slope) throw NoSlope();
                const ll at = exponent(parts[0]).first;
                if (at < 0) throw EvalError(Failure::Internal, "the formula has a negative index");
                return at < (ll)unknown->size() ? (*unknown)[at] : arbitrary();
            }
            case '^': {
                const auto [top, bottom] = exponent(parts[1]);
                if (bottom == 2) return square_root(parts[0], top);
                if (bottom != 1) break;
                f.limits.tick(TICKS_TO_INVERT);
                const Residue base = number(parts[0]);
                return top < 0 ? f.invert(f.power(base, -top)) : f.power(base, top);
            }
            case '!': {
                const ll of = exponent(parts[0]).first;
                if (of >= 0 && of < IN_TABLE) return factorial(of);
                break;
            }
            case 'b':
                if (const auto upper = whole(parts[0]), k = whole(parts[1]); upper && k) return binomial(*upper, *k);
                break;
            case 'a': return f.from(sequences.term((int)node.number.small(), exponent(parts[0]).first, probable_terms(), f.limits));
            case 'u':
            case 'p':
            case '|':
            case ':': {
                const bool product = node.kind == 'p' || node.kind == ':';
                Residue total = f.from(product ? 1 : 0);
                Evaluator inside = without_partial();
                auto include = [&](ll at) {
                    inside.indices[node.number.small()] = at;
                    const Residue next = inside.number(parts.back());
                    total = product ? f.mul(total, next) : f.add(total, next);
                    f.limits.tick(TICKS_FOR_NUMBER);
                };
                if (node.kind == '|' || node.kind == ':') {
                    for (ll divisor : divisors(parts[0])) include(divisor);
                }
                else {
                    const ll last = exponent(parts[1]).first;
                    ll at = exponent(parts[0]).first;
                    const bool keep = can_go_on(node);
                    if (auto found = numbers->partial.find(&node);
                        keep && found != numbers->partial.end() && found->second.first <= last) {
                        at = found->second.first + 1;
                        total = found->second.second;
                    }
                    for (; at <= last; at++) include(at);
                    if (keep) numbers->partial.insert_or_assign(&node, pair(at - 1, total));
                }
                f.limits.tick(TICKS_FOR_NUMBER);
                return total;
            }
            default: break;
        }
        f.limits.tick(TICKS_FOR_EXACT);
        const Fraction value = exact(node);
        return f.divide(f.from(value.top), f.from(value.bottom));
    }

    static constexpr ll TICKS_FOR_NUMBER = 10, TICKS_TO_INVERT = 50, TICKS_FOR_EXACT = 300;

    static constexpr ll IN_TABLE = 1 << 22;  // below all primes. The table only gets as long as it has to
    Residue factorial(ll n) const {  // for 0 <= n < IN_TABLE
        if (n < f.size()) return f.factorial(n);
        vector<Residue> &more = numbers->factorials;
        while (f.size() + (ll)more.size() <= n) {
            const ll next = f.size() + (ll)more.size();
            more.push_back(f.mul(more.empty() ? f.factorial(next - 1) : more.back(), f.from(next)));
            f.limits.tick(4);
        }
        return more[n - f.size()];
    }

    // The same as in calculate(): 0 for a negative number above
    Residue binomial(ll upper, ll k) const {
        if (k < 0 || upper < k) return 0;
        if (upper < f.size())
            return f.mul(f.factorial(upper), f.mul(f.inverse_factorial(k), f.inverse_factorial(upper - k)));
        if (upper < IN_TABLE) {
            f.limits.tick(TICKS_TO_INVERT);
            return f.divide(factorial(upper), f.mul(factorial(k), factorial(upper - k)));
        }
        k = min(k, upper - k);
        if (k >= IN_TABLE) {
            f.limits.tick(TICKS_FOR_EXACT);
            return f.from(Num(::binomial(BigInt(upper), k, f.limits)));
        }
        f.limits.tick(TICKS_TO_INVERT + 4 * k);
        Residue top = f.one();
        for (ll i = 0; i < k; i++) top = f.mul(top, f.from(upper - i));
        return f.divide(top, factorial(k));
    }

    // the root of a fraction, to this power: sqrt(a / b) = sqrt(a b) / b
    Residue square_root(const Node &node, ll power) const {
        const auto [top, bottom] = exponent(node);
        ll product;
        if (__builtin_mul_overflow(top, bottom, &product) || abs(product) > 1000000000000)
            throw EvalError(Failure::TooLarge, "a number got far too large");
        const Residue root = f.divide(f.square_root(product), f.from(bottom));
        return power < 0 ? f.invert(f.power(root, -power)) : f.power(root, power);
    }

    // The same as a fraction, for what can't be done modulo p, such as an exponent. The terms of other sequences in it
    // are replaced by their values first.
    Fraction exact(const Node &node) const { return calculate(with_values(node), indices, f.limits); }
    Node with_values(Node node) const {
        for (Node &part : node.parts) part = with_values(part);
        if (node.kind != 'a') return node;
        const Fraction at = calculate(node.parts[0], indices, f.limits);
        if (at.bottom != Num(1) || !at.top.is_small())
            throw EvalError(Failure::Internal, "an index isn't a whole number");
        return {'0', sequences.term((int)node.number.small(), at.top.small(), probable_terms(), f.limits), {}};
    }

    // The same for simple formulas such as n (n + 1) / 2, if everything in them is whole and fits. This is much faster.
    optional<ll> whole(const Node &node) const {
        if (node.kind == '0') return node.number.is_small() ? optional(node.number.small()) : nullopt;
        if (node.kind == 'v') {
            const Num &index = indices[node.number.small()];
            return index.is_small() ? optional(index.small()) : nullopt;
        }
        if (!is_one_of(node.kind, "+-*/~^")) return nullopt;
        const auto left = whole(node.parts[0]);
        if (!left || node.kind == '~') return left && *left != LLONG_MIN ? optional(-*left) : nullopt;
        const auto right = whole(node.parts[1]);
        if (!right) return nullopt;
        ll result = 0;
        switch (node.kind) {
            case '+': return __builtin_add_overflow(*left, *right, &result) ? nullopt : optional(result);
            case '-': return __builtin_sub_overflow(*left, *right, &result) ? nullopt : optional(result);
            case '*': return __builtin_mul_overflow(*left, *right, &result) ? nullopt : optional(result);
            case '^':
                if (*right < 0 || (*right > 62 && abs(*left) > 1)) return nullopt;
                if (abs(*left) <= 1) return *right == 0 ? 1 : *right % 2 ? *left : *left * *left;
                result = 1;
                for (ll i = 0; i < *right; i++)
                    if (__builtin_mul_overflow(result, *left, &result)) return nullopt;
                return result;
            default: return *right > 0 && *left % *right == 0 ? optional(*left / *right) : nullopt;
        }
    }

    pair<ll, ll> exponent(const Node &node) const {  // or another number that isn't large
        if (const auto simple = whole(node)) return {*simple, 1};
        const Fraction value = exact(node);
        if (!value.top.is_small() || !value.bottom.is_small())
            throw EvalError(Failure::TooLarge, "a number got far too large");
        return {value.top.small(), value.bottom.small()};
    }

    vector<ll> divisors(const Node &node) const {
        const auto [number, bottom] = exponent(node);
        if (number < 1 || bottom != 1)
            throw EvalError(Failure::Internal, "divisors of something else than 1, 2, 3, ...");
        vector<ll> low, high;
        for (ll d = 1; d * d <= number; d++) {
            if (number % d) continue;
            low.push_back(d);
            if (d * d < number) high.push_back(number / d);
            f.limits.tick();
        }
        low.insert(low.end(), high.rbegin(), high.rend());
        return low;
    }

    Evaluator without_partial() const {
        return {.f = f, .size = size, .sequences = sequences, .unknown = unknown, .with_slope = with_slope,
                .indices = indices, .without_zeros = without_zeros, .stride = stride, .slope_size = slope_size,
                .numbers = numbers};
    }

    Series constant(Residue value) const {
        Series result(size);
        if (size) result[0] = value;
        return result;
    }

    // ---- series with a slope ----

    Series slope_of_unknown() const {
        Series result((size_t)min(size, slope_size));
        if (!result.empty()) result[0] = f.one();
        return result;
    }

    Series times(const Series &a, const Series &b) const {
        return a.empty() || b.empty() ? Series() : multiply(f, a, b);
    }
    Series plus(const Series &a, const Series &b) const { return a.empty() ? b : b.empty() ? a : add(f, a, b); }
    Series minus(const Series &a) const { return scale(f, a, f.from(-1)); }

    Dual sum_of(const Dual &a, const Dual &b) const { return {add(f, a.value, b.value), plus(a.slope, b.slope)}; }
    Dual difference_of(const Dual &a, const Dual &b) const { return sum_of(a, {minus(b.value), minus(b.slope)}); }
    Dual product_of(const Dual &a, const Dual &b) const {
        return {multiply(f, a.value, b.value), plus(times(a.slope, b.value), times(a.value, b.slope))};
    }
    Dual quotient_of(const Dual &a, const Dual &b) const {
        Dual result{divide(f, a.value, b.value)};
        const Series top = plus(a.slope, minus(times(result.value, b.slope)));
        if (!top.empty()) result.slope = divide(f, top, b.value);
        return result;
    }
    Dual power_of(const Dual &a, ll top, ll bottom) const {
        Dual result{power(f, a.value, top, bottom)};
        if (!a.slope.empty() && top) {
            const Series lower = power(f, a.value, top - bottom, bottom);
            result.slope = scale(f, times(lower, a.slope), f.divide(f.from(top), f.from(bottom)));
        }
        return result;
    }
    Dual exp_of(const Dual &a) const {
        Dual result{exp(f, a.value)};
        result.slope = times(result.value, a.slope);
        return result;
    }
    Dual log_of(const Dual &a) const {
        return {log(f, a.value), a.slope.empty() ? Series() : divide(f, a.slope, a.value)};
    }

    // e^(iy), from which the sine and cosine follow: p - 1 is a multiple of 4, so there is an i with i^2 = -1
    Series turned(const Series &y) const { return exp(f, scale(f, y, f.imaginary_unit())); }
    // (e^y + sign e^-y) / divisor
    Series half_sum(const Series &up, int sign, Residue divisor) const {
        const Series down = divide(f, constant(f.one()), up);
        return scale(f, sign > 0 ? add(f, up, down) : subtract(f, up, down), f.invert(divisor));
    }
    Dual sine(const Dual &y) const {
        const Series up = turned(y.value);
        return {half_sum(up, -1, f.mul(f.from(2), f.imaginary_unit())), times(half_sum(up, 1, f.from(2)), y.slope)};
    }
    Dual cosine(const Dual &y) const {
        const Series up = turned(y.value), sine = half_sum(up, -1, f.mul(f.from(2), f.imaginary_unit()));
        return {half_sum(up, 1, f.from(2)), minus(times(sine, y.slope))};
    }
    Dual hyperbolic(const Dual &y, int sign) const {  // the sine for -1, the cosine for 1
        const Series up = exp(f, y.value);
        return {half_sum(up, sign, f.from(2)), times(half_sum(up, -sign, f.from(2)), y.slope)};
    }

    // arcsin, arctan, arcsinh and arctanh are integrals of (1 + sign y^2)^(-1 / root) y'
    Dual inverse_function(const Dual &y, int sign, ll root) const {
        if (!y.value.empty() && y.value[0] != 0)
            throw EvalError(Failure::Internal, "an inverse function needs a series that starts with 0");
        const Series square = scale(f, multiply(f, y.value, y.value), f.from(sign));
        const Series weight = power(f, add(f, constant(f.one()), square), -1, root);
        return {::integral(f, multiply(f, weight, derivative(f, y.value))), times(weight, y.slope)};
    }

    // Lambert's W, the w with w e^w = y, by Newton's method
    Dual lambert(const Dual &y) const {
        if (!y.value.empty() && y.value[0] != 0)
            throw EvalError(Failure::Internal, "lambertw needs a series that starts with 0");
        Series w(min<size_t>(1, y.value.size())), slope;
        while (true) {
            const size_t known = w.size();
            w.resize(min(2 * known, y.value.size()));
            const Series e = exp(f, w), goal(y.value.begin(), y.value.begin() + (ptrdiff_t)w.size());
            slope = add(f, e, multiply(f, e, w));
            w = subtract(f, w, divide(f, subtract(f, multiply(f, e, w), goal), slope));
            if (known == w.size()) break;
        }
        return {w, y.slope.empty() ? Series() : divide(f, y.slope, slope)};
    }

    // The unknown A at y: A itself for y = x. Of A(x^2), A(x^3), ..., Newton's method only needs coefficients that it
    // knows already, so they count as constants. Anything else has no slope.
    Dual unknown_at(const Series &y) const {
        if (!unknown) throw EvalError(Failure::Internal, "there is an A outside of an equation");
        const bool one_term = count_if(y.begin(), y.end(), [](const Residue &c) { return c != 0; }) <= 1;
        const bool is_x = one_term && y.size() > 1 && y[1] == f.one();
        const bool is_higher = one_term && (y.size() < 2 || y[1] == 0);
        if (with_slope && !is_x && !is_higher) throw NoSlope();
        Series a = *unknown;
        a.resize(size);
        if (is_x) return {a, with_slope ? slope_of_unknown() : Series()};
        return {compose(f, a, y)};
    }

    // y(z(x)), and its slope y'(z) z'
    Dual composed(const Series &y, const Dual &z) const {
        Dual result{compose(f, y, z.value)};
        if (!z.slope.empty()) result.slope = times(compose(f, derivative(f, y), z.value), z.slope);
        return result;
    }

    // ---- sums and products ----

    static bool all_zero(const Series &y) {
        return all_of(y.begin(), y.end(), [](const Residue &c) { return c == 0; });
    }

    // Does it depend on another index than the allowed ones? Those of sums and products in it don't count, and neither does
    // the second variable, which stays the same.
    using IndexSet = unsigned;  // bit i stands for index i
    static IndexSet index_of(const Node &node) { return 1u << node.number.small(); }
    static bool uses_others(const Node &node, IndexSet allowed) {
        if (node.kind == 'v') return node.number != Num(OTHER_VARIABLE) && !(allowed & index_of(node));
        if (is_one_of(node.kind, "&$up|:X")) {
            for (size_t i = 0; i + 1 < node.parts.size(); i++)
                if (uses_others(node.parts[i], allowed)) return true;
            return uses_others(node.parts.back(), allowed | index_of(node));
        }
        return any_of(node.parts.begin(), node.parts.end(),
                      [&](const Node &part) { return uses_others(part, allowed); });
    }

    // A finite sum or product can go on from the last one if only its last bound has changed. A k in the first bound is
    // the one of a sum around this one.
    static bool can_go_on(const Node &node) {
        return !uses_others(node.parts[0], 0) && !uses_others(node.parts[2], index_of(node));
    }

    // Do the terms or factors stay the same when the bounds change? Then a sum or product can move along with them.
    static bool can_move(const Node &node) {
        return !uses_others(node.parts.back(), index_of(node));
    }

    // a sum of a few powers of x, such as 1 - x^(3k)
    static bool is_short(const Node &node) {
        if (!node.has_x || node.kind == 'x') return true;
        if (node.kind == '^') return !node.parts[1].has_x && is_power(node.parts[0]);
        if (node.kind == '*') return is_power(node.parts[0]) && is_power(node.parts[1]);
        return is_one_of(node.kind, "+-~") && all_of(node.parts.begin(), node.parts.end(), is_short);
    }
    static bool is_power(const Node &node) { return node.kind != '+' && node.kind != '-' && is_short(node); }

    // Is it made of factors with few terms, such as x^n (1 - x^(3k))/(1 - x^k)^2, or of products that move along? Then it
    // is faster to multiply by one after the other, or to divide by it, than to calculate it first. A factor such as
    // 1 + x^(3k)/(1 - x^k) is only good to multiply by.
    static constexpr ll FEW_TIMES = 6;
    bool in_steps(const Node &node, bool divided) const {
        if (is_short(node)) return true;
        switch (node.kind) {
            case '+':
            case '-': return !divided && in_steps(node.parts[0], false) && in_steps(node.parts[1], false);
            case '*': return in_steps(node.parts[0], divided) && in_steps(node.parts[1], divided);
            case '/': return in_steps(node.parts[0], divided) && in_steps(node.parts[1], !divided);
            case '^':
                return !node.parts[1].has_x && few_times(node.parts[1]) &&
                       in_steps(node.parts[0], divided != (*whole(node.parts[1]) < 0));
            case 'p': return can_move(node) && in_steps(node.parts[2], divided);
            default: return false;
        }
    }
    bool few_times(const Node &power) const {
        const auto times = whole(power);
        return times && abs(*times) <= FEW_TIMES;
    }

    // y times this, or y divided by it
    Dual applied(const Dual &y, const Node &node, bool divided) const {
        const vector<Node> &parts = node.parts;
        if (!is_short(node)) {
            if (is_one_of(node.kind, "+-") && !divided && in_steps(node, false)) {
                const Dual first = applied(y, parts[0], false), second = applied(y, parts[1], false);
                return node.kind == '+' ? sum_of(first, second) : difference_of(first, second);
            }
            if (node.kind == '*' && (in_steps(parts[0], divided) || in_steps(parts[1], divided)))
                return applied(applied(y, parts[0], divided), parts[1], divided);
            if (node.kind == '/' && (in_steps(parts[0], divided) || in_steps(parts[1], !divided)))
                return divided ? applied(applied(y, parts[1], false), parts[0], true)
                               : applied(applied(y, parts[0], false), parts[1], true);
            if (node.kind == '^' && in_steps(node, divided)) {
                const ll times = *whole(parts[1]);
                Dual result = y;
                for (ll i = 0; i < abs(times); i++) result = applied(result, parts[0], divided != (times < 0));
                return result;
            }
            if (node.kind == 'p' && divided && in_steps(node, true))
                if (const auto below = finite(node, true, true)) return product_of(y, *below);
            if (node.kind == '$' && divided) return product_of(y, infinite_part(node, true));
        }
        return divided ? quotient_of(y, run(node)) : product_of(y, factor(node));
    }

    // Can a series be divided by this without losing terms?
    bool has_constant_term(const Node &node) const {
        if (unknown) return false;
        Evaluator start = without_partial();
        start.size = 1;
        const Series found = start.run(node).value;
        return found.size() == 1 && found[0] != 0;
    }

    // ---- sums and products of many terms ----
    //
    // Most terms of a sum over n only have powers of x^n in them, or of another power that goes up. In y = x^n they are
    // n times shorter, so all of them together take about size log(size) steps instead of size^2.

    struct Monomial {
        Residue factor;
        ll degree;
    };
    static constexpr ll VERY_HIGH = 1000000000000000;  // instead of any degree above it

    // factor x^degree, such as (-2 x^n)^3, if that is easy to see and the factor isn't 0
    optional<Monomial> monomial(const Node &node) const {
        const auto found = monomial_or_zero(node);
        return found && found->factor != 0 ? found : nullopt;
    }
    optional<Monomial> monomial_or_zero(const Node &node) const {
        if (!node.has_x) return nullopt;
        if (node.kind == 'x') return Monomial{f.one(), 1};
        if (node.kind == '~') {
            const auto found = monomial_or_zero(node.parts[0]);
            return found ? optional(Monomial{f.negative(found->factor), found->degree}) : nullopt;
        }
        if (node.kind == '*') {
            Monomial result{f.one(), 0};
            for (const Node &part : node.parts) {
                const auto found = part.has_x ? monomial_or_zero(part) : optional(Monomial{not_zero(number(part)), 0});
                if (!found) return nullopt;
                result = {f.mul(result.factor, found->factor), min(VERY_HIGH, result.degree + found->degree)};
            }
            return result;
        }
        if (node.kind != '^' || node.parts[1].has_x) return nullopt;
        const auto base = monomial(node.parts[0]);  // 0^0 is 1
        if (!base) return nullopt;
        if (base->degree && !whole(node.parts[1])) {  // x^(p^k) for a p^k above 2^63
            const Fraction power = exact(node.parts[1]);
            if (power.bottom == Num(1) && power.top > Num(VERY_HIGH)) return Monomial{f.one(), VERY_HIGH};
        }
        const auto [top, bottom] = exponent(node.parts[1]);
        if (bottom != 1 || top < 0) return nullopt;
        const bool high = base->degree && top > VERY_HIGH / base->degree;
        return Monomial{base->factor == f.one() ? base->factor : f.power(base->factor, top), high ? VERY_HIGH : base->degree * top};
    }

    // Adds factor times this to the terms if it only has a few powers of x, such as 1 - 3 x^n + x^(2n), also as a sum. Those
    // from the size on don't count. Returns false if there is anything else in it.
    static constexpr size_t MOST_TERMS = 24;
    bool collect(const Node &node, Residue factor, vector<Monomial> &terms) const {
        if (!node.has_x) {
            terms.push_back({f.mul(factor, not_zero(number(node))), 0});
            return true;
        }
        if (const auto found = monomial_or_zero(node)) {
            if (found->factor != 0 && found->degree < size) terms.push_back({f.mul(factor, found->factor), found->degree});
            return terms.size() <= MOST_TERMS;
        }
        const vector<Node> &parts = node.parts;
        switch (node.kind) {
            case '~': return collect(parts[0], f.negative(factor), terms);
            case '+':
            case '-':
                return collect(parts[0], factor, terms) &&
                       collect(parts[1], node.kind == '+' ? factor : f.negative(factor), terms);
            case '&': {
                Evaluator inside = without_partial();
                const ll first = exponent(parts[0]).first;
                ll at = first;
                for (int too_high = 0; too_high < ZEROS; at++) {
                    if (at - first > size + ZEROS) return false;  // perhaps it doesn't end
                    inside.indices[node.number.small()] = at;
                    const auto found = inside.monomial_or_zero(parts[1]);
                    if (!found || terms.size() > MOST_TERMS) return false;
                    f.limits.tick(TICKS_FOR_NUMBER);
                    too_high = found->degree < size ? 0 : too_high + 1;
                    if (!too_high && found->factor != 0) terms.push_back({f.mul(factor, found->factor), found->degree});
                }
                return true;
            }
            default: return false;
        }
    }

    // total += factor log(1 + these terms), or nothing if the first coefficient isn't 1. For y = 1 + a x^j + ... with the
    // logarithm l, the numbers n l[n] follow from n y[n] = n l[n] + the sum of y[j] (n - j) l[n - j].
    optional<bool> add_logarithm(vector<Monomial> terms, Residue factor, Dual *total) const {
        sort(terms.begin(), terms.end(), [](const Monomial &a, const Monomial &b) { return a.degree < b.degree; });
        vector<Monomial> merged;
        ll step = 0;
        for (const Monomial &term : terms) {
            if (merged.empty() || merged.back().degree != term.degree) merged.push_back(term);
            else merged.back().factor = f.add(merged.back().factor, term.factor);
        }
        erase_if(merged, [](const Monomial &term) { return term.factor == 0; });
        if (merged.empty() || merged[0].degree != 0 || merged[0].factor != f.one()) return nullopt;
        merged.erase(merged.begin());
        if (merged.empty()) return false;
        if (!total) return true;
        for (const Monomial &term : merged) step = gcd(step, term.degree);
        const size_t count = (size_t)((size - 1) / step + 1);
        Series weighted(count);  // n l[n], in y = x^step
        RecurrenceTerms<Residue> others;
        for (const Monomial &term : merged) {
            const ll degree = term.degree / step;
            weighted[(size_t)degree] = f.mul(term.factor, f.from(degree));
            others.back.push_back((size_t)degree);
            others.weights.push_back(f.negative(term.factor));
        }
        f.continue_recurrence(weighted.data(), 1, count, others);
        f.multiply(weighted.data() + 1, weighted.data() + 1, f.inverses() + 1, count - 1);
        if (count > 1) f.add_multiple(&total->value[(size_t)step], &weighted[1], count - 1, factor, (size_t)step);
        f.limits.tick((ll)(count * (merged.size() + 2)));
        return true;
    }

    // The largest number that divides the exponents of all powers of x in it, or 0 if there are none below the size.
    // It is 1 if there is anything that can't be calculated in y = x^d in the same way.
    ll common_step(const Node &node) const {
        if (!node.has_x) return 0;
        if (const auto found = monomial(node)) return found->degree < size ? found->degree : 0;
        if (!is_one_of(node.kind, "+-*/~^elqsctSCT1234w")) return 1;
        ll step = 0;
        for (const Node &part : node.parts)
            if (step != 1) step = gcd(step, common_step(part));
        return step;
    }

    // total += factor x^power y(x^step). Without a total, it only says whether y isn't 0.
    bool add_to(Dual *total, const Dual &y, Residue factor, ll step, ll power = 0) const {
        if (all_zero(y.value) && all_zero(y.slope)) return false;
        if (!total) return true;
        auto add_series = [&](Series &sum, const Series &more) {
            sum.resize(min(sum.size(), (size_t)power + more.size() * (size_t)step));
            if ((size_t)power < sum.size()) {
                Residue *to = &sum[(size_t)power];
                const size_t count = (sum.size() - (size_t)power + (size_t)step - 1) / (size_t)step;
                if (step == 1 && factor == f.one()) f.add(to, to, more.data(), count);
                else f.add_multiple(to, more.data(), count, factor, (size_t)step);
            }
            f.limits.tick((ll)more.size());
        };
        add_series(total->value, y.value);
        if (!y.slope.empty() && total->slope.empty()) total->slope = Series(y.slope.size());
        if (!y.slope.empty()) add_series(total->slope, y.slope);
        return true;
    }

    // total += factor times this term, or its logarithm, which is calculated without the powers in it. Returns whether
    // that isn't 0. Without a total, it only finds that out.
    bool add_term(const Node &node, bool logarithm, Residue factor, Dual *total) const {
        if (factor == 0) return false;
        if (node.kind == (logarithm ? '$' : '&')) return add_infinite(node, logarithm, factor, total);
        const bool over_divisors = node.kind == (logarithm ? ':' : '|');
        if (node.has_x && (over_divisors || (node.kind == (logarithm ? 'p' : 'u') && !can_go_on(node)))) {
            bool any = false;
            Evaluator inside = without_partial();
            auto include = [&](ll at) {
                inside.indices[node.number.small()] = at;
                any |= inside.add_term(node.parts.back(), logarithm, factor, total);
            };
            if (over_divisors) {
                for (ll divisor : divisors(node.parts[0])) include(divisor);
            }
            else {
                const ll last = exponent(node.parts[1]).first;
                for (ll at = exponent(node.parts[0]).first; at <= last; at++) include(at);
            }
            return any;
        }
        if (logarithm && node.has_x && (node.kind == '*' || node.kind == '/')) {
            const bool first = add_term(node.parts[0], true, factor, total);
            return add_term(node.parts[1], true, node.kind == '*' ? factor : f.negative(factor), total) || first;
        }
        if (logarithm && node.has_x && node.kind == '^' && !node.parts[1].has_x)
            return add_term(node.parts[0], true, f.mul(factor, not_zero(number(node.parts[1]))), total);

        if (!logarithm) {
            if (const auto found = monomial_or_zero(node)) {
                f.limits.tick(TICKS_FOR_NUMBER);
                if (found->factor == 0 || found->degree >= size) return false;
                if (!total) return true;
                Residue &to = total->value[(size_t)found->degree];
                to = f.add(to, f.mul(found->factor, factor));
                return true;
            }
        }
        else if (vector<Monomial> terms; collect(node, f.one(), terms)) {
            f.limits.tick(TICKS_FOR_NUMBER);
            if (const auto found = add_logarithm(std::move(terms), factor, total)) return *found;
        }

        f.limits.tick(TICKS_FOR_TERM);
        const ll found = common_step(node), step = found ? found : max(size, 1LL);
        const ll power = step == 1 && !logarithm && stride == 1 && !unknown ? power_among(node) : 0;
        if (power > 0) {
            if (power >= size) return false;
            Evaluator shorter = without_partial();
            shorter.size = min(size, size - power + SPARE);  // inner quotients like (exp(k*x)-1)/(exp(x)-1) lose terms
            shorter.partial.swap(partial);                   // they are longer than needed from now on
            Dual y = shorter.without_power({shorter.constant(f.one())}, node);
            shorter.partial.swap(partial);
            const size_t need = (size_t)(size - power);
            if (y.value.size() > need) y.value.resize(need);
            if (y.slope.size() > need) y.slope.resize(need);
            return add_to(total, y, factor, 1, power);
        }
        if (step == 1) {
            const Dual y = run(node);
            return add_to(total, logarithm ? log_of(y) : y, factor, 1);
        }
        Evaluator shorter = without_partial();
        shorter.size = (size + step - 1) / step;
        shorter.stride = step;
        const Dual y = shorter.run(node);
        return add_to(total, logarithm ? log_of(y) : y, factor, step);
    }
    static constexpr ll TICKS_FOR_TERM = 200;  // to find the exponents and so on, which matters for short series

    // The terms for n = first, first + 1, ..., or another index. The powers of x have to go up, and the sum ends after
    // several terms in a row that are 0 because of that. A term such as A010051(n) x^n is also 0 if n isn't prime,
    // however long that lasts, which says nothing about the end. So a term that is 0 is checked again without that.
    bool add_infinite(const Node &node, bool logarithm, Residue factor, Dual *total) const {
        Evaluator inside = *this;
        Num &n = inside.indices[node.number.small()];
        n = exponent(node.parts[0]).first;
        optional<Evaluator> again;
        bool any = false;
        int zeros = 0;
        for (ll count = 0; zeros < ZEROS; count++, n = n + 1) {
            f.limits.tick(TICKS_FOR_NUMBER);
            if (count > 2 * size + 2 * ZEROS) throw EvalError(Failure::Internal, "the sum doesn't end");
            if (inside.add_term(node.parts[1], logarithm, factor, total)) {
                if (!total) return true;
                any = true;
                zeros = 0;
                continue;
            }
            if (const auto found = logarithm ? nullopt : inside.monomial_or_zero(node.parts[1])) {
                zeros = found->degree < size ? 0 : zeros + 1;
                continue;
            }
            if (!again) {
                again.emplace(without_partial());
                again->without_zeros = true;
            }
            again->indices[node.number.small()] = n;
            zeros = again->add_term(node.parts[1], logarithm, f.one(), nullptr) ? 0 : zeros + 1;
        }
        return any;
    }

    Dual infinite(const Node &node, bool logarithm) const {
        Dual total{Series(size)};
        add_infinite(node, logarithm, f.one(), &total);
        return total;
    }

    // a sum or product over the divisors of a number
    Dual over_divisors(const Node &node, bool product) const {
        Dual total{constant(f.from(product ? 1 : 0))};
        Evaluator inside = without_partial();
        for (ll divisor : divisors(node.parts[0])) {
            inside.indices[node.number.small()] = divisor;
            const Dual next = inside.run(node.parts[1]);
            total = product ? product_of(total, next) : sum_of(total, next);
        }
        return total;
    }

    // a sum or product over k = first, ..., last, or another index
    Dual finite(const Node &node, bool product) const { return *finite(node, product, false); }

    // The same, or 1 over it. That is nothing if one of the factors has no constant term.
    optional<Dual> finite(const Node &node, bool product, bool below) const {
        const ll first = exponent(node.parts[0]).first, last = exponent(node.parts[1]).first;
        const bool keep = can_move(node);
        Evaluator inside = *this;
        Partial now{first, first - 1, {constant(f.from(product ? 1 : 0))}};
        if (auto found = partial.find({&node, below}); keep && found != partial.end())
            if (auto moved = with_first(found->second, first, last, node, product, below, inside)) now = *moved;
        while (now.last < last) {
            inside.indices[node.number.small()] = ++now.last;
            const Node &next = node.parts[2];
            if (below && !inside.has_constant_term(next)) return nullopt;
            now.result = product ? inside.applied(now.result, next, below) : sum_of(now.result, inside.run(next));
        }
        if (keep) partial.insert_or_assign({&node, below}, now);
        return now.result;
    }

    // The sum or product without its terms before this first one. Nothing if that isn't possible, or not less work than
    // starting again.
    optional<Partial> with_first(Partial now, ll first, ll last, const Node &node, bool product, bool below,
                                 Evaluator &inside) const {
        if (now.first > first || now.last > last || (now.first < first && first - now.first > last - now.last + FEW_TIMES))
            return nullopt;
        if (now.first < first && first > now.last) return nullopt;
        if ((ll)now.result.value.size() < size) return nullopt;  // from a term with a higher power of x
        now.result.value.resize((size_t)size);
        for (; now.first < first; now.first++) {
            inside.indices[node.number.small()] = now.first;
            const Node &old = node.parts.back();
            if (product && !inside.has_constant_term(old)) return nullopt;
            now.result = product ? inside.applied(now.result, old, !below) : difference_of(now.result, inside.run(old));
        }
        return now;
    }

    // a sum or product without end, or 1 over the product, which moves along with its first index
    Dual infinite_part(const Node &node, bool below) const {
        const bool product = node.kind == '$', keep = can_move(node);
        const ll first = exponent(node.parts[0]).first, last = numeric_limits<ll>::max();
        Evaluator inside = *this;
        if (auto found = partial.find({&node, below}); keep && found != partial.end())
            if (first == found->second.first ||
                (first - found->second.first <= FEW_TIMES && in_steps(node.parts[1], !below)))
                if (auto moved = with_first(found->second, first, last, node, product, below, inside)) {
                    partial.insert_or_assign({&node, below}, *moved);
                    return moved->result;
                }
        Dual result = infinite(node, product);
        if (below) result = {minus(result.value), minus(result.slope)};
        if (product) result = exp_of(result);
        if (keep) partial.insert_or_assign({&node, below}, Partial{first, last, result});
        return result;
    }

    // ---- terms that start with a high power of x ----
    //
    // In a sum of x^n P(n), only the first size - n coefficients of P(n) count.

    // Does it start with a number that isn't 0, as far as that is easy to see?
    static bool starts_with_number(const Node &node) {
        if (!node.has_x) return true;
        switch (node.kind) {
            case '+':
            case '-': {
                const Node &left = node.parts[0], &right = node.parts[1];
                return (left.has_x != right.has_x && is_power(left) && is_power(right)) ||
                       (left.has_x && right.has_x && starts_with_number(left) && is_power(right));
            }
            case '*':
            case '/': return starts_with_number(node.parts[0]) && starts_with_number(node.parts[1]);
            case '^': return !node.parts[1].has_x && starts_with_number(node.parts[0]);
            case 'p': return starts_with_number(node.parts[2]);
            case '$': return starts_with_number(node.parts[1]);
            default: return false;
        }
    }

    // The power of x among its factors, or 0 if it isn't there or can't be left out
    ll power_among(const Node &node) const {
        if (const auto found = monomial(node)) return found->degree;
        if (node.kind == '*') return min(VERY_HIGH, power_among(node.parts[0]) + power_among(node.parts[1]));
        return node.kind == '/' && starts_with_number(node.parts[1]) ? power_among(node.parts[0]) : 0;
    }

    // y times this without that power
    Dual without_power(const Dual &y, const Node &node) const {
        if (const auto found = monomial(node)) {
            if (found->factor == f.one()) return y;
            return {scale(f, y.value, found->factor), y.slope.empty() ? Series() : scale(f, y.slope, found->factor)};
        }
        if (node.kind == '*') {  // the one with few terms last, because the other one is faster alone
            const bool turned = in_steps(node.parts[0], false);
            return without_power(without_power(y, node.parts[turned]), node.parts[!turned]);
        }
        if (node.kind == '/' && starts_with_number(node.parts[1]))
            return applied(without_power(y, node.parts[0]), node.parts[1], true);
        return applied(y, node, false);
    }

    // The product of y over n = 2, 3, ... for a Dirichlet series, where x^j in y stands for n^(-j s). Multiplying by it adds
    // the coefficient of x^j times c(m / n^j) to c(m). From the highest m down, those c aren't changed yet.
    Dual dirichlet(const Node &node) const {
        const ll first = exponent(node.parts[0]).first;
        if (first < 2) throw EvalError(Failure::Internal, "the product for a Dirichlet series has to start at 2");
        Series c(size);
        if (size > 1) c[1] = f.one();
        Evaluator inside = without_partial();
        inside.stride = 1;
        for (ll n = first; n < size; n++) {
            inside.size = 1;
            for (ll power = n; power < size; power *= n) inside.size++;
            inside.indices[node.number.small()] = n;
            Dual logarithm{Series(inside.size)};
            inside.add_term(node.parts[1], true, f.one(), &logarithm);
            const Series y = exp(f, without_slope(logarithm));
            for (ll m = (size - 1) / n * n; m > 0; m -= n) {
                ll rest = m;
                for (ll j = 1; j < inside.size && rest % n == 0; j++) {
                    rest /= n;
                    c[m] = f.add(c[m], f.mul(y[j], c[rest]));
                }
            }
            f.limits.tick(2 * (size / n));
        }
        return {c};
    }

    // ---- equations ----

    // left - right, with these coefficients of A, as far as "count" coefficients or a few less, and so many of the slope
    Dual difference(const Node &node, const Series &a, ll count, ll slope_count = 0) const {
        const Evaluator inside{.f = f, .size = min(count, f.size()), .sequences = sequences, .unknown = &a,
                               .with_slope = slope_count > 0, .indices = indices, .slope_size = slope_count};
        const Dual left = inside.run(node.parts[0]), right = inside.run(node.parts[1]);
        return sum_of(left, {minus(right.value), minus(right.slope)});
    }

    static void cannot_solve() { throw EvalError(Failure::Internal, "this kind of equation can't be solved"); }

    // What A starts with: a number, or a polynomial such as x, which says that A(0) = 0 and A'(0) = 1.
    Series beginning(const Node &node) const {
        if (!node.has_x) return Series(1, number(node));
        Series a = run(node).value;
        while (a.size() > 1 && a.back() == 0) a.pop_back();
        return a;
    }

    // ---- equations, one coefficient after the other ----

    // Is the A of this equation in it? Those of other equations inside it don't count.
    static bool has_unknown(const Node &node) {
        if (node.kind == '=' || node.kind == 'Z') return false;
        return is_one_of(node.kind, "Y@z") ||
               any_of(node.parts.begin(), node.parts.end(), has_unknown);
    }

    // The series in an equation. In zero(...), those with an N in them are temporary, because N changes.
    struct Online {
        OnlineSeries all;
        ll count, temporary_count;                // how many coefficients of A they can need
        map<const Node *, OnlinePart *> kept = {};  // those that don't depend on an index
    };

    // Below which power of x a series has nothing, as far as that is easy to see
    ll lowest_power(const Online &online, const Node &node) const {
        if (!node.has_x) return 0;
        if (const auto found = monomial(node)) return found->degree;
        auto lowest = [&](size_t part) { return lowest_power(online, node.parts[part]); };
        switch (node.kind) {
            case 'Y': {
                const Series &a = online.all.unknown->known.value;
                const auto end = a.begin() + (ptrdiff_t)online.all.known();
                return find_if(a.begin(), end, [](const Residue &c) { return c != 0; }) - a.begin();
            }
            case '~': return lowest(0);
            case '+':
            case '-': return min(lowest(0), lowest(1));
            case '*': return min(VERY_HIGH, lowest(0) + lowest(1));
            case '/': return starts_with_nonzero(online, node.parts[1]) ? lowest(0) : 0;
            case '^': {
                if (node.parts[1].has_x) return 0;
                const auto [top, bottom] = exponent(node.parts[1]);
                const ll low = lowest(0);
                return top <= 0 || low == 0 ? 0 : top > VERY_HIGH / low ? VERY_HIGH : low * top / bottom;
            }
            case '@': return min(VERY_HIGH, min(size, lowest_power(online, Node{'Y', 0, {}, true})) * lowest(0));
            case 'l':
            case 'r': return 1;  // they start with 0
            case 'i': return min(VERY_HIGH, lowest(0) + 1);
            case 's':
            case 'S':
            case 't':
            case 'T':
            case '1':
            case '2':
            case '3':
            case '4': return lowest(0);
            default: return 0;
        }
    }
    bool starts_with_nonzero(const Online &online, const Node &node) const {
        if (!node.has_x) return number(node) != 0;
        auto starts = [&](size_t part) { return starts_with_nonzero(online, node.parts[part]); };
        switch (node.kind) {
            case 'Y':
            case '@': return online.all.unknown->known.value[0] != 0;
            case '~': return starts(0);
            case '+':
            case '-':
                return (starts(0) && lowest_power(online, node.parts[1]) > 0) ||
                       (starts(1) && lowest_power(online, node.parts[0]) > 0);
            case '*':
            case '/': return starts(0) && starts(1);
            case '^': return !node.parts[1].has_x && starts(0);
            case 'e': return true;
            default: return false;
        }
    }

    // The same as run(), for one coefficient after the other. Throws NotOnline for what isn't there.
    OnlinePart *read_online(Online &online, const Node &node, bool temporary) const {
        const bool keep = !uses_others(node, 0);
        if (keep) {
            temporary = false;
            if (const auto found = online.kept.find(&node); found != online.kept.end()) return found->second;
        }
        OnlinePart *result = read_part(online, node, temporary);
        if (keep) online.kept[&node] = result;
        return result;
    }

    OnlinePart *read_part(Online &online, const Node &node, bool temporary) const {
        OnlineSeries &all = online.all;
        const vector<Node> &parts = node.parts;
        auto read = [&](size_t part) { return read_online(online, parts[part], temporary); };
        // Parts of the same kind can only be made after those that they are made of.
        auto here = [&]() -> OnlineSeries & {
            all.temporary = temporary;
            return all;
        };
        if (!has_unknown(node)) {
            if (!node.has_x) return here().number(number(node));
            Evaluator inside = without_partial();
            inside.unknown = nullptr;
            inside.stride = 1;
            inside.size = min((temporary ? online.temporary_count : online.count) + SPARE, f.size());
            Series value = inside.run(node).value;
            return here().constant(std::move(value));
        }
        if (!node.has_x) throw NotOnline();  // a(n)

        // The sum or product of the last part, for these values of the index
        auto for_each = [&](const vector<ll> &values, bool product) {
            Evaluator inside = without_partial();
            OnlinePart *result = nullptr;
            for (ll at : values) {
                inside.indices[node.number.small()] = at;
                OnlinePart *next = inside.read_online(online, parts.back(), temporary);
                result = !result ? next : product ? here().product(result, next) : here().sum(result, next);
            }
            return result ? result : here().number(f.from(product ? 1 : 0));
        };
        auto compose = [&](OnlinePart *a, const Node &b) {
            const auto simple = has_unknown(b) ? nullopt : monomial(b);
            if (simple && simple->degree > 0) return here().stretch(a, simple->factor, (size_t)simple->degree);
            OnlinePart *inside = read_online(online, b, temporary);
            return here().compose(a, inside);
        };
        // the integral of (1 + sign y^2)^(-1 / root) y', as in inverse_function
        auto inverse_function = [&](int sign, ll root) {
            OnlinePart *y = read(0);
            here();
            OnlinePart *weight = all.sum(all.number(f.one()), all.scale(all.product(y, y), f.from(sign)));
            return all.integral(all.product(all.power(weight, -1, root), all.derivative(y)));
        };

        switch (node.kind) {
            case 'Y': return all.unknown;
            case '@': return compose(all.unknown, parts[0]);
            case 'o': return compose(read(0), parts[1]);
            case '~': {
                OnlinePart *y = read(0);
                return here().scale(y, f.from(-1));
            }
            case '+':
            case '-': {
                OnlinePart *a = read(0), *b = read(1);
                here();
                return all.sum(a, node.kind == '+' ? b : all.scale(b, f.from(-1)));
            }
            case '*':
                for (size_t simple : {0, 1}) {
                    if (has_unknown(parts[simple])) continue;
                    if (!parts[simple].has_x) {
                        OnlinePart *y = read(1 - simple);
                        return here().scale(y, number(parts[simple]));
                    }
                    if (const auto found = monomial(parts[simple])) {
                        OnlinePart *y = read(1 - simple);
                        here();
                        if (found->factor != f.one()) y = all.scale(y, found->factor);
                        return all.shift(y, (size_t)found->degree);
                    }
                }
                [[fallthrough]];
            case '/': {
                OnlinePart *a = read(0), *b = read(1);
                return node.kind == '*' ? here().product(a, b) : here().quotient(a, b);
            }
            case '^': {
                OnlinePart *y = read(0);
                if (parts[1].has_x) {
                    OnlinePart *times = read(1);
                    here();
                    return all.exp(all.product(times, all.log(y)));
                }
                const auto [top, bottom] = exponent(parts[1]);
                return here().power(y, top, bottom);
            }
            case 'q':
            case 'e':
            case 'l':
            case 's':
            case 'c':
            case 'S':
            case 'C':
            case 't':
            case 'T':
            case 'd':
            case 'i':
            case 'r':
            case 'E': break;
            case '1': return inverse_function(-1, 2);
            case '2': return inverse_function(1, 1);
            case '3': return inverse_function(1, 2);
            case '4': return inverse_function(-1, 1);
            case '|':
            case ':': return for_each(divisors(parts[0]), node.kind == ':');
            case 'p': {
                static constexpr ll MOST_FACTORS = 200;
                const ll first = exponent(parts[0]).first, last = exponent(parts[1]).first;
                if (last - first > MOST_FACTORS) throw NotOnline();
                vector<ll> values;
                for (ll at = first; at <= last; at++) values.push_back(at);
                return for_each(values, true);
            }
            case 'u':
            case '&': {
                const ll first = exponent(parts[0]).first;
                const ll count = node.kind == '&' ? LLONG_MAX : exponent(parts[1]).first - first + 1;
                auto inside = make_shared<Evaluator>(without_partial());
                auto at = [inside, first, &node](ll i) -> const Evaluator & {
                    inside->indices[node.number.small()] = first + i;
                    return *inside;
                };
                return here().sum_of(
                    [at, count, &online, &node](ll i) {
                        return i < count ? at(i).lowest_power(online, node.parts.back()) : -1;
                    },
                    [at, temporary, &online, &node](ll i) {
                        return at(i).read_online(online, node.parts.back(), temporary);
                    });
            }
            default: throw NotOnline();
        }
        OnlinePart *y = read(0);
        here();
        switch (node.kind) {
            case 'q': return all.power(y, 1, 2);
            case 'e': return all.exp(y);
            case 'l': return all.log(y);
            case 's': return all.sine(y, false);
            case 'c': return all.cosine(y, false);
            case 'S': return all.sine(y, true);
            case 'C': return all.cosine(y, true);
            case 't': return all.quotient(all.sine(y, false), all.cosine(y, false));
            case 'T': return all.quotient(all.sine(y, true), all.cosine(y, true));
            case 'd': return all.derivative(y);
            case 'i': return all.integral(y);
            case 'r': return all.reverse(y);
            default:  // 'E': exp(y(x) + y(x^2)/2 + y(x^3)/3 + ...), where y starts with 0
                return all.exp(all.sum_of([](ll i) { return i + 1; },
                                          [&all, y, temporary](ll i) {
                                              all.temporary = temporary;
                                              return all.scale(all.stretch(y, all.f.one(), (size_t)i + 1),
                                                               all.f.inverse(i + 1));
                                          }));
        }
    }

    // The next coefficient of A is the one for which the first coefficient of left - right that depends on it is 0. The
    // ones before that have to be 0 already. So the result needs no other check.
    Series solve_online(const Node &node, const Series &start) const {
        if ((ll)start.size() >= size) throw NotOnline();
        Online online{OnlineSeries(f, start), size, size};
        OnlinePart *left = read_online(online, node.parts[0], false), *right = read_online(online, node.parts[1], false);
        OnlinePart *gap = online.all.sum(left, online.all.scale(right, f.from(-1)));
        for (size_t i = 0; (ll)online.all.known() < size; i++) {
            const Linear next = gap->at(i);
            if (next.slope != 0) online.all.set_next(f.negative(f.divide(next.value, next.slope)));
            else if (next.value != 0 || i > online.all.known() + SPARE) throw NotOnline();
        }
        return online.all.unknown->known.value;
    }

    // The same for solve_term_by_term
    Series solve_terms_online(const Node &node) const {
        const Series start = beginning(node.parts[1]);
        Online online{OnlineSeries(f, start), size, size};
        Evaluator inside = without_partial();
        while ((ll)online.all.known() < size) {
            const size_t known = online.all.known();
            inside.indices[TERM_INDEX] = (ll)known;
            online.temporary_count = (ll)known + 1;
            const Linear next = inside.read_online(online, node.parts[0], true)->at(known);
            if (next.slope == 0) throw NotOnline();
            online.all.set_next(f.negative(f.divide(next.value, next.slope)));
            online.all.drop_temporary();
        }
        return online.all.unknown->known.value;
    }

    // ---- equations, with other methods ----

    // Up to these lengths, one coefficient after the other is faster than Newton's method. Each term of a sum makes the
    // first one slower.
    static constexpr ll SHORT = 300, SHORT_WITH_SUM = 100;
    static bool has_sum(const Node &node) {
        return is_one_of(node.kind, "&$up|:") || any_of(node.parts.begin(), node.parts.end(), has_sum);
    }
    static ll most_for_online(const Node &node) { return has_sum(node) ? SHORT_WITH_SUM : SHORT; }

    // The same as solve_online, or nothing if that doesn't work
    Series try_online(const Node &node, const Series &start) const {
        try {
            return solve_online(node, start);
        }
        catch (const NotOnline &) {
        }
        catch (const EvalError &error) {
            if (error.kind != Failure::Internal) throw;
        }
        return {};
    }

    // The A with left = right. Newton's method doubles the number of coefficients in each round: if A is right up to
    // x^m, then A - (left - right) / slope is up to x^(2m). Without a slope, it takes a round for each coefficient.
    Series solve(const Node &node) const {
        const Series start = beginning(node.parts[2]);
        const ll most_online = most_for_online(node);
        if (size <= most_online)
            if (const Series a = try_online(node, start); !a.empty()) return a;
        const ll seen = min((ll)start.size() + SPARE, f.size());
        Series filled = start;
        filled.resize(seen, arbitrary());
        const Series gap = difference(node, start, seen).value;
        const Series check = difference(node, filled, seen).value;
        // With a derivative, whether it holds at 0 can depend on the next coefficient.
        if (gap.empty() || check.empty() || (gap[0] != 0 && check[0] == gap[0]))
            throw EvalError(Failure::Internal, "the equation doesn't hold at x = 0");
        Series a;
        for (auto method : {&Evaluator::solve_with_slope, &Evaluator::solve_online, &Evaluator::solve_in_steps,
                            &Evaluator::solve_by_testing}) {
            if (method == &Evaluator::solve_online && size <= most_online) continue;  // it was the first one
            try {
                a = (this->*method)(node, start);
                break;
            }
            catch (const NoSlope &) {
            }
            catch (const NotOnline &) {
            }
            catch (const EvalError &error) {
                if (error.kind != Failure::Internal || method == &Evaluator::solve_by_testing) throw;
            }
        }
        if (!equal(start.begin(), start.begin() + (ptrdiff_t)min(start.size(), a.size()), a.begin()) ||
            !all_zero(difference(node, a, size).value))
            cannot_solve();
        return a;
    }

    static constexpr ll SPARE = 8;  // dividing by a power of x costs some coefficients
static constexpr ll MOST_FOR_TERM = 2000;

    Series solve_with_slope(const Node &node, const Series &start) const {
        Series a = start;
        Evaluator shorter = without_partial();
        while (shorter.size > most_for_online(node)) shorter.size = (shorter.size + 1) / 2;
        if (Series first = shorter.try_online(node, start); !first.empty()) a = std::move(first);
        while ((ll)a.size() < size) {
            const ll known = (ll)a.size(), goal = min(2 * known, size);
            a.resize(min(goal + SPARE, f.size()));
            const Dual gap = difference(node, a, (ll)a.size(), (ll)a.size() - known);
            if (gap.slope.empty() || gap.slope[0] == 0) throw NoSlope();
            if ((ll)gap.value.size() <= known || !all_zero(Series(gap.value.begin(), gap.value.begin() + known)))
                throw NoSlope();
            // The gap starts with x^known, so only the first coefficients of the slope matter.
            const Series next = divide(f, Series(gap.value.begin() + known, gap.value.end()), gap.slope);
            a.resize((size_t)known);
            for (const Residue &c : next)
                if ((ll)a.size() < goal) a.push_back(f.negative(c));
        }
        return a;
    }

    // In the other two, the coefficients that aren't known yet get an arbitrary number. If it matters, the equation
    // doesn't determine A in this way, and that is an error.
    Residue arbitrary() const { return f.from(271828182); }

    // For A = right, where each coefficient of the right side only needs earlier ones of A
    Series solve_in_steps(const Node &node, const Series &start) const {
        if (node.parts[0].kind != 'Y') cannot_solve();
        Series a = start;
        while ((ll)a.size() < size) {
            const ll known = (ll)a.size(), seen = min(known + 1 + SPARE, f.size());
            Series filled = a;
            filled.resize(seen, arbitrary());
            const Evaluator inside{f, seen, sequences, &filled, false, indices};
            const Series next = inside.run(node.parts[1]).value;
            if ((ll)next.size() <= known || !equal(a.begin(), a.end(), next.begin()) || next[known] == arbitrary())
                cannot_solve();
            a.push_back(next[known]);
        }
        return a;
    }

    // For the rest, such as A(A(x)) = x + x^2. It puts in 0, 1 and 2 for the next coefficient. The first coefficient of
    // left - right that changes has to be linear in it, and that says when it is 0.
    Series solve_by_testing(const Node &node, const Series &start) const {
        Series a = start;
        while ((ll)a.size() < size) {
            const ll known = (ll)a.size(), seen = min(known + 1 + SPARE, f.size());
            auto gap = [&](ll next, Residue others) {
                Series filled = a;
                filled.push_back(f.from(next));
                filled.resize(seen, others);
                return difference(node, filled, seen).value;
            };
            const Series at_0 = gap(0, 0), at_1 = gap(1, 0), at_2 = gap(2, 0), check = gap(0, arbitrary());
            const size_t count = min({at_0.size(), at_1.size(), at_2.size(), check.size()});
            size_t i = 0;
            while (i < count && at_0[i] == 0 && at_1[i] == 0 && at_2[i] == 0 && check[i] == 0) i++;
            if (i == count) cannot_solve();
            const Residue slope = f.sub(at_1[i], at_0[i]);
            if (slope == 0 || f.sub(at_2[i], at_1[i]) != slope || check[i] != at_0[i]) cannot_solve();
            a.push_back(f.negative(f.divide(at_0[i], slope)));
        }
        return a;
    }

    // The A for which the coefficient of x^N in y is 0, for each N after the known coefficients. y has both A and N in it,
    // so each coefficient of A needs another series. It has to be linear in that coefficient.
    Series solve_term_by_term(const Node &node) const {
        Series a = beginning(node.parts[1]);
        while ((ll)a.size() < size) {
            const ll known = (ll)a.size();
            // With e x^known more in A, the coefficient of x^known in y grows by e times this
            auto find_slope = [&] {
                const Series first(a.begin(), a.begin() + min((ll)a.size(), 1 + SPARE));
                Evaluator inside{f, min(1 + SPARE, f.size()), sequences, &first, true, indices};
                inside.indices[TERM_INDEX] = known;
                const Series slope = inside.run(node.parts[0]).slope;
                return slope.empty() ? Residue(0) : slope[0];
            };
            auto coefficient = [&](ll next) {
                Series filled = a;
                filled.push_back(f.from(next));
                filled.resize(min(known + 1 + SPARE, f.size()), arbitrary());
                Evaluator inside{f, (ll)filled.size(), sequences, &filled, false, indices};
                inside.indices[TERM_INDEX] = known;
                const Series y = inside.run(node.parts[0]).value;
                if ((ll)y.size() <= known) cannot_solve();
                return y[known];
            };
            const Residue at_0 = coefficient(0);
            Residue slope;
            try {
                slope = find_slope();
            }
            catch (const NoSlope &) {
                const Residue at_1 = coefficient(1), at_2 = coefficient(2);
                slope = f.sub(at_1, at_0);
                if (f.sub(at_2, at_1) != slope) cannot_solve();
            }
            if (slope == 0) cannot_solve();
            a.push_back(f.negative(f.divide(at_0, slope)));
        }
        return a;
    }

    // ---- everything together ----

    Series without_slope(const Dual &y) const {
        if (!y.slope.empty()) throw NoSlope();
        return y.value;
    }

    Residue not_zero(Residue number) const { return without_zeros && number == 0 ? f.one() : number; }
    Dual factor(const Node &node) const { return node.has_x ? run(node) : Dual{constant(not_zero(number(node)))}; }

    Dual run(const Node &node) const {
        if (!node.has_x) return {constant(number(node))};
        if (const auto found = monomial(node)) {
            Series result(size);
            if (found->degree % stride == 0 && found->degree / stride < size)
                result[found->degree / stride] = found->factor;
            return {result};
        }
        switch (node.kind) {
            case '&':
            case '$': return infinite_part(node, false);
            case '|': return over_divisors(node, false);
            case ':': return over_divisors(node, true);
            case 'u': return finite(node, false);
            case 'p': return finite(node, true);
            case 'X': return dirichlet(node);
            case '=': return {solve(node)};
            case 'Z':
                try {
                    return {solve_terms_online(node)};
                }
                catch (const NotOnline &) {
                    return {solve_term_by_term(node)};
                }
            case 'A': {
                const int id = (int)node.number.small();
                if (id == 84) return {networks(f, size)};
                Series result;
                for (const Num &term : sequences.first(id, size, f.limits))
                    if ((ll)result.size() < size) result.push_back(f.from(term));
                return {result};
            }
            case 'x':
            case 'Y': {
                Series x(size);
                if (size > 1) x[1] = f.one();
                if (node.kind == 'x') return {x};
                if (size == 1 && unknown) return {Series(1, (*unknown)[0]), with_slope ? slope_of_unknown() : Series()};
                return unknown_at(x);
            }
            default: break;
        }
        if (node.kind == '*' && in_steps(node.parts[0], false)) return applied(factor(node.parts[1]), node.parts[0], false);
        const Dual y = node.kind == '*' || node.kind == '/' ? factor(node.parts[0]) : run(node.parts[0]);
        switch (node.kind) {
            case '~': return {minus(y.value), minus(y.slope)};
            case '+': return sum_of(y, run(node.parts[1]));
            case '-': {
                return difference_of(y, run(node.parts[1]));
            }
            case '*': return applied(y, node.parts[1], false);
            case '/': return applied(y, node.parts[1], true);
            case '^': {
                if (node.parts[1].has_x) return exp_of(product_of(run(node.parts[1]), log_of(y)));
                const auto [top, bottom] = exponent(node.parts[1]);
                return power_of(y, top, bottom);
            }
            case '@': return unknown_at(without_slope(y));
            case 'e': return exp_of(y);
            case 'l': return log_of(y);
            case 'q': return power_of(y, 1, 2);
            case 's': return sine(y);
            case 'c': return cosine(y);
            case 't': return quotient_of(sine(y), cosine(y));
            case 'S': return hyperbolic(y, -1);
            case 'C': return hyperbolic(y, 1);
            case 'T': return quotient_of(hyperbolic(y, -1), hyperbolic(y, 1));
            case '1': return inverse_function(y, -1, 2);
            case '2': return inverse_function(y, 1, 1);
            case '3': return inverse_function(y, 1, 2);
            case '4': return inverse_function(y, -1, 1);
            case 'w': return lambert(y);
            case 'd': return {derivative(f, without_slope(y))};
            case 'i': return {::integral(f, without_slope(y))};
            case 'h': return {eta_product(f, without_slope(y))};
            case 'H': return {theta(f, without_slope(y), without_slope(run(node.parts[1])))};
            case 'E': {  // of y(x), y(x^2), ... only the first has coefficients that aren't known yet
                Dual result{euler_transform(f, y.value)};
                result.slope = times(result.value, y.slope);
                return result;
            }
            case 'r': return {reverse(f, without_slope(y))};
            case 'W': {
                Series result = without_slope(y);
                Evaluator inside = without_partial();
                for (size_t i = 0; i < result.size(); i++) {
                    inside.indices[0] = (ll)i;
                    if (result[i] != 0) result[i] = f.mul(result[i], inside.number(node.parts[1]));
                }
                return {result};
            }
            case 'o': return composed(without_slope(y), run(node.parts[1]));
            default: throw EvalError(Failure::Internal, "the generating function has something that isn't a series");
        }
    }
};
}  // namespace

static Node read_text(const string &text) {
    vector<FunctionName> all_functions = NUMBER_FUNCTIONS;
    all_functions.insert(all_functions.end(), SERIES_FUNCTIONS.begin(), SERIES_FUNCTIONS.end());
    return read_expression(text, all_functions, true);
}

static bool has_term_index(const Node &node) {
    if (node.kind == 'Z') return false;  // it has all N in it, not the one of the wanted term
    return (node.kind == 'v' && node.number == Num(TERM_INDEX)) ||
           any_of(node.parts.begin(), node.parts.end(), has_term_index);
}
static bool has_other_variable(const Node &node) {
    return (node.kind == 'v' && node.number == Num(OTHER_VARIABLE)) ||
           any_of(node.parts.begin(), node.parts.end(), has_other_variable);
}
bool is_at_position(const string &text) { return read_text(text).kind == '>'; }
bool uses_term_index(const string &text) {
    const Node node = read_text(text);
    return has_term_index(node.kind == '>' ? node.parts[1] : node);  // one series is enough for at(N^2,1/(1-x))
}

static bool is_exact_part(char kind) { return kind == 'U' || kind == 'D' || kind == 'M'; }
bool is_exact_part(const string &text) { return is_exact_part(read_text(text).kind); }

// what the coefficients are divided by, for mod(...,2)
static BigInt modulus_of(const Node &node) {
    const Node &modulus = node.parts[1];
    if (modulus.kind != '0' || !(modulus.number > Num(0)))
        throw EvalError(Failure::Internal, "mod needs a whole number above 0");
    return modulus.number.to_big();
}

namespace {
struct SeriesMakers {  // the same series for each kind of field
    SeriesMaker one;
#ifdef HAS_SIMD_NTT
    function<SeveralSeries<4>(const FourField &f, ll size)> four = {};
    function<SeveralSeries<8>(const EightField &f, ll size)> eight = {};
#endif
    function<ll()> shared_work = [] { return 0; };  // see Remainders
};
}  // namespace

static SeriesMakers read_makers(const string &text, ll term) {
    Node node = read_text(text);
    if (has_other_variable(node)) throw runtime_error("cannot read the formula " + text);  // that is for read_series_in_two
    if (is_exact_part(node.kind)) node = Node(node.parts[0]);  // terms() does this part
    if (node.kind == '>') node = Node(node.parts[1]);          // and this one
    auto sequences = make_shared<OtherSequences>();
    Indices indices = {};
    indices[TERM_INDEX] = term;
    const auto maker = [=, whole = make_shared<const Node>(std::move(node))]<class F>(const F &f, ll size) {
        Evaluator<F> evaluator{f, size, *sequences};
        evaluator.indices = indices;
        return evaluator.run(*whole).value;
    };
    return {.one = maker,
#ifdef HAS_SIMD_NTT
            .four = maker,
#endif
#ifdef HAS_EIGHT_LANES
            .eight = maker,
#endif
            .shared_work = [=] { return sequences->shared_work; }};
}

SeriesMaker read_series(const string &text, ll term) { return read_makers(text, term).one; }

SeriesInTwoMaker read_series_in_two(const string &text) {
    const Node node = read_text(text);
    if (is_exact_part(node.kind) || node.kind == '>') throw runtime_error("this can't be a power series in x and y: " + text);
    auto sequences = make_shared<OtherSequences>();
    return [=](const Field &f, ll size, Residue y) {
        Evaluator<Field> evaluator{f, size, *sequences};
        evaluator.indices[OTHER_VARIABLE] = (ll)f.remainder(y);
        return evaluator.run(node).value;
    };
}

// ---- the sequences ----

static constexpr ll SPARE = 8;  // dividing by a power of x costs some coefficients
static constexpr ll MOST_FOR_TERM = 2000;

// The m of at(m,...) for a(n)
static ll position(const Node &node, ll n, OtherSequences &sequences, Limits &limits) {
    static constexpr ll MOST = 10000000;  // a series this long takes 40 MB
    Indices indices = {};
    indices[TERM_INDEX] = n;
    const function<Node(Node)> with_values = [&](Node part) {
        for (Node &inside : part.parts) inside = with_values(inside);
        if (part.kind != 'a') return part;
        const Fraction at = calculate(part.parts[0], indices, limits);
        if (at.bottom != Num(1) || !at.top.is_small())
            throw EvalError(Failure::Internal, "an index isn't a whole number");
        return Node{'0', sequences.term((int)part.number.small(), at.top.small(), LLONG_MAX, limits), {}};
    };
    const Fraction m = calculate(with_values(node), indices, limits);
    if (m.bottom != Num(1) || m.top < Num(0)) throw EvalError(Failure::Internal, "at needs a whole number from 0 on");
    if (m.top > Num(MOST)) throw EvalError(Failure::TooLarge, "the power of x is too large");
    return m.top.small();
}

// which coefficients a(first), ..., a(last) are
static vector<ll> positions(const GeneratingFunction &row, const Node &whole, ll first, ll last, Limits &limits) {
    vector<ll> result;
    OtherSequences sequences;
    for (ll n = first; n <= last; n++)
        result.push_back(whole.kind == '>' ? position(whole.parts[0], n, sequences, limits) : row.step * n + row.shift);
    return result;
}

static vector<Num> terms(const GeneratingFunction &row, const SeriesMakers &makers, ll first, ll last, Limits &limits,
                         ll spare = SPARE) {
    if (last < first) return {};
    static constexpr ll SPARE_TO_SOLVE = 24;  // and solving an equation, up to three inside each other, needs more
    const Node whole = row.maker ? Node{' ', 0, {}} : read_text(row.text);
    const vector<ll> wanted_powers = positions(row, whole, first, last, limits);
    const ll size = *max_element(wanted_powers.begin(), wanted_powers.end()) + 1 + spare;
    vector<BigInt> denominators;
    if (row.denominator)
        for (ll m : wanted_powers) denominators.push_back(row.denominator(m, limits));

    auto modulo = [&]<class F>(const F &f, const SeriesOf<F> &c) {
        SeriesOf<F> wanted;
        for (size_t i = 0; i < wanted_powers.size(); i++) {
            const ll m = wanted_powers[i];
            typename F::Number value = c.at(m);
            for (int j = 0; j < row.factorials; j++) value = f.mul(value, f.factorial(m));
            if (row.denominator) value = f.mul(value, f.from(denominators[i]));
            wanted.push_back(value);
        }
        return wanted;
    };
    Remainders remainders{[&](const Field &f) { return modulo(f, makers.one(f, size)); }};
    remainders.shared_work = makers.shared_work;
#ifdef HAS_SIMD_NTT
    if (makers.four) remainders.four = [&](const FourField &f) { return modulo(f, makers.four(f, size)); };
#endif
#ifdef HAS_EIGHT_LANES
    if (makers.eight) remainders.eight = [&](const EightField &f) { return modulo(f, makers.eight(f, size)); };
#endif
    const char part = whole.kind;
    if (part == 'U' || part == 'D') {  // numerators or denominators
        vector<Num> wanted;
        for (auto &[top, bottom] : fractions(last - first + 1, size + SPARE_TO_SOLVE, remainders, limits))
            wanted.push_back(part == 'U' ? top : bottom);
        return wanted;
    }
    vector<BigInt> values = whole_numbers(last - first + 1, size + SPARE_TO_SOLVE, remainders, limits);
    for (size_t i = 0; i < denominators.size(); i++)
        values[i] = values[i] / big_gcd(values[i], denominators[i], limits);
    if (part == 'M') {
        const BigInt modulus = modulus_of(whole);
        for (BigInt &value : values) value = (value % modulus + modulus) % modulus;  // -1 leaves 1 when divided by 2
    }
    return {values.begin(), values.end()};
}

vector<Num> terms_of(const GeneratingFunction &row, ll first, ll last, Limits &limits) {
    if (row.maker) return terms(row, {row.maker}, first, last, limits);
    if (!uses_term_index(row.text)) return terms(row, read_makers(row.text, 0), first, last, limits);
    vector<Num> result;  // another series for each term
    for (ll n = first; n <= last; n++) result.push_back(terms(row, read_makers(row.text, n), n, n, limits)[0]);
    return result;
}

ComputeAll list_from_series(const string &text, int factorials, ll offset) {
    const GeneratingFunction row{.id = 0, .offset = offset, .largest = ANY_64_BIT, .text = text, .factorials = factorials};
    return [row](ll n, Limits &limits) { return terms_of(row, row.offset, n, limits); };
}

vector<Num> coefficients_of(const string &text, int factorials, ll term, ll first, ll last, Limits &limits) {
    const GeneratingFunction row{.id = 0, .offset = 0, .largest = last, .text = text, .factorials = factorials};
    const auto with_spare = [&](ll spare) { return terms(row, read_makers(text, term), first, last, limits, spare); };
    try {
        return with_spare(SPARE);
    }
    catch (const out_of_range &) {  // too few are left
    }
    catch (const EvalError &error) {
        if (error.kind != Failure::Internal || term <= 0) throw;
    }
    // Perhaps because the power of x depends on the term, as in 1/x^N, which looks like a division by 0 at first
    try {
        return with_spare(SPARE + 3 * clamp(term, 0LL, MOST_FOR_TERM));
    }
    catch (const out_of_range &) {
        throw EvalError(Failure::Internal, "the power series has too few coefficients");
    }
}

NativeSequence from_generating_function(const GeneratingFunction &row) {
    const string index = (row.step == 1 ? "" : std::to_string(row.step)) + "n" +
                         (row.shift > 0 ? "+" : "") + (row.shift ? std::to_string(row.shift) : "");
    string factor;
    for (int i = 0; i < row.factorials; i++) factor += index == "n" ? " times n!" : " times (" + index + ")!";
    const bool one_series = row.maker || !uses_term_index(row.text);  // for all terms, instead of one for each
    NativeSequence sequence;
    sequence.id = row.id;
    sequence.offset = row.offset;
    sequence.largest = row.largest;
    sequence.method = string(row.denominator ? "The numerator of the" : "The") + " coefficient of x^" +
                      (index == "n" ? index : "(" + index + ")") + factor + " in " + row.text +
                      (one_series ? "" : ", where N is n") +
                      (row.maker || !is_at_position(row.text) ? "" :
                       ", where at(m,y) is the coefficient of x^m in y, for N = n") +
                      (row.text.find("dirichlet(") == string::npos ? "" :
                       ", where dirichlet(n=2,...) is the product over n = 2, 3, 4, ... with x for n^(-s)") +
                      ". Calculates the power series modulo many primes, then puts the whole number back together.";
    // This reads the text again for each calculation, because threads can't share the terms that a maker keeps.
    sequence.compute = [=](const Num &n, Limits &limits) { return terms_of(row, n.small(), n.small(), limits)[0]; };
    sequence.list = [=](ll n, Limits &limits) { return terms_of(row, row.offset, n, limits); };
    sequence.slow_alone = one_series;
    return sequence;
}

// A row such as A009006,0,series,,1 1 0 1000,,1+tan(x)
// The numbers are factorials, step, shift and largest: a(n) = c(step n + shift) times (step n + shift)! to that power
NativeSequence read_generating_function(const TableRow &row) {
    if (!row.status.empty() || !row.first_terms.empty())
        throw runtime_error("a generating function has no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 4 || !all_of(numbers.begin(), numbers.end(), [](const Num &x) { return x.is_small(); }))
        throw runtime_error("a generating function needs four numbers");
    const ll factorials = numbers[0].small(), step = numbers[1].small(), shift = numbers[2].small();
    if (factorials < 0 || factorials > 2 || step < 1 || step * row.offset + shift < 0 || numbers[3] < Num(row.offset))
        throw runtime_error("a number of the generating function is out of range");
    read_series(row.formula);  // throws if it can't be read
    return from_generating_function({.id = 0, .offset = row.offset, .largest = numbers[3].small(), .text = row.formula,
                                     .factorials = (int)factorials, .step = step, .shift = shift});
}
