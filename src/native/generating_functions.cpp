// Terms of a sequence from its generating function. See generating_functions.hpp.

#include <map>
#include <set>

#include "native/expressions.hpp"
#include "native/generating_functions.hpp"
#include "num/big_math.hpp"

// ---- the functions ----

static vector<FunctionName> series_functions() {
    vector<FunctionName> all = NUMBER_FUNCTIONS;
    for (const FunctionName &function : vector<FunctionName>{
             {"exp(", 'e', 1}, {"log(", 'l', 1}, {"sqrt(", 'q', 1}, {"sin(", 's', 1}, {"cos(", 'c', 1}, {"tan(", 't', 1},
             {"sinh(", 'S', 1}, {"cosh(", 'C', 1}, {"eta(", 'h', 1}, {"euler(", 'E', 1}, {"reverse(", 'r', 1},
             {"sum(n=", '&', 2}})
        all.push_back(function);
    return all;
}

// Euler: the product of 1 - y^k is 1 - y - y^2 + y^5 + y^7 - ..., with the exponents k (3k - 1) / 2 for k = 0, 1, -1, ...
static Series eta_product(const Field &f, const Series &y) {
    size_t degree = 0;
    for (size_t i = 0; i < y.size(); i++) {
        if (y[i] == 0) continue;
        if (degree || i == 0) throw EvalError(Failure::Internal, "eta needs a multiple of a power of x");
        degree = i;
    }
    Series result(y.size());
    if (y.empty()) return result;
    result[0] = f.one();
    if (!degree) return result;
    for (ll k = 1;; k++) {
        const ll low = k * (3 * k - 1) / 2;
        if (low * (ll)degree >= (ll)y.size()) return result;
        for (ll exponent : {low, low + k}) {
            if (exponent * (ll)degree >= (ll)y.size()) continue;
            const Residue value = f.power(y[degree], exponent);
            result[exponent * degree] = k % 2 ? f.negative(value) : value;
        }
    }
}

// A000084, series-parallel networks with n unlabeled edges: https://oeis.org/A000084
// Without the last step, in series or in parallel, there are g(n) of them, the same number for both. So S = 2g - x, and
// a network is any multiset of those: 1 + S is the Euler transform of g. (Riordan and Shannon, 1942.)
// With s = 1 + S, n s(n) is the sum of c(k) s(n - k) for k = 1 to n, where c(k) is the sum of d g(d) over the divisors d
// of k. For k = n, that has n g(n) = n s(n) / 2 in it, which goes to the left side.
static Series networks(const Field &f, ll size) {
    Series s(size), c(size);
    s[0] = f.one();
    for (ll n = 1; n < size; n++) {
        Residue sum = c[n];  // so far only from the divisors below n
        for (ll k = 1; k < n; k++) sum = f.add(sum, f.mul(c[k], s[n - k]));
        f.limits.tick(n);
        s[n] = n == 1 ? f.one() : f.mul(f.mul(sum, f.from(2)), f.inverse(n));
        const Residue part = n == 1 ? f.one() : f.mul(s[n], f.mul(f.from(n), f.inverse(2)));  // n g(n)
        for (ll k = n; k < size; k += n) c[k] = f.add(c[k], part);
    }
    s[0] = 0;
    return s;
}

// ---- calculating ----

namespace {
struct Evaluator {
    const Field &f;
    const ll size;
    const map<int, vector<Num>> &sequences;  // the terms of the sequences in the text, at their index
    Num n = 0;  // in a sum

    Series constant(const Num &top, const Num &bottom = 1) const {
        Series result(size);
        result[0] = f.divide(f.from(top), f.from(bottom));
        return result;
    }

    Fraction number(const Node &node) const {
        if (node.has_x) throw EvalError(Failure::Internal, "an exponent has an x in it");
        return calculate(node, n, f.limits);
    }

    Series sequence(int id) const {
        if (id == 84) return networks(f, size);
        Series result;
        for (const Num &term : sequences.at(id)) result.push_back(f.from(term));
        return result;
    }

    // e^(iy), from which the sine and cosine follow: p - 1 is a multiple of 4, so there is an i with i^2 = -1
    Series turned(const Series &y) const { return exp(f, scale(f, y, f.imaginary_unit())); }
    // (e^y + sign e^-y) / divisor
    Series half_sum(const Series &up, int sign, Residue divisor) const {
        const Series down = divide(f, constant(1), up);
        return scale(f, sign > 0 ? add(f, up, down) : subtract(f, up, down), f.invert(divisor));
    }
    Series sine(const Series &y) const {
        return half_sum(turned(y), -1, f.mul(f.from(2), f.imaginary_unit()));
    }
    Series cosine(const Series &y) const { return half_sum(turned(y), 1, f.from(2)); }

    Series sum(const Node &from, const Node &term) const {
        Series total(size);
        for (Num at = number(from).top;; at = at + 1) {
            const Series next = Evaluator{f, size, sequences, at}.run(term);
            if (all_of(next.begin(), next.end(), [](Residue x) { return x == 0; })) return total;
            total = add(f, total, next);
        }
    }

    Series run(const Node &node) const {
        if (!node.has_x) {
            const Fraction value = number(node);
            return constant(value.top, value.bottom);
        }
        if (node.kind == '&') return sum(node.parts[0], node.parts[1]);
        if (node.kind == 'A') return sequence((int)node.number.small());
        if (node.kind == 'x') {
            Series result(size);
            if (size > 1) result[1] = f.one();
            return result;
        }
        const Series y = run(node.parts[0]);
        switch (node.kind) {
            case '~': return scale(f, y, f.from(-1));
            case '+': return add(f, y, run(node.parts[1]));
            case '-': return subtract(f, y, run(node.parts[1]));
            case '*': return multiply(f, y, run(node.parts[1]));
            case '/': return divide(f, y, run(node.parts[1]));
            case '^': {
                const Fraction exponent = number(node.parts[1]);
                if (!exponent.top.is_small() || !exponent.bottom.is_small())
                    throw EvalError(Failure::TooLarge, "a number got far too large");
                return power(f, y, exponent.top.small(), exponent.bottom.small());
            }
            case 'e': return exp(f, y);
            case 'l': return log(f, y);
            case 'q': return power(f, y, 1, 2);
            case 's': return sine(y);
            case 'c': return cosine(y);
            case 't': return divide(f, sine(y), cosine(y));
            case 'S': return half_sum(exp(f, y), -1, f.from(2));
            case 'C': return half_sum(exp(f, y), 1, f.from(2));
            case 'h': return eta_product(f, y);
            case 'E': return euler_transform(f, y);
            case 'r': return reverse(f, y);
            default: throw EvalError(Failure::Internal, "the generating function has something that isn't a series");
        }
    }
};
}  // namespace

static void find_sequences(const Node &node, set<int> &found) {
    if (node.kind == 'A' && node.number != Num(84)) found.insert((int)node.number.small());
    for (const Node &part : node.parts) find_sequences(part, found);
}

static vector<Num> terms_by_index(int id, ll size, Limits &limits) {
    const NativeSequence *native = find_native(id);
    if (!native || native->offset < 0) throw EvalError(Failure::Internal, "a sequence in the formula isn't there");
    vector<Num> terms(min(size, native->offset));
    if (native->list && size > native->offset) {
        for (const Num &term : native->list(size - 1, limits)) terms.push_back(term);
    }
    while ((ll)terms.size() < size) terms.push_back(compute_native(*native, (ll)terms.size(), limits));
    return terms;
}

SeriesMaker read_series(const string &text) {
    const Node node = read_expression(text, series_functions(), true);
    set<int> used;
    find_sequences(node, used);
    // The terms of other sequences are the same for every prime, so they are kept from the first one on.
    auto sequences = make_shared<map<int, vector<Num>>>();
    return [=](const Field &f, ll size) {
        for (int id : used) {
            vector<Num> &terms = (*sequences)[id];
            if ((ll)terms.size() < size) terms = terms_by_index(id, size, f.limits);
        }
        Series result = Evaluator{f, size, *sequences}.run(node);
        return result;
    };
}

// ---- the sequences ----

static vector<Num> terms(const GeneratingFunction &row, const SeriesMaker &maker, ll first, ll last, Limits &limits) {
    static constexpr ll SPARE = 8;  // dividing by a power of x costs some coefficients
    const ll size = row.step * last + row.shift + 1 + SPARE;
    vector<BigInt> denominators;
    if (row.denominator)
        for (ll n = first; n <= last; n++) denominators.push_back(row.denominator(row.step * n + row.shift, limits));

    auto remainders = [&](const Field &f) {
        const Series c = maker(f, size);
        Series wanted;
        for (ll n = first; n <= last; n++) {
            const ll m = row.step * n + row.shift;
            Residue value = c.at(m);
            for (int i = 0; i < row.factorials; i++) value = f.mul(value, f.factorial(m));
            if (row.denominator) value = f.mul(value, f.from(denominators[n - first]));
            wanted.push_back(value);
        }
        return wanted;
    };
    vector<BigInt> values = whole_numbers(last - first + 1, size, remainders, limits);
    for (size_t i = 0; i < denominators.size(); i++)
        values[i] = values[i] / big_gcd(values[i], denominators[i], limits);
    return {values.begin(), values.end()};
}

NativeSequence from_generating_function(const GeneratingFunction &row) {
    const string index = (row.step == 1 ? "" : std::to_string(row.step)) + "n" +
                         (row.shift > 0 ? "+" : "") + (row.shift ? std::to_string(row.shift) : "");
    string factor;
    for (int i = 0; i < row.factorials; i++) factor += index == "n" ? " times n!" : " times (" + index + ")!";
    NativeSequence sequence;
    sequence.id = row.id;
    sequence.offset = row.offset;
    sequence.largest = row.largest;
    sequence.method = string(row.denominator ? "The numerator of the" : "The") + " coefficient of x^" +
                      (index == "n" ? index : "(" + index + ")") + factor + " in " + row.text +
                      ". Calculates the power series modulo many primes, then puts the whole number back together.";
    // A new maker for each calculation, because threads can't share the terms that one keeps.
    auto make = [row] { return row.maker ? row.maker : read_series(row.text); };
    sequence.compute = [=](const Num &n, Limits &limits) {
        return terms(row, make(), n.small(), n.small(), limits)[0];
    };
    sequence.list = [=](ll n, Limits &limits) { return terms(row, make(), row.offset, n, limits); };
    return sequence;
}
