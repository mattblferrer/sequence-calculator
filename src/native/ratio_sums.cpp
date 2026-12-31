// Sums in which the ratio of a term and the one before it is a short fraction. See ratio_sums.hpp.
//
// Each term is c(k) H(k). H(k) is a product of powers such as 3^k, factorials and binomial coefficients, and c(k) of all
// the rest, which has to be small: such as 2*k+1, 1/k or A000040(k). With H(k+1) = H(k) p(k)/q(k), the sum is
//     H(first) (c(first) + p(first)/q(first) (c(first+1) + p(first+1)/q(first+1) (...)))
// Half of the terms, and then the other half, take only a few products of numbers with about as many digits as they have
// terms (binary splitting: Haible and Papanikolaou, "Fast multiprecision evaluation of series of rational numbers", 1998).
// So n terms of n digits take about n log(n)^3 steps, and not n^2.

#include "native/ratio_sums.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "num/big_math.hpp"

using namespace exact_fractions;

namespace {

struct NotSuchASum {};  // thrown inside this file only

bool depends_on(const Node &node, ll place) {
    return (node.kind == 'v' && node.number == Num(place)) ||
           any_of(node.parts.begin(), node.parts.end(), [&](const Node &part) { return depends_on(part, place); });
}

// is it s*k + c, where s and c don't depend on the index k?
bool is_linear(const Node &node, ll place) {
    if (!depends_on(node, place)) return true;
    const vector<Node> &parts = node.parts;
    switch (node.kind) {
        case 'v': return true;
        case '~': return is_linear(parts[0], place);
        case '+':
        case '-': return is_linear(parts[0], place) && is_linear(parts[1], place);
        case '*': return is_linear(parts[0], place) && is_linear(parts[1], place) &&
                         !(depends_on(parts[0], place) && depends_on(parts[1], place));
        default: return false;
    }
}

// A000108(k) = (2k)! / (k! (k+1)!), the Catalan numbers, and A000984(k) = (2k)! / k!^2
bool is_quotient_of_factorials(const Node &node) {
    return node.kind == 'a' && (node.number == Num(108) || node.number == Num(984));
}

struct Linear {  // start + slope (k - first)
    ll start, slope;
    ll at(ll step) const { return start + slope * step; }
    bool operator==(const Linear &other) const { return start == other.start && slope == other.slope; }
};

// The terms from one index to another, without H of the first of them: their sum is total / bottom. After them, H has
// changed by top / (bottom / extra), where "extra" is the product of the denominators of all c(k).
struct Piece {
    BigInt top, bottom, extra, total;
};

class Splitter {
public:
    Splitter(const Node &node, ll place, ll first, ll last, const RatioSum::Source &source, Limits &limits)
        : place(place), first(first), count(last - first + 1), source(source), limits(limits), above(count, 1), below(count, 1) {
        include(node, 1);
        if (!has_ratio) throw NotSuchASum();
        cancel();
    }

    optional<Fraction> sum() {
        if (from >= to) return nullopt;  // all are 0
        find_ratios();
        if (!worth_it()) return nullopt;
        Fraction start{1};  // H of the first term that isn't 0
        for (const auto &[node, exponent] : changing) {
            Fraction value = source.exact(*node, first + from);
            if (value.top.is_zero()) throw NotSuchASum();
            if (exponent < 0) swap(value.top, value.bottom);
            for (ll i = 0; i < abs(exponent); i++)
                start = {multiply(start.top, value.top), multiply(start.bottom, value.bottom)};
        }
        const Piece all = split(from, to, false);
        return make_fraction(multiply(start.top, all.total), multiply(start.bottom, all.bottom), limits);
    }

private:
    static constexpr ll MOST_FACTORS = 40, MOST_EXPONENT = 12;

    // Multiplies the terms by node^exponent
    void include(const Node &node, ll exponent) {
        const vector<Node> &parts = node.parts;
        limits.tick(20);
        if (!depends_on(node, place)) return change_by(node, exponent);
        switch (node.kind) {
            case '*': return include(parts[0], exponent), include(parts[1], exponent);
            case '/': return include(parts[0], exponent), include(parts[1], -exponent);
            case '~':
                for (ll i = 0; i < count && exponent % 2; i++) above[(size_t)i] = -above[(size_t)i];
                return include(parts[0], exponent);
            case '^':
                if (!depends_on(parts[1], place)) {
                    const ll times = small(source.exact(parts[1], first));
                    // x^0 is 1, also where x is a binomial coefficient that is 0
                    if (times == 0 || abs(times) > MOST_EXPONENT || abs(times * exponent) > MOST_EXPONENT) throw NotSuchASum();
                    return include(parts[0], times * exponent);
                }
                if (depends_on(parts[0], place) || !is_linear(parts[1], place)) throw NotSuchASum();
                include_power(parts[0], linear(parts[1]).slope * exponent);
                return change_by(node, exponent);
            case '!':
                if (!is_linear(parts[0], place)) throw NotSuchASum();
                include_factorial(linear(parts[0]), exponent);
                return change_by(node, exponent);
            case 'b': {
                if (exponent < 0 || !is_linear(parts[0], place) || !is_linear(parts[1], place)) throw NotSuchASum();
                const Linear upper = linear(parts[0]), lower = linear(parts[1]);
                const Linear rest{upper.start - lower.start, upper.slope - lower.slope};
                keep_where_not_negative(lower);  // the others are 0
                keep_where_not_negative(rest);
                include_ratio(upper, exponent);
                include_ratio(lower, -exponent);
                include_ratio(rest, -exponent);
                return change_by(node, exponent);
            }
            case 'a':
                if (is_quotient_of_factorials(node) && is_linear(parts[0], place)) {
                    const Linear k = linear(parts[0]);
                    include_factorial(k, -exponent);
                    include_factorial({k.start + (node.number == Num(108)), k.slope}, -exponent);
                    include_factorial({2 * k.start, 2 * k.slope}, exponent);
                    return change_by(node, exponent);
                }
                return include_small(node, exponent);
            default: return include_small(node, exponent);
        }
    }

    void change_by(const Node &node, ll exponent) { changing.push_back({&node, exponent}); }

    static ll small(const Fraction &x) {
        constexpr ll LARGEST = 1LL << 55;
        if (x.bottom != Num(1) || x.top.abs() > Num(LARGEST)) throw NotSuchASum();
        return x.top.small();
    }

    Linear linear(const Node &node) {
        const ll start = small(source.exact(node, first)), next = small(source.exact(node, first + 1));
        const Linear result{start, next - start};
        if (abs((double)result.slope) * (double)count > 1e16) throw NotSuchASum();
        return result;
    }

    void include_power(const Node &base, ll slope) {
        const Fraction x = source.exact(base, first);
        if (x.top.is_zero() || abs(slope) > MOST_FACTORS) throw NotSuchASum();
        for (ll i = 0; i < abs(slope); i++) {
            constant_above = multiply(constant_above, slope > 0 ? x.top : x.bottom);
            constant_below = multiply(constant_below, slope > 0 ? x.bottom : x.top);
        }
        has_ratio = true;
    }

    void include_factorial(const Linear &x, ll exponent) {
        if (x.start < 0 || x.at(count - 1) < 0) throw NotSuchASum();
        include_ratio(x, exponent);
    }

    // From one index to the next, x! changes by (x+1)...(x+s) for a slope s > 0, and by 1 / (x (x-1)...(x-|s|+1)) for s < 0
    void include_ratio(const Linear &x, ll exponent) {
        if (abs(x.slope * exponent) > MOST_FACTORS) throw NotSuchASum();
        vector<Linear> &factors = (x.slope > 0) == (exponent > 0) ? factors_above : factors_below;
        for (ll i = 0; i < abs(x.slope); i++) {
            const Linear factor{x.slope > 0 ? x.start + 1 + i : x.start - i, x.slope};
            for (ll j = 0; j < abs(exponent); j++) factors.push_back(factor);
        }
        has_ratio = true;
    }

    // the part of the range where x >= 0
    void keep_where_not_negative(const Linear &x) {
        if (x.slope == 0) to = x.start < 0 ? 0 : to;
        else if (x.slope > 0) from = max(from, x.start >= 0 ? 0 : (-x.start + x.slope - 1) / x.slope);
        else to = min(to, x.start < 0 ? 0 : x.start / -x.slope + 1);
    }

    // a part of c(k), where every value has to exist, also where a binomial coefficient is 0
    void include_small(const Node &node, ll exponent) {
        vector<ll> values(source.block_length);
        for (ll at = 0; at < count; at += (ll)values.size()) {
            const size_t length = (size_t)min((ll)values.size(), count - at);
            if (!source.block(node, first + at, length, values.data())) throw NotSuchASum();
            limits.tick(4 * (ll)length);
            for (size_t i = 0; i < length; i++) {
                if (exponent < 0 && values[i] == 0) throw NotSuchASum();
                Num &part = (exponent > 0 ? above : below)[(size_t)at + i];
                for (ll j = 0; j < abs(exponent); j++) part = part * Num(values[i]);
            }
        }
        has_below |= exponent < 0;
    }

    // Takes what is in both the numerator and the denominator out of the ratios, such as 2k + 2 = 2 (k + 1) over k + 1
    void cancel() {
        for (const bool is_above : {true, false}) {
            Num &constant = is_above ? constant_above : constant_below;
            for (Linear &x : is_above ? factors_above : factors_below) {
                ll common = gcd(x.start, x.slope);
                if (x.slope < 0) common = -common;
                x = {x.start / common, x.slope / common};
                constant = multiply(constant, common);
            }
        }
        for (size_t i = 0; i < factors_above.size();) {
            const auto same = std::find(factors_below.begin(), factors_below.end(), factors_above[i]);
            if (same == factors_below.end()) {
                i++;
                continue;
            }
            factors_below.erase(same);
            factors_above.erase(factors_above.begin() + (ptrdiff_t)i);
        }
        const Fraction constant = in_lowest_terms(make_fraction(constant_above, constant_below, limits), limits);
        constant_above = constant.top, constant_below = constant.bottom;
    }

    Num product_at(const vector<Linear> &factors, const Num &constant, ll step) const {
        Num result = constant;
        ll small = 1;
        for (const Linear &x : factors)
            if (ll both; !__builtin_mul_overflow(small, x.at(step), &both)) small = both;
            else result = result * Num(small), small = x.at(step);
        return result * Num(small);
    }

    void find_ratios() {
        const size_t length = (size_t)(to - from);
        ratios_above.reserve(length), ratios_below.reserve(length);
        for (ll i = from; i < to; i++) {
            // The last ratio leads to a term that isn't there, or is 0
            ratios_above.push_back(i + 1 < to ? product_at(factors_above, constant_above, i) : Num(1));
            ratios_below.push_back(i + 1 < to ? product_at(factors_below, constant_below, i) : Num(1));
        }
        limits.tick((ll)length * (10 + 2 * (ll)(factors_above.size() + factors_below.size())));
    }

    static double log_of(const Num &x) {  // log10 |x|
        return x.is_small() ? log10(abs((double)x.small())) : log10_abs(x.large());
    }

    // Are long products quicker than all terms one by one? This compares rough counts of the steps.
    bool worth_it() {
        double size = 0, ratios = 0;  // the digits of H, compared with that of the first term, and of all numbers in the ratios
        double smallest = 0, sizes = 0;
        for (size_t i = 0; i < ratios_above.size(); i++) {
            sizes += size;
            smallest = min(smallest, size);
            const double up = log_of(ratios_above[i]), down = log_of(ratios_below[i]);
            size += up - down;
            ratios += up + down;
            if (has_below) ratios += 2 * log_of(below[(size_t)from + i]);
        }
        const double terms = (double)ratios_above.size();
        limits.tick(40 * (ll)terms);
        sizes -= smallest * terms;  // the smallest term has at least one digit
        const double one_by_one = terms * 1000 + sizes / 9 * (double)(2 + changing.size());
        const double by_halves = terms * 300 + ratios / 9 * 5 * log2(terms);
        return by_halves < one_by_one && ratios < 5e7;
    }

    // These numbers can have more digits than the limit, but not many more
    BigInt multiply(const BigInt &a, const BigInt &b) const {
        tick_product((ll)a.a.size(), (ll)b.a.size(), limits);
        return a * b;
    }
    Num multiply(const Num &a, const Num &b) const {
        if (a.is_small() && b.is_small()) return a * b;
        return Num(multiply(a.to_big(), b.to_big()));
    }

    Piece split(ll start, ll end, bool needs_top) const {
        constexpr ll SHORT = 8;
        if (end - start <= SHORT) return one_by_one(start, end);
        const ll middle = start + (end - start) / 2;
        const Piece a = split(start, middle, true), b = split(middle, end, needs_top);
        Piece both;
        both.bottom = multiply(a.bottom, b.bottom);
        both.total = multiply(a.total, b.bottom) + multiply(has_below ? multiply(a.top, a.extra) : a.top, b.total);
        if (needs_top) both.top = multiply(a.top, b.top);
        both.extra = has_below && needs_top ? multiply(a.extra, b.extra) : BigInt(1);
        return both;
    }

    Piece one_by_one(ll start, ll end) const {
        Num top = 1, bottom = 1, extra = 1, total = 0;
        for (ll i = start; i < end; i++) {
            const Num &up = ratios_above[(size_t)(i - from)], &down = ratios_below[(size_t)(i - from)];
            const Num &c = above[(size_t)i], &d = below[(size_t)i];
            total = total * d + top * extra * c;
            if (has_below) extra = extra * d, bottom = bottom * d;
            total = total * down;
            bottom = bottom * down;
            top = top * up;
            limits.tick(10 + 2 * total.limbs() + bottom.limbs() + top.limbs());
        }
        return {top.to_big(), bottom.to_big(), extra.to_big(), total.to_big()};
    }

    const ll place, first, count;
    const RatioSum::Source &source;
    Limits &limits;

    vector<Num> above, below;  // c(k) for all k
    bool has_below = false;    // is one of the denominators not 1?
    vector<pair<const Node *, ll>> changing;  // the parts of H(k) and their exponents
    bool has_ratio = false;
    Num constant_above = 1, constant_below = 1;
    vector<Linear> factors_above, factors_below;  // p(k) and q(k) are the products of these, and of the constants
    ll from = 0, to = count;  // the terms that aren't 0 because of a binomial coefficient
    vector<Num> ratios_above, ratios_below;
};

// is there a power, factorial or binomial coefficient that changes, in a product?
bool may_have_ratio(const Node &node, ll place) {
    switch (node.kind) {
        case '*':
        case '/': return may_have_ratio(node.parts[0], place) || may_have_ratio(node.parts[1], place);
        case '~': return may_have_ratio(node.parts[0], place);
        case '^': return may_have_ratio(node.parts[0], place) || depends_on(node.parts[1], place);
        case '!':
        case 'b': return depends_on(node, place);
        case 'a': return is_quotient_of_factorials(node) && depends_on(node, place);
        default: return false;
    }
}

}  // namespace

optional<Fraction> RatioSum::find(const Node &node, ll place, ll first, ll last, const Source &source, Limits &limits) {
    constexpr ll MOST_TERMS = 1 << 20;  // they need up to about 200 MB
    if (last - first >= MOST_TERMS || !may_have_ratio(node, place)) return nullopt;
    try {
        return Splitter(node, place, first, last, source, limits).sum();
    }
    catch (const NotSuchASum &) {
        return nullopt;
    }
}
