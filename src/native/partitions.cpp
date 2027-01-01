// The family PT: partitions and compositions of n with rules for their parts. One engine reads a rule such as
//
//     parts=1,5,10,25,50                  ways to make change for n cents with these coins
//     parts=k^2;count<=3                  partitions into at most 3 squares
//     parts=1 mod 2;each=1                partitions into distinct odd parts
//     parts=all;kinds=2,2,1               two kinds of 1 and of 2, one kind of the other parts
//     order=composition;count=3;gcd=1     compositions into 3 parts without a common factor
//     parts=A000045;times=m<>1            partitions into Fibonacci numbers, each used 0, 2, 3, 4, ... times
//
// and the rows of PT-1 are rules for it, in partition_table() in partition_sequences.cpp. Those that partition_rules.py
// reads from names in the OEIS are rows of web/data/tables, with the kind "partition". The language is in part_rules.hpp.
//
// How it calculates:
//   - A finite set of parts without a count has a fraction of two polynomials as its generating function, such as
//     1/((1-x)(1-x^5)...). So its terms follow a linear recurrence, and a term far away needs no others.
//   - Everything else is a power series modulo many primes. Without a count, it is the product over the parts: exp of a sum
//     as in the Euler transform, or one part after the other if there are few. An even or odd number of parts comes from
//     that product with a factor -1 for each part. For other counts, there is a table of the number of ways with j parts,
//     for each j, and compositions are powers of the series of the parts.
//   - Parts that have to be there: all partitions, minus those without this part (inclusion and exclusion).
//   - A rule for the least part: go from the largest part to the smallest, and add up those that end at the right ones.
//   - If n only says how large the parts can be, as in "parts=primes where k^2<=n", a list of terms adds one part after the
//     other and takes each term when its last part is there, instead of starting again for each n.
//   - Powers of b, and parts up to n, of a number such as 10^n: see "numbers far away".
//   - Parts without a common factor: Moebius inversion over the common factor.

#include <numeric>
#include <regex>

#include "native/generating_functions.hpp"
#include "native/part_rules.hpp"

namespace {

using Count = PartRule::Count;

// ---- a finite set of parts, as a linear recurrence ----

using Polynomial = vector<BigInt>;

Polynomial times_binomial(const Polynomial &p, ll degree, int sign) {  // p (1 + sign x^degree)
    Polynomial result = p;
    result.resize(p.size() + degree);
    for (size_t i = 0; i < p.size(); i++) result[i + degree] += sign > 0 ? p[i] : -p[i];
    return result;
}

// The generating function as numerator / denominator, both with whole coefficients
pair<Polynomial, Polynomial> fraction_of(const PartRule &rule, const vector<ll> &parts) {
    Polynomial numerator{1}, denominator{1};
    if (rule.composition) {  // 1 / (1 - the sum of x^k)
        for (ll k : parts) {
            denominator.resize(max((ll)denominator.size(), k + 1));
            denominator[k] -= BigInt(1);
        }
        return {numerator, denominator};
    }
    for (ll k : parts) {
        denominator = times_binomial(denominator, k, -1);
        if (rule.each) numerator = times_binomial(numerator, k * (rule.each + 1), -1);
    }
    return {numerator, denominator};
}

struct Recurrence {
    vector<Num> coefficients, first;
};

Recurrence recurrence_of(const PartRule &rule, const vector<ll> &parts) {
    auto [numerator, denominator] = fraction_of(rule, parts);
    while (denominator.size() > 1 && denominator.back().is_zero()) denominator.pop_back();
    const size_t order = denominator.size() - 1, length = max(order, numerator.size());
    Recurrence recurrence;
    for (size_t i = 1; i <= order; i++) recurrence.coefficients.push_back(-denominator[i]);
    // the first terms: numerator / denominator, one coefficient after the other
    vector<BigInt> a(length);
    for (size_t n = 0; n < length; n++) {
        a[n] = n < numerator.size() ? numerator[n] : BigInt(0);
        for (size_t i = 1; i <= min(n, order); i++) a[n] -= denominator[i] * a[n - i];
    }
    recurrence.first.assign(a.begin(), a.end());
    return recurrence;
}

// ---- everything else, as power series modulo a prime ----

// What doesn't depend on the prime, for the partitions of up to last
struct Calculation {
    const PartRule &rule;
    ll n;     // the term, if the rule depends on it
    ll last;
    Limits &limits;
    vector<vector<ll>> groups;  // the kinds of each part, for each set that has to have a part in the partition
    vector<vector<ll>> times;   // times[k][m]: in how many ways the part k can be there m times. times[0] is for all k if
                                // it doesn't depend on k
    vector<char> by_count;      // is this number of parts allowed? Only if there is a formula for it
    vector<char> by_end;        // can this be the least or the greatest part?
    bool impossible = false;    // does a part above last have to be there?

    Calculation(const PartRule &rule, ll n, ll last, const FindSequence &find, Limits &limits)
        : rule(rule), n(n), last(last), limits(limits), groups(rule.kinds_up_to(n, last, find, limits)) {
        if (!rule.times.empty()) {
            const FormulaValue value_of = formula_in_n_and_k(rule.times)(limits);
            static const regex K("\\bk\\b");
            const bool each_part = regex_search(rule.times, K);
            for (ll k = 0; k <= (each_part ? last : 0); k++) {
                times.emplace_back();
                if (each_part && (k == 0 || all_of(groups.begin(), groups.end(), [&](const auto &g) { return !g[k]; }))) continue;
                for (ll m = 0; m * max(k, 1LL) <= last; m++) {
                    limits.tick(20);
                    const optional<Num> value = value_of(m, k);
                    if (!value || !value->is_small()) throw EvalError(Failure::Internal, "times isn't a small whole number");
                    times.back().push_back(value->small());
                }
            }
            check_required(value_of);
        }
        if (rule.count_rule == Count::Formula) by_count = values_from(rule.count_formula, 0);
        if (!rule.least.empty() || !rule.greatest.empty()) by_end = values_from(rule.least + rule.greatest, 1);
    }

    // A part that can't be left out, or can be in several ways, has to be in a list: among all numbers, there would be
    // others above last
    void check_required(const FormulaValue &value_of) {
        static constexpr ll ENOUGH = 200;  // the numbers of a rule for one part, such as if(k=3,m>=2,1), are small
        const auto list = rule.listed();
        if (list) {
            for (ll k : *list) impossible |= k > last && value_of(0, k) == Num(0);
            return;
        }
        for (ll k = 1; k <= max(last, ENOUGH); k++) {
            limits.tick(20);
            if (value_of(0, k) != Num(1)) throw EvalError(Failure::Internal, "only parts of a list can have times=0 for m=0");
        }
    }

    vector<char> values_from(const string &formula, ll first) const {
        const FormulaValue value_of = formula_in_n_and_k(formula)(limits);
        vector<char> result(last + 1);
        for (ll k = first; k <= last; k++) {
            limits.tick(20);
            const optional<Num> value = value_of(n, k);
            result[k] = !value || !value->is_zero();
        }
        return result;
    }
};

// Partitions and compositions modulo one prime, where "kinds" says how many kinds of each part there are
class Ways {
public:
    // With a scale d, a part k here stands for the part d k, see without_common_factor
    Ways(const Field &f, const Calculation &all, ll scale = 1): f(f), all(all), rule(all.rule), d(scale) {}

    Series result(ll size) const {
        if (all.impossible) return Series(size);
        Series found = with_parts_there(all.groups, size);
        if (!rule.coprime && !rule.common_factor) return found;
        Series coprime = without_common_factor(found);
        return rule.coprime ? coprime : subtract(f, found, coprime);
    }

    // For each i, the partitions of wanted[i] into parts up to most[i]: one part after the other, and each i is read off when
    // its last part is there
    Series with_bounds(ll size, const vector<ll> &wanted, const vector<ll> &most) const {
        vector<size_t> order(wanted.size());
        iota(order.begin(), order.end(), 0);
        sort(order.begin(), order.end(), [&](size_t i, size_t j) { return most[i] < most[j]; });
        const Kinds &kinds = all.groups[0];
        Series found(wanted.size()), ways(size);
        ways[0] = f.one();
        ll k = 1;
        for (size_t i : order) {
            for (; k <= most[i]; k++)
                for (ll kind = 0; kind < kinds[k]; kind++) use_part(ways, k, false);
            found[i] = ways[wanted[i]];
        }
        return found;
    }

private:
    const Field &f;
    const Calculation &all;
    const PartRule &rule;
    const ll d;
    using Kinds = vector<ll>;

    // Each of these sets has to have a part in the partition, and so do the parts in "with". So for each choice of them,
    // count those without these parts, with the sign of inclusion and exclusion.
    Series with_parts_there(const vector<Kinds> &groups, ll size) const {
        const size_t sets = groups.size() > 1 ? groups.size() : 0, conditions = sets + rule.with.size();
        Series sum(size);
        if (any_of(rule.with.begin(), rule.with.end(), [&](ll k) { return k % d != 0; })) return sum;
        for (size_t left_out = 0; left_out < (size_t)1 << conditions; left_out++) {
            Kinds kinds(size);
            for (size_t i = 0; i < groups.size(); i++)
                for (ll k = 1; k < size; k++) kinds[k] = max(kinds[k], groups[i][k]);
            bool odd = false;
            for (size_t i = 0; i < conditions; i++) {
                if (!(left_out >> i & 1)) continue;
                odd = !odd;
                if (i < sets) {  // also the parts of this set that are in another one
                    for (ll k = 1; k < size; k++)
                        if (groups[i][k]) kinds[k] = 0;
                }
                else if (rule.with[i - sets] / d < size) kinds[rule.with[i - sets] / d] = 0;
            }
            f.limits.tick(size);
            const Series found = with_counts(kinds, size);
            sum = odd ? subtract(f, sum, found) : add(f, sum, found);
        }
        return sum;
    }

    Series with_counts(const Kinds &kinds, ll size) const {
        switch (rule.count_rule) {
            case Count::Any: return any_count(kinds, size, false);
            case Count::Even:
            case Count::Odd: {
                const Series plus = any_count(kinds, size, false), minus = any_count(kinds, size, true);
                const Series sum = rule.count_rule == Count::Even ? add(f, plus, minus) : subtract(f, plus, minus);
                return scale(f, sum, f.invert(f.from(2)));
            }
            case Count::AtLeast:
                return subtract(f, any_count(kinds, size, false),
                                up_to_count(kinds, size, rule.count - 1, [&](ll j) { return j < rule.count; }));
            case Count::Exactly: return up_to_count(kinds, size, rule.count, [&](ll j) { return j == rule.count; });
            case Count::AtMost: return up_to_count(kinds, size, rule.count, [](ll) { return true; });
            case Count::Formula: {
                ll most = size - 1;
                while (most > 0 && !all.by_count[most]) most--;
                return up_to_count(kinds, size, most, [&](ll j) { return all.by_count[j] != 0; });
            }
        }
        return {};
    }

    // ---- any number of parts. If signs is true, each part has a factor -1 ----

    Series any_count(const Kinds &kinds, ll size, bool signs) const {
        if (!rule.composition) return rule.least.empty() && rule.greatest.empty() ? product(kinds, size, signs)
                                                                                  : by_end(kinds, size, signs);
        if (limits_uses()) {
            Series sum(size);
            const vector<Series> ways = table(kinds, size, size - 1);
            for (ll j = 0; j < (ll)ways.size(); j++) add_orders(sum, ways[j], j, signs && j % 2);
            return sum;
        }
        Series one(size), parts(size);
        one[0] = f.one();
        for (ll k = 1; k < size; k++) parts[k] = f.from(kinds[k]);
        return divide(f, one, signs ? add(f, one, parts) : subtract(f, one, parts));
    }

    // For compositions with a rule for how often a part is used, the table has the partitions, and each of them has as many
    // orders as j! / (m1! m2! ...) says for m1, m2, ... times the same part
    bool limits_uses() const { return rule.each || has_times(); }
    bool has_times() const { return !rule.times.empty(); }
    const vector<ll> &times_of(ll k) const { return all.times[all.times.size() > 1 ? d * k : 0]; }

    Residue signed_weight(ll weight, ll m, bool signs) const { return f.from(signs && m % 2 ? -weight : weight); }

    // Multiplies by the series of one kind of the part k. "from" is the first place above 0 that isn't 0, or lower
    void use_part(Series &a, ll k, bool signs) const {
        const ll size = (ll)a.size();
        f.limits.tick(size);
        if (!has_times()) {
            if (rule.each) {  // times 1 - y^(each + 1), then divided by 1 - y, for y = x^k or -x^k
                const ll step = k * (rule.each + 1);
                const bool plus = signs && rule.each % 2 == 0;
                for (ll i = size - 1; i >= step; i--) a[i] = plus ? f.add(a[i], a[i - step]) : f.sub(a[i], a[i - step]);
            }
            for (ll i = k; i < size; i++) a[i] = signs ? f.sub(a[i], a[i - k]) : f.add(a[i], a[i - k]);
            return;
        }
        const vector<ll> &times = times_of(k);
        vector<pair<ll, Residue>> weights;
        for (ll m = 1; m * k < size; m++)
            if (times[m]) weights.emplace_back(m * k, signed_weight(times[m], m, signs));
        const Residue none = f.from(times[0]);
        f.limits.tick(size * (ll)weights.size());
        for (ll i = size - 1; i >= 0; i--) {
            Residue sum = f.mul(a[i], none);
            for (const auto &[step, weight] : weights) {
                if (step > i) break;
                if (a[i - step]) sum = f.add(sum, f.mul(a[i - step], weight));
            }
            a[i] = sum;
        }
    }

    // log of the series of one kind of the part k, as a series in x^k
    Series log_of_part(ll k, ll length, bool signs) const {
        Series result(length);
        if (has_times()) {
            for (ll m = 0; m < length; m++) result[m] = signed_weight(times_of(k)[m], m, signs);
            return log(f, result);
        }
        for (ll j = 1; j < length; j++) result[j] = signs && j % 2 ? f.negative(f.inverse(j)) : f.inverse(j);
        if (rule.each)
            for (ll j = 1, m = rule.each + 1; j * m < length; j++) {
                const Residue part = f.inverse(j);
                result[j * m] = signs && j * m % 2 ? f.add(result[j * m], part) : f.sub(result[j * m], part);
            }
        return result;
    }

    // The product over the parts k of (1 + x^k + x^(2k) + ...)^kinds(k), or of another series for how often k is there
    Series product(const Kinds &kinds, ll size, bool signs) const {
        static constexpr ll FEW = 30;
        Series result(size);
        result[0] = f.one();
        vector<ll> parts, required;
        ll uses = 0;
        for (ll k = 1; k < size; k++) {
            if (!kinds[k]) continue;
            const bool optional = !has_times() || times_of(k)[0] == 1;
            (optional ? parts : required).push_back(k);
            if (optional) uses = min(uses + kinds[k], FEW + 1);
        }
        if (uses <= FEW) {
            for (ll k : parts)
                for (ll i = 0; i < kinds[k]; i++) use_part(result, k, signs);
        }
        else {
            const bool same = !has_times() || all.times.size() == 1;
            const Series shared = same ? log_of_part(1, size, signs) : Series();
            Series sum(size);
            for (ll k : parts) {
                const Residue c = f.from(kinds[k]);
                const Series own = same ? Series() : log_of_part(k, (size - 1) / k + 1, signs);
                const Series &part = same ? shared : own;
                for (ll j = 1; k * j < size; j++) sum[k * j] = f.add(sum[k * j], f.mul(c, part[j]));
                f.limits.tick(size / k + 1);
            }
            result = exp(f, sum);
        }
        ll least = 0;  // the sum of the parts that have to be there
        for (ll k : required) {
            if (times_of(k)[0] == 0) least += k;
            if (least >= size) return Series(size);
            for (ll i = 0; i < kinds[k]; i++) use_part(result, k, signs);
        }
        return result;
    }

    // Goes from the largest part to the smallest one. After each part that can be the least, it adds those that have it.
    Series by_end(const Kinds &kinds, ll size, bool signs) const {
        Series sum(size), now(size);
        now[0] = sum[0] = f.one();  // the partition of 0 has no least part, see "empty"
        const bool least = !rule.least.empty();
        for (ll i = 1; i < size; i++) {
            const ll k = least ? size - i : i;
            if (!kinds[k]) continue;
            const Series before = all.by_end[d * k] ? now : Series();
            for (ll kind = 0; kind < kinds[k]; kind++) use_part(now, k, signs);
            if (!all.by_end[d * k]) continue;
            for (ll m = k; m < size; m++) sum[m] = f.add(sum[m], f.sub(now[m], before[m]));
        }
        return sum;
    }

    // ---- with a rule for the number of parts ----

    // ways[j][m] for the partitions of m into j parts, for j up to "most", or fewer if more can't fit
    vector<Series> table(const Kinds &kinds, ll size, ll most) const {
        ll count = 0, left = size - 1;  // the most parts that fit
        for (ll k = 1; k <= left && count < most; k++) {
            if (!kinds[k]) continue;
            const ll limit = rule.each ? min(left / k, f_min(kinds[k], rule.each)) : left / k;
            count += limit;
            left -= limit * k;
        }
        most = min(most, count);
        static constexpr ll MOST_NUMBERS = 50000000;  // 200 MB
        if (most > MOST_NUMBERS / size) throw EvalError(Failure::TooLarge, "the table for the numbers of parts is too large");
        vector<Series> ways(most + 1, Series(size));
        ways[0][0] = f.one();
        for (ll k = size - 1; k >= 1; k--) {  // j parts of at least k are at least j k
            if (!kinds[k]) continue;
            const ll highest = min(most, (size - 1) / k);
            for (ll kind = 0; kind < kinds[k]; kind++) {
                const ll choices = has_times() ? highest : rule.each ? min(rule.each, highest) : 1;  // for how often k is there
                f.limits.tick(highest * size * choices + 1);
                if (!rule.each && !has_times()) {  // add one more k to any partition, also one that has k already
                    for (ll j = 1; j <= highest; j++)
                        for (ll m = j * k; m < size; m++) ways[j][m] = f.add(ways[j][m], ways[j - 1][m - k]);
                    continue;
                }
                // t more of the part k. From the highest j down, so that those with fewer parts don't have any yet
                for (ll j = highest; j >= 0; j--) {
                    if (has_times() && times_of(k)[0] != 1) ways[j] = ::scale(f, ways[j], f.from(times_of(k)[0]));
                    for (ll t = 1; t <= (rule.each ? min(rule.each, j) : j); t++) {
                        const ll weight = has_times() ? times_of(k)[t] : 1;
                        if (!weight) continue;
                        const bool plain = weight == 1 && (!rule.composition || t == 1);
                        const Residue factor = rule.composition ? f.mul(f.from(weight), f.inverse_factorial(t)) : f.from(weight);
                        for (ll m = j * k; m < size; m++) {
                            const Residue more = ways[j - t][m - t * k];
                            ways[j][m] = f.add(ways[j][m], plain ? more : f.mul(more, factor));
                        }
                    }
                }
            }
        }
        return ways;
    }

    static ll f_min(ll kinds, ll each) { return kinds > LLONG_MAX / each ? LLONG_MAX : kinds * each; }

    // Adds the partitions into j parts, times j!, see limits_uses
    void add_orders(Series &sum, const Series &ways, ll j, bool minus) const {
        const Residue orders = minus ? f.negative(f.factorial(j)) : f.factorial(j);
        for (size_t m = 0; m < sum.size(); m++) sum[m] = f.add(sum[m], f.mul(ways[m], orders));
    }

    Series up_to_count(const Kinds &kinds, ll size, ll most, const function<bool(ll j)> &wanted) const {
        Series sum(size);
        if (!rule.composition || limits_uses()) {
            const vector<Series> ways = table(kinds, size, most);
            for (ll j = 0; j < (ll)ways.size(); j++) {
                if (!wanted(j)) continue;
                if (rule.composition) add_orders(sum, ways[j], j, false);
                else sum = add(f, sum, ways[j]);
            }
            return sum;
        }
        Series parts(size), power(size);  // the sum of kinds(k) x^k, and its powers
        for (ll k = 1; k < size; k++) parts[k] = f.from(kinds[k]);
        if (rule.zeros) parts[0] = f.one();
        power[0] = f.one();
        if (rule.count_rule == Count::Exactly) {  // by squaring
            for (ll left = most; left; left /= 2) {
                if (left % 2) power = multiply(f, power, parts);
                if (left > 1) parts = multiply(f, parts, parts);
            }
            return power;
        }
        for (ll j = 0; j <= most; j++) {
            if (wanted(j)) sum = add(f, sum, power);
            power = multiply(f, power, parts);
            if (all_of(power.begin(), power.end(), [](Residue x) { return x == 0; })) break;
        }
        return sum;
    }

    // ---- without a common factor ----

    // Those whose parts are all multiples of a number g are those of m / g with the parts k for which g k is a part, times
    // g. So this is the sum of mu(g) times these.
    Series without_common_factor(const Series &found) const {
        const ll size = (ll)found.size();
        const bool any_parts = all.groups.size() == 1 && all_of(all.groups[0].begin() + min(size, 1LL), all.groups[0].end(),
                                                               [](ll kinds) { return kinds == 1; });
        const bool same = any_parts && (rule.times.empty() || all.times.size() == 1) && rule.with.empty() &&
                          rule.least.empty() && rule.greatest.empty();
        Series sum(size);
        sum[0] = found[0];
        for (ll factor = 1; factor < size; factor++) {
            ll mu = 1, rest = factor;
            for (ll p = 2; p * p <= rest && mu; p++)
                if (rest % p == 0) {
                    rest /= p;
                    mu = rest % p ? -mu : 0;
                }
            if (rest > 1) mu = -mu;
            f.limits.tick(size / factor + 10);
            if (!mu) continue;
            const ll length = (size - 1) / factor + 1;
            Series own;
            if (!same && factor > 1) {
                vector<Kinds> groups;
                for (const Kinds &group : all.groups) {
                    groups.emplace_back(length);
                    for (ll k = 1; k < length; k++) groups.back()[k] = group[factor * k];
                }
                own = Ways(f, all, factor).with_parts_there(groups, length);
            }
            const Series &smaller = same || factor == 1 ? found : own;
            for (ll q = 1; q < length; q++)
                sum[q * factor] = mu > 0 ? f.add(sum[q * factor], smaller[q]) : f.sub(sum[q * factor], smaller[q]);
        }
        return sum;
    }
};

// ---- the terms ----

// For the number whose partitions are counted, if it isn't a linear recurrence. With "of", one term can need a number far
// above the last one, such as 2^n, so these stop earlier. A few parts, such as squares, go that far in seconds.
constexpr ll MOST = 10000000, MOST_AT_POSITIONS = 2000000;

Num partitioned(const PartRule &rule, const Num &n, Limits &limits) {
    if (rule.of.empty()) return n;
    const optional<Num> value = formula_in_n_and_k(rule.of)(limits)(n, 0);
    if (!value || *value < Num(0)) throw EvalError(Failure::Internal, "the number to partition isn't a whole number from 0 on");
    return *value;
}

// The largest part k up to "last" with left(k) <= right(n), or < if that is the rule, for each n. Nothing if left doesn't go up with k
optional<vector<ll>> largest_parts(const PartRule::Bound &bound, ll first_n, ll last_n, ll last, Limits &limits) {
    const FormulaValue left_of = formula_in_n_and_k(bound.left)(limits), right_of = formula_in_n_and_k(bound.right)(limits);
    vector<Num> lefts{0}, rights;
    for (ll n = first_n; n <= last_n; n++) {
        limits.tick(20);
        const optional<Num> value = right_of(n, 0);
        if (!value) return nullopt;
        rights.push_back(*value);
    }
    const Num most = *max_element(rights.begin(), rights.end());
    for (ll k = 1; k <= last; k++) {
        limits.tick(20);
        const optional<Num> value = left_of(0, k);
        if (!value || (k > 1 && *value < lefts.back())) return nullopt;
        if (*value > most) break;
        lefts.push_back(*value);
    }
    vector<ll> result;
    for (const Num &right : rights) {
        const auto above = bound.strict ? lower_bound(lefts.begin() + 1, lefts.end(), right)
                                        : upper_bound(lefts.begin() + 1, lefts.end(), right);
        result.push_back(above - lefts.begin() - 1);
    }
    return result;
}

vector<ll> numbers_to_partition(const PartRule &rule, ll first, ll last, Limits &limits) {
    vector<ll> wanted;
    for (ll n = first; n <= last; n++) {
        const Num value = partitioned(rule, n, limits);
        if (value > Num(rule.of.empty() ? MOST : MOST_AT_POSITIONS))
            throw EvalError(Failure::TooLarge, "the number to partition is too large");
        wanted.push_back(value.small());
    }
    return wanted;
}

// ---- numbers far away, such as 10^n ----

bool only_product(const PartRule &rule) {  // is the generating function a product over the parts, and nothing else?
    return !rule.composition && rule.count_rule == Count::Any && rule.with.empty() && rule.least.empty() &&
           rule.greatest.empty() && !rule.coprime && !rule.common_factor;
}

// The base if the parts are all powers of a number, as in "parts=3^k", or nothing
optional<ll> base_of_powers(const PartRule &rule, ll n) {
    if (!only_product(rule) || rule.each || !rule.times.empty() || !rule.kinds.empty() || !rule.kinds_formula.empty() ||
        rule.groups.size() != 1 || rule.groups[0].size() != 1)
        return nullopt;
    const PartRule::Atom &atom = rule.groups[0][0];
    static const regex POWERS("(\\d{1,5}|n)\\^k");
    smatch match;
    if (atom.negated || !atom.where.empty() || !regex_match(atom.text, match, POWERS)) return nullopt;
    return match[1] == "n" ? n : stoll(match[1]);
}

// The partitions of m into powers of b, in about log m steps. With F(x) = 1/((1 - x)(1 - x^b)(1 - x^(b^2))...) and y = x^b,
//     1/(1 - x)^e = (1 + x + ... + x^(b-1))^e / (1 - y)^e    and    F(x) = F(y) / (1 - x).
// So in C(x) / (1 - x)^(e-1) F(x), only the terms of C(x) (1 + ... + x^(b-1))^e with the remainder m mod b count, and they
// are a new C for y and m / b, with e one larger. C has about e terms.
Num partitions_into_powers(ll b, Num m, Limits &limits) {
    if (b < 2) return 1;  // all parts are 1
    Polynomial c{1};
    for (ll e = 1; !m.is_zero(); e++) {
        for (ll i = 0; i < e; i++) {  // times 1 + ... + x^(b-1), as sums of b numbers
            const size_t before = c.size();
            limits.tick((ll)before + b);
            Polynomial sums(before + b - 1);
            BigInt sum = 0;
            for (size_t j = 0; j < sums.size(); j++) {
                if (j < before) sum += c[j];
                if (j >= (size_t)b) sum -= c[j - b];
                sums[j] = sum;
            }
            c = sums;
        }
        const Num rest = m % Num(b);
        Polynomial next;
        for (size_t j = rest.small(); j < c.size(); j += b) next.push_back(c[j]);
        if (next.empty()) next.push_back(0);
        c = next;
        m = (m - rest) / Num(b);
    }
    return Num(c[0]);
}

// The coefficient of x^m in top / bottom, where bottom starts with 1, for the binary digits of m from the last one on. With
// bottom(-x) above and below, only even powers are left below, so the odd or even ones above are enough for m / 2
// (Bostan and Mori, https://arxiv.org/abs/2008.08822).
Residue far_coefficient(const Field &f, Series top, Series bottom, const vector<char> &digits) {
    const size_t size = bottom.size();
    for (const char digit : digits) {
        top.resize(2 * size);  // for all of the products
        bottom.resize(2 * size);
        Series other = bottom;
        for (size_t i = 1; i < size; i += 2) other[i] = f.negative(other[i]);
        const Series above = multiply(f, top, other), below = multiply(f, bottom, other);
        top.assign(size, 0);
        bottom.assign(size, 0);
        for (size_t i = 0; i < size; i++) {
            top[i] = above[2 * i + digit];
            bottom[i] = below[2 * i];
        }
    }
    return top[0];
}

constexpr ll FAR_FOR_POWERS = 1000, FAR_FOR_BOUNDS = 300000;  // from here on, the series takes longer

// The term n if the number to partition is so far away that it is quicker without the ones before: if the parts are powers, or
// if n says how large they can be, as in "parts=if k<=n;of=10^n"
optional<Num> far_term(const PartRule &rule, const FindSequence &find, ll n, const Num &number, Limits &limits) {
    if (number > Num(FAR_FOR_POWERS))
        if (const auto base = base_of_powers(rule, n)) return partitions_into_powers(*base, number, limits);
    if (!(number > Num(FAR_FOR_BOUNDS)) || !only_product(rule) || !rule.times.empty()) return nullopt;
    const auto bound = rule.bound();
    if (!bound) return nullopt;
    static constexpr ll MOST_PARTS = 2000, MOST_ORDER = 20000;
    const auto most = largest_parts(*bound, n, n, MOST_PARTS, limits);
    if (!most || (*most)[0] == MOST_PARTS) return nullopt;
    const vector<ll> kinds = bound->base.kinds_up_to(n, (*most)[0], find, limits)[0];
    vector<ll> parts;
    ll order = 0;
    for (size_t k = 1; k < kinds.size(); k++) {
        if (kinds[k] > MOST_ORDER || (order += kinds[k] * (ll)k) > MOST_ORDER) return nullopt;
        parts.insert(parts.end(), kinds[k], (ll)k);
    }
    if (rule.each) return number > Num(rule.each) * Num(order) ? optional(Num(0)) : nullopt;
    vector<char> digits;
    for (Num m = number; !m.is_zero(); m = m / Num(2)) digits.push_back(!(m % Num(2)).is_zero());
    const auto remainders = [&](const Field &f) {
        Series top{f.one()}, bottom(order + 1);
        bottom[0] = f.one();
        for (ll k : parts)
            for (ll i = order; i >= k; i--) bottom[i] = f.sub(bottom[i], bottom[i - k]);
        f.limits.tick(order * (ll)parts.size());
        return Series{far_coefficient(f, top, bottom, digits)};
    };
    const ll longest = 2 * (order + 1);  // the products in far_coefficient
    return Num(whole_numbers(1, longest, remainders, limits)[0]);
}

// The first terms of these series modulo many primes, as the terms for the numbers in "wanted"
vector<Num> terms_from(const PartRule &rule, const vector<ll> &wanted, ll size, const function<Series(const Field &)> &remainders,
                       Limits &limits) {
    static constexpr ll SPARE = 8;  // for the Field: dividing by numbers a little above the size has to work
    const vector<BigInt> values = whole_numbers(wanted.size(), size + SPARE, remainders, limits);
    vector<Num> terms(values.begin(), values.end());
    if (rule.empty)
        for (size_t i = 0; i < wanted.size(); i++)
            if (wanted[i] == 0) terms[i] = *rule.empty;
    return terms;
}

// All terms at once if n only says how large the parts can be, see PartRule::bound
optional<vector<Num>> terms_with_bound(const PartRule &rule, const FindSequence &find, ll first, ll last, Limits &limits) {
    if (!only_product(rule)) return nullopt;
    const auto bound = rule.bound();
    if (!bound) return nullopt;
    const vector<ll> wanted = numbers_to_partition(rule, first, last, limits);
    const ll size = *max_element(wanted.begin(), wanted.end()) + 1;
    const auto most = largest_parts(*bound, first, last, size - 1, limits);
    if (!most) return nullopt;
    const Calculation calculation(bound->base, first, size - 1, find, limits);
    if (calculation.impossible) return nullopt;
    return terms_from(rule, wanted, size,
                      [&](const Field &f) { return Ways(f, calculation).with_bounds(size, wanted, *most); }, limits);
}

// The terms from first to last
vector<Num> terms_by_rule(const PartRule &rule, const FindSequence &find, ll first, ll last, Limits &limits) {
    if (last < first) return {};
    if (!rule.of.empty() && (base_of_powers(rule, first) || rule.bound())) {
        vector<Num> far;  // the last ones, backward
        ll near = last;
        for (; near >= first; near--) {
            const auto term = far_term(rule, find, near, partitioned(rule, near, limits), limits);
            if (!term) break;
            far.push_back(*term);
        }
        if (!far.empty()) {
            vector<Num> terms = terms_by_rule(rule, find, first, near, limits);
            terms.insert(terms.end(), far.rbegin(), far.rend());
            return terms;
        }
    }
    if (rule.each_term_alone() && first < last) {
        if (const auto terms = terms_with_bound(rule, find, first, last, limits)) return *terms;
        vector<Num> terms;
        for (ll n = first; n <= last; n++) terms.push_back(terms_by_rule(rule, find, n, n, limits)[0]);
        return terms;
    }
    const vector<ll> wanted = numbers_to_partition(rule, first, last, limits);
    const ll size = *max_element(wanted.begin(), wanted.end()) + 1;
    if (rule.is_plain()) {  // quicker with Euler's recurrence
        const vector<Num> all = all_partitions(size - 1, limits);
        vector<Num> terms;
        for (ll m : wanted) terms.push_back(all[m]);
        return terms;
    }
    const Calculation calculation(rule, first, size - 1, find, limits);
    const auto remainders = [&](const Field &f) {
        const Series all = Ways(f, calculation).result(size);
        Series found;
        for (ll m : wanted) found.push_back(all.at(m));
        return found;
    };
    return terms_from(rule, wanted, size, remainders, limits);
}

string describe(const PartRule &rule, const string &text) {
    const string start = string("Counts the ") + (rule.composition ? "compositions" : "partitions") + " with the rule " + text;
    if (rule.is_fraction())
        return start + ". Their generating function is a fraction of two polynomials, so the terms follow a linear recurrence "
                       "of order " + std::to_string(recurrence_of(rule, *rule.listed()).coefficients.size()) +
               ", which reaches a term far away without the ones before.";
    const bool parity = rule.count_rule == Count::Even || rule.count_rule == Count::Odd;
    return start + " as a power series modulo many primes" +
           (rule.count_rule == Count::Any ? rule.composition ? "" : ", the product over the parts"
            : parity                      ? ", with and without a factor -1 for each part"
                                          : ", with the number of ways for each number of parts") +
           (rule.groups.size() > 1 || !rule.with.empty() ? ", by inclusion and exclusion for the parts that have to be there" : "") +
           (rule.coprime || rule.common_factor ? ", then by Moebius inversion over the divisors" : "") +
           ", and puts the whole numbers back together.";
}

}  // namespace

NativeSequence partition_sequence(int id, ll offset, ll largest, const string &text, const FindSequence &find) {
    const auto rule = make_shared<const PartRule>(text);
    if (const auto list = rule->listed(); list && count(list->begin(), list->end(), 0)) throw runtime_error("a part can't be 0");
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = offset;
    sequence.method = describe(*rule, text);
    sequence.sources = rule->sources();
    if (rule->is_fraction()) {
        const Recurrence recurrence = recurrence_of(*rule, *rule->listed());
        sequence.compute = [recurrence, rule](const Num &n, Limits &limits) {
            return linear_recurrence_term(recurrence.coefficients, recurrence.first, partitioned(*rule, n, limits), limits);
        };
        if (!rule->of.empty()) return sequence;
        sequence.list = [recurrence, offset](ll n, Limits &limits) {  // one term after the other
            vector<Num> all = recurrence.first;
            const size_t k = recurrence.coefficients.size();
            while ((ll)all.size() <= n) {
                Num next = 0;
                for (size_t j = 1; j <= k; j++)
                    if (!recurrence.coefficients[j - 1].is_zero())
                        next = next + recurrence.coefficients[j - 1] * all[all.size() - j];
                limits.tick((ll)k);
                limits.check_digits((double)next.digits());
                all.push_back(next);
            }
            all.resize(n + 1);
            return vector<Num>(all.begin() + offset, all.end());
        };
        sequence.list_up_to = 1000000;
        return sequence;
    }
    sequence.largest = largest;
    sequence.compute = [=](const Num &n, Limits &limits) { return terms_by_rule(*rule, find, n.small(), n.small(), limits)[0]; };
    sequence.list = [=](ll n, Limits &limits) { return terms_by_rule(*rule, find, offset, n, limits); };
    sequence.slow_alone = !rule->each_term_alone() || rule->bound();  // one pass gives all terms of a list
    return sequence;
}

// A row such as A001300,0,partition,,1000000,,"parts=1,5,10,25,50": the largest n, and the rule
NativeSequence read_partition(const TableRow &row, const FindSequence &find) {
    if (!row.status.empty() || !row.first_terms.empty())
        throw runtime_error("a partition rule has no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 1 || !numbers[0].is_small() || numbers[0] < Num(row.offset))
        throw runtime_error("a partition rule needs its largest n");
    return partition_sequence(0, row.offset, numbers[0].small(), row.formula, find);  // a recurrence needs no largest n
}
