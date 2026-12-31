#include "native/sums_of_terms.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

#include "native/search_parts.hpp"

static constexpr ll LARGEST_SUM = 1000000000000000000;  // 10^18
static constexpr ll LARGEST_TABLE = 1 << 28;            // bytes
static constexpr ll WINDOW = 1 << 16;                   // about how many sums to look at together
static constexpr int MOST_COUNTED = 100;                // so that two counters fit in a byte

SumRule read_sum_rule(const string &text) {
    istringstream words(text);
    string count, repeats, least, most, first, formula;
    words >> count >> repeats >> least >> most >> first;
    getline(words, formula);
    SumRule rule{(int)read_ll(count), repeats == "distinct", read_ll(least), most == "-" ? LLONG_MAX : read_ll(most), read_ll(first),
                 without_spaces_around(formula)};
    if (repeats != "any" && repeats != "distinct") throw runtime_error("sums needs any or distinct");
    if (rule.count < 2 || rule.count > 50) throw runtime_error("a sum has 2 to 50 terms");
    if (rule.least_ways < 1 || rule.most_ways < rule.least_ways) throw runtime_error("the number of ways is at least 1");
    if (rule.least_ways > MOST_COUNTED || (rule.most_ways != LLONG_MAX && rule.most_ways >= MOST_COUNTED))
        throw runtime_error("it can only count up to " + to_string(MOST_COUNTED) + " ways");
    return rule;
}

// g(first), g(first + 1), ..., as many as needed
class SumsOfTerms::Terms {
public:
    Terms(const SumRule &rule, Limits &limits) : value_of(formula_in_n_and_k(rule.formula)(limits)), n(rule.first), limits(limits) {}

    // all below "high", and at least one more
    const vector<ll> &below(ll high) {
        while (values.empty() || values.back() < high) {
            limits.tick(20);
            const optional<Num> value = value_of(n++, 0);
            if (!value || !value->is_small() || value->small() < 0 || value->small() > 4 * LARGEST_SUM)
                throw EvalError(Failure::TooLarge, "a term of the sums isn't a whole number from 0 to 4 * 10^18");
            if (!values.empty() && value->small() <= values.back()) throw EvalError(Failure::Internal, "the terms of the sums don't increase");
            values.push_back(value->small());
        }
        return values;
    }

private:
    FormulaValue value_of;
    ll n;
    Limits &limits;
    vector<ll> values;
};

SumsOfTerms::~SumsOfTerms() = default;

SumsOfTerms::SumsOfTerms(const SumRule &rule, Limits &limits)
    : rule(rule), limits(limits), terms(make_shared<Terms>(rule, limits)),
      most_counted((int)(rule.most_ways == LLONG_MAX ? rule.least_ways : rule.most_ways + 1)) {}

vector<ll> SumsOfTerms::between(ll from, ll to) {
    if (to > high) {
        const vector<ll> before(lower_bound(found.begin(), found.end(), from), found.end());
        vector<ll> all = before;
        while (high < to) {
            find_more(to);
            all.insert(all.end(), lower_bound(found.begin(), found.end(), from), found.end());
        }
        found = std::move(all);
        low = from;
    }
    return {lower_bound(found.begin(), found.end(), from), lower_bound(found.begin(), found.end(), to)};
}

vector<ll> SumsOfTerms::next(ll &from, ll &to) {
    do find_more(high + 1); while (found.empty());
    from = low, to = high;
    return found;
}

// How many sums there are up to a number, roughly, if the terms were equally likely
static double sums_up_to(double terms, int count) { return exp(count * log(terms) - lgamma(count + 1)); }

// Replaces "found" by the sums of the next window. It is as large as it has to be to be worth the effort.
void SumsOfTerms::find_more(ll least_high) {
    const auto terms_below = [&](ll bound) {
        const vector<ll> &all = terms->below(bound);
        return (double)(lower_bound(all.begin(), all.end(), bound) - all.begin());
    };
    const double beginnings = sums_up_to(terms_below(max(high, 1000LL)) + 1, rule.count - 1);  // all terms but the last
    const double wide = min(max((double)WINDOW, 4 * beginnings) / density, (double)high + 65536);
    ll end = max(high + max(256LL, (ll)wide), min(least_high, 2 * high + 65536));
    if (end > LARGEST_SUM) throw EvalError(Failure::TooLarge, "the sums got too large");
    low = high;
    // a table of the number of ways, instead of going through all of them, if there would be too many
    const double steps = rule.count * terms_below(end) * (double)end / 16;
    if (rule.count > 2 && sums_up_to(terms_below(end), rule.count) > steps + 1e6) tabulate(max(end, 2 * high));
    else enumerate(end);
}

void SumsOfTerms::enumerate(ll end) {
    const vector<ll> &all = terms->below(end);
    const bool with_counters = end - low <= 1 << 22;
    vector<unsigned char> counters(with_counters ? (size_t)(end - low) : 0);
    vector<ll> sums;
    ll ways = 0;
    const auto choose = [&](const auto &self, int left, size_t from, ll sum) -> void {
        if (left == 1) {
            size_t i = from;
            if (i < all.size() && sum + all[i] < low) i = (size_t)(lower_bound(all.begin() + (ptrdiff_t)from, all.end(), low - sum) - all.begin());
            const size_t start = i;
            for (; i < all.size() && all[i] < end - sum; i++) {
                if (!with_counters) sums.push_back(sum + all[i]);
                else if (unsigned char &counter = counters[(size_t)(sum + all[i] - low)]; counter < most_counted) counter++;
            }
            ways += (ll)(i - start);
            limits.tick(10 + 2 * (ll)(i - start));
            return;
        }
        for (size_t i = from; i < all.size() && all[i] <= (end - 1 - sum) / left; i++) self(self, left - 1, rule.distinct ? i + 1 : i, sum + all[i]);
    };
    choose(choose, rule.count, 0, 0);
    found.clear();
    const auto add = [&](ll value, ll count) {
        if (count >= rule.least_ways && count <= rule.most_ways) found.push_back(value);
    };
    if (with_counters) {
        limits.tick((end - low) / 2);
        for (size_t i = 0; i < counters.size(); i++) add(low + (ll)i, counters[i]);
    }
    else {
        limits.tick(60 * (ll)sums.size());
        sort(sums.begin(), sums.end());
        for (size_t i = 0, next; i < sums.size(); i = next) {
            for (next = i; next < sums.size() && sums[next] == sums[i];) next++;
            add(sums[i], (ll)(next - i));
        }
    }
    density = max(1e-12, (double)(ways + 1) / (double)(end - low));
    high = end;
}

// Counts the ways of all numbers below "end" by adding the terms one after the other, as for the ways to give change.
void SumsOfTerms::tabulate(ll end) {
    const size_t size = (size_t)end, count = (size_t)rule.count;
    if ((ll)(size * (count + 1)) > LARGEST_TABLE) throw EvalError(Failure::TooLarge, "the sums need too much memory");
    vector<vector<unsigned char>> ways(count + 1, vector<unsigned char>(size));  // with 0, 1, ... terms
    ways[0][0] = 1;
    for (ll term : terms->below(end)) {
        if (term >= end) break;
        limits.tick((ll)count * (end - term) / 16);
        const auto add = [&](size_t j) {
            const unsigned char *from = ways[j - 1].data(), most = (unsigned char)most_counted;
            unsigned char *to = ways[j].data() + term;
            for (size_t i = 0; i < size - (size_t)term; i++) to[i] = min(most, (unsigned char)(to[i] + from[i]));
        };
        if (rule.distinct) for (size_t j = count; j > 0; j--) add(j);
        else for (size_t j = 1; j <= count; j++) add(j);
    }
    found.clear();
    for (ll value = low; value < end; value++)
        if (const ll n = ways[count][(size_t)value]; n >= rule.least_ways && n <= rule.most_ways) found.push_back(value);
    high = end;
}

// ---- one number ----

bool SumsOfTerms::can_test_one() const { return !rule.distinct && rule.least_ways == 1 && rule.most_ways == LLONG_MAX; }

bool SumsOfTerms::contains(ll value) {
    if (value < 0) return false;
    const vector<ll> &all = terms->below(value + 1);
    if (rule.count == 2) {
        ll tested = 0;
        for (size_t i = 0, j = (size_t)(upper_bound(all.begin(), all.end(), value) - all.begin()); i < j; tested++) {
            const ll sum = all[i] + all[j - 1];
            if (sum == value) return limits.tick(5 + 2 * tested), true;
            if (sum < value) i++;
            else j--;
        }
        limits.tick(5 + 2 * tested);
        return false;
    }
    if (value >= (ll)smaller.size()) fill_smaller(max(2 * value, 65536LL));
    // one term, and a sum of the others. Large terms first, because the sums of the others are denser below
    const size_t end = (size_t)(upper_bound(all.begin(), all.end(), value) - all.begin());
    for (size_t i = end; i > 0; i--)
        if (smaller[(size_t)(value - all[i - 1])]) return limits.tick(5 + 2 * (ll)(end - i)), true;
    limits.tick(5 + 2 * (ll)end);
    return false;
}

void SumsOfTerms::fill_smaller(ll size) {
    if (size > LARGEST_TABLE) throw EvalError(Failure::TooLarge, "the sums need too much memory");
    const size_t from = smaller.size();
    smaller.resize((size_t)size);
    if (!of_smaller) {
        SumRule less = rule;
        less.count--;
        of_smaller = make_unique<SumsOfTerms>(less, limits);
    }
    if (rule.count == 3) {
        for (ll value : of_smaller->between((ll)from, size)) smaller[(size_t)value] = 1;
        return;
    }
    for (size_t value = from; value < (size_t)size; value++) smaller[value] = of_smaller->contains((ll)value);
}
