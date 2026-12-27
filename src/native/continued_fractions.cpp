// The family CF: the terms of the continued fraction of a constant, a0 + 1/(a1 + 1/(a2 + ...)), and the numerators and
// denominators of its convergents. The rows are in web/data/tables, made by scripts/continued_fractions.py. The same rows
// can have an expansion into unit fractions instead, see unit_fractions.cpp.

#include <cmath>
#include <regex>

#include "native/constants.hpp"
#include "native/native.hpp"
#include "native/unit_fractions.hpp"

enum class Part { Terms, Numerators, Denominators, UnitFractions };

struct ContinuedFraction {
    Part part;
    ll offset;
    ll start;  // which one is the first in the sequence: 0 for a0, or for a0 / 1. The convergents can start at -2.
    string expression;  // see constants.hpp
    UnitFractions kind = UnitFractions::Engel;  // for unit fractions
};

// Lochs: a decimal place gives 0.97 terms of the continued fraction for almost all numbers, so a term needs this many.
static constexpr double PLACES_FOR_A_TERM = 1.0306;
static constexpr ll MOST_TERMS = 150000;       // Euclid's algorithm takes about 3 seconds for them
// Where terms get larger and larger, such as for tanh(1/7), one of 100,000 needs 10 places
static constexpr double PLACES_FOR_A_GROWING_TERM = 10;
static constexpr ll MOST_GROWING_TERMS = 40000;
static constexpr ll MOST_CONVERGENTS = 20000;  // all of them together have 100 million digits

// a0, a1, ..., until there are "count". Starts again with more places until all of them are certain.
static vector<Num> terms_of(const string &expression, ll count, Limits &limits) {
    double places = PLACES_FOR_A_TERM * (double)count + 3 * sqrt((double)count) + 50;  // enough for most constants
    while (true) {
        limits.check_digits(places);
        const vector<Num> terms =
            continued_fraction(evaluate(expression, Precision::at_least((ll)places, limits)), (size_t)count);
        if ((ll)terms.size() == count) return terms;
        // Some constants have much larger terms than others. The number of terms so far says how many places are needed.
        const double wanted = 1.05 * places * (double)count / (double)max<size_t>(terms.size(), 1);
        places = min(max(wanted, 1.2 * places), 4 * places);
    }
}

// Those of e^(1/k), tan(1/k) and tanh(1/k) go up in a pattern, such as 2, 1, 1, 4, 1, 1, 6, 1, 1, 8 for e. If e or one of
// these functions of a fraction is in the expression, the terms can be like that. With pi or a logarithm, or in
// another function, there is no pattern: e + pi and exp(e) are like most numbers. Roots are different: that of e^(1/k) is
// e^(1/(2 k)).
static bool can_grow(const string &expression) {
    static const regex GROWING("\\b(e\\b|(exp|tan|tanh)\\(-?[0-9]+(/[0-9]+)?\\))");
    static const regex OTHERS("\\b(pi|log|gamma|phi|zeta3|catalan)\\b");
    static const regex FUNCTION_OF_MORE("\\b(?!sqrt|cbrt|root)[A-Za-z][A-Za-z0-9]*\\((?!-?[0-9]+(/[0-9]+)?\\))");
    return regex_search(expression, GROWING) && !regex_search(expression, OTHERS) && !regex_search(expression, FUNCTION_OF_MORE);
}

// How many terms are practical
static ll most_terms(const string &expression, ll places) {
    if (!can_grow(expression)) return min((ll)((double)places / PLACES_FOR_A_TERM), MOST_TERMS);
    return min((ll)((double)places / PLACES_FOR_A_GROWING_TERM), MOST_GROWING_TERMS);
}

static ll index_of(const ContinuedFraction &fraction, ll n) { return n - fraction.offset + fraction.start; }

// p(-2) = 0, p(-1) = 1 and p(k) = a(k) p(k-1) + p(k-2) for the numerators. The denominators are the same with 1 and 0.
// Calls use(k, p(k)) for k = -2, -1, ..., last.
static void convergents(const ContinuedFraction &fraction, ll last, const function<void(ll k, Num &&p)> &use, Limits &limits) {
    const vector<Num> terms = last < 0 ? vector<Num>() : terms_of(fraction.expression, last + 1, limits);
    Num before = fraction.part == Part::Numerators ? 0 : 1, now = Num(1) - before;
    use(-2, Num(before));
    use(-1, Num(now));
    for (ll k = 0; k <= last; k++) {
        limits.tick(now.limbs() + terms[k].limbs());
        Num next = terms[k] * now + before;
        before = std::move(now);
        now = next;
        use(k, std::move(next));
    }
}

static bool has_terms(const ContinuedFraction &fraction) {
    return fraction.part == Part::Terms || fraction.part == Part::UnitFractions;
}

static vector<Num> first_terms(const ContinuedFraction &fraction, ll count, Limits &limits) {
    if (fraction.part == Part::Terms) return terms_of(fraction.expression, count, limits);
    return unit_fractions(fraction.expression, fraction.kind, count, limits);
}

static Num one(const ContinuedFraction &fraction, ll n, Limits &limits) {
    const ll index = index_of(fraction, n);
    if (has_terms(fraction)) return first_terms(fraction, index + 1, limits).back();
    Num result;
    convergents(fraction, index, [&](ll k, Num &&p) { if (k == index) result = std::move(p); }, limits);
    return result;
}

static vector<Num> all(const ContinuedFraction &fraction, ll n, Limits &limits) {
    const ll index = index_of(fraction, n);
    if (has_terms(fraction)) {
        vector<Num> terms = first_terms(fraction, index + 1, limits);
        terms.erase(terms.begin(), terms.begin() + fraction.start);
        return terms;
    }
    vector<Num> result;
    convergents(fraction, index, [&](ll k, Num &&p) { if (k >= fraction.start && k <= index) result.push_back(std::move(p)); },
                limits);
    return result;
}

// "numerators -2" in the column "coefficients" says what the sequence has, and which one is the first
static void read_part(const string &text, ContinuedFraction &fraction) {
    const size_t space = text.find(' ');
    const string name = text.substr(0, space);
    if (name == "terms") fraction.part = Part::Terms;
    else if (name == "numerators") fraction.part = Part::Numerators;
    else if (name == "denominators") fraction.part = Part::Denominators;
    else if (name == "Engel" || name == "Pierce" || name == "Egyptian") {
        fraction.part = Part::UnitFractions;
        fraction.kind = name == "Engel" ? UnitFractions::Engel : name == "Pierce" ? UnitFractions::Pierce : UnitFractions::Egyptian;
    }
    else throw runtime_error("a continued fraction needs terms, numerators or denominators");
    size_t used = 0;
    const string start = space == string::npos ? "" : text.substr(space + 1);
    if (!start.empty()) fraction.start = stoll(start, &used);
    if (start.empty() || used != start.size() || fraction.start < (has_terms(fraction) ? 0 : -2) || fraction.start > 9)
        throw runtime_error("the start of a continued fraction isn't practical");
}

NativeSequence read_continued_fraction(const TableRow &row) {
    if (!row.status.empty() || !row.first_terms.empty())
        throw runtime_error("a continued fraction has no status and no first terms");
    if (row.formula.empty()) throw runtime_error("it has no expression");
    ContinuedFraction fraction{Part::Terms, row.offset, 0, row.formula};
    read_part(row.coefficients, fraction);
    const Practical known = practical(row.formula);
    ll most = most_terms(row.formula, known.places);
    string method = "Computes " + row.formula + " with a bound for the error, ";
    if (fraction.part == Part::UnitFractions) {
        most = most_unit_fractions(row.formula, fraction.kind, known.places);
        method += "and expands it into unit fractions as long as all numbers within the bounds have the same terms. If they "
                  "are too few, it starts again with more places.";
    }
    else {
        method += "and the continued fractions of both bounds with Euclid's algorithm. The terms that both have in common are "
                  "certain. If they are too few, it starts again with more places.";
    }
    if (!has_terms(fraction)) {
        most = min(most, MOST_CONVERGENTS);
        method += " The convergents follow from the terms.";
    }
    return {.offset = row.offset, .largest = row.offset - fraction.start + most - 1,
            .compute = [fraction](const Num &n, Limits &limits) { return one(fraction, n.small(), limits); },
            .method = method + known.method,
            .list = [fraction](ll n, Limits &limits) { return all(fraction, n, limits); },
            .slow_alone = true};
}
