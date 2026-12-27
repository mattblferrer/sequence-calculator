// Expansions of a constant x into a sum of unit fractions, for the rows of web/data/tables with "Engel", "Pierce" or
// "Egyptian" where a continued fraction has "terms":
//   Engel     x = 1/a1 + 1/(a1 a2) + 1/(a1 a2 a3) + ...  where each a is ceiling(1/x), and then x becomes a x - 1
//   Pierce    x = 1/a1 - 1/(a1 a2) + 1/(a1 a2 a3) - ...  where each a is floor(1/x), and then x becomes 1 - a x
//   Egyptian  x = 1/a1 + 1/a2 + 1/a3 + ...               where each a is ceiling(1/x), and then x becomes x - 1/a
// The first two are defined in A006784 and A006275. The third is the greedy algorithm of Fibonacci and Sylvester, as in
// A224230. A Pierce expansion only works below 1, so the entries of larger numbers begin with a 1 for each whole one.

#include <cmath>
#include <regex>

#include "native/constants.hpp"
#include "native/unit_fractions.hpp"

// The product of the first n terms of Engel and Pierce expansions is about e^(n^2 / 2) for almost all numbers, see
// Erdos and Shallit, "New bounds on the length of finite Pierce and Engel series", 1991. That many places are needed.
static constexpr double PLACES_FOR_SQUARE = 0.2171;
static constexpr ll MOST_TERMS = 2050;  // with more, they need over a million places, the usual limit
// The terms of Egyptian fractions double their length with each step, and so do those of the Pierce expansions of
// quadratic irrationals.
static constexpr ll MOST_DOUBLING_TERMS = 24;

// How much of x is certain: it is between (value - error) and (value + error), both divided by "one"
namespace {
struct Rest {
    BigInt value, error, one;
};
}

static int size_of(const BigInt &x) { return (int)x.a.size(); }

// floor(1 / x), or ceiling(1 / x), if it is the same for all numbers between the bounds. Empty if not.
static optional<BigInt> inverse(const Rest &x, bool up, Limits &limits) {
    const BigInt low = x.value - x.error, high = x.value + x.error;
    if (low.sign <= 0) return nullopt;
    auto divide = [&](const BigInt &one, const BigInt &by) {
        tick_division(one, by, limits);
        return up ? (one + by - BigInt(1)) / by : one / by;
    };
    // The first few limbs more than the answer has are almost always enough
    const int unused = size_of(low) - (size_of(x.one) - size_of(low)) - 4;
    if (unused > 0) {
        BigInt result = divide(x.one.shift(-unused), high.shift(-unused) + BigInt(1));
        if (result == divide(x.one.shift(-unused), low.shift(-unused))) return result;
    }
    BigInt result = divide(x.one, high);
    if (result == divide(x.one, low)) return result;
    return nullopt;
}

// The last limbs of a value are as uncertain as the error, so they can go
static void shorten(Rest &x) {
    const int unused = size_of(x.error) - 3;
    if (unused <= 0) return;
    x = {x.value.shift(-unused), x.error.shift(-unused) + BigInt(2), x.one.shift(-unused)};
}

// Engel and Pierce steps together: x becomes factor x - whole
namespace {
struct Steps {
    BigInt factor = 1, whole = 0;
};
}

// Adds the terms that are certain, up to "most" in total. It changes x, and says what it did.
static Steps expand_directly(Rest &x, bool engel, vector<Num> &terms, size_t most, Limits &limits) {
    Steps steps;
    while (terms.size() < most) {
        optional<BigInt> term = inverse(x, engel, limits);
        if (!term) break;
        limits.tick(size_of(x.value) * size_of(*term));
        const BigInt product = x.value * *term;
        x.value = engel ? product - x.one : x.one - product;
        x.error = x.error * *term;
        shorten(x);
        steps.whole = steps.whole * *term + BigInt(1);
        steps.factor = steps.factor * *term;
        if (!engel) steps.whole = -steps.whole, steps.factor = -steps.factor;
        terms.push_back(std::move(*term));
    }
    return steps;
}

// The first terms that are certain, up to "most". The first limbs of x are enough for several steps, which are then done
// on all of x at once.
static vector<Num> expand(Rest x, bool engel, size_t most, Limits &limits) {
    vector<Num> terms;
    if (!engel) {
        for (; x.value - x.error >= x.one; x.value -= x.one) terms.push_back(1);
        if (x.value + x.error >= x.one) return terms;
    }
    while (terms.size() < most) {
        const int zeros = size_of(x.one) - size_of(x.value), unused = size_of(x.one) - 12 * zeros - 30;
        if (unused < size_of(x.one) / 2) {
            expand_directly(x, engel, terms, most, limits);
            break;
        }
        Rest first{x.value.shift(-unused), x.error.shift(-unused) + BigInt(2), x.one.shift(-unused)};
        const size_t before = terms.size();
        const Steps steps = expand_directly(first, engel, terms, most, limits);
        if (terms.size() == before) break;
        x.value = multiply(x.value, steps.factor, limits) - steps.whole.shift(size_of(x.one) - 1);
        x.error = x.error * steps.factor.abs_val();
        shorten(x);
    }
    terms.resize(min(terms.size(), most));
    return terms;
}

static vector<Num> egyptian(Rest x, size_t most, Limits &limits) {
    vector<Num> terms;
    while (terms.size() < most) {
        optional<BigInt> term = inverse(x, true, limits);
        if (!term) break;
        tick_division(x.one, *term, limits);
        x.value -= x.one / *term;
        x.error += BigInt(1);
        terms.push_back(std::move(*term));
    }
    return terms;
}

vector<Num> unit_fractions(const string &expression, UnitFractions kind, ll count, Limits &limits) {
    double places = 1.05 * PLACES_FOR_SQUARE * (double)count * (double)count + 5 * (double)count + 50;
    while (true) {
        limits.check_digits(places);
        const Real x = evaluate(expression, Precision::at_least((ll)places, limits));
        vector<Num> terms;
        if (x.error < 1e290) {
            const Rest whole{x.value, rounded_up(x.error), BigInt(1).shift(x.precision.limbs)};
            terms = kind == UnitFractions::Egyptian ? egyptian(whole, (size_t)count, limits)
                                                    : expand(whole, kind == UnitFractions::Engel, (size_t)count, limits);
        }
        if ((ll)terms.size() == count) return terms;
        const double part = (double)count / (double)max<size_t>(terms.size(), 1);
        places *= min(max(1.1 * part * part, 1.3), 4.0);
    }
}

static bool is_quadratic(const string &expression) {  // only one square root, with whole numbers
    static const regex ROOT("sqrt\\([0-9/]+\\)|phi");
    const string rest = regex_replace(expression, ROOT, "", regex_constants::format_first_only);
    return rest != expression && rest.find_first_of("abcdefghijklmnopqrstuvwxyzGFL") == string::npos;
}

ll most_unit_fractions(const string &expression, UnitFractions kind, ll places) {
    if (kind == UnitFractions::Egyptian || (kind == UnitFractions::Pierce && is_quadratic(expression)))
        return min((ll)log2((double)max(places, 4LL)) + 4, MOST_DOUBLING_TERMS);
    // About 5 seconds for each constant that was tried, because it is only needed once
    return max(min((ll)sqrt(6.5 * (double)places / PLACES_FOR_SQUARE), MOST_TERMS), 1LL);
}
