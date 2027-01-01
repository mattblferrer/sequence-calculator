// Searches for numbers k with a property, that are given by a line of text in web/data/tables (kind "number"). It is in
// the column "formula", and has parts with a semicolon between them:
//
//     numbers 1; if A000010(k)=A000010(k+2)           the k with phi(k) = phi(k+2)
//     numbers 1; prime 25*4^k+1                       the k where 25 * 4^k + 1 is prime
//     values 1 n^2; nosums 2 any 1 - 1 n^2            the squares that aren't the sum of two squares above 0
//
// The first part is where the numbers k come from, in the order of the sequence. Each has a place n too:
//   numbers <k>                 n = k = this number, the next one, ...
//   values <n> <formula>        the values of a formula in n, from this n on. They have to increase
//   digits <b> <d> ...          the numbers that only have the digits d in base b
//   anydigit <b> <d> ...        the numbers that have at least one of the digits d in base b
//   powers <m>                  1 and the numbers r^m, r^(m+1), ... for r > 1
//   powerful                    the numbers where p^2 divides k if the prime p does, 1 included
//   smooth <p>                  the numbers that no prime above p divides
//   sums ...                    see below
//
// Then there can be conditions. Formulas have k and n, and all that formulas.cpp knows:
//   if <formula>                the value isn't 0, such as digitsum(k,10)=7. A fraction isn't 0 either
//   prime <formula>, composite <formula>       the value is prime, or it is above 1 and not prime
//   sums <s> <any or distinct> <least> <most> <n> <formula>
//                               k is a sum of s values of a formula in n, from this n on. "any" ones, so also with the
//                               same value several times, or only distinct ones. There are "least" to "most" ways to
//                               do so, where the order doesn't matter, and "most" can be -, for any number of ways
//   nosums ...                  k isn't one of these
//   spelled begins <letters>    the name of k in English begins with one of these letters
//   record <formula>            the value is larger than for all numbers before that have the other conditions. This is the last
//                               condition. The value can be a fraction, such as in "numbers 1; record A000203(k)/k"
//   lowrecord <formula>         the same with smaller
//
// In the end, there can be
//   give <formula>              the term, if it isn't k
//   last <n>                    the largest n, instead of the one for this kind of search
//
// The status is as for primes: "unproven" if numbers above 3.3 * 10^24 aren't proven to be prime.
//
// Numbers are tested in blocks, which is much faster, see column_formulas.hpp. Each condition can have a quick test for a
// block. It can leave some numbers open, and these are tested alone afterward, in order, only until there are enough terms.

#include <algorithm>
#include <cmath>

#include "native/column_formulas.hpp"
#include "native/search_parts.hpp"
#include "native/sums_of_terms.hpp"

namespace {

constexpr ll LARGEST_BLOCK = 32768;
constexpr ll LARGEST_NUMBER = 4000000000000000000;  // 4 * 10^18

struct Block {
    vector<ll> numbers, places;  // increasing
    ll low = 0, high = 0;        // all are in [low, high)

    bool is_dense() const { return (high - low) / 64 <= (ll)numbers.size(); }
};

using NextBlock = function<Block(ll size)>;  // about this many numbers. Without any, there are no more
using Source = function<NextBlock(Limits &limits)>;

EvalError too_large() { return EvalError(Failure::TooLarge, "a number to test got above 4 * 10^18"); }

enum Verdict : char { NO, YES, OPEN };

struct Condition {
    function<vector<char>(const Block &block)> quick;  // a verdict for each number; empty if all are open
    function<bool(ll k, ll n)> alone;
};
using MakeCondition = function<Condition(PrimeTests &primes, Limits &limits)>;

struct Search {
    Source source;
    function<ll(ll place, Limits &limits)> direct;  // the number at a place without those before it; or empty
    vector<MakeCondition> conditions;
    string record;   // the formula whose value has to be larger than all before, or smaller if it is low; empty without that
    bool low = false;
    string formula;  // for the terms; empty if they are k
    bool unproven = false;
};

// ---- sources ----

Source all_numbers(ll first) {
    if (first < 0) throw runtime_error("the numbers start at 0 or above");
    return [=](Limits &limits) -> NextBlock {
        return [&limits, k = first](ll size) mutable {
            limits.tick(size);
            Block block;
            block.low = k, block.high = k + size;
            for (; k < block.high; k++) block.numbers.push_back(k);
            block.places = block.numbers;
            return block;
        };
    };
}

Source values_of(const string &text) {
    const size_t space = text.find(' ');
    if (space == string::npos) throw runtime_error("values needs the first n and a formula");
    const ll first = read_ll(text.substr(0, space));
    const auto formula = formula_in_n_and_k(text.substr(space + 1));
    return [=](Limits &limits) -> NextBlock {
        return [&limits, value_of = formula(limits), n = first, before = -1LL](ll size) mutable {
            Block block;
            for (; size > 0; size--, n++) {
                limits.tick(20);
                const optional<Num> value = value_of(n, 0);
                if (!value || *value < Num(0)) throw EvalError(Failure::Internal, "a value to test isn't a whole number from 0 on");
                if (*value > Num(LARGEST_NUMBER)) {
                    if (block.numbers.empty()) throw too_large();
                    break;
                }
                if (value->small() <= before) throw EvalError(Failure::Internal, "the values to test don't increase");
                before = value->small();
                block.numbers.push_back(before), block.places.push_back(n);
            }
            block.low = block.numbers.front(), block.high = before + 1;
            return block;
        };
    };
}

Source sums_of(const SumRule &rule) {
    return [=](Limits &limits) -> NextBlock {
        return [sums = make_shared<SumsOfTerms>(rule, limits), n = 0LL](ll) mutable {
            Block block;
            block.numbers = sums->next(block.low, block.high);
            for (size_t i = 0; i < block.numbers.size(); i++) block.places.push_back(++n);
            return block;
        };
    };
}

// Numbers by their digits. The one at a place is found by going down from its first digit.
class DigitSet {
public:
    DigitSet(const vector<ll> &numbers, bool any) : base(numbers[0]), any(any) {
        if (base < 2 || base > 1000) throw runtime_error("the base is 2 to 1000");
        wanted.resize((size_t)base);
        for (size_t i = 1; i < numbers.size(); i++) {
            if (numbers[i] < 0 || numbers[i] >= base) throw runtime_error("a digit is too large");
            wanted[(size_t)numbers[i]] = 1;
        }
        chosen = count(wanted.begin(), wanted.end(), 1);
        if (any ? chosen == 0 : chosen == wanted[0]) throw runtime_error("a digit above 0 is missing");
        for (int digits = 0; digits <= 64; digits++) {
            const i128 all = power_up_to(any ? base : chosen, digits);
            enough.push_back(all);
            missing.push_back(!any || all == MANY ? 0 : power_up_to(base - chosen, digits));
        }
    }

    optional<ll> at(ll place) const {  // place 1 is the smallest one, which can be 0. Nothing if it is too large
        if (wanted[0] && --place == 0) return 0;
        int digits = 1;
        for (i128 all; place > (all = first_digit_from(1, digits)); digits++) {
            place -= (ll)all;
            if (digits > 63) return nullopt;
        }
        i128 value = 0;
        bool has_one = !any;
        for (; digits > 0; digits--) {
            ll digit = value == 0 ? 1 : 0;
            for (;; digit++) {
                const i128 all = with_first(digit, digits - 1, has_one);
                if (place <= all) break;
                place -= (ll)all;
            }
            value = value * base + digit;
            has_one = has_one || wanted[(size_t)digit];
            if (value > LARGEST_NUMBER) return nullopt;
        }
        return (ll)value;
    }

private:
    static constexpr i128 MANY = (i128)4 * LARGEST_NUMBER;

    static i128 power_up_to(ll x, int exponent) {
        i128 result = 1;
        while (exponent-- > 0) result = min(MANY, result * x);
        return result;
    }

    // how many ways there are for so many more digits
    i128 rest(int digits, bool has_one) const {
        return has_one ? enough[(size_t)digits] : enough[(size_t)digits] - missing[(size_t)digits];
    }
    i128 with_first(ll digit, int more, bool has_one) const {
        const bool fits = wanted[(size_t)digit];
        return any || fits ? rest(more, has_one || fits) : 0;
    }
    i128 first_digit_from(ll digit, int digits) const {
        i128 sum = 0;
        for (; digit < base; digit++) sum = min(MANY, sum + with_first(digit, digits - 1, !any));
        return sum;
    }

    ll base;
    bool any;  // is one wanted digit enough?
    vector<char> wanted;
    ll chosen;
    vector<i128> enough, missing;  // for each number of digits, how many ways there are, and how many have no wanted digit
};

Source with_digits(const DigitSet &set) {
    return [=](Limits &limits) -> NextBlock {
        return [&limits, set, n = 0LL](ll size) mutable {
            limits.tick(200 * size);
            Block block;
            for (optional<ll> k; size > 0 && (k = set.at(n + 1)); size--) block.places.push_back(++n), block.numbers.push_back(*k);
            if (block.numbers.empty()) throw too_large();
            block.low = block.numbers.front(), block.high = block.numbers.back() + 1;
            return block;
        };
    };
}

// Numbers that are listed for one range after the other
Source in_ranges(const function<vector<ll>(ll low, ll high, Limits &limits)> &between, const function<ll(ll low, ll size)> &end_after) {
    return [=](Limits &limits) -> NextBlock {
        return [=, &limits, low = 1LL, n = 0LL](ll size) mutable {
            Block block;
            while (block.numbers.empty()) {
                if (low >= LARGEST_NUMBER) throw too_large();
                block.low = low, block.high = low = min(LARGEST_NUMBER, end_after(low, size));
                block.numbers = between(block.low, block.high, limits);
            }
            limits.tick(20 * (ll)block.numbers.size());
            sort(block.numbers.begin(), block.numbers.end());
            block.numbers.erase(unique(block.numbers.begin(), block.numbers.end()), block.numbers.end());
            for (size_t i = 0; i < block.numbers.size(); i++) block.places.push_back(++n);
            return block;
        };
    };
}

Source powers_from(ll least) {
    if (least < 2 || least > 60) throw runtime_error("the exponent is 2 to 60");
    // the largest r with r^m < high
    const auto root_below = [](ll high, ll m) {
        const auto fits = [=](ll r) {
            i128 power = 1;
            for (ll i = 0; i < m && power < high; i++) power *= r;
            return power < high;
        };
        ll r = max(1LL, (ll)pow((double)high, 1.0 / (double)m) - 2);  // not above it
        while (fits(r + 1)) r++;
        return r;
    };
    const auto between = [=](ll low, ll high, Limits &limits) {
        vector<ll> numbers;
        if (low == 1) numbers.push_back(1);
        for (ll m = least; m <= 62; m++) {
            limits.tick(200);
            for (ll r = max(2LL, root_below(low, m) + (low > 1)); r <= root_below(high, m); r++) {
                ll power = 1;
                for (ll i = 0; i < m; i++) power *= r;
                limits.tick(m);
                numbers.push_back(power);
            }
        }
        return numbers;
    };
    // so many more r for the smallest m
    return in_ranges(between, [=](ll low, ll size) {
        i128 power = 1;
        const ll r = root_below(low + 1, least) + size;
        for (ll i = 0; i < least && power < LARGEST_NUMBER; i++) power *= r;
        return (ll)min((i128)LARGEST_NUMBER, power);
    });
}

// Each is a^2 b^3 for one squarefree b
Source powerful_numbers() {
    const auto between = [](ll low, ll high, Limits &limits) {
        vector<ll> numbers;
        for (ll b = 1; (i128)b * b * b < high; b++) {
            limits.tick(60);
            bool squarefree = true;
            for (ll d = 2; d * d <= b && squarefree; d++) squarefree = b % (d * d) != 0;
            if (!squarefree) continue;
            const ll cube = b * b * b;
            ll a = max(1LL, (ll)sqrt((double)low / (double)cube) - 1);
            while ((i128)a * a * cube < low) a++;
            for (; (i128)a * a * cube < high; a++) limits.tick(2), numbers.push_back(a * a * cube);
        }
        return numbers;
    };
    return in_ranges(between, [](ll low, ll size) {
        const i128 a = (i128)sqrt((double)low) + size / 2 + 2;  // there are about 2.17 sqrt(x) up to x
        return (ll)min((i128)LARGEST_NUMBER, a * a);
    });
}

Source smooth_numbers(ll most) {
    if (most < 2 || most > 100) throw runtime_error("the largest prime is 2 to 100");
    const auto between = [=](ll low, ll high, Limits &limits) {
        vector<ll> numbers{1};  // all below high
        for (ll p = 2; p <= most; p = next_prime(p))
            for (size_t i = 0; i < numbers.size(); i++) {  // also those that this adds
                limits.tick(4);
                if (numbers[i] <= (high - 1) / p) numbers.push_back(numbers[i] * p);
            }
        erase_if(numbers, [=](ll k) { return k < low; });
        return numbers;
    };
    return in_ranges(between, [](ll low, ll size) { return low == 1 ? max(1000LL, size) : low > LARGEST_NUMBER / 8 ? LARGEST_NUMBER : 8 * low; });
}

void read_source(const SearchPart &part, Search &search) {
    if (part.name == "numbers") search.source = all_numbers(part.numbers(1, 1)[0]);
    else if (part.name == "values") search.source = values_of(part.text);
    else if (part.name == "powers") search.source = powers_from(part.numbers(1, 1)[0]);
    else if (part.name == "powerful" && part.text.empty()) search.source = powerful_numbers();
    else if (part.name == "smooth") search.source = smooth_numbers(part.numbers(1, 1)[0]);
    else if (part.name == "sums") search.source = sums_of(read_sum_rule(part.text));
    else if (part.name == "digits" || part.name == "anydigit") {
        const DigitSet set(part.numbers(2), part.name == "anydigit");
        search.source = with_digits(set);
        search.direct = [set](ll place, Limits &limits) {
            limits.tick(300);
            const optional<ll> k = set.at(place);
            return k ? *k : throw too_large();
        };
    }
    else throw runtime_error("unknown source " + part.name);
}

// ---- conditions ----

// "wants" says if a known value fits
vector<char> verdicts(const ColumnFormula &formula, const Block &block, Limits &limits, const function<bool(ll top, ll bottom)> &wants) {
    const Column values = formula.at(block.numbers, block.places, block.low, block.high, limits);
    vector<char> result(block.numbers.size());
    for (size_t i = 0; i < result.size(); i++) result[i] = !values.is_known(i) ? OPEN : wants(values.top_at(i), values.bottom_at(i)) ? YES : NO;
    return result;
}

MakeCondition if_formula(const string &text) {
    const auto formula = formula_in_n_and_k(text);
    const auto column = ColumnFormula::read(text);
    return [=](PrimeTests &, Limits &limits) {
        Condition condition;
        if (column) condition.quick = [&limits, column](const Block &block) {
            return verdicts(*column, block, limits, [](ll top, ll) { return top != 0; });
        };
        condition.alone = [value_of = formula(limits)](ll k, ll n) {
            const optional<Num> value = value_of(n, k);
            return !value || !value->is_zero();
        };
        return condition;
    };
}

MakeCondition if_prime(const string &text, bool wanted) {
    const auto formula = formula_in_n_and_k(text);
    const auto column = ColumnFormula::read(text);
    return [=](PrimeTests &primes, Limits &limits) {
        Condition condition;
        if (column) condition.quick = [&limits, column, wanted](const Block &block) {
            return verdicts(*column, block, limits, [&limits, wanted](ll top, ll bottom) {
                limits.tick(100);
                return bottom == 1 && top > 1 && is_prime(top) == wanted;
            });
        };
        condition.alone = [&primes, value_of = formula(limits), wanted](ll k, ll n) {
            const optional<Num> value = value_of(n, k);
            return value && (wanted ? primes.prime(*value, k) : primes.composite(*value));
        };
        return condition;
    };
}

MakeCondition if_sum(const SumRule &rule, bool wanted) {
    return [=](PrimeTests &, Limits &limits) {
        const auto sums = make_shared<SumsOfTerms>(rule, limits);
        const auto testing = make_shared<SumsOfTerms>(rule, limits);  // it needs other tables for that
        Condition condition;
        condition.quick = [=](const Block &block) {
            // One number of three or more terms is quick to test if it is a sum, because the first few ways to try are enough
            if (sums->can_test_one() && (rule.count > 2 || !block.is_dense())) return vector<char>(block.numbers.size(), OPEN);
            vector<char> result(block.numbers.size(), wanted ? NO : YES);
            const vector<ll> fitting = sums->between(block.low, block.high);
            size_t j = 0;
            for (size_t i = 0; i < result.size(); i++) {
                while (j < fitting.size() && fitting[j] < block.numbers[i]) j++;
                if (j < fitting.size() && fitting[j] == block.numbers[i]) result[i] = wanted ? YES : NO;
            }
            return result;
        };
        condition.alone = [=](ll k, ll) { return testing->contains(k) == wanted; };
        return condition;
    };
}

// The first letter of the name of k in English. It only depends on the digits at the front: "one hundred", "twenty
// million".
char first_letter(ll k) {
    while (k >= 1000) k /= 1000;
    if (k >= 100) k /= 100;
    if (k >= 20) k = k / 10 + 18;  // 20 for twenty, 21 for thirty, ...
    return "zottffssentettffssenttffssen"[k];
}

MakeCondition if_spelled(const string &text) {
    const size_t space = text.find(' ');
    if (space == string::npos || text.substr(0, space) != "begins") throw runtime_error("spelled needs begins and letters");
    const string letters = text.substr(space + 1);
    return [=](PrimeTests &, Limits &limits) {
        Condition condition;
        condition.alone = [=](ll k, ll) { return letters.find(first_letter(k)) != string::npos; };
        condition.quick = [=, &limits](const Block &block) {
            limits.tick(20 * (ll)block.numbers.size());
            vector<char> result;
            for (ll k : block.numbers) result.push_back(letters.find(first_letter(k)) != string::npos ? YES : NO);
            return result;
        };
        return condition;
    };
}

MakeCondition read_condition(const SearchPart &part) {
    if (part.name == "if") return if_formula(part.text);
    if (part.name == "prime" || part.name == "composite") return if_prime(part.text, part.name == "prime");
    if (part.name == "sums" || part.name == "nosums") return if_sum(read_sum_rule(part.text), part.name == "sums");
    if (part.name == "spelled") return if_spelled(part.text);
    throw runtime_error("unknown condition " + part.name);
}

// ---- records ----

// Finds the values that are larger than all before them, or smaller. Conditions of a number are only tested if its value would
// be a record, because most aren't one.
class Records {
public:
    Records(const string &text, bool low, Limits &limits): limits(limits), column(ColumnFormula::read(text)), top_of(formula_in_n_and_k("numerator(" + text + ")")(limits)),
                                                            bottom_of(formula_in_n_and_k("denominator(" + text + ")")(limits)), low(low) {}

    void start(const Block &block) {
        values = nullopt;
        if (column) values = column->at(block.numbers, block.places, block.low, block.high, limits);
    }

    // for the i-th number of the block, which is k at place n
    bool is_record(size_t i, ll k, ll n, const function<bool()> &fits) {
        limits.tick(5);
        if (values && values->is_known(i) && best_top.is_small() && best_bottom.is_small()) {
            const ll top = values->top_at(i), bottom = values->bottom_at(i);
            if (has_one && !is_better((i128)top * best_bottom.small(), (i128)best_top.small() * bottom)) return false;
            if (!fits()) return false;
            best_top = top, best_bottom = bottom;
            return has_one = true;
        }
        Num top, bottom = 1;
        if (values && values->is_known(i)) top = values->top_at(i), bottom = values->bottom_at(i);
        else {
            if (!fits()) return false;  // first, because the formula may only make sense for these
            top = *top_of(n, k), bottom = *bottom_of(n, k);
        }
        if (has_one && !is_better(top * best_bottom, best_top * bottom)) return false;
        if (values && values->is_known(i) && !fits()) return false;
        best_top = top, best_bottom = bottom;
        return has_one = true;
    }

private:
    template <class Value>
    bool is_better(const Value &value, const Value &before) const { return low ? value < before : before < value; }

    Limits &limits;
    optional<ColumnFormula> column;
    FormulaValue top_of, bottom_of;
    bool low, has_one = false;
    Num best_top = 0, best_bottom = 1;
    optional<Column> values;
};

// ---- the sequence ----

Num term_from(const FormulaValue &formula, ll k, ll n) {
    if (!formula) return k;
    const optional<Num> value = formula(n, k);
    if (!value) throw EvalError(Failure::Internal, "the formula doesn't give a whole number here");
    return *value;
}

// Leaves the numbers of a block that fit, except that some conditions can still be open for them: bit i for the i-th one
vector<unsigned> keep_quickly(Block &block, const vector<Condition> &conditions) {
    vector<unsigned> open(block.numbers.size());
    for (size_t c = 0; c < conditions.size() && !block.numbers.empty(); c++) {
        if (!conditions[c].quick) {
            for (unsigned &bits : open) bits |= 1u << c;
            continue;
        }
        const vector<char> result = conditions[c].quick(block);
        size_t kept = 0;
        for (size_t i = 0; i < result.size(); i++) {
            if (result[i] == NO) continue;
            block.numbers[kept] = block.numbers[i], block.places[kept] = block.places[i];
            open[kept++] = open[i] | (result[i] == OPEN ? 1u << c : 0);
        }
        block.numbers.resize(kept), block.places.resize(kept), open.resize(kept);
    }
    return open;
}

vector<Num> run(const Search &search, const function<FormulaValue(Limits &)> &give, ll count, bool all, Limits &limits) {
    PrimeTests primes(search.unproven, limits);
    vector<Condition> conditions;
    for (const MakeCondition &make : search.conditions) conditions.push_back(make(primes, limits));
    const FormulaValue formula = give ? give(limits) : nullptr;
    optional<Records> records;
    if (!search.record.empty()) records.emplace(search.record, search.low, limits);
    const NextBlock next = search.source(limits);
    vector<Num> terms;
    ll found = 0;
    for (ll size = 256;; size = min(2 * size, LARGEST_BLOCK)) {
        Block block = next(size);
        const vector<unsigned> open = keep_quickly(block, conditions);
        if (records && !block.numbers.empty()) records->start(block);
        for (size_t i = 0; i < block.numbers.size(); i++) {
            const ll k = block.numbers[i], n = block.places[i];
            const auto fits = [&] {
                for (size_t c = 0; open[i] >> c; c++)
                    if (open[i] >> c & 1 && !conditions[c].alone(k, n)) {
                        primes.forget();
                        return false;
                    }
                return primes.proven();  // only now, because a proof takes longer than all other conditions
            };
            if (records ? !records->is_record(i, k, n, fits) : !fits()) continue;
            found++;
            if (all || found == count) terms.push_back(term_from(formula, k, n));
            if (found == count) return terms;
        }
    }
}

string method_text(const vector<SearchPart> &parts) {
    string text = "Goes through the numbers in blocks, and keeps those that fit: ";
    for (size_t i = 0; i < parts.size(); i++)
        if (parts[i].name != "last") text += (i ? "; " : "") + parts[i].name + " " + parts[i].text;
    return text + ".";
}

}  // namespace

NativeSequence read_number_search(const TableRow &row) {
    if (!row.status.empty() && row.status != "unproven") throw runtime_error("the status of a search is unproven or empty");
    const vector<SearchPart> parts = read_search(row.formula);
    auto search = make_shared<Search>();
    search->unproven = row.status == "unproven";
    read_source(parts[0], *search);
    optional<ll> last;
    for (size_t i = 1; i < parts.size(); i++) {
        if (parts[i].name == "give") search->formula = parts[i].text;
        else if (parts[i].name == "last") last = parts[i].numbers(1, 1)[0];
        else {
            if (last || !search->formula.empty()) throw runtime_error("a condition comes after give or last");
            if (!search->record.empty()) throw runtime_error("a condition comes after record");
            if (parts[i].name == "record" || parts[i].name == "lowrecord") {
                formula_in_n_and_k(parts[i].text);  // so that one that can't be read is an error now
                search->record = parts[i].text, search->low = parts[i].name == "lowrecord";
                continue;
            }
            search->conditions.push_back(read_condition(parts[i]));
        }
    }
    if (search->conditions.size() > 30) throw runtime_error("there are too many conditions");
    const ll offset = row.offset;
    const function<FormulaValue(Limits &)> give = search->formula.empty() ? nullptr : formula_in_n_and_k(search->formula);

    NativeSequence sequence;
    sequence.offset = offset;
    sequence.largest = last.value_or(offset + 999999);
    if (*sequence.largest < offset) throw runtime_error("the largest n is too small");
    sequence.proven = !search->unproven;
    sequence.list = [=](ll n, Limits &limits) { return run(*search, give, n - offset + 1, true, limits); };
    if (search->direct && search->conditions.empty() && search->record.empty()) {
        if (!last) sequence.largest = 1000000000000000;
        sequence.list_up_to = 1000000;
        sequence.compute = [=](const Num &n, Limits &limits) {
            const ll place = n.small() - offset + 1;
            return term_from(give ? give(limits) : nullptr, search->direct(place, limits), place);
        };
        sequence.method = "Finds the digits of the n-th number by counting the numbers with each beginning: " + row.formula + ".";
        return sequence;
    }
    sequence.compute = [=](const Num &n, Limits &limits) { return run(*search, give, n.small() - offset + 1, false, limits).back(); };
    sequence.slow_alone = true;
    sequence.method = method_text(parts);
    if (search->unproven)
        sequence.method += " Numbers above 3.3 * 10^24 pass the Baillie-PSW test, which isn't a proof that they are prime.";
    return sequence;
}
