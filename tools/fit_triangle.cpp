// fit_triangle: finds out which of the formulas for T(n,k) suggested for a triangle or array gives all of its known terms,
// with which layout, and up to which index the calculation is practical. For scripts/triangles.py.
//
// usage: fit_triangle [--quick] < suggestions      --quick doesn't look for the largest index
//
// Each line is about one sequence, with tabs in between: its A-number, the offset, the terms with spaces in between, the
// layouts to try with ; in between, and one or more formulas in the language of src/native/triangle_formulas.hpp:
//     binomial(n,k)                            to try with all of the layouts
//     rows 0 0 2*n|n*k                         only with this one
//     |T(n-1,k)+T(n-1,k-1)|k=0?1|k=n?1         with other values under conditions, which the entry states too
//     [x^n]x^N/(1-x)^(N+1)                     a power series. Its conditions can also have power series after the ?
//     [x^n*y^k]1/(1-x-x*y)                     one in two variables
//     rows 0 0 n|b(n,i)=...;b(n,k)             a program, see programs.hpp. The ends of the rows can be programs too. If there is a
//                                              short formula for them, the answer has that
// Of these conditions, it only takes those that are needed, and that hold for all known terms. Up to MOST_GIVEN entries at
// the start may be different, because recurrences often begin later. They are part of the answer.
//
// The answer has the same order:
//     A007318<tab>fits<tab>rows 0 0 n<tab>0<tab>binomial(n,k)     the layout with the largest index, how many terms come
//                                                                 first, and the formula
//     A000001<tab>none<tab>the reason
// A formula without earlier entries comes before a power series, that before a recurrence, and a program is the last, unless
// the later one gets further. Among equal ones, it takes the one with the least work.
//
// usage: fit_triangle --tables DIR < suggestions      the other sequences in the formulas can also be in DIR/tables
//        fit_triangle --layouts DIR                   prints the A-number, the offset and the layout of all native sequences.
//                                                   The layout is empty for one that isn't a triangle

#include <algorithm>
#include <atomic>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

#include "known_sequences.hpp"
#include "native/generating_functions.hpp"
#include "native/triangle_formulas.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. See fit_formula.cpp.
static constexpr double WORK_AT_LARGEST = 1e8, WORK_FOR_KNOWN_TERMS = 5e9, WORK_TO_COMPARE = 2e7, WORK_FOR_PAIRS = 6e8;
// Less for programs: there are thousands, and each of these steps takes longer
static constexpr double PROGRAM_AT_LARGEST = 2e7, PROGRAM_FOR_KNOWN_TERMS = 5e8;
static constexpr size_t COMPARED = 80;  // terms to tell quickly if a formula could be the sequence
static constexpr ll MOST_GIVEN = 10;    // terms before the formula holds: the first four rows of a triangle
static constexpr ll SPARE = 12;         // terms that the formula has to give, at the very least
static constexpr ll FAR = 1000000;      // a formula that gets here is good enough not to try another kind

static unique_ptr<const Known> known_sequences;  // only with --tables

// Calls the function with limits on the work and the digits.
template <class Function>
static auto limited(double most_work, Function function) {
    const Limits *self = nullptr;
    Limits limits([&self] { return self ? (double)self->work() : 0; }, most_work, 1000000);
    self = &limits;
    return function(limits);
}

// The first terms of the other sequences, to compare many layouts and formulas without calculating them each time
class FirstTerms {
public:
    const NativeSequence *find(int id) {
        Entry *entry;
        {
            const lock_guard guard(lock);
            entry = &entries[id];
        }
        call_once(entry->once, [&] { entry->sequence = with_first_terms(id); });
        return entry->sequence ? &*entry->sequence : nullptr;
    }

private:
    struct Entry {
        once_flag once;
        optional<NativeSequence> sequence;
    };

    static optional<NativeSequence> with_first_terms(int id) {
        const NativeSequence *original = known_sequences->find()(id);
        if (!original) return nullopt;
        if (!original->list && !original->slow_alone) {  // is it quick anyway?
            try {
                limited(QUICK_TERM, [&](Limits &limits) { return original->compute(Num(original->offset + 500), limits); });
                return *original;
            }
            catch (const EvalError &) {
            }
        }
        NativeSequence copy;
        copy.id = id;
        copy.offset = original->offset;
        copy.layout = original->layout;
        auto terms = make_shared<vector<Num>>();
        for (const ll count : {2000, 500, 150, 60}) {
            const ll last = min(original->offset + count - 1, original->largest.value_or(LLONG_MAX));
            try {
                limited(WORK_TO_COMPARE, [&](Limits &limits) {
                    terms->clear();
                    if (original->list) return void(*terms = original->list(last, limits));
                    const ComputeOne several = compute_several(*original);
                    for (ll n = original->offset; n <= last; n++) terms->push_back(several(Num(n), limits));
                });
                break;
            }
            catch (const EvalError &) {
                terms->clear();
            }
        }
        copy.compute = [terms, offset = copy.offset](const Num &n, Limits &) {
            const Num place = n - Num(offset);
            if (place >= Num((ll)terms->size())) throw EvalError(Failure::TooLarge, "it needs too many terms of another sequence");
            return (*terms)[(size_t)place.small()];
        };
        return copy;
    }

    static constexpr double QUICK_TERM = 3000;
    mutex lock;
    map<int, Entry> entries;
};

// For the comparisons with the first terms
static const FindSequence &find_other() {
    static FirstTerms first;
    static const FindSequence find = known_sequences ? FindSequence([](int id) { return first.find(id); }) : FindSequence(find_native);
    return find;
}

struct Border {
    EntryFormula condition, value;
    string text;  // "k=0,1", as the start of an if
};

struct Suggestion {
    string layout, formula;
    vector<string> borders;
};

struct Sequence {
    int id;
    ll offset;
    vector<Num> terms;
    vector<string> layouts;
    vector<Suggestion> suggestions;
    string answer;
};

enum class Kind { Formula, Series, Recurrence, Program };

struct Candidate {
    string layout, formula;
    ll before;
    Kind kind;
    double work;  // for the terms that were compared
};

static vector<string> split(const string &text, char separator) {
    vector<string> parts;
    istringstream items(text);
    for (string item; getline(items, item, separator);) parts.push_back(item);
    return parts;
}

static Sequence read_line(const string &line) {
    const vector<string> fields = split(line, '\t');
    if (fields.size() < 5 || fields[0].size() != 7) throw runtime_error("bad line: " + line.substr(0, 80));
    Sequence sequence{stoi(fields[0].substr(1)), stoll(fields[1]), read_numbers(fields[2]), split(fields[3], ';'), {}, ""};
    for (size_t i = 4; i < fields.size(); i++) {
        vector<string> parts = split(fields[i], '|');
        if (parts.size() == 1) parts.insert(parts.begin(), "");
        sequence.suggestions.push_back({parts[0], parts[1], {parts.begin() + 2, parts.end()}});
    }
    return sequence;
}

static vector<Border> read_borders(const vector<string> &texts) {
    vector<Border> borders;
    for (const string &text : texts) {
        const size_t middle = text.find('?');
        if (middle == string::npos) throw runtime_error("a condition without a value");
        const string condition = text.substr(0, middle), value = text.substr(middle + 1);
        try {
            borders.push_back({EntryFormula(condition, find_other()), EntryFormula(value, find_other()), condition + "," + value});
        }
        catch (const exception &) {  // one that can't be read isn't used
        }
    }
    return borders;
}

// What a formula gives, or nothing where it fails, such as by dividing by 0
template <class Function>
static optional<Num> value_or_nothing(Function function) {
    try {
        return function();
    }
    catch (const EvalError &error) {
        if (error.kind == Failure::Time) throw;
        return nullopt;
    }
}

// Does the formula give the first terms with this layout, except for a few at the start and under some of the conditions?
static optional<Candidate> compare(const Sequence &sequence, const string &layout_text, const string &text, const EntryFormula &formula,
                                   const vector<Border> &borders, Limits &limits) {
    const vector<Num> &terms = sequence.terms;
    const Layout layout(layout_text, find_other());
    FromKnownEntries entries(layout, formula, terms);
    vector<FromKnownEntries> values;  // of the conditions
    for (const Border &border : borders) values.emplace_back(layout, border.value, terms);
    const ll count = (ll)min(COMPARED, terms.size());
    ll before = 0, by_formula = 0;
    vector<char> useful(borders.size());
    vector<ll> last_wrong(borders.size(), -1);
    for (ll i = 0; i < count; i++) {
        const Num &term = terms[(size_t)i];
        const bool right = value_or_nothing([&] { return entries.at(i, limits); }) == term;
        by_formula += right;
        bool explained = right;
        const auto [n, k] = entries.entry(i, limits);
        for (size_t j = 0; j < borders.size(); j++) {
            const optional<Num> holds = value_or_nothing([&] { return borders[j].condition.at(n, k, limits); });
            if (!holds || holds->is_zero()) continue;
            if (value_or_nothing([&] { return values[j].at(i, limits); }) != term) last_wrong[j] = i;
            else if (!right) explained = true;
        }
        if (explained) continue;
        if (i >= MOST_GIVEN) return nullopt;
        before = i + 1;
    }
    // A condition can only be used if it is right from the first term on that the formula has to give. Which ones are needed?
    for (ll i = 0; i < count; i++) {
        if (i < before || value_or_nothing([&] { return entries.at(i, limits); }) == terms[(size_t)i]) continue;
        const auto [n, k] = entries.entry(i, limits);
        bool explained = false;
        for (const bool already : {true, false})  // first those that are needed anyway
            for (size_t j = 0; j < borders.size() && !explained; j++) {
                if ((bool)useful[j] != already || last_wrong[j] >= before) continue;
                const optional<Num> holds = value_or_nothing([&] { return borders[j].condition.at(n, k, limits); });
                if (!holds || holds->is_zero()) continue;
                useful[j] = explained = true;
            }
        if (explained) continue;
        if (i >= MOST_GIVEN) return nullopt;
        before = i + 1;
    }
    if (count - before < SPARE || by_formula < SPARE) return nullopt;
    string all = text;
    bool recurrence = entries.has_entries();
    for (size_t j = borders.size(); j-- > 0;) {
        if (!useful[j]) continue;
        all = "if(" + borders[j].text + "," + all + ")";
        recurrence |= values[j].has_entries();
    }
    const Kind kind = formula.is_program() ? Kind::Program : recurrence ? Kind::Recurrence : Kind::Formula;
    return Candidate{layout_text, all, before, kind, (double)limits.work()};
}

// The coefficients of a power series, to compare the start of a sequence with many layouts. They are only calculated modulo
// a prime, which is quicker, and also tells at once that a fraction isn't the term. gives_all looks at the numbers.
class Coefficients {
public:
    virtual ~Coefficients() = default;
    virtual bool is(const Num &term, const Layout::Entry &entry, Limits &limits) = 0;
    // Are the rows the coefficients of polynomials, those of x^k or y^k?
    virtual bool has_polynomials() const = 0;
    // The exponents of the first and the last coefficient that isn't 0 in the one for n. Nothing if it is 0 or too long
    virtual optional<pair<ll, ll>> ends_of(ll n, Limits &limits) = 0;
    virtual string with_exponent(const string &place) const = 0;  // the formula with something else instead of k

protected:
    static ll remainder(const Num &number, ll prime) {
        const ll left = (number % Num(prime)).small();
        return left < 0 ? left + prime : left;
    }
};

class SeriesValues : public Coefficients {
public:
    explicit SeriesValues(const string &formula)
        : series(*SeriesOfLines::read(formula)), power(series.power), other(series.other), exact(is_exact_part(series.text)) {
        read_series(series.text);  // throws if it can't be read
    }

    bool is(const Num &term, const Layout::Entry &entry, Limits &limits) override {
        const Num where = power.at(entry.n, entry.k, limits), which = other.at(entry.n, entry.k, limits);
        if (!where.is_small() || !which.is_small() || where.small() > MOST_COEFFICIENTS) return false;
        const ll exponent = where.small(), line = which.small();
        if (exponent < 0) return term.is_zero();
        Line &known = lines[line];
        if (!known.fails && exponent >= known.size) calculate(known, line, max(exponent + 1, 2 * known.size), limits);
        if (known.fails) return false;
        return exact ? known.numbers[(size_t)exponent] == term : known.remainders[(size_t)exponent] == remainder(term, known.prime);
    }

    bool has_polynomials() const override { return series.power == "k" && series.other == "n"; }
    string with_exponent(const string &place) const override {
        return (series.factorials ? place + "!" : "") + "[x^" + place + ",N=n]" + series.text;
    }

    optional<pair<ll, ll>> ends_of(ll line, Limits &limits) override {
        Line &known = lines[line];
        for (ll size = 64; size <= MOST_COEFFICIENTS; size *= 2) {
            if (known.fails) return nullopt;
            if (known.size < size) calculate(known, line, size, limits);
            if (known.fails) return nullopt;
            ll first = -1, last = -1;
            for (ll i = 0; i < known.size; i++) {
                if (exact ? known.numbers[(size_t)i].is_zero() : known.remainders[(size_t)i] == 0) continue;
                last = i;
                if (first < 0) first = i;
            }
            if (last >= 0 && last < known.size / 2) return pair(first, last);
        }
        return nullopt;
    }

private:
    static constexpr ll MOST_COEFFICIENTS = 2000, SPARE_COEFFICIENTS = 32;

    struct Line {
        bool fails = false;
        ll size = 0, prime = 0;
        vector<Num> numbers;
        vector<ll> remainders;
    };

    void calculate(Line &known, ll line, ll size, Limits &limits) const {
        size = max(size, 16LL);
        known.fails = true;  // until it is done
        try {
            if (exact) {
                known.numbers = series.coefficients(line, 0, size - 1, limits);
                known.fails = false;
                known.size = size;
                return;
            }
            ll below = 1 << 30;
            known.remainders = with_next_prime(size + SPARE_COEFFICIENTS, below, limits, [&](const Field &f) {
                const Series found = read_series(series.text, line)(f, size + SPARE_COEFFICIENTS);
                vector<ll> values;
                for (ll i = 0; i < size; i++)
                    values.push_back(f.remainder(series.factorials ? f.mul(found.at((size_t)i), f.factorial(i)) : found.at((size_t)i)));
                return values;
            });
            known.prime = below;
            known.fails = false;
            known.size = size;
        }
        catch (const EvalError &error) {
            if (error.kind == Failure::Time) {
                known = {};  // the next layout may try again
                throw;
            }
        }
        catch (const exception &) {  // it has no value modulo any prime
        }
    }

    SeriesOfLines series;
    EntryFormula power, other;
    bool exact;
    map<ll, Line> lines;
};

// The polynomials in y of a series in x and y. Several formulas can be about the same one
class SharedRows {
public:
    explicit SharedRows(const string &text) : series(text) {}

    // at least so many, or nothing if there are none. The work counts for all formulas together
    const SeriesInTwo::Rows *first(ll count) {
        while (!fails && (ll)known.remainders.size() < count) {
            const ll before = (ll)known.remainders.size();
            if (count > MOST_ROWS) return nullptr;
            fails = true;  // until it is done
            try {
                // a few at first, because that is enough to find out if they are polynomials at all
                const ll wanted = before ? max(count, before + before / 2) : FEW_ROWS;
                known = limited(WORK_FOR_PAIRS, [&](Limits &limits) { return series.rows(wanted, limits); });
                fails = false;
            }
            catch (const EvalError &) {  // the coefficients aren't polynomials in y, it isn't a power series, or it is too much work
            }
        }
        return fails ? nullptr : &known;
    }

private:
    static constexpr ll MOST_ROWS = 400, FEW_ROWS = 4;
    SeriesInTwo series;
    SeriesInTwo::Rows known{0, {}};
    bool fails = false;
};

class PairValues : public Coefficients {
public:
    PairValues(const SeriesOfPairs &series, shared_ptr<SharedRows> rows) : series(series), places(series), rows(std::move(rows)) {}

    bool is(const Num &term, const Layout::Entry &entry, Limits &limits) override {
        const SeriesInTwo::Place place = places.find(entry, limits);
        if (place.x < 0 || place.y < 0) return term.is_zero();
        const SeriesInTwo::Rows *known = rows->first(place.x + 1);
        if (!known) return false;
        const vector<ll> &row = known->remainders[(size_t)place.x];
        ll value = place.y < (ll)row.size() ? row[(size_t)place.y] : 0, other = remainder(term, known->prime);
        for (const auto &[factorials, side] : {pair(&place.above, &value), pair(&place.below, &other)})
            for (const ll n : *factorials) {
                if (n < 0 || n > MOST_FACTORIAL) return false;
                for (ll i = 2; i <= n; i++) *side = *side * i % known->prime;
            }
        return value == other;
    }

    bool has_polynomials() const override { return series.power.find('k') == string::npos && series.other == "k"; }
    string with_exponent(const string &place) const override {
        string text;
        for (const auto &[factorials, sign] : {pair(&series.above, "*"), pair(&series.below, "/")})
            for (const string &index : *factorials) text += (text.empty() ? "" : sign) + (index == "k" ? place : index) + "!";
        return text + "[x^" + series.power + "*y^" + place + "]" + series.text;
    }
    optional<pair<ll, ll>> ends_of(ll n, Limits &limits) override {
        const ll power = places.find({n, 0}, limits).x;
        const SeriesInTwo::Rows *known = power < 0 ? nullptr : rows->first(power + 1);
        if (!known) return nullopt;
        const vector<ll> &row = known->remainders[(size_t)power];
        const auto is_there = [](ll coefficient) { return coefficient != 0; };
        const auto first = find_if(row.begin(), row.end(), is_there);
        if (first == row.end()) return nullopt;
        return pair((ll)(first - row.begin()), (ll)(row.rend() - find_if(row.rbegin(), row.rend(), is_there)) - 1);
    }

private:
    static constexpr ll MOST_FACTORIAL = 10000;
    SeriesOfPairs series;
    PlacesOfPairs places;
    shared_ptr<SharedRows> rows;
};

// Reads the power series of a formula, or returns nothing if there is none in it. "shared" has the rows for each text
using RowsOfTexts = map<string, shared_ptr<SharedRows>>;
static unique_ptr<Coefficients> read_coefficients(const string &formula, RowsOfTexts &shared) {
    if (const optional<SeriesOfPairs> pairs = SeriesOfPairs::read(formula)) {
        auto &rows = shared[pairs->text];
        if (!rows) rows = make_shared<SharedRows>(pairs->text);
        return make_unique<PairValues>(*pairs, rows);
    }
    if (SeriesOfLines::read(formula)) return make_unique<SeriesValues>(formula);
    return nullptr;
}

// Another value of a power series under a condition: a formula, or another series
struct SeriesBorder {
    EntryFormula condition;
    optional<EntryFormula> value;
    unique_ptr<Coefficients> series;
    string text;

    bool applies(const Layout::Entry &entry, Limits &limits) const {
        const optional<Num> holds = value_or_nothing([&] { return condition.at(entry.n, entry.k, limits); });
        return holds && !holds->is_zero();
    }
    bool is(const Num &term, const Layout::Entry &entry, Limits &limits) {
        if (series) return series->is(term, entry, limits);
        return value_or_nothing([&] { return value->at(entry.n, entry.k, limits); }) == term;
    }
};

static vector<SeriesBorder> read_series_borders(const vector<string> &texts, RowsOfTexts &shared) {
    vector<SeriesBorder> borders;
    for (const string &text : texts) {
        const size_t middle = text.find('?');
        if (middle == string::npos) throw runtime_error("a condition without a value");
        const string condition = text.substr(0, middle), value = text.substr(middle + 1);
        if (value.find("T(") != string::npos) continue;
        try {
            SeriesBorder border{EntryFormula(condition), nullopt, read_coefficients(value, shared), condition + "," + value};
            if (!border.series) border.value.emplace(value);
            borders.push_back(std::move(border));
        }
        catch (const exception &) {  // one that can't be read isn't used
        }
    }
    return borders;
}

// The same as compare() for a power series. It takes at most one of the conditions, because there are few of them.
static optional<Candidate> compare_series(const Sequence &sequence, const string &layout_text, const string &text, Coefficients &values,
                                          vector<SeriesBorder> &borders, Limits &limits) {
    Layout layout(layout_text);
    const ll count = (ll)min(COMPARED, sequence.terms.size());
    vector<Layout::Entry> entries;
    vector<char> right;
    for (ll i = 0; i < count; i++) {
        entries.push_back(layout.entry(layout.locate(i, limits), limits));
        right.push_back(values.is(sequence.terms[(size_t)i], entries.back(), limits));
        if (borders.empty() && i >= MOST_GIVEN && !right.back()) return nullopt;
        // no line of a triangle or array has more than half of the terms after the first few
        if (i >= 3 * MOST_GIVEN && std::count(right.begin(), right.end(), 0) > MOST_GIVEN + i / 2) return nullopt;
    }
    for (size_t which = 0; which <= borders.size(); which++) {
        SeriesBorder *border = which ? &borders[which - 1] : nullptr;
        ll before = 0, by_series = 0;
        for (ll i = 0; i < count && before <= MOST_GIVEN; i++) {
            const bool other = border && border->applies(entries[(size_t)i], limits);
            by_series += !other;
            if (other ? !border->is(sequence.terms[(size_t)i], entries[(size_t)i], limits) : !right[(size_t)i]) before = i + 1;
        }
        if (before > MOST_GIVEN || count - before < SPARE || by_series < SPARE) continue;
        const string all = border ? "if(" + border->text + "," + text + ")" : text;
        return Candidate{layout_text, all, before, Kind::Series, (double)limits.work()};
    }
    return nullopt;
}

// A formula such as floor((n^2+2*n)/4) that gives these numbers for n = first, first + 1, ... Nothing if there is no short one
static optional<string> quadratic(const vector<ll> &values, ll first) {
    constexpr ll MOST = 12;
    for (const ll divisor : {1, 2, 3, 4, 5, 6, 7, 8})
        for (ll square = 0; square <= (divisor > 4 ? 0 : 6); square++)
            for (ll size = 0; size <= 2 * MOST; size++) {
                const ll factor = size % 2 ? -(size + 1) / 2 : size / 2;  // 0, -1, 1, -2, 2, ...
                for (ll rest = 0; rest <= 2 * MOST; rest++) {
                    const ll number = rest % 2 ? -(rest + 1) / 2 : rest / 2;
                    const auto at = [&](ll n) {
                        const ll top = square * n * n + factor * n + number;
                        return top >= 0 ? top / divisor : -((divisor - 1 - top) / divisor);
                    };
                    bool right = true;
                    for (size_t i = 0; i < values.size() && right; i++) right = at(first + (ll)i) == values[i];
                    if (!right) continue;
                    string text;  // without what is 0
                    if (square) text += (square > 1 ? std::to_string(square) + "*" : "") + "n^2";
                    if (factor) text += (factor > 0 && !text.empty() ? "+" : "") + (factor == 1 ? "" : factor == -1 ? "-" : std::to_string(factor) + "*") + "n";
                    if (number || text.empty()) text += (number >= 0 && !text.empty() ? "+" : "") + std::to_string(number);
                    if (divisor > 1 && text != "n" && text != "n^2") text = "(" + text + ")";
                    return divisor == 1 ? text : "floor(" + text + "/" + std::to_string(divisor) + ")";
                }
            }
    return nullopt;
}

// The same for the largest k with (a k^2 + b k)/2 + c <= n, such as floor((sqrt(8*n+1)-1)/2) for the partitions of n with
// k different parts
static optional<string> root(const vector<ll> &values, ll first) {
    constexpr ll FEWEST_STEPS = 4;  // so that it isn't just luck
    if (values.back() - values.front() < FEWEST_STEPS) return nullopt;
    for (ll a = 1; a <= 6; a++)
        for (ll b = -a; b <= 6; b++)
            for (ll c = -6; c <= 6; c++) {
                if ((a + b) % 2) continue;
                const auto up_to = [&](ll k) { return (a * k * k + b * k) / 2 + c; };
                bool right = true;
                for (size_t i = 0; i < values.size() && right; i++) {
                    const ll n = first + (ll)i, k = values[i];
                    right = b * b + 8 * a * (n - c) >= 0 && 2 * a * k + b >= 0 && up_to(k) <= n && up_to(k + 1) > n;
                }
                if (!right) continue;
                const ll number = b * b - 8 * a * c;
                const string below = "sqrt(" + std::to_string(8 * a) + "*n" + (number < 0 ? "" : "+") + std::to_string(number) + ")";
                return "floor((" + below + (b > 0 ? "-" : "+") + std::to_string(abs(b)) + ")/" + std::to_string(2 * a) + ")";
            }
    return nullopt;
}

// The same for numbers that grow by a step whenever n grows by a period, such as 0, 0, 2, 2, 4, 4, ...
static optional<string> steady(const vector<ll> &values, ll first) {
    constexpr size_t LONGEST_PERIOD = 6;
    for (size_t period = 2; period <= LONGEST_PERIOD && 4 * period <= values.size(); period++) {
        const ll step = values[period] - values[0];
        bool right = true;
        for (size_t i = 0; i + period < values.size() && right; i++) right = values[i + period] - values[i] == step;
        if (!right) continue;
        const string p = std::to_string(period);
        string rest;  // what comes to step*floor(n/period), for each n modulo the period
        for (ll remainder = (ll)period - 1; remainder >= 0; remainder--) {
            size_t i = 0;
            while ((first + (ll)i) % (ll)period != remainder) i++;
            const string value = std::to_string(values[i] - step * ((first + (ll)i) / (ll)period));
            rest = rest.empty() ? value : "if(n%" + p + "=" + std::to_string(remainder) + "," + value + "," + rest + ")";
        }
        return std::to_string(step) + "*floor(n/" + p + ")+" + rest;
    }
    return nullopt;
}

// The same where the first numbers are others, as in 1, 0, 1, 2, 3, or in 0, 0, 0, 1, 2, 3 with several equal ones
static optional<string> ends_as_formula(const vector<ll> &values, ll first) {
    constexpr size_t MOST_EQUAL = 9, FEWEST = 30;  // so many for the unusual ones, so that they aren't just luck
    if (const auto found = root(values, first)) return found;
    for (size_t before = 0; before <= MOST_EQUAL && (before < 2 || values[before - 1] == values[0]); before++) {
        if (before > 1 && values.size() < FEWEST) break;
        const vector<ll> later{values.begin() + (ll)before, values.end()};
        auto found = quadratic(later, first + (ll)before);
        if (!found && values.size() >= FEWEST) found = steady(later, first + (ll)before);
        if (!found) continue;
        if (before == 0) return found;
        const string condition = before == 1 ? "n=" + std::to_string(first) : "n<" + std::to_string(first + (ll)before);
        return "if(" + condition + "," + std::to_string(values[0]) + "," + *found + ")";
    }
    return nullopt;
}

// If the rows are the coefficients of polynomials, these say how long the rows are, which the entry often doesn't. The layouts
// have the rows that give the terms, from the constant one or from the first one that isn't 0
static vector<Suggestion> with_own_layouts(const Sequence &sequence, const string &text, Coefficients &values, Limits &limits) {
    static constexpr size_t FEWEST_ROWS = 3, MORE_ROWS = 4, ROWS_FOR_ROOTS = 32;  // the last for steady() too
    vector<Suggestion> found;
    const vector<Num> &terms = sequence.terms;
    if (!values.has_polynomials()) return found;
    for (const ll first_row : {0, 1, 2, 3})
        for (const bool without_start : {false, true})
            for (const bool backwards : {false, true}) {
                vector<ll> starts, ends;
                size_t index = 0;
                bool right = true;
                for (ll n = first_row; right && index < min(COMPARED * 4, terms.size()); n++) {
                    auto range = values.ends_of(n, limits);
                    // the first row is often an exception, such as a 1
                    if (n == first_row && (!range || !values.is(terms[0], {n, backwards ? range->second : without_start ? range->first : 0}, limits)))
                        range = pair(0LL, 0LL);
                    if (!range) {
                        right = false;
                        break;
                    }
                    const ll start = without_start ? range->first : 0, end = range->second, size = end - start + 1;
                    if (index + (size_t)size > terms.size()) break;
                    for (ll i = 0; i < size && right; i++)
                        right = n == first_row || values.is(terms[index + (size_t)i], {n, backwards ? end - i : start + i}, limits);
                    index += (size_t)size;
                    starts.push_back(start);
                    ends.push_back(end);
                }
                if (!right || starts.size() < FEWEST_ROWS) continue;
                for (size_t i = 0; i < MORE_ROWS && right; i++) {  // so that a formula for their lengths isn't just luck
                    const auto range = values.ends_of(first_row + (ll)starts.size(), limits);
                    if (!range) right = false;
                    else {
                        starts.push_back(without_start ? range->first : 0);
                        ends.push_back(range->second);
                    }
                }
                if (!right) continue;
                auto start = ends_as_formula(starts, first_row), end = ends_as_formula(ends, first_row);
                while ((!start || !end) && starts.size() < ROWS_FOR_ROOTS) {  // roots of n grow slowly
                    const auto range = values.ends_of(first_row + (ll)starts.size(), limits);
                    if (!range) break;
                    starts.push_back(without_start ? range->first : 0);
                    ends.push_back(range->second);
                    if (starts.size() < ROWS_FOR_ROOTS) continue;
                    start = ends_as_formula(starts, first_row);
                    end = ends_as_formula(ends, first_row);
                }
                if (!start || !end) continue;
                const string row = "rows " + std::to_string(first_row) + " ";
                if (!backwards) found.push_back({row + *start + " " + *end, text, {}});
                else {
                    found.push_back({row + "0 " + *end + "-(" + *start + ")", values.with_exponent("(" + *end + "-k)"), {}});
                }
            }
    return found;
}

// The layout with short formulas where the ends of the rows are programs, which calculate a whole row to know its length. It
// stays as it is if there are none for the rows with the known terms and a few more.
static string with_short_ends(const string &layout_text, size_t known_terms) {
    static constexpr size_t FEWEST_ROWS = 7, MORE_ROWS = 4, MOST_ROWS = 64, ROWS_FOR_ROOTS = 32;
    vector<string> parts = split(layout_text, ' ');
    if (parts.size() != 4 || parts[0] != "rows") return layout_text;
    const ll first_row = stoll(parts[1]);
    try {
        limited(WORK_TO_COMPARE, [&](Limits &limits) {
            Layout layout(layout_text, find_other());
            size_t rows = 0;
            while (rows < MOST_ROWS && (size_t)layout.row((ll)rows, limits).start < known_terms) rows++;
            rows = max(rows + MORE_ROWS, FEWEST_ROWS);
            for (size_t i = 2; i < parts.size(); i++) {
                if (!Program::is_one(parts[i])) continue;
                const EntryFormula end(parts[i], find_other());
                vector<ll> values;
                const auto fill = [&](size_t count) {
                    while (values.size() < count) values.push_back(end.at(first_row + (ll)values.size(), 0, limits).small());
                };
                fill(rows);
                auto found = ends_as_formula(values, first_row);
                if (!found && rows < ROWS_FOR_ROOTS) {  // roots of n grow slowly
                    fill(ROWS_FOR_ROOTS);
                    found = ends_as_formula(values, first_row);
                }
                if (found) parts[i] = *found;
            }
            return true;
        });
    }
    catch (const exception &) {  // too much work, or no numbers
    }
    return parts[0] + " " + parts[1] + " " + parts[2] + " " + parts[3];
}

static NativeSequence sequence_of(const Candidate &candidate, ll offset, const vector<Num> &first) {
    if (known_sequences) return known_sequences->triangle(candidate.layout, candidate.formula, offset, first);
    return triangle_sequence(candidate.layout, candidate.formula, offset, first);
}

// Does it give all known terms, this time from its own ones?
static bool gives_all(const Candidate &candidate, const Sequence &sequence) {
    const vector<Num> &terms = sequence.terms;
    const vector<Num> first(terms.begin(), terms.begin() + candidate.before);
    const NativeSequence formula = sequence_of(candidate, sequence.offset, first);
    return limited(candidate.kind == Kind::Program ? PROGRAM_FOR_KNOWN_TERMS : WORK_FOR_KNOWN_TERMS, [&](Limits &limits) {
        if (formula.list) return formula.list(sequence.offset + (ll)terms.size() - 1, limits) == terms;
        const ComputeOne several = compute_several(formula);
        for (size_t i = 0; i < terms.size(); i++)
            if (several(Num(sequence.offset + (ll)i), limits) != terms[i]) return false;
        return true;
    });
}

// The work for the middle of the row before this index, or for more places: this index, and three in that row. Nothing if
// it is too much.
static optional<double> work_at(const NativeSequence &formula, const string &layout_text, ll n, bool more_places, double most_work) {
    try {
        double most = 0;
        vector<ll> places;
        if (more_places || formula.slow_alone) places.push_back(n);
        if (!formula.slow_alone) {  // a recurrence has to calculate all of them anyway
            limited(most_work, [&](Limits &limits) {
                Layout layout(layout_text, find_other());
                const ll index = n - formula.offset, start = index - layout.locate(index, limits).position;
                // the row before it, or what is there of it
                const ll earlier = start == 0 ? 0 : start - 1 - layout.locate(start - 1, limits).position, size = start - earlier;
                for (const ll part : more_places ? vector<ll>{1, 2, 3} : vector<ll>{2}) places.push_back(formula.offset + earlier + size * part / 4);
            });
        }
        for (const ll place : places) {
            if (place < formula.offset) continue;
            most = max(most, limited(most_work, [&](Limits &limits) {
                formula.compute(Num(place), limits);
                return (double)limits.work();
            }));
        }
        return most;
    }
    catch (const EvalError &) {
        return nullopt;
    }
}

// A number such as 100, 150, 200, 300, 500, 700, 1000: the largest index that doesn't take too much work, but at least the
// last known one. 0 if even 10^18 is quick.
static ll find_largest(const NativeSequence &formula, const string &layout, ll known, double most_work) {
    vector<ll> practical;
    // the search only looks at the middle of a row, so that it is quick. Is it right for the other places too?
    const auto confirmed = [&] {
        for (; !practical.empty(); practical.pop_back())
            if (formula.slow_alone || work_at(formula, layout, practical.back(), true, most_work)) return practical.back();
        return known;
    };
    double before = 0, latest = 0;  // the work for the last two
    for (ll power = 1; power <= 100000000000000000; power *= 10) {
        for (const ll tenths : {10, 15, 20, 30, 50, 70}) {
            const ll n = tenths * power;
            if (n >= HUGE_ROWS) break;
            if (n <= known) continue;
            // if the work grows as it did, the next one would be too much
            if (before > 0 && latest * latest / before > 2 * most_work) return confirmed();
            const optional<double> work = work_at(formula, layout, n, false, most_work);
            if (!work) return confirmed();
            before = latest;
            latest = *work;
            practical.push_back(n);
        }
    }
    return formula.slow_alone || work_at(formula, layout, practical.back(), true, most_work) ? 0 : confirmed();
}

static string answer_for(const Sequence &sequence, bool quick) {
    if (find_native(sequence.id)) return "none\tbuilt in already";
    if ((ll)sequence.terms.size() < SPARE) return "none\ttoo few terms to compare with";
    vector<Candidate> candidates;
    string reason = "doesn't give the terms";
    bool readable = false;
    vector<Suggestion> suggestions = sequence.suggestions;
    RowsOfTexts shared;
    for (size_t at = 0; at < suggestions.size(); at++) {
        Suggestion suggestion = suggestions[at];  // a copy, because there can be more of them during this
        optional<EntryFormula> formula;
        unique_ptr<Coefficients> series;
        try {
            series = read_coefficients(suggestion.formula, shared);
            if (!series) formula.emplace(suggestion.formula, find_other());
        }
        catch (const exception &) {
            continue;
        }
        readable = true;
        if (Program::is_one(suggestion.layout)) suggestion.layout = with_short_ends(suggestion.layout, sequence.terms.size());
        const vector<Border> borders = series ? vector<Border>{} : read_borders(suggestion.borders);
        vector<SeriesBorder> series_borders = series ? read_series_borders(suggestion.borders, shared) : vector<SeriesBorder>{};
        const size_t before = candidates.size();
        for (const string &layout : suggestion.layout.empty() ? sequence.layouts : vector<string>{suggestion.layout}) {
            try {
                const auto found = limited(WORK_TO_COMPARE, [&](Limits &limits) {
                    if (series) return compare_series(sequence, layout, suggestion.formula, *series, series_borders, limits);
                    return compare(sequence, layout, suggestion.formula, *formula, borders, limits);
                });
                if (!found) continue;
                candidates.push_back(*found);
                break;
            }
            catch (const EvalError &error) {
                if (error.kind == Failure::Time) reason = "too much work";
                if (error.kind == Failure::Time && formula && formula->is_program()) break;  // the other layouts need the same values
            }
            catch (const exception &) {  // a layout that makes no sense here
            }
        }
        if (!series || !suggestion.layout.empty() || candidates.size() > before) continue;
        try {
            const auto more = limited(WORK_TO_COMPARE, [&](Limits &limits) {
                return with_own_layouts(sequence, suggestion.formula, *series, limits);
            });
            suggestions.insert(suggestions.end(), more.begin(), more.end());
        }
        catch (const exception &) {  // no polynomials, or too much work
        }
    }
    if (!readable) return "none\tno formula that the calculator can read";
    stable_sort(candidates.begin(), candidates.end(), [](auto &a, auto &b) {
        return pair(a.kind, a.work) < pair(b.kind, b.work);
    });
    string best;
    ll furthest = -1;
    set<Kind> had;
    for (const Candidate &candidate : candidates) {
        if (had.count(candidate.kind)) continue;
        try {
            if (!gives_all(candidate, sequence)) {
                reason = "gives only the first terms";
                continue;
            }
            const vector<Num> first(sequence.terms.begin(), sequence.terms.begin() + candidate.before);
            const NativeSequence formula = sequence_of(candidate, sequence.offset, first);
            const ll last = sequence.offset + (ll)sequence.terms.size() - 1;
            const double most_work = candidate.kind == Kind::Program ? PROGRAM_AT_LARGEST : WORK_AT_LARGEST;
            const ll largest = quick ? last : find_largest(formula, candidate.layout, last, most_work);
            had.insert(candidate.kind);
            const ll reach = largest ? largest : HUGE_ROWS;
            if (reach <= furthest) continue;
            furthest = reach;
            best = "fits\t" + candidate.layout + (largest ? " " + std::to_string(largest) : "") + "\t" +
                   std::to_string(candidate.before) + "\t" + candidate.formula;
            if (quick || furthest >= FAR) break;
        }
        catch (const EvalError &error) {
            reason = error.kind == Failure::Time ? "too much work" : error.what();
        }
        catch (const exception &error) {
            reason = error.what();
        }
    }
    return best.empty() ? "none\t" + reason : best;
}

int main(int argc, char **argv) {
    vector<string> options(argv + 1, argv + argc);
    const bool quick = !options.empty() && options[0] == "--quick";
    if (quick) options.erase(options.begin());
    const bool tables = options.size() == 2 && options[0] == "--tables", layouts = options.size() == 2 && options[0] == "--layouts";
    if (!options.empty() && !tables && !layouts) {
        cerr << "usage: fit_triangle [--quick] [--tables DIR] < suggestions\n"
                "       fit_triangle --layouts DIR\n";
        return 2;
    }
    ios::sync_with_stdio(false);
    if (tables || layouts) known_sequences = make_unique<const Known>(options[1]);
    if (layouts) {
        for (int id : known_sequences->available()) {
            const NativeSequence &sequence = *known_sequences->find()(id);
            cout << a_number(id) << "\t" << sequence.offset << "\t" << sequence.layout << "\n";
        }
        return 0;
    }
    vector<Sequence> sequences;
    for (string line; getline(cin, line);) sequences.push_back(read_line(line));
    atomic<size_t> next = 0;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency()); i++)
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < sequences.size();) sequences[at].answer = answer_for(sequences[at], quick);
        });
    for (thread &worker : workers) worker.join();
    for (const Sequence &sequence : sequences) cout << a_number(sequence.id) << "\t" << sequence.answer << "\n";
}
