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
// Of these conditions, it only takes those that are needed, and that hold for all known terms. Up to MOST_GIVEN entries at
// the start may be different, because recurrences often begin later. They are part of the answer.
//
// The answer has the same order:
//     A007318<tab>fits<tab>rows 0 0 n<tab>0<tab>binomial(n,k)     the layout with the largest index, how many terms come
//                                                                 first, and the formula
//     A000001<tab>none<tab>the reason
// A formula without earlier entries comes before a recurrence, unless that gets further. Among equal ones, it takes the
// one with the least work.

#include <algorithm>
#include <atomic>
#include <iostream>
#include <sstream>
#include <thread>

#include "native/triangle_formulas.hpp"
#include "num/a_number.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. See fit_formula.cpp.
static constexpr double WORK_AT_LARGEST = 3e8, WORK_FOR_KNOWN_TERMS = 5e9, WORK_TO_COMPARE = 2e7;
static constexpr size_t COMPARED = 80;  // terms to tell quickly if a formula could be the sequence
static constexpr ll MOST_GIVEN = 10;    // terms before the formula holds: the first four rows of a triangle
static constexpr ll SPARE = 12;         // terms that the formula has to give, at the very least
static constexpr ll FAR = 1000000;      // a formula that gets here is good enough not to try a recurrence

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

struct Candidate {
    string layout, formula;
    ll before;
    bool recurrence;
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

// Calls the function with limits on the work and the digits.
template <class Function>
static auto limited(double most_work, Function function) {
    const Limits *self = nullptr;
    Limits limits([&self] { return self ? (double)self->work() : 0; }, most_work, 1000000);
    self = &limits;
    return function(limits);
}

static vector<Border> read_borders(const vector<string> &texts) {
    vector<Border> borders;
    for (const string &text : texts) {
        const size_t middle = text.find('?');
        if (middle == string::npos) throw runtime_error("a condition without a value");
        const string condition = text.substr(0, middle), value = text.substr(middle + 1);
        try {
            borders.push_back({EntryFormula(condition), EntryFormula(value), condition + "," + value});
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
    const Layout layout(layout_text);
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
    return Candidate{layout_text, all, before, recurrence, (double)limits.work()};
}

// Does it give all known terms, this time from its own ones?
static bool gives_all(const Candidate &candidate, const Sequence &sequence) {
    const vector<Num> &terms = sequence.terms;
    const vector<Num> first(terms.begin(), terms.begin() + candidate.before);
    const NativeSequence formula = triangle_sequence(candidate.layout, candidate.formula, sequence.offset, first);
    return limited(WORK_FOR_KNOWN_TERMS, [&](Limits &limits) {
        if (formula.list) return formula.list(sequence.offset + (ll)terms.size() - 1, limits) == terms;
        const ComputeOne several = compute_several(formula);
        for (size_t i = 0; i < terms.size(); i++)
            if (several(Num(sequence.offset + (ll)i), limits) != terms[i]) return false;
        return true;
    });
}

// The work for the middle of the row before this index, or for more places: this index, and three in that row. Nothing if
// it is too much.
static optional<double> work_at(const NativeSequence &formula, const string &layout_text, ll n, bool more_places) {
    try {
        double most = 0;
        vector<ll> places;
        if (more_places || formula.list) places.push_back(n);
        if (!formula.list) {  // a recurrence has to calculate all of them anyway
            limited(WORK_AT_LARGEST, [&](Limits &limits) {
                Layout layout(layout_text);
                const ll index = n - formula.offset, start = index - layout.locate(index, limits).position;
                // the row before it, or what is there of it
                const ll earlier = start == 0 ? 0 : start - 1 - layout.locate(start - 1, limits).position, size = start - earlier;
                for (const ll part : more_places ? vector<ll>{1, 2, 3} : vector<ll>{2}) places.push_back(formula.offset + earlier + size * part / 4);
            });
        }
        for (const ll place : places) {
            if (place < formula.offset) continue;
            most = max(most, limited(WORK_AT_LARGEST, [&](Limits &limits) {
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
static ll find_largest(const NativeSequence &formula, const string &layout, ll known) {
    vector<ll> practical;
    // the search only looks at the middle of a row, so that it is quick. Is it right for the other places too?
    const auto confirmed = [&] {
        for (; !practical.empty(); practical.pop_back())
            if (formula.list || work_at(formula, layout, practical.back(), true)) return practical.back();
        return known;
    };
    double before = 0, latest = 0;  // the work for the last two
    for (ll power = 1; power <= 100000000000000000; power *= 10) {
        for (const ll tenths : {10, 15, 20, 30, 50, 70}) {
            const ll n = tenths * power;
            if (n >= HUGE_ROWS) break;
            if (n <= known) continue;
            // if the work grows as it did, the next one would be too much
            if (before > 0 && latest * latest / before > 2 * WORK_AT_LARGEST) return confirmed();
            const optional<double> work = work_at(formula, layout, n, false);
            if (!work) return confirmed();
            before = latest;
            latest = *work;
            practical.push_back(n);
        }
    }
    return formula.list || work_at(formula, layout, practical.back(), true) ? 0 : confirmed();
}

static string answer_for(const Sequence &sequence, bool quick) {
    if (find_native(sequence.id)) return "none\tbuilt in already";
    if ((ll)sequence.terms.size() < SPARE) return "none\ttoo few terms to compare with";
    vector<Candidate> candidates;
    string reason = "doesn't give the terms";
    bool readable = false;
    for (const Suggestion &suggestion : sequence.suggestions) {
        optional<EntryFormula> formula;
        try {
            formula.emplace(suggestion.formula);
        }
        catch (const exception &) {
            continue;
        }
        readable = true;
        const vector<Border> borders = read_borders(suggestion.borders);
        for (const string &layout : suggestion.layout.empty() ? sequence.layouts : vector<string>{suggestion.layout}) {
            try {
                const auto found = limited(WORK_TO_COMPARE, [&](Limits &limits) {
                    return compare(sequence, layout, suggestion.formula, *formula, borders, limits);
                });
                if (!found) continue;
                candidates.push_back(*found);
                break;
            }
            catch (const EvalError &error) {
                if (error.kind == Failure::Time) reason = "too much work";
            }
            catch (const exception &) {  // a layout that makes no sense here
            }
        }
    }
    if (!readable) return "none\tno formula that the calculator can read";
    stable_sort(candidates.begin(), candidates.end(), [](auto &a, auto &b) {
        return pair(a.recurrence, a.work) < pair(b.recurrence, b.work);
    });
    string best;
    ll furthest = -1;
    bool had_recurrence = false, had_formula = false;
    for (const Candidate &candidate : candidates) {
        if (candidate.recurrence ? had_recurrence : had_formula) continue;
        try {
            if (!gives_all(candidate, sequence)) {
                reason = "gives only the first terms";
                continue;
            }
            const vector<Num> first(sequence.terms.begin(), sequence.terms.begin() + candidate.before);
            const NativeSequence formula = triangle_sequence(candidate.layout, candidate.formula, sequence.offset, first);
            const ll last = sequence.offset + (ll)sequence.terms.size() - 1;
            const ll largest = quick ? last : find_largest(formula, candidate.layout, last);
            (candidate.recurrence ? had_recurrence : had_formula) = true;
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
    const bool quick = argc == 2 && string(argv[1]) == "--quick";
    if (argc > 1 && !quick) {
        cerr << "usage: fit_triangle [--quick] < suggestions\n";
        return 2;
    }
    ios::sync_with_stdio(false);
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
