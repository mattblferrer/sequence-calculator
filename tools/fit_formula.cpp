// fit_formula: finds out which of the formulas for a(n) suggested for a sequence gives all of its known terms, how many
// terms come before it holds, and up to which n the calculation is practical. For scripts/formulas.py.
//
// usage: fit_formula [--quick] < suggestions      --quick doesn't look for the largest n
//
// Each line is about one sequence, with tabs in between: its A-number, the offset, the terms with spaces in between, and
// one or more formulas in the language of src/native/formulas.cpp. A formula may hold only from the second or third
// term on, as entries often say "for n >= 2". Of those that give all terms, it takes the one with the least work. If both
// a recurrence and a formula without earlier terms do, it takes the one of these two that gets further.
//
// A formula with earlier terms, such as n*a(n-1)+1, is a recurrence. Each term is compared with what the known ones before
// it give. So if all are right from some term on, the recurrence gives all of them from the terms before that.
//
// The answer has the same order:
//     A001146<tab>fits<tab>0<tab>0<tab>30<tab>2^(2^n)     which formula, how many terms come first, the largest n
//     A000001<tab>none<tab>the reason for each formula, with tabs in between
// The largest n is empty if the formula is quick for every n up to 10^18.
//
// usage: fit_formula --transforms DIR < suggestions
//
// The same for the transforms of src/native/transforms.cpp, for scripts/transforms.py. The other sequences in them can be
// in DIR/tables. One that isn't there is a reason why a transform doesn't fit.
//
// usage: fit_formula --largest < rows      for formulas that are in the table already: looks for a larger n
//
// Each line has the A-number, the offset, the first terms that come before the formula holds, the largest n, and the
// formula. The answer is the A-number and the largest n, which never gets smaller.

#include <algorithm>
#include <atomic>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>

#include "engine/engine.hpp"
#include "native/native.hpp"
#include "num/a_number.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. A unit of work is 0.7 to
// 3.4 ns, and up to twice that on the page, so the first is 1 to 7 seconds.
static constexpr double WORK_AT_LARGEST = 1e9, WORK_FOR_KNOWN_TERMS = 1e10, WORK_TO_COMPARE = 3e8;
static constexpr size_t COMPARED = 60;  // terms to tell quickly if a formula could be the sequence
static constexpr ll MOST_GIVEN = 4;     // terms before the formula holds
static constexpr ll MOST_GIVEN_TO_RECURRENCE = 24;  // it needs some to start from
static constexpr ll MOST_WRONG = 6;     // of these, terms where the recurrence gives something else, and not just nothing
static constexpr ll SPARE = 5;          // terms that the formula has to give, at the very least
// If the terms grow fast, the OEIS has only a few. Then it is enough if the formula gives two with this many digits.
static constexpr size_t SPARE_DIGITS = 40;

struct Sequence {
    int id;
    ll offset;
    vector<Num> terms;
    vector<string> formulas;
    string answer;
};

static vector<string> split(const string &text, char separator) {
    vector<string> parts;
    istringstream items(text);
    for (string item; getline(items, item, separator);) parts.push_back(item);
    return parts;
}

static Sequence read_line(const string &line) {
    const vector<string> fields = split(line, '\t');
    if (fields.size() < 3 || fields[0].size() != 7) throw runtime_error("bad line: " + line.substr(0, 80));
    Sequence sequence{stoi(fields[0].substr(1)), stoll(fields[1]), read_numbers(fields[2]), {}, ""};
    for (size_t i = 3; i < fields.size(); i++) sequence.formulas.push_back(fields[i]);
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

// All sequences that are native so far, for --transforms
class Known {
public:
    explicit Known(const string &folder) {
        const filesystem::path tables = filesystem::path(folder) / "tables";
        for (const auto &file : filesystem::directory_iterator(tables)) {
            ostringstream text;
            text << ifstream(file.path(), ios::binary).rdbuf();
            engine.add_file("tables/" + file.path().filename().string(), text.str());
        }
    }

    NativeSequence transform(const string &text, ll offset, const vector<Num> &first = {}) const {
        const auto find = [this](int id) { return engine.sequence(id); };
        NativeSequence sequence = transform_sequence(text, offset, first, find);
        for (int source : sequence.sources) check(source);
        return sequence;
    }

private:
    // Everything that this sequence needs has to be there too. So one can't need itself, because it isn't in a table yet.
    void check(int id) const {
        if (!engine.sequence(id)) throw runtime_error(NOT_NATIVE + a_number(id));
        for (const NativeSequence *needed : engine.calculated_from(id))
            for (int source : needed->sources)
                if (!engine.sequence(source)) throw runtime_error(NOT_NATIVE + a_number(source));
    }

    inline static const string NOT_NATIVE = "needs ";  // transforms.py looks for this
    Engine engine;
};

static NativeSequence read_suggestion(const string &text, ll offset, const vector<Num> &first, const Known *known) {
    return known ? known->transform(text, offset, first) : formula_sequence(text, offset, first);
}

static bool has_earlier_terms(const string &text) { return !is_transform(text) && is_recurrence(text); }

// a(offset + i) for i < count, or nothing where the formula fails, such as by dividing by 0 for small n
static vector<optional<Num>> values_of(const NativeSequence &formula, const Sequence &sequence, size_t number,
                                       size_t count, Limits &limits) {
    const ll offset = sequence.offset;
    if (has_earlier_terms(sequence.formulas[number])) return terms_from_known(sequence.formulas[number], offset, sequence.terms, count, limits);
    if (formula.list) {
        const vector<Num> terms = formula.list(offset + (ll)count - 1, limits);
        return {terms.begin(), terms.end()};
    }
    vector<optional<Num>> values;
    const ComputeOne compute = compute_several(formula);
    for (size_t i = 0; i < count; i++) {
        try {
            values.push_back(compute(Num(offset + (ll)i), limits));
        }
        catch (const EvalError &error) {
            if (error.kind == Failure::Time) throw;
            values.push_back(nullopt);
        }
    }
    return values;
}

// How many of the first terms the formula doesn't give, where it gives all others
static ll terms_before(const vector<optional<Num>> &values, const vector<Num> &terms) {
    ll before = (ll)values.size();
    while (before > 0 && values[before - 1] == terms[before - 1]) before--;
    return before;
}

// Are the terms after the first ones enough to tell that the formula isn't right by chance?
static bool are_enough(const vector<Num> &terms, ll before) {
    const ll after = (ll)terms.size() - before;
    if (after >= SPARE) return true;
    size_t digits = 0;
    for (size_t i = (size_t)before; i < terms.size(); i++) digits += terms[i].to_string().size();
    return after >= 2 && digits >= SPARE_DIGITS;
}

// The largest n that doesn't take too much work, between one that is fine and one that isn't
static ll search_between(const NativeSequence &formula, ll fine, ll too_much) {
    while (too_much - fine > 1) {
        const ll middle = fine + (too_much - fine) / 2;
        try {
            limited(WORK_AT_LARGEST, [&](Limits &limits) { return formula.compute(Num(middle), limits); });
            fine = middle;
        }
        catch (const EvalError &) {
            too_much = middle;
        }
    }
    return fine;
}

// A number such as 10, 15, 20, 30, 50, 70, 100, 150: the largest one that doesn't take too much work, but at least
// n = known. Empty if even 10^18 is quick. The terms of a recurrence can grow so fast that every single n counts, so up
// to 100 it is exact.
static string find_largest(const NativeSequence &formula, ll known) {
    ll largest = known;
    double before = 0, latest = 0;  // the work for the last two
    for (ll power = 1; power <= 100000000000000000; power *= 10) {
        for (ll n : {10 * power, 15 * power, 20 * power, 30 * power, 50 * power, 70 * power}) {
            if (n > 1000000000000000000) return "";
            if (n <= known) continue;
            // if the work grows as it did, the next n would be too much
            if (before > 0 && latest * latest / before > 2 * WORK_AT_LARGEST) return std::to_string(largest);
            try {
                const double work = limited(WORK_AT_LARGEST, [&](Limits &limits) {
                    formula.compute(Num(n), limits);
                    return (double)limits.work();
                });
                before = latest;
                latest = work;
            }
            catch (const EvalError &) {
                return std::to_string(formula.list && n <= 100 ? search_between(formula, largest, n) : largest);
            }
            largest = n;
        }
    }
    return "";
}

struct Candidate {
    size_t number;  // of the formula
    NativeSequence formula;
    ll before;
    double work;  // for the terms that were compared
};

static string answer_for(const Sequence &sequence, bool quick, const Known *known) {
    if (find_native(sequence.id)) return "none\tbuilt in already";
    if (!are_enough(sequence.terms, 0)) return "none\ttoo few terms to compare with";
    const vector<Num> &terms = sequence.terms;
    const ll count = (ll)terms.size(), last = sequence.offset + count - 1;
    vector<Candidate> candidates;
    string reasons;
    auto try_it = [&](auto function) {  // why it doesn't work is part of the answer
        try {
            function();
            return true;
        }
        catch (const EvalError &error) {
            reasons += error.kind == Failure::Time ? "\ttoo much work" : string("\t") + error.what();
        }
        catch (const exception &error) {
            reasons += string("\t") + error.what();
        }
        return false;
    };
    for (size_t i = 0; i < sequence.formulas.size(); i++) {
        try_it([&] {
            const NativeSequence formula = read_suggestion(sequence.formulas[i], sequence.offset, {}, known);
            const size_t compared = min(COMPARED, terms.size());
            double work = 0;
            const vector<optional<Num>> values = limited(WORK_TO_COMPARE, [&](Limits &limits) {
                auto found = values_of(formula, sequence, i, compared, limits);
                work = (double)limits.work();
                // one term of a recurrence needs all before it
                if (formula.list) work *= (double)compared / 2;
                return found;
            });
            const ll before = terms_before(values, terms);
            const ll most_given = has_earlier_terms(sequence.formulas[i]) ? MOST_GIVEN_TO_RECURRENCE : MOST_GIVEN;
            if (before > most_given || before == (ll)compared)
                throw runtime_error("doesn't give the terms");
            ll wrong = 0;
            for (ll j = 0; j < before; j++) wrong += values[(size_t)j] && *values[(size_t)j] != terms[(size_t)j];
            if (wrong > MOST_WRONG) throw runtime_error("gives too many of the first terms wrong");
            // many terms can only be given if many more are left
            if (!are_enough(terms, before) || (before > SPARE && count < 2 * before)) throw runtime_error("gives too few terms to compare with");
            candidates.push_back({i, formula, before, work});
        });
    }
    // the one with the least work, or the first of them
    stable_sort(candidates.begin(), candidates.end(), [](auto &a, auto &b) { return a.work < b.work; });
    struct Answer {
        bool recurrence;
        string largest, text;
    };
    vector<Answer> answers;
    for (Candidate &candidate : candidates) {
        const string &text = sequence.formulas[candidate.number];
        const bool recurrence = has_earlier_terms(text);
        if (!answers.empty() && answers[0].recurrence == recurrence) continue;
        const bool good = try_it([&] {
            const vector<optional<Num>> values = limited(WORK_FOR_KNOWN_TERMS, [&](Limits &limits) {
                return values_of(candidate.formula, sequence, candidate.number, terms.size(), limits);
            });
            if (terms_before(values, terms) != candidate.before) throw runtime_error("gives only the first terms");
        });
        if (!good) continue;
        // with the first terms given, as the row will have them
        const vector<Num> first(terms.begin(), terms.begin() + candidate.before);
        string largest = std::to_string(last);
        if (!quick && !try_it([&] { largest = find_largest(read_suggestion(text, sequence.offset, first, known), last); })) continue;
        ostringstream answer;
        answer << "fits\t" << candidate.number << "\t" << candidate.before << "\t" << largest << "\t" << text;
        answers.push_back({recurrence, largest, answer.str()});
        if (quick || largest.empty() || answers.size() == 2) break;
    }
    if (answers.empty()) return "none" + reasons;
    const bool second = answers.size() == 2 && (answers[1].largest.empty() || stoll(answers[1].largest) > stoll(answers[0].largest));
    return answers[second].text;
}

// The answer for a row of the table: here, the terms are only those before the formula holds
static string larger(const Sequence &row) {
    if (row.formulas.size() != 2) throw runtime_error("a row has its largest n and one formula");
    return find_largest(formula_sequence(row.formulas[1], row.offset, row.terms), stoll(row.formulas[0]));
}

int main(int argc, char **argv) {
    const string option = argc > 1 ? argv[1] : "";
    const bool quick = option == "--quick", only_largest = option == "--largest", transforms = option == "--transforms";
    if (transforms ? argc != 3 : argc > 2 || (argc == 2 && !quick && !only_largest)) {
        cerr << "usage: fit_formula [--quick] < suggestions\n"
                "       fit_formula --transforms DIR < suggestions\n"
                "       fit_formula --largest < rows\n";
        return 2;
    }
    ios::sync_with_stdio(false);
    const unique_ptr<const Known> known = transforms ? make_unique<const Known>(argv[2]) : nullptr;
    vector<Sequence> sequences;
    for (string line; getline(cin, line);) sequences.push_back(read_line(line));
    atomic<size_t> next = 0;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency()); i++) {
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < sequences.size();) 
                sequences[at].answer = only_largest ? larger(sequences[at]) : answer_for(sequences[at], quick, known.get());
        });
    }
    for (thread &worker : workers) worker.join();
    for (const Sequence &sequence : sequences) cout << a_number(sequence.id) << "\t" << sequence.answer << "\n";
}
