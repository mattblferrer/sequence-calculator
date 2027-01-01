// fit_search: finds out which of the searches suggested for a sequence gives all of its known terms, whether it needs the
// status "unproven", and up to which n it is practical. For scripts/primes.py and number_searches.py.
//
// usage: fit_search DIR KIND < suggestions
//
// KIND is prime or number, for the language of src/native/prime_table.cpp or number_table.cpp.
//
// KIND can also be list, for the language of digit_lists.cpp. Then a search is "1 2 3|expression", with the first terms before
// the expression, and the largest n is always there. For scripts/digit_lists.py.
//
// Other sequences that a search needs, such as "terms A002113", can be in DIR/tables. Each line is about one sequence, with
// tabs in between: its A-number, the offset, the terms with spaces in between, and one or more searches. The first
// one that gives all terms is taken.
//
// The answer has the same order:
//     A000353<tab>fits<tab><tab><tab>primes; mod 40 7 19 23; prime (p-1)/2      the status, the largest n, and the search
//     A000001<tab>none<tab>the reason for each search, with tabs in between
// The largest n is empty if the one that such a search has without "last" is practical.

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>

#include "engine/engine.hpp"
#include "native/tools.hpp"
#include "num/a_number.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. See fit_formula.cpp.
static constexpr double WORK_AT_LARGEST = 5e9, WORK_FOR_KNOWN_TERMS = 1e10, WORK_FOR_FIRST_TERMS = 5e9;
static constexpr double WORK_TO_MEASURE = 1e8;  // above this, the work for a larger n is estimated
static constexpr double MOST_MEASURED = 5e8;    // the next n takes more only if the work grows very fast, so it ends there
static constexpr double SPARE_WORK = 1.2;       // the estimate is multiplied by this
static constexpr size_t FIRST_TERMS = 12;       // enough to tell quickly that most wrong searches are wrong
static constexpr double PART_FOR_LISTS = 0.3;    // of the work to measure, because there are thousands of these
static constexpr double WORK_FOR_ONE = 1e6;     // a term of a function that is quick for every n
static constexpr ll LARGEST_LIST = 1000000;     // a list of more terms isn't measured

struct Sequence {
    int id;
    ll offset;
    vector<Num> terms;
    vector<string> searches;
    string answer;
};

static Sequence read_line(const string &line) {
    vector<string> fields;
    istringstream items(line);
    for (string item; getline(items, item, '\t');) fields.push_back(item);
    if (fields.size() < 4 || fields[0].size() != 7) throw runtime_error("bad line: " + line.substr(0, 80));
    return {stoi(fields[0].substr(1)), stoll(fields[1]), read_numbers(fields[2]), {fields.begin() + 3, fields.end()}, ""};
}

// The search may be practical without proofs that the large numbers are prime.
struct TooManyProofs : EvalError {
    using EvalError::EvalError;
};

// Calls the function with limits on the work and the digits.
template <class Function>
static auto limited(double most_work, Function function) {
    const Limits *self = nullptr;
    Limits limits([&self] { return self ? (double)self->work() : 0; }, most_work, 1000000);
    self = &limits;
    try {
        return function(limits);
    }
    catch (const EvalError &error) {
        const bool long_proofs = error.kind == Failure::Time && limits.work_of_proofs > limits.work() / 10;
        if (long_proofs || error.what() == string(NO_PROOF)) throw TooManyProofs(error.kind, error.what());
        throw;
    }
}

static void read_tables(Engine &engine, const filesystem::path &tables) {
    if (!filesystem::is_directory(tables)) return;
    for (const auto &file : filesystem::directory_iterator(tables)) {
        ostringstream text;
        text << ifstream(file.path(), ios::binary).rdbuf();
        engine.add_file("tables/" + file.path().filename().string(), text.str());
    }
}

// Does it give the first terms, as many as there should be?
static void check_first(const NativeSequence &search, const vector<Num> &terms, size_t count, double most_work) {
    const vector<Num> found = limited(most_work, [&](Limits &limits) { return search.list(search.offset + (ll)count - 1, limits); });
    for (size_t i = 0; i < count; i++)
        if (found.at(i) != terms[i]) throw runtime_error("wrong at n = " + to_string(search.offset + (ll)i));
}

static double work_for(const NativeSequence &search, ll count, double most_work) {
    return limited(most_work, [&](Limits &limits) {
        search.list(search.offset + count - 1, limits);
        return (double)limits.work();
    });
}

// How many terms are practical: all that the search may give, or a number such as 20, 30, 50, 70, 100, 150, but at least
// the known ones. part: how much of the usual work the measurements may take. Below 20, it can be any. The work is measured for a few terms, and for more, it is taken to grow like a power of their number.
static ll practical_count(const NativeSequence &search, ll known, ll most, double part = 1) {
    ll good = min(known, most);
    double work = 0;
    vector<pair<ll, double>> measured;  // the number of terms and the work for them
    try {
        work = work_for(search, good, WORK_AT_LARGEST);
    }
    catch (const EvalError &) {
        return good;
    }
    const auto next_step = [most](ll count) {
        if (count < 20) return min(most, count + 1);
        for (ll power = 1;; power *= 10)
            for (ll digits : {10, 15, 20, 30, 50, 70})
                if (digits * power > count) return min(most, digits * power);
    };
    while (good < most && work < part * WORK_TO_MEASURE && good < LARGEST_LIST) {
        const ll next = next_step(good);
        try {
            const double latest = work_for(search, next, part * MOST_MEASURED);
            measured.push_back({good, work});
            work = latest, good = next;
        }
        catch (const EvalError &error) {
            if (error.kind == Failure::Time) return good;
            // A number is too large for the calculator. The last n before it, which may be close
            for (ll bad = next; bad - good > 1;) {
                const ll middle = good + (bad - good) / 2;
                try {
                    work_for(search, middle, part * MOST_MEASURED);
                    good = middle;
                }
                catch (const EvalError &) {
                    bad = middle;
                }
            }
            return good;
        }
    }
    double power = 1;
    if (!measured.empty()) {  // since there were half as many terms, because the steps between single ones can differ a lot
        auto [count, less] = measured[0];
        for (const auto &[some, work_for_some] : measured)
            if (2 * some <= good) count = some, less = work_for_some;
        power = max(1.0, log(work / less) / log((double)good / (double)count));
    }
    const double from = (double)good;
    while (good < most) {
        const ll next = next_step(good);
        if (SPARE_WORK * work * pow((double)next / from, power) > WORK_AT_LARGEST) break;
        good = next;
    }
    return good;
}

// The same for a function of n in the language of digit_lists.cpp, which may be practical for any n of some length
static ll practical_n(const NativeSequence &search, ll known) {
    for (const ll limit : {1000000000000000LL, 1000000000000LL, 1000000000LL}) {
        try {
            // Numbers of several kinds, because the work can depend on the digits and on the factors
            for (const ll n : {limit, limit - 1, limit / 7 * 6 + 1, limit / 9 * 8 + 5, limit / 11 * 10, limit / 2 + 3, limit / 3}) {
                limited(WORK_FOR_ONE, [&](Limits &limits) { return search.compute(n, limits); });
            }
            return limit;
        }
        catch (const EvalError &) {
        }
    }
    const ll count = practical_count(search, known, LARGEST_LIST, PART_FOR_LISTS);
    return search.offset + count - 1;
}

// part: how much of the usual work it may take. It is less if others for this sequence were too slow already
static string try_list(const Engine &engine, const Sequence &sequence, const string &text, double part) {
    const size_t bar = text.find('|');
    const ll last = sequence.offset + (ll)sequence.terms.size() - 1;
    const auto read = [&](ll largest) {
        const string row = a_number(sequence.id) + "," + to_string(sequence.offset) + ",list,," + to_string(largest) + "," + text.substr(0, bar) + ",\"" + text.substr(bar + 1) + "\"";
        return read_table_row(row, [&](int id) { return engine.sequence(id); });
    };
    const NativeSequence search = read(1000000000000000);
    for (int source : search.sources) {
        if (!engine.sequence(source)) throw runtime_error("needs " + a_number(source));
        for (const NativeSequence *needed : engine.calculated_from(source))
            if (needed->id == sequence.id) throw runtime_error("needs itself");
    }
    const ll count = (ll)sequence.terms.size();
    check_first(search, sequence.terms, min(sequence.terms.size(), FIRST_TERMS), part * WORK_FOR_FIRST_TERMS / 50);
    check_first(search, sequence.terms, sequence.terms.size(), part * WORK_FOR_KNOWN_TERMS / 10);
    const ll largest = search.slow_alone ? sequence.offset + practical_count(search, count, LARGEST_LIST, PART_FOR_LISTS) - 1 : practical_n(search, count);
    return "fits\t\t" + to_string(max(last, largest)) + "\t" + text;
}

static string try_search(const Engine &engine, const string &kind, const Sequence &sequence, const string &text, const string &status) {
    const string row = a_number(sequence.id) + "," + to_string(sequence.offset) + "," + kind + "," + status + ",,,\"" + text + "\"";
    const NativeSequence search = read_table_row(row, [&](int id) { return engine.sequence(id); });
    for (int source : search.sources) {
        if (!engine.sequence(source)) throw runtime_error("needs " + a_number(source));
        for (const NativeSequence *needed : engine.calculated_from(source))
            for (int other : needed->sources)
                if (!engine.sequence(other)) throw runtime_error("needs " + a_number(other));
    }
    const ll known = (ll)sequence.terms.size(), most = *search.largest - search.offset + 1;
    if (known > most) throw runtime_error("the b-file goes further than such a search");
    check_first(search, sequence.terms, min(sequence.terms.size(), FIRST_TERMS), WORK_FOR_FIRST_TERMS);
    check_first(search, sequence.terms, sequence.terms.size(), WORK_FOR_KNOWN_TERMS);
    // a function of the n-th prime alone, such as its square, has no loop
    const ll practical = search.slow_alone ? practical_count(search, known, most) : most;
    return "fits\t" + status + "\t" + (practical < most ? to_string(search.offset + practical - 1) : "") + "\t" + text;
}

static string answer_for(const Engine &engine, const string &kind, const Sequence &sequence) {
    string reasons;
    vector<string> too_slow;  // the conditions of searches that took too much work, without where they start
    for (const string &text : sequence.searches) {
        // For a list, that is all before ,from(1))
        const string conditions = kind == "list" ? text.substr(0, text.rfind(",from(")) : text.substr(min(text.size(), text.find(';')));
        if (!conditions.empty() && find(too_slow.begin(), too_slow.end(), conditions) != too_slow.end()) continue;
        for (const string status : {"", "unproven"}) {
            try {
                if (kind == "list") return try_list(engine, sequence, text, 1.0 / (1 + 2 * (double)too_slow.size()));
                return try_search(engine, kind, sequence, text, status);
            }
            catch (const TooManyProofs &) {
                if (status.empty()) continue;
                too_slow.push_back(conditions);
                reasons += "\ttoo much work";
            }
            catch (const EvalError &error) {
                if (error.kind == Failure::Time) too_slow.push_back(conditions);
                reasons += "\t" + (error.kind == Failure::Time ? "too much work" : string(error.what()));
            }
            catch (const exception &error) {
                reasons += "\t" + string(error.what());
            }
            break;
        }
    }
    return "none" + reasons;
}

int main(int argc, char **argv) {
    const string kind = argc == 3 ? argv[2] : "";
    if (kind != "prime" && kind != "number" && kind != "list") {
        cerr << "usage: fit_search DIR prime|number|list < suggestions\n";
        return 2;
    }
    ios::sync_with_stdio(false);
    Engine engine;
    read_tables(engine, filesystem::path(argv[1]) / "tables");
    vector<Sequence> sequences;
    for (string line; getline(cin, line);) sequences.push_back(read_line(line));
    atomic<size_t> next = 0;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency()); i++)
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < sequences.size();) sequences[at].answer = answer_for(engine, kind, sequences[at]);
        });
    for (thread &worker : workers) worker.join();
    for (const Sequence &sequence : sequences) cout << a_number(sequence.id) << "\t" << sequence.answer << "\n";
}
