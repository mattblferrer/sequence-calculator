// fit_series: finds out which of the generating functions suggested for a sequence gives all of its known terms, which
// coefficient a(n) is, and up to which n the calculation is practical. For scripts/power_series.py.
//
// usage: fit_series [--quick] < suggestions      --quick doesn't look for the largest n, which takes most of the time
//
// Each line is about one sequence, with tabs in between: its A-number, the offset, the terms with spaces in between, and
// one or more suggestions. A suggestion is "factorials shift text": the text says that
// a(n) = c(n + shift) n!^factorials, as for "1 0 exp(x)". If that doesn't fit, others are tried, such as every second
// coefficient. Of those that give all terms, it takes the one with the least work. The answer has the same order:
//     A009006<tab>fits<tab>0<tab>1 1 0 1000<tab>1+tan(x)     which suggestion, and the row for web/data/tables
//     A000001<tab>none<tab>the reason for each suggestion, with tabs in between

#include <algorithm>
#include <atomic>
#include <iostream>
#include <set>
#include <sstream>
#include <thread>

#include "native/generating_functions.hpp"
#include "num/a_number.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. The first is about a second.
static constexpr double WORK_AT_LARGEST = 4e8, WORK_FOR_KNOWN_TERMS = 2e9, WORK_TO_COMPARE = 1e9;
static constexpr size_t FEWEST_TERMS = 8;   // fewer don't show enough
static constexpr size_t COMPARED = 60;      // terms to tell quickly which coefficients could be the sequence
static constexpr ll LARGEST_STEP = 8;

struct Suggestion {
    int factorials;
    ll shift;
    string text;
};

struct Sequence {
    int id;
    ll offset;
    vector<Num> terms;
    vector<Suggestion> suggestions;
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
    for (size_t i = 3; i < fields.size(); i++) {
        istringstream words(fields[i]);
        Suggestion suggestion;
        words >> suggestion.factorials >> suggestion.shift >> suggestion.text;
        sequence.suggestions.push_back(suggestion);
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

struct Choice {
    int factorials;
    ll step, shift;
};

// the numbers that this choice gives for a(offset), ..., a(offset + count - 1), modulo a prime
static Series chosen(const Field &f, const Series &c, const Choice &choice, ll offset, size_t count) {
    Series result;
    for (ll n = offset; result.size() < count; n++) {
        const ll m = choice.step * n + choice.shift;
        if (m < 0 || m >= (ll)c.size()) break;
        result.push_back(choice.factorials ? f.mul(c[m], f.factorial(m)) : c[m]);
    }
    return result;
}

// A polynomial that ends where the known terms do is only a list of them, not a generating function.
static void refuse_list(const Series &continued, size_t known) {
    const auto zero = [](Residue c) { return c == 0; };
    if (!zero(continued[known - 1]) && all_of(continued.begin() + (ptrdiff_t)known, continued.end(), zero))
        throw runtime_error("is only a list of the terms");
}

// Which coefficients are the sequence? What the suggestion says, if that fits. Otherwise the only choice that fits. If
// there are several that differ further on, nothing says which one is right.
static Choice choose(const Sequence &sequence, const Suggestion &suggestion, Limits &limits) {
    static constexpr ll SPARE = 24;  // what solving an equation needs beyond the terms
    const size_t count = min(COMPARED, sequence.terms.size());
    const ll step_1 = 2 * (ll)count + sequence.offset + max(0LL, suggestion.shift) + 8, size = LARGEST_STEP * step_1;
    const Field f(Field::prime_for(size + SPARE), size + SPARE, limits);
    const SeriesMaker maker = read_series(suggestion.text);
    Series wanted;
    for (size_t i = 0; i < count; i++) wanted.push_back(f.from(sequence.terms[i]));

    const Choice expected{suggestion.factorials, 1, suggestion.shift};
    const Series start = maker(f, step_1);
    if (chosen(f, start, expected, sequence.offset, count) == wanted) {
        refuse_list(chosen(f, start, expected, sequence.offset, 2 * count), count);
        return expected;
    }
    const Series c = maker(f, size);
    vector<Choice> fitting;
    set<Series> continued;
    for (int factorials : {suggestion.factorials, 1 - suggestion.factorials})
        for (ll step = 1; step <= LARGEST_STEP; step++)
            for (ll first = 0; first <= max(0LL, sequence.offset) + step; first++) {  // which one is the first term
                const Choice choice{factorials, step, first - step * sequence.offset};
                if (chosen(f, c, choice, sequence.offset, count) != wanted) continue;
                fitting.push_back(choice);
                continued.insert(chosen(f, c, choice, sequence.offset, 2 * count));
            }
    if (fitting.empty()) throw runtime_error("doesn't give the terms");
    if (continued.size() > 1) throw runtime_error("fits in several ways");
    refuse_list(*continued.begin(), count);
    return fitting[0];
}

// A suggestion that gives the first terms, and about how much work all known terms are with it
struct Candidate {
    size_t number;  // of the suggestion
    GeneratingFunction series;
    double work;
};

// One prime, times the number of primes that the largest term needs. If one alone is too much, this throws an error.
static double estimate(const GeneratingFunction &series, const vector<Num> &terms) {
    static constexpr double DIGITS_PER_PRIME = 8.7, EXTRA_PRIMES = 4;
    double digits = 0;
    for (const Num &term : terms) digits = max(digits, (double)term.digits());
    const double primes = digits / DIGITS_PER_PRIME + EXTRA_PRIMES;
    const ll last = series.offset + (ll)terms.size() - 1, size = series.step * last + series.shift + 9;
    const double one = limited(WORK_FOR_KNOWN_TERMS / primes, [&](Limits &limits) {
        const Field f(Field::prime_for(size + 24), size + 24, limits);
        read_series(series.text)(f, size);
        return (double)limits.work();
    });
    return primes * (one + (double)terms.size() * primes);
}

// 1, 2 or 5 times a power of ten: the largest one that doesn't take too much work, but at least n = known. It calculates
// a few terms at once, because every second or third one is easy if it is 0.
static ll find_largest(const GeneratingFunction &series, ll known) {
    static constexpr ll NEIGHBORS = 12;
    ll largest = known;
    double before = 0, latest = 0;  // the work for the last two
    for (ll power = 100; power <= 1000000; power *= 10) {
        for (ll n : {power, 2 * power, 5 * power}) {
            if (n <= known) continue;
            if (before > 0 && latest * latest / before > 2 * WORK_AT_LARGEST) return largest;  // if it grows as it did
            before = latest;
            try {
                latest = limited(WORK_AT_LARGEST, [&](Limits &limits) {
                    terms_of(series, max(series.offset, n - NEIGHBORS), n, limits);
                    return (double)limits.work();
                });
            }
            catch (const EvalError &) {
                return largest;
            }
            largest = n;
        }
    }
    return largest;
}

static string answer_for(const Sequence &sequence, bool quick) {
    if (find_native(sequence.id)) return "none\tbuilt in already";
    if (sequence.terms.size() < FEWEST_TERMS) return "none\ttoo few terms to compare with";
    const ll last = sequence.offset + (ll)sequence.terms.size() - 1;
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
    for (size_t i = 0; i < sequence.suggestions.size(); i++) {
        try_it([&] {
            const Suggestion &suggestion = sequence.suggestions[i];
            const Choice choice =
                limited(WORK_TO_COMPARE, [&](Limits &limits) { return choose(sequence, suggestion, limits); });
            GeneratingFunction series{.id = sequence.id, .offset = sequence.offset, .largest = last,
                                      .text = suggestion.text, .factorials = choice.factorials, .step = choice.step,
                                      .shift = choice.shift};
            candidates.push_back({i, series, estimate(series, sequence.terms)});
        });
    }
    // the one with the least work, or the first of them
    stable_sort(candidates.begin(), candidates.end(), [](auto &a, auto &b) { return a.work < b.work; });
    for (const Candidate &candidate : candidates) {
        const GeneratingFunction &series = candidate.series;
        const bool good = try_it([&] {
            if (candidate.work > WORK_FOR_KNOWN_TERMS) throw runtime_error("too much work");
            const vector<Num> terms = limited(2 * WORK_FOR_KNOWN_TERMS, [&](Limits &limits) {
                return terms_of(series, sequence.offset, last, limits);
            });
            if (terms != sequence.terms) throw runtime_error("gives only the first terms");
        });
        if (!good) continue;
        ostringstream row;
        row << "fits\t" << candidate.number << "\t" << series.factorials << " " << series.step << " " << series.shift
            << " " << (quick ? last : find_largest(series, last)) << "\t" << series.text;
        return row.str();
    }
    return "none" + reasons;
}

int main(int argc, char **argv) {
    const bool quick = argc == 2 && string(argv[1]) == "--quick";
    if (argc > 1 && !quick) {
        cerr << "usage: fit_series [--quick] < suggestions\n";
        return 2;
    }
    ios::sync_with_stdio(false);
    vector<Sequence> sequences;
    for (string line; getline(cin, line);) sequences.push_back(read_line(line));
    atomic<size_t> next = 0;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency() - 1); i++) {
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < sequences.size();) sequences[at].answer = answer_for(sequences[at], quick);
        });
    }
    for (thread &worker : workers) worker.join();
    for (const Sequence &sequence : sequences) cout << a_number(sequence.id) << "\t" << sequence.answer << "\n";
}
