// fit_series: finds out which of the generating functions suggested for a sequence gives all of its known terms, which
// coefficient a(n) is, and up to which n the calculation is practical. For scripts/power_series.py.
//
// usage: fit_series [--quick] < suggestions      --quick doesn't look for the largest n, which takes most of the time
//
// Each line is about one sequence, with tabs in between: its A-number, the offset, the terms with spaces in between, and
// one or more suggestions. A suggestion is "factorials step shift text": the text says that
// a(n) = c(m) m!^factorials for m = step n + shift, as for "1 1 0 exp(x)". If that doesn't fit, others are tried, such
// as every second coefficient. Of those that give all terms, it takes the one with the least work. The answer has the
// same order:
//     A009006<tab>fits<tab>0<tab>1 1 0 1000<tab>1+tan(x)     which suggestion, and the row for web/data/tables
//     A000001<tab>none<tab>the reason for each suggestion, with tabs in between

#include <algorithm>
#include <array>
#include <atomic>
#include <iostream>
#include <set>
#include <sstream>
#include <thread>

#include "native/generating_functions.hpp"
#include "num/a_number.hpp"

// Limits count the work, not the time, so that the result is the same on every computer. The first is about a second.
// All known terms together may take longer, because that is only needed for the check.
static constexpr double WORK_AT_LARGEST = 4e8, WORK_FOR_KNOWN_TERMS = 1e10, WORK_TO_COMPARE = 1e9;
static constexpr size_t FEWEST_TERMS = 8;   // fewer don't show enough
static constexpr size_t COMPARED = 60;      // terms to tell quickly which coefficients could be the sequence
static constexpr ll LARGEST_STEP = 8;

struct Suggestion {
    int factorials;
    ll step, shift;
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
        words >> suggestion.factorials >> suggestion.step >> suggestion.shift >> suggestion.text;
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

// c(0), c(1), ... for a choice without factorials, and the same times m! for one with them. These are residues modulo a
// prime, or the numbers themselves for numerators, denominators and remainders.
using Coefficients = array<vector<Num>, 2>;

// the numbers that this choice gives for a(offset), ..., a(offset + count - 1)
static vector<Num> chosen(const Coefficients &c, const Choice &choice, ll offset, size_t count) {
    const vector<Num> &from = c[choice.factorials];
    vector<Num> result;
    for (ll n = offset; result.size() < count; n++) {
        const ll m = choice.step * n + choice.shift;
        if (m < 0 || m >= (ll)from.size()) break;
        result.push_back(from[m]);
    }
    return result;
}

// A polynomial that ends where the known terms do is only a list of them, not a generating function.
static void refuse_list(const vector<Num> &continued, size_t known) {
    const auto zero = [](const Num &c) { return c.is_zero(); };
    if (continued.size() > known && !zero(continued[known - 1]) &&
        all_of(continued.begin() + (ptrdiff_t)known, continued.end(), zero))
        throw runtime_error("is only a list of the terms");
}

// Which coefficients are the sequence? What the suggestion says, if that fits. Otherwise the only choice that fits. If
// there are several that differ further on, nothing says which one is right.
static Choice choose_from(const function<Coefficients(ll size)> &coefficients, const vector<Num> &wanted,
                          const Choice &expected, ll offset) {
    const size_t count = wanted.size();
    const ll size = 2 * (ll)count + offset + 8;
    const Coefficients start = coefficients(expected.step * size + max(0LL, expected.shift));
    if (chosen(start, expected, offset, count) == wanted) {
        refuse_list(chosen(start, expected, offset, 2 * count), count);
        return expected;
    }
    const Coefficients c = coefficients(LARGEST_STEP * (size + max(0LL, expected.shift)));
    vector<Choice> fitting;
    set<vector<Num>> continued;
    for (int factorials : {expected.factorials, 1 - expected.factorials})
        for (ll step = 1; step <= LARGEST_STEP; step++)
            for (ll first = 0; first <= max(0LL, offset) + step; first++) {  // which one is the first term
                const Choice choice{factorials, step, first - step * offset};
                if (chosen(c, choice, offset, count) != wanted) continue;
                fitting.push_back(choice);
                continued.insert(chosen(c, choice, offset, 2 * count));
            }
    if (fitting.empty()) throw runtime_error("doesn't give the terms");
    if (continued.size() > 1) throw runtime_error("fits in several ways");
    refuse_list(*continued.begin(), count);
    return fitting[0];
}

static vector<Num> first_terms(const Sequence &sequence, size_t most) {
    return {sequence.terms.begin(), sequence.terms.begin() + (ptrdiff_t)min(most, sequence.terms.size())};
}

static constexpr ll SPARE = 24;  // what solving an equation needs beyond the terms

// for a generating function
static Choice choose_modulo_prime(const Sequence &sequence, const Suggestion &suggestion, const Choice &expected,
                                  Limits &limits) {
    const SeriesMaker maker = read_series(suggestion.text);
    const vector<Num> terms = first_terms(sequence, COMPARED);
    ll below = 1 << 30;
    const ll size = LARGEST_STEP * (2 * (ll)terms.size() + sequence.offset + max(0LL, suggestion.shift) + 8) + SPARE;
    return with_next_prime(size, below, limits, [&](const Field &f) {
        auto coefficients = [&](ll count) {
            Coefficients result;
            const Series c = maker(f, count);
            for (size_t m = 0; m < c.size(); m++) {
                result[0].push_back((ll)c[m]);
                result[1].push_back((ll)f.mul(c[m], f.factorial((ll)m)));
            }
            return result;
        };
        vector<Num> wanted;
        for (const Num &term : terms) wanted.push_back((ll)f.from(term));
        return choose_from(coefficients, wanted, expected, sequence.offset);
    });
}

// for numerators, denominators and remainders
static Choice choose_exactly(const Sequence &sequence, const Suggestion &suggestion, const Choice &expected,
                             Limits &limits) {
    static constexpr size_t FEW = 16;  // these take longer, and all known terms are compared later anyway
    auto coefficients = [&](ll count) {
        Coefficients result;
        for (int factorials : {0, 1})
            result[factorials] = terms_of({.id = 0, .offset = 0, .largest = count, .text = suggestion.text,
                                           .factorials = factorials}, 0, count - 1, limits);
        return result;
    };
    return choose_from(coefficients, first_terms(sequence, FEW), expected, sequence.offset);
}

// for another series for each term, with or without factorials. Terms after the known ones can't show more here.
static Choice choose_for_each_term(const Sequence &sequence, const Suggestion &suggestion, const Choice &expected,
                                   Limits &limits) {
    static constexpr size_t FEW = 24;
    const vector<Num> terms = first_terms(sequence, FEW);
    const ll last = expected.step * (sequence.offset + (ll)terms.size() - 1) + expected.shift;
    if (expected.step * sequence.offset + expected.shift < 0) throw runtime_error("doesn't give the terms");
    ll below = 1 << 30;
    return with_next_prime(last + SPARE, below, limits, [&](const Field &f) {
        array<bool, 2> fits{true, true};
        for (size_t i = 0; i < terms.size() && (fits[0] || fits[1]); i++) {
            const ll n = sequence.offset + (ll)i, m = expected.step * n + expected.shift;
            const Residue c = read_series(suggestion.text, n)(f, m + 9).at(m), wanted = f.from(terms[i]);
            fits[0] = fits[0] && c == wanted;
            fits[1] = fits[1] && f.mul(c, f.factorial(m)) == wanted;
        }
        for (int factorials : {expected.factorials, 1 - expected.factorials})
            if (fits[factorials]) return Choice{factorials, expected.step, expected.shift};
        throw runtime_error("doesn't give the terms");
    });
}

// for at(N^2,...), which says itself which coefficients they are
static Choice choose_at_positions(const Sequence &sequence, const Suggestion &suggestion, const Choice &expected,
                                  Limits &limits) {
    static constexpr size_t FEW = 8;
    const vector<Num> terms = first_terms(sequence, FEW);
    const GeneratingFunction series{.id = 0, .offset = sequence.offset, .largest = 0, .text = suggestion.text,
                                    .factorials = suggestion.factorials};
    if (terms_of(series, sequence.offset, sequence.offset + (ll)terms.size() - 1, limits) != terms)
        throw runtime_error("doesn't give the terms");
    return expected;
}

static Choice choose(const Sequence &sequence, const Suggestion &suggestion, Limits &limits) {
    const Choice expected{suggestion.factorials, suggestion.step, suggestion.shift};
    const auto method = is_at_position(suggestion.text) ? choose_at_positions : is_exact_part(suggestion.text) ? choose_exactly
                             : uses_term_index(suggestion.text) ? choose_for_each_term : choose_modulo_prime;
    return method(sequence, suggestion, expected, limits);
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
    if (is_at_position(series.text)) {
        const ll last = series.offset + (ll)terms.size() - 1;
        const double alone = limited(WORK_FOR_KNOWN_TERMS, [&](Limits &limits) {
            terms_of(series, last, last, limits);
            return (double)limits.work();
        });
        return uses_term_index(series.text) ? alone * max(1.0, (double)terms.size() / 3) : alone;
    }
    const double primes = digits / DIGITS_PER_PRIME + EXTRA_PRIMES;
    const ll last = series.offset + (ll)terms.size() - 1, size = series.step * last + series.shift + 9;
    const double count = (double)terms.size(), series_needed = uses_term_index(series.text) ? count / 3 : 1;
    const double one = limited(WORK_FOR_KNOWN_TERMS / primes, [&](Limits &limits) {
        ll below = 1 << 30;
        with_next_prime(size + SPARE, below, limits, [&](const Field &f) {
            read_series(series.text, last)(f, size);
            return 0;
        });
        return (double)limits.work();
    });
    return primes * (series_needed * one + count * primes);
}

// 1, 2 or 5 times a power of ten: the largest one that doesn't take too much work, but at least n = known. It calculates
// a few terms at once, because every second or third one is easy if it is 0.
static ll find_largest(const GeneratingFunction &series, ll known) {
    static constexpr ll NEIGHBORS = 12;
    ll largest = known;
    double before = 0, latest = 0;  // the work for the last two
    for (ll power = is_at_position(series.text) ? 10 : 100; power <= 1000000; power *= 10) {  // x^(n^2) gets long early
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
