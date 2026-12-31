#include "engine/engine.hpp"

#include <sstream>

const char *name_of(Trust trust) {
    switch (trust) {
        case Trust::Published: return "Published";
        case Trust::Native: return "Native";
        default: return "Unproven";
    }
}

const char *name_of(Failure failure) {
    switch (failure) {
        case Failure::BelowOffset: return "BelowOffset";
        case Failure::NotAvailable: return "NotAvailable";
        case Failure::Time: return "Time";
        case Failure::TooLarge: return "TooLarge";
        default: return "Internal";
    }
}

// ---- data files ----

static string file_name(int id) { return a_number(id).substr(1, 3); }  // A045000 is in terms/045.txt

struct Engine::Walk {
    map<int, bool> visited;  // true after the ones it needs are done too
    vector<const NativeSequence *> sequences;
    set<string> missing_tables;
};

void Engine::walk(int id, Walk &found) const {
    if (auto before = found.visited.find(id); before != found.visited.end()) {
        if (!before->second) throw runtime_error(a_number(id) + " is calculated from itself");
        return;
    }
    found.visited[id] = false;
    const string table = "tables/" + file_name(id) + ".csv";
    if (!find_native(id) && !files.count(table)) found.missing_tables.insert(table);
    if (const NativeSequence *native = sequence(id)) {
        found.sequences.push_back(native);
        for (int source : native->sources) walk(source, found);
    }
    found.visited[id] = true;
}

vector<string> Engine::missing_files(int id) const {
    Walk found;
    walk(id, found);
    if (!found.missing_tables.empty()) return {found.missing_tables.begin(), found.missing_tables.end()};
    const string published_terms = "terms/" + file_name(id) + ".txt";
    if (sequence(id) && !files.count(published_terms)) return {published_terms};
    return {};
}

vector<const NativeSequence *> Engine::calculated_from(int id) const {
    Walk found;
    walk(id, found);
    return found.sequences;
}

void Engine::add_file(const string &path, const string &text) {
    try {
        if (path.rfind("tables/", 0) == 0) {
            istringstream lines(text);
            string line;
            if (getline(lines, line) && line != TABLE_COLUMNS)
                throw runtime_error("the first line isn't " + TABLE_COLUMNS);
            while (getline(lines, line)) {
                NativeSequence sequence = read_table_row(line, [this](int id) { return this->sequence(id); });
                from_tables[sequence.id] = std::move(sequence);
            }
        }
        else add_terms(text);
    }
    catch (const exception &error) {
        throw runtime_error(path + ": " + error.what());
    }
    files.insert(path);
}

const NativeSequence *Engine::sequence(int id) const {
    if (const NativeSequence *native = find_native(id)) return native;
    auto found = from_tables.find(id);
    return found == from_tables.end() ? nullptr : &found->second;
}

vector<int> Engine::available() const {
    set<int> ids;
    for (const NativeSequence &native : native_sequences()) ids.insert(native.id);
    for (auto &[id, sequence] : from_tables) ids.insert(id);
    return {ids.begin(), ids.end()};
}

// A000045 0 0,1,1,2,3,5,... Fibonacci numbers     <- A-number, offset, terms, name
void Engine::add_terms(const string &text) {
    istringstream lines(text);
    string word, list;
    Published entry;
    while (lines >> word >> entry.offset >> list) {
        getline(lines, entry.name);  // the rest of the line, with the space in front of it
        entry.name.erase(0, 1);
        entry.terms.clear();
        istringstream items(list);
        for (string item; getline(items, item, ',');) entry.terms.push_back(Num(item));
        terms[parse_a_number(word)] = entry;
    }
    if (!lines.eof()) throw runtime_error("bad line in a file of terms");
}

const Published *Engine::published(int id) const {
    auto found = terms.find(id);
    return found == terms.end() ? nullptr : &found->second;
}

// ---- input ----

int parse_a_number(const string &text) {
    if (text.size() < 2 || text.size() > 7 || toupper(text[0]) != 'A' ||
        text.find_first_not_of("0123456789", 1) != string::npos)
        throw runtime_error("\"" + text + "\" is not an A-number, such as A000045");
    return stoi(text.substr(1));
}

static Num parse_n(string text) {
    text.erase(0, text.find_first_not_of(" "));
    text.erase(text.find_last_not_of(" ") + 1);
    size_t digits = text.rfind('-', 0) == 0 ? 1 : 0;
    if (text.empty()) throw runtime_error("n is missing. Enter a whole number, or a range such as 0..50");
    if (digits == text.size() || text.find_first_not_of("0123456789", digits) != string::npos)
        throw runtime_error("\"" + text + "\" is not a whole number or a range such as 0..50");
    return Num(text);
}

Range parse_range(const string &text) {
    size_t dots = text.find("..");
    if (dots == string::npos) {
        Num n = parse_n(text);
        return {n, n, true};
    }
    Range range{parse_n(text.substr(0, dots)), parse_n(text.substr(dots + 2)), false};
    if (range.to < range.from) throw runtime_error("the range ends before it starts");
    if (range.to - range.from >= Num(Range::MAX_TERMS))
        throw runtime_error("a range can have at most " + std::to_string(Range::MAX_TERMS) + " terms");
    return range;
}

// ---- calculations ----

Calculation::Calculation(const Engine &engine, int id, Limits limits)
    : engine(engine), id(id), native(engine.sequence(id)), limits(std::move(limits)) {
    if (!native) return;
    several = compute_several(*native);
    for (const NativeSequence *sequence : engine.calculated_from(id)) {
        proven = proven && sequence->proven;
        from_oeis = from_oeis || sequence->from_oeis;
    }
}

string Calculation::explain_unproven() const {
    const Published *known = engine.published(id);
    const ll matched = known ? max(0LL, (ll)known->terms.size() - native->given) : 0;
    const string start = native->proven ? "It is calculated from another sequence, for which the OEIS only gives a recurrence as a conjecture."
                                        : "The OEIS gives this recurrence as a conjecture.";
    return "Beyond the terms in the OEIS. " + start + " It gives " + std::to_string(matched) +
           " published terms correctly, but it may still be wrong here.";
}

string Calculation::explain(const Answer &answer, const Num &n) const {
    if (answer.disagrees)
        return "The OEIS lists this term, but the algorithm computed something else. This is the published value, not a "
               "computed one.";
    if (answer.trust == Trust::Published && n - Num(native->offset) < Num(native->given))
        return "The OEIS lists this term. It is one of the first ones, which the calculation starts from.";
    if (answer.trust == Trust::Published) return "The OEIS lists this term, and the computed value matches it.";
    if (answer.trust == Trust::Unproven) return explain_unproven();
    if (from_oeis)
        return "Beyond the terms in the OEIS. Computed by our algorithm, with a formula that the OEIS lists as a fact.";
    return "Beyond the terms in the OEIS. Computed by an algorithm written and tested in this project.";
}

// For a range, a sequence that can compute all terms at once does so, with some to spare for the next ones.
Num Calculation::compute(const Num &n) {
    const ll cap = native->largest ? min(*native->largest, native->list_up_to) : native->list_up_to;
    bool alone = !asked || !native->list || n > Num(cap);
    asked = true;
    if (alone) return several(n, limits);
    ll index = (n - Num(native->offset)).small();
    if (index >= (ll)listed.size()) {
        try {
            listed = native->list(min(cap, native->offset + index + index / 4 + 10), limits);
        }
        catch (const EvalError &error) {
            if (error.kind != Failure::TooLarge) throw;
            // the spare ones were too large, but maybe not this one, or not if the others aren't kept
            try {
                listed = native->list(n.small(), limits);
            }
            catch (const EvalError &alone) {
                if (alone.kind != Failure::TooLarge) throw;
                return compute_native(*native, n, limits);
            }
        }
    }
    return listed[index];
}

Outcome Calculation::judge(const Num &n) {
    if (!native) return Problem{Failure::NotAvailable, a_number(id) + " has no algorithm in this project yet"};
    ll first = native->offset;
    if (n < Num(first)) return Problem{Failure::BelowOffset, a_number(id) + " starts at n = " + std::to_string(first)};

    double start = limits.elapsed_ms();
    Answer answer;
    answer.trust = proven ? Trust::Native : Trust::Unproven;
    answer.value = compute(n);
    answer.ms = limits.elapsed_ms() - start;
    // The first terms in a table are from the OEIS, sometimes from the longer list that the engine doesn't have.
    if (native->from_oeis && n - Num(first) < Num(native->given)) answer.trust = Trust::Published;
    const Published *known = engine.published(id);
    if (known && n - Num(first) < Num((ll)known->terms.size())) {
        const Num &term = known->terms[(n - Num(first)).small()];
        answer.trust = Trust::Published;
        answer.disagrees = answer.value != term;
        answer.value = term;
    }
    answer.explanation = explain(answer, n);
    return answer;
}

Outcome Calculation::term(const Num &n) {
    try {
        return judge(n);
    }
    catch (const EvalError &error) {
        return Problem{error.kind, error.what(), error.raising_helps};
    }
    catch (const bad_alloc &) {
        return Problem{Failure::TooLarge, "the calculation ran out of memory"};
    }
    catch (const exception &error) {
        return Problem{Failure::Internal, error.what()};
    }
}
