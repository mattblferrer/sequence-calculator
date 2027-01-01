// check_native: checks the native library against the terms published in the OEIS, or times it. A sequence only passes if
// it gives every term in its entry and, if it has one, in its b-file, the longer list of terms.
//
// usage: check_native [options]            check all native sequences
//   --only A000005,A000010                check just these
//   --time A000005,A000010                print how far each gets in 100 ms, for the ledger; needs no reference data
//   --reference DIR                       made by scripts/import_oeis.py (default reference). Without it, the exit code
//                                         is 77, which CTest shows as skipped
//   --tables DIR                          has tables/ in it (default web/data)
//   --seconds 20                          the time limit for one calculation (default 60). Scripts that choose what to add
//                                         use less, so that a slower or busier computer can check it too
//   --wrong-bfiles FILE                   the b-files that are known to be wrong (default tools/wrong_bfiles.csv)
//   --wrong-terms FILE                    the same for terms in entries (default tools/wrong_terms.csv)

#include <chrono>
#include <condition_variable>
#include <deque>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

#include "engine/engine.hpp"

namespace fs = std::filesystem;

static double now_ms() {
    return chrono::duration<double, milli>(chrono::steady_clock::now().time_since_epoch()).count();
}

static string read_file(const fs::path &path) {
    ostringstream text;
    if (ifstream file(path, ios::binary); file) text << file.rdbuf();
    return text.str();
}

// A b-file that is known to be wrong (D24): its terms before n = from are right, and exactly this
// many of the others are wrong.
struct WrongBfile {
    ll from, wrong;
};

// Lines such as A357975,233,4655,"why", after one with the names of the columns.
static map<int, WrongBfile> read_wrong_bfiles(const fs::path &path) {
    map<int, WrongBfile> found;
    istringstream lines(read_file(path));
    string line;
    getline(lines, line);
    while (getline(lines, line)) {
        istringstream row(line);
        string id, from, wrong;
        getline(row, id, ',');
        getline(row, from, ',');
        getline(row, wrong, ',');
        found[stoi(id.substr(1))] = {stoll(from), stoll(wrong)};
    }
    return found;
}

// A term in an entry that is known to be wrong (D33).
struct WrongTerm {
    Num n, published, computed;
};

// Lines such as A006447,25,62,124,"why", after one with the names of the columns.
static map<int, vector<WrongTerm>> read_wrong_terms(const fs::path &path) {
    map<int, vector<WrongTerm>> found;
    istringstream lines(read_file(path));
    string line;
    getline(lines, line);
    while (getline(lines, line)) {
        istringstream row(line);
        string id, n, published, computed;
        getline(row, id, ',');
        getline(row, n, ',');
        getline(row, published, ',');
        getline(row, computed, ',');
        found[stoi(id.substr(1))].push_back({Num(n), Num(published), Num(computed)});
    }
    return found;
}

// One sequence. The threads share its terms in pieces, because a single one would take minutes for some of the long lists.
struct Check {
    const NativeSequence *native;
    string text, problem;  // the line to print about it, and why it failed without a wrong term
    vector<pair<Num, Num>> terms;  // n and a(n), first those in the b-file
    size_t in_bfile = 0;
    set<size_t> wrong;  // which of the terms
    vector<WrongTerm> known;  // terms in the entry that are known to be wrong
    set<size_t> allowed;      // those of them that were found, with exactly these values
    size_t left = 0;    // pieces that aren't done yet
    bool done = false;
};

struct Piece {
    Check *check;
    size_t from, to;
    bool at_once = false;  // compare with all terms from one calculation
};

// Lines such as "12 144", with comments after #.
static vector<pair<Num, Num>> read_bfile(const fs::path &path) {
    vector<pair<Num, Num>> terms;
    istringstream lines(read_file(path));
    for (string line; getline(lines, line);) {
        istringstream words(line.substr(0, line.find('#')));
        string n, value;
        if (words >> n >> value) terms.push_back({Num(n), Num(value)});
    }
    return terms;
}

static void prepare(Check &check, const Engine &engine, bool has_bfile, const fs::path &reference) {
    const NativeSequence &native = *check.native;
    string id = a_number(native.id);
    check.text = id + ": ";
    const Published *published = engine.published(native.id);
    if (!published) {
        check.problem = "no published terms";
        return;
    }
    check.text += std::to_string(published->terms.size()) + " published terms, ";
    if (native.given) check.text += std::to_string(native.given) + " of them given, ";
    if (published->offset != native.offset) check.problem = "they start at n = " + std::to_string(published->offset);
    if (has_bfile) {
        check.terms = read_bfile(reference / "bfiles" / ("b" + id.substr(1) + ".txt"));
        check.in_bfile = check.terms.size();
        check.text += std::to_string(check.in_bfile) + " in the b-file, ";
        if (check.terms.empty()) check.problem = "the b-file isn't there: run scripts/fetch_bfiles.py";
    }
    for (size_t i = 0; i < published->terms.size(); i++)
        check.terms.push_back({native.offset + (ll)i, published->terms[i]});
}

static bool is_known(const Check &check, size_t i, const Num &computed) {
    const auto &[n, published] = check.terms[i];
    return i >= check.in_bfile && any_of(check.known.begin(), check.known.end(), [&](const WrongTerm &term) {
        return term.n == n && term.published == published && term.computed == computed;
    });
}

static double limit_ms = 60000;  // for each piece, see --seconds

static void run(const Piece &piece, mutex &lock) {
    Check &check = *piece.check;
    {
        lock_guard<mutex> guard(lock);
        if (check.problem.starts_with("stopped")) return;  // it has failed already, and the other pieces can be slow too
    }
    try {
        Limits limits(now_ms, limit_ms, 1000000);
        vector<Num> all;
        if (piece.at_once) {
            Num last = 0;
            for (auto &[n, value] : check.terms) last = max(last, n);
            const auto largest = check.native->largest;  // the list ignores it, but the calculator doesn't
            if (largest && last > Num(*largest))
                throw runtime_error("the calculator only goes up to n = " + std::to_string(*largest));
            all = check.native->list(last.small(), limits);
        }
        const ComputeOne compute = compute_several(*check.native);
        for (size_t i = piece.from; i < piece.to; i++) {
            auto &[n, value] = check.terms[i];
            const Num term = piece.at_once ? all.at((n - Num(check.native->offset)).small())
                                           : compute(n, limits);
            if (term != value) {
                lock_guard<mutex> guard(lock);
                (is_known(check, i, term) ? check.allowed : check.wrong).insert(i);
            }
        }
    }
    catch (const exception &error) {
        lock_guard<mutex> guard(lock);
        check.problem = string("stopped with an error: ") + error.what();
    }
}

static vector<Piece> split(Check &check) {
    static constexpr size_t PIECE = 50;  // each has a time limit, also in the slow sanitizer build
    static constexpr size_t SAMPLES = 40;
    vector<Piece> pieces;
    const size_t count = check.terms.size();
    if (check.native->list && count) {
        // One calculation gives every term. Some are computed alone too, as for a single n on the page.
        pieces.push_back({&check, 0, count, true});
        if (check.native->slow_alone) {  // halfway, a quarter of the way, ..., so together they take less than the list
            for (size_t i = count; i > 0;) i /= 2, pieces.push_back({&check, i, i + 1});
        }
        else for (size_t i = 0; i < count; i += count / SAMPLES + 1) pieces.push_back({&check, i, i + 1});
        return pieces;
    }
    // What a piece remembers helps with its next terms, so those can be longer. The first of each is computed alone.
    const size_t length = check.native->remembering ? max(PIECE, count / SAMPLES) : PIECE;
    for (size_t from = 0; from < count; from += length) pieces.push_back({&check, from, min(from + length, count)});
    return pieces;
}

// Takes the wrong terms of a b-file that is known to be wrong out of those that count, and says how many there are. If
// they aren't exactly the ones that are known, the sequence fails.
static void allow(Check &check, const WrongBfile &known) {
    const auto entry = check.wrong.lower_bound(check.in_bfile);
    const ll wrong = distance(check.wrong.begin(), entry);
    const bool before = any_of(check.wrong.begin(), entry,
                               [&](size_t i) { return check.terms[i].first < Num(known.from); });
    if (wrong != known.wrong || before) {
        check.problem = std::to_string(wrong) + " wrong in the b-file, which isn't what tools/wrong_bfiles.csv says";
        return;
    }
    check.text += std::to_string(wrong) + " of them known to be wrong there, ";
    check.wrong.erase(check.wrong.begin(), entry);
}

// The same for terms in the entry. If the OEIS corrects one, the sequence fails until the list is corrected too.
static void allow_terms(Check &check) {
    if (check.allowed.size() == check.known.size())
        check.text += std::to_string(check.known.size()) + " of them known to be wrong in the entry, ";
    else check.problem = "the wrong terms in the entry aren't those that tools/wrong_terms.csv says";
}

// Checks the sequences on all cores, and prints them in order. Each thread takes the next piece of a sequence that is
// open. If there is none, it opens the next one. So none of them waits for a slow sequence, and only a few are open at a
// time: the b-files of all of them together may not fit in memory.
class Checker {
public:
    Checker(const Engine &engine, const vector<const NativeSequence *> &sequences, const fs::path &reference,
            const set<string> &with_bfile, const map<int, WrongBfile> &wrong_bfiles,
            const map<int, vector<WrongTerm>> &wrong_terms)
        : engine(engine), reference(reference), with_bfile(with_bfile), wrong_bfiles(wrong_bfiles), checks(sequences.size()) {
        for (size_t i = 0; i < checks.size(); i++) {
            checks[i].native = sequences[i];
            if (const auto known = wrong_terms.find(sequences[i]->id); known != wrong_terms.end())
                checks[i].known = known->second;
        }
    }

    int run_all() {  // how many failed
        vector<thread> workers;
        for (int i = 0; i < max(1, (int)thread::hardware_concurrency()); i++) workers.emplace_back([this] { work(); });
        for (thread &worker : workers) worker.join();
        return failed;
    }

    size_t terms = 0;  // compared so far

private:
    void work() {
        unique_lock<mutex> guard(lock);
        while (true) {
            if (!pieces.empty()) {
                const Piece piece = pieces.front();
                pieces.pop_front();
                guard.unlock();
                run(piece, lock);
                guard.lock();
                if (--piece.check->left == 0) finish(*piece.check);
            }
            else if (opened < checks.size()) {
                Check &check = checks[opened++];
                guard.unlock();
                vector<Piece> parts;
                try {
                    prepare(check, engine, with_bfile.count(a_number(check.native->id)), reference);
                    parts = split(check);
                }
                catch (const exception &error) {  // such as a b-file that can't be read
                    check.problem = string("stopped with an error: ") + error.what();
                }
                guard.lock();
                check.left = parts.size();
                pieces.insert(pieces.end(), parts.begin(), parts.end());
                if (parts.empty()) finish(check);
                changed.notify_all();
            }
            else if (printed == checks.size()) return;
            else changed.wait(guard);  // the last sequences may still get pieces
        }
    }

    // with the lock
    void finish(Check &check) {
        const auto known = wrong_bfiles.find(check.native->id);
        if (known != wrong_bfiles.end() && check.problem.empty()) allow(check, known->second);
        if (!check.known.empty() && check.problem.empty()) allow_terms(check);
        check.text += check.problem.empty() ? std::to_string(check.wrong.size()) + " wrong" : check.problem;
        failed += !check.wrong.empty() || !check.problem.empty();
        terms += check.terms.size();
        vector<pair<Num, Num>>().swap(check.terms);  // "= {}" would keep the memory
        check.done = true;
        for (; printed < checks.size() && checks[printed].done; printed++) cout << checks[printed].text << "\n";
        if (printed == checks.size()) changed.notify_all();
    }

    const Engine &engine;
    const fs::path &reference;
    const set<string> &with_bfile;
    const map<int, WrongBfile> &wrong_bfiles;

    mutex lock;  // for all of these, and for what the pieces of a sequence find
    condition_variable changed;
    vector<Check> checks;
    deque<Piece> pieces;
    size_t opened = 0, printed = 0;
    int failed = 0;
};

static int check_all(const Engine &engine, const vector<const NativeSequence *> &sequences, const fs::path &reference,
                     const map<int, WrongBfile> &wrong_bfiles, const map<int, vector<WrongTerm>> &wrong_terms) {
    set<string> with_bfile;
    istringstream listed(read_file(reference / "bfiles.txt"));
    for (string id; listed >> id;) with_bfile.insert(id);
    if (with_bfile.empty()) {
        cout << "there is no bfiles.txt in " << reference.string() << ": run scripts/import_oeis.py\n";
        return 1;
    }
    Checker checker(engine, sequences, reference, with_bfile, wrong_bfiles, wrong_terms);
    const int failed = checker.run_all();
    cout << checker.terms << " terms compared\n" << sequences.size() << " checked, " << failed << " failed\n";
    return failed ? 1 : 0;
}

// The largest n of the form 10^k - 3 that takes at most 100 ms, and the time it took. Powers of ten themselves would be
// too easy for everything that factors n. If the sequence grows so fast that it ends before 7, such as n^(n^n), it is the
// largest n that it has. One at a time, so that the sequences don't slow each other down.
static void print_time(const NativeSequence &native) {
    static constexpr double MAX_MS = 100;
    vector<ll> candidates;
    ll power = 1;
    for (int k = 1; k <= 18; k++) {
        power *= 10;  // not after the last step, because 10^19 is too large
        ll n = power - 3;
        if (n >= native.offset && (!native.largest || n <= *native.largest)) candidates.push_back(n);
    }
    if (candidates.empty() && native.largest) candidates.push_back(*native.largest);

    ll best_n = -1;
    double best_ms = 0;
    for (ll n : candidates) {
        double fastest = 1e9;
        try {
            for (int i = 0; i < 3 && (i == 0 || fastest <= MAX_MS); i++) {
                double start = now_ms();
                Limits limits(now_ms, best_n < 0 ? 10000 : MAX_MS, 1000000);  // more time for the first, so there is one
                compute_native(native, n, limits);
                fastest = min(fastest, now_ms() - start);
            }
        }
        catch (const EvalError &) {  // too slow or too large
            break;
        }
        if (best_n >= 0 && fastest > MAX_MS) break;
        best_n = n;
        best_ms = fastest;
        if (fastest > MAX_MS) break;
    }
    cout << a_number(native.id) << " ";
    if (best_n < 0) cout << "- -\n";
    else cout << best_n << " " << fixed << setprecision(4) << best_ms << "\n";
}

static vector<const NativeSequence *> read_list(const Engine &engine, const string &text) {
    vector<const NativeSequence *> sequences;
    istringstream list(text);
    for (string name; getline(list, name, ',');) {
        if (const NativeSequence *native = engine.sequence(stoi(name.substr(1)))) sequences.push_back(native);
        else cout << name << ": not native\n";
    }
    return sequences;
}

int main(int argc, char **argv) {
    map<string, string> options{{"--only", ""}, {"--time", ""}, {"--reference", "reference"}, {"--tables", "web/data"}, {"--seconds", "60"},
                                {"--wrong-bfiles", "tools/wrong_bfiles.csv"}, {"--wrong-terms", "tools/wrong_terms.csv"}};
    for (int i = 1; i < argc; i += 2) {
        if (!options.count(argv[i]) || i + 1 == argc) {
            cerr << "usage: check_native [--only LIST | --time LIST] [--reference DIR] [--tables DIR] [--seconds N] "
                    "[--wrong-bfiles FILE] [--wrong-terms FILE]\n";
            return 2;
        }
        options[argv[i]] = argv[i + 1];
    }
    limit_ms = 1000 * stod(options["--seconds"]);
    Engine engine;  // filled before the threads start
    fs::path reference = options["--reference"], tables = options["--tables"];
    if (fs::exists(tables / "tables"))
        for (const auto &file : fs::directory_iterator(tables / "tables"))
            engine.add_file("tables/" + file.path().filename().string(), read_file(file.path()));

    if (!options["--time"].empty()) {
        for (const NativeSequence *native : read_list(engine, options["--time"])) print_time(*native);
        return 0;
    }
    if (!fs::exists(reference / "snapshot.json")) {
        cout << "there is no reference data in " << reference.string() << "\n";
        return 77;
    }
    vector<const NativeSequence *> sequences = read_list(engine, options["--only"]);
    if (options["--only"].empty())
        for (int id : engine.available()) sequences.push_back(engine.sequence(id));
    for (const NativeSequence *native : sequences)
        for (vector<string> paths; !(paths = engine.missing_files(native->id)).empty();)
            for (const string &path : paths) engine.add_file(path, read_file(reference / path));
    return check_all(engine, sequences, reference, read_wrong_bfiles(options["--wrong-bfiles"]),
                     read_wrong_terms(options["--wrong-terms"]));
}
