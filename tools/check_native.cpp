// check_native: checks the native library against the terms published in the OEIS, or times it.
//
// usage: check_native [DATA] [--only A000005,A000010]   check all native sequences, or those on the list
//        check_native --time A000005,A000010            how far each gets in 100 ms, for the ledger; needs no DATA
//
// DATA is the folder made by scripts/import_oeis.py (default: reference). Without it, the exit code is 77, which CTest
// shows as skipped.

#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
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

struct Result {
    int wrong = 0;
    string text;
};

static Result check(const Engine &engine, const NativeSequence &native) {
    const Published *published = engine.published(native.id);
    if (!published) return {1, a_number(native.id) + ": no published terms\n"};
    string name = a_number(native.id) + ": " + std::to_string(published->terms.size()) + " published terms, ";
    if (published->offset != native.offset)
        return {1, name + "but they start at n = " + std::to_string(published->offset) + "\n"};
    Result result;
    try {
        Limits limits(now_ms, 60000, 1000000);
        for (size_t i = 0; i < published->terms.size(); i++)
            result.wrong += compute_native(native, native.offset + (ll)i, limits) != published->terms[i];
        result.text = name + std::to_string(result.wrong) + " wrong\n";
    }
    catch (const exception &error) {
        return {result.wrong + 1, name + "stopped with an error: " + error.what() + "\n"};
    }
    return result;
}

static int check_all(const Engine &engine, const vector<const NativeSequence *> &sequences) {
    vector<Result> results(sequences.size());
    atomic<size_t> next = 0;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency() - 2); i++) {
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < sequences.size();) results[at] = check(engine, *sequences[at]);
        });
    }
    for (thread &worker : workers) worker.join();

    int failed = 0;
    for (const Result &result : results) {
        cout << result.text;
        failed += result.wrong > 0;
    }
    cout << results.size() << " checked, " << failed << " failed\n";
    return failed ? 1 : 0;
}

// The largest n of the form 10^k - 3 that takes at most 100 ms, and the time it took. Powers of ten themselves would be
// too easy for everything that factors n. One at a time, so that the sequences don't slow each other down.
static void print_time(const NativeSequence &native) {
    static constexpr double MAX_MS = 100;
    ll best_n = -1, power = 10;
    double best_ms = 0;
    for (int k = 1; k <= 18; k++, power *= 10) {
        ll n = power - 3;
        if (n < native.offset) continue;
        if (native.largest && n > *native.largest) break;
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

static vector<const NativeSequence *> read_list(const string &text) {
    vector<const NativeSequence *> sequences;
    istringstream list(text);
    for (string name; getline(list, name, ',');) {
        if (const NativeSequence *native = find_native(stoi(name.substr(1)))) sequences.push_back(native);
        else cout << name << ": not native\n";
    }
    return sequences;
}

int main(int argc, char **argv) {
    fs::path data = "reference";
    string only, timed;
    for (int i = 1; i < argc; i++) {
        string argument = argv[i];
        if (argument == "--only" && i + 1 < argc) only = argv[++i];
        else if (argument == "--time" && i + 1 < argc) timed = argv[++i];
        else if (argument.rfind("--", 0) != 0) data = argument;
        else {
            cerr << "usage: check_native [DATA] [--only A000005,A000010 | --time A000005,A000010]\n";
            return 2;
        }
    }
    if (!timed.empty()) {
        for (const NativeSequence *native : read_list(timed)) print_time(*native);
        return 0;
    }
    if (!fs::exists(data / "snapshot.json")) {
        cout << "there is no reference data in " << data.string() << "\n";
        return 77;
    }
    vector<const NativeSequence *> sequences = read_list(only);
    if (only.empty())
        for (const NativeSequence &native : native_sequences()) sequences.push_back(&native);
    Engine engine;  // it only knows the published terms, and is filled before the threads start
    for (const NativeSequence *native : sequences)
        for (const string &path : engine.missing_files(native->id)) engine.add_file(path, read_file(data / path));
    return check_all(engine, sequences);
}
