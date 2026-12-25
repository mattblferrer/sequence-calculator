// seqcalc: the calculator as a command-line program.

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>

#include "engine/engine.hpp"

namespace fs = std::filesystem;

static const char *const USAGE =
    "usage: seqcalc A000045 N [options]              one term\n"
    "       seqcalc A000045 FROM..TO [options]       several terms, as \"n value\" lines\n"
    "       seqcalc --list                           the A-numbers it can compute\n"
    "options:\n"
    "  --data DIR       the published terms (default: web/data, here or next to the build folder)\n"
    "  --time SECONDS   time limit (default 10)\n"
    "  --digits COUNT   limit on the length of any number (default 1000000)\n";

static double now_ms() {
    return chrono::duration<double, milli>(chrono::steady_clock::now().time_since_epoch()).count();
}

static string read_file(const fs::path &path) {
    ifstream file(path, ios::binary);
    if (!file) throw runtime_error("cannot read " + path.string());
    ostringstream text;
    text << file.rdbuf();
    return text.str();
}

static fs::path find_data(const char *program) {
    fs::path beside_build = fs::path(program).parent_path() / ".." / ".." / "web" / "data";
    for (const fs::path &path : {fs::path("web/data"), beside_build})
        if (fs::exists(path / "snapshot.json")) return path;
    throw runtime_error("there is no web/data. Make it with scripts/pack_site.py, or use --data");
}

static void explain(const Answer &answer) {
    cerr << name_of(answer.trust) << " (" << answer.ms << " ms). " << answer.explanation
         << "\n";
}

static int run_sequence(const fs::path &data, int id, const Range &range, Limits limits) {
    Engine engine;
    for (const string &path : engine.missing_files(id))
        engine.add_file(path, fs::exists(data / path) ? read_file(data / path) : "");

    Calculation calculation(engine, id, limits);
    for (Num n = range.from; n <= range.to; n = n + 1) {
        Outcome outcome = calculation.term(n);
        if (auto *problem = get_if<Problem>(&outcome)) {
            cerr << name_of(problem->kind) << ": " << problem->detail << "\n";
            return 1;
        }
        const Answer &answer = get<Answer>(outcome);
        if (!range.single) cout << n.to_string() << " ";
        cout << answer.value.to_string() << "\n";
        if (range.single || answer.disagrees) explain(answer);
    }
    return 0;
}

int main(int argc, char **argv) {
    vector<string> plain;
    map<string, string> options{{"--data", ""}, {"--time", "10"}, {"--digits", "1000000"}};
    for (int i = 1; i < argc; i++) {
        if (options.count(argv[i]) && i + 1 < argc) {
            options[argv[i]] = argv[i + 1];
            i++;
        }
        else plain.push_back(argv[i]);
    }
    if (plain == vector<string>{"--list"}) {
        for (const NativeSequence &sequence : native_sequences()) cout << a_number(sequence.id) << "\n";
        return 0;
    }
    if (plain.size() != 2) {
        cerr << USAGE;
        return 2;
    }
    try {
        Limits limits(now_ms, stod(options["--time"]) * 1000, stoll(options["--digits"]));
        fs::path data = options["--data"].empty() ? find_data(argv[0]) : fs::path(options["--data"]);
        return run_sequence(data, parse_a_number(plain[0]), parse_range(plain[1]), limits);
    }
    catch (const exception &error) {
        cerr << "error: " << error.what() << "\n";
        return 1;
    }
}
