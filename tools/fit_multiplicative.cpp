// fit_multiplicative: finds out which formula for a(p^e) gives the known terms of a sequence. For
// scripts/multiplicative.py, which reads the formulas from the entries of the OEIS.
//
// Each line of the input has these columns, with tabs between them:
//   A-number, offset, known terms, and then formulas. A formula is written coefficients|first terms|formula, as in the
//   columns of web/data/tables
// It prints one line for each, in the same order:
//   A-number  fits      number of the formula, counted from 0   how many others say the same
//   A-number  differs   numbers of two formulas                 a prime power where they differ
//   A-number  wrong     for each formula what is wrong with it
// With --list, it prints the A-numbers that a formula can use as a function, because they are in the code.
// "differs" means that both give all known terms, but not the same after them. So one is wrong, and neither is used.

#include <atomic>
#include <chrono>
#include <iostream>
#include <sstream>
#include <thread>

#include "native/native.hpp"
#include "num/a_number.hpp"

static double now_ms() {
    return chrono::duration<double, milli>(chrono::steady_clock::now().time_since_epoch()).count();
}

static vector<string> split(const string &text, char separator) {
    vector<string> parts(1);
    for (char c : text) {
        if (c == separator) parts.emplace_back();
        else parts.back() += c;
    }
    return parts;
}

static NativeSequence read_row(ll offset, const string &text) {
    vector<string> columns = split(text, '|');
    if (columns.size() != 3) throw runtime_error("a formula needs 3 columns");
    return read_multiplicative({offset, "", columns[0], columns[1], columns[2]});
}

// The terms at these numbers. Those that take too long are nullopt, and so are all after 2 seconds.
static vector<optional<Num>> compute_all(const NativeSequence &sequence, const vector<ll> &numbers) {
    vector<optional<Num>> values(numbers.size());
    const double end = now_ms() + 2000;
    for (size_t i = 0; i < numbers.size() && now_ms() < end; i++) {
        try {
            Limits limits(now_ms, 50, 1000000);
            values[i] = compute_native(sequence, numbers[i], limits);
        }
        catch (const EvalError &) {
        }
    }
    return values;
}

// "" if it gives all terms
static string problem_with(const NativeSequence &sequence, ll offset, const vector<Num> &terms) {
    Limits limits(now_ms, 20000, 1000000);
    for (size_t i = 0; i < terms.size(); i++) {
        string at = "a(" + std::to_string(offset + (ll)i) + ")";
        try {
            Num value = compute_native(sequence, offset + (ll)i, limits);
            if (value != terms[i]) return at + " is " + value.to_string().substr(0, 30);
        }
        catch (const EvalError &error) {
            return at + ": " + error.what();
        }
    }
    return "";
}

// Prime powers, small and large, to compare formulas that both fit
static vector<ll> prime_powers() {
    vector<ll> powers;
    for (ll p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103,
                 107, 109, 113, 10007, 10009, 1000003, 1000033}) {
        __int128 power = p;
        for (int e = 1; e <= 20 && power < 1000000000000; e++, power *= p) powers.push_back((ll)power);
    }
    sort(powers.begin(), powers.end());
    return powers;
}

static string answer(const string &line) {
    static const vector<ll> POWERS = prime_powers();
    vector<string> columns = split(line, '\t');
    if (columns.size() < 4) throw runtime_error("a line needs at least 4 columns");
    const ll offset = stoll(columns[1]);
    const vector<Num> terms = read_numbers(columns[2]);
    vector<NativeSequence> fitting;
    vector<optional<Num>> values;  // of the first one that fits
    size_t first = 0;
    string problems;
    for (size_t i = 3; i < columns.size(); i++) {
        try {
            NativeSequence sequence = read_row(offset, columns[i]);
            if (string problem = problem_with(sequence, offset, terms); !problem.empty()) {
                problems += "\t" + problem;
                continue;
            }
            fitting.push_back(std::move(sequence));
        }
        catch (const exception &error) {
            problems += "\t" + string(error.what());
            continue;
        }
        if (fitting.size() == 1) {
            first = i;
            continue;
        }
        if (values.empty()) values = compute_all(fitting[0], POWERS);
        const vector<optional<Num>> others = compute_all(fitting.back(), POWERS);
        for (size_t j = 0; j < POWERS.size(); j++) {
            if (values[j] && others[j] && *values[j] != *others[j])
                return columns[0] + "\tdiffers\t" + std::to_string(first - 3) + " " + std::to_string(i - 3) + "\ta(" +
                       std::to_string(POWERS[j]) + ") is " + values[j]->to_string() + " or " + others[j]->to_string();
        }
    }
    if (fitting.empty()) return columns[0] + "\twrong" + problems;
    return columns[0] + "\tfits\t" + std::to_string(first - 3) + "\t" + std::to_string(fitting.size() - 1);
}

int main(int argc, char **argv) {
    if (argc == 2 && string(argv[1]) == "--list") {
        for (const NativeSequence &sequence : native_sequences()) cout << a_number(sequence.id) << "\n";
        return 0;
    }
    if (argc != 1) {
        cerr << "usage: fit_multiplicative [--list], see the top of tools/fit_multiplicative.cpp\n";
        return 2;
    }
    vector<string> lines, answers;
    for (string line; getline(cin, line);) lines.push_back(line);
    answers.resize(lines.size());
    find_native(1);  // makes the list before the threads need it
    atomic<size_t> next = 0;
    atomic<bool> failed = false;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency() - 1); i++) {
        workers.emplace_back([&] {
            for (size_t at; (at = next++) < lines.size();) {
                try {
                    answers[at] = answer(lines[at]);
                }
                catch (const exception &error) {
                    answers[at] = "line " + std::to_string(at + 1) + ": " + error.what();
                    failed = true;
                }
            }
        });
    }
    for (thread &worker : workers) worker.join();
    for (const string &line : answers) cout << line << "\n";
    return failed ? 1 : 0;
}
