#pragma once

// The calculator itself: takes an A-number and n, computes a(n), and says how far to trust the answer.
//
// The engine never reads files. Published terms and tables of parameters are split by thousands of A-numbers into small
// text files, and the caller (the terminal program or the web page) fetches the ones the engine asks for:
//
//     while (!(paths = engine.missing_files(id)).empty())
//         for (path : paths) engine.add_file(path, <its text, or "" if there is no such file>);

#include <map>
#include <set>
#include <variant>

#include "native/native.hpp"
#include "num/a_number.hpp"

enum class Trust { Published, Native, Unproven };

struct Answer {
    Num value;
    Trust trust = Trust::Native;
    double ms = 0;
    // The algorithm computed something else than the published term. value is the published term then.
    bool disagrees = false;
    string explanation;  // one or two sentences on what the label means here
};
struct Problem {
    Failure kind;
    string detail;
    bool raising_helps = false;  // would it go further with a higher limit?
};
using Outcome = variant<Answer, Problem>;

const char *name_of(Trust trust);
const char *name_of(Failure failure);

struct Published {
    ll offset = 0;  // the n of the first term
    vector<Num> terms;
    string name;
};

class Engine {
public:
    Engine() = default;
    Engine(const Engine &) = delete;  // the sequences in the tables find each other through it
    Engine &operator=(const Engine &) = delete;
    vector<string> missing_files(int id) const;
    void add_file(const string &path, const string &text);  // throws std::runtime_error if the text isn't valid
    const Published *published(int id) const;               // nullptr if unknown
    const NativeSequence *sequence(int id) const;           // nullptr if there is no algorithm, or its file is missing
    // The sequence and all those that it is calculated from, directly or not. Throws if there is a circle.
    vector<const NativeSequence *> calculated_from(int id) const;
    vector<int> available() const;                          // every sequence it can compute with the files so far

private:
    void add_terms(const string &text);
    struct Walk;
    void walk(int id, Walk &found) const;

    set<string> files;  // paths added so far
    map<int, NativeSequence> from_tables;
    map<int, Published> terms;
};

// "7" or "0..50", both ends included
struct Range {
    static constexpr ll MAX_TERMS = 10000;
    Num from, to;
    bool single;
};
Range parse_range(const string &text);  // throws std::runtime_error with a message for the user
int parse_a_number(const string &text);  // "A000045" or "a45" -> 45; the same

// One request: a single n, or several from the same sequence, all within the same limits.
class Calculation {
public:
    Calculation(const Engine &engine, int id, Limits limits);
    Outcome term(const Num &n);

private:
    Num compute(const Num &n);
    Outcome judge(const Num &n);
    string explain(const Answer &answer, const Num &n) const;
    string explain_unproven() const;

    const Engine &engine;
    int id;
    const NativeSequence *native;  // nullptr if there is no algorithm for it
    bool proven = true, from_oeis = false;  // also of the sequences that it is calculated from
    Limits limits;
    ComputeOne several;  // computes one term after the other
    bool asked = false;  // was there a term before this one?
    vector<Num> listed;  // the first terms, if the sequence computes them all at once
};
