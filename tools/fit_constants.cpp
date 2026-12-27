// fit_constants: finds out which of the expressions suggested for a constant gives all known digits. For
// scripts/constants.py and scripts/continued_fractions.py, which read the expressions from the entries of the OEIS.
//
// Each line of the input has these columns, with tabs between them:
//   A-number, offset, known digits with spaces between them, base, and then expressions, in the language of
//   src/native/constants.hpp
// For continued fractions, the known terms are in place of the digits, and "terms", "numerators" or "denominators" in place
// of the base. For expansions into unit fractions, it is "Engel", "Pierce" or "Egyptian".
// It prints one line for each, in the same order:
//   A-number  fits   number of the expression, counted from 0   the expression for web/data/tables
//   the same for a continued fraction, and then its start, for the column "coefficients", such as "numerators -2"
//   A-number  wrong  for each expression what is wrong with it
// With --list, it prints the A-numbers of the sequences in the code.
// The digits of a negative number are those without its sign, so then the expression gets a minus. Some entries have an
// offset that doesn't say where the point is, and give the digits of 10 x, for example. Then the expression is changed to
// that. This only depends on the first digits, and all of them have to fit after it.
// An equation comes as solve(x^2-2,?), and this puts the start there, from the first digits. It takes as few as it can.
// If the constant isn't the solution, but something that is calculated from it, such as arccos(solve(x^2-1/2,?)), it tries
// all solutions that it finds.

#include <atomic>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <regex>
#include <sstream>
#include <thread>

#include "native/constants.hpp"
#include "native/native.hpp"
#include "num/a_number.hpp"

static double now_ms() {
    return chrono::duration<double, milli>(chrono::steady_clock::now().time_since_epoch()).count();
}

static vector<string> split(const string &text) {
    vector<string> parts;
    istringstream columns(text);
    for (string part; getline(columns, part, '\t');) parts.push_back(part);
    return parts;
}

struct Known {
    ll offset, base;
    vector<Num> digits;
};

// log10 of the number that the first digits stand for, or nothing if they are all 0
static optional<double> size_of(const Known &known) {
    for (size_t i = 0; i < known.digits.size(); i++) {
        if (known.digits[i] == Num(0)) continue;
        double number = 0, unit = 1;
        for (size_t j = i; j < min(i + 30, known.digits.size()); j++, unit /= (double)known.base)
            number += (double)known.digits[j].small() * unit;
        // a(offset) stands for base^(offset - 1), or for the first place after the zeros if the offset is negative
        return log10(number) + (double)(known.offset - 1 - (ll)i) * log10((double)known.base);
    }
    return nullopt;
}

// The expression with a minus and a power of the base, so that its first digits are where the offset says
static string adjusted(const string &expression, const Known &known) {
    const optional<double> wanted = size_of(known);
    if (!wanted) throw runtime_error("only zeros are known");
    if (*wanted < -200) throw runtime_error("too small");
    Limits limits(now_ms, 5000, 1000000);
    Real x = evaluate(expression, Precision::at_least(100, limits));
    // At least 20 digits have to be certain.
    auto is_known = [&x] {
        return x.value.a.size() >= 12 && log10(x.error + 1) < 9.0 * (double)(x.value.a.size() - 1) - 20;
    };
    if (!is_known()) x = evaluate(expression, Precision::at_least(280, limits));
    if (!is_known()) throw runtime_error("it could be 0, or nothing is known about it");
    const BigInt size = x.value.abs_val();
    double first = 0;
    for (size_t i = 0; i < 4; i++) first = first * BigInt::BASE + size.a[size.a.size() - 1 - i];
    const double found = log10(first) + 9.0 * (double)((ll)size.a.size() - 4 - x.precision.limbs);
    const double places = (*wanted - found) / log10((double)known.base);
    const ll shift = llround(places);
    if (fabs(places - (double)shift) > 1e-3) throw runtime_error("the first digits are different");
    if (abs(shift) > 12) throw runtime_error("the point is far away from where the offset says");
    bool simple = true;  // no brackets needed
    for (size_t i = 0, depth = 0; i < expression.size(); i++) {
        depth += (expression[i] == '(') - (expression[i] == ')');
        simple = simple && (depth > 0 || (expression[i] != '+' && expression[i] != '-'));
    }
    string result = x.value.sign < 0 || (shift != 0 && !simple) ? "(" + expression + ")" : expression;
    if (x.value.sign < 0) result = expression[0] == '-' && expression.find_first_of("+-", 1) == string::npos
                                       ? expression.substr(1)
                                       : "-" + (simple ? expression : result);
    if (shift != 0) result += (shift > 0 ? "*" : "/") + big_pow(known.base, abs(shift), limits).to_string();
    return result;
}

// The number that the first digits stand for, such as 1.41
static string beginning(const Known &known, size_t count) {
    string digits = known.offset < 0 ? string(-known.offset, '0') : "";
    for (const Num &digit : known.digits) digits += digit.to_string();
    const size_t before = max(known.offset, 0LL), zeros = digits.find_first_not_of('0');
    if (known.base != 10 || zeros == string::npos) throw runtime_error("the start isn't known");
    const size_t length = max(zeros + count, before);
    if (length > 17 || length > digits.size()) throw runtime_error("the start is too large or too small");
    return (before ? digits.substr(0, before) : "0") + (length > before ? "." + digits.substr(before, length - before) : "");
}

// Puts the start into an equation, with as few digits as possible. Its solution can be a negative number.
static string with_start(const string &equation, const Known &known) {
    const size_t at = equation.find('?');
    string problem;
    for (size_t count : {2, 3, 4, 6, 9, 14}) {
        for (const char *sign : {"", "-"}) {
            try {
                const string expression = equation.substr(0, at) + sign + beginning(known, count) + equation.substr(at + 1);
                const string result = adjusted(expression, known);
                if (result == (*sign ? "-" : "") + expression) return result;  // a solution with the sign of the start
                if (problem.empty()) problem = "the first digits are different";
            }
            catch (const exception &error) {
                if (problem.empty()) problem = error.what();
            }
        }
    }
    throw runtime_error(problem);
}

static string with_all(const string &text, char old, const string &replacement) {
    string result;
    for (const char c : text) result += c == old ? replacement : string(1, c);
    return result;
}

static string decimal(double x, int places) {
    ostringstream text;
    text << fixed << setprecision(places) << x;
    return text.str();
}

// The sign of f at x, or 0 if f isn't defined there
static int sign_at(const string &f, double x) {
    static const regex LETTER("\\bx\\b");
    try {
        Limits limits(now_ms, 1000, 100000);
        const Real value = evaluate(regex_replace(f, LETTER, "(" + std::to_string(llround(x * 1e12)) + "/10^12)"), Precision::at_least(40, limits));
        return value.value.abs_val() <= BigInt((ll)ceil(value.error)) ? 0 : value.value.sign < 0 ? -1 : 1;
    }
    catch (const exception &) {
        return 0;
    }
}

// Where f changes its sign: close to 0 in small steps, and up to 1000 in larger ones
static vector<double> solutions(const string &f) {
    vector<double> places, found;
    for (double x = 0.0173; x < 1000; x += max(0.0371, x / 40)) places.insert(places.end(), {x, -x});
    sort(places.begin(), places.end());
    int before = 0;
    for (size_t i = 0; i < places.size(); i++) {
        const int sign = sign_at(f, places[i]);
        if (i > 0 && sign * before < 0) {
            double low = places[i - 1], high = places[i];
            for (int step = 0; step < 48; step++) {
                const double middle = (low + high) / 2;
                (sign_at(f, middle) == before ? low : high) = middle;
            }
            found.push_back((low + high) / 2);
        }
        before = sign;
    }
    return found;
}

static bool is_equation(const string &expression) {  // and nothing else
    return expression.starts_with("solve(") && expression.find(",?)") == expression.size() - 3;
}

// Throws an error if the expression doesn't give all digits
static void check_digits(const string &expression, const Known &known) {
    const NativeSequence sequence =
        read_constant({known.offset, "", known.base == 10 ? "" : std::to_string(known.base), "", expression});
    const ll last = known.offset + (ll)known.digits.size() - 1;
    if (last > *sequence.largest)
        throw runtime_error("the OEIS has " + std::to_string(known.digits.size()) + " digits, more than are practical");
    Limits limits(now_ms, 120000, 10000000);
    const vector<Num> digits = sequence.list(last, limits);
    for (size_t i = 0; i < digits.size(); i++)
        if (digits[i] != known.digits[i])
            throw runtime_error("different from digit " + std::to_string(i + 1) + " of " + std::to_string(digits.size()));
}

// Puts the start into an equation inside of an expression, which can be there more than once
static string with_any_start(const string &expression, const Known &known) {
    const size_t start = expression.find("solve(") + 6, end = expression.find(",?)");
    if (start > end) throw runtime_error("no equation");
    string problem = "no solution was found";
    for (const double solution : solutions(expression.substr(start, end - start))) {
        for (const int places : {2, 4, 7, 12}) {
            try {
                const string found = adjusted(with_all(expression, '?', decimal(solution, places)), known);
                check_digits(found, known);
                return found;
            }
            catch (const exception &error) {
                if (!problem.starts_with("different from")) problem = error.what();
            }
        }
    }
    throw runtime_error(problem);
}

// Throws an error that says what is wrong, or returns the expression that gives all digits
static string fitting(const string &suggested, const Known &known) {
    if (suggested.find('?') != string::npos && !is_equation(suggested)) return with_any_start(suggested, known);
    const string expression = suggested.find('?') == string::npos ? adjusted(suggested, known) : with_start(suggested, known);
    check_digits(expression, known);
    return expression;
}

// The same for a continued fraction, with its start. Entries begin with any of the first few, because the first terms can
// be left out if they are 0, and the convergents can begin with 0/1 and 1/0. Some take the terms of a negative number
// without its sign.
static string fitting_fraction(const string &suggested, const string &part, const Known &known) {
    static constexpr size_t FIRST = 12;  // these decide
    const size_t count = min(FIRST, known.digits.size());
    string problem;
    const bool any_sign = part == "terms" || part.ends_with("ators");  // the others are only for positive numbers
    for (const string &expression : {suggested, "-(" + suggested + ")"}) {
        if (expression != suggested && !any_sign) break;
        for (int start = part.ends_with("ators") ? -2 : 0; start <= 2; start++) {
            const string what = part + " " + std::to_string(start);
            const NativeSequence sequence = read_continued_fraction({known.offset, "", what, "", expression});
            Limits limits(now_ms, 10000, 100000);
            const vector<Num> first = sequence.list(known.offset + (ll)count - 1, limits);
            if (!equal(first.begin(), first.end(), known.digits.begin())) continue;
            const ll last = known.offset + (ll)known.digits.size() - 1;
            if (last > *sequence.largest)
                throw runtime_error("the OEIS has " + std::to_string(known.digits.size()) + " terms, more than are practical");
            Limits more(now_ms, 60000, 2000000);
            const vector<Num> terms = sequence.list(last, more);
            const size_t same = mismatch(terms.begin(), terms.end(), known.digits.begin()).first - terms.begin();
            if (same == terms.size()) return expression + "\t" + what;
            problem = "different from term " + std::to_string(same + 1) + " of " + std::to_string(terms.size());
        }
    }
    throw runtime_error(problem.empty() ? "the first terms are different" : problem);
}

static string answer(const string &line) {
    const vector<string> columns = split(line);
    if (columns.size() < 5) throw runtime_error("a line needs at least 5 columns");
    const string &part = columns[3];
    const bool is_fraction = !part.empty() && isalpha((unsigned char)part[0]);
    const Known known{stoll(columns[1]), is_fraction ? 10 : stoll(part), read_numbers(columns[2])};
    string problems;
    for (size_t i = 4; i < columns.size(); i++) {
        try {
            const string expression = is_fraction ? fitting_fraction(columns[i], part, known) : fitting(columns[i], known);
            return columns[0] + "\tfits\t" + std::to_string(i - 4) + "\t" + expression;
        }
        catch (const exception &error) {
            problems += "\t" + string(error.what());
        }
    }
    return columns[0] + "\twrong" + problems;
}

int main(int argc, char **argv) {
    if (argc == 2 && string(argv[1]) == "--list") {
        for (const NativeSequence &sequence : native_sequences()) cout << a_number(sequence.id) << "\n";
        return 0;
    }
    if (argc != 1) {
        cerr << "usage: fit_constants [--list], see the top of tools/fit_constants.cpp\n";
        return 2;
    }
    vector<string> lines;
    for (string line; getline(cin, line);) lines.push_back(line);
    vector<string> answers(lines.size());
    atomic<size_t> next = 0;
    atomic<bool> failed = false;
    vector<thread> workers;
    for (int i = 0; i < max(1, (int)thread::hardware_concurrency()); i++) {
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
