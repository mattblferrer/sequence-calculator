// The family VS, least and largest: a(n) is the least or the largest number k with a condition on n and k, or the first k
// where a function of k is n. Such a search is a line of text in web/data/tables (kind "value"), in the column "formula".
// It has parts with a semicolon between them:
//
//     least k >= n; if A001221(k)<=1                  the least prime power >= n
//     least prime k >= 3; prime 2*n-k                 the least odd prime k where 2n - k is prime too
//     greatest prime k <= n; prime 2*n-k              the largest one up to n
//     least k >= 1; if order(k,A000040(n))=A000040(n)-1        the least primitive root of the n-th prime
//     first A000164(k) from 0                         the least k >= 0 where A000164(k) = n
//     first A000164(k) from 0 atleast                 the least k >= 0 where A000164(k) >= n
//
// The first part says where the search goes. Formulas there are in n:
//   least k >= <x>              k = x, x + 1, x + 2, ...
//   least k >= <x> step <s>     k = x, x + s, x + 2s, ..., for s >= 1
//   least prime k >= <x>        the primes k >= x, in order
//   greatest k <= <x>           k = x, x - 1, x - 2, ... down to 0, or down to y with "down <y>" at the end
//   greatest prime k <= <x>     the primes k <= x, from the top
//   first <f> from <x>          the least k >= x where the formula f in k is n. One pass over k gives all terms up to n
//   first <f> from <x> atleast  the same with f >= n. Such a sequence never decreases
// Then there can be conditions, which have to be true for k. With "least" and "greatest" they are in n and k, with "first"
// in k alone. They have all that formulas.cpp knows, such as A000040(n), isprime(x), order(x,m) and least(j=1,...):
//   if <formula>                the value isn't 0
//   prime <formula>, composite <formula>       the value is prime, or it is above 1 and not prime
//   mod <m> <r> ...             k is one of the r mod m
// In the end, there can be
//   give <formula>              the term, if it isn't k. It is in n and k
//   last <n>                    the largest n, instead of the one for this kind of search

#include <sstream>

#include "native/tools.hpp"

namespace {

constexpr ll LARGEST_FOR_SEARCH = 100000;  // the number of terms, if there is no "last"

string trimmed(const string &text) {
    const size_t from = text.find_first_not_of(' '), to = text.find_last_not_of(' ');
    return from == string::npos ? "" : text.substr(from, to - from + 1);
}

ll read_ll(const string &text) {
    size_t used = 0;
    const ll value = stoll(text, &used);
    if (used != text.size()) throw runtime_error(text + " isn't a number");
    return value;
}

// "name rest" with the first word as the name
pair<string, string> split_word(const string &text) {
    const size_t space = text.find(' ');
    if (space == string::npos) return {text, ""};
    return {text.substr(0, space), trimmed(text.substr(space))};
}

// the text before and after a word, such as " step "; the second is empty if it isn't there
pair<string, string> split_at(const string &text, const string &word) {
    const size_t place = text.find(word);
    if (place == string::npos) return {trimmed(text), ""};
    return {trimmed(text.substr(0, place)), trimmed(text.substr(place + word.size()))};
}

using Formula = function<FormulaValue(Limits &)>;
using Condition = function<bool(const Num &n, const Num &k)>;
using MakeCondition = function<Condition(Limits &limits)>;

Num whole_value(const FormulaValue &formula, const Num &n, const Num &k) {
    const optional<Num> value = formula(n, k);
    if (!value) throw EvalError(Failure::Internal, "a formula of the search doesn't give a whole number here");
    return *value;
}

MakeCondition with_formula(const string &name, const string &text) {
    const Formula formula = formula_in_n_and_k(text);
    return [=](Limits &limits) -> Condition {
        const FormulaValue value_of = formula(limits);
        return [=, &limits](const Num &n, const Num &k) {
            const optional<Num> value = value_of(n, k);
            if (name == "if") return !value || !value->is_zero();  // a fraction isn't 0
            if (!value || *value <= Num(1)) return false;
            if (!value->is_small()) throw EvalError(Failure::TooLarge, "a number got too large for the test for primes");
            limits.tick(500);
            return is_prime(value->small()) == (name == "prime");
        };
    };
}

MakeCondition one_of_residues(const string &text) {
    istringstream words(text);
    vector<ll> numbers;
    for (string word; words >> word;) numbers.push_back(read_ll(word));
    if (numbers.size() < 2 || numbers[0] < 1 || numbers[0] > 100000000) throw runtime_error("mod needs a modulus and rests");
    const ll m = numbers[0];
    auto wanted = make_shared<vector<char>>(m);
    for (size_t i = 1; i < numbers.size(); i++) (*wanted)[(numbers[i] % m + m) % m] = 1;
    return [=](Limits &) -> Condition {
        return [=](const Num &, const Num &k) { return (bool)(*wanted)[((k % m).small() + m) % m]; };
    };
}

MakeCondition read_condition(const string &name, const string &text) {
    if (name == "if" || name == "prime" || name == "composite") return with_formula(name, text);
    if (name == "mod") return one_of_residues(text);
    throw runtime_error("unknown condition " + name);
}

enum class Kind { Least, Greatest, First };

struct Search {
    Kind kind;
    bool primes = false;  // only prime k
    bool at_least = false;  // for First: f(k) >= n instead of f(k) = n
    Formula start, step, bottom, function;  // step and bottom can be empty
    vector<MakeCondition> conditions;
    Formula give;  // empty if the term is k
    string text;  // the first part, for the method
};

// least prime k >= x / greatest prime k <= x / least k >= x / ...
void read_source(const string &part, Search &search) {
    auto [word, rest] = split_word(part);
    if (word == "first") {
        search.kind = Kind::First;
        auto [function, from] = split_at(rest, " from ");
        if (from.empty()) throw runtime_error("first needs \"from\"");
        auto [start, at_least] = split_at(from, " atleast");
        if (!at_least.empty() || from.ends_with(" atleast")) search.at_least = true;
        if (start.ends_with(" atleast")) start = trimmed(start.substr(0, start.size() - 8));
        search.at_least = from.find("atleast") != string::npos;
        search.function = formula_in_n_and_k(function);
        search.start = formula_in_n_and_k(start);
        return;
    }
    if (word != "least" && word != "greatest") throw runtime_error("a search starts with least, greatest or first");
    search.kind = word == "least" ? Kind::Least : Kind::Greatest;
    auto [variable, after] = split_word(rest);
    if (variable == "prime") {
        search.primes = true;
        tie(variable, after) = split_word(after);
    }
    const string relation = search.kind == Kind::Least ? ">=" : "<=";
    auto [sign, from] = split_word(after);
    if (variable != "k" || sign != relation) throw runtime_error("the search needs k " + relation + " a start");
    if (search.kind == Kind::Least) {
        auto [start, step] = split_at(from, " step ");
        search.start = formula_in_n_and_k(start);
        if (!step.empty()) {
            if (search.primes) throw runtime_error("a search over primes has no step");
            search.step = formula_in_n_and_k(step);
        }
    }
    else {
        auto [start, bottom] = split_at(from, " down ");
        search.start = formula_in_n_and_k(start);
        if (!bottom.empty()) search.bottom = formula_in_n_and_k(bottom);
    }
}

struct Prepared {  // the formulas of a search, for one calculation
    vector<Condition> conditions;
    FormulaValue give;

    Prepared(const Search &search, Limits &limits) {
        for (const MakeCondition &make : search.conditions) conditions.push_back(make(limits));
        if (search.give) give = search.give(limits);
    }

    bool fits(const Num &n, const Num &k) const {
        for (const Condition &condition : conditions)
            if (!condition(n, k)) return false;
        return true;
    }

    Num term(const Num &n, const Num &k) const { return give ? whole_value(give, n, k) : k; }
};

ll small_prime_bound(const Num &x) {
    if (!x.is_small() || x > Num(1000000000000000000)) throw EvalError(Failure::TooLarge, "the primes got above 10^18");
    return x.small();
}

// the least or the greatest k for this n
Num find_one(const Search &search, const Num &n, Limits &limits) {
    const Prepared prepared(search, limits);
    Num k = whole_value(search.start(limits), n, 0);
    if (search.kind == Kind::Least) {
        const Num step = search.step ? whole_value(search.step(limits), n, 0) : Num(1);
        if (step.sign() <= 0) throw EvalError(Failure::Internal, "the step has to be at least 1");
        if (search.primes) {
            ll p = max(small_prime_bound(k), 2LL);
            if (!is_prime(p)) p = next_prime(p);
            for (;; p = next_prime(small_prime_bound(p))) {
                limits.tick(100);
                if (prepared.fits(n, p)) return prepared.term(n, p);
            }
        }
        for (;; k = k + step) {
            limits.tick(10);
            if (prepared.fits(n, k)) return prepared.term(n, k);
        }
    }
    const Num bottom = search.bottom ? whole_value(search.bottom(limits), n, 0) : Num(0);
    if (search.primes) {
        ll p = small_prime_bound(k);
        if (p >= 2 && !is_prime(p)) p = p > 2 ? previous_prime(p) : 1;
        for (; p >= 2 && Num(p) >= bottom; p = p > 2 ? previous_prime(p) : 1) {
            limits.tick(100);
            if (prepared.fits(n, p)) return prepared.term(n, p);
        }
    }
    else for (; k >= bottom; k = k - 1) {
        limits.tick(10);
        if (prepared.fits(n, k)) return prepared.term(n, k);
    }
    throw EvalError(Failure::Internal, "there is no such number");
}

// For "first": goes through k once, and gives the terms from the offset to the last n
vector<Num> find_all(const Search &search, ll offset, ll last, Limits &limits) {
    const Prepared prepared(search, limits);
    const FormulaValue function = search.function(limits);
    vector<optional<Num>> found((size_t)(last - offset + 1));
    ll missing = (ll)found.size(), reached = offset - 1;  // for atleast: the terms up to here are known
    for (Num k = whole_value(search.start(limits), 0, 0); missing > 0; k = k + 1) {
        limits.tick(10);
        if (!prepared.fits(0, k)) continue;
        const Num value = whole_value(function, 0, k);
        if (search.at_least) {
            for (; reached < last && Num(reached + 1) <= value; missing--) {
                reached++;
                found[(size_t)(reached - offset)] = prepared.term(reached, k);
            }
        }
        else if (value >= Num(offset) && value <= Num(last)) {
            optional<Num> &place = found[(size_t)(value.small() - offset)];
            if (!place) place = prepared.term(value, k), missing--;
        }
    }
    vector<Num> terms;
    for (const optional<Num> &term : found) terms.push_back(*term);
    return terms;
}

string method_text(const Search &search, const vector<string> &parts) {
    string text;
    if (search.kind == Kind::First)
        text = search.at_least ? "Goes through k once, and keeps the first k where the value is at least n"
                               : "Goes through k once, and keeps the first k for each value";
    else text = string(search.kind == Kind::Least ? "Goes up" : "Goes down") + (search.primes ? " through the primes" : "") +
                " from the start until k fits";
    text += ": ";
    for (size_t i = 0; i < parts.size(); i++) {
        if (parts[i].starts_with("last ")) continue;
        text += (i ? "; " : "") + parts[i];
    }
    return text + ".";
}

}  // namespace

NativeSequence read_value_search(const TableRow &row) {
    if (!row.status.empty()) throw runtime_error("a value search has no status");
    vector<string> parts;
    istringstream items(row.formula);
    for (string item; getline(items, item, ';');) parts.push_back(trimmed(item));
    if (parts.empty() || parts[0].empty()) throw runtime_error("the search is missing");
    auto search = make_shared<Search>();
    read_source(parts[0], *search);
    optional<ll> last;
    for (size_t i = 1; i < parts.size(); i++) {
        auto [name, text] = split_word(parts[i]);
        if (name == "give") search->give = formula_in_n_and_k(text);
        else if (name == "last") last = read_ll(text);
        else {
            if (last || search->give) throw runtime_error("a condition comes after give or last");
            search->conditions.push_back(read_condition(name, text));
        }
    }
    const ll offset = row.offset;
    NativeSequence sequence;
    sequence.offset = offset;
    sequence.largest = last.value_or(offset - 1 + LARGEST_FOR_SEARCH);
    if (*sequence.largest < offset) throw runtime_error("the largest n is too small");
    sequence.method = method_text(*search, parts);
    if (search->kind == Kind::First) {
        sequence.list = [=](ll n, Limits &limits) { return find_all(*search, offset, n, limits); };
        sequence.compute = [=](const Num &n, Limits &limits) { return find_all(*search, offset, n.small(), limits).back(); };
        sequence.slow_alone = true;
    }
    else sequence.compute = [=](const Num &n, Limits &limits) { return find_one(*search, n, limits); };
    return sequence;
}
