#include "native/grid_values.hpp"

#include <sstream>

#include "native/tools.hpp"
#include "num/a_number.hpp"
#include "num/big_math.hpp"

namespace {

// ---- reading ----

struct Variable {
    char name;
    char kind;            // whole numbers '0', primes 'p', odd primes 'o', or terms of a sequence 'A'
    ll first = 0;         // the first whole number, or the first n for a sequence, or LLONG_MIN for its offset
    int id = 0;           // of the sequence
    int after = -1;       // another variable that it is larger than, or not smaller than
    bool strictly = false;
};

struct Node {
    char kind;  // 'n' for a number, 'v' for a variable, or + - * ^
    ll number;  // or which variable
    int left = -1, right = -1;
};

class FormulaReader {  // a formula becomes a list of nodes, each after its parts
public:
    FormulaReader(const string &text, const vector<Variable> &variables): text(text), variables(variables) {
        const int whole = sum();
        if (at < text.size() && text[at] == '/') at++, divisor = number();
        if (at != text.size() || divisor < 1) throw runtime_error("the formula of a grid can't be read at " + text.substr(at));
        if (whole + 1 != (int)nodes.size()) throw runtime_error("the formula of a grid has no end");
    }

    vector<Node> nodes;
    ll divisor = 1, subtracted = 0;

private:
    bool take(char c) { return at < text.size() && text[at] == c ? (at++, true) : false; }

    ll number() {
        const size_t from = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at == from || at - from > 15) throw runtime_error("a grid needs a number below 10^15 here: " + text.substr(from));
        return stoll(text.substr(from, at - from));
    }

    int add(Node node) { return nodes.push_back(node), (int)nodes.size() - 1; }

    int sum() {
        int left = product();
        while (true) {
            if (take('+')) {
                const int right = product();
                left = add({'+', 0, left, right});
            }
            else if (take('-')) {
                const ll value = number();
                subtracted += value;
                const int right = add({'n', value});
                left = add({'-', 0, left, right});
            }
            else return left;
        }
    }

    int product() {
        int left = factor();
        while (take('*')) {
            const int right = factor();
            left = add({'*', 0, left, right});
        }
        return left;
    }

    int factor() {
        const int base = single();
        if (!take('^')) return base;
        const int exponent = single();
        return add({'^', 0, base, exponent});
    }

    int single() {
        if (take('(')) {
            const int inside = sum();
            if (!take(')')) throw runtime_error("a bracket in a grid isn't closed");
            return inside;
        }
        if (at < text.size() && isalpha((unsigned char)text[at])) {
            for (size_t i = 0; i < variables.size(); i++)
                if (variables[i].name == text[at]) return at++, add({'v', (ll)i});
            throw runtime_error(string("unknown variable in a grid: ") + text[at]);
        }
        return add({'n', number()});
    }

    const string &text;
    const vector<Variable> &variables;
    size_t at = 0;
};

Variable read_variable(const string &word, const vector<Variable> &before) {
    if (word.size() < 3 || !islower((unsigned char)word[0]) || word[1] != ':') throw runtime_error("a grid can't have " + word);
    Variable result{word[0], '0'};
    string from = word.substr(2);
    if (const size_t sign = from.find('>'); sign != string::npos) {
        string other = from.substr(sign + 1);
        from = from.substr(0, sign);
        result.strictly = other[0] != '=';
        if (!result.strictly) other = other.substr(1);
        for (size_t i = 0; i < before.size(); i++)
            if (other == string(1, before[i].name)) result.after = (int)i;
        if (result.after < 0) throw runtime_error("a variable of a grid has to come before " + word);
    }
    for (const Variable &other : before)
        if (other.name == result.name) throw runtime_error("a grid has a variable twice");
    if (from == "prime" || from == "oddprime") result.kind = from[0];
    else if (from[0] == 'A') {
        const size_t place = from.find('@');
        result.kind = 'A', result.id = read_a_number(from.substr(0, place));
        result.first = place == string::npos ? LLONG_MIN : read_ll(from.substr(place + 1));
    }
    else if ((result.first = read_ll(from)) < 0) throw runtime_error("the variables of a grid start at 0 or later");
    return result;
}

// ---- arithmetic that stops at a cap: everything from there on is above the bound ----

struct SmallNumbers {
    using Value = ll;
    static constexpr ll CAP = 4000000000000000000;  // the sum of two fits
    static constexpr ll COST = 1;

    Value most() const { return CAP; }
    Value from(const Num &x) const { return x.is_small() ? min(x.small(), CAP) : CAP; }
    Value plus(Value a, Value b) const { return min(a + b, CAP); }
    Value minus(Value a, Value b) const { return a == CAP ? CAP : a - b; }
    Value times(Value a, Value b) const {
        ll result;
        return __builtin_mul_overflow(a, b, &result) ? CAP : min(result, CAP);
    }
    bool is_large(Value exponent) const { return exponent > 62; }
    ll small(Value exponent) const { return exponent; }
};

struct LargeNumbers {
    using Value = Num;
    static constexpr ll COST = 20;
    Num cap;
    ll bits;

    explicit LargeNumbers(const Num &cap): cap(cap), bits(4 * (cap.digits() + 1)) {}
    Value most() const { return cap; }
    Value capped(Num x) const { return x > cap ? cap : x; }
    Value from(const Num &x) const { return capped(x); }
    Value plus(const Value &a, const Value &b) const { return capped(a + b); }
    Value minus(const Value &a, const Value &b) const { return a == cap ? cap : a - b; }
    Value times(const Value &a, const Value &b) const { return capped(a * b); }
    bool is_large(const Value &exponent) const { return exponent > Num(bits); }
    ll small(const Value &exponent) const { return exponent.small(); }
};

template <class Numbers, class Value>
Value capped_power(const Numbers &numbers, Value base, const Value &exponent) {
    if (exponent == Value(0) || base == Value(1)) return Value(1);
    if (base == Value(0)) return base;
    if (numbers.is_large(exponent)) return numbers.most();
    Value result = Value(1);
    for (ll e = numbers.small(exponent);;) {
        if (e & 1) result = numbers.times(result, base);
        if (!(e >>= 1)) return result;
        base = numbers.times(base, base);
    }
}

// ---- the numbers that a variable goes through ----

class Terms {  // primes, or a sequence, as far as they are needed
public:
    Terms(const Variable &variable, const FindSequence &find, Limits &limits): variable(variable), limits(limits) {
        if (variable.kind != 'A') return;
        sequence = find(variable.id);
        if (!sequence) throw EvalError(Failure::NotAvailable, "it needs " + a_number(variable.id));
        if (variable.first > LLONG_MIN) skipped = variable.first - sequence->offset;
        if (skipped < 0) throw runtime_error("a grid starts before the first term of " + a_number(variable.id));
        if (!sequence->list) one = compute_several(*sequence);
    }

    const Num &operator[](size_t i) {
        while (i >= terms.size()) extend();
        return terms[i];
    }

    size_t first_from(const Num &least, bool above) {  // the place of the first one that is >= least, or > least
        const auto before = [&](const Num &x) { return above ? x <= least : x < least; };
        while (terms.empty() || before(terms.back())) extend();
        return (size_t)(partition_point(terms.begin(), terms.end(), before) - terms.begin());
    }

private:
    void extend() {
        const size_t done = terms.size();
        if (variable.kind != 'A') {
            const ll from = terms.empty() ? (variable.kind == 'o' ? 2 : 0) : terms.back().small(), to = max(1000LL, 2 * from);
            for (ll p : primes_between(from + 1, to, limits)) terms.push_back(p);
            return;
        }
        const ll start = sequence->offset + skipped, end = sequence->largest.value_or(LLONG_MAX);
        const ll count = done ? 2 * (ll)done : 16;
        if (start + (ll)done > end) throw EvalError(Failure::TooLarge, "it needs more terms of " + a_number(variable.id));
        const ll last = end - start < count ? end : start + count - 1;
        if (sequence->list) {
            const vector<Num> all = sequence->list(last, limits);
            terms.assign(all.begin() + skipped, all.end());
        }
        else for (ll n = start + (ll)done; n <= last; n++) terms.push_back(one(n, limits));
        if (!is_sorted(terms.begin(), terms.end()) || terms[0].sign() < 0)
            throw runtime_error("the terms of " + a_number(variable.id) + " decrease or are negative");
    }

    const Variable variable;
    Limits &limits;
    const NativeSequence *sequence = nullptr;
    ComputeOne one;
    ll skipped = 0;
    vector<Num> terms;
};

}  // namespace

struct GridValues::Plan {
    vector<Variable> variables;
    vector<Node> nodes;
    ll divisor = 1, subtracted = 0;
    FindSequence find;
};

namespace {

// All values in one stretch after the other. Each stretch goes through every combination of the variables up to its end.
template <class Plan>
class Stretches {
public:
    Stretches(shared_ptr<const Plan> plan, bool for_primes, Limits &limits): plan(plan), for_primes(for_primes), limits(limits) {
        for (const Variable &variable : plan->variables)
            terms.push_back(variable.kind == '0' ? nullptr : make_unique<Terms>(variable, plan->find, limits));
        check();
    }

    // the values above the last stretch, in order
    const vector<Num> &next() {
        before = bound;
        if (bound.is_zero()) bound = 1000;
        else if (bound < Num(1000000000000000)) bound = bound * 2;
        else bound = bound * big_pow(10, bound.digits() / 4, limits);  // few values are so large
        limits.check_digits((double)bound.digits());
        const Num most = bound * plan->divisor + plan->subtracted;
        found.clear(), compact_at = 1000000;
        if (most < Num(SmallNumbers::CAP)) go_through(SmallNumbers());
        else go_through(LargeNumbers(most + 1));
        compact();
        return found;
    }

private:
    void compact() {
        limits.tick(20 * (ll)found.size());
        sort(found.begin(), found.end());
        found.erase(unique(found.begin(), found.end()), found.end());
    }

    template <class Numbers>
    void go_through(const Numbers &numbers) {
        using Value = typename Numbers::Value;
        const size_t count = plan->variables.size();
        const Value most = numbers.from(bound * plan->divisor), least = numbers.from(before * plan->divisor);
        vector<Value> chosen(count);  // the value of each variable
        vector<size_t> places(count);
        const auto set = [&](size_t i, size_t place) {
            places[i] = place;
            chosen[i] = terms[i] ? numbers.from((*terms[i])[place]) : numbers.from(Num((ll)place));
        };
        const auto set_lowest = [&](size_t i) {
            const Variable &variable = plan->variables[i];
            const int after = variable.after;
            size_t place = terms[i] ? 0 : (size_t)variable.first;
            if (after >= 0) {
                const Num other = terms[(size_t)after] ? (*terms[(size_t)after])[places[(size_t)after]] : Num((ll)places[(size_t)after]);
                if (terms[i]) place = terms[i]->first_from(other, variable.strictly);
                else if (!other.is_small()) throw EvalError(Failure::TooLarge, "a variable got too large");
                else place = max(place, (size_t)other.small() + variable.strictly);
            }
            set(i, place);
        };
        const auto value = [&] {
            limits.tick(Numbers::COST * (ll)plan->nodes.size());
            return evaluated(numbers, chosen);
        };
        const bool only_odd = for_primes && plan->divisor == 1 && (plan->variables.back().kind == 'p' || plan->variables.back().kind == 'o');
        const function<void(size_t)> choose = [&](size_t i) {
            for (set_lowest(i);; set(i, places[i] + 1)) {
                for (size_t later = i + 1; later < count; later++) set_lowest(later);
                const Value sum = value();
                if (sum > most) return;
                if (i + 1 < count) choose(i + 1);
                else {
                    const Num total = sum;
                    if (sum > least) add(total);
                    // The other primes are odd too, so the value stays even
                    if (only_odd && places[i] > 0 && total > Num(2) && !total.is_odd()) return;
                }
            }
        };
        choose(0);
    }

    void add(const Num &sum) {
        if (plan->divisor > 1 && !(sum % plan->divisor).is_zero()) return;
        found.push_back(plan->divisor > 1 ? sum / plan->divisor : sum);
        if (found.size() >= compact_at) compact(), compact_at = max(compact_at, 2 * found.size());
    }

    template <class Numbers, class Value>
    Value evaluated(const Numbers &numbers, const vector<Value> &chosen) {
        static thread_local vector<Value> values;
        values.resize(plan->nodes.size());
        for (size_t i = 0; i < plan->nodes.size(); i++) {
            const Node &node = plan->nodes[i];
            if (node.kind == 'n') values[i] = numbers.from(Num(node.number));
            else if (node.kind == 'v') values[i] = chosen[(size_t)node.number];
            else {
                const Value &a = values[(size_t)node.left], &b = values[(size_t)node.right];
                values[i] = node.kind == '+' ? numbers.plus(a, b) : node.kind == '-' ? numbers.minus(a, b)
                          : node.kind == '*' ? numbers.times(a, b) : capped_power(numbers, a, b);
            }
        }
        return values.back();
    }

    // With the lowest value of each variable: is everything that is multiplied or a power at least 0, and does the formula
    // get larger with each variable alone? As a sum of products and powers, it then gets as large as we want.
    void check() {
        const SmallNumbers numbers;
        vector<ll> lowest;
        for (size_t i = 0; i < terms.size(); i++) lowest.push_back(terms[i] ? numbers.from((*terms[i])[0]) : plan->variables[i].first);
        vector<ll> values;
        vector<char> is_constant;
        for (const Node &node : plan->nodes) {
            const bool is_leaf = node.kind == 'n' || node.kind == 'v';
            const ll a = is_leaf ? 0 : values[(size_t)node.left], b = is_leaf ? 0 : values[(size_t)node.right];
            is_constant.push_back(node.kind == 'n' || (!is_leaf && is_constant[(size_t)node.left] && is_constant[(size_t)node.right]));
            if ((node.kind == '*' || node.kind == '^') && (a < 0 || b < 0)) throw runtime_error("a part of a grid can be negative");
            if (node.kind == '^' && a < 1 && !is_constant[(size_t)node.right]) throw runtime_error("a grid can have a power of 0");
            values.push_back(node.kind == 'n' ? node.number : node.kind == 'v' ? lowest[(size_t)node.number]
                             : node.kind == '+' ? numbers.plus(a, b) : node.kind == '-' ? numbers.minus(a, b)
                             : node.kind == '*' ? numbers.times(a, b) : capped_power(numbers, a, b));
        }
        for (size_t i = 0; i < lowest.size(); i++) {
            vector<ll> larger = lowest;
            for (size_t place = 1; larger[i] <= lowest[i] + 1; place++) larger[i] = terms[i] ? numbers.from((*terms[i])[place]) : lowest[i] + 2;
            if (evaluated(numbers, larger) <= values.back()) throw runtime_error("the values of a grid have to get larger with each variable");
        }
    }

    shared_ptr<const Plan> plan;
    bool for_primes;
    Limits &limits;
    vector<unique_ptr<Terms>> terms;  // of each variable, or nullptr for whole numbers
    Num before = 0, bound = 0;
    vector<Num> found;
    size_t compact_at = 0;
};

}  // namespace

GridValues::GridValues(const string &text, const FindSequence &find) {
    auto made = make_shared<Plan>();
    made->find = find;
    istringstream words(text);
    string word, next;
    words >> word;
    while (words >> next) {
        made->variables.push_back(read_variable(word, made->variables));
        if (made->variables.back().kind == 'A') needed.push_back(made->variables.back().id);
        word = next;
    }
    if (made->variables.empty() || made->variables.size() > 12) throw runtime_error("a grid has 1 to 12 variables and a formula");
    const FormulaReader formula(word, made->variables);
    made->nodes = formula.nodes, made->divisor = formula.divisor, made->subtracted = formula.subtracted;
    plan = made;
}

GridValues::~GridValues() = default;

void GridValues::visit(const function<bool(const Num &)> &take, bool for_primes, Limits &limits) const {
    for (Stretches<Plan> stretches(plan, for_primes, limits);;)
        for (const Num &value : stretches.next())
            if (!take(value)) return;
}

function<bool(const Num &)> GridValues::membership(bool for_primes, Limits &limits) const {
    struct State {
        Stretches<Plan> stretches;
        const vector<Num> *values;
        size_t at = 0;
    };
    auto state = make_shared<State>(State{{plan, for_primes, limits}, nullptr});
    state->values = &state->stretches.next();
    return [state](const Num &number) {
        while (true) {
            for (; state->at < state->values->size(); state->at++)
                if (const Num &value = (*state->values)[state->at]; value >= number) return value == number;
            state->values = &state->stretches.next(), state->at = 0;
        }
    };
}
