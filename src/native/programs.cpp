// Reads and runs programs with helper functions. See programs.hpp for the language.

#include "native/programs.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <unordered_map>

#include "native/formula_memory.hpp"
#include "native/program_values.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

enum class Op {
    Number, Variable, X, Add, Subtract, Multiply, Divide, Remainder, Power, Negative, Factorial,
    Equal, Different, Less, LessEqual, Greater, GreaterEqual, And, Or, Not, If, Let, List, Item, Call, Term, Entry,
    Sum, Product, Each, Filter, SumOver, ProductOver, EachOver, First,
    Floor, Ceiling, Abs, Sign, Gcd, Lcm, Numerator, Denominator, Root, Log, IsPrime, BitAnd, BitOr, Xor, Min, Max,
    Binomial, Stirling1, Stirling2, Coefficient, Degree, Lowest, Coefficients, Polynomial, Derivative, At,
    Length, Join, Slice, Reverse, Sort, Set, Replace, Remove, Has, Count, Pad, Flat, Divisors, Factors, Digits,
};

struct Expression {
    Op op;
    Value value = {};  // of a number
    int place = 0;     // of a variable, also of the index of a sum. Or which function, or the number of a sequence
    vector<Expression> parts = {};
};

struct Function {
    string name;
    vector<string> arguments;
    Expression body = {Op::Number};
    int variables = 0;  // with its arguments, and all indices
};

struct Known {
    Op op;
    size_t least, most;  // arguments
};
constexpr size_t MANY = 1000;

const map<string, Known> &known_functions() {
    static const map<string, Known> all{
        {"and", {Op::And, 2, 2}},           {"or", {Op::Or, 2, 2}},             {"not", {Op::Not, 1, 1}},
        {"if", {Op::If, 3, 3}},             {"floor", {Op::Floor, 1, 1}},       {"ceiling", {Op::Ceiling, 1, 1}},
        {"abs", {Op::Abs, 1, 1}},           {"sign", {Op::Sign, 1, 1}},         {"gcd", {Op::Gcd, 1, MANY}},
        {"lcm", {Op::Lcm, 1, MANY}},        {"numerator", {Op::Numerator, 1, 1}}, {"denominator", {Op::Denominator, 1, 1}},
        {"isqrt", {Op::Root, 1, 1}},        {"ilog", {Op::Log, 2, 2}},          {"isprime", {Op::IsPrime, 1, 1}},
        {"bitand", {Op::BitAnd, 2, 2}},     {"bitor", {Op::BitOr, 2, 2}},       {"xor", {Op::Xor, 2, 2}},
        {"min", {Op::Min, 1, MANY}},        {"max", {Op::Max, 1, MANY}},        {"binomial", {Op::Binomial, 2, 2}},
        {"stirling1", {Op::Stirling1, 2, 2}}, {"stirling2", {Op::Stirling2, 2, 2}}, {"coef", {Op::Coefficient, 2, 2}},
        {"degree", {Op::Degree, 1, 1}},     {"lowest", {Op::Lowest, 1, 1}},     {"coefs", {Op::Coefficients, 1, 1}},
        {"poly", {Op::Polynomial, 1, 1}},   {"diff", {Op::Derivative, 1, 1}},   {"at", {Op::At, 2, 2}},
        {"len", {Op::Length, 1, 1}},        {"join", {Op::Join, 1, MANY}},      {"slice", {Op::Slice, 3, 3}},
        {"reverse", {Op::Reverse, 1, 1}},   {"sort", {Op::Sort, 1, 1}},         {"set", {Op::Set, 1, 1}},
        {"replace", {Op::Replace, 3, 3}},   {"remove", {Op::Remove, 2, 2}},     {"has", {Op::Has, 2, 2}},
        {"count", {Op::Count, 2, 2}},       {"pad", {Op::Pad, 2, 2}},           {"flat", {Op::Flat, 1, 1}},
        {"divisors", {Op::Divisors, 1, 1}}, {"factors", {Op::Factors, 1, 1}},   {"digits", {Op::Digits, 2, 2}},
    };
    return all;
}

// ---- reading ----

vector<string> split_outside_brackets(const string &text, char separator) {
    vector<string> parts(1);
    int depth = 0;
    for (const char c : text) {
        depth += (c == '(' || c == '[') - (c == ')' || c == ']');
        if (c == separator && depth == 0) parts.emplace_back();
        else parts.back() += c;
    }
    return parts;
}

class Reader {
public:
    Reader(const string &text, const vector<Function> &functions, Function &function)
        : text(text), functions(functions), function(function) {
        for (const string &argument : function.arguments) declare(argument);
    }

    Expression whole_text() {
        Expression result = comparison();
        if (at != text.size()) wrong("something after the end");
        return result;
    }

private:
    static constexpr int DEEPEST = 200;

    [[noreturn]] void wrong(const string &why) const {
        throw runtime_error("the program has " + why + " at " + text.substr(at, 20));
    }
    bool accept(const string &next) {
        if (text.compare(at, next.size(), next) != 0) return false;
        at += next.size();
        return true;
    }
    void expect(const string &next) {
        if (!accept(next)) wrong("no " + next);
    }

    int declare(const string &name) {
        names.push_back(name);
        function.variables = max(function.variables, (int)names.size());
        return (int)names.size() - 1;
    }

    Expression comparison() {
        if (++depth > DEEPEST) wrong("too many brackets");
        Expression left = sum();
        static const vector<pair<string, Op>> SIGNS{{"<>", Op::Different}, {"<=", Op::LessEqual}, {">=", Op::GreaterEqual},
                                                    {"=", Op::Equal},      {"<", Op::Less},       {">", Op::Greater}};
        for (const auto &[sign, op] : SIGNS)
            if (accept(sign)) {
                left = {op, {}, 0, {std::move(left), sum()}};
                break;
            }
        depth--;
        return left;
    }

    Expression sum() {
        Expression left = product();
        for (;;) {
            if (accept("+")) left = {Op::Add, {}, 0, {std::move(left), product()}};
            else if (accept("-")) left = {Op::Subtract, {}, 0, {std::move(left), product()}};
            else return left;
        }
    }

    Expression product() {
        Expression left = with_sign();
        for (;;) {
            if (accept("*")) left = {Op::Multiply, {}, 0, {std::move(left), with_sign()}};
            else if (accept("/")) left = {Op::Divide, {}, 0, {std::move(left), with_sign()}};
            else if (accept("%")) left = {Op::Remainder, {}, 0, {std::move(left), with_sign()}};
            else return left;
        }
    }

    Expression with_sign() {
        if (!accept("-")) return with_power();
        if (++depth > DEEPEST) wrong("too many signs");
        Expression value = with_sign();
        depth--;
        if (value.op == Op::Number) return {Op::Number, -value.value.whole()};
        return {Op::Negative, {}, 0, {std::move(value)}};
    }

    Expression with_power() {
        Expression base = with_marks();
        if (!accept("^")) return base;
        return {Op::Power, {}, 0, {std::move(base), with_sign()}};
    }

    Expression with_marks() {
        Expression value = single();
        for (;;) {
            if (accept("!")) value = {Op::Factorial, {}, 0, {std::move(value)}};
            else if (accept("[")) {
                value = {Op::Item, {}, 0, {std::move(value), comparison()}};
                expect("]");
            }
            else return value;
        }
    }

    string word() {
        const size_t start = at;
        while (at < text.size() && (isalnum((unsigned char)text[at]) || text[at] == '_')) at++;
        return text.substr(start, at - start);
    }

    vector<Expression> list_until(const string &end) {
        vector<Expression> parts;
        if (accept(end)) return parts;
        do parts.push_back(comparison());
        while (accept(","));
        expect(end);
        return parts;
    }

    Expression single() {
        if (at >= text.size()) wrong("a value missing");
        if (accept("(")) {
            Expression inside = comparison();
            expect(")");
            return inside;
        }
        if (accept("[")) return {Op::List, {}, 0, list_until("]")};
        if (isdigit((unsigned char)text[at])) {
            const size_t start = at;
            while (at < text.size() && isdigit((unsigned char)text[at])) at++;
            return {Op::Number, Num(text.substr(start, at - start))};
        }
        const string name = word();
        if (name.empty()) wrong("something unknown");
        if (accept("(")) return call(name);
        for (size_t i = names.size(); i-- > 0;)
            if (names[i] == name) return {Op::Variable, {}, (int)i};
        if (name == "x") return {Op::X};
        wrong("the unknown name " + name);
    }

    // The name of an index, and what comes after it: = or :
    optional<pair<string, char>> index() {
        const size_t before = at;
        const string name = word();
        if (!name.empty() && at + 1 < text.size() && (text[at] == '=' || text[at] == ':')) return pair(name, text[at++]);
        at = before;
        return nullopt;
    }

    Expression call(const string &name) {
        for (size_t i = 0; i < functions.size(); i++) {
            if (functions[i].name != name) continue;
            Expression found{Op::Call, {}, (int)i, list_until(")")};
            if (found.parts.size() != functions[i].arguments.size()) wrong("another number of arguments for " + name);
            return found;
        }
        static const map<string, pair<Op, Op>> WITH_INDEX{{"sum", {Op::Sum, Op::SumOver}}, {"product", {Op::Product, Op::ProductOver}},
                                                          {"list", {Op::Each, Op::EachOver}}, {"filter", {Op::Filter, Op::Filter}},
                                                          {"first", {Op::First, Op::First}}, {"let", {Op::Let, Op::Let}}};
        if (const auto found = WITH_INDEX.find(name); found != WITH_INDEX.end()) {
            const auto variable = index();
            const bool over_list = variable && variable->second == ':', both = name == "sum" || name == "product" || name == "list";
            if (!variable || (!both && over_list != (name == "filter"))) wrong("no index for " + name);
            Expression result{over_list ? found->second.second : found->second.first};
            result.parts.push_back(comparison());
            expect(",");
            if (!over_list && (result.op == Op::Sum || result.op == Op::Product || result.op == Op::Each)) {
                result.parts.push_back(comparison());
                expect(",");
            }
            result.place = declare(variable->first);
            result.parts.push_back(comparison());
            names.pop_back();
            expect(")");
            return result;
        }
        if (name.size() == 7 && name[0] == 'A' && all_of(name.begin() + 1, name.end(), [](unsigned char c) { return isdigit(c); })) {
            vector<Expression> parts = list_until(")");
            if (parts.empty() || parts.size() > 2) wrong("another number of arguments for " + name);
            const Op op = parts.size() == 1 ? Op::Term : Op::Entry;
            return {op, {}, stoi(name.substr(1)), std::move(parts)};
        }
        const auto known = known_functions().find(name);
        if (known == known_functions().end()) wrong("the unknown function " + name);
        Expression result{known->second.op, {}, 0, list_until(")")};
        if (result.parts.size() < known->second.least || result.parts.size() > known->second.most)
            wrong("another number of arguments for " + name);
        return result;
    }

    const string &text;
    const vector<Function> &functions;
    Function &function;
    vector<string> names;  // of the variables at this place
    size_t at = 0;
    int depth = 0;
};

// ---- remembering ----

// The arguments of a function: whole numbers in an array if there are few, and otherwise a text
struct Key {
    static constexpr size_t MOST = 5;
    array<ll, MOST> numbers{};
    string text;
    bool operator==(const Key &other) const = default;
};

struct HashOfKey {
    size_t operator()(const Key &key) const {
        ull hash = key.text.empty() ? 0 : std::hash<string>()(key.text);
        for (const ll number : key.numbers) {
            hash = (hash ^ (ull)number) * 0x9E3779B97F4A7C15ULL;
            hash ^= hash >> 32;
        }
        return hash;
    }
};

Key key_of(const vector<Value> &arguments) {
    Key key;
    const bool short_one = arguments.size() <= Key::MOST &&
        all_of(arguments.begin(), arguments.end(), [](const Value &value) { return value.is_whole() && value.whole().is_small(); });
    if (short_one)
        for (size_t i = 0; i < arguments.size(); i++) key.numbers[i] = arguments[i].small();
    else
        for (const Value &argument : arguments) argument.write_key(key.text);
    return key;
}

using Values = unordered_map<Key, Value, HashOfKey>;

struct Remembered {
    Remembered(size_t functions, const FindSequence &find): values(functions), others(find) {}

    void clear() {
        for (Values &known : values) known.clear();
        size = 0;
    }

    vector<Values> values;  // for each function
    ll size = 0;            // of all of them, in limbs
    OtherTerms others;
    StirlingRow first{true}, second{false};
};

}  // namespace

struct Program::Code {
    vector<Function> functions;  // the last one is T(n,k) itself
};

struct Program::Memory : Remembered {
    using Remembered::Remembered;
};

// ---- running ----

namespace {

// Calls inside of calls need the stack, which is small in a browser and on Windows. So if one is too deep, all that wait for
// each other are thrown. They are done on their own, the last one first, because the others need its value.
struct TooDeep {
    struct Call {
        int function;
        vector<Value> arguments;
    };
    vector<Call> calls;  // each was needed by the next one
};

bool is_known_prime(const Num &n, Limits &limits) { return n > Num(1) && is_certainly_prime(n, limits); }

// prod (n - i) / (i + 1) for i = 0 to k - 1 is right for every n. For k < 0, as in Maple and Mathematica
Value binomial_of(const Value &n, ll k, Limits &limits) {
    if (n.is_whole() && n.whole().sign() >= 0) {
        if (k < 0 || Num(k) > n.whole()) return 0;
        const Num other = n.whole() - Num(k);
        return Value(Num(binomial(n.whole().to_big(), other < Num(k) ? other.small() : k, limits)));
    }
    if (n.is_whole()) {  // (-1)^k binomial(k-n-1,k)
        if (k < 0) {
            if (Num(k) > n.whole()) return 0;
            const Value value = binomial_of(-k - 1, n.small() - k, limits);
            return (n.small() - k) % 2 ? negative(value, limits) : value;
        }
        const Value value = binomial_of(Num(k) - n.whole() - 1, k, limits);
        return k % 2 ? negative(value, limits) : value;
    }
    Value result = k < 0 ? 0 : 1;
    for (ll i = 0; i < k; i++) result = divide(multiply(result, add(n, -i, limits), limits), i + 1, limits);
    return result;
}

Value from_list(const vector<Num> &numbers) { return Value::list({numbers.begin(), numbers.end()}); }

class Run {
public:
    Run(const vector<Function> &functions, Remembered &memory, Limits &limits): functions(functions), memory(memory), limits(limits) {}

    Value result(int function, vector<Value> arguments) {
        vector<TooDeep::Call> waiting{{function, std::move(arguments)}};
        set<pair<int, string>> names;  // of those that wait
        for (;;) {
            depth = 0;
            try {
                Value value = call(waiting.back().function, waiting.back().arguments);
                names.erase(name_of(waiting.back()));
                waiting.pop_back();
                if (waiting.empty()) return value;
            }
            catch (TooDeep &next) {
                next.calls.pop_back();  // the one that was called above
                while (!next.calls.empty()) {
                    if (!names.insert(name_of(next.calls.back())).second)
                        throw EvalError(Failure::Internal, "a function in the program needs its own value first");
                    waiting.push_back(std::move(next.calls.back()));
                    next.calls.pop_back();
                }
            }
        }
    }

private:
    static constexpr int DEEPEST = 1000;             // expressions inside of each other, which need up to a MB
    static constexpr ll MOST_REMEMBERED = 60000000;  // limbs, a few hundred MB
    static constexpr ll LONGEST_LIST = 10000000;

    static pair<int, string> name_of(const TooDeep::Call &call) {
        string name;
        for (const Value &argument : call.arguments) argument.write_key(name);
        return {call.function, name};
    }

    Value call(int which, vector<Value> arguments) {
        const Function &function = functions[(size_t)which];
        Values &known = memory.values[(size_t)which];
        const Key key = key_of(arguments);
        limits.tick(10 + (ll)key.text.size() / 4);
        if (const auto found = known.find(key); found != known.end()) return found->second;
        if (depth > DEEPEST) throw TooDeep{{{which, std::move(arguments)}}};
        limits.tick(40);
        const size_t count = arguments.size();
        arguments.resize((size_t)function.variables);
        Value value;
        try {
            value = calculate(function.body, arguments.data());
        }
        catch (TooDeep &next) {
            arguments.resize(count);
            next.calls.push_back({which, std::move(arguments)});
            throw;
        }
        memory.size += value.size() + 30 + (ll)key.text.size() / 4;
        if (memory.size > MOST_REMEMBERED) throw EvalError(Failure::TooLarge, "the program has to remember too much");
        known.emplace(key, value);
        return value;
    }

    bool holds(const Expression &e, Value *variables) { return calculate(e, variables).is_true(); }
    ll small(const Expression &e, Value *variables) { return calculate(e, variables).small(); }

    // Small, because it is on the stack many times
    Value calculate(const Expression &e, Value *variables) {
        limits.tick(2);
        switch (e.op) {
            case Op::Number: return e.value;
            case Op::Variable: return variables[e.place];
            case Op::If: return deeper(e.parts[holds(e.parts[0], variables) ? 1 : 2], variables);
            case Op::And: return holds(e.parts[0], variables) && holds(e.parts[1], variables) ? 1 : 0;
            case Op::Or: return holds(e.parts[0], variables) || holds(e.parts[1], variables) ? 1 : 0;
            default: return deeper(e, variables);
        }
    }

    Value deeper(const Expression &e, Value *variables) {
        struct Depth {
            int &depth;
            explicit Depth(int &depth): depth(depth) { depth++; }
            ~Depth() { depth--; }
        } counted(depth);
        switch (e.op) {
            case Op::Number: case Op::Variable: case Op::If: case Op::And: case Op::Or: return calculate(e, variables);
            case Op::Call: return call_with(e, variables);
            case Op::Sum: case Op::Product: case Op::Each: case Op::First: return over_numbers(e, variables);
            case Op::SumOver: case Op::ProductOver: case Op::EachOver: case Op::Filter: return over_items(e, variables);
            case Op::Let: variables[e.place] = calculate(e.parts[0], variables); return calculate(e.parts[1], variables);
            case Op::Add: case Op::Subtract: case Op::Multiply: case Op::Divide: case Op::Remainder: case Op::Power:
            case Op::Equal: case Op::Different: case Op::Less: case Op::LessEqual: case Op::Greater: case Op::GreaterEqual:
                return with_two(e, variables);
            default: return with_all(e, variables);
        }
    }

    vector<Value> all_parts(const Expression &e, Value *variables) {
        vector<Value> found;
        found.reserve(e.parts.size());
        for (const Expression &part : e.parts) found.push_back(calculate(part, variables));
        return found;
    }

    [[gnu::noinline]] Value call_with(const Expression &e, Value *variables) { return call(e.place, all_parts(e, variables)); }
    [[gnu::noinline]] Value with_all(const Expression &e, Value *variables) { return apply(e, all_parts(e, variables)); }

    [[gnu::noinline]] Value over_numbers(const Expression &e, Value *variables) {
        const ll start = small(e.parts[0], variables);
        if (e.op == Op::First) {
            for (ll i = start;; i++) {
                variables[e.place] = i;
                if (holds(e.parts[1], variables)) return i;
            }
        }
        const Num end = floor_of(calculate(e.parts[1], variables), limits);
        if (!end.is_small()) throw EvalError(Failure::TooLarge, "a sum in the program has too many terms");
        vector<Value> items;
        Value total = e.op == Op::Product ? 1 : 0;
        for (ll i = start; i <= end.small(); i++) {
            variables[e.place] = i;
            Value value = calculate(e.parts[2], variables);
            if (e.op == Op::Sum) total = add(std::move(total), value, limits);
            else if (e.op == Op::Product) total = multiply(total, value, limits);
            else items.push_back(std::move(value));
            if (items.size() > (size_t)LONGEST_LIST) throw EvalError(Failure::TooLarge, "a list in the program is too long");
        }
        return e.op == Op::Each ? Value::list(std::move(items)) : total;
    }

    [[gnu::noinline]] Value over_items(const Expression &e, Value *variables) {
        const Value list = calculate(e.parts[0], variables);
        vector<Value> items;
        Value total = e.op == Op::ProductOver ? 1 : 0;
        for (const Value &item : list.items()) {
            variables[e.place] = item;
            Value value = calculate(e.parts[1], variables);
            if (e.op == Op::SumOver) total = add(std::move(total), value, limits);
            else if (e.op == Op::ProductOver) total = multiply(total, value, limits);
            else if (e.op == Op::EachOver) items.push_back(std::move(value));
            else if (value.is_true()) items.push_back(item);
        }
        return e.op == Op::EachOver || e.op == Op::Filter ? Value::list(std::move(items)) : total;
    }

    [[gnu::noinline]] Value with_two(const Expression &e, Value *variables) {
        Value a = calculate(e.parts[0], variables);
        const Value b = calculate(e.parts[1], variables);
        switch (e.op) {
            case Op::Add: return add(std::move(a), b, limits);
            case Op::Subtract:
                if (a.is_whole() && b.is_whole()) return a.whole() - b.whole();
                return add(std::move(a), negative(b, limits), limits);
            case Op::Multiply: return multiply(a, b, limits);
            case Op::Divide: return divide(a, b, limits);
            case Op::Power: return power(a, b, limits);
            case Op::Remainder: return remainder(a, b);
            case Op::Equal: return equal(a, b) ? 1 : 0;
            case Op::Different: return equal(a, b) ? 0 : 1;
            case Op::Less: return compare(a, b) < 0 ? 1 : 0;
            case Op::LessEqual: return compare(a, b) <= 0 ? 1 : 0;
            case Op::Greater: return compare(a, b) > 0 ? 1 : 0;
            default: return compare(a, b) >= 0 ? 1 : 0;
        }
    }

    Value remainder(const Value &a, const Value &b) {
        if (b.is_whole() && !b.is_true()) throw EvalError(Failure::Internal, "the program divides by 0 here");
        if (a.is_whole() && b.is_whole()) {
            const Num rest = a.whole() % b.whole();
            return rest.sign() * b.whole().sign() < 0 ? rest + b.whole() : rest;
        }
        const Value quotient = floor_of(divide(a, b, limits), limits);
        return add(a, negative(multiply(quotient, b, limits), limits), limits);
    }

    // ---- the functions that the language has ----

    [[gnu::noinline]] Value apply(const Expression &e, vector<Value> x) {
        switch (e.op) {
            case Op::X: return Value::power_of_x(1);
            case Op::Negative: return negative(x[0], limits);
            case Op::Factorial: return factorial(x[0].whole(), limits);
            case Op::Not: return x[0].is_true() ? 0 : 1;
            case Op::Term: case Op::Entry: return of_other(e, x);
            case Op::Floor: return floor_of(x[0], limits);
            case Op::Ceiling: return -floor_of(negative(x[0], limits), limits);
            case Op::Abs: return compare(x[0], 0) < 0 ? negative(x[0], limits) : x[0];
            case Op::Sign: { const auto order = compare(x[0], 0); return order > 0 ? 1 : order < 0 ? -1 : 0; }
            case Op::Gcd: case Op::Lcm: case Op::Min: case Op::Max: return of_several(e.op, x);
            case Op::Numerator: return x[0].fraction().top;
            case Op::Denominator: return x[0].fraction().bottom;
            case Op::Root: case Op::Log: case Op::BitAnd: case Op::BitOr: case Op::Xor: case Op::Divisors: case Op::Factors: case Op::Digits:
            case Op::IsPrime: case Op::Binomial: case Op::Stirling1: case Op::Stirling2:
                return of_numbers(e.op, x);
            case Op::Coefficient: case Op::Degree: case Op::Lowest: case Op::Coefficients: case Op::Polynomial: case Op::Derivative: case Op::At:
                return of_polynomials(e.op, x);
            default: return of_lists(e.op, std::move(x));
        }
    }

    Value of_other(const Expression &e, const vector<Value> &x) {
        if (e.op == Op::Entry) return memory.others.entry(e.place, x[0].small(), x[1].small(), limits);
        const ll n = x[0].small();
        return n < memory.others.sequence(e.place).offset ? Num(0) : memory.others.at(e.place, n, limits);
    }

    Value of_several(Op op, const vector<Value> &x) {
        vector<Value> all;
        for (const Value &value : x) {
            if (value.is_list()) all.insert(all.end(), value.items().begin(), value.items().end());
            else all.push_back(value);
        }
        if (all.empty()) throw EvalError(Failure::Internal, "the program needs the largest or smallest item of an empty list");
        limits.tick((ll)all.size());
        Value result = all[0];
        if (op == Op::Gcd || op == Op::Lcm) result = result.whole().abs();
        for (size_t i = 1; i < all.size(); i++) {
            if (op == Op::Min || op == Op::Max) {
                if (op == Op::Min ? compare(all[i], result) < 0 : compare(all[i], result) > 0) result = all[i];
                continue;
            }
            const Num a = result.whole(), b = all[i].whole().abs(), shared = exact_fractions::common_divisor(a, b, limits);
            result = op == Op::Gcd ? shared : shared.is_zero() ? Num(0) : exact_fractions::times(a / shared, b, limits);
        }
        return result;
    }

    Value of_numbers(Op op, const vector<Value> &x) {
        const auto at_least = [&](size_t which, ll least) {
            if (x[which].whole() < Num(least)) throw EvalError(Failure::Internal, "a function in the program has no value here");
        };
        switch (op) {
            case Op::Binomial: return binomial_of(x[0], x[1].small(), limits);
            case Op::Stirling1: case Op::Stirling2:
                if (x[0].small() < 0) return 0;
                return (op == Op::Stirling1 ? memory.first : memory.second).at(x[0].small(), x[1].small(), limits);
            case Op::IsPrime: return is_known_prime(x[0].whole(), limits) ? 1 : 0;
            case Op::Root: {
                const Num n = floor_of(x[0], limits);
                if (n.sign() < 0) throw EvalError(Failure::Internal, "the program needs the root of a negative number");
                return Value(Num(big_root(n.to_big(), 2, limits)));
            }
            case Op::Log: {
                at_least(1, 2);
                const Num n = floor_of(x[0], limits);
                if (n < Num(1)) throw EvalError(Failure::Internal, "the program needs the logarithm of 0");
                ll count = -1;
                for (Num left = n; !left.is_zero(); left = left / x[1].whole()) limits.tick(left.limbs()), count++;
                return count;
            }
            case Op::Divisors: case Op::Factors: {
                at_least(0, 1);
                const vector<Factor> factors = factorize(x[0].small(), limits);
                if (op == Op::Factors) {
                    vector<Value> items;
                    for (const auto &[prime, exponent] : factors) items.push_back(Value::list({prime, exponent}));
                    return Value::list(std::move(items));
                }
                vector<Num> divisors{1};
                for (const auto &[prime, exponent] : factors)
                    for (size_t i = 0, count = divisors.size() * (size_t)exponent; i < count; i++) divisors.push_back(divisors[i] * Num(prime));
                limits.tick((ll)divisors.size());
                sort(divisors.begin(), divisors.end());
                return from_list(divisors);
            }
            case Op::Digits: {
                at_least(0, 0);
                at_least(1, 2);
                vector<Num> digits;
                for (Num left = x[0].whole(); !left.is_zero(); left = left / x[1].whole()) {
                    limits.tick(left.limbs());
                    digits.push_back(left % x[1].whole());
                }
                return from_list(digits);
            }
            default: {
                at_least(0, 0);
                at_least(1, 0);
                const ll a = x[0].small(), b = x[1].small();
                return op == Op::BitAnd ? (a & b) : op == Op::BitOr ? (a | b) : (a ^ b);
            }
        }
    }

    Value of_polynomials(Op op, const vector<Value> &x) {
        limits.tick(1 + x[0].size() / 8);
        switch (op) {
            case Op::Coefficient: return x[0].coefficient(x[1].small(), limits);
            case Op::Degree: return x[0].degree();
            case Op::Lowest: return x[0].lowest();
            case Op::Derivative: return x[0].derivative(limits);
            case Op::At: return x[0].at(x[1], limits);
            case Op::Coefficients: {
                if (x[0].lowest() < 0) throw EvalError(Failure::Internal, "the program needs the coefficients of a polynomial in 1/x");
                vector<Value> items;
                for (ll i = 0; i <= x[0].degree(); i++) items.push_back(x[0].coefficient(i, limits));
                return Value::list(std::move(items));
            }
            default: {
                Value total = 0;
                for (size_t i = x[0].items().size(); i-- > 0;)
                    total = add(multiply(x[0].items()[i], Value::power_of_x((ll)i), limits), total, limits);
                return total;
            }
        }
    }

    // Where the item i is, which counts from 1, or from the end if it is negative
    static size_t place_in(const vector<Value> &items, const Value &i) {
        const ll count = (ll)items.size(), place = i.small() < 0 ? count + i.small() : i.small() - 1;
        if (place < 0 || place >= count) throw EvalError(Failure::Internal, "the program needs an item after the end of a list");
        return (size_t)place;
    }

    Value of_lists(Op op, vector<Value> x) {
        if (op == Op::List) return Value::list(std::move(x));
        if (op == Op::Sort && !x[0].is_list()) return x[0];  // Maple also sorts the terms of a polynomial
        const vector<Value> &items = x[0].items();
        if (op == Op::Item) return items[place_in(items, x[1])];
        if (op == Op::Length) return (ll)items.size();
        limits.tick((ll)items.size());
        vector<Value> changed = items;
        const auto less = [](const Value &a, const Value &b) { return compare(a, b) < 0; };
        switch (op) {
            case Op::Join:
                for (size_t i = 1; i < x.size(); i++) changed.insert(changed.end(), x[i].items().begin(), x[i].items().end());
                break;
            case Op::Slice: {
                const ll from = max(x[1].small(), 1LL), to = min(x[2].small(), (ll)items.size());
                if (from > to) return Value::list({});
                return Value::list({items.begin() + (from - 1), items.begin() + to});
            }
            case Op::Flat:
                changed.clear();
                for (const Value &item : items) {
                    if (item.is_list()) changed.insert(changed.end(), item.items().begin(), item.items().end());
                    else changed.push_back(item);
                }
                break;
            case Op::Reverse: reverse(changed.begin(), changed.end()); break;
            case Op::Sort: case Op::Set:
                limits.tick(4 * (ll)items.size());
                sort(changed.begin(), changed.end(), less);
                if (op == Op::Set) changed.erase(unique(changed.begin(), changed.end(), [](const Value &a, const Value &b) { return equal(a, b); }), changed.end());
                break;
            case Op::Replace: changed[place_in(items, x[1])] = x[2]; break;
            case Op::Remove: changed.erase(changed.begin() + (ptrdiff_t)place_in(items, x[1])); break;
            case Op::Has: case Op::Count: {
                const ll found = count_if(items.begin(), items.end(), [&](const Value &item) { return equal(item, x[1]); });
                return op == Op::Has ? min(found, 1LL) : found;
            }
            default: {  // pad
                const vector<Value> &more = x[1].items();
                changed.resize(max(items.size(), more.size()));
                for (size_t i = 0; i < more.size(); i++) changed[i] = add(std::move(changed[i]), more[i], limits);
            }
        }
        return Value::list(std::move(changed));
    }

    const vector<Function> &functions;
    Remembered &memory;
    Limits &limits;
    int depth = 0;
};

}  // namespace

Program::Program(const string &text, const FindSequence &find): find(find) {
    auto read = make_shared<Code>();
    vector<string> parts = split_outside_brackets(text, ';'), bodies;
    set<string> names;
    for (size_t i = 0; i + 1 < parts.size(); i++) {
        const size_t open = parts[i].find('('), close = parts[i].find(")=");
        if (open == string::npos || close == string::npos || close < open) throw runtime_error("a definition in the program is wrong");
        Function function{parts[i].substr(0, open), split_outside_brackets(parts[i].substr(open + 1, close - open - 1), ',')};
        if (function.arguments == vector<string>{""}) function.arguments.clear();
        for (const string &argument : function.arguments)
            if (argument.empty() || !all_of(argument.begin(), argument.end(), [](unsigned char c) { return isalnum(c) || c == '_'; }))
                throw runtime_error("an argument of a function in the program is wrong");
        if (!names.insert(function.name).second) throw runtime_error("a function in the program is defined twice");
        read->functions.push_back(std::move(function));
        bodies.push_back(parts[i].substr(close + 2));
    }
    read->functions.push_back({"", {"n", "k"}});
    bodies.push_back(parts.back());
    for (size_t i = 0; i < bodies.size(); i++) read->functions[i].body = Reader(bodies[i], read->functions, read->functions[i]).whole_text();
    code = read;
    memory = make_unique<Memory>(code->functions.size(), find);
}

Program::Program(const Program &other): code(other.code), find(other.find), memory(make_unique<Memory>(code->functions.size(), find)) {}

Program &Program::operator=(const Program &other) {
    code = other.code;
    find = other.find;
    memory = make_unique<Memory>(code->functions.size(), find);
    return *this;
}

Program::~Program() = default;

Num Program::at(ll n, ll k, Limits &limits) const {
    static constexpr ll MUCH = 30000000;  // limbs. It starts from nothing then, before it has to stop
    if (memory->size > MUCH) memory->clear();
    const Num value = Run(code->functions, *memory, limits).result((int)code->functions.size() - 1, {n, k}).whole();
    limits.check_digits((double)value.digits());
    return value;
}
