// Sequences given by an expression with lists, such as the digits of n. They are rows of web/data/tables with the kind "list":
//
//     count(x->x>4,digits(n,10))                           how many digits of n are at least 5
//     sum(map(x->abs(x),diff(digits(n,5))))                the total variation of the digits in base 5
//     filter(k->len(unique(runlengths(digits(k,2))))=1,from(1))      numbers whose runs of bits all have the same length
//
// If the expression has n in it, its value is a(n). Otherwise it is a list, often one without an end, and a(offset) is its first
// element. Names of one or more small letters stand for the values that x-> or (x,y)-> give them. let(x,value,y) gives a name
// to one value. a(n-1) is an earlier term, and first_terms are those before the expression starts.
//
// A value is a whole number or a list, also of lists. There are + - * ^, x/y if it is exact, x%y that is never negative, x!, and
// the comparisons = <> < <= > >=, which are 1 or 0. = and <> also compare lists. The others work on each element of a list, as in
// 1-digits(n,2). [x,y] is a list, and A000040(k) a term of a native sequence. In the functions below, L is a list, S can also be
// one without an end, and f and c are functions such as x->x^2. c has to give 1 or 0.
//
//   if(x,y,z), and(x,y), or(x,y), not(x)
//   quo(x,y), log(b,x)                  floor(x/y), and the largest e with b^e <= x
//   abs, sign, isprime, gcd, lcm, xor, bitor, bitand, binomial(n,k), powmod(x,e,m)
//   sqrt(x), isqrt(x), issquare(x)      the root if it is exact, the root rounded down, and if it is exact
//   valuation(x,m)                      how often m divides x
//   divisors(x), factors(x)             factors(12) is [[2,2],[3,1]]
//   digits(x,b), bits(x,b)              the digits of |x| from the first one on. digits(0,b) is [0], and bits(0,b) is []
//   fixeddigits(x,b,m)                  the last m digits, with zeros in front if there are fewer
//   negadigits(x,b)                     in base -b
//   mixeddigits(x,f)                    x = d(1) + d(2) f(1) + d(3) f(1) f(2) + ..., with the last digit first in the sum
//   balanced(x,b)                       in an odd base b with digits from -(b-1)/2 to (b-1)/2
//   zeckendorf(x)                       as a sum of Fibonacci numbers, [1,0,1] for 4 = 3 + 1. [] for 0
//   value(L,b)                          reads L as digits in base b, which can be any numbers
//   len, sum, product, max, min         of a list. max, min, gcd and lcm also take several numbers
//   range(x,y), from(x), from(x,d)      x to y, and x, x + d, x + 2d, ... without an end
//   map(f,S), map(f,L,M), filter(c,S), take(S,m), drop(S,m), join(S,T,...), flat(S), diff(S), totals(S), distinct(S)
//                                       take(L,-2) are the last two, and drop(L,-1) is L without the last one
//   iterate(f,x), nest(f,x,m)           x, f(x), f(f(x)), ..., and the one after m steps
//   while(c,f,x)                        the first of these without c
//   fold(f,x,L), folds(f,x,S)           f(f(x,L1),L2)..., and all values on the way from x on
//   least(c,x)                          the first k = x, x + 1, ... with c
//   at(S,i), first(S), last(L)          from 1 on, or from the end for i < 0
//   count(c,L), count(x,L), all(c,L), any(c,L), has(L,x), places(c,S), places(x,S)
//   reverse, sort, unique               unique also sorts, and distinct doesn't
//   runs(S), runlengths(L), tally(L)    [[1,1],[0]] for 1,1,0, [2,1], and [[1,2],[0,1]], with each value and how often it is there
//   parts(L,m,d)                        m elements from each d-th place on, without an incomplete one at the end
//   blocks(L)                           all non-empty blocks of elements next to each other
//   matches(L,M), apart(L,M)            how often M is a block of L, and how often if they can't overlap
//   without(L,M), common(L,M)           sorted, each element once
//   rotate(L,m), transpose(L), permutations(L), subsets(L), tuples(L,m), repeat(x,m), put(L,i,x)
//   padicroot(b,k,p,q,d0), padicpower(b,k,d0)  b-adic digits of q*x^k = p or x^k = x via quadratic Hensel lifting
//   lex(c,x,L)                          lexicographically earliest distinct integers >= x starting with L; c([m,p,pp,i])
//
// The digits of a number are the usual list here, so this is for the family DF. scripts/digit_lists.py makes the rows.

#include <algorithm>
#include <cmath>
#include <map>
#include <sstream>
#include <unordered_set>

#include "native/formula_memory.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// ---- values ----

struct Value;
using Items = vector<Value>;

class Stream {  // a list without an end, or one that isn't calculated yet
public:
    virtual ~Stream() = default;
    virtual bool next(Value &item) = 0;  // false at the end
};

// Lists can take up the memory long before the work is too much, such as those of all subsets of subsets. So it counts the values
// that exist, where a number with many digits is as many as its size. One value takes 64 bytes.
// A list in a list in a list ... can't be too deep either, because the calls for it go as deep.
constexpr ll MOST_VALUES = 5000000;
constexpr int MOST_DEPTH = 1000;
thread_local ll values_now = 0;

shared_ptr<const Items> keep(Items &&list);

struct Value {
    Num number;
    shared_ptr<const Items> items;  // for a list
    shared_ptr<Stream> stream;      // can only be read once
    int depth = 0;                  // 1 for a list of numbers, 2 for a list of those

    Value(Num number = 0): number(std::move(number)) {}
    Value(ll number): number(number) {}
    Value(Items list);
    Value(shared_ptr<Stream> stream): stream(std::move(stream)) {}
    bool is_number() const { return !items && !stream; }
};

[[noreturn]] void fail(const string &what) { throw EvalError(Failure::NotAvailable, what); }

ll size_of(const Num &number) { return 1 + number.limbs() / 7; }

void check_memory(ll values) {
    if (values > MOST_VALUES) throw EvalError(Failure::TooLarge, "the lists for this take too much memory");
}

shared_ptr<const Items> keep(Items &&list) {
    ll size = 1;
    for (const Value &value : list) size += size_of(value.number);
    check_memory(values_now + size);
    shared_ptr<const Items> kept(new Items(std::move(list)), [size](const Items *items) {
        delete items;
        values_now -= size;
    });
    values_now += size;
    return kept;
}

Value::Value(Items list) {
    for (const Value &value : list) depth = max(depth, value.depth);
    if (++depth > MOST_DEPTH) fail("lists in lists that are too deep");
    items = keep(std::move(list));
}

int compare(const Num &x, const Num &y) { return x < y ? -1 : y < x ? 1 : 0; }

// Numbers come before lists, and short lists before long ones
int compare(const Value &x, const Value &y) {
    if (x.stream || y.stream) fail("a list without an end can't be compared");
    if (!x.items && !y.items) return compare(x.number, y.number);
    if (!x.items || !y.items) return x.items ? 1 : -1;
    if (x.items->size() != y.items->size()) return x.items->size() < y.items->size() ? -1 : 1;
    for (size_t i = 0; i < x.items->size(); i++)
        if (const int order = compare((*x.items)[i], (*y.items)[i])) return order;
    return 0;
}

bool operator<(const Value &x, const Value &y) { return compare(x, y) < 0; }
bool operator==(const Value &x, const Value &y) { return compare(x, y) == 0; }

BigInt big_mod_pos(const BigInt &a, const BigInt &m) {
    BigInt r = a % m;
    return r.sign < 0 ? r + m : r;
}

BigInt big_pow_mod(BigInt base, ll exp, const BigInt &mod, Limits &limits) {
    base = big_mod_pos(base, mod);
    BigInt result(1);
    for (; exp > 0; exp >>= 1) {
        if (exp & 1) result = big_mod_pos(big_mul(result, base, limits), mod);
        if (exp > 1) base = big_mod_pos(big_mul(base, base, limits), mod);
    }
    return result;
}

ll mod_inv_small(ll a, ll m) {
    a = ((a % m) + m) % m;
    ll t = 0, new_t = 1, r = m, new_r = a;
    while (new_r != 0) {
        ll q = r / new_r;
        ll tmp = t - q * new_t; t = new_t; new_t = tmp;
        tmp = r - q * new_r; r = new_r; new_r = tmp;
    }
    if (r != 1) return -1;
    return t < 0 ? t + m : t;
}

void extract_base_digits(const BigInt &v, ll b, size_t count, vector<ll> &out, Limits &limits) {
    if (count <= 32) {
        BigInt cur = v, base(b), q, r;
        for (size_t i = 0; i < count; i++) {
            limits.tick(10 + (ll)cur.a.size());
            BigInt::divmod(cur, base, q, r);
            out.push_back(r.to_ll());
            cur = std::move(q);
        }
        return;
    }
    size_t half = count / 2;
    BigInt split = big_pow(BigInt(b), (ll)half, limits);
    limits.tick(20 + (ll)v.a.size());
    BigInt hi, lo;
    BigInt::divmod(v, split, hi, lo);
    extract_base_digits(lo, b, half, out, limits);
    extract_base_digits(hi, b, count - half, out, limits);
}

// ---- the expression as a tree ----

enum class Op {
    Number, Name, List, Function, Term, Earlier, Let, If, And, Or, Not,
    Plus, Minus, Times, Divide, Remainder, Power, Negative, Factorial, Equal, Different, Less, AtMost,
    Quo, Log, Abs, Sign, Sqrt, Isqrt, IsSquare, IsPrime, Gcd, Lcm, Xor, BitOr, BitAnd, Binomial, PowMod, Valuation, Divisors, Factors,
    Digits, Bits, FixedDigits, NegaDigits, MixedDigits, Balanced, Zeckendorf, ValueOf,
    Len, Sum, Product, Max, Min, Range, From, Map, Filter, Take, Drop, Join, Flat, Diff, Totals, Distinct, Iterate, Nest, While, Fold, Folds,
    Least, At, First, Last, Count, All, Any, Has, Places, Reverse, Sort, Unique, Runs, RunLengths, Tally, Parts, Blocks, Matches, Apart,
    Without, Common, Rotate, Transpose, Permutations, Subsets, Tuples, Repeat, Put, PadicRoot, PadicPower, Lex
};

struct Node {
    Op op;
    Num number = 0;          // or the place of a name, or the A-number of Term
    vector<size_t> names = {};  // for Function and Let, the places of what it is a function of
    vector<Node> parts = {};
};

struct Named {
    const char *name;
    Op op;
    size_t least, most;     // arguments
    size_t functions = 0;   // how many of the first ones have to be functions
};

constexpr size_t ANY = 1000;
const Named FUNCTIONS[] = {
    {"if", Op::If, 3, 3}, {"and", Op::And, 1, ANY}, {"or", Op::Or, 1, ANY}, {"not", Op::Not, 1, 1}, {"quo", Op::Quo, 2, 2},
    {"log", Op::Log, 2, 2}, {"abs", Op::Abs, 1, 1}, {"sign", Op::Sign, 1, 1}, {"sqrt", Op::Sqrt, 1, 1}, {"isqrt", Op::Isqrt, 1, 1}, {"issquare", Op::IsSquare, 1, 1},
    {"isprime", Op::IsPrime, 1, 1}, {"gcd", Op::Gcd, 1, ANY}, {"lcm", Op::Lcm, 1, ANY}, {"xor", Op::Xor, 2, 2}, {"bitor", Op::BitOr, 2, 2},
    {"bitand", Op::BitAnd, 2, 2}, {"binomial", Op::Binomial, 2, 2}, {"powmod", Op::PowMod, 3, 3}, {"valuation", Op::Valuation, 2, 2},
    {"divisors", Op::Divisors, 1, 1}, {"factors", Op::Factors, 1, 1}, {"digits", Op::Digits, 2, 2}, {"bits", Op::Bits, 2, 2},
    {"fixeddigits", Op::FixedDigits, 3, 3}, {"negadigits", Op::NegaDigits, 2, 2}, {"mixeddigits", Op::MixedDigits, 2, 2},
    {"balanced", Op::Balanced, 2, 2}, {"zeckendorf", Op::Zeckendorf, 1, 1}, {"value", Op::ValueOf, 2, 2}, {"len", Op::Len, 1, 1},
    {"sum", Op::Sum, 1, 1}, {"product", Op::Product, 1, 1}, {"max", Op::Max, 1, ANY}, {"min", Op::Min, 1, ANY}, {"range", Op::Range, 2, 2},
    {"from", Op::From, 1, 2}, {"map", Op::Map, 2, 3, 1}, {"filter", Op::Filter, 2, 2, 1}, {"take", Op::Take, 2, 2}, {"drop", Op::Drop, 2, 2},
    {"join", Op::Join, 1, ANY}, {"flat", Op::Flat, 1, 1}, {"diff", Op::Diff, 1, 1}, {"totals", Op::Totals, 1, 1},
    {"distinct", Op::Distinct, 1, 1}, {"iterate", Op::Iterate, 2, 2, 1}, {"nest", Op::Nest, 3, 3, 1}, {"while", Op::While, 3, 3, 2},
    {"fold", Op::Fold, 3, 3, 1}, {"folds", Op::Folds, 3, 3, 1}, {"least", Op::Least, 2, 2, 1}, {"at", Op::At, 2, 2}, {"first", Op::First, 1, 1},
    {"last", Op::Last, 1, 1}, {"count", Op::Count, 2, 2}, {"all", Op::All, 2, 2, 1}, {"any", Op::Any, 2, 2, 1}, {"has", Op::Has, 2, 2},
    {"places", Op::Places, 2, 2}, {"reverse", Op::Reverse, 1, 1}, {"sort", Op::Sort, 1, 1}, {"unique", Op::Unique, 1, 1},
    {"runs", Op::Runs, 1, 1}, {"runlengths", Op::RunLengths, 1, 1}, {"tally", Op::Tally, 1, 1}, {"parts", Op::Parts, 3, 3},
    {"blocks", Op::Blocks, 1, 1}, {"matches", Op::Matches, 2, 2}, {"apart", Op::Apart, 2, 2}, {"without", Op::Without, 2, 2},
    {"common", Op::Common, 2, 2}, {"rotate", Op::Rotate, 2, 2}, {"transpose", Op::Transpose, 1, 1},
    {"permutations", Op::Permutations, 1, 1}, {"subsets", Op::Subsets, 1, 1}, {"tuples", Op::Tuples, 2, 2}, {"repeat", Op::Repeat, 2, 2},
    {"put", Op::Put, 3, 3}, {"padicroot", Op::PadicRoot, 5, 5}, {"padicpower", Op::PadicPower, 3, 3}, {"lex", Op::Lex, 3, 3, 1},
};

class Parser {
public:
    explicit Parser(const string &text): text(text) { names.push_back({"n", 0}); }

    Node whole() {
        Node node = comparison();
        if (at < text.size()) wrong();
        return node;
    }
    size_t places = 1;  // that the names need. n has the first one
    bool has_n = false, has_earlier = false;
    vector<int> sequences;

private:
    const string &text;
    size_t at = 0;
    vector<pair<string, size_t>> names;  // and their places. A later one hides an earlier one
    int depth = 0;

    [[noreturn]] void wrong() const { throw runtime_error("can't read the list expression at \"" + text.substr(at, 20) + "\""); }
    bool accept(const string &token) {
        if (text.compare(at, token.size(), token) != 0) return false;
        at += token.size();
        return true;
    }
    void expect(const string &token) {
        if (!accept(token)) wrong();
    }
    string word() {
        const size_t start = at;
        while (at < text.size() && text[at] >= 'a' && text[at] <= 'z') at++;
        return text.substr(start, at - start);
    }

    Node comparison() {
        if (++depth > 200) wrong();
        Node left = sum();
        for (const auto &[token, op, swapped] : {tuple{"<>", Op::Different, false}, {"<=", Op::AtMost, false}, {">=", Op::AtMost, true},
                                                 {"<", Op::Less, false}, {">", Op::Less, true}, {"=", Op::Equal, false}}) {
            if (!accept(token)) continue;
            Node right = sum();
            if (swapped) swap(left, right);
            left = {.op = op, .parts = {std::move(left), std::move(right)}};
            break;
        }
        depth--;
        return left;
    }
    Node sum() {
        Node left = product();
        while (true) {
            if (accept("+")) left = {.op = Op::Plus, .parts = {std::move(left), product()}};
            else if (text.compare(at, 2, "->") != 0 && accept("-")) left = {.op = Op::Minus, .parts = {std::move(left), product()}};
            else return left;
        }
    }
    Node product() {
        if (accept("-")) return {.op = Op::Negative, .parts = {product()}};
        Node left = power();
        while (true) {
            if (accept("*")) left = {.op = Op::Times, .parts = {std::move(left), power()}};
            else if (accept("/")) left = {.op = Op::Divide, .parts = {std::move(left), power()}};
            else if (accept("%")) left = {.op = Op::Remainder, .parts = {std::move(left), power()}};
            else return left;
        }
    }
    Node power() {
        Node base = single();
        while (accept("!")) base = {.op = Op::Factorial, .parts = {std::move(base)}};
        if (accept("^")) return {.op = Op::Power, .parts = {std::move(base), power()}};
        return base;
    }
    vector<Node> arguments(const string &end) {
        vector<Node> found;
        if (accept(end)) return found;
        do found.push_back(comparison());
        while (accept(","));
        expect(end);
        return found;
    }
    Node function_of(const vector<string> &parameters) {
        Node node{.op = Op::Function};
        for (const string &name : parameters) {
            names.emplace_back(name, places);
            node.names.push_back(places++);
        }
        node.parts.push_back(comparison());
        names.resize(names.size() - parameters.size());
        return node;
    }
    Node single() {
        if (at >= text.size()) wrong();
        if (isdigit((unsigned char)text[at])) {
            const size_t start = at;
            while (at < text.size() && isdigit((unsigned char)text[at])) at++;
            return {.op = Op::Number, .number = Num(text.substr(start, at - start))};
        }
        if (accept("[")) return {.op = Op::List, .parts = arguments("]")};
        if (text[at] == '(') {
            const size_t start = at++;
            if (const string first = word(); !first.empty() && accept(",")) {  // (x,y)->
                const string second = word();
                if (!second.empty() && accept(")->")) return function_of({first, second});
            }
            at = start + 1;
            Node node = comparison();
            expect(")");
            return node;
        }
        if (accept("A")) {
            if (text.size() < at + 7 || text[at + 6] != '(') wrong();
            const int id = stoi(text.substr(at, 6));
            at += 7;
            sequences.push_back(id);
            vector<Node> parts = arguments(")");
            if (parts.size() != 1) wrong();
            return {.op = Op::Term, .number = id, .parts = std::move(parts)};
        }
        const size_t start = at;
        const string name = word();
        if (name.empty()) wrong();
        if (accept("->")) return function_of({name});
        if (accept("(")) return call(name);
        for (size_t i = names.size(); i-- > 0;)
            if (names[i].first == name) {
                has_n = has_n || i == 0;
                return {.op = Op::Name, .number = (ll)names[i].second};
            }
        at = start;
        wrong();
    }
    Node call(const string &name) {
        if (name == "let") {  // let(x,value,y)
            const string letter = word();
            if (letter.empty()) wrong();
            expect(",");
            Node value = comparison();
            expect(",");
            Node node = function_of({letter});
            expect(")");
            node.op = Op::Let;
            node.parts.insert(node.parts.begin(), std::move(value));
            return node;
        }
        Node node{.op = Op::Earlier, .parts = arguments(")")};
        if (name == "a") {
            if (node.parts.size() != 1) wrong();
            has_earlier = true;
            return node;
        }
        for (const Named &function : FUNCTIONS) {
            if (name != function.name) continue;
            node.op = function.op;
            const size_t count = node.parts.size();
            if (count < function.least || count > function.most) wrong();
            for (size_t i = 0; i < count; i++) {
                const bool is_function = node.parts[i].op == Op::Function, can_be = i == 0 && (node.op == Op::Count || node.op == Op::Places);
                const bool has_to_be = node.op == Op::MixedDigits ? i == 1 : i < function.functions;
                if (is_function != has_to_be && !(is_function && can_be)) wrong();
                const size_t two = node.op == Op::Fold || node.op == Op::Folds || (node.op == Op::Map && count == 3) ? 2 : 1;
                if (is_function && node.parts[i].names.size() != two) wrong();
            }
            return node;
        }
        wrong();
    }
};

struct Program {
    string text;
    Node root;
    size_t places;
    bool has_n, has_earlier;
    vector<int> sequences;
};

// ---- calculating ----

class Evaluator {
public:
    Evaluator(const Program &program, ll offset, const FindSequence &find, Limits &limits)
        : limits(limits), offset(offset), others(find), names(program.places) {}

    Value value_for(const Node &root, ll n, const vector<Num> *earlier_terms = nullptr) {
        names[0] = Value(n);
        earlier = earlier_terms;
        return eval(root);
    }
    Value eval(const Node &node);
    Value call(const Node &function, Value x) {
        names[function.names[0]] = std::move(x);
        return eval(function.parts[0]);
    }
    Value call(const Node &function, Value x, Value y) {
        names[function.names[0]] = std::move(x);
        names[function.names[1]] = std::move(y);
        return eval(function.parts[0]);
    }
    bool is_true(const Value &value) const {
        if (!value.is_number()) fail("a list isn't a condition");
        return !value.number.is_zero();
    }
    bool holds(const Node &function, const Value &x) { return is_true(call(function, x)); }
    // For count and places, which take a function or a value
    bool fits(const Node &node, const Value &wanted, const Value &x) { return node.op == Op::Function ? holds(node, x) : wanted == x; }

    Limits &limits;

private:
    ll offset;
    OtherTerms others;
    vector<Value> names;
    const vector<Num> *earlier = nullptr;

    Num number(const Node &node) {
        Value value = eval(node);
        if (!value.is_number()) fail("a list where a number has to be");
        return std::move(value.number);
    }
    ll small(const Node &node) {
        const Num value = number(node);
        if (!value.is_small()) fail("a number is too large for its place");
        return value.small();
    }
    ll base(const Node &node) {
        const ll value = small(node);
        if (value < 2 || value > 2000000000) fail("there is no such base");
        return value;
    }
    Value list(const Node &node) {  // never a stream
        Value value = eval(node);
        if (value.is_number()) fail("a number where a list has to be");
        if (value.stream) {
            Items all;
            for (Value item; value.stream->next(item);) {
                limits.tick(4);
                all.push_back(item);
                check_memory((ll)all.size());
            }
            return all;
        }
        return value;
    }
    vector<Num> numbers(const Node &node) {  // all in it, also in the lists in it
        vector<Num> found;
        const Value value = eval(node);
        if (value.is_number()) return {value.number};
        if (value.stream) fail("a list without an end");
        collect(value, found);
        return found;
    }
    void collect(const Value &value, vector<Num> &found) {
        limits.tick();
        if (value.stream) fail("a list without an end in another one");
        if (value.is_number()) found.push_back(value.number);
        else
            for (const Value &item : *value.items) collect(item, found);
    }
    vector<Num> all_numbers(const Node &node) {  // of all arguments
        vector<Num> found;
        for (const Node &part : node.parts)
            for (Num &x : numbers(part)) found.push_back(std::move(x));
        return found;
    }

    Num arithmetic(Op op, const Num &x, const Num &y);
    Value each(Op op, const Value &x, const Value &y);
    Value each(Op op, const Value &x);
    Num of_one(Op op, const Num &x);
    Value on_list(const Node &node);
    Value on_stream(const Node &node, shared_ptr<Stream> source);
    Value search(const Node &node);
    Value sets_of(const Node &node);
    Items digits(Num x, ll base);
    Value other_digits(const Node &node);
    Num read_digits(const Items &list, const Num &base);
};

Value numbers_to_list(const vector<Num> &numbers) { return Items(numbers.begin(), numbers.end()); }

Items Evaluator::digits(Num x, ll base) {  // none for 0
    Items found;
    if (x.sign() < 0) x = -x;
    if (x.is_small()) {
        for (ll rest = x.small(); rest; rest /= base) found.push_back(rest % base);
        limits.tick((ll)found.size() + 1);
    }
    else if (base == 10) {
        const string text = x.to_string();
        limits.tick((ll)text.size());
        found.reserve(text.size());
        for (char c : text) found.push_back((ll)(c - '0'));
        return found;
    }
    else {
        const vector<ll> all = to_base(x.to_big(), base, limits);
        found.assign(all.begin(), all.end());
        while (!found.empty() && found.back().number.is_zero()) found.pop_back();
    }
    reverse(found.begin(), found.end());
    return found;
}

Num Evaluator::read_digits(const Items &list, const Num &base) {
    limits.tick((ll)list.size());
    bool usual = base.is_small() && base > Num(1) && base <= Num(1000000000);
    for (const Value &digit : list) {
        if (!digit.is_number()) fail("a list as a digit");
        usual = usual && digit.number.sign() >= 0 && digit.number < base;
    }
    if (usual && list.size() > 20) {
        vector<ll> digits;
        digits.reserve(list.size());
        for (size_t i = list.size(); i-- > 0;) digits.push_back(list[i].number.small());
        limits.check_digits((double)list.size() * log10((double)base.small()));
        return from_base(digits, base.small(), limits);
    }
    Num result = 0;
    for (const Value &digit : list) {
        limits.tick(result.limbs() * base.limbs());
        result = result * base + digit.number;
        if (!result.is_small()) limits.check_digits((double)result.digits());
    }
    return result;
}

Num remainder_of(const Num &x, const Num &m) {  // in [0, m)
    if (m.sign() <= 0) fail("the remainder of a division by a number below 1");
    const Num rest = x % m;
    return rest.sign() < 0 ? rest + m : rest;
}

Num floor_of(const Num &x, const Num &y) {
    if (y.is_zero()) fail("a division by 0");
    const Num result = x / y;
    return (x.sign() < 0) != (y.sign() < 0) && result * y != x ? result - 1 : result;
}

Num Evaluator::arithmetic(Op op, const Num &x, const Num &y) {
    limits.tick(x.limbs() + y.limbs());
    switch (op) {
        case Op::Plus: return x + y;
        case Op::Minus: return x - y;
        case Op::Times:
            if (x.is_small() || y.is_small()) return x * y;
            return big_mul(x.large(), y.large(), limits);
        case Op::Divide: {
            if (y.is_zero()) fail("a division by 0");
            if (!y.is_small()) tick_division(x.to_big(), y.to_big(), limits);
            if (!(x % y).is_zero()) fail("a division that isn't exact");
            return x / y;
        }
        case Op::Remainder:
            if (!y.is_small()) tick_division(x.to_big(), y.to_big(), limits);
            return remainder_of(x, y);
        case Op::Quo:
            if (!y.is_small()) tick_division(x.to_big(), y.to_big(), limits);
            return floor_of(x, y);
        case Op::Power: {
            if (y.sign() < 0 || !y.is_small()) fail("a power with such an exponent");
            ll result;
            if (x.is_small() && small_power(x.small(), y.small(), result)) return result;
            return big_pow(x.to_big(), y.small(), limits);
        }
        case Op::Less: return x < y;
        case Op::AtMost: return x <= y;
        case Op::Xor:
        case Op::BitOr:
        case Op::BitAnd:
            if (x.is_small() && y.is_small())
                return op == Op::Xor ? x.small() ^ y.small() : op == Op::BitOr ? x.small() | y.small() : x.small() & y.small();
            return bitwise(x.to_big(), y.to_big(), op == Op::Xor ? BitOp::Xor : op == Op::BitOr ? BitOp::Or : BitOp::And, limits);
        default: throw EvalError(Failure::Internal, "not an operation on two numbers");
    }
}

Value Evaluator::each(Op op, const Value &x, const Value &y) {
    if (x.stream || y.stream) fail("arithmetic with a list without an end");
    if (x.is_number() && y.is_number()) return arithmetic(op, x.number, y.number);
    if (x.items && y.items && x.items->size() != y.items->size()) fail("arithmetic with two lists of different lengths");
    Items found;
    const size_t size = (x.items ? x : y).items->size();
    found.reserve(size);
    for (size_t i = 0; i < size; i++) found.push_back(each(op, x.items ? (*x.items)[i] : x, y.items ? (*y.items)[i] : y));
    return found;
}

Num Evaluator::of_one(Op op, const Num &x) {
    limits.tick(x.limbs());
    switch (op) {
        case Op::Negative: return -x;
        case Op::Abs: return x.abs();
        case Op::Sign: return x.sign();
        case Op::Not: return x.is_zero();
        case Op::Factorial:
            if (x.sign() < 0) fail("the factorial of a negative number");
            return factorial(x, limits);
        case Op::Sqrt:
        case Op::Isqrt:
        case Op::IsSquare: {
            if (x.sign() < 0) {
                if (op != Op::IsSquare) fail("the root of a negative number");
                return 0;
            }
            const Num root = x.is_small() && x.small() < 9000000000000000000 ? Num(isqrt(x.small())) : Num(big_root(x.to_big(), 2, limits));
            if (op == Op::Isqrt) return root;
            const bool is_exact = root * root == x;
            if (op == Op::IsSquare) return is_exact;
            if (!is_exact) fail("a root that isn't a whole number");
            return root;
        }
        case Op::IsPrime:
            if (x.is_small()) {
                limits.tick(20);
                return x.small() > 1 && is_prime(x.small());
            }
            return x.sign() > 0 && is_certainly_prime(x, limits);
        default: throw EvalError(Failure::Internal, "not an operation on a number");
    }
}

Value Evaluator::each(Op op, const Value &x) {
    if (x.stream) fail("arithmetic with a list without an end");
    if (x.is_number()) return of_one(op, x.number);
    Items found;
    found.reserve(x.items->size());
    for (const Value &item : *x.items) found.push_back(each(op, item));
    return found;
}

// The kinds of digits that aren't those in a usual base
Value Evaluator::other_digits(const Node &node) {
    Num x = number(node.parts[0]);
    Items found;  // the last digit first
    switch (node.op) {
        case Op::FixedDigits: {
            const ll b = base(node.parts[1]), count = small(node.parts[2]);
            if (count < 0) fail("a negative number of digits");
            Items all = digits(x, b);
            limits.tick(count);
            if ((ll)all.size() >= count) return Items(all.end() - count, all.end());
            limits.check_digits((double)count);
            all.insert(all.begin(), (size_t)count - all.size(), Value(0LL));
            return all;
        }
        case Op::NegaDigits: {
            const ll b = base(node.parts[1]);
            while (!x.is_zero()) {
                limits.tick(x.limbs());
                const Num digit = remainder_of(x, b);
                found.push_back(digit);
                x = -((x - digit) / b);
            }
            break;
        }
        case Op::Balanced: {
            const ll b = base(node.parts[1]);
            if (b % 2 == 0) fail("a balanced base has to be odd");
            while (!x.is_zero()) {
                limits.tick(x.limbs());
                Num digit = remainder_of(x, b);
                if (digit > Num(b / 2)) digit = digit - b;
                found.push_back(digit);
                x = (x - digit) / b;
            }
            break;
        }
        case Op::MixedDigits: {
            if (x.sign() < 0) fail("the digits of a negative number");
            for (ll i = 1; !x.is_zero(); i++) {
                limits.tick(x.limbs());
                const Value radix = call(node.parts[1], i);
                if (!radix.is_number() || radix.number < Num(2)) fail("there is no such base");
                found.push_back(x % radix.number);
                x = x / radix.number;
            }
            break;
        }
        default: {  // Zeckendorf
            if (x.sign() < 0) fail("the digits of a negative number");
            vector<Num> fibonacci{1, 2};
            while (fibonacci.back() <= x) {
                limits.tick(x.limbs());
                fibonacci.push_back(fibonacci[fibonacci.size() - 2] + fibonacci.back());
            }
            for (size_t i = fibonacci.size(); i-- > 0;) {
                const bool is_in = fibonacci[i] <= x;
                if (is_in) x = x - fibonacci[i];
                if (is_in || !found.empty()) found.push_back((ll)is_in);
            }
            return found;
        }
    }
    reverse(found.begin(), found.end());
    return found;
}

// ---- lists without an end ----

class Steps : public Stream {  // the next item comes from a function
public:
    explicit Steps(function<bool(Value &)> step): step(std::move(step)) {}
    bool next(Value &item) override { return step(item); }

private:
    function<bool(Value &)> step;
};

Value stream(function<bool(Value &)> step) { return Value(shared_ptr<Stream>(make_shared<Steps>(std::move(step)))); }

shared_ptr<Stream> as_stream(const Value &value) {
    if (value.stream) return value.stream;
    if (!value.items) fail("a number where a list has to be");
    return make_shared<Steps>([list = value.items, i = size_t{0}](Value &item) mutable {
        if (i == list->size()) return false;
        item = (*list)[i++];
        return true;
    });
}

Value Evaluator::on_stream(const Node &node, shared_ptr<Stream> source) {
    Limits *limits = &this->limits;
    switch (node.op) {
        case Op::Map:
            if (node.parts.size() == 3) {
                shared_ptr<Stream> second = as_stream(eval(node.parts[2]));
                return stream([=, this, &node](Value &item) {
                    Value x, y;
                    if (!source->next(x) || !second->next(y)) return false;
                    item = call(node.parts[0], x, y);
                    return true;
                });
            }
            return stream([=, this, &node](Value &item) {
                Value x;
                if (!source->next(x)) return false;
                item = call(node.parts[0], std::move(x));
                return true;
            });
        case Op::Filter:
            return stream([=, this, &node](Value &item) {
                while (source->next(item)) {
                    limits->tick();
                    if (holds(node.parts[0], item)) return true;
                }
                return false;
            });
        case Op::Places: {
            const Value wanted = node.parts[0].op == Op::Function ? Value() : eval(node.parts[0]);
            return stream([=, this, &node, i = 0LL](Value &item) mutable {
                while (source->next(item)) {
                    limits->tick();
                    i++;
                    if (!fits(node.parts[0], wanted, item)) continue;
                    item = Value(i);
                    return true;
                }
                return false;
            });
        }
        case Op::Take: {
            const ll count = small(node.parts[1]);
            if (count < 0) fail("the last ones of a list without an end");
            Items found;  // this one has an end, so that everything works with it
            for (Value item; (ll)found.size() < count && source->next(item);) {
                limits->tick();
                found.push_back(std::move(item));
                check_memory((ll)found.size());
            }
            return found;
        }
        case Op::Drop: {
            const ll count = small(node.parts[1]);
            if (count < 0) fail("the last ones of a list without an end");
            return stream([=, left = count](Value &item) mutable {
                for (; left > 0; left--) {
                    limits->tick();
                    if (!source->next(item)) return false;
                }
                return source->next(item);
            });
        }
        case Op::Flat: {
            return stream([=, waiting = vector<Value>()](Value &item) mutable {
                while (true) {
                    limits->tick();
                    if (waiting.empty()) {
                        Value next;
                        if (!source->next(next)) return false;
                        waiting.push_back(std::move(next));
                    }
                    Value top = std::move(waiting.back());
                    waiting.pop_back();
                    if (top.is_number()) {
                        item = std::move(top);
                        return true;
                    }
                    if (top.stream) fail("a list without an end in another one");
                    for (size_t i = top.items->size(); i-- > 0;) waiting.push_back((*top.items)[i]);
                }
            });
        }
        case Op::Diff:
            return stream([=, this, last = Value(), started = false](Value &item) mutable {
                if (!started && !source->next(last)) return false;
                started = true;
                Value x;
                if (!source->next(x)) return false;
                item = each(Op::Minus, x, last);
                last = std::move(x);
                return true;
            });
        case Op::Totals:
            return stream([=, this, total = Value(0LL), started = false](Value &item) mutable {
                Value x;
                if (!source->next(x)) return false;
                total = started ? each(Op::Plus, total, x) : x;
                started = true;
                item = total;
                return true;
            });
        case Op::Folds: {
            return stream([=, this, &node, now = eval(node.parts[1]), started = false](Value &item) mutable {
                if (started) {
                    Value x;
                    if (!source->next(x)) return false;
                    now = call(node.parts[0], now, std::move(x));
                }
                started = true;
                item = now;
                return true;
            });
        }
        case Op::Distinct:
            return stream([=, seen = map<Value, bool>()](Value &item) mutable {
                while (source->next(item)) {
                    limits->tick(5);
                    if (seen.emplace(item, true).second) return true;
                }
                return false;
            });
        case Op::Runs:
            return stream([=, next = Value(), has_next = false, started = false](Value &item) mutable {
                if (!started) has_next = source->next(next), started = true;
                if (!has_next) return false;
                Items run{next};
                while ((has_next = source->next(next)) && next == run[0]) limits->tick(2), run.push_back(next);
                item = Value(std::move(run));
                return true;
            });
        default: fail("this doesn't work with a list without an end");
    }
}

// ---- what goes on until something happens ----

Value Evaluator::search(const Node &node) {
    const Node &function = node.parts[0];
    switch (node.op) {
        case Op::Least:
            for (Num k = number(node.parts[1]);; k = k + 1) {
                limits.tick();
                if (holds(function, k)) return k;
            }
        case Op::Nest: {
            Value x = eval(node.parts[1]);
            for (ll count = small(node.parts[2]); count > 0; count--) {
                limits.tick();
                x = call(function, std::move(x));
            }
            return x;
        }
        case Op::While: {
            Value x = eval(node.parts[2]);
            while (holds(function, x)) {
                limits.tick();
                x = call(node.parts[1], std::move(x));
            }
            return x;
        }
        default: {  // Iterate
            return stream([this, &function, x = eval(node.parts[1]), started = false](Value &item) mutable {
                limits.tick();
                if (started) x = call(function, std::move(x));
                started = true;
                item = x;
                return true;
            });
        }
    }
}

// ---- lists ----

Value Evaluator::sets_of(const Node &node) {
    const Value source = list(node.parts[0]);
    const Items &items = *source.items;
    const ll size = (ll)items.size();
    Items found;
    if (node.op == Op::Permutations) {  // each once, also if some elements are equal
        Items next = items;
        sort(next.begin(), next.end());
        do {
            limits.tick(4 * size + 4);
            found.push_back(next);
        } while (next_permutation(next.begin(), next.end()));
    }
    else if (node.op == Op::Subsets) {
        if (size > 24) fail("too many subsets");
        for (ll set = 0; set < 1LL << size; set++) {
            limits.tick(size + 4);
            Items chosen;
            for (ll i = 0; i < size; i++)
                if (set >> i & 1) chosen.push_back(items[(size_t)i]);
            found.push_back(std::move(chosen));
        }
    }
    else {
        const ll length = small(node.parts[1]);
        if (length < 0) fail("a negative length");
        found.push_back(Items{});
        for (ll i = 0; i < length; i++) {
            Items longer;
            for (const Value &tuple : found)
                for (const Value &item : items) {
                    limits.tick(i + 4);
                    Items next = *tuple.items;
                    next.push_back(item);
                    longer.push_back(std::move(next));
                }
            found = std::move(longer);
        }
    }
    return found;
}

ll count_matches(const Items &list, const Items &pattern, bool can_overlap, Limits &limits) {
    if (pattern.empty()) fail("an empty block is everywhere");
    ll count = 0;
    for (size_t i = 0; i + pattern.size() <= list.size();) {
        limits.tick(2);
        const bool is_here = equal(pattern.begin(), pattern.end(), list.begin() + (ll)i);
        count += is_here;
        i += is_here && !can_overlap ? pattern.size() : 1;
    }
    return count;
}

// The functions of a list where the first argument is that list, and is there already
Value Evaluator::on_list(const Node &node) {
    const Op op = node.op;
    const bool function_first = op == Op::Map || op == Op::Filter || op == Op::Count || op == Op::Places || op == Op::All || op == Op::Any;
    const size_t place = function_first ? 1 : op == Op::Fold || op == Op::Folds ? 2 : 0;
    Value source = eval(node.parts[place]);
    if (source.stream && op != Op::At && op != Op::First && op != Op::Fold && op != Op::Any && op != Op::All && op != Op::Count) return on_stream(node, source.stream);
    if (source.is_number()) fail("a number where a list has to be");
    if (source.stream) {
        if (op == Op::At || op == Op::First) {
            const ll index = op == Op::First ? 1 : small(node.parts[1]);
            if (index < 1) fail("there is no such place in a list");
            Value item;
            for (ll i = 0; i < index; i++) {
                limits.tick();
                if (!source.stream->next(item)) fail("the list is too short");
            }
            return item;
        }
        Items all;
        for (Value item; source.stream->next(item);) limits.tick(4), all.push_back(item);
        source = Value(std::move(all));
    }
    const Items &items = *source.items;
    const ll size = (ll)items.size();
    limits.tick(size + 1);
    Items found;
    switch (op) {
        case Op::Len: return size;
        case Op::Sum: {
            Value total = items.empty() ? Value(0LL) : items[0];
            for (ll i = 1; i < size; i++) total = each(Op::Plus, total, items[(size_t)i]);
            return total;
        }
        case Op::Product: {
            Value total = items.empty() ? Value(1LL) : items[0];
            for (ll i = 1; i < size; i++) total = each(Op::Times, total, items[(size_t)i]);
            return total;
        }
        case Op::Map:
            found.reserve(items.size());
            if (node.parts.size() == 3) {
                const Value second = list(node.parts[2]);
                if (second.items->size() != items.size()) fail("two lists of different lengths");
                for (size_t i = 0; i < items.size(); i++) found.push_back(call(node.parts[0], items[i], (*second.items)[i]));
                return found;
            }
            for (const Value &item : items) found.push_back(call(node.parts[0], item));
            return found;
        case Op::Filter:
            for (const Value &item : items)
                if (holds(node.parts[0], item)) found.push_back(item);
            return found;
        case Op::All:
        case Op::Any:
            for (const Value &item : items)
                if (holds(node.parts[0], item) == (op == Op::Any)) return (ll)(op == Op::Any);
            return (ll)(op == Op::All);
        case Op::Count:
        case Op::Places: {
            const Value wanted = node.parts[0].op == Op::Function ? Value() : eval(node.parts[0]);
            for (size_t i = 0; i < items.size(); i++)
                if (fits(node.parts[0], wanted, items[i])) found.push_back((ll)i + 1);
            return op == Op::Count ? Value((ll)found.size()) : Value(std::move(found));
        }
        case Op::Has: {
            const Value wanted = eval(node.parts[1]);
            return (ll)(find(items.begin(), items.end(), wanted) != items.end());
        }
        case Op::Fold: {
            Value x = eval(node.parts[1]);
            for (const Value &item : items) x = call(node.parts[0], std::move(x), item);
            return x;
        }
        case Op::Take:
        case Op::Drop: {
            const ll count = small(node.parts[1]), kept = op == Op::Take ? count : count >= 0 ? count - size : size + count;
            // kept > 0: so many from the start. kept < 0: so many from the end
            if (abs(count) > size) fail("the list is too short");
            if (count == 0) return op == Op::Take ? Value(Items{}) : source;
            return kept >= 0 ? Items(items.begin(), items.begin() + kept) : Items(items.end() + kept, items.end());
        }
        case Op::At:
        case Op::First:
        case Op::Last: {
            const ll index = op == Op::First ? 1 : op == Op::Last ? -1 : small(node.parts[1]);
            if (index == 0 || abs(index) > size) fail("there is no such place in a list");
            return items[(size_t)(index > 0 ? index - 1 : size + index)];
        }
        case Op::Put: {
            const ll index = small(node.parts[1]);
            if (index == 0 || abs(index) > size) fail("there is no such place in a list");
            found = items;
            found[(size_t)(index > 0 ? index - 1 : size + index)] = eval(node.parts[2]);
            return found;
        }
        case Op::Flat: {
            vector<Num> all;
            collect(source, all);
            return numbers_to_list(all);
        }
        case Op::Diff:
            for (ll i = 1; i < size; i++) found.push_back(each(Op::Minus, items[(size_t)i], items[(size_t)i - 1]));
            return found;
        case Op::Totals:
            for (const Value &item : items) found.push_back(found.empty() ? item : each(Op::Plus, found.back(), item));
            return found;
        case Op::Folds:
            found.push_back(eval(node.parts[1]));
            for (const Value &item : items) found.push_back(call(node.parts[0], found.back(), item));
            return found;
        case Op::Reverse: return Items(items.rbegin(), items.rend());
        case Op::Sort:
        case Op::Unique:
            limits.tick(size * 4);
            found = items;
            sort(found.begin(), found.end());
            if (op == Op::Unique) found.erase(unique(found.begin(), found.end()), found.end());
            return found;
        case Op::Distinct:
        case Op::Tally: {
            map<Value, size_t> places;
            vector<ll> counts;
            for (const Value &item : items) {
                limits.tick(5);
                const auto [where, is_new] = places.emplace(item, found.size());
                if (is_new) found.push_back(item), counts.push_back(0);
                counts[where->second]++;
            }
            if (op == Op::Tally)
                for (size_t i = 0; i < found.size(); i++) found[i] = Items{found[i], counts[i]};
            return found;
        }
        case Op::Runs:
        case Op::RunLengths:
            for (size_t i = 0, end; i < items.size(); i = end) {
                for (end = i + 1; end < items.size() && items[end] == items[i];) end++;
                found.push_back(op == Op::Runs ? Value(Items(items.begin() + (ll)i, items.begin() + (ll)end)) : Value((ll)(end - i)));
            }
            return found;
        case Op::Parts: {
            const ll length = small(node.parts[1]), step = small(node.parts[2]);
            if (length < 1 || step < 1) fail("parts without a length");
            for (ll i = 0; i + length <= size; i += step) {
                limits.tick(length);
                found.push_back(Items(items.begin() + i, items.begin() + i + length));
            }
            return found;
        }
        case Op::Blocks:
            for (ll i = 0; i < size; i++)
                for (ll end = i + 1; end <= size; end++) {
                    limits.tick(end - i + 2);
                    found.push_back(Items(items.begin() + i, items.begin() + end));
                }
            return found;
        case Op::Matches:
        case Op::Apart: {
            const Value pattern = list(node.parts[1]);
            return count_matches(items, *pattern.items, op == Op::Matches, limits);
        }
        case Op::Without:
        case Op::Common: {
            const Value other = list(node.parts[1]);
            Items sorted = *other.items;
            sort(sorted.begin(), sorted.end());
            found = items;
            sort(found.begin(), found.end());
            limits.tick(4 * (size + (ll)sorted.size()));
            found.erase(unique(found.begin(), found.end()), found.end());
            erase_if(found, [&](const Value &item) { return binary_search(sorted.begin(), sorted.end(), item) == (op == Op::Without); });
            return found;
        }
        case Op::Rotate: {
            found = items;
            if (size > 0) rotate(found.begin(), found.begin() + (small(node.parts[1]) % size + size) % size, found.end());
            return found;
        }
        case Op::Transpose: {
            vector<Items> columns;
            for (const Value &row : items) {
                if (!row.items || (!columns.empty() && row.items->size() != columns.size())) fail("rows of different lengths");
                columns.resize(row.items->size());
                limits.tick((ll)columns.size());
                for (size_t i = 0; i < columns.size(); i++) columns[i].push_back((*row.items)[i]);
            }
            return Items(columns.begin(), columns.end());
        }
        default: throw EvalError(Failure::Internal, "not a function of a list");
    }
}

Value Evaluator::eval(const Node &node) {
    limits.tick(8);  // about as long as so many other steps
    const vector<Node> &parts = node.parts;
    switch (node.op) {
        case Op::Number: return node.number;
        case Op::Name: return names[(size_t)node.number.small()];
        case Op::Function: throw EvalError(Failure::Internal, "a function without its argument");
        case Op::List: {
            Items items;
            items.reserve(parts.size());
            for (const Node &part : parts) items.push_back(eval(part));
            return items;
        }
        case Op::Term: {
            const Value index = eval(parts[0]);
            const auto term = [&](const Num &i) {
                if (!i.is_small()) fail("a term of another sequence that is too far away");
                return others.at((int)node.number.small(), i.small(), limits);
            };
            if (index.is_number()) return term(index.number);
            if (index.stream) fail("arithmetic with a list without an end");
            Items found;
            for (const Value &item : *index.items) {
                if (!item.is_number()) fail("a list as the place of a term");
                found.push_back(term(item.number));
            }
            return found;
        }
        case Op::Earlier: {
            const ll index = small(parts[0]) - offset;
            if (!earlier || index < 0 || index >= (ll)earlier->size()) fail("a term that isn't an earlier one");
            return (*earlier)[(size_t)index];
        }
        case Op::Let: names[node.names[0]] = eval(parts[0]); return eval(parts[1]);
        case Op::If: return eval(parts[is_true(eval(parts[0])) ? 1 : 2]);
        case Op::And:
        case Op::Or:
            for (const Node &part : parts)
                if (is_true(eval(part)) == (node.op == Op::Or)) return (ll)(node.op == Op::Or);
            return (ll)(node.op == Op::And);
        case Op::Plus: case Op::Minus: case Op::Times: case Op::Divide: case Op::Remainder: case Op::Power: case Op::Less: case Op::AtMost:
        case Op::Quo: case Op::Xor: case Op::BitOr: case Op::BitAnd: {
            const Value x = eval(parts[0]);
            return each(node.op, x, eval(parts[1]));
        }
        case Op::Equal:
        case Op::Different: {
            const Value x = eval(parts[0]);
            return (ll)((compare(x, eval(parts[1])) == 0) == (node.op == Op::Equal));
        }
        case Op::Negative: case Op::Factorial: case Op::Not: case Op::Abs: case Op::Sign: case Op::Sqrt: case Op::Isqrt: case Op::IsSquare: case Op::IsPrime:
            return each(node.op, eval(parts[0]));
        case Op::Log: {
            const Num b = number(parts[0]), x = number(parts[1]);
            if (b < Num(2) || x.sign() <= 0) fail("there is no such logarithm");
            if (!x.is_small()) return big_log(x.large(), b.to_big(), limits);
            ll exponent = 0;
            for (Num rest = x / b; !rest.is_zero(); rest = rest / b) exponent++;
            return exponent;
        }
        case Op::Gcd:
        case Op::Lcm: {
            BigInt result = node.op == Op::Gcd ? 0 : 1;
            for (const Num &x : all_numbers(node)) {
                if (node.op == Op::Gcd) result = big_gcd(result, x.to_big(), limits);
                else if (x.is_zero()) return 0LL;
                else result = big_mul(result / big_gcd(result, x.to_big(), limits), x.abs().to_big(), limits);
            }
            return Num(result);
        }
        case Op::Max:
        case Op::Min: {
            const vector<Num> all = all_numbers(node);
            if (all.empty()) fail("the largest of no numbers");
            return node.op == Op::Max ? *max_element(all.begin(), all.end()) : *min_element(all.begin(), all.end());
        }
        case Op::Binomial: {
            const Num n = number(parts[0]), k = number(parts[1]);
            if (n.sign() < 0) fail("a binomial coefficient of a negative number");
            if (k.sign() < 0 || k > n) return 0LL;
            const Num least = min(k, n - k);
            if (!least.is_small()) fail("a binomial coefficient that is too large");
            return Num(binomial(n.to_big(), least.small(), limits));
        }
        case Op::PowMod: {
            Num x = number(parts[0]), exponent = number(parts[1]);
            const Num m = number(parts[2]);
            if (exponent.sign() < 0) fail("a negative exponent");
            x = remainder_of(x, m);
            Num result = remainder_of(1, m);
            for (; !exponent.is_zero(); exponent = exponent / 2) {
                if (exponent.is_odd()) result = arithmetic(Op::Remainder, arithmetic(Op::Times, result, x), m);
                x = arithmetic(Op::Remainder, arithmetic(Op::Times, x, x), m);
            }
            return result;
        }
        case Op::Valuation: {
            const Num x = number(parts[0]), m = number(parts[1]);
            if (x.is_zero() || m < Num(2)) fail("there is no such valuation");
            BigInt rest = x.to_big();
            return remove_factor(rest, m.to_big(), limits);
        }
        case Op::Divisors:
        case Op::Factors: {
            const ll x = small(parts[0]);
            if (x < 1) fail("the factors of a number below 1");
            Items found;
            if (node.op == Op::Factors) {
                for (const Factor &factor : factorize(x, limits)) found.push_back(Items{factor.prime, (ll)factor.exponent});
                return found;
            }
            vector<ll> divisors{1};
            for (const Factor &factor : factorize(x, limits)) {
                const size_t count = divisors.size() * (size_t)factor.exponent;
                for (size_t i = 0, before = divisors.size(); i < count; i++) divisors.push_back(divisors[divisors.size() - before] * factor.prime);
            }
            limits.tick(4 * (ll)divisors.size());
            sort(divisors.begin(), divisors.end());
            return Items(divisors.begin(), divisors.end());
        }
        case Op::Digits:
        case Op::Bits: {
            const Value x = eval(parts[0]);
            const ll b = base(parts[1]);
            const auto of = [&](const Num &number) {
                Items found = digits(number, b);
                if (found.empty() && node.op == Op::Digits) found.push_back(0LL);
                return found;
            };
            if (x.is_number()) return of(x.number);
            if (x.stream) fail("the digits of a list without an end");
            Items found;
            for (const Value &item : *x.items) {
                if (!item.is_number()) fail("the digits of a list");
                found.push_back(of(item.number));
            }
            return found;
        }
        case Op::FixedDigits: case Op::NegaDigits: case Op::MixedDigits: case Op::Balanced: case Op::Zeckendorf: return other_digits(node);
        case Op::ValueOf: {
            const Value digits = list(parts[0]);
            return read_digits(*digits.items, number(parts[1]));
        }
        case Op::Range: {
            const Num start = number(parts[0]), end = number(parts[1]);
            if (end < start) return Items{};
            const Num size = end - start + 1;
            if (!size.is_small() || size.small() > 1000000)  // one that long is only for searching in it
                return stream([=, next = start](Value &item) mutable {
                    if (next > end) return false;
                    item = next;
                    next = next + 1;
                    return true;
                });
            limits.tick(size.small() * 2);
            Items found;
            found.reserve((size_t)size.small());
            for (Num i = start; i <= end; i = i + 1) found.push_back(i);
            return found;
        }
        case Op::From:
            return stream([next = number(parts[0]), step = parts.size() == 2 ? number(parts[1]) : Num(1)](Value &item) mutable {
                item = next;
                next = next + step;
                return true;
            });
        case Op::PadicRoot:
        case Op::PadicPower: {
            const bool is_power = node.op == Op::PadicPower;
            const ll b = small(parts[0]), k = small(parts[1]);
            const BigInt p = is_power ? BigInt(0) : number(parts[2]).to_big();
            const BigInt q = is_power ? BigInt(1) : number(parts[3]).to_big();
            const ll d0 = small(parts[is_power ? 2 : 4]);
            if (b < 2 || b > 1000000 || k < 2 || k > 100 || q.is_zero()) fail("invalid p-adic parameters");
            const bool two_adic_sqrt = !is_power && b == 2 && k == 2 && (q % BigInt(2)).to_ll() != 0 && (p % BigInt(2)).to_ll() != 0;
            if (two_adic_sqrt) {
                if (d0 != 1 && d0 != 3) fail("2-adic sqrt needs seed 1 or 3 mod 4");
                BigInt f0 = big_mod_pos(q * BigInt(d0 * d0) - p, BigInt(8));
                if (!f0.is_zero()) fail("not a 2-adic square root");
                ll u0 = mod_inv_small((q % BigInt(4)).to_ll() * d0, 4);
                if (u0 < 0) fail("not invertible mod 4");
                auto state = make_shared<tuple<BigInt, BigInt, BigInt, size_t, vector<ll>, size_t>>(
                    BigInt(d0), BigInt(u0), BigInt(4), size_t{2}, vector<ll>{d0 & 1, (d0 >> 1) & 1}, size_t{0});
                return stream([this, state, p, q](Value &item) mutable {
                    auto &[x, u, mod, prec, buf, pos] = *state;
                    if (pos == buf.size()) {
                        BigInt mod2 = big_mul(mod, mod, limits);
                        BigInt new_mod = mod2 / BigInt(2);
                        BigInt fx = big_mod_pos(big_mul(q, big_pow_mod(x, 2, mod2, limits), limits) - p, mod2);
                        BigInt half_fx = fx / BigInt(2);
                        BigInt x_new = big_mod_pos(x - big_mul(u, half_fx, limits), new_mod);
                        BigInt diff = (x_new - x) / mod;
                        extract_base_digits(diff, 2, prec - 1, buf, limits);
                        BigInt df = big_mod_pos(big_mul(q, x_new, limits), new_mod);
                        u = big_mod_pos(big_mul(u, big_mod_pos(BigInt(2) - big_mul(df, u, limits), new_mod), limits), new_mod);
                        x = std::move(x_new);
                        mod = std::move(new_mod);
                        prec = 2 * prec - 1;
                    }
                    item = buf[pos++];
                    return true;
                });
            }
            if (is_power && b % 2 == 0 && k % 2 == 1 && d0 % 2 != 0 && d0 >= 0) {
                ll b2 = 1, m = b;
                while (m % 2 == 0) { b2 *= 2; m /= 2; }
                const ll s2 = (d0 % 4 == 1) ? 1 : -1;
                const ll xm0 = d0 % m;
                const ll x0 = ((s2 == 1 ? 1 : b2 - 1) + b2 * ((((xm0 - (s2 == 1 ? 1 : b2 - 1)) % m + m) % m) * mod_inv_small(b2 % m, m) % m)) % b;
                if (m == 1) {
                    auto state = make_shared<pair<ll, size_t>>(s2 == 1 ? 1 : b - 1, size_t{0});
                    return stream([state, s2, b](Value &item) mutable {
                        if (state->second++ == 0) item = s2 == 1 ? 1 : b - 1;
                        else item = s2 == 1 ? 0 : b - 1;
                        return true;
                    });
                }
                BigInt f0 = big_mod_pos(big_pow_mod(BigInt(xm0), k, BigInt(m), limits) - BigInt(xm0), BigInt(m));
                if (!f0.is_zero()) fail("not a root mod odd part of b");
                ll df0 = k * big_pow_mod(BigInt(xm0), k - 1, BigInt(m), limits).to_ll() - 1;
                ll um0 = mod_inv_small(df0, m);
                ll inv20 = mod_inv_small(b2 % m, m);
                if (um0 < 0 || inv20 < 0) fail("derivative not invertible mod odd part of b");
                struct CrtState {
                    BigInt x, xm, um, inv2, mod, mod2, modm;
                    size_t prec, pos;
                    vector<ll> buf;
                };
                auto state = make_shared<CrtState>(CrtState{
                    BigInt(x0), BigInt(xm0), BigInt(um0), BigInt(inv20), BigInt(b), BigInt(b2), BigInt(m),
                    size_t{1}, size_t{0}, vector<ll>{x0}
                });
                return stream([this, state, b, k, s2](Value &item) mutable {
                    if (state->pos == state->buf.size()) {
                        BigInt new_modm = big_mul(state->modm, state->modm, limits);
                        BigInt xk = big_pow_mod(state->xm, k, new_modm, limits);
                        BigInt fx = big_mod_pos(xk - state->xm, new_modm);
                        BigInt xm_new = big_mod_pos(state->xm - big_mul(state->um, fx, limits), new_modm);
                        BigInt xk1 = big_pow_mod(xm_new, k - 1, new_modm, limits);
                        BigInt df = big_mod_pos(big_mul(BigInt(k), xk1, limits) - BigInt(1), new_modm);
                        state->um = big_mod_pos(big_mul(state->um, big_mod_pos(BigInt(2) - big_mul(df, state->um, limits), new_modm), limits), new_modm);
                        BigInt new_mod2 = big_mul(state->mod2, state->mod2, limits);
                        BigInt inv2_sq = big_mod_pos(big_mul(state->inv2, state->inv2, limits), new_modm);
                        state->inv2 = big_mod_pos(big_mul(inv2_sq, big_mod_pos(BigInt(2) - big_mul(new_mod2, inv2_sq, limits), new_modm), limits), new_modm);
                        BigInt x2 = s2 == 1 ? BigInt(1) : new_mod2 - BigInt(1);
                        BigInt t = big_mod_pos(big_mul(xm_new - x2, state->inv2, limits), new_modm);
                        BigInt x_new = x2 + big_mul(new_mod2, t, limits);
                        BigInt diff = (x_new - state->x) / state->mod;
                        extract_base_digits(diff, b, state->prec, state->buf, limits);
                        state->x = std::move(x_new);
                        state->xm = std::move(xm_new);
                        state->mod2 = std::move(new_mod2);
                        state->modm = std::move(new_modm);
                        state->mod = big_mul(state->mod, state->mod, limits);
                        state->prec *= 2;
                    }
                    item = state->buf[state->pos++];
                    return true;
                });
            }
            if (d0 < 0 || d0 >= b) fail("invalid starting p-adic digit");
            BigInt d0k = big_pow_mod(BigInt(d0), k, BigInt(b), limits);
            BigInt f0 = is_power ? big_mod_pos(d0k - BigInt(d0), BigInt(b)) : big_mod_pos(q * d0k - p, BigInt(b));
            if (!f0.is_zero()) fail("not a root mod b");
            BigInt d0k1 = big_pow_mod(BigInt(d0), k - 1, BigInt(b), limits);
            ll df0 = is_power ? (k * d0k1.to_ll() - 1) : ((q % BigInt(b)).to_ll() * (k % b) % b * d0k1.to_ll());
            ll u0 = mod_inv_small(df0, b);
            if (u0 < 0) fail("derivative not invertible mod b");
            auto state = make_shared<tuple<BigInt, BigInt, BigInt, size_t, vector<ll>, size_t>>(
                BigInt(d0), BigInt(u0), BigInt(b), size_t{1}, vector<ll>{d0}, size_t{0});
            return stream([this, state, b, k, p, q, is_power](Value &item) mutable {
                auto &[x, u, mod, prec, buf, pos] = *state;
                if (pos == buf.size()) {
                    BigInt new_mod = big_mul(mod, mod, limits);
                    BigInt xk = big_pow_mod(x, k, new_mod, limits);
                    BigInt fx = is_power ? big_mod_pos(xk - x, new_mod)
                                         : big_mod_pos(big_mul(q, xk, limits) - p, new_mod);
                    BigInt x_new = big_mod_pos(x - big_mul(u, fx, limits), new_mod);
                    BigInt diff = (x_new - x) / mod;
                    extract_base_digits(diff, b, prec, buf, limits);
                    BigInt xk1 = big_pow_mod(x_new, k - 1, new_mod, limits);
                    BigInt df = is_power ? big_mod_pos(big_mul(BigInt(k), xk1, limits) - BigInt(1), new_mod)
                                         : big_mod_pos(big_mul(BigInt(k), big_mul(q, xk1, limits), limits), new_mod);
                    u = big_mod_pos(big_mul(u, big_mod_pos(BigInt(2) - big_mul(df, u, limits), new_mod), limits), new_mod);
                    x = std::move(x_new);
                    mod = std::move(new_mod);
                    prec *= 2;
                }
                item = buf[pos++];
                return true;
            });
        }
        case Op::Lex: {
            const Node *cond = &parts[0];
            const ll start = small(parts[1]);
            const Value init_val = list(parts[2]);
            struct LexState {
                ll start, next_unused, prev, prev2, index;
                vector<ll> init;
                size_t init_pos = 0;
                vector<uint8_t> used_small;
                unordered_set<ll> used_big;
                bool is_used(ll v) const {
                    const ll off = v - start;
                    if (off >= 0 && off < 2000000) return (size_t)off < used_small.size() && used_small[(size_t)off];
                    return used_big.count(v) != 0;
                }
                void mark(ll v) {
                    const ll off = v - start;
                    if (off >= 0 && off < 2000000) {
                        if ((size_t)off >= used_small.size()) used_small.resize(max((size_t)off + 1, used_small.size() * 2 + 64), 0);
                        used_small[(size_t)off] = 1;
                    } else {
                        used_big.insert(v);
                    }
                }
            };
            auto state = make_shared<LexState>(LexState{start, start, 0, 0, 0, {}, 0, {}, {}});
            for (const Value &v : *init_val.items) {
                if (!v.is_number() || !v.number.is_small()) fail("lex initial terms must be small integers");
                const ll x = v.number.small();
                state->init.push_back(x);
                state->mark(x);
            }
            return stream([this, cond, state](Value &item) mutable {
                if (state->init_pos < state->init.size()) {
                    const ll x = state->init[state->init_pos++];
                    state->prev2 = state->prev;
                    state->prev = x;
                    state->index++;
                    item = x;
                    return true;
                }
                while (state->is_used(state->next_unused)) state->next_unused++;
                const ll idx = state->index + 1;
                for (ll m = state->next_unused; ; m++) {
                    if (state->is_used(m)) continue;
                    limits.tick(10);
                    if (is_true(call(*cond, Value(Items{m, state->prev, state->prev2, idx})))) {
                        state->mark(m);
                        state->prev2 = state->prev;
                        state->prev = m;
                        state->index = idx;
                        item = m;
                        return true;
                    }
                }
            });
        }
        case Op::Join: {
            vector<Value> sources;
            bool has_stream = false;
            for (const Node &part : parts) {
                sources.push_back(eval(part));
                if (sources.back().is_number()) fail("a number where a list has to be");
                has_stream = has_stream || sources.back().stream;
            }
            if (has_stream) {
                vector<shared_ptr<Stream>> all;
                for (const Value &source : sources) all.push_back(as_stream(source));
                return stream([all, i = size_t{0}](Value &item) mutable {
                    for (; i < all.size(); i++)
                        if (all[i]->next(item)) return true;
                    return false;
                });
            }
            Items found;
            for (const Value &source : sources) {
                limits.tick((ll)source.items->size());
                found.insert(found.end(), source.items->begin(), source.items->end());
            }
            return found;
        }
        case Op::Repeat: {
            const Value x = eval(parts[0]);
            const ll count = small(parts[1]);
            if (count < 0) fail("a negative length");
            limits.check_digits((double)count);
            limits.tick(count);
            return Items((size_t)count, x);
        }
        case Op::Least: case Op::Nest: case Op::While: case Op::Iterate: return search(node);
        case Op::Permutations: case Op::Subsets: case Op::Tuples: return sets_of(node);
        default: return on_list(node);
    }
}

Num term_of(const Value &value) {
    if (!value.is_number()) fail("a term that is a list");
    return value.number;
}

struct Terms {
    vector<Num> list;
    ll size = 0;
    Terms(const vector<Num> &first, ll count): list(first.begin(), first.begin() + min((ll)first.size(), count)) {}
    void add(const Value &value) {
        list.push_back(term_of(value));
        size += size_of(list.back());
        check_memory(size);
    }
};

}  // namespace

NativeSequence read_digit_list(const TableRow &row, const FindSequence &find) {
    auto program = make_shared<Program>();
    program->text = row.formula;
    Parser parser(program->text);
    program->root = parser.whole();
    program->places = parser.places;
    program->has_n = parser.has_n;
    program->has_earlier = parser.has_earlier;
    program->sequences = parser.sequences;
    sort(program->sequences.begin(), program->sequences.end());
    program->sequences.erase(unique(program->sequences.begin(), program->sequences.end()), program->sequences.end());
    const ll offset = row.offset, largest = stoll(row.coefficients);
    const vector<Num> first = read_numbers(row.first_terms);
    if (!program->has_n && (program->has_earlier || !first.empty())) throw runtime_error("a list can't have earlier terms");

    const string method = "Calculates " + program->text + (program->has_n ? "" : " up to this term") + ", see src/native/digit_lists.cpp.";
    NativeSequence sequence;
    if (program->has_n && !program->has_earlier) {
        sequence.offset = offset;
        sequence.largest = largest;
        sequence.method = method;
        sequence.compute = [=](const Num &n, Limits &limits) -> Num {
            if (const ll place = n.small() - offset; place < (ll)first.size()) return first[(size_t)place];
            return term_of(Evaluator(*program, offset, find, limits).value_for(program->root, n.small()));
        };
        // The terms of other sequences are remembered from one term to the next, but not the limits
        sequence.list = [=](ll last, Limits &limits) {
            Evaluator evaluator(*program, offset, find, limits);
            Terms terms(first, last - offset + 1);
            for (ll n = offset + (ll)terms.list.size(); n <= last; n++) terms.add(evaluator.value_for(program->root, n));
            return terms.list;
        };
        sequence.list_up_to = 1000000;
    }
    else {
        sequence = from_list(0, offset, largest, [=](ll last, Limits &limits) {
            Evaluator evaluator(*program, offset, find, limits);
            const ll count = last - offset + 1;
            Terms terms(first, count);
            if (program->has_n) {
                for (ll n = offset + (ll)terms.list.size(); n <= last; n++) terms.add(evaluator.value_for(program->root, n, &terms.list));
                return terms.list;
            }
            const shared_ptr<Stream> all = as_stream(evaluator.value_for(program->root, 0));
            for (Value item; (ll)terms.list.size() < count;) {
                if (!all->next(item)) fail("the sequence ends before this term");
                terms.add(item);
            }
            return terms.list;
        }, method);
    }
    sequence.sources = program->sequences;
    return sequence;
}
