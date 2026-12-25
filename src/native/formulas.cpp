// Sequences given by a formula in n, such as 1+F(2*n+1)+(-1)^n*L(n). The formulas are text in web/data/tables.
//
// They can have whole numbers, n, + - * / ^ and brackets, a%b (never negative), floor(x), binomial(n,k), and the
// Fibonacci and Lucas numbers F(n) and L(n). Everything is exact: a value on the way can be a fraction, but not a(n).

#include <sstream>

#include "native/native.hpp"
#include "num/big_math.hpp"

struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};

struct Node {
    char kind;  // '0' number, 'n', one of + - * / ^ %, '~' minus sign, 'f' floor, 'b' binomial, 'F', 'L'
    Num number;
    vector<Node> parts;
};

// ---- reading ----

class Reader {
public:
    explicit Reader(const string &text): text(text) {}

    Node read_all() {
        Node node = sum();
        if (at < text.size()) fail();
        return node;
    }

private:
    const string &text;
    size_t at = 0;

    [[noreturn]] void fail() { throw runtime_error("cannot read the formula " + text); }
    bool accept(const string &word) {
        if (text.compare(at, word.size(), word) != 0) return false;
        at += word.size();
        return true;
    }
    void expect(const string &word) {
        if (!accept(word)) fail();
    }

    // operators of the same rank, from left to right
    Node chain(const string &operators, Node (Reader::*operand)()) {
        Node left = (this->*operand)();
        while (at < text.size() && operators.find(text[at]) != string::npos) {
            char kind = text[at++];
            Node right = (this->*operand)();
            left = {kind, 0, {left, right}};
        }
        return left;
    }
    Node sum() { return chain("+-", &Reader::product); }
    Node product() { return chain("*/%", &Reader::sign); }
    Node sign() {
        if (accept("-")) return {'~', 0, {sign()}};
        return power();
    }
    Node power() {  // 2^3^n is 2^(3^n)
        Node base = single();
        if (accept("^")) return {'^', 0, {base, sign()}};
        return base;
    }
    Node single() {
        size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at > start) return {'0', Num(text.substr(start, at - start)), {}};
        if (accept("(")) {
            Node inside = sum();
            expect(")");
            return inside;
        }
        for (auto &[name, kind] : {pair<string, char>{"floor(", 'f'}, {"F(", 'F'}, {"L(", 'L'}, {"binomial(", 'b'}}) {
            if (!accept(name)) continue;
            Node node{kind, 0, {sum()}};
            if (kind == 'b') {
                expect(",");
                node.parts.push_back(sum());
            }
            expect(")");
            return node;
        }
        expect("n");
        return {'n', 0, {}};
    }
};

// ---- calculating ----

static Num times(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small()) return a * b;
    return big_mul(a.to_big(), b.to_big(), limits);
}

static Num floor_divide(const Num &a, const Num &b) {  // b > 0
    Num result = a / b;
    return (a % b).sign() < 0 ? result - 1 : result;
}

static Fraction make_fraction(Num top, Num bottom) {
    if (bottom.is_zero()) throw EvalError(Failure::Internal, "the formula divides by 0 here");
    if (bottom.sign() < 0) top = -top, bottom = -bottom;
    if (bottom != Num(1) && (top % bottom).is_zero()) return {top / bottom, 1};
    return {top, bottom};
}

static Num whole(const Fraction &x) {
    if (x.bottom != Num(1)) throw EvalError(Failure::Internal, "the formula doesn't give a whole number here");
    return x.top;
}

static ll small_whole(const Fraction &x) {
    Num value = whole(x);
    if (!value.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    return value.small();
}

static Num power(const Num &base, const Num &exponent, Limits &limits) {  // exponent >= 0
    if (base.abs() <= Num(1)) return exponent.is_zero() ? Num(1) : exponent.is_odd() ? base : base.abs();
    return big_pow(base.to_big(), small_whole({exponent}), limits);
}

static Fraction calculate(const Node &node, const Num &n, Limits &limits) {
    limits.tick();
    vector<Fraction> x;
    for (const Node &part : node.parts) x.push_back(calculate(part, n, limits));
    switch (node.kind) {
        case '0': return {node.number};
        case 'n': return {n};
        case '~': return {-x[0].top, x[0].bottom};
        case '+':
        case '-': {
            Num second = node.kind == '+' ? x[1].top : -x[1].top;
            if (x[0].bottom == x[1].bottom) return make_fraction(x[0].top + second, x[0].bottom);
            return make_fraction(times(x[0].top, x[1].bottom, limits) + times(second, x[0].bottom, limits),
                                 times(x[0].bottom, x[1].bottom, limits));
        }
        case '*': return make_fraction(times(x[0].top, x[1].top, limits), times(x[0].bottom, x[1].bottom, limits));
        case '/': return make_fraction(times(x[0].top, x[1].bottom, limits), times(x[0].bottom, x[1].top, limits));
        case '^': {
            Num exponent = whole(x[1]);
            if (exponent.sign() < 0) {
                exponent = -exponent;
                swap(x[0].top, x[0].bottom);
            }
            return make_fraction(power(x[0].top, exponent, limits), power(x[0].bottom, exponent, limits));
        }
        case '%': {
            Num value = whole(x[0]), divisor = whole(x[1]);
            if (divisor.sign() <= 0) throw EvalError(Failure::Internal, "the formula divides by 0 here");
            return {value - floor_divide(value, divisor) * divisor};
        }
        case 'f': return {floor_divide(x[0].top, x[0].bottom)};
        case 'b': {
            Num upper = whole(x[0]);
            ll k = small_whole(x[1]);
            if (k < 0 || upper < Num(k)) return {0};  // also for a negative upper, where conventions differ
            if (Num(k) > upper - Num(k)) k = (upper - Num(k)).small();
            return {binomial(upper.to_big(), k, limits)};
        }
        default: {  // F(-k) = (-1)^(k+1) F(k) and L(-k) = (-1)^k L(k)
            Num index = whole(x[0]);
            Num value = (node.kind == 'F' ? fibonacci : lucas)(index.abs(), limits);
            return {index.sign() < 0 && index.is_odd() == (node.kind == 'L') ? -value : value};
        }
    }
}

// ---- the table ----

// A row such as A005517,1,formula,,,1 2,3*5^((n-3)/3)|5^((n-1)/3)|9*5^((n-5)/3)
// The first terms are those before the formula starts. With | there are several, for n mod 2, 3, ... = 0, 1, ...
NativeSequence read_formula(const TableRow &row) {
    if (!row.status.empty() || !row.coefficients.empty())
        throw runtime_error("a formula has no status and no coefficients");
    if (row.formula.empty()) throw runtime_error("the formula is missing");
    vector<Num> first = read_numbers(row.first_terms);
    vector<Node> formulas;
    istringstream items(row.formula);
    for (string item; getline(items, item, '|');) formulas.push_back(Reader(item).read_all());

    NativeSequence sequence;
    sequence.given = (ll)first.size();
    string text = row.formula;
    for (size_t bar; (bar = text.find('|')) != string::npos;) text.replace(bar, 1, " or ");
    sequence.method = "a(n) = " + text + ", with exact fractions.";
    if (formulas.size() > 1)
        sequence.method += " Which one depends on n mod " + std::to_string(formulas.size()) + " = 0, 1, and so on.";
    if (text.find_first_of("FL") != string::npos) sequence.method += " F(n) and L(n) are Fibonacci and Lucas numbers.";
    sequence.compute = [=, offset = row.offset](const Num &n, Limits &limits) {
        if (n - Num(offset) < Num((ll)first.size())) return first[(n - Num(offset)).small()];
        Num which = n % Num((ll)formulas.size());
        if (which.sign() < 0) which = which + (ll)formulas.size();
        Num value = whole(calculate(formulas[which.small()], n, limits));
        limits.check_digits((double)value.digits());
        return value;
    };
    return sequence;
}
