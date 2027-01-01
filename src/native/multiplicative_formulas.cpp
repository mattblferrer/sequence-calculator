// Multiplicative functions given by a formula for a(p^e), such as 2^(e-1) if p=2; p^(e-1)*(p+1). The formulas are text
// in web/data/tables. multiplicative.cpp has the ones that are written as code.
//
// A formula is a list of cases with ; between them, and the first one that applies counts. A case is a value, and then
// "if" and a condition unless it always applies. The language has:
//
//   p, e                       the prime and its exponent, e >= 1
//   + - * / ^ and brackets     exact, with fractions on the way. Brackets can have cases inside
//   a%b                        the remainder, never negative
//   = != < <= > >=, and, or, not, p%8 in {1,3}
//                              conditions. As a value, they are 1 or 0
//   floor ceiling abs min max gcd lcm binomial
//   kronecker(a,b)             the Kronecker symbol
//   valuation(a,b)             how often b divides a
//   log(a,b)                   the largest k with b^k <= a
//   root(a,k)                  the largest b with b^k <= a
//   nextprime(a)               the least prime above a
//   prevprime(a)               the largest prime below a, and 1 for a = 2
//   nextprime(a,r,m), prevprime(a,r,m)
//                              the same among the primes that are r mod m. prevprime is 1 if there is none
//   primepi(a)                 how many primes there are up to a. So p is the primepi(p)-th prime
//   primepi(a,r,m)             how many of them are r mod m, by listing them, so only for a <= 2*10^7
//   prime(k,r,m)               the k-th prime that is r mod m, up to 2*10^7
//   zeckendorf(a)              a as a sum of Fibonacci numbers that aren't neighbors: bit k is set for F(k+2)
//   sum(k,a,b,...)             the sum for k = a to b. Also with i or j instead of k
//   product(k,a,b,...)         the same for a product
//   first(k,a,...)             the least k >= a for which the condition ... is true
//   last(k,a,...)              the largest k <= a, but at least 0, for which it is
//   coeff(...)                 the coefficient of x^e in a power series, a quotient of polynomials in x. It is what a
//                              Dirichlet series says about a(p^e), where x is p^(-s)
//                              A series that starts with 1 can also have a fraction as its exponent: (1-x)^(-1/2)
//   numerator(a) denominator(a)  of a fraction in lowest terms
//   bitand(a,b) bitor(a,b) bitxor(a,b)
//   cornacchia(m,d)            the x >= 0 with x^2 + d*y^2 = m*p, for m = 1 or 4, or 0 if there is none.
//                              It is one of several if d is 1 or 3
//   curve(a1,a2,a3,a4,a6)      p - (the number of solutions of y^2+a1*x*y+a3*y = x^3+a2*x^2+a4*x+a6 mod p)
//   at(b,...)                  the multiplicative function with the formula ..., at b. There, p and e are those of b
//   a(b)                       a term of the sequence itself, for b < p^e
//   A000120(b)                 a term of another sequence, one that is in the code and not in a table

#include <map>
#include <set>

#include "native/formula_memory.hpp"
#include "native/native.hpp"
#include "native/prime_powers.hpp"
#include "native/tools.hpp"
#include "num/a_number.hpp"
#include "num/big_math.hpp"

namespace {

enum class Kind {
    Number, Prime, Exponent, Index, X,
    Add, Subtract, Multiply, Divide, Power, Remainder, Negate,
    Equal, Unequal, Less, AtMost, And, Or, Not, In,
    Cases,  // value, condition, value, condition, ..., and maybe a last value without a condition
    Floor, Ceiling, Abs, Min, Max, Gcd, Lcm, Binomial, Kronecker, Valuation, Log, NextPrime, PreviousPrime,
    PrimePi, Numerator, Denominator, BitAnd, BitOr, BitXor, Cornacchia, Curve, At, Root, First, Last,
    NthPrime, Zeckendorf,
    Sum, Product, Coefficient, Term, Itself
};

struct Node {
    Kind kind;
    Num number;     // for Number, and the A-number for Term
    int index = 0;  // which of i, j and k, for Index, Sum, Product, First and Last
    vector<Node> parts;
    bool has_x = false;  // is it a power series?
};

struct Function {
    Kind kind;
    size_t arguments;
};

const map<string, Function> FUNCTIONS = {
    {"floor", {Kind::Floor, 1}}, {"ceiling", {Kind::Ceiling, 1}}, {"abs", {Kind::Abs, 1}}, {"min", {Kind::Min, 2}},
    {"max", {Kind::Max, 2}}, {"gcd", {Kind::Gcd, 2}}, {"lcm", {Kind::Lcm, 2}}, {"binomial", {Kind::Binomial, 2}},
    {"kronecker", {Kind::Kronecker, 2}}, {"valuation", {Kind::Valuation, 2}}, {"log", {Kind::Log, 2}},
    {"nextprime", {Kind::NextPrime, 1}}, {"prevprime", {Kind::PreviousPrime, 1}}, {"primepi", {Kind::PrimePi, 1}},
    {"numerator", {Kind::Numerator, 1}}, {"denominator", {Kind::Denominator, 1}}, {"bitand", {Kind::BitAnd, 2}},
    {"bitor", {Kind::BitOr, 2}}, {"bitxor", {Kind::BitXor, 2}}, {"cornacchia", {Kind::Cornacchia, 2}},
    {"curve", {Kind::Curve, 5}}, {"at", {Kind::At, 2}}, {"prime", {Kind::NthPrime, 3}},
    {"zeckendorf", {Kind::Zeckendorf, 1}}, {"root", {Kind::Root, 2}}, {"coeff", {Kind::Coefficient, 1}}, {"a", {Kind::Itself, 1}},
};
// Terms of other sequences that take long: partitions, Fibonacci numbers, factorials, primorials and others that are long
// numbers, tau, primes and their gaps, and an elliptic curve
const set<int> SLOW_TERMS = {9, 32, 40, 41, 45, 108, 110, 123, 142, 594, 1223, 2110, 3418, 6571, 34386, 108951};
const string INDEX_NAMES = "ijk";
constexpr ll LARGEST_FOR_PRIME_PI = 10000000000000;  // as for A000720
constexpr ll LARGEST_FOR_NEXT_PRIME = 1000000000000000000;
constexpr ll LARGEST_LIST = 20000000;  // of all primes. Used for p up to half of that, as p can turn into a larger one

// ---- reading ----

class Reader {
public:
    explicit Reader(const string &text): text(text) {}

    Node read_all() {
        Node node = cases();
        skip_spaces();
        if (at < text.size() || node.has_x) fail();
        return node;
    }

private:
    const string &text;
    size_t at = 0;
    set<int> indices;       // which of i, j and k have a value here
    bool in_series = false;  // is this inside of coeff(...)?

    [[noreturn]] void fail() const {
        throw runtime_error("cannot read the formula " + text + " at " + std::to_string(at));
    }
    void skip_spaces() {
        while (at < text.size() && text[at] == ' ') at++;
    }
    static bool is_letter(char c) { return isalnum((unsigned char)c); }
    bool accept(const string &symbol) {
        skip_spaces();
        if (text.compare(at, symbol.size(), symbol) != 0) return false;
        size_t end = at + symbol.size();
        if (is_letter(symbol[0]) && end < text.size() && is_letter(text[end])) return false;  // only a part of a word
        at = end;
        return true;
    }
    void expect(const string &symbol) {
        if (!accept(symbol)) fail();
    }
    static Node combine(Kind kind, vector<Node> parts) {
        bool has_x = false;
        for (const Node &part : parts) has_x |= part.has_x;
        return {kind, 0, 0, std::move(parts), has_x};
    }

    Node cases() {
        vector<Node> parts;
        do {
            parts.push_back(either());
            if (!accept("if")) {
                if (parts.size() == 1) return parts[0];
                return combine(Kind::Cases, std::move(parts));
            }
            parts.push_back(either());
            if (parts.back().has_x) fail();
        } while (accept(";"));
        return combine(Kind::Cases, std::move(parts));
    }
    Node either() {
        Node left = both();
        while (accept("or")) left = combine(Kind::Or, {left, both()});
        return left;
    }
    Node both() {
        Node left = negation();
        while (accept("and")) left = combine(Kind::And, {left, negation()});
        return left;
    }
    Node negation() {
        if (accept("not")) return combine(Kind::Not, {negation()});
        return comparison();
    }
    Node comparison() {
        Node left = sum();
        if (accept("in")) {
            vector<Node> parts{left};
            expect("{");
            do parts.push_back(sum());
            while (accept(","));
            expect("}");
            return combine(Kind::In, std::move(parts));
        }
        if (accept("=")) return combine(Kind::Equal, {left, sum()});
        if (accept("!=")) return combine(Kind::Unequal, {left, sum()});
        if (accept("<=")) return combine(Kind::AtMost, {left, sum()});
        if (accept(">=")) return combine(Kind::AtMost, {sum(), left});
        if (accept("<")) return combine(Kind::Less, {left, sum()});
        if (accept(">")) return combine(Kind::Less, {sum(), left});
        return left;
    }
    Node sum() {
        Node left = product();
        while (true) {
            if (accept("+")) left = combine(Kind::Add, {left, product()});
            else if (accept("-")) left = combine(Kind::Subtract, {left, product()});
            else return left;
        }
    }
    Node product() {
        Node left = sign();
        while (true) {
            if (accept("*")) left = combine(Kind::Multiply, {left, sign()});
            else if (accept("/")) left = combine(Kind::Divide, {left, sign()});
            else if (accept("%")) left = combine(Kind::Remainder, {left, sign()});
            else return left;
        }
    }
    Node sign() {
        if (accept("-")) return combine(Kind::Negate, {sign()});
        return power();
    }
    Node power() {  // 2^3^e is 2^(3^e)
        Node base = single();
        if (!accept("^")) return base;
        Node exponent = sign();
        if (exponent.has_x) fail();
        return combine(Kind::Power, {base, exponent});
    }
    Node single() {
        skip_spaces();
        size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at > start) return {Kind::Number, Num(text.substr(start, at - start)), 0, {}};
        if (accept("(")) {
            Node inside = cases();
            expect(")");
            return inside;
        }
        while (at < text.size() && is_letter(text[at])) at++;
        return named(text.substr(start, at - start));
    }
    Node named(const string &name) {
        if (name == "p") return {Kind::Prime, 0, 0, {}};
        if (name == "e") return {Kind::Exponent, 0, 0, {}};
        if (name == "x" && in_series) return {Kind::X, 0, 0, {}, true};
        if (int index = index_of(name); index >= 0) {
            if (!indices.count(index)) fail();
            return {Kind::Index, 0, index, {}};
        }
        if (name == "sum") return loop(Kind::Sum);
        if (name == "product") return loop(Kind::Product);
        if (name == "first") return search(Kind::First);
        if (name == "last") return search(Kind::Last);
        if (name.size() == 7 && name[0] == 'A') {
            Node node = with_arguments(Kind::Term, 1);
            node.number = parse_digits(name.substr(1));
            return node;
        }
        auto found = FUNCTIONS.find(name);
        if (found == FUNCTIONS.end()) fail();
        if (found->second.kind != Kind::Coefficient) return with_arguments(found->second.kind, found->second.arguments);
        if (in_series) fail();
        in_series = true;
        Node node = with_arguments(Kind::Coefficient, 1, true);
        in_series = node.has_x = false;
        return node;
    }
    static int index_of(const string &name) { return name.size() == 1 ? (int)INDEX_NAMES.find(name) : -1; }
    Num parse_digits(const string &digits) const {
        if (digits.find_first_not_of("0123456789") != string::npos) fail();
        return Num(digits);
    }
    Node with_arguments(Kind kind, size_t count, bool series = false) {
        vector<Node> arguments;
        expect("(");
        for (size_t i = 0; i < count; i++) {
            if (i > 0) expect(",");
            arguments.push_back(kind == Kind::At && i == 1 ? other_function() : cases());
        }
        if ((kind == Kind::NextPrime || kind == Kind::PreviousPrime || kind == Kind::PrimePi) && accept(",")) {
            arguments.push_back(sum());
            expect(",");
            arguments.push_back(sum());
        }
        expect(")");
        Node node = combine(kind, std::move(arguments));
        if (node.has_x && !series) fail();  // as in floor(x)
        return node;
    }
    Node other_function() {  // x, i, j and k don't have a value in it
        set<int> outer;
        swap(outer, indices);
        bool in_outer_series = in_series;
        in_series = false;
        Node node = cases();
        in_series = in_outer_series;
        swap(outer, indices);
        return node;
    }
    int new_index() {
        expect("(");
        skip_spaces();
        int index = at < text.size() ? index_of(text.substr(at++, 1)) : -1;
        if (index < 0 || indices.count(index)) fail();
        expect(",");
        return index;
    }
    Node search(Kind kind) {  // after "first" or "last"
        int index = new_index();
        Node from = sum();
        expect(",");
        indices.insert(index);
        Node condition = cases();
        indices.erase(index);
        expect(")");
        if (from.has_x || condition.has_x) fail();
        Node node = combine(kind, {from, condition});
        node.index = index;
        return node;
    }
    Node loop(Kind kind) {  // after "sum" or "product"
        int index = new_index();
        Node from = sum();
        expect(",");
        Node to = sum();
        expect(",");
        if (from.has_x || to.has_x) fail();
        indices.insert(index);
        Node term = cases();
        indices.erase(index);
        expect(")");
        Node node = combine(kind, {from, to, term});
        node.index = index;
        return node;
    }
};

// ---- calculating ----

struct Fraction {
    Num top, bottom = 1;  // bottom > 0
};
using Series = vector<Fraction>;  // the coefficients of x^0 to x^e

Num times(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small()) return a * b;
    return big_mul(a.to_big(), b.to_big(), limits);
}

Num floor_divide(const Num &a, const Num &b) {  // b > 0
    Num result = a / b;
    return (a % b).sign() < 0 ? result - 1 : result;
}

Fraction make_fraction(Num top, Num bottom) {
    if (bottom.is_zero()) throw EvalError(Failure::Internal, "the formula divides by 0 here");
    if (bottom.sign() < 0) top = -top, bottom = -bottom;
    if (bottom != Num(1) && (top % bottom).is_zero()) return {top / bottom, 1};
    return {top, bottom};
}

Num whole(const Fraction &x) {
    if (x.bottom != Num(1)) throw EvalError(Failure::Internal, "the formula doesn't give a whole number here");
    return x.top;
}

ll small_whole(const Fraction &x) {
    Num value = whole(x);
    if (!value.is_small()) throw EvalError(Failure::TooLarge, "the formula needs a number above 2^63 here");
    return value.small();
}

ll positive(const Fraction &x) {
    ll value = small_whole(x);
    if (value < 1) throw EvalError(Failure::Internal, "the formula needs a number above 0 here");
    return value;
}

Num gcd_of(Num a, Num b) {
    while (!b.is_zero()) {
        Num rest = a % b;
        a = b;
        b = rest;
    }
    return a.abs();
}

// The primes that are r mod m, as far as they were needed
class ResidueClass {
public:
    ResidueClass(ll r, ll m): r(r), m(m) {}

    ll count_up_to(ll largest, Limits &limits) {
        if (largest > LARGEST_LIST)
            throw EvalError(Failure::TooLarge, "it would have to list all primes up to the number");
        // a few more, so that the next prime doesn't need a sieve of its own
        if (largest > checked) extend(max(largest, checked + checked / 8), limits);
        limits.tick();
        return upper_bound(primes.begin(), primes.end(), largest) - primes.begin();
    }
    ll nth(ll k, Limits &limits) {  // k >= 1
        while ((ll)primes.size() < k) {
            if (checked >= LARGEST_LIST) throw EvalError(Failure::TooLarge, "it would have to list too many primes");
            extend(checked + max(1000LL, checked / 4), limits);
        }
        limits.tick();
        return primes[(size_t)k - 1];
    }

private:
    void extend(ll last, Limits &limits) {
        last = min(last, LARGEST_LIST);
        for (const ll q : primes_between(checked + 1, last, limits))
            if (q % m == r) primes.push_back(q);
        limits.tick(last - checked);
        checked = last;
    }

    const ll r, m;
    ll checked = 0;  // all primes up to this were looked at
    vector<ll> primes;
};

// What one calculation remembers, from one prime power to the next
class Memory {
public:
    ResidueClass &residue_class(ll r, ll m) {
        if (classes.size() > MOST_CLASSES) classes.clear();
        return classes.try_emplace({r, m}, r, m).first->second;
    }
    OtherTerms others;

private:
    static constexpr size_t MOST_CLASSES = 50;  // each can take 10 MB
    map<pair<ll, ll>, ResidueClass> classes;
};

// the multiplicative function with this formula
Num value_at(ll n, const Node &formula, Memory &memory, Limits &limits);

class Evaluator {
public:
    Evaluator(const Node &formula, ll p, int e, Memory &memory, Limits &limits)
        : formula(formula), p(p), e(e), memory(memory), limits(limits) {}

    Num run() { return whole(value(formula)); }

private:
    const Node &formula;
    const ll p;
    const int e;
    Memory &memory;
    Limits &limits;
    ll index[3] = {0, 0, 0};  // the values of i, j and k

    Fraction value(const Node &node) {
        limits.tick();
        switch (node.kind) {
            case Kind::And: return truth(is_true(node.parts[0]) && is_true(node.parts[1]));
            case Kind::Or: return truth(is_true(node.parts[0]) || is_true(node.parts[1]));
            case Kind::Not: return truth(!is_true(node.parts[0]));
            case Kind::Cases: return value(chosen(node));
            case Kind::Coefficient: return series(node.parts[0])[e];
            case Kind::Sum:
            case Kind::Product: {
                Fraction total{node.kind == Kind::Sum ? 0 : 1};
                loop(node, [&](const Node &term) {
                    total = node.kind == Kind::Sum ? add(total, value(term)) : multiply(total, value(term));
                });
                return total;
            }
            case Kind::First:
            case Kind::Last: return {search(node)};
            default: break;
        }
        Fraction x[5];  // no function has more arguments
        if (node.kind == Kind::At) return {value_at(positive(value(node.parts[0])), node.parts[1], memory, limits)};
        if (node.kind == Kind::In) {
            x[0] = value(node.parts[0]);
            for (size_t i = 1; i < node.parts.size(); i++)
                if (equal(x[0], value(node.parts[i]))) return truth(true);
            return truth(false);
        }
        for (size_t i = 0; i < node.parts.size(); i++) x[i] = value(node.parts[i]);
        switch (node.kind) {
            case Kind::Number: return {node.number};
            case Kind::Prime: return {p};
            case Kind::Exponent: return {e};
            case Kind::Index: return {index[node.index]};
            case Kind::Add: return add(x[0], x[1]);
            case Kind::Subtract: return add(x[0], negate(x[1]));
            case Kind::Negate: return negate(x[0]);
            case Kind::Multiply: return multiply(x[0], x[1]);
            case Kind::Divide: return divide(x[0], x[1]);
            case Kind::Power: return power(x[0], whole(x[1]));
            case Kind::Remainder: {
                Num a = whole(x[0]), b = whole(x[1]);
                if (b.sign() <= 0) throw EvalError(Failure::Internal, "the formula divides by 0 here");
                return {a - floor_divide(a, b) * b};
            }
            case Kind::Equal: return truth(equal(x[0], x[1]));
            case Kind::Unequal: return truth(!equal(x[0], x[1]));
            case Kind::Less: return truth(less(x[0], x[1]));
            case Kind::AtMost: return truth(!less(x[1], x[0]));
            case Kind::Floor: return {floor_divide(x[0].top, x[0].bottom)};
            case Kind::Ceiling: return {-floor_divide(-x[0].top, x[0].bottom)};
            case Kind::Abs: return {x[0].top.abs(), x[0].bottom};
            case Kind::Min: return less(x[1], x[0]) ? x[1] : x[0];
            case Kind::Max: return less(x[0], x[1]) ? x[1] : x[0];
            case Kind::Gcd: return {gcd_of(whole(x[0]), whole(x[1]))};
            case Kind::Lcm: {
                Num a = whole(x[0]), b = whole(x[1]);
                if (a.is_zero() || b.is_zero()) return {0};
                return {times(a / gcd_of(a, b), b, limits).abs()};
            }
            case Kind::Binomial: {
                Num upper = whole(x[0]);
                ll k = small_whole(x[1]);
                if (k < 0 || upper < Num(k)) return {0};  // also for a negative upper, where conventions differ
                if (Num(k) > upper - Num(k)) k = (upper - Num(k)).small();
                return {binomial(upper.to_big(), k, limits)};
            }
            case Kind::Kronecker: return {kronecker(small_whole(x[0]), positive(x[1]))};
            case Kind::Valuation: {
                Num a = whole(x[0]), b = whole(x[1]);
                if (a.is_zero() || b < Num(2)) throw EvalError(Failure::Internal, "valuation has no value here");
                ll count = 0;
                for (; (a % b).is_zero(); a = a / b) count++;
                return {count};
            }
            case Kind::Log: {
                Num a = whole(x[0]), b = whole(x[1]);
                if (a < Num(1) || b < Num(2)) throw EvalError(Failure::Internal, "log has no value here");
                ll count = 0;
                for (; a >= b; a = a / b) count++;
                return {count};
            }
            case Kind::Root: {
                Num a = whole(x[0]);
                if (a.sign() < 0) throw EvalError(Failure::Internal, "root has no value here");
                return {big_root(a.to_big(), positive(x[1]), limits)};
            }
            case Kind::NextPrime: {
                ll a = positive(x[0]);
                if (node.parts.size() == 3) check_residue(x[1], x[2]);
                do {
                    limits.tick();
                    if (a > LARGEST_FOR_NEXT_PRIME) throw EvalError(Failure::TooLarge, "the prime is above 10^18");
                    a = next_prime(a);
                } while (node.parts.size() == 3 && Num(a % small_whole(x[2])) != x[1].top);
                return {a};
            }
            case Kind::PreviousPrime: {
                ll a = positive(x[0]);
                if (node.parts.size() == 3) check_residue(x[1], x[2]);
                do {
                    limits.tick();
                    a = a <= 2 ? 1 : previous_prime(a);
                } while (a > 1 && node.parts.size() == 3 && Num(a % small_whole(x[2])) != x[1].top);
                return {a};
            }
            case Kind::PrimePi:
                if (node.parts.size() == 1) return {prime_count(positive(x[0]), limits)};
                check_residue(x[1], x[2]);
                return {memory.residue_class(small_whole(x[1]), positive(x[2])).count_up_to(positive(x[0]), limits)};
            case Kind::NthPrime:
                check_residue(x[1], x[2]);
                return {memory.residue_class(small_whole(x[1]), positive(x[2])).nth(positive(x[0]), limits)};
            case Kind::Zeckendorf: return {zeckendorf(bits(x[0]))};
            case Kind::Numerator: return {lowest(x[0]).top};
            case Kind::Denominator: return {lowest(x[0]).bottom};
            case Kind::BitAnd: return {bits(x[0]) & bits(x[1])};
            case Kind::BitOr: return {bits(x[0]) | bits(x[1])};
            case Kind::BitXor: return {bits(x[0]) ^ bits(x[1])};
            case Kind::Cornacchia: {
                ll m = small_whole(x[0]), d = positive(x[1]);
                if (m != 1 && !(m == 4 && d % 4 == 3)) throw EvalError(Failure::Internal, "cornacchia needs 1 or 4");
                if (p > LARGEST_FOR_NEXT_PRIME) throw EvalError(Failure::TooLarge, "the prime is above 10^18");
                return {cornacchia(d, p, (int)m).first};
            }
            case Kind::Curve:
                if (p > LARGEST_FOR_CURVE) throw EvalError(Failure::TooLarge, "the prime is too large");
                return {curve_trace(p, {small_whole(x[0]), small_whole(x[1]), small_whole(x[2]), small_whole(x[3]),
                                        small_whole(x[4])}, limits)};
            case Kind::Term: return {term((int)node.number.small(), whole(x[0]))};
            case Kind::Itself: {
                ll n = positive(x[0]);
                if (Num(n) >= whole_power(p, e)) throw EvalError(Failure::Internal, "a(n) would need itself");
                return {value_at(n, formula, memory, limits)};
            }
            default: throw EvalError(Failure::Internal, "the formula has x outside of coeff()");
        }
    }

    static Fraction lowest(const Fraction &x) {
        Num common = gcd_of(x.top, x.bottom);
        return {x.top / common, x.bottom / common};
    }
    static ll bits(const Fraction &x) {
        ll value = small_whole(x);
        if (value < 0) throw EvalError(Failure::Internal, "the formula has bits of a number below 0 here");
        return value;
    }
    static void check_residue(const Fraction &rest, const Fraction &modulus) {  // otherwise there is no such prime
        if (gcd_of(whole(rest), whole(modulus)) != Num(1))
            throw EvalError(Failure::Internal, "not enough primes have this remainder");
    }

    // Bit k is set if the Fibonacci number F(k+2) is in the Zeckendorf representation, which takes the largest first
    static ll zeckendorf(ll n) {
        vector<ll> fibonacci = {1, 2};
        while (fibonacci.back() <= n) fibonacci.push_back(fibonacci.back() + fibonacci[fibonacci.size() - 2]);
        if (fibonacci.size() > 62) throw EvalError(Failure::TooLarge, "the exponent is too large");
        ll found = 0;
        for (int k = (int)fibonacci.size() - 1; k >= 0; k--)
            if (fibonacci[k] <= n) n -= fibonacci[k], found |= 1LL << k;
        return found;
    }

    static Fraction truth(bool x) { return {x ? 1 : 0}; }
    bool is_true(const Node &node) { return !value(node).top.is_zero(); }

    const Node &chosen(const Node &cases) {
        size_t i = 0;
        for (; i + 1 < cases.parts.size(); i += 2)
            if (is_true(cases.parts[i + 1])) return cases.parts[i];
        if (i == cases.parts.size()) throw EvalError(Failure::Internal, "the formula has no case for this");
        return cases.parts[i];
    }

    template <class Action>
    void loop(const Node &node, Action action) {
        ll from = small_whole(value(node.parts[0])), to = small_whole(value(node.parts[1]));
        for (ll i = from; i <= to; i++) {
            limits.tick();
            index[node.index] = i;
            action(node.parts[2]);
        }
    }

    ll search(const Node &node) {
        const ll step = node.kind == Kind::First ? 1 : -1;
        for (ll i = small_whole(value(node.parts[0])); i >= 0; i += step) {
            limits.tick();
            index[node.index] = i;
            if (is_true(node.parts[1])) return i;
        }
        throw EvalError(Failure::Internal, "the formula looks for a number that isn't there");
    }

    Num term(int id, const Num &n) {
        const NativeSequence *sequence = find_native(id);
        if (!sequence) throw EvalError(Failure::NotAvailable, "the formula needs " + a_number(id));
        if (n < Num(sequence->offset))
            throw EvalError(Failure::Internal, "the formula needs a term before the first one of " + a_number(id));
        if (!n.is_small()) return compute_native(*sequence, n, limits);
        return memory.others.at(id, n.small(), limits);
    }

    // --- fractions ---

    bool equal(const Fraction &a, const Fraction &b) {
        if (a.bottom == b.bottom) return a.top == b.top;
        return times(a.top, b.bottom, limits) == times(b.top, a.bottom, limits);
    }
    bool less(const Fraction &a, const Fraction &b) {
        if (a.bottom == b.bottom) return a.top < b.top;
        return times(a.top, b.bottom, limits) < times(b.top, a.bottom, limits);
    }
    static Fraction negate(const Fraction &a) { return {-a.top, a.bottom}; }
    Fraction add(const Fraction &a, const Fraction &b) {
        if (a.bottom == b.bottom) return make_fraction(a.top + b.top, a.bottom);
        return make_fraction(times(a.top, b.bottom, limits) + times(b.top, a.bottom, limits),
                             times(a.bottom, b.bottom, limits));
    }
    Fraction multiply(const Fraction &a, const Fraction &b) {
        return make_fraction(times(a.top, b.top, limits), times(a.bottom, b.bottom, limits));
    }
    Fraction divide(const Fraction &a, const Fraction &b) {
        return make_fraction(times(a.top, b.bottom, limits), times(a.bottom, b.top, limits));
    }
    Num whole_power(const Num &base, const Num &exponent) {  // exponent >= 0
        if (base.abs() <= Num(1)) return exponent.is_zero() ? Num(1) : exponent.is_odd() ? base : base.abs();
        ll small = small_whole({exponent});
        limits.check_digits((double)(base.digits() - 1) * (double)small);
        if (small > 64) return big_pow(base.to_big(), small, limits);
        Num result = 1;  // faster for the many powers that fit in 64 bits
        for (Num square = base; small > 0; small >>= 1) {
            if (small & 1) result = times(result, square, limits);
            if (small > 1) square = times(square, square, limits);
        }
        return result;
    }
    Fraction power(const Fraction &base, const Num &exponent) {
        Num size = exponent.abs();
        Num top = whole_power(base.top, size), bottom = whole_power(base.bottom, size);
        return exponent.sign() < 0 ? make_fraction(bottom, top) : make_fraction(top, bottom);
    }

    // --- power series, up to x^e ---

    Series series(const Node &node) {
        limits.tick();
        Series result(e + 1);
        if (!node.has_x) {
            result[0] = value(node);
            return result;
        }
        switch (node.kind) {
            case Kind::X:
                result[1] = {1};  // e >= 1
                return result;
            case Kind::Cases: return series(chosen(node));
            case Kind::Sum:
                loop(node, [&](const Node &term) { result = add(result, series(term)); });
                return result;
            case Kind::Product:
                result[0] = {1};
                loop(node, [&](const Node &term) { result = multiply(result, series(term)); });
                return result;
            case Kind::Add: return add(series(node.parts[0]), series(node.parts[1]));
            case Kind::Subtract: return add(series(node.parts[0]), negate(series(node.parts[1])));
            case Kind::Negate: return negate(series(node.parts[0]));
            case Kind::Multiply: return multiply(series(node.parts[0]), series(node.parts[1]));
            case Kind::Divide: return divide(series(node.parts[0]), series(node.parts[1]));
            case Kind::Power: {
                Fraction exponent = value(node.parts[1]);
                if (exponent.bottom == Num(1)) return power(series(node.parts[0]), small_whole(exponent));
                return root(series(node.parts[0]), exponent);
            }
            default: throw EvalError(Failure::Internal, "this isn't a power series");
        }
    }
    Series add(Series a, const Series &b) {
        for (int i = 0; i <= e; i++) a[i] = add(a[i], b[i]);
        return a;
    }
    static Series negate(Series a) {
        for (Fraction &c : a) c = negate(c);
        return a;
    }
    Series multiply(const Series &a, const Series &b) {
        Series result(e + 1);
        for (int i = 0; i <= e; i++) {
            if (a[i].top.is_zero()) continue;
            for (int j = 0; i + j <= e; j++) result[i + j] = add(result[i + j], multiply(a[i], b[j]));
        }
        return result;
    }
    Series divide(Series a, const Series &b) {
        for (int i = 0; i <= e; i++) {
            for (int j = 1; j <= i; j++) a[i] = add(a[i], negate(multiply(b[j], a[i - j])));
            a[i] = divide(a[i], b[0]);
        }
        return a;
    }
    // f^c for a fraction c, where f starts with 1. From f (f^c)' = c f' f^c.
    Series root(const Series &f, const Fraction &c) {
        if (!equal(f[0], {1})) throw EvalError(Failure::Internal, "the formula has a root of a series without 1");
        Series result(e + 1);
        result[0] = {1};
        for (int n = 1; n <= e; n++) {
            for (int k = 1; k <= n; k++) {
                if (f[k].top.is_zero()) continue;
                Fraction factor = add(multiply(c, {k}), {k - n});
                result[n] = lowest(add(result[n], multiply(factor, multiply(f[k], result[n - k]))));
            }
            result[n] = lowest(divide(result[n], {n}));
        }
        return result;
    }
    Series power(Series base, ll exponent) {
        Series result(e + 1);
        result[0] = {1};
        if (exponent < 0) return divide(result, power(std::move(base), -exponent));
        if (exponent > 1 && base[0].top.is_zero() && exponent > e) return Series(e + 1);
        for (; exponent > 0; exponent >>= 1) {
            limits.tick(e * e);
            if (exponent & 1) result = multiply(result, base);
            if (exponent > 1) base = multiply(base, base);
        }
        return result;
    }
};

Num value_at(ll n, const Node &formula, Memory &memory, Limits &limits) {
    Num result = 1;
    for (auto [p, e] : factorize(n, limits)) {
        result = result * Evaluator(formula, p, e, memory, limits).run();
        if (result.is_zero()) break;
        limits.check_digits((double)result.digits());
    }
    return result;
}

// ---- the table ----

bool depends_on_prime(const Node &node) {
    if (node.kind == Kind::At) return depends_on_prime(node.parts[0]);
    return node.kind == Kind::Prime || node.kind == Kind::Cornacchia || node.kind == Kind::Curve ||
           any_of(node.parts.begin(), node.parts.end(), depends_on_prime);
}

// The largest prime power that the functions in it can handle
ll largest_for(const Node &node) {
    ll largest = ANY_64_BIT;
    for (const Node &part : node.parts) largest = min(largest, largest_for(part));
    if (!depends_on_prime(node)) return ANY_64_BIT;
    if (node.kind == Kind::Cornacchia) return LARGEST_FOR_NEXT_PRIME;
    if (node.kind == Kind::Curve) return LARGEST_FOR_CURVE;
    if (node.kind == Kind::PrimePi)
        largest = min(largest, node.parts.size() == 1 ? LARGEST_FOR_PRIME_PI : LARGEST_LIST / 2);
    if (node.kind == Kind::NextPrime) largest = min(largest, LARGEST_FOR_NEXT_PRIME);
    if (node.kind == Kind::Term) {
        const NativeSequence *sequence = find_native((int)node.number.small());
        if (!sequence) throw runtime_error("the formula needs " + a_number((int)node.number.small()));
        if (sequence->largest) largest = min(largest, *sequence->largest);
    }
    return largest;
}

bool contains(const Node &node, Kind kind) {
    return node.kind == kind ||
           any_of(node.parts.begin(), node.parts.end(), [kind](const Node &part) { return contains(part, kind); });
}

// Does a value at a prime near 100,000 take long, at least compared with factoring? Then a list of all terms would be too
// slow for someone who asks for a few of them.
bool is_slow(const Node &node) {
    switch (node.kind) {
        case Kind::Curve:
        case Kind::NthPrime: return true;
        case Kind::PrimePi:
            if (node.parts.size() == 3) return true;  // lists the primes
            break;
        case Kind::Power:  // such as p^(p*e), but not p^e
            if (depends_on_prime(node.parts[1])) return true;
            break;
        case Kind::Sum:
        case Kind::Product:  // over all primes up to p
            if (contains(node.parts[1], Kind::PrimePi)) return true;
            break;
        case Kind::Itself:  // needs the values at all primes before it, one after the other
            if (contains(node.parts[0], Kind::PreviousPrime)) return true;
            break;
        case Kind::Term:
            if (depends_on_prime(node.parts[0]) && SLOW_TERMS.count((int)node.number.small())) return true;
            break;
        default: break;
    }
    return any_of(node.parts.begin(), node.parts.end(), is_slow);
}

}  // namespace

// A row such as A003602,1,multiplicative,,2 -1,,(p^e+1)/2
// With coefficients c and d, a(n) = f(c n + d) for the multiplicative function f. The first terms are those with
// c n + d < 1, usually a(0).
NativeSequence read_multiplicative(const TableRow &row) {
    if (!row.status.empty() && row.status != "derived")
        throw runtime_error("a multiplicative function can only have the status derived");
    vector<Num> numbers = read_numbers(row.coefficients), first = read_numbers(row.first_terms);
    if (numbers.empty()) numbers = {1, 0};
    if (numbers.size() != 2 || !numbers[0].is_small() || !numbers[1].is_small() || numbers[0] < Num(1))
        throw runtime_error("the coefficients have to be two numbers, and the first one above 0");
    const ll factor = numbers[0].small(), shift = numbers[1].small(), start = row.offset + (ll)first.size();
    if (factor * start + shift < 1) throw runtime_error("a first term is missing");
    auto formula = make_shared<const Node>(Reader(row.formula).read_all());

    NativeSequence sequence;
    sequence.offset = row.offset;
    sequence.given = (ll)first.size();
    sequence.largest = (ll)min<__int128>(ANY_64_BIT, ((__int128)largest_for(*formula) - shift) / factor);
    string argument = factor == 1 ? "n" : std::to_string(factor) + "n";
    if (shift) argument += (shift > 0 ? " + " : " - ") + std::to_string(abs(shift));
    string name = argument == "n" ? "a" : "f";
    sequence.method = "Factors " + argument + " with Pollard's rho, then multiplies " + name + "(p^e) = " + row.formula +
                      " over its prime powers p^e.";
    if (row.formula.find("coeff") != string::npos)
        sequence.method += " Here coeff is the coefficient of x^e in a power series.";
    sequence.compute = [=, offset = row.offset](const Num &n, Limits &limits) -> Num {
        if (n < Num(start)) return first[(n - Num(offset)).small()];
        Memory memory;
        return value_at((n * factor + shift).small(), *formula, memory, limits);
    };
    auto with_memory = [formula]() -> PrimePowerFunction {
        auto memory = make_shared<Memory>();
        return [formula, memory](ll p, int e, Limits &limits) { return Evaluator(*formula, p, e, *memory, limits).run(); };
    };
    add_shared_prime_powers(sequence, with_memory, factor, shift, first, is_slow(*formula));
    return sequence;
}
