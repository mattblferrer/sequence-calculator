// Sequences given by a formula in n, such as 1+F(2*n+1)+(-1)^n*L(n). The formulas are text in web/data/tables, or in
// formula_table.cpp.
//
// They can have whole numbers, n, + - * / ^ and brackets, a%b (never negative), n! and these functions:
//   floor(x), round(x), ceiling(x)      x can be a real number, see below
//   binomial(n,k), F(n), L(n)           F and L are the Fibonacci and Lucas numbers
//   stirling1(n,k), stirling2(n,k)      Stirling numbers of both kinds, the first without signs
//   associated2(n,k)                    ways to split n things into k groups of at least 2
//   digitsum(n,b)                       the sum of the digits of n >= 0 in base b
//   sum(k=1,n,y), product(k=1,n,y)      y for k from 1 to n; also with j instead of k, for a sum inside a sum
//   sumdiv(k,n,y), proddiv(k,n,y)      y for each divisor k of n >= 1; also with j
//   abs(x), sign(x)                     sign(x) is -1, 0 or 1
//   A000040(n)                          a term of a sequence that is native itself
// Everything is exact: a value on the way can be a fraction, but not a(n).
//
// Inside floor, round and ceiling, there can also be real numbers: sqrt, root(x,m) for the m-th root, exp, log, sin,
// cos, tan, sinh, cosh and pi.
// They are computed with a bound on the error (reals.cpp), more precisely until the result is certain.

#include <algorithm>
#include <map>
#include <sstream>
#include <unordered_map>

#include "native/expressions.hpp"
#include "native/formula_memory.hpp"
#include "native/reals.hpp"
#include "num/big_math.hpp"

const vector<FunctionName> NUMBER_FUNCTIONS{{"floor(", 'f'}, {"F(", 'F'}, {"L(", 'L'}, {"binomial(", 'b', ","}};

const vector<FunctionName> FORMULA_FUNCTIONS = [] {
    vector<FunctionName> all = NUMBER_FUNCTIONS;
    const vector<FunctionName> more{
        {"round(", 'R'},         {"ceiling(", 'U'},       {"stirling1(", 'Z', ","}, {"stirling2(", 'z', ","},
        {"associated2(", 'Q', ","}, {"digitsum(", 'D', ","}, {"sqrt(", 'q'},         {"exp(", 'e'},
        {"log(", 'l'},           {"sinh(", 'S'},          {"cosh(", 'C'},         {"sin(", 's'},
        {"cos(", 'c'},           {"tan(", 't'},           {"abs(", 'B'},          {"sign(", 'g'},         {"root(", 'r', ","}};
    all.insert(all.end(), more.begin(), more.end());
    return all;
}();

// ---- whole numbers and fractions ----

static Num times(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small()) return a * b;
    return big_mul(a.to_big(), b.to_big(), limits);
}

static void tick_divide(const Num &a, const Num &b, Limits &limits) {
    if (!a.is_small() || !b.is_small()) tick_division(a.limbs(), b.limbs(), limits);
}

static Num add_whole(const Num &a, const Num &b, Limits &limits) {
    // a pass over the limbs, which is quicker than a product of two limbs
    if (!a.is_small() || !b.is_small()) limits.tick(a.limbs() + b.limbs());
    return a + b;
}

static Num floor_divide(const Num &a, const Num &b, Limits &limits) {  // b > 0
    tick_divide(a, b, limits);
    Num result = a / b;
    return (a % b).sign() < 0 ? result - 1 : result;
}

static Fraction make_fraction(Num top, Num bottom, Limits &limits) {
    if (bottom.is_zero()) throw EvalError(Failure::Internal, "the formula divides by 0 here");
    if (bottom.sign() < 0) top = -top, bottom = -bottom;
    if (bottom == Num(1)) return {top, bottom};
    if (top.is_small() && bottom.is_small()) return (top % bottom).is_zero() ? Fraction{top / bottom, 1} : Fraction{top, bottom};
    // one division for both the quotient and the rest
    const BigInt big_top = top.to_big(), big_bottom = bottom.to_big();
    tick_division(big_top, big_bottom, limits);
    BigInt quotient, rest;
    BigInt::divmod(big_top, big_bottom, quotient, rest);
    if (rest.is_zero()) return {Num(std::move(quotient)), 1};
    return {top, bottom};
}

static Fraction add(const Fraction &a, const Fraction &b, Limits &limits) {
    if (a.bottom == b.bottom) return make_fraction(add_whole(a.top, b.top, limits), a.bottom, limits);
    return make_fraction(add_whole(times(a.top, b.bottom, limits), times(b.top, a.bottom, limits), limits),
                         times(a.bottom, b.bottom, limits), limits);
}

static Fraction in_lowest_terms(const Fraction &x, Limits &limits) {
    if (x.bottom == Num(1)) return x;
    const Num common = big_gcd(x.top.to_big(), x.bottom.to_big(), limits);
    tick_divide(x.top, common, limits);
    tick_divide(x.bottom, common, limits);
    return {x.top / common, x.bottom / common};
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

static Num power(const Num &base, const Num &exponent, LastPower &last, Limits &limits) {  // exponent >= 0
    if (base.abs() <= Num(1)) return exponent.is_zero() ? Num(1) : exponent.is_odd() ? base : base.abs();
    return last.at(base, small_whole({exponent}), limits);
}

static ll small_count(const Num &x) {  // for the size of a table
    if (x.sign() < 0 || x > Num(100000000)) throw EvalError(Failure::TooLarge, "a number got far too large");
    return x.small();
}

// The ways to split n things into k groups of at least 2: S2(n, k) = k S2(n - 1, k) + (n - 1) S2(n - 2, k - 1). The last thing is in a group
// with others, or in a pair with one of the other n - 1.
static Num associated2(ll n, ll k, Limits &limits) {
    if (k < 0 || 2 * k > n) return 0;
    vector<BigInt> before(k + 1), now(k + 1);  // rows m - 2 and m - 1
    now[0] = 1;                               // m - 1 = 0
    for (ll m = 1; m <= n; m++) {
        vector<BigInt> next(k + 1);
        for (ll j = 1; j <= k && 2 * j <= m; j++) {
            next[j] = now[j] * j + before[j - 1] * (m - 1);
            limits.tick(1 + (ll)next[j].a.size());
        }
        before = std::move(now);
        now = std::move(next);
    }
    return now[k];
}

// ---- calculating ----

namespace {

// does it have a real number in it, outside a floor, round or ceiling?
bool is_real(const Node &node) {
    if (string("qrelsctSCP").find(node.kind) != string::npos) return true;
    if (string("fRU").find(node.kind) != string::npos) return false;
    for (const Node &part : node.parts)
        if (is_real(part)) return true;
    return false;
}

bool has_real(const Node &node) {  // anywhere
    if (string("qrelsctSCP").find(node.kind) != string::npos) return true;
    for (const Node &part : node.parts)
        if (has_real(part)) return true;
    return false;
}

// The work of evaluating one node, besides its arithmetic: about 20 ns, as one unit of work is about 1 ns
constexpr ll NODE_WORK = 20, REAL_NODE_WORK = 100;

// the only kinds of numbers in a series, where the others are functions of x
const string IN_SERIES = "0v!~+-*/^%fbFL";

// The indices that a value depends on, as bits
int indices_in(const Node &node) {
    if (node.kind == 'v') return 1 << node.number.small();
    int found = 0;
    const bool has_own = string("up|:").find(node.kind) != string::npos;  // an index for the last part
    for (size_t i = 0; i < node.parts.size(); i++) {
        const int inside = indices_in(node.parts[i]);
        found |= has_own && i + 1 == node.parts.size() ? inside & ~(1 << node.number.small()) : inside;
    }
    return found;
}

// How far a sum or product has got. The next one goes on from there if only its end is another, such as in
// sum(k=1,n,1/k) for the next n.
template <class Total>
struct Running {
    int needs = -1;    // the indices that the terms depend on, besides its own. -1 is for a new one
    Indices with;      // what they were
    Num first, last;
    Total total;

    // Can it go on? If not, it starts again from "empty".
    void go_on_or_start(const Node &node, const Indices &indices, const Num &from, const Num &to, const Total &empty) {
        bool same = needs >= 0 && first == from && last <= to;
        if (needs < 0) needs = indices_in(node.parts[2]) & ~(1 << node.number.small());
        for (size_t i = 0; i < indices.size() && same; i++) same = !(needs >> i & 1) || with[i] == indices[i];
        if (same) return;
        with = indices, first = from, last = from - 1, total = empty;
    }
};

// What the next value can use, for each node of the formula. Everything in it also holds after an error.
struct Memory {
    unordered_map<const Node *, LastFactorial> factorials;
    unordered_map<const Node *, LastBinomial> binomials;
    unordered_map<const Node *, pair<LastPower, LastPower>> powers;  // of the top and the bottom
    unordered_map<const Node *, Running<Fraction>> totals;
    unordered_map<const Node *, map<int, Running<Ball>>> real_totals;  // for each number of limbs
    StirlingRow cycles{true}, groups{false};
    struct Terms {
        ll asked = 0;
        vector<Num> listed;   // from the offset on
        map<ll, Num> others;
    };
    unordered_map<int, Terms> terms;  // of other sequences
};

struct Evaluation {
    Indices indices;  // n, and the k and j of the sums it is in
    Limits &limits;
    Memory &memory;
    bool in_series = false;

    Fraction exact(const Node &node) {
        limits.tick(NODE_WORK);
        if (in_series && IN_SERIES.find(node.kind) == string::npos)
            throw EvalError(Failure::Internal, "the formula has something that isn't a number");
        const vector<Node> &parts = node.parts;
        switch (node.kind) {
            case 'u':
            case 'p': return sum_or_product(node);
            case '|':
            case ':': return over_divisors(node);
            case 'f':
            case 'R':
            case 'U': return {floor_of(node)};
            case 'a': return {term((int)node.number.small(), small_whole(exact(parts[0])))};
            default: break;
        }
        vector<Fraction> x;
        for (const Node &part : parts) x.push_back(exact(part));
        switch (node.kind) {
            case '0': return {node.number};
            case 'v': return {indices[node.number.small()]};
            case '!': return {memory.factorials[&node].at(whole(x[0]), limits)};
            case '~': return {-x[0].top, x[0].bottom};
            case 'B': return {x[0].top.abs(), x[0].bottom};
            case 'g': return {x[0].top.sign(), 1};
            case '+': return add(x[0], x[1], limits);
            case '-': return add(x[0], {-x[1].top, x[1].bottom}, limits);
            case '*': return make_fraction(times(x[0].top, x[1].top, limits), times(x[0].bottom, x[1].bottom, limits), limits);
            case '/': return make_fraction(times(x[0].top, x[1].bottom, limits), times(x[0].bottom, x[1].top, limits), limits);
            case '^': {
                Num exponent = whole(x[1]);
                if (exponent.sign() < 0) {
                    exponent = -exponent;
                    swap(x[0].top, x[0].bottom);
                }
                auto &[of_top, of_bottom] = memory.powers[&node];
                return make_fraction(power(x[0].top, exponent, of_top, limits),
                                     power(x[0].bottom, exponent, of_bottom, limits), limits);
            }
            case '%': {
                Num value = whole(x[0]), divisor = whole(x[1]);
                if (divisor.sign() <= 0) throw EvalError(Failure::Internal, "the formula divides by 0 here");
                return {value - floor_divide(value, divisor, limits) * divisor};
            }
            case 'b': {
                Num upper = whole(x[0]);
                ll k = small_whole(x[1]);
                if (k < 0 || upper < Num(k)) return {0};  // also for a negative upper, where conventions differ
                if (Num(k) > upper - Num(k)) k = (upper - Num(k)).small();
                return {memory.binomials[&node].at(upper, k, limits)};
            }
            case 'F':
            case 'L': {  // F(-k) = (-1)^(k+1) F(k) and L(-k) = (-1)^k L(k)
                Num index = whole(x[0]);
                Num value = (node.kind == 'F' ? fibonacci : lucas)(index.abs(), limits);
                return {index.sign() < 0 && index.is_odd() == (node.kind == 'L') ? -value : value};
            }
            case 'Z': return {memory.cycles.at(small_count(whole(x[0])), small_whole(x[1]), limits)};
            case 'z': return {memory.groups.at(small_count(whole(x[0])), small_whole(x[1]), limits)};
            case 'Q': return {associated2(small_count(whole(x[0])), small_whole(x[1]), limits)};
            case 'D': {
                const Num value = whole(x[0]), base = whole(x[1]);
                if (value.sign() < 0 || base < Num(2)) throw EvalError(Failure::Internal, "digitsum needs n >= 0, b >= 2");
                return {digit_sum(value.to_big(), base.to_big(), limits)};
            }
            default:
                if (is_real(node)) throw EvalError(Failure::Internal, "a real number needs floor, round or ceiling");
                throw EvalError(Failure::Internal, "the formula has something that isn't a number");
        }
    }

    Num term(int id, ll index) {
        const NativeSequence *sequence = find_native(id);
        if (!sequence) throw EvalError(Failure::Internal, "the formula needs a sequence that isn't native");
        const ll place = index - sequence->offset;
        if (place < 0) throw EvalError(Failure::Internal, "the formula needs a term below the offset");
        Memory::Terms &terms = memory.terms[id];
        terms.asked++;
        if (place < (ll)terms.listed.size()) return terms.listed[place];
        if (auto found = terms.others.find(index); found != terms.others.end()) return found->second;
        // A list of all terms is worth it once it was asked for many of them.
        if (sequence->list && terms.asked > 8 && place / 32 <= terms.asked &&
            index <= min(*sequence->largest, sequence->list_up_to)) {
            try {
                terms.listed = sequence->list(min(*sequence->largest, index + place / 2 + 10), limits);
                return terms.listed.at(place);
            }
            catch (const EvalError &error) {
                if (error.kind != Failure::TooLarge) throw;  // maybe only the ones after it are too large
            }
        }
        return terms.others[index] = compute_native(*sequence, index, limits);
    }

    // a sum or product from parts[0] to parts[1] of parts[2]
    Fraction sum_or_product(const Node &node) {
        const bool is_sum = node.kind == 'u';
        const Num first = whole(exact(node.parts[0])), last = whole(exact(node.parts[1]));
        Running<Fraction> &running = memory.totals[&node];
        running.go_on_or_start(node, indices, first, last, {is_sum ? 0 : 1});
        Num &variable = indices[node.number.small()];
        const Num saved = variable;
        Fraction &total = running.total;
        for (variable = running.last + 1; variable <= last; variable = variable + 1) {
            const Fraction next = exact(node.parts[2]);
            if (is_sum) total = in_lowest_terms(add(total, next, limits), limits);
            else total = in_lowest_terms(make_fraction(times(total.top, next.top, limits),
                                                       times(total.bottom, next.bottom, limits), limits), limits);
            running.last = variable;
        }
        variable = saved;
        return total;
    }

    // a sum or product of parts[1] over the divisors of parts[0]
    Fraction over_divisors(const Node &node) {
        const bool is_sum = node.kind == '|';
        Num &variable = indices[node.number.small()];
        const Num saved = variable;
        const ll number = small_whole(exact(node.parts[0]));
        if (number < 1) throw EvalError(Failure::Internal, "the formula needs the divisors of a number below 1");
        vector<ll> divisors{1};
        for (const Factor &factor : factorize(number, limits)) {
            const size_t before = divisors.size();
            ll power = 1;
            for (int e = 1; e <= factor.exponent; e++) {
                power *= factor.prime;
                for (size_t i = 0; i < before; i++) divisors.push_back(divisors[i] * power);
            }
        }
        sort(divisors.begin(), divisors.end());
        Fraction total{is_sum ? 0 : 1};
        for (ll divisor : divisors) {
            variable = divisor;
            const Fraction next = exact(node.parts[1]);
            if (is_sum) total = in_lowest_terms(add(total, next, limits), limits);
            else total = in_lowest_terms(make_fraction(times(total.top, next.top, limits),
                                                       times(total.bottom, next.bottom, limits), limits), limits);
        }
        variable = saved;
        return total;
    }

    // floor, round or ceiling
    Num floor_of(const Node &node) {
        const Node &inside = node.parts[0];
        if (!in_series && is_real(inside)) return real_floor(node);
        const Fraction x = exact(inside);
        if (node.kind == 'f') return floor_divide(x.top, x.bottom, limits);
        if (node.kind == 'U') return -floor_divide(-x.top, x.bottom, limits);
        return floor_divide(x.top * 2 + x.bottom, x.bottom * 2, limits);  // x + 1/2
    }

    // the same with real numbers, with more and more limbs until it is certain
    Num real_floor(const Node &node) {
        const Node &inside = node.parts[0];
        const bool is_root = inside.kind == 'q' || inside.kind == 'r' && !is_real(inside.parts[1]);
        if (node.kind == 'f' && is_root && !is_real(inside.parts[0])) {
            // floor(x^(1/m)) = floor(floor(x)^(1/m))
            const Fraction x = exact(inside.parts[0]);
            const Num whole_part = floor_divide(x.top, x.bottom, limits);
            const ll m = inside.kind == 'q' ? 2 : small_whole(exact(inside.parts[1]));
            if (m < 1 || m > 1000) throw EvalError(Failure::Internal, "the formula takes a root that isn't from 1 to 1000");
            if (whole_part.sign() < 0)
                throw EvalError(Failure::Internal, inside.kind == 'q'
                                                       ? "the formula takes the square root of a negative number"
                                                       : "the formula takes a root of a negative number");
            return big_root(whole_part.to_big(), m, limits);
        }
        for (int limbs = 2;;) {
            int next = 2 * limbs;
            try {
                const Reals reals(limbs, limits);
                Ball x = approximate(inside, reals);
                if (node.kind == 'R') x = reals.plus(x, reals.fraction(1, 2));
                if (node.kind == 'U') x = reals.negative(x);
                if (optional<BigInt> result = reals.floor(x)) return node.kind == 'U' ? -*result : *result;
                // A radius of r limbs needs about r more, such as for exp(n) with many digits before the point.
                next = std::max(next, limbs + (int)x.radius.a.size() + 1);
            }
            catch (const NeedsMorePrecision &) {
            }
            limits.check_time();
            limbs = next;
        }
    }

    Ball approximate(const Node &node, const Reals &reals) {
        limits.tick(REAL_NODE_WORK);
        if (!is_real(node)) {
            const Fraction x = exact(node);
            return reals.fraction(x.top.to_big(), x.bottom.to_big());
        }
        const vector<Node> &parts = node.parts;
        if (node.kind == 'u') {
            const Num first = whole(exact(parts[0])), last = whole(exact(parts[1]));
            Running<Ball> &running = memory.real_totals[&node][reals.limbs];
            running.go_on_or_start(node, indices, first, last, {0, 0});
            Num &variable = indices[node.number.small()];
            const Num saved = variable;
            for (variable = running.last + 1; variable <= last; variable = variable + 1) {
                running.total = reals.plus(running.total, approximate(parts[2], reals));
                running.last = variable;
            }
            variable = saved;
            return running.total;
        }
        if (node.kind == '^') {
            const ll exponent = small_whole(exact(parts[1]));
            const Ball base = approximate(parts[0], reals), result = reals.power(base, std::abs(exponent));
            return exponent >= 0 ? result : reals.divided(reals.fraction(1, 1), result);
        }
        if (node.kind == 'P') return reals.pi();
        vector<Ball> x;
        for (const Node &part : parts) x.push_back(approximate(part, reals));
        switch (node.kind) {
            case '~': return reals.negative(x[0]);
            case '+': return reals.plus(x[0], x[1]);
            case '-': return reals.minus(x[0], x[1]);
            case '*': return reals.times(x[0], x[1]);
            case '/': return reals.divided(x[0], x[1]);
            case 'q': return reals.sqrt(x[0]);
            case 'r': return reals.root(x[0], small_whole(exact(parts[1])));
            case 'e': return reals.exp(x[0]);
            case 'l': return reals.log(x[0]);
            case 's': return reals.sin(x[0]);
            case 'c': return reals.cos(x[0]);
            case 't': return reals.divided(reals.sin(x[0]), reals.cos(x[0]));
            case 'S':
            case 'C': {  // (e^x -+ e^-x) / 2
                const Ball up = reals.exp(x[0]), down = reals.exp(reals.negative(x[0]));
                const Ball both = node.kind == 'S' ? reals.minus(up, down) : reals.plus(up, down);
                return reals.divided(both, reals.fraction(2, 1));
            }
            default: throw EvalError(Failure::Internal, "the formula has something that isn't a real number");
        }
    }
};

}  // namespace

Fraction calculate(const Node &node, const Indices &indices, Limits &limits) {
    Memory memory;
    return Evaluation{indices, limits, memory, true}.exact(node);
}

// ---- the table ----

NativeSequence formula_sequence(const string &formula, ll offset, const vector<Num> &first) {
    if (formula.empty()) throw runtime_error("the formula is missing");
    vector<Node> formulas;
    istringstream items(formula);
    for (string item; getline(items, item, '|');) formulas.push_back(read_expression(item, FORMULA_FUNCTIONS));

    NativeSequence sequence;
    sequence.offset = offset;
    sequence.given = (ll)first.size();
    sequence.from_oeis = true;
    string text = formula;
    for (size_t bar; (bar = text.find('|')) != string::npos;) text.replace(bar, 1, " or ");
    sequence.method = "a(n) = " + text + ", with exact fractions.";
    if (formulas.size() > 1)
        sequence.method += " Which one depends on n mod " + std::to_string(formulas.size()) + " = 0, 1, and so on.";
    if (text.find("F(") != string::npos || text.find("L(") != string::npos)
        sequence.method += " F(n) and L(n) are Fibonacci and Lucas numbers.";
    bool real = false;
    for (const Node &node : formulas) real |= has_real(node);
    if (real) sequence.method += " Real numbers in it get a bound on their error, and more digits until the result is certain.";
    auto compute = [=](const Num &n, Memory &memory, Limits &limits) {
        if (n - Num(offset) < Num((ll)first.size())) return first[(n - Num(offset)).small()];
        Num which = n % Num((ll)formulas.size());
        if (which.sign() < 0) which = which + (ll)formulas.size();
        Num value = whole(Evaluation{{n}, limits, memory}.exact(formulas[which.small()]));
        limits.check_digits((double)value.digits());
        return value;
    };
    // The memory refers to the nodes of the formula, so both need the same copy of them.
    const auto shared = make_shared<const decltype(compute)>(std::move(compute));
    sequence.compute = [shared](const Num &n, Limits &limits) {
        Memory memory;
        return (*shared)(n, memory, limits);
    };
    sequence.remembering = [shared]() -> ComputeOne {
        return [shared, memory = make_shared<Memory>()](const Num &n, Limits &limits) { return (*shared)(n, *memory, limits); };
    };
    return sequence;
}

// A row such as A005517,1,formula,,,1 2,3*5^((n-3)/3)|5^((n-1)/3)|9*5^((n-5)/3)
// The first terms are those before the formula starts. With | there are several, for n mod 2, 3, ... = 0, 1, ...
// The column of coefficients can have the largest n, as in A001146,0,formula,,30,,2^(2^n)
NativeSequence read_formula(const TableRow &row) {
    if (!row.status.empty()) throw runtime_error("a formula has no status");
    const string &text = row.coefficients;
    if (text.find_first_not_of("0123456789") != string::npos) throw runtime_error("the largest n isn't a number");
    const vector<Num> largest = read_numbers(text);
    if (!largest.empty() && (!largest[0].is_small() || largest[0] < Num(row.offset)))
        throw runtime_error("the largest n of a formula is too small or too large");
    NativeSequence sequence = formula_sequence(row.formula, row.offset, read_numbers(row.first_terms));
    if (!largest.empty()) sequence.largest = largest[0].small();
    return sequence;
}
