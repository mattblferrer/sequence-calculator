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
//   a(n-1)                              an earlier term of the sequence itself: then the formula is a recurrence
// Everything is exact: a value on the way can be a fraction, but not a(n).
//
// Inside floor, round and ceiling, there can also be real numbers: sqrt, root(x,m) for the m-th root, exp, log, sin,
// cos, tan, sinh, cosh and pi.
// They are computed with a bound on the error (reals.cpp), more precisely until the result is certain.
//
// A recurrence starts from the first terms, and calculates all others in order. If it only has terms such as a(n-1) and
// a(n-3), a fixed distance back, then older ones aren't kept. And if it only has terms such as a(floor(n/2)), it goes down
// from n instead, so n can be as large as for a formula.

#include <algorithm>
#include <map>
#include <sstream>

#include "native/expressions.hpp"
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
    if (a.is_small() || b.is_small()) {  // the same work and limit as big_mul, but without copying the long number
        const Num &longer = a.is_small() ? b : a;
        limits.check_digits((double)longer.digits());
        limits.tick(1 + longer.limbs());
        return a * b;
    }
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

static Num power(const Num &base, const Num &exponent, Limits &limits) {  // exponent >= 0
    if (base.abs() <= Num(1)) return exponent.is_zero() ? Num(1) : exponent.is_odd() ? base : base.abs();
    return big_pow(base.to_big(), small_whole({exponent}), limits);
}

static ll small_count(const Num &x) {  // for the size of a table
    if (x.sign() < 0 || x > Num(100000000)) throw EvalError(Failure::TooLarge, "a number got far too large");
    return x.small();
}

// |s(n, k)|, the permutations of n things with k cycles: c(n, k) = c(n - 1, k - 1) + (n - 1) c(n - 1, k)
static Num stirling1(ll n, ll k, Limits &limits) {
    if (k < 0 || k > n) return 0;
    vector<BigInt> row(k + 1);
    row[0] = 1;
    for (ll m = 1; m <= n; m++)
        for (ll j = min(m, k); j >= 0; j--) {
            row[j] = row[j] * (m - 1) + (j > 0 ? row[j - 1] : BigInt(0));
            limits.tick(1 + (ll)row[j].a.size());
        }
    return row[k];
}

// S(n, k), the ways to split n things into k groups: S(n, k) = S(n - 1, k - 1) + k S(n - 1, k)
static Num stirling2(ll n, ll k, Limits &limits) {
    if (k < 0 || k > n) return 0;
    vector<BigInt> row(k + 1);
    row[0] = 1;
    for (ll m = 1; m <= n; m++)
        for (ll j = min(m, k); j >= 0; j--) {
            row[j] = row[j] * j + (j > 0 ? row[j - 1] : BigInt(0));
            limits.tick(1 + (ll)row[j].a.size());
        }
    return row[k];
}

// The same with groups of at least 2: S2(n, k) = k S2(n - 1, k) + (n - 1) S2(n - 2, k - 1). The last thing is in a group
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

struct Evaluation {
    Indices indices;  // n, and the k and j of the sums it is in
    Limits &limits;
    bool in_series = false;
    map<pair<int, ll>, Num> terms = {};  // of other sequences, as a formula often needs the same one many times
    const vector<Num> *earlier = nullptr;  // for a recurrence, the terms from the offset to n - 1
    ll offset = 0;
    function<Num(ll)> find_earlier = nullptr;  // or how to calculate one of them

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
            case 'T': return {earlier_term(small_whole(exact(parts[0])))};
            default: break;
        }
        array<Fraction, 2> x;  // none of the others has more
        for (size_t i = 0; i < parts.size(); i++) x[i] = exact(parts[i]);
        switch (node.kind) {
            case '0': return {node.number};
            case 'v': return {indices[node.number.small()]};
            case '!': return {factorial(whole(x[0]), limits)};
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
                return make_fraction(power(x[0].top, exponent, limits), power(x[0].bottom, exponent, limits), limits);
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
                return {binomial(upper.to_big(), k, limits)};
            }
            case 'F':
            case 'L': {  // F(-k) = (-1)^(k+1) F(k) and L(-k) = (-1)^k L(k)
                Num index = whole(x[0]);
                Num value = (node.kind == 'F' ? fibonacci : lucas)(index.abs(), limits);
                return {index.sign() < 0 && index.is_odd() == (node.kind == 'L') ? -value : value};
            }
            case 'Z': return {stirling1(small_count(whole(x[0])), small_whole(x[1]), limits)};
            case 'z': return {stirling2(small_count(whole(x[0])), small_whole(x[1]), limits)};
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
        auto found = terms.find({id, index});
        if (found != terms.end()) return found->second;
        const NativeSequence *sequence = find_native(id);
        if (!sequence) throw EvalError(Failure::Internal, "the formula needs a sequence that isn't native");
        if (index < sequence->offset) throw EvalError(Failure::Internal, "the formula needs a term below the offset");
        return terms[{id, index}] = compute_native(*sequence, index, limits);
    }

    Num earlier_term(ll index) const {
        if (index < offset) throw EvalError(Failure::Internal, "the recurrence needs a term below the offset");
        if (find_earlier && Num(index) < indices[0]) return find_earlier(index);
        if (!earlier || index - offset >= (ll)earlier->size())
            throw EvalError(Failure::Internal, "the recurrence needs a term that isn't known yet");
        return (*earlier)[index - offset];
    }

    // a sum or product from parts[0] to parts[1] of parts[2]
    Fraction sum_or_product(const Node &node) {
        const bool is_sum = node.kind == 'u';
        Num &variable = indices[node.number.small()];
        const Num saved = variable, first = whole(exact(node.parts[0])), last = whole(exact(node.parts[1]));
        Fraction total{is_sum ? 0 : 1};
        for (variable = first; variable <= last; variable = variable + 1) {
            const Fraction next = exact(node.parts[2]);
            if (is_sum) total = in_lowest_terms(add(total, next, limits), limits);
            else total = in_lowest_terms(make_fraction(times(total.top, next.top, limits),
                                                       times(total.bottom, next.bottom, limits), limits), limits);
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
            const Num whole_part = floor_of({'f', 0, {inside.parts[0]}});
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
            Num &variable = indices[node.number.small()];
            const Num saved = variable, last = whole(exact(parts[1]));
            Ball total{0, 0};
            for (variable = whole(exact(parts[0])); variable <= last; variable = variable + 1)
                total = reals.plus(total, approximate(parts[2], reals));
            variable = saved;
            return total;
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
    return Evaluation{indices, limits, true}.exact(node);
}

// One or more formulas. With several, which one depends on n mod 2, 3, ... = 0, 1, ...
static vector<Node> read_formulas(const string &text) {
    if (text.empty()) throw runtime_error("the formula is missing");
    vector<Node> formulas;
    istringstream items(text);
    for (string item; getline(items, item, '|');) formulas.push_back(read_expression(item, FORMULA_FUNCTIONS));
    return formulas;
}

static const Node &formula_for(const vector<Node> &formulas, const Num &n) {
    Num which = n % Num((ll)formulas.size());
    if (which.sign() < 0) which = which + (ll)formulas.size();
    return formulas[which.small()];
}

// ---- recurrences ----

// How many terms back a recurrence needs, if it is always a fixed number. Otherwise nothing.
static optional<ll> terms_back(const Node &node) {
    if (node.kind == 'T') {
        const Node &index = node.parts[0];  // n-c for a whole number c
        const bool fixed = index.kind == '-' && index.parts[0].kind == 'v' && index.parts[0].number.is_zero() &&
                           index.parts[1].kind == '0' && index.parts[1].number.is_small();
        if (!fixed) return nullopt;
        return index.parts[1].number.small();
    }
    ll most = 0;
    for (const Node &part : node.parts) {
        const optional<ll> needed = terms_back(part);
        if (!needed) return nullopt;
        most = max(most, *needed);
    }
    return most;
}

static bool is_recurrence(const Node &node) {
    return node.kind == 'T' ||
           any_of(node.parts.begin(), node.parts.end(), [](const Node &part) { return is_recurrence(part); });
}

bool is_recurrence(const string &formula) {
    const vector<Node> formulas = read_formulas(formula);
    return any_of(formulas.begin(), formulas.end(), [](const Node &node) { return is_recurrence(node); });
}

// Is every earlier term about n / 2 or further back, such as a(floor(n/2)), a(ceiling((n-1)/3)) or a(n/2)?
static bool only_jumps(const Node &node) {
    const auto is_n = [](const Node &x) { return x.kind == 'v' && x.number.is_zero(); };
    if (node.kind == 'T') {
        const Node *index = &node.parts[0];
        if (index->kind == 'f' || index->kind == 'U') index = &index->parts[0];
        if (index->kind != '/' || index->parts[1].kind != '0' || index->parts[1].number < Num(2)) return false;
        const Node &top = index->parts[0];
        return is_n(top) || (top.kind == '-' && is_n(top.parts[0]) && top.parts[1].kind == '0');
    }
    return all_of(node.parts.begin(), node.parts.end(), only_jumps);
}

namespace {

struct Recurrence {
    static constexpr ll MOST_LIMBS = 50000000;  // of all terms that are kept, 200 MB

    vector<Node> formulas;
    ll offset;
    vector<Num> first;
    optional<ll> back;  // see terms_back

    Evaluation start(const vector<Num> &earlier, Limits &limits) const {
        Evaluation evaluation{{}, limits};
        evaluation.earlier = &earlier;
        evaluation.offset = offset;
        return evaluation;
    }

    // the term after the earlier ones
    Num next(Evaluation &evaluation, Limits &limits) const {
        const ll n = offset + (ll)evaluation.earlier->size();
        evaluation.indices = {n};
        Num value = whole(evaluation.exact(formula_for(formulas, n)));
        limits.check_digits((double)value.digits());
        return value;
    }

    // the terms up to n. Without "all", only the last one is certain to be there.
    vector<Num> terms(ll n, bool all, Limits &limits) const {
        const size_t count = (size_t)(n - offset + 1);
        vector<Num> found(first.begin(), first.begin() + (ptrdiff_t)min(count, first.size()));
        Evaluation evaluation = start(found, limits);
        ll limbs = 0;
        while (found.size() < count) {
            Num value = next(evaluation, limits);
            limbs += value.limbs();
            found.push_back(std::move(value));
            if (!all && back && (ll)found.size() > *back) {
                Num &unused = found[found.size() - 1 - (size_t)*back];
                limbs -= unused.limbs();
                unused = 0;
            }
            if (limbs > MOST_LIMBS) throw EvalError(Failure::TooLarge, "the terms before it need too much memory");
        }
        return found;
    }

    // a(n) for a recurrence that only jumps, from the few terms that it needs
    Num by_jumps(ll n, map<ll, Num> &known, Limits &limits) const {
        if (n - offset < (ll)first.size()) return first[(size_t)(n - offset)];
        if (const auto found = known.find(n); found != known.end()) return found->second;
        Evaluation evaluation{{n}, limits};
        evaluation.offset = offset;
        evaluation.find_earlier = [&](ll index) { return by_jumps(index, known, limits); };
        Num value = whole(evaluation.exact(formula_for(formulas, n)));
        limits.check_digits((double)value.digits());
        return known[n] = value;
    }
};

}  // namespace

static Recurrence make_recurrence(vector<Node> formulas, ll offset, const vector<Num> &first) {
    optional<ll> back = 0;
    for (const Node &node : formulas) {
        const optional<ll> needed = terms_back(node);
        back = back && needed ? optional(max(*back, *needed)) : nullopt;
    }
    return {std::move(formulas), offset, first, back};
}

vector<optional<Num>> terms_from_known(const string &formula, ll offset, const vector<Num> &known, size_t count,
                                       Limits &limits) {
    const Recurrence recurrence = make_recurrence(read_formulas(formula), offset, {});
    vector<optional<Num>> values;
    vector<Num> earlier;
    Evaluation evaluation = recurrence.start(earlier, limits);
    for (size_t i = 0; i < count; i++) {
        try {
            values.push_back(recurrence.next(evaluation, limits));
        }
        catch (const EvalError &error) {
            if (error.kind == Failure::Time) throw;
            values.push_back(nullopt);
        }
        earlier.push_back(known.at(i));
    }
    return values;
}

// ---- the table ----

NativeSequence formula_sequence(const string &formula, ll offset, const vector<Num> &first) {
    const vector<Node> formulas = read_formulas(formula);
    const bool recurrence = is_recurrence(formula), jumps = all_of(formulas.begin(), formulas.end(), only_jumps);

    NativeSequence sequence;
    sequence.offset = offset;
    sequence.given = (ll)first.size();
    sequence.from_oeis = true;
    string text = formula;
    for (size_t bar; (bar = text.find('|')) != string::npos;) text.replace(bar, 1, " or ");
    sequence.method = "a(n) = " + text + (!recurrence ? ", with exact fractions."
                                        : jumps    ? ", from the few terms that this needs."
                                                   : ", step by step from the first terms.");
    if (formulas.size() > 1)
        sequence.method += " Which one depends on n mod " + std::to_string(formulas.size()) + " = 0, 1, and so on.";
    if (text.find("F(") != string::npos || text.find("L(") != string::npos)
        sequence.method += " F(n) and L(n) are Fibonacci and Lucas numbers.";
    bool real = false;
    for (const Node &node : formulas) real |= has_real(node);
    if (real) sequence.method += " Real numbers in it get a bound on their error, and more digits until the result is certain.";
    if (recurrence) {
        const auto rule = make_shared<const Recurrence>(make_recurrence(formulas, offset, first));
        if (jumps) {
            sequence.largest = ANY_64_BIT;
            sequence.compute = [rule](const Num &n, Limits &limits) {
                map<ll, Num> known;
                return rule->by_jumps(n.small(), known, limits);
            };
            return sequence;
        }
        sequence.compute = [rule](const Num &n, Limits &limits) {
            if (!n.is_small()) throw EvalError(Failure::TooLarge, "a recurrence can't go that far");
            return rule->terms(n.small(), false, limits).back();
        };
        sequence.list = [rule](ll n, Limits &limits) { return rule->terms(n, true, limits); };
        sequence.slow_alone = true;
        return sequence;
    }
    sequence.compute = [=](const Num &n, Limits &limits) {
        if (n - Num(offset) < Num((ll)first.size())) return first[(n - Num(offset)).small()];
        Num value = whole(Evaluation{{n}, limits}.exact(formula_for(formulas, n)));
        limits.check_digits((double)value.digits());
        return value;
    };
    return sequence;
}

// A row such as A005517,1,formula,,,1 2,3*5^((n-3)/3)|5^((n-1)/3)|9*5^((n-5)/3)
// The first terms are those before the formula starts. With | there are several, for n mod 2, 3, ... = 0, 1, ...
// The column of coefficients can have the largest n, as in A001146,0,formula,,30,,2^(2^n)
// A recurrence needs both, as in A000153,0,formula,,20000,0 1,n*a(n-1)+(n-2)*a(n-2)
NativeSequence read_formula(const TableRow &row) {
    if (!row.status.empty()) throw runtime_error("a formula has no status");
    const string &text = row.coefficients;
    if (text.find_first_not_of("0123456789") != string::npos) throw runtime_error("the largest n isn't a number");
    const vector<Num> largest = read_numbers(text);
    if (!largest.empty() && (!largest[0].is_small() || largest[0] < Num(row.offset)))
        throw runtime_error("the largest n of a formula is too small or too large");
    NativeSequence sequence = formula_sequence(row.formula, row.offset, read_numbers(row.first_terms));
    if (!largest.empty()) sequence.largest = largest[0].small();
    else if (sequence.list) throw runtime_error("a recurrence needs a largest n");
    return sequence;
}
