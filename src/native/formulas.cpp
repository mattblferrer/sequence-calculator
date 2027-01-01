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
//   maxof(k=1,n,y), minof(k=1,n,y)      the largest and the smallest y, if there is any
//   sumdiv(k,n,y), proddiv(k,n,y)      y for each divisor k of n >= 1; also with j
//   sumprimes(x,y), prodprimes(x,y)     y for each prime p that divides x >= 1, where p^e is the highest power of p in it, and
//                                       p is the r-th of these primes. For example, sumprimes(n,p*e) is A001414(n)
//   maxprimes(x,y), minprimes(x,y)      the largest and the smallest of these y, or 0 for x = 1
//   maxdiv(k,n,y), mindiv(k,n,y)        the same for each divisor k of n >= 1
//   gcdof(k=1,n,y), lcmof(k=1,n,y)      the greatest common divisor and the least common multiple of y for k from 1 to n
//   gcddiv(k,n,y), lcmdiv(k,n,y)        the same for each divisor k of n, and gcdprimes(x,y) and lcmprimes(x,y) for each
//                                       prime in x. The gcd of no numbers is 0, and their lcm is 1
//   sumtotient(k,x,y)                   the sum of y for each k with phi(k) = x, so sumtotient(k,n,1) is A014197(n)
//   maxtotient(k,x,y), mintotient(k,x,y)      the largest and the smallest of these y, or 0 if there is no such k
//   factorizations(k,x,y)               the ways to write x as a product of factors k > 1, in any order, if there are y kinds of the
//                                       factor k. So factorizations(k,n,A008966(k)) counts those with squarefree factors. For
//                                       y < 0, there are -y kinds, and each of these factors changes the sign of the way
//   strictfactorizations(k,x,y)         the same if all factors are different, and
//   orderedfactorizations(k,x,y)        if their order matters
//   fittingfactorizations(j,k,x,c)      how many have the condition c for each two factors j <= k, also if both are the same
//   divisorsets(k,x,m,y)                how many sets of divisors k of x have values y >= 0 that add up to m. Those with y = 0 are
//                                       left out before, so divisorsets(k,n,n,if(k<n,k,0)) > 0 if n is pseudoperfect
//   divisorsums(k,x,y)                  how many different sums these sets have, with 0 for the empty set
//   order(x,m)                          the multiplicative order of x mod m, for coprime x and m
//   abs(x), sign(x)                     sign(x) is -1, 0 or 1
//   numerator(x), denominator(x)        of a fraction in lowest terms
//   A000040(n)                          a term of a sequence that is native itself
//   gcd(x,y), max(x,y), min(x,y), xor(x,y), bitor(x,y), bitand(x,y)
//   powmod(x,e,m)                       x^e mod m, in [0, m), for e >= 0 and 1 <= m < 2^63
//   issquare(x)                         1 if x is the square of a whole number, otherwise 0
//   concat(x,y)                         the decimal digits of x, and then those of y
//   rebase(x,b,c)                       the digits of x in base b, read in base c
//   sumdigits(k,x,b,y), proddigits(k,x,b,y)      y for each digit k of x in base b
//   a(n-1)                              an earlier term of the sequence itself: then the formula is a recurrence
//   T(n-1,k)                            an earlier entry of a triangle or array, see triangle_formulas.hpp
// Conditions are x=y, x<>y, x<y, x<=y, x>y and x>=y, which are 1 or 0. They can be anywhere, but are mostly for these:
//   if(c,x,y)                           x if the condition c is true, otherwise y. Only one of them is calculated
//   and(c,d), or(c,d), not(c), isprime(x)
//   least(k=x,c), greatest(k=x,c)       the first k = x, x + 1, ... with c, or k = x, x - 1, ...
//   nth(k=x,m,c)                        the m-th k = x, x + 1, ... with c
// Some are about all earlier terms, so they make a recurrence too:
//   count(x), used(x), last(x)          how many of them are x, whether one is, and the place of the last one, or 0
//   before(x)                           the place of the one before that, or 0
//   complement(m)                       the m-th number of 1, 2, 3, ... that isn't in an increasing sequence
//   ways(x,i<=j,y)                      for how many earlier i <= j the value y is x, such as a(i)*a(j)-1. Up to 4
//                                       indices, with < or <= between them, or : for any order
// x^y%m doesn't calculate x^y if x, y and m fit in 64 bits.
//
// The x of sumprimes can be a large product, power, factorial or binomial coefficient, such as (2*n)!/n!: its primes come
// from those of its parts. If its value has to be factored, it may only have one prime above 10^5 or so, or two below 2^63.
//
// Everything is exact: a value on the way can be a fraction, but not a(n).
//
// Sums, products and other ranges calculate many values at once (formula_blocks.cpp), put fractions together in halves
// (fractions.cpp), or don't calculate each term at all (ratio_sums.cpp).
//
// Inside floor, round and ceiling, there can also be real numbers: sqrt, root(x,m) for the m-th root, exp, log, sin,
// cos, tan, sinh, cosh and pi.
// They are computed with a bound on the error (reals.cpp), more precisely until the result is certain.
//
// A recurrence starts from the first terms, and calculates all others in order. If it only has terms such as a(n-1) and
// a(n-3), a fixed distance back, then older ones aren't kept. And if it only has terms such as a(floor(n/2)), it goes down
// from n instead, so n can be as large as for a formula.

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <sstream>
#include <unordered_map>

#include "native/digit_tools.hpp"
#include "native/divisor_sets.hpp"
#include "native/expressions.hpp"
#include "native/formula_blocks.hpp"
#include "native/formula_memory.hpp"
#include "native/fractions.hpp"
#include "native/ratio_sums.hpp"
#include "native/reals.hpp"
#include "native/tools.hpp"
#include "native/triangle_formulas.hpp"
#include "num/big_math.hpp"

using namespace exact_fractions;

const vector<FunctionName> NUMBER_FUNCTIONS{{"floor(", 'f'}, {"F(", 'F'}, {"L(", 'L'}, {"binomial(", 'b', ","}};

const vector<FunctionName> FORMULA_FUNCTIONS = [] {
    vector<FunctionName> all = NUMBER_FUNCTIONS;
    const vector<FunctionName> more{
        {"round(", 'R'},         {"ceiling(", 'U'},       {"stirling1(", 'Z', ","}, {"stirling2(", 'z', ","},
        {"associated2(", 'Q', ","}, {"digitsum(", 'D', ","}, {"sqrt(", 'q'},         {"exp(", 'e'},
        {"log(", 'l'},           {"sinh(", 'S'},          {"cosh(", 'C'},         {"sin(", 's'},
        {"cos(", 'c'},           {"tan(", 't'},           {"abs(", 'B'},          {"sign(", 'g'},         {"root(", 'r', ","},
        {"if(", 'I', ",,"},      {"and(", 'K', ","},      {"or(", 'O', ","},      {"not(", 'N'},          {"isprime(", 'i'},
        {"count(", '#'},         {"used(", 'h'},          {"last(", 'y'},          {"before(", 'j'},         {"complement(", 'H'},   {"gcd(", 'G', ","},
        {"max(", 'M', ","},      {"min(", 'm', ","},      {"xor(", 'E', ","},     {"bitor(", 'V', ","},   {"bitand(", 'n', ","},
        {"numerator(", '1'},     {"denominator(", '3'},    {"concat(", 'J', ","},   {"rebase(", 'd', ",,"},
        {"order(", '`', ","},    {"powmod(", '@', ",,"},   {"issquare(", '\\'}};
    all.insert(all.end(), more.begin(), more.end());
    return all;
}();

// the entries of a triangle can also have earlier ones, such as T(n-1,k)
static const vector<FunctionName> &entry_functions() {
    static const vector<FunctionName> all = [] {
        vector<FunctionName> functions = FORMULA_FUNCTIONS;
        functions.push_back({"T(", '2', ","});
        return functions;
    }();
    return all;
}

// ---- whole numbers ----

static Num floor_divide(const Num &a, const Num &b, Limits &limits) {  // b > 0
    tick_divide(a, b, limits);
    Num result = a / b;
    return (a % b).sign() < 0 ? result - 1 : result;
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

bool has_real(const Node &node) {  // anywhere
    if (string("qrelsctSCP").find(node.kind) != string::npos) return true;
    for (const Node &part : node.parts)
        if (has_real(part)) return true;
    return false;
}

// The work of evaluating one node, besides its arithmetic: about 20 ns, as one unit of work is about 1 ns
constexpr ll NODE_WORK = 20, SMALL_NODE_WORK = 4, REAL_NODE_WORK = 100;

// the kinds that Evaluation::small() calculates from the values of all their parts
bool is_with_small(char kind) {
    static const array<bool, 256> all = [] {
        array<bool, 256> found{};
        for (unsigned char c : string("+-*/%^<=~BgNGMmEVnihjy#TaD2`@\\,")) found[c] = true;
        return found;
    }();
    return all[(unsigned char)kind];
}

constexpr size_t MOST_WAYS = 10000000;      // different values in ways(), about 500 MB

// the only kinds of numbers in a series, where the others are functions of x
const string IN_SERIES = "0v!~+-*/^%fbFL";

// ---- what a recurrence remembers about its terms ----

// How often each number is one of them, and where it was last
class Seen {
public:
    struct Place {
        ll count = 0, last = 0, before = 0;
    };

    // goes on with those that are new. There can't be fewer than before.
    void update(const vector<Num> &terms, ll offset, Limits &limits) {
        for (; indexed < terms.size(); indexed++) {
            const Num &term = terms[indexed];
            Place &place = term.is_small() ? small[term.small()] : large[term.to_big().to_string()];
            if (!place.count && term > Num(0) && term <= Num(examined)) broken = true;
            place.count++;
            place.before = place.last;
            place.last = offset + (ll)indexed;
            limits.tick(50 + 20 * term.limbs());
        }
    }
    Place operator[](const Num &value) const {
        if (value.is_small()) {
            const auto found = small.find(value.small());
            return found == small.end() ? Place{} : found->second;
        }
        const auto found = large.find(value.to_big().to_string());
        return found == large.end() ? Place{} : found->second;
    }
    // the number of rank m in 1, 2, 3, ... without the terms
    ll complement(ll m, Limits &limits) {
        if (m < 1) throw EvalError(Failure::Internal, "the complement starts at 1");
        if (broken) {  // while a recurrence is only tried, the next terms can still be right
            broken = false;
            others.clear();
            examined = 0;
            throw EvalError(Failure::Internal, "a later term is in the complement");
        }
        while ((ll)others.size() < m) {
            examined++;
            if (!small.count(examined)) others.push_back(examined);
            limits.tick(20);
        }
        return others[(size_t)m - 1];
    }
    // the first number from "start" on that isn't a term yet. Terms are only added, so it goes on from the last time.
    ll first_unused(ll start, Limits &limits) {
        ll &at = unused.try_emplace(start, start).first->second;
        for (; small.count(at); at++) limits.tick(20);
        return at;
    }

private:
    size_t indexed = 0;
    unordered_map<ll, Place> small;
    map<string, Place> large;
    vector<ll> others;
    ll examined = 0;
    bool broken = false;  // is there a new term among the numbers that were examined for the complement?
    map<ll, ll> unused;
};

// functions such as used(x), whose values change when there are more terms
bool needs_all_terms(const Node &node) { return string("#hyjHo").find(node.kind) != string::npos; }

bool is_over_primes(const Node &node) { return node.kind >= '4' && node.kind <= '9'; }

constexpr int NEW_TERMS = 1 << 30;  // for a value that isn't the same anymore when there are more terms

// The indices that a value depends on, as bits, and maybe NEW_TERMS
int indices_in(const Node &node) {
    if (node.kind == 'v') return 1 << node.number.small();
    int found = needs_all_terms(node) ? NEW_TERMS : 0;
    if (node.kind == FITTING_FACTORS)
        return indices_in(node.parts[0]) | (indices_in(node.parts[2]) & ~(1 << node.number.small() | 1 << node.parts[1].number.small()));
    if (is_over_primes(node)) return indices_in(node.parts[0]) | (indices_in(node.parts[1]) & ~(7 << PRIME_INDEX));
    const bool has_own = string("up|:;.][Wwk{}()>?_\"'\1\2\3\5\6").find(node.kind) != string::npos;  // an index for the last part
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
    ll enough_terms = 40;  // from how many terms on sum_of_ratios() may be worth it

    // Can it go on? If not, it starts again from "empty".
    void go_on_or_start(const Node &node, const Indices &indices, const Num &from, const Num &to, const Total &empty) {
        bool same = needs >= 0 && !(needs & NEW_TERMS) && first == from && last <= to;
        if (needs < 0) needs = indices_in(node.parts[2]) & ~(1 << node.number.small());
        for (size_t i = 0; i < indices.size() && same; i++) same = !(needs >> i & 1) || with[i] == indices[i];
        if (same) return;
        with = indices, first = from, last = from - 1, total = empty;
    }
};

// The last number that nth(k=1,m,c) found. The one for a larger m comes after it.
struct RunningSearch {
    int needs = -1;  // as in Running
    Indices with;
    Num start, found;
    ll rank = 0;  // of the one that was found. 0: nothing yet

    bool goes_on(const Node &node, const Indices &indices, const Num &from, ll wanted) {
        if (needs < 0) needs = indices_in(node.parts[2]) & ~(1 << node.number.small());
        bool same = rank > 0 && rank <= wanted && !(needs & NEW_TERMS) && start == from;
        for (size_t i = 0; i < indices.size() && same; i++) same = !(needs >> i & 1) || with[i] == indices[i];
        return same;
    }
};

// The primes in a number and their exponents, which can be negative for one in the denominator
using Exponents = map<Num, ll>;

// What the next value can use, for each node of the formula. Everything in it also holds after an error.
struct Memory {
    explicit Memory(const FindSequence &find = find_native): others(find) {}

    OtherTerms others;
    unordered_map<const Node *, LastFactorial> factorials;
    unordered_map<const Node *, LastBinomial> binomials;
    unordered_map<const Node *, pair<LastPower, LastPower>> powers;  // of the top and the bottom
    unordered_map<const Node *, Running<Fraction>> totals;
    unordered_map<const Node *, map<int, Running<Ball>>> real_totals;  // for each number of limbs
    unordered_map<const Node *, RunningSearch> searches;
    unordered_map<const Node *, Running<Exponents>> exponents;  // of a product
    vector<ll> primes;  // all up to primes_to
    ll primes_to = 0;
    StirlingRow cycles{true}, groups{false};
};

struct Evaluation {
    Indices indices;  // n, and the k and j of the sums it is in
    Limits &limits;
    Memory &memory;
    bool in_series = false;
    const vector<Num> *earlier = nullptr;  // for a recurrence, the terms from the offset to n - 1
    ll offset = 0;
    function<Num(ll)> find_earlier = nullptr;  // or how to calculate one of them
    Seen seen = {};
    struct Ways {
        ll indexed;  // the terms up to this one are in the counts
        unordered_map<ll, ll> counts;
        bool all_small = true;
    };
    map<const Node *, Ways> all_ways = {};
    ll most_steps = 0;  // of a search, if it isn't 0
    const EntryFormula::Earlier *entry = nullptr;  // for a triangle, how to get T(n, k)

    Fraction exact(const Node &node) {
        limits.tick(NODE_WORK);
        if (in_series && IN_SERIES.find(node.kind) == string::npos)
            throw EvalError(Failure::Internal, "the formula has something that isn't a number");
        const vector<Node> &parts = node.parts;
        if (node.is_simple && !parts.empty() && !in_series) {
            if (const optional<ll> value = small(node)) return {*value};
        }
        switch (node.kind) {
            case '0': return {node.number};
            case 'v': return {indices[node.number.small()]};
            case 'u':
            case 'p': return sum_or_product(node);
            case '{':
            case '}': return common_of_range(node);
            case '|':
            case ':':
            case '(':
            case ')':
            case '>':
            case '?': return over_divisors(node);
            case '_':
            case '"':
            case '\'': return over_totients(node);
            case ANY_FACTORS:
            case STRICT_FACTORS:
            case ORDERED_FACTORS: return {factorizations(node)};
            case FITTING_FACTORS: return {factorizations_that_fit(node)};
            case DIVISOR_SETS:
            case DIVISOR_SUMS: return {sets_of_divisors(node)};
            case '4':
            case '5':
            case '6':
            case '7':
            case '8':
            case '9': return over_primes(node);
            case ';':
            case '.': return over_digits(node);
            case ']':
            case '[': return extreme(node);
            case 'W':
            case 'w': return {search(node)};
            case 'k': return {ranked(node)};
            case 'o': return {ways(node)};
            case 'I': return exact(parts[is_true(parts[0]) ? 1 : 2]);
            case 'K': return {is_true(parts[0]) && is_true(parts[1]) ? 1 : 0};
            case 'O': return {is_true(parts[0]) || is_true(parts[1]) ? 1 : 0};
            case 'N': return {is_true(parts[0]) ? 0 : 1};
            case '#': return {places()[whole(exact(parts[0]))].count};
            case 'h': return {places()[whole(exact(parts[0]))].count ? 1 : 0};
            case 'j': return {places()[whole(exact(parts[0]))].before};
            case 'y': return {places()[whole(exact(parts[0]))].last};
            case 'H': return {places().complement(small_whole(exact(parts[0])), limits)};
            case 'd': return {rebase(whole(exact(parts[0])), exact(parts[1]), exact(parts[2]))};
            case 'f':
            case 'R':
            case 'U': return {floor_of(node)};
            case 'a': return {memory.others.at((int)node.number.small(), small_whole(exact(parts[0])), limits)};
            case ',': return {memory.others.entry((int)node.number.small(), small_whole(exact(parts[0])), small_whole(exact(parts[1])), limits)};
            case 'T': return {earlier_term(small_whole(exact(parts[0])))};
            case '%':
                if (const optional<ll> rest = power_mod(node)) return {*rest};
                break;
            default: break;
        }
        if (node.kind == '+' || node.kind == '-' || node.kind == '*') {
            const Fraction a = exact(parts[0]);
            Fraction b = exact(parts[1]);
            if (node.kind == '-') b.top = -b.top;
            const bool are_whole = a.bottom == Num(1) && b.bottom == Num(1);
            if (node.kind != '*') return are_whole ? Fraction{add_whole(a.top, b.top, limits)} : add(a, b, limits);
            if (are_whole) return {times(a.top, b.top, limits)};
            return make_fraction(times(a.top, b.top, limits), times(a.bottom, b.bottom, limits), limits);
        }
        array<Fraction, 3> x;  // none of the others has more
        for (size_t i = 0; i < parts.size(); i++) x[i] = exact(parts[i]);
        switch (node.kind) {
            case '!': return {memory.factorials[&node].at(whole(x[0]), limits)};
            case '~': return {-x[0].top, x[0].bottom};
            case 'B': return {x[0].top.abs(), x[0].bottom};
            case '1': return {in_lowest_terms(x[0], limits).top};
            case '3': return {in_lowest_terms(x[0], limits).bottom};
            case 'g': return {x[0].top.sign(), 1};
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
            case '<': return {less(x[0], x[1]) ? 1 : 0};
            case '=': return {x[0].top.sign() == x[1].top.sign() && !less(x[0], x[1]) && !less(x[1], x[0]) ? 1 : 0};
            case 'i': {
                if (x[0].bottom != Num(1)) return {0};  // a fraction isn't a prime
                const Num &value = x[0].top;
                if (value.is_small()) {
                    limits.tick(500);
                    return {value > Num(1) && is_prime(value.small()) ? 1 : 0};
                }
                const Primality found = value.sign() < 0 ? Primality::Composite : primality(value, limits);
                if (found == Primality::Probable) throw EvalError(Failure::TooLarge, "the number is too large to prove that it is prime");
                return {found == Primality::Prime ? 1 : 0};
            }
            case 'G': return {gcd_of(whole(x[0]).abs(), whole(x[1]).abs())};
            case 'M': return less(x[0], x[1]) ? x[1] : x[0];
            case 'm': return less(x[1], x[0]) ? x[1] : x[0];
            case 'E':
            case 'V':
            case 'n': return {bitwise(node.kind, whole(x[0]), whole(x[1]))};
            case '`': {
                const ll modulus = small_whole(x[1]);
                if (modulus < 1) throw EvalError(Failure::Internal, "an order needs a modulus of at least 1");
                const Num base = whole(x[0]) % Num(modulus);
                return {order(base.small(), modulus)};
            }
            case 'J': return {concatenated(whole(x[0]), whole(x[1]))};
            case '2': return {earlier_entry(small_whole(x[0]), small_whole(x[1]))};
            case '@': return {modular_power(whole(x[0]), whole(x[1]), whole(x[2]))};
            case '\\': {
                if (x[0].bottom != Num(1) || x[0].top.sign() < 0) return {0};
                if (x[0].top.is_small()) return {is_square(x[0].top.small())};
                const BigInt root = big_root(x[0].top.to_big(), 2, limits);
                return {Num(big_mul(root, root, limits)) == x[0].top ? 1 : 0};
            }
            case 'D': {
                const Num value = whole(x[0]), base = whole(x[1]);
                if (value.sign() < 0 || base < Num(2)) throw EvalError(Failure::Internal, "digitsum needs n >= 0, b >= 2");
                return {digit_sum(value.to_big(), base.to_big(), limits)};
            }
            default:
                if (node.is_real) throw EvalError(Failure::Internal, "a real number needs floor, round or ceiling");
                throw EvalError(Failure::Internal, "the formula has something that isn't a number");
        }
    }

    bool is_true(const Node &condition) { return !exact(condition).top.is_zero(); }

    // The same as exact() if all numbers on the way are whole and fit in 64 bits, and several times faster. If not,
    // or if there is an error, it is nothing, and exact() has to do it.
    optional<ll> small(const Node &node) {
        limits.tick(SMALL_NODE_WORK);
        const vector<Node> &parts = node.parts;
        const auto as_small = [](const Num &value) { return value.is_small() ? optional(value.small()) : nullopt; };
        switch (node.kind) {
            case '0': return as_small(node.number);
            case 'v': return as_small(indices[(size_t)node.number.small()]);
            case 'I':
            case 'K':
            case 'O': {
                const optional<ll> condition = small(parts[0]);
                if (!condition) return nullopt;
                if (node.kind == 'I') return small(parts[*condition ? 1 : 2]);
                if (node.kind == 'K' ? !*condition : *condition) return *condition ? 1 : 0;
                const optional<ll> other = small(parts[1]);
                return other ? optional<ll>(*other ? 1 : 0) : nullopt;
            }
            case 'f':
            case 'U':
                if (parts[0].kind == '/') {
                    const optional<ll> a = small(parts[0].parts[0]), b = small(parts[0].parts[1]);
                    if (!a || !b || *b <= 0) return nullopt;
                    const ll below = *a / *b - (*a % *b < 0);
                    return node.kind == 'f' || *a % *b == 0 ? below : below + 1;
                }
                if (parts[0].kind == 'q' && node.kind == 'f') {
                    const optional<ll> square = small(parts[0].parts[0]);
                    if (!square || *square < 0) return nullopt;
                    ll root = (ll)sqrt((double)*square);  // at most 1 off
                    while ((__int128)root * root > *square) root--;
                    while ((__int128)(root + 1) * (root + 1) <= *square) root++;
                    return root;
                }
                return small(parts[0]);
            case '4':
            case '5':
            case '6':
            case '7':
            case '8':
            case '9': return small_over_primes(node);
            case ANY_FACTORS:
            case STRICT_FACTORS:
            case ORDERED_FACTORS:
            case FITTING_FACTORS:
            case DIVISOR_SETS:
            case DIVISOR_SUMS:
            case 'u':
            case 'p':
            case '{':
            case '}':
            case ']':
            case '[':
            case '|':
            case ':':
            case '(':
            case ')':
            case '>':
            case '?': {
                if (node.is_real) return nullopt;
                const Fraction value = exact(node);
                return value.bottom == Num(1) ? as_small(value.top) : nullopt;
            }
            case '%':
                if (const optional<ll> rest = power_mod(node)) return rest;
                break;
            default: break;
        }
        if (!is_with_small(node.kind)) return nullopt;
        array<ll, 3> x{};
        for (size_t i = 0; i < parts.size(); i++) {
            const optional<ll> value = small(parts[i]);
            if (!value || *value == LLONG_MIN) return nullopt;  // so that -x and abs(x) fit
            x[i] = *value;
        }
        ll result = 1;
        switch (node.kind) {
            case '+': return __builtin_add_overflow(x[0], x[1], &result) ? nullopt : optional(result);
            case '-': return __builtin_sub_overflow(x[0], x[1], &result) ? nullopt : optional(result);
            case '*': return __builtin_mul_overflow(x[0], x[1], &result) ? nullopt : optional(result);
            case '/': return x[1] && x[0] % x[1] == 0 ? optional(x[0] / x[1]) : nullopt;
            case '%': return x[1] > 0 ? optional(x[0] % x[1] + (x[0] % x[1] < 0 ? x[1] : 0)) : nullopt;
            case '^': return small_power(x[0], x[1], result) ? optional(result) : nullopt;
            case '<': return x[0] < x[1];
            case '=': return x[0] == x[1];
            case '~': return -x[0];
            case 'B': return abs(x[0]);
            case 'g': return (x[0] > 0) - (x[0] < 0);
            case 'N': return !x[0];
            case 'G': return gcd(x[0], x[1]);
            case 'M': return max(x[0], x[1]);
            case 'm': return min(x[0], x[1]);
            case '`': return x[1] < 1 ? nullopt : optional(order(x[0] % x[1], x[1]));
            case 'E':
            case 'V':
            case 'n': return x[0] < 0 || x[1] < 0 ? nullopt : optional(bitwise(node.kind, x[0], x[1]));
            case 'i': limits.tick(500); return x[0] > 1 && is_prime(x[0]);
            case '#': return places()[x[0]].count;
            case 'h': return places()[x[0]].count ? 1 : 0;
            case 'j': return places()[x[0]].before;
            case 'y': return places()[x[0]].last;
            case 'T':
                if (find_earlier || !earlier || x[0] < offset || x[0] - offset >= (ll)earlier->size()) return nullopt;
                return as_small((*earlier)[(size_t)(x[0] - offset)]);
            case 'a': return as_small(memory.others.at((int)node.number.small(), x[0], limits));
            case '2': return as_small(earlier_entry(x[0], x[1]));
            case ',': return as_small(memory.others.entry((int)node.number.small(), x[0], x[1], limits));
            case '@': return x[1] < 0 || x[2] < 1 ? nullopt : optional(modular_power(x[0], x[1], x[2]).small());
            case '\\': return x[0] >= 0 && is_square(x[0]);
            case 'D':
                if (x[0] < 0 || x[1] < 2) return nullopt;
                for (result = 0; x[0]; x[0] /= x[1]) result += x[0] % x[1];
                return result;
            default: return nullopt;
        }
    }

    // For the many values in a loop: with small() until that doesn't work, and from then on with exact()
    Fraction one_of_many(const Node &node, bool &all_small) {
        if (all_small) {
            if (const optional<ll> value = small(node)) return {*value};
            all_small = false;
        }
        return exact(node);
    }

    bool less(const Fraction &a, const Fraction &b) {
        if (a.bottom == b.bottom) {
            limits.tick(1 + min(a.top.limbs(), b.top.limbs()));
            return a.top < b.top;
        }
        return times(a.top, b.bottom, limits) < times(b.top, a.bottom, limits);
    }

    // x^y mod m without x^y, if all three fit in 64 bits. Nothing if they don't, or if the node is something else
    optional<ll> power_mod(const Node &node) {
        const Node &power = node.parts[0];
        if (power.kind != '^') return nullopt;
        const optional<ll> modulus = small(node.parts[1]);
        if (!modulus || *modulus < 1) return nullopt;
        const optional<ll> base = small(power.parts[0]), exponent = small(power.parts[1]);
        if (!base || !exponent || *exponent < 0) return nullopt;
        limits.tick(500);
        return digit_tools::pow_mod(*base % *modulus + (*base < 0 ? *modulus : 0), *exponent, *modulus);
    }

    ll order(ll base, ll modulus) {
        if (base < 0) base += modulus;
        limits.tick(1000);
        if (gcd(base, modulus) != 1) throw EvalError(Failure::Internal, "only a number that is coprime to the modulus has an order");
        return digit_tools::order_of(base, modulus, limits);
    }

    Num gcd_of(const Num &a, const Num &b) {
        if (a.is_small() && b.is_small()) return gcd(a.small(), b.small());
        return big_gcd(a.to_big(), b.to_big(), limits);
    }

    static bool is_square(ll x) {
        const ll root = x < 0 ? -1 : isqrt(x);
        return root >= 0 && root * root == x;
    }

    static ll small_modulus(const Num &m) {
        if (m.sign() <= 0) throw EvalError(Failure::Internal, "the modulus has to be at least 1");
        if (!m.is_small()) throw EvalError(Failure::TooLarge, "the modulus is too large");
        return m.small();
    }

    Num modular_power(const Num &x, const Num &exponent, const Num &modulus) {
        const ll m = small_modulus(modulus);
        if (exponent.sign() < 0) throw EvalError(Failure::Internal, "powmod needs an exponent >= 0");
        if (!exponent.is_small()) throw EvalError(Failure::TooLarge, "the exponent is too large");
        limits.tick(4 * 64);
        tick_divide(x, modulus, limits);
        return pow_mod((x % modulus).small(), exponent.small(), m);
    }

    static ll bitwise(char kind, ll a, ll b) { return kind == 'E' ? a ^ b : kind == 'V' ? a | b : a & b; }

    Num bitwise(char kind, const Num &a, const Num &b) {
        if (a.is_small() && b.is_small()) return bitwise(kind, a.small(), b.small());  // two's complement
        if (a.sign() < 0 || b.sign() < 0) throw EvalError(Failure::TooLarge, "a negative number is too large for its bits");
        const ll block = 1LL << 30;  // 30 bits at once
        vector<ll> left = digits_of(a, {block}), right = digits_of(b, {block});
        const size_t count = max(left.size(), right.size());
        left.resize(count), right.resize(count);
        Num result = 0;
        for (size_t i = count; i-- > 0;) result = add_whole(times(result, block, limits), bitwise(kind, left[i], right[i]), limits);
        return result;
    }

    // ---- digits ----

    Num concatenated(const Num &a, const Num &b) {
        if (a.sign() < 0 || b.sign() < 0) throw EvalError(Failure::Internal, "the formula needs the digits of a negative number");
        const ll digits = b.is_zero() ? 1 : (ll)b.digits();
        return add_whole(times(a, big_pow(BigInt(10), digits, limits), limits), b, limits);
    }

    vector<ll> digits_of(Num value, const Fraction &in_base) {  // the last one first, and one 0 for 0
        const ll base = small_whole(in_base);
        if (value.sign() < 0 || base < 2) throw EvalError(Failure::Internal, "the formula needs digits of n >= 0 in base b >= 2");
        vector<ll> digits;
        const auto [many, block] = largest_block(base);
        while (!value.is_small()) {  // as many digits at once as fit
            tick_divide(value, block, limits);
            limits.tick(2 * value.limbs() + 10 * many);
            ll low = (value % Num(block)).small();
            value = value / Num(block);
            for (int i = 0; i < many; i++, low /= base) digits.push_back(low % base);
        }
        do {
            digits.push_back((value % Num(base)).small());
            value = value / Num(base);
            limits.tick(10);
        } while (!value.is_zero());
        return digits;
    }

    Num rebase(const Num &value, const Fraction &from, const Fraction &to) {
        const vector<ll> digits = digits_of(value, from);
        const Num base = whole(to);
        if (base < Num(2) || !base.is_small()) throw EvalError(Failure::Internal, "the formula needs digits in a base b >= 2");
        const int many = largest_block(base.small()).first;
        Num result = 0;
        for (size_t left = digits.size(); left > 0;) {  // as many digits at once as fit
            ll block = 0, power = 1;
            for (int i = 0; i < many && left > 0; i++, power *= base.small()) block = block * base.small() + digits[--left];
            result = add_whole(times(result, power, limits), block, limits);
        }
        return result;
    }

    // (m, base^m) for the most digits m that fit in 2^31, but at least one
    static pair<int, ll> largest_block(ll base) {
        int digits = 1;
        ll power = base;
        while (power < (1LL << 31) / base) power *= base, digits++;
        return {digits, power};
    }

    // a sum or product of parts[2] over the digits of parts[0] in base parts[1]
    Fraction over_digits(const Node &node) {
        const vector<ll> digits = digits_of(whole(exact(node.parts[0])), exact(node.parts[1]));
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable;
        Fraction total{node.kind == ';' ? 0 : 1};
        for (ll digit : digits) {
            variable = digit;
            include(total, exact(node.parts[2]), node.kind == ';');
        }
        variable = saved;
        return total;
    }

    // ---- earlier terms ----

    Seen &places() {
        if (!earlier) throw EvalError(Failure::Internal, "the formula needs all earlier terms");
        seen.update(*earlier, offset, limits);
        return seen;
    }

    static bool is_unused(const Node &condition, const Num &index) {  // not(used(k))
        if (condition.kind != 'N' || condition.parts[0].kind != 'h') return false;
        const Node &value = condition.parts[0].parts[0];
        return value.kind == 'v' && value.number == index;
    }

    // the first number from parts[0] on, up or down, for which the condition parts[1] is true
    Num search(const Node &node) {
        const Num start = whole(exact(node.parts[0]));
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable, step = node.kind == 'W' ? 1 : -1;
        const Node &condition = node.parts[1];
        const bool unused = is_unused(condition, node.number) ||
                            (condition.kind == 'K' && is_unused(condition.parts[0], node.number));
        bool all_small = true;
        variable = start;
        // the numbers from a fixed start on are all used up to some place, which only grows
        if (unused && node.kind == 'W' && start.is_small()) variable = places().first_unused(start.small(), limits);
        for (ll steps = 1;; variable = variable + step, steps++) {
            if (!one_of_many(condition, all_small).top.is_zero()) break;
            if (steps == most_steps) throw EvalError(Failure::Internal, "there is no such number nearby");
            if (node.kind == 'w' && variable.sign() < 0) throw EvalError(Failure::Internal, "there is no such number");
        }
        const Num found = variable;
        variable = saved;
        return found;
    }

    Num ranked(const Node &node) {
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable, start = whole(exact(node.parts[0]));
        const ll rank = small_whole(exact(node.parts[1]));
        if (rank < 1) throw EvalError(Failure::Internal, "there is no such number");
        bool all_small = true;
        RunningSearch &last = memory.searches[&node];
        const bool goes_on = last.goes_on(node, indices, start, rank);
        if (goes_on && last.rank == rank) return last.found;
        ll left = goes_on ? rank - last.rank : rank;
        for (variable = goes_on ? last.found + 1 : start;; variable = variable + 1) {
            if (!one_of_many(node.parts[2], all_small).top.is_zero() && --left == 0) break;
            if (most_steps && variable - start == Num(most_steps)) throw EvalError(Failure::Internal, "there is no such number nearby");
        }
        const Num found = variable;
        variable = saved;
        last.with = indices, last.start = start, last.found = found, last.rank = rank;
        return found;
    }

    // For how many earlier terms parts[1] is parts[0]. The counts of all values are kept, and go on with the new terms.
    ll ways(const Node &node) {
        const Num wanted = whole(exact(node.parts[0]));
        if (!earlier) throw EvalError(Failure::Internal, "the formula needs all earlier terms");
        if (!wanted.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
        const size_t count = node.parts.size() - 2;
        if (count > 4) throw EvalError(Failure::Internal, "the formula has too many indices");
        auto [found, added] = all_ways.try_emplace(&node, Ways{offset, {}, true});
        Ways &known = found->second;
        const Indices saved = indices;
        for (; known.indexed < offset + (ll)earlier->size(); known.indexed++) count_ways(node, 2, false, known);
        indices = saved;
        const auto place = known.counts.find(wanted.small());
        return place == known.counts.end() ? 0 : place->second;
    }

    // all values of the indices from this one on, where one of all is the newest term
    void count_ways(const Node &node, size_t which, bool has_newest, Ways &known) {
        if (which == node.parts.size()) {
            const Fraction value = one_of_many(node.parts[1], known.all_small);
            if (value.bottom == Num(1) && value.top.is_small()) known.counts[value.top.small()]++;
            if (known.counts.size() > MOST_WAYS) throw EvalError(Failure::TooLarge, "the terms before it need too much memory");
            limits.tick(50);
            return;
        }
        const Node &index = node.parts[which];
        ll first = offset;
        if (!index.parts.empty()) first = indices[(size_t)node.parts[which - 1].number.small()].small() + (index.parts[0].kind == '<');
        if (which + 1 == node.parts.size() && !has_newest) first = max(first, known.indexed);
        for (ll i = first; i <= known.indexed; i++) {
            indices[(size_t)index.number.small()] = i;
            count_ways(node, which + 1, has_newest || i == known.indexed, known);
        }
    }

    Num earlier_term(ll index) const {
        if (index < offset) throw EvalError(Failure::Internal, "the recurrence needs a term below the offset");
        if (find_earlier && Num(index) < indices[0]) return find_earlier(index);
        if (!earlier || index - offset >= (ll)earlier->size())
            throw EvalError(Failure::Internal, "the recurrence needs a term that isn't known yet");
        return (*earlier)[index - offset];
    }

    Num earlier_entry(ll n, ll k) const {
        if (!entry) throw EvalError(Failure::Internal, "only a triangle has entries T(n,k)");
        return (*entry)(n, k);
    }

    void include(Fraction &total, const Fraction &next, bool is_sum) {  // the total stays in lowest terms
        total = (is_sum ? add_lowest : multiply_lowest)(total, in_lowest_terms(next, limits), limits);
    }

    // ---- ranges ----

    // Goes through the values of a node for an index from first to last. As long as they fit in 64 bits, it calculates
    // many at once, and calls use_block(values, count) for them. For the others, it calls use_one(value).
    template <class UseBlock, class UseOne>
    void for_range(const Node &node, const Num &index, const Num &first, const Num &last, UseBlock use_block, UseOne use_one) {
        constexpr ll SHORTEST = 4, FIRST_LENGTH = 16, MOST_ALONE = 1LL << 40;
        const size_t which = (size_t)index.small();
        Num &variable = indices[which];
        const Num saved = variable;
        const bool blocks = !in_series && last < Num(LLONG_MAX) && !(earlier && has_complement(node));
        ll length = FIRST_LENGTH;  // of the next block
        // Maybe only the first values are too large, as for floor(n/k)^6. So it tries a block again after some of them, and
        // then after twice as many.
        ll alone = 0, next_alone = FIRST_LENGTH;
        bool all_small = !in_series;  // of those alone since the last block
        for (variable = first; variable <= last;) {
            if (blocks && alone == 0) {
                const ll from = variable.small(), count = min(length, last.small() - from + 1);
                ll values[FormulaBlock::LENGTH];
                if (count >= SHORTEST && small_block(node, which, from, (size_t)count, values)) {
                    use_block(values, (size_t)count);
                    variable = from + count;
                    length = min(4 * length, (ll)FormulaBlock::LENGTH);
                    next_alone = FIRST_LENGTH;
                    continue;
                }
                length = FIRST_LENGTH;
                alone = next_alone;
                next_alone = min(2 * next_alone, MOST_ALONE);
                all_small = true;
            }
            use_one(one_of_many(node, all_small));
            alone--;
            variable = variable + 1;
        }
        variable = saved;
    }

    // Its values for an index from "from" on. If it returns false, one of them doesn't fit, or there is an error, which will
    // come again when they are calculated one by one.
    bool small_block(const Node &node, size_t which, ll from, size_t count, ll *result) {
        ll index[FormulaBlock::LENGTH];
        iota(index, index + count, from);
        const Indices saved = indices;
        const auto alone = [&](const Node &part, ll value) {
            indices[which] = value;
            return small(part);
        };
        FormulaBlock::Values values;
        bool fits = false;
        try {
            fits = FormulaBlock(indices, which, memory.others, find_earlier ? nullptr : earlier, offset, alone, limits)
                       .find(node, index, count, values);
        }
        catch (const EvalError &error) {
            if (error.kind == Failure::Time) throw;
        }
        indices = saved;
        if (!fits) return false;
        values.spread(count);
        copy(values.list, values.list + count, result);
        return true;
    }

    // complement(m) reports an earlier error only once, so nothing can be tried first
    static bool has_complement(const Node &node) {
        return node.kind == 'H' || any_of(node.parts.begin(), node.parts.end(), has_complement);
    }

    // a sum or product from parts[0] to parts[1] of parts[2]
    Fraction sum_or_product(const Node &node) {
        const bool is_sum = node.kind == 'u';
        const Num first = whole(exact(node.parts[0])), last = whole(exact(node.parts[1]));
        Running<Fraction> &running = memory.totals[&node];
        running.go_on_or_start(node, indices, first, last, {is_sum ? 0 : 1});
        if (running.last == last || last < first) return running.total;
        if (last - running.last <= Num(2)) {  // such as for the next term of a list
            Num &variable = indices[(size_t)node.number.small()];
            const Num saved = variable;
            Fraction total = running.total;  // a copy, so that an error leaves the one that is kept as it is
            bool all_small = !in_series;
            for (variable = running.last + 1; variable <= last; variable = variable + 1)
                include(total, one_of_many(node.parts[2], all_small), is_sum);
            variable = saved;
            running.total = total, running.last = last;
            return total;
        }
        if (is_sum && last - running.last >= Num(running.enough_terms)) {
            if (const optional<Fraction> next = sum_of_ratios(node, running.last + 1, last)) {
                running.total = add_lowest(running.total, in_lowest_terms(*next, limits), limits);
                running.last = last;
                return running.total;
            }
            // Trying it takes about as long as a few of the terms, so not for each of the next sums too
            running.enough_terms = (last - running.last).is_small() ? (last - running.last).small() / 4 * 5 : LLONG_MAX;
        }
        SumInHalves sum;
        ProductInHalves product;
        for_range(node.parts[2], node.number, running.last + 1, last,
                  [&](const ll *values, size_t count) {
                      if (is_sum) sum.add_whole(accumulate(values, values + count, (__int128)0));
                      else for (size_t i = 0; i < count; i++) product.multiply({values[i]}, limits);
                  },
                  [&](const Fraction &value) { is_sum ? sum.add(value, limits) : product.multiply(value, limits); });
        const Fraction next = is_sum ? sum.total(limits) : product.total(limits);
        running.total = (is_sum ? add_lowest : multiply_lowest)(running.total, next, limits);
        running.last = last;
        return running.total;
    }

    // the sum without calculating each term, if ratio_sums.hpp can do that
    optional<Fraction> sum_of_ratios(const Node &node, const Num &first, const Num &last) {
        if (in_series || earlier || !first.is_small() || !last.is_small()) return nullopt;
        const size_t which = (size_t)node.number.small();
        const Indices saved = indices;
        const auto exact_at = [&](const Node &part, ll index) {
            indices[which] = index;
            return exact(part);
        };
        const auto block = [&](const Node &part, ll from, size_t count, ll *values) {
            return small_block(part, which, from, count, values);
        };
        optional<Fraction> result;
        try {
            result = RatioSum::find(node.parts[2], (ll)which, first.small(), last.small(),
                                    {exact_at, block, FormulaBlock::LENGTH}, limits);
        }
        catch (const EvalError &error) {  // it comes again when the terms are added one by one
            if (error.kind == Failure::Time) throw;
        }
        indices = saved;
        return result;
    }

    // the largest or smallest value of parts[2] for an index from parts[0] to parts[1]
    Fraction extreme(const Node &node) {
        const Num first = whole(exact(node.parts[0])), last = whole(exact(node.parts[1]));
        if (first > last) throw EvalError(Failure::Internal, "the formula takes the largest or smallest of no numbers");
        optional<Fraction> best;
        const bool largest = node.kind == ']';
        const auto use = [&](const Fraction &next) {
            if (!best || (largest ? less(*best, next) : less(next, *best))) best = next;
        };
        for_range(node.parts[2], node.number, first, last,
                  [&](const ll *values, size_t count) {
                      use({largest ? *max_element(values, values + count) : *min_element(values, values + count)});
                  },
                  use);
        return *best;
    }

    // the gcd or lcm of the total and the next number
    Num common_with(const Num &total, const Num &next, bool is_gcd) {
        const Num a = total.abs(), b = next.abs();
        if (is_gcd) return gcd_of(a, b);
        if (a.is_zero() || b.is_zero()) return 0;
        const Num common = gcd_of(a, b);
        if (common == b) return a;
        tick_divide(b, common, limits);
        return times(a, b / common, limits);
    }

    // the gcd or lcm of parts[2] for an index from parts[0] to parts[1]
    Fraction common_of_range(const Node &node) {
        const bool is_gcd = node.kind == '{';
        const Num first = whole(exact(node.parts[0])), last = whole(exact(node.parts[1]));
        Running<Fraction> &running = memory.totals[&node];
        running.go_on_or_start(node, indices, first, last, {is_gcd ? 0 : 1});
        if (last < first) return running.total;
        Num total = running.total.top;
        const auto use = [&](const Num &next) { total = common_with(total, next, is_gcd); };
        for_range(node.parts[2], node.number, running.last + 1, last,
                  [&](const ll *values, size_t count) { for_each(values, values + count, use); },
                  [&](const Fraction &value) { use(whole(value)); });
        running.total = {total}, running.last = last;
        return running.total;
    }

    // Adds the next value to the total of an operator, where "kinds" has the characters for a sum, a product, the largest and
    // the smallest value, a gcd and an lcm, in this order
    void fold(Fraction &total, const Fraction &next, char kind, const string &kinds, bool is_first) {
        switch (kinds.find(kind)) {
            case 0: return include(total, next, true);
            case 1: return include(total, next, false);
            case 2: if (is_first || less(total, next)) total = next; return;
            case 3: if (is_first || less(next, total)) total = next; return;
            default: total = {common_with(total.top, whole(next), kind == kinds[4])};
        }
    }

    static Fraction start_of(char kind, const string &kinds) { return {kind == kinds[1] || kind == kinds[5] ? 1 : 0}; }

    // all k with phi(k) = value, in increasing order
    vector<ll> with_totient(ll value) {
        if (value < 1) return {};
        vector<ll> primes, found;  // the primes that can divide k: p - 1 divides the value
        for (ll divisor : divisors_of(value)) {
            limits.tick(500);
            if (is_prime(divisor + 1)) primes.push_back(divisor + 1);
        }
        const function<void(size_t, ll, ll)> choose = [&](size_t count, ll left, ll k) {  // with the first "count" primes
            limits.tick(20 + 5 * (ll)count);
            if (left == 1) found.push_back(k);
            for (size_t i = count; i-- > 0;) {
                const ll p = primes[i];
                if (left % (p - 1)) continue;
                ll rest = left / (p - 1), next = k;
                while (true) {
                    if (__builtin_mul_overflow(next, p, &next)) throw EvalError(Failure::TooLarge, "a number got far too large");
                    choose(i, rest, next);
                    if (rest % p) break;
                    rest /= p;
                }
            }
        };
        choose(primes.size(), value, 1);
        sort(found.begin(), found.end());
        return found;
    }

    // the sum, largest or smallest value of parts[1] over the k with phi(k) = parts[0]
    Fraction over_totients(const Node &node) {
        const string kinds = "_ \"'  ";
        const Num value = whole(exact(node.parts[0]));
        if (!value.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
        const vector<ll> all = with_totient(value.small());
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable;
        Fraction total = start_of(node.kind, kinds);
        bool all_small = true, is_first = true;
        for (ll k : all) {
            variable = k;
            fold(total, one_of_many(node.parts[1], all_small), node.kind, kinds, is_first);
            is_first = false;
        }
        variable = saved;
        return total;
    }

    // a sum, product, largest or smallest value, gcd or lcm of parts[1] over the divisors of parts[0]
    Fraction over_divisors(const Node &node) {
        const string kinds = "|:>?()";
        Num &variable = indices[node.number.small()];
        const Num saved = variable;
        const ll number = small_whole(exact(node.parts[0]));
        if (number < 1) throw EvalError(Failure::Internal, "the formula needs the divisors of a number below 1");
        Fraction total = start_of(node.kind, kinds);
        bool all_small = true, is_first = true;
        for (ll divisor : divisors_of(number)) {
            variable = divisor;
            fold(total, one_of_many(node.parts[1], all_small), node.kind, kinds, is_first);
            is_first = false;
        }
        variable = saved;
        return total;
    }

    // ---- factorizations and sets of divisors ----

    ll to_factor(const Node &node) {
        const ll number = small_whole(exact(node));
        if (number < 1) throw EvalError(Failure::Internal, "the formula needs the divisors of a number below 1");
        return number;
    }

    Num factorizations(const Node &node) {
        const ll number = to_factor(node.parts[0]);
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable;
        bool all_small = true;
        const auto kind = node.kind == ANY_FACTORS ? Factorizations::ANY : node.kind == STRICT_FACTORS ? Factorizations::STRICT : Factorizations::ORDERED;
        const Num result = count_factorizations(number, kind, [&](ll factor) {
            variable = factor;
            return whole(one_of_many(node.parts[1], all_small));
        }, limits);
        variable = saved;
        return result;
    }

    Num factorizations_that_fit(const Node &node) {
        const ll number = to_factor(node.parts[0]);
        Num &first = indices[(size_t)node.parts[1].number.small()], &second = indices[(size_t)node.number.small()];
        const Num saved_first = first, saved_second = second;
        bool all_small = true;
        const Num result = fitting_factorizations(number, [&](ll a, ll b) {
            first = a, second = b;
            return !one_of_many(node.parts[2], all_small).top.is_zero();
        }, limits);
        first = saved_first, second = saved_second;
        return result;
    }

    Num sets_of_divisors(const Node &node) {
        const ll number = to_factor(node.parts[0]);
        const ll total = node.kind == DIVISOR_SETS ? small_whole(exact(node.parts[1])) : 0;
        Num &variable = indices[(size_t)node.number.small()];
        const Num saved = variable;
        bool all_small = true;
        vector<ll> values;
        for (ll divisor : divisors_of(number)) {
            variable = divisor;
            if (const ll value = small_whole(one_of_many(node.parts.back(), all_small))) values.push_back(value);
        }
        variable = saved;
        return node.kind == DIVISOR_SETS ? sets_with_sum(values, total, limits) : Num(different_sums(values, limits));
    }

    vector<ll> divisors_of(ll number) {  // in increasing order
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
        return divisors;
    }

    // ---- the primes that divide a number ----

    static constexpr ll TRIAL_PRIMES = 100000;  // for numbers with more than 64 bits

    [[noreturn]] static void no_primes() { throw EvalError(Failure::Internal, "the formula needs the prime factors of a number below 1"); }

    const vector<ll> &primes_to(ll n) {
        if (n > memory.primes_to) {
            n = max(n, min(2 * memory.primes_to, 100000000LL));
            memory.primes = primes_up_to(n, limits);
            memory.primes_to = n;
        }
        return memory.primes;
    }

    // Adds "times" the exponents of all primes in a number
    void factor_number(Num x, ll times, Exponents &found) {
        if (x.sign() <= 0) no_primes();
        if (!x.is_small()) {
            for (ll p : primes_to(TRIAL_PRIMES)) {
                limits.tick(1 + x.limbs());
                if (!(x % Num(p)).is_zero()) continue;
                ll exponent = 0;
                for (; (x % Num(p)).is_zero(); exponent++) {
                    limits.tick(2 * x.limbs());
                    x = x / Num(p);
                }
                found[p] += exponent * times;
                if (x.is_small()) break;
            }
        }
        if (x.is_small()) {
            for (const Factor &factor : factorize(x.small(), limits)) found[factor.prime] += factor.exponent * times;
            return;
        }
        if (primality(x, limits) != Primality::Prime)
            throw EvalError(Failure::TooLarge, "the prime factors of this number are too large");
        found[x] += times;
    }

    // The exponent of p in m! is floor(m/p) + floor(m/p^2) + ... (Legendre)
    void factor_factorial(ll m, ll times, Exponents &found) {
        for (ll p : primes_to(m)) {
            if (p > m) break;
            ll exponent = 0;
            for (ll rest = m; rest; rest /= p) exponent += rest / p;
            limits.tick(50);
            found[p] += exponent * times;
        }
    }

    static bool has_known_parts(const Node &node) {
        return string("!*/^bp13").find(node.kind) != string::npos ||
               (node.kind == 'a' && (node.number == Num(2110) || node.number == Num(3418)));
    }

    // Adds "times" the exponents of the primes in a node, from those of its parts, where that is possible
    void factor_node(const Node &node, ll times, Exponents &found) {
        constexpr ll LARGEST_FACTORIAL = 10000000;
        const vector<Node> &parts = node.parts;
        limits.tick(NODE_WORK);
        switch (has_known_parts(node) ? node.kind : ' ') {
            case '!': {
                const Num m = whole(exact(parts[0]));
                if (m.sign() < 0 || m > Num(LARGEST_FACTORIAL)) throw EvalError(Failure::TooLarge, "a factorial got far too large");
                return factor_factorial(m.small(), times, found);
            }
            case '*':
            case '/':
                factor_node(parts[0], times, found);
                return factor_node(parts[1], node.kind == '*' ? times : -times, found);
            case '^': {
                const ll exponent = small_whole(exact(parts[1]));
                ll both;
                if (__builtin_mul_overflow(times, exponent, &both) || abs(both) > (1LL << 40))
                    throw EvalError(Failure::TooLarge, "a number got far too large");
                if (both) factor_node(parts[0], both, found);
                return;
            }
            case 'b': {
                const Num upper = whole(exact(parts[0])), lower = whole(exact(parts[1]));
                if (lower.sign() < 0 || upper < lower) no_primes();
                if (upper > Num(LARGEST_FACTORIAL)) break;
                factor_factorial(upper.small(), times, found);
                factor_factorial(lower.small(), -times, found);
                return factor_factorial((upper - lower).small(), -times, found);
            }
            case 'p': {
                const Num first = whole(exact(parts[0])), last = whole(exact(parts[1]));
                Running<Exponents> &running = memory.exponents[&node];
                running.go_on_or_start(node, indices, first, last, {});
                Num &variable = indices[(size_t)node.number.small()];
                const Num saved = variable;
                for (variable = running.last + 1; variable <= last; variable = variable + 1) {
                    Exponents next;  // so that an error leaves the total as it is
                    factor_node(parts[2], 1, next);
                    for (const auto &[p, e] : next) running.total[p] += e;
                    running.last = variable;
                }
                variable = saved;
                limits.tick(50 * (ll)running.total.size());
                for (const auto &[p, e] : running.total) found[p] += e * times;
                return;
            }
            case '1':
            case '3': {  // the numerator or denominator
                Exponents all;
                factor_node(parts[0], 1, all);
                for (const auto &[p, e] : all)
                    if (e && (e > 0) == (node.kind == '1')) found[p] += abs(e) * times;
                return;
            }
            case 'a': {
                const ll m = small_count(whole(exact(parts[0])));
                if (node.number == Num(2110)) {  // the product of the first m primes
                    for (ll p : first_primes(m, limits)) found[p] += times;
                    return;
                }
                for (ll p : primes_to(m)) {  // the least common multiple of 1, ..., m
                    if (p > m) break;
                    ll exponent = 0;
                    for (ll rest = m; rest >= p; rest /= p) exponent++;
                    limits.tick(50);
                    found[p] += exponent * times;
                }
                return;
            }
            default: break;
        }
        const Fraction x = exact(node);
        if (x.top.sign() <= 0) no_primes();
        factor_number(x.top, times, found);
        if (x.bottom != Num(1)) factor_number(x.bottom, -times, found);
    }

    // parts[1] for each prime that divides parts[0]: their sum, product, gcd or lcm, or the largest or smallest of them
    Fraction over_primes(const Node &node) {
        const string kinds = "456789";
        Exponents factors;
        factor_node(node.parts[0], 1, factors);
        const array<Num, 3> saved{indices[PRIME_INDEX], indices[PRIME_INDEX + 1], indices[PRIME_INDEX + 2]};
        Fraction total = start_of(node.kind, kinds);
        bool all_small = true, is_first = true;
        ll rank = 0;
        for (const auto &[prime, exponent] : factors) {
            if (exponent < 0) throw EvalError(Failure::Internal, "the formula needs the prime factors of a fraction");
            if (exponent == 0) continue;
            indices[PRIME_INDEX] = prime, indices[PRIME_INDEX + 1] = exponent, indices[PRIME_INDEX + 2] = ++rank;
            fold(total, one_of_many(node.parts[1], all_small), node.kind, kinds, is_first);
            is_first = false;
        }
        for (size_t i = 0; i < 3; i++) indices[PRIME_INDEX + i] = saved[i];
        return total;
    }

    // The same if everything fits in 64 bits
    optional<ll> small_over_primes(const Node &node) {
        if (has_known_parts(node.parts[0])) return nullopt;  // that could be larger than its factors
        const optional<ll> number = small(node.parts[0]);
        if (!number || *number < 1) return nullopt;
        const array<Num, 3> saved{indices[PRIME_INDEX], indices[PRIME_INDEX + 1], indices[PRIME_INDEX + 2]};
        optional<ll> total = node.kind == '5' || node.kind == '9' ? 1 : 0;
        ll rank = 0;
        for (const Factor &factor : factorize(*number, limits)) {
            indices[PRIME_INDEX] = factor.prime, indices[PRIME_INDEX + 1] = factor.exponent, indices[PRIME_INDEX + 2] = ++rank;
            const optional<ll> next = small(node.parts[1]);
            ll result = 0;
            if (!next) total = nullopt;
            else if (node.kind == '4') total = __builtin_add_overflow(*total, *next, &result) ? nullopt : optional(result);
            else if (node.kind == '5') total = __builtin_mul_overflow(*total, *next, &result) ? nullopt : optional(result);
            else if (*next == LLONG_MIN) total = nullopt;
            else if (node.kind == '8') total = gcd(*total, *next);
            else if (node.kind == '9') {
                const ll common = gcd(*total, *next);  // never 0: the total starts at 1, and stays 0 once it is
                total = !*next || !*total ? optional<ll>(0) : __builtin_mul_overflow(*total, abs(*next) / common, &result) ? nullopt : optional(result);
            }
            else total = rank == 1 ? *next : node.kind == '6' ? max(*total, *next) : min(*total, *next);
            if (!total) break;
        }
        for (size_t i = 0; i < 3; i++) indices[PRIME_INDEX + i] = saved[i];
        return total;
    }

    // floor, round or ceiling
    Num floor_of(const Node &node) {
        const Node &inside = node.parts[0];
        if (!in_series && inside.is_real) return real_floor(node);
        const Fraction x = exact(inside);
        if (node.kind == 'f') return floor_divide(x.top, x.bottom, limits);
        if (node.kind == 'U') return -floor_divide(-x.top, x.bottom, limits);
        return floor_divide(x.top * 2 + x.bottom, x.bottom * 2, limits);  // x + 1/2
    }

    static constexpr int MOST_REAL_LIMBS = 1 << 17;  // more than a million digits
    static constexpr int SURELY_WHOLE = 1000;        // limbs after the point that are all 0 or all 9

    // the same with real numbers, with more and more limbs until it is certain
    Num real_floor(const Node &node) {
        const Node &inside = node.parts[0];
        const bool is_root = inside.kind == 'q' || (inside.kind == 'r' && !inside.parts[1].is_real);
        if (node.kind == 'f' && is_root && !inside.parts[0].is_real) {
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
                // No digits are ever enough for a number that is exactly whole, such as sqrt(2)^2
                if (limbs - (int)x.radius.a.size() > SURELY_WHOLE)
                    throw EvalError(Failure::Internal, "a real number is too close to a whole one to round it");
                // A radius of r limbs needs about r more, such as for exp(n) with many digits before the point.
                next = std::max(next, limbs + (int)x.radius.a.size() + 1);
            }
            catch (const NeedsMorePrecision &) {
            }
            limits.check_time();
            // or for one that is exactly 0 under a fraction
            if (next > MOST_REAL_LIMBS) throw EvalError(Failure::TooLarge, "a real number needs too many digits");
            limbs = next;
        }
    }

    Ball approximate(const Node &node, const Reals &reals) {
        limits.tick(REAL_NODE_WORK);
        if (!node.is_real) {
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
        if (node.kind == 'I') return approximate(parts[is_true(parts[0]) ? 1 : 2], reals);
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
    if (needs_all_terms(node)) return nullopt;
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
    return node.kind == 'T' || needs_all_terms(node) ||
           any_of(node.parts.begin(), node.parts.end(), [](const Node &part) { return is_recurrence(part); });
}

bool is_recurrence(const string &formula) {
    const vector<Node> formulas = read_formulas(formula);
    return any_of(formulas.begin(), formulas.end(), [](const Node &node) { return is_recurrence(node); });
}

function<FormulaValue(Limits &)> formula_in_n_and_k(const string &text) {
    if (is_recurrence(text)) throw runtime_error("a formula in n and k can't have earlier terms");
    const auto node = make_shared<const Node>(read_expression(text, FORMULA_FUNCTIONS));
    return [node](Limits &limits) -> FormulaValue {
        const auto memory = make_shared<Memory>();
        const auto evaluation = make_shared<Evaluation>(Evaluation{{}, limits, *memory});
        return [node, memory, evaluation](const Num &n, const Num &k) -> optional<Num> {
            evaluation->indices = {n, k};
            bool all_small = true;
            const Fraction value = evaluation->one_of_many(*node, all_small);
            if (value.bottom != Num(1)) return nullopt;
            return value.top;
        };
    };
}

// The s of s*n + c, for numbers s and c. Nothing if it isn't of that form.
static optional<double> slope_in_n(const Node &node) {
    if (node.kind == '0') return 0;
    if (node.kind == 'v') return node.number.is_zero() ? optional<double>(1) : nullopt;
    if (string("+-*/").find(node.kind) == string::npos) return nullopt;
    const optional<double> left = slope_in_n(node.parts[0]), right = slope_in_n(node.parts[1]);
    if (!left || !right) return nullopt;
    if (node.kind == '+') return *left + *right;
    if (node.kind == '-') return *left - *right;
    const Node &factor = node.parts[1];
    if (factor.kind != '0' || factor.number.is_zero() || !factor.number.is_small()) return nullopt;
    return node.kind == '*' ? *left * (double)factor.number.small() : *left / (double)factor.number.small();
}

// Is every earlier term about n / 2 or further back, such as a(floor(n/2)), a(ceiling((n-1)/3)) or a(n/2)?
static bool only_jumps(const Node &node) {
    if (needs_all_terms(node)) return false;
    if (node.kind == 'T') {
        const Node *index = &node.parts[0];
        if (index->kind == 'f' || index->kind == 'U') index = &index->parts[0];
        const optional<double> slope = slope_in_n(*index);
        return slope && *slope > 0 && *slope <= 0.5;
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
    FindSequence find;

    Evaluation start(const vector<Num> &earlier, Memory &memory, Limits &limits) const {
        Evaluation evaluation{{}, limits, memory};
        evaluation.earlier = &earlier;
        evaluation.offset = offset;
        return evaluation;
    }

    // the term after the earlier ones
    Num next(Evaluation &evaluation, Limits &limits) const {
        const ll n = offset + (ll)evaluation.earlier->size();
        evaluation.indices = {n};
        bool all_small = true;
        Num value = whole(evaluation.one_of_many(formula_for(formulas, n), all_small));
        limits.check_digits((double)value.digits());
        return value;
    }

    // the terms up to n. Without "all", only the last one is certain to be there.
    vector<Num> terms(ll n, bool all, Limits &limits) const {
        const size_t count = (size_t)(n - offset + 1);
        vector<Num> found(first.begin(), first.begin() + (ptrdiff_t)min(count, first.size()));
        Memory memory(find);
        Evaluation evaluation = start(found, memory, limits);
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
        Memory memory(find);  // not that of the other terms: they are calculated in the middle of this one
        Evaluation evaluation{{n}, limits, memory};
        evaluation.offset = offset;
        evaluation.find_earlier = [&](ll index) { return by_jumps(index, known, limits); };
        Num value = whole(evaluation.exact(formula_for(formulas, n)));
        limits.check_digits((double)value.digits());
        return known[n] = value;
    }
};

}  // namespace

static Recurrence make_recurrence(vector<Node> formulas, ll offset, const vector<Num> &first, const FindSequence &find) {
    optional<ll> back = 0;
    for (const Node &node : formulas) {
        const optional<ll> needed = terms_back(node);
        back = back && needed ? optional(max(*back, *needed)) : nullopt;
    }
    return {std::move(formulas), offset, first, back, find};
}

constexpr size_t MOST_GIVEN = 24;
constexpr ll STEPS_FOR_GIVEN = 20000;

vector<optional<Num>> terms_from_known(const string &formula, ll offset, const vector<Num> &known, size_t count,
                                       Limits &limits, const FindSequence &find) {
    const Recurrence recurrence = make_recurrence(read_formulas(formula), offset, {}, find);
    vector<optional<Num>> values;
    vector<Num> earlier;
    Memory memory(find);
    Evaluation evaluation = recurrence.start(earlier, memory, limits);
    for (size_t i = 0; i < count; i++) {
        // one of the first terms may be given because there is no such number, and then the search has no end
        evaluation.most_steps = i < MOST_GIVEN ? STEPS_FOR_GIVEN : 0;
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

NativeSequence formula_sequence(const string &formula, ll offset, const vector<Num> &first, const FindSequence &find) {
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
        const auto rule = make_shared<const Recurrence>(make_recurrence(formulas, offset, first, find));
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
    auto compute = [=](const Num &n, Memory &memory, Limits &limits) {
        if (n - Num(offset) < Num((ll)first.size())) return first[(n - Num(offset)).small()];
        Num value = whole(Evaluation{{n}, limits, memory}.exact(formula_for(formulas, n)));
        limits.check_digits((double)value.digits());
        return value;
    };
    // The memory refers to the nodes of the formula, so both need the same copy of them.
    const auto shared = make_shared<const decltype(compute)>(std::move(compute));
    sequence.compute = [shared, find](const Num &n, Limits &limits) {
        Memory memory(find);
        return (*shared)(n, memory, limits);
    };
    sequence.remembering = [shared, find]() -> ComputeOne {
        return [shared, memory = make_shared<Memory>(find)](const Num &n, Limits &limits) { return (*shared)(n, *memory, limits); };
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

// ---- the entries of a triangle ----

struct EntryFormula::Remembered {
    explicit Remembered(const FindSequence &find): memory(find) {}
    Memory memory;
};

EntryFormula::EntryFormula(const string &text, const FindSequence &find)
    : formula(make_shared<const Node>(read_expression(text, entry_functions()))), find(find),
      remembered(make_shared<Remembered>(find)) {}

EntryFormula::EntryFormula(const EntryFormula &other)
    : formula(other.formula), find(other.find), remembered(make_shared<Remembered>(other.find)) {}

EntryFormula &EntryFormula::operator=(const EntryFormula &other) {
    formula = other.formula;
    find = other.find;
    remembered = make_shared<Remembered>(find);
    return *this;
}

Num EntryFormula::at(ll n, ll k, Limits &limits, const Earlier *earlier) const {
    Evaluation evaluation{{n, k}, limits, remembered->memory};
    evaluation.entry = earlier;
    bool all_small = true;
    Num value = whole(evaluation.one_of_many(*formula, all_small));
    limits.check_digits((double)value.digits());
    return value;
}

bool EntryFormula::has_real_numbers() const { return has_real(*formula); }
