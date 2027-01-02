// The family TF: sequences made from other sequences, for web/data/tables (kind "transform"). A row is one of two things.
//
// 1. A formula in n with terms of others, such as A000111(n+1)-2*A000111(n). See formulas.cpp for the language.
//
// 2. A transform of whole sequences, such as sums(A001462). What is in the brackets is
//   A001462                         a sequence, from its offset on
//   terms(1,n^2)                    the values of a formula for n = 1, 2, 3, ...
//   another transform, or numbers   as the transform needs them
// and these are the transforms, where b is what is in the brackets:
//   sums(b), products(b)            of the first 1, 2, 3, ... terms
//   differences(b,k)                of terms next to each other, k times
//   every(b,k,s)                    each k-th term after skipping the first s: every(b,2,0) is a bisection
//   skip(b,k)                       without the first k terms
//   prepend(b,x,y,...)              with x, y, ... before the first term
//   convolution(b,c)                b0 c0, b0 c1 + b1 c0, b0 c2 + b1 c1 + b2 c0, ...
//   inverse_convolution(b)          the c for which convolution(b,c) is 1, 0, 0, 0, ... This needs b0 = 1 or -1
//   binomial_transform(b)           the sum of binomial(n,k) bk over k
//   inverse_binomial_transform(b)   the same with the sign (-1)^(n-k)
//   boustrophedon(b)                Millar, Sloane and Young, "A new operation on sequences: the boustrophedon transform",
//                                   J. Combin. Theory A 76 (1996), see A000667
//   shifted_by_binomial(x,y,...)    the sequence that starts with x, y, ... and then goes on with its own transform. With two
//   shifted_by_boustrophedon(...)   numbers, the transform shifts it left by two places
//   positions(b,x)                  the n with b(n) = x
//   records(b)                      the terms that are larger than all before them
//   record_positions(b)             and their n
//   missing_from(b,x)               the numbers x, x+1, x+2, ... that aren't in b, which may not decrease
//   inverse(b)                      the n with b(n) = x, for x from the offset of b on, if b is a permutation of these
//   first_positions(b,x)            the first n with b(n) = x, x+1, x+2, ...
//   run_lengths(b)                  the lengths of runs of equal consecutive terms in b
//   run_lengths_of(b,x)             the lengths of runs of x in b
//   fixed_points(b)                 the n with b(n) = n
//   prime_positions(b)              the n where b(n) is prime
//   plus(b,c), minus(b,c)           b(n) + c(n) and b(n) - c(n), term by term
//   modulo(b,k)                     b(n) mod k, never negative
//   restricted_growth(b,c,...)      the same number as for an earlier n with the same b(n), c(n), ... If there is none, it is the
//                                   smallest number that isn't used yet: 1, then 2, and so on
//   ordinal(b)                      how many of the terms up to b(n) are b(n)
// These start at n = 1, also if b starts earlier, and d goes through the divisors of n:
//   dirichlet(b,c)                  the sum of b(d) c(n/d)
//   shifted_by_dirichlet(p,x,y,...) the sequence that starts with x, y, ... and then goes on with its own p-th Dirichlet power,
//                                   so dirichlet(a,a) for p = 2. It is from n = 1 on
//   inverse_dirichlet(b)            the c for which dirichlet(b,c) is 1, 0, 0, 0, ... This needs b(1) = 1 or -1
//   dirichlet_root(b)               the numerators of the c with c(1) = 1 for which dirichlet(c,c) is b. This needs b(1) = 1
//   dirichlet_root_denominators(b)  and its denominators
//   moebius_transform(b)            the sum of moebius(n/d) b(d)
// This one isn't made from a sequence, but can be in a transform, such as skip(multiplicative_records(k+1),1):
//   multiplicative_records(y)       the numbers where a multiplicative function is larger than for all smaller ones. y is its value
//                                   at n^k, for a prime n, so multiplicative_records(k+1) are the highly composite numbers. See
//                                   multiplicative_records.hpp for the conditions on y, and for a second and a third formula
// The first term of a row is always the first of the transform. Only the positions depend on the offset of b.
//
// The other sequences can be in a table too, so a row only looks for them when it calculates something.

#include <algorithm>
#include <climits>
#include <map>
#include <regex>
#include <sstream>
#include <unordered_set>

#include "native/formula_memory.hpp"
#include "native/modular_series.hpp"
#include "native/multiplicative_records.hpp"
#include "num/big_math.hpp"

namespace {

// ---- lists of terms ----

constexpr size_t MOST_TERMS = 5000000;
constexpr ll MOST_LIMBS = 50000000;  // of all terms in a list, 200 MB

struct List {
    vector<Num> terms;
    Limits &limits;
    ll limbs = 0;

    explicit List(Limits &limits): limits(limits) {}
    void add(Num value) {
        limits.tick(20 + value.limbs());
        limits.check_digits((double)value.limbs() * 9 - 9);
        limbs += value.limbs();
        if (limbs > MOST_LIMBS || terms.size() >= MOST_TERMS)
            throw EvalError(Failure::TooLarge, "the terms before it need too much memory");
        terms.push_back(std::move(value));
    }
};

// What a transform gets: the terms of the sequences in its brackets, and the numbers
struct Input {
    vector<vector<Num>> terms;
    vector<ll> numbers;
    ll first;  // the n of the first term of the first sequence
};

// ---- the transforms ----

vector<Num> sums(const Input &in, size_t, Limits &limits) {
    List list(limits);
    Num total = 0;
    for (const Num &term : in.terms[0]) list.add(total = total + term);
    return list.terms;
}

vector<Num> products(const Input &in, size_t, Limits &limits) {
    List list(limits);
    BigInt total = 1;
    for (const Num &term : in.terms[0]) list.add(total = big_mul(total, term.to_big(), limits));
    return list.terms;
}

vector<Num> differences(const Input &in, size_t, Limits &limits) {
    vector<Num> terms = in.terms[0];
    for (ll i = 0; i < in.numbers[0]; i++) {
        for (size_t j = 0; j + 1 < terms.size(); j++) {
            limits.tick(10 + terms[j].limbs());
            terms[j] = terms[j + 1] - terms[j];
        }
        terms.pop_back();
    }
    return terms;
}

vector<Num> every(const Input &in, size_t, Limits &) {
    vector<Num> terms;
    for (size_t i = (size_t)in.numbers[1]; i < in.terms[0].size(); i += (size_t)in.numbers[0]) terms.push_back(in.terms[0][i]);
    return terms;
}

vector<Num> skip(const Input &in, size_t, Limits &) { return {in.terms[0].begin() + in.numbers[0], in.terms[0].end()}; }

vector<Num> prepend(const Input &in, size_t count, Limits &) {
    vector<Num> terms(in.numbers.begin(), in.numbers.end());
    terms.insert(terms.end(), in.terms[0].begin(), in.terms[0].end());
    terms.resize(min(terms.size(), count));
    return terms;
}

vector<BigInt> to_big(const vector<Num> &terms) {
    vector<BigInt> big;
    for (const Num &term : terms) big.push_back(term.to_big());
    return big;
}

// Long lists are faster as power series modulo primes, see modular_series.hpp. This keeps the terms in the form that it takes
// the remainders from: all limbs one after the other.
class Remainders {
public:
    explicit Remainders(const vector<Num> &terms, size_t count) {
        for (size_t i = 0; i < count; i++) {
            const BigInt big = terms[i].to_big();
            limbs.insert(limbs.end(), big.a.begin(), big.a.end());
            ends.push_back(limbs.size());
            negative.push_back(big.sign < 0);
            longest = max(longest, big.a.size());
        }
    }
    size_t longest_term() const { return longest; }

    // All terms modulo the prime of f: the sum of each limb times its power of 10^9
    Series modulo(const Field &f) const {
        Series powers(longest);  // the highest first, and with one factor 2^32 more, as reversed_products takes one away
        Residue power = f.one();
        for (size_t i = longest; i-- > 0; power = f.mul(power, f.from(BigInt::BASE))) powers[i] = f.from((ll)power);
        Series result;
        size_t start = 0;
        for (size_t i = 0; i < ends.size(); start = ends[i++]) {
            const size_t size = ends[i] - start;
            const Residue value = f.reversed_products(limbs.data() + start, powers.data() + (longest - size), size);
            result.push_back(negative[i] ? f.negative(value) : value);
        }
        f.limits.tick((ll)(limbs.size() / 2 + 4 * ends.size()));
        return result;
    }

private:
    vector<uint32_t> limbs;  // the lowest of each term first
    vector<size_t> ends;
    vector<bool> negative;
    size_t longest = 0;
};

vector<Num> from_remainders(size_t count, const function<Series(const Field &)> &remainders, Limits &limits) {
    List list(limits);
    for (BigInt &term : whole_numbers(count, (ll)count, remainders, limits)) list.add(std::move(term));
    return list.terms;
}

// Which way is faster is estimated from the number of terms and their limbs. All costs are roughly in nanoseconds, fitted to
// 336 measurements with AVX2. Modulo primes, the last part is for the digits of the numbers, which takes the most time if
// they are very long.
double cost_modulo_primes(size_t count, double longest) {
    const double size = (double)count, primes = longest + 4;
    return primes * (40 * size + 500) + size * primes * primes / 8;
}

bool is_long_convolution(const vector<BigInt> &a, const vector<BigInt> &b, size_t count) {
    double longest_a = 0, longest_b = 0, pairs = 0;
    vector<double> sums{0};  // of the limbs of b
    for (size_t i = 0; i < count; i++) {
        longest_a = max(longest_a, (double)a[i].a.size()), longest_b = max(longest_b, (double)b[i].a.size());
        sums.push_back(sums.back() + (double)b[i].a.size());
    }
    for (size_t i = 0; i < count; i++) pairs += (double)a[i].a.size() * sums[count - i];
    const double size = (double)count;
    return cost_modulo_primes(count, longest_a + longest_b) < size * (1.25 * size + 170) + 0.85 * pairs;
}

vector<Num> convolution(const Input &in, size_t count, Limits &limits) {
    const vector<BigInt> a = to_big(in.terms[0]), b = to_big(in.terms[1]);
    if (is_long_convolution(a, b, count)) {
        const Remainders x(in.terms[0], count), y(in.terms[1], count);
        return from_remainders(count, [&](const Field &f) { return multiply(f, x.modulo(f), y.modulo(f)); }, limits);
    }
    List list(limits);
    for (size_t n = 0; n < count; n++) {
        SumOfProducts sum;
        for (size_t k = 0; k <= n; k++) sum.add(a[k], b[n - k], limits);
        list.add(sum.value());
    }
    return list.terms;
}

// c0 = 1 / b0, and b0 cn = -(b1 c(n-1) + b2 c(n-2) + ... + bn c0)
vector<Num> inverse_convolution(const Input &in, size_t count, Limits &limits) {
    const vector<BigInt> b = to_big(in.terms[0]);
    if (in.terms[0][0].abs() != Num(1)) throw EvalError(Failure::Internal, "the inverse of a convolution needs 1 or -1 as the first term");
    if (is_long_convolution(b, b, count)) {  // as if c had the same size as b
        const Remainders x(in.terms[0], count);
        return from_remainders(count, [&](const Field &f) {
            Series one(count);
            one[0] = f.one();
            return divide(f, one, x.modulo(f));
        }, limits);
    }
    const bool negative = b[0].sign < 0;
    List list(limits);
    list.add(in.terms[0][0]);
    vector<BigInt> c{b[0]};
    for (size_t n = 1; n < count; n++) {
        SumOfProducts sum;
        for (size_t k = 1; k <= n; k++) sum.add(b[k], c[n - k], limits);
        c.push_back(negative ? sum.value() : -sum.value());
        list.add(c.back());
    }
    return list.terms;
}

// These three all come from a triangle. Row n starts with bn, and its last number is the n-th term of the transform. Each
// other number is the one on its left, plus or minus one from the row above:
//   binomial       t(n,k) = t(n,k-1) + t(n-1,k-1)
//   inverse        t(n,k) = t(n,k-1) - t(n-1,k-1)
//   boustrophedon  t(n,k) = t(n,k-1) + t(n-1,n-k)
class Triangle {
public:
    enum Kind { Binomial, InverseBinomial, Boustrophedon };
    Triangle(Kind kind, Limits &limits): kind(kind), limits(limits) {}

    const Num &next(const Num &start) {  // the last number of the next row
        vector<Num> next{start};
        const size_t n = row.size();
        for (size_t k = 1; k <= n; k++) {
            const Num &above = row[kind == Boustrophedon ? n - k : k - 1];
            next.push_back(kind == InverseBinomial ? next.back() - above : next.back() + above);
            limits.tick(10 + next.back().limbs());
        }
        row = std::move(next);
        return row.back();
    }

private:
    Kind kind;
    Limits &limits;
    vector<Num> row;
};

// The same for many terms at once: with bn / n! as the coefficients, the transform is a product with exp(x), exp(-x), or
// sec(x) + tan(x) = (1 + sin(x)) / cos(x) for the boustrophedon transform.
Series exponential_factor(const Field &f, Triangle::Kind kind, size_t count) {
    Series factor(count);
    for (size_t n = 0; n < count; n++) factor[n] = f.inverse_factorial((ll)n);
    if (kind == Triangle::InverseBinomial)
        for (size_t n = 1; n < count; n += 2) factor[n] = f.negative(factor[n]);
    if (kind != Triangle::Boustrophedon) return factor;
    Series top(count), cosine(count);
    for (size_t n = 0; n < count; n++) (n % 2 ? top : cosine)[n] = n % 4 < 2 ? factor[n] : f.negative(factor[n]);
    top[0] = f.one();
    return divide(f, top, cosine);
}

bool is_long_triangle(const vector<Num> &terms, size_t count) {
    double longest = 0, limbs = 0;  // limbs is for the whole triangle
    for (size_t n = 0; n < count; n++) {
        longest = max(longest, (double)terms[n].limbs());
        limbs += (double)n * longest;
    }
    return cost_modulo_primes(count, longest + (double)count / 30) < 11 * (double)(count * count) + 2 * limbs;  // 2^30 > 10^9
}

template <Triangle::Kind kind>
vector<Num> by_triangle(const Input &in, size_t count, Limits &limits) {
    if (is_long_triangle(in.terms[0], count)) {
        const Remainders b(in.terms[0], count);
        return from_remainders(count, [&](const Field &f) {
            Series terms = b.modulo(f);
            for (size_t n = 0; n < count; n++) terms[n] = f.mul(terms[n], f.inverse_factorial((ll)n));
            terms = multiply(f, terms, exponential_factor(f, kind, count));
            for (size_t n = 0; n < count; n++) terms[n] = f.mul(terms[n], f.factorial((ll)n));
            limits.tick(3 * (ll)count);
            return terms;
        }, limits);
    }
    Triangle triangle(kind, limits);
    List list(limits);
    for (const Num &term : in.terms[0]) list.add(triangle.next(term));
    return list.terms;
}

// The transform of the first n + 1 terms is the term n + shift, so each row of the triangle gives the start of a later one.
template <Triangle::Kind kind>
vector<Num> shifted_by(const Input &in, size_t count, Limits &limits) {
    Triangle triangle(kind, limits);
    List list(limits);
    for (ll number : in.numbers) list.add(number);
    for (size_t n = 0; list.terms.size() < count; n++) list.add(triangle.next(Num(list.terms[n])));
    list.terms.resize(count);
    return list.terms;
}

vector<Num> positions(const Input &in, size_t, Limits &) {
    vector<Num> found;
    for (size_t i = 0; i < in.terms[0].size(); i++)
        if (in.terms[0][i] == Num(in.numbers[0])) found.push_back(in.first + (ll)i);
    return found;
}

vector<size_t> places_of_records(const vector<Num> &terms) {
    vector<size_t> found;
    for (size_t i = 0; i < terms.size(); i++)
        if (found.empty() || terms[i] > terms[found.back()]) found.push_back(i);
    return found;
}

vector<Num> records(const Input &in, size_t, Limits &) {
    vector<Num> found;
    for (size_t place : places_of_records(in.terms[0])) found.push_back(in.terms[0][place]);
    return found;
}

vector<Num> record_positions(const Input &in, size_t, Limits &) {
    vector<Num> found;
    for (size_t place : places_of_records(in.terms[0])) found.push_back(in.first + (ll)place);
    return found;
}

vector<Num> missing_from(const Input &in, size_t count, Limits &limits) {
    vector<Num> found;
    Num next = in.numbers[0], before = in.terms[0].empty() ? Num(0) : in.terms[0][0];
    for (const Num &term : in.terms[0]) {
        if (term < before) throw EvalError(Failure::Internal, "the complement needs a sequence that doesn't decrease");
        for (; next < term && found.size() < count; next = next + 1) found.push_back(next), limits.tick(20);
        if (next == term) next = next + 1;
        before = term;
    }
    return found;
}

vector<Num> inverse(const Input &in, size_t, Limits &) {
    const vector<Num> &terms = in.terms[0];
    vector<Num> found(terms.size(), LLONG_MIN);
    for (size_t i = 0; i < terms.size(); i++) {
        const Num place = terms[i] - in.first;
        if (place < Num(0)) throw EvalError(Failure::Internal, "the sequence isn't a permutation of the numbers from its offset on");
        if (place >= Num((ll)terms.size())) continue;
        Num &at = found[(size_t)place.small()];
        if (at != Num(LLONG_MIN)) throw EvalError(Failure::Internal, "the sequence isn't a permutation, because it has a number twice");
        at = in.first + (ll)i;
    }
    size_t known = 0;  // as many as are certain without the terms after these
    while (known < found.size() && found[known] != Num(LLONG_MIN)) known++;
    found.resize(known);
    return found;
}

vector<Num> first_positions(const Input &in, size_t count, Limits &limits) {
    const vector<Num> &terms = in.terms[0];
    const ll start = in.numbers[0];
    vector<Num> found(count, LLONG_MIN);
    for (size_t i = 0; i < terms.size(); i++) {
        limits.tick(10);
        const Num place = terms[i] - start;
        if (place < Num(0) || place >= Num((ll)count)) continue;
        Num &at = found[(size_t)place.small()];
        if (at == Num(LLONG_MIN)) at = in.first + (ll)i;
    }
    size_t known = 0;
    while (known < found.size() && found[known] != Num(LLONG_MIN)) known++;
    found.resize(known);
    return found;
}

vector<Num> run_lengths(const Input &in, size_t, Limits &limits) {
    const vector<Num> &terms = in.terms[0];
    vector<Num> found;
    size_t i = 0;
    while (i < terms.size()) {
        size_t j = i + 1;
        while (j < terms.size() && terms[j] == terms[i]) j++, limits.tick(10);
        if (j == terms.size()) break;  // the last run may continue past this prefix
        found.push_back((ll)(j - i));
        i = j;
    }
    return found;
}

vector<Num> run_lengths_of(const Input &in, size_t, Limits &limits) {
    const vector<Num> &terms = in.terms[0];
    const Num target(in.numbers[0]);
    vector<Num> found;
    size_t i = 0;
    while (i < terms.size()) {
        size_t j = i + 1;
        while (j < terms.size() && terms[j] == terms[i]) j++, limits.tick(10);
        if (j == terms.size()) break;  // the last run may continue past this prefix
        if (terms[i] == target) found.push_back((ll)(j - i));
        i = j;
    }
    return found;
}

vector<Num> fixed_points(const Input &in, size_t, Limits &limits) {
    vector<Num> found;
    for (size_t i = 0; i < in.terms[0].size(); i++) {
        limits.tick(10);
        if (in.terms[0][i] == Num(in.first + (ll)i)) found.push_back(in.first + (ll)i);
    }
    return found;
}

vector<Num> prime_positions(const Input &in, size_t, Limits &limits) {
    vector<Num> found;
    for (size_t i = 0; i < in.terms[0].size(); i++) {
        limits.tick(100);
        const Num &term = in.terms[0][i];
        if (!term.is_small()) throw EvalError(Failure::TooLarge, "the term is too large to test for primality here");
        if (is_prime(term.small())) found.push_back(in.first + (ll)i);
    }
    return found;
}

// ---- term by term ----

template <bool add>
vector<Num> combined(const Input &in, size_t count, Limits &limits) {
    List list(limits);
    for (size_t i = 0; i < count; i++) list.add(add ? in.terms[0][i] + in.terms[1][i] : in.terms[0][i] - in.terms[1][i]);
    return list.terms;
}

vector<Num> modulo(const Input &in, size_t, Limits &limits) {
    List list(limits);
    const Num divisor = in.numbers[0];
    for (const Num &term : in.terms[0]) {
        const Num rest = term % divisor;
        list.add(rest < Num(0) ? rest + divisor : rest);
    }
    return list.terms;
}

// ---- equal terms ----

vector<Num> restricted_growth(const Input &in, size_t count, Limits &limits) {
    map<vector<Num>, ll> numbers;
    vector<Num> found;
    for (size_t i = 0; i < count; i++) {
        vector<Num> key;
        for (const vector<Num> &terms : in.terms) key.push_back(terms[i]), limits.tick(200 + terms[i].limbs());
        found.push_back(numbers.try_emplace(std::move(key), (ll)numbers.size() + 1).first->second);
    }
    return found;
}

vector<Num> ordinal(const Input &in, size_t, Limits &limits) {
    map<Num, ll> times;
    vector<Num> found;
    for (const Num &term : in.terms[0]) found.push_back(++times[term]), limits.tick(200 + term.limbs());
    return found;
}

// ---- divisors ----

// These go from each d to its multiples, which takes about n log n steps and needs no factors. Place i is for n = i + 1.

void add_product(Num &sum, const Num &a, const Num &b, Limits &limits) {
    limits.tick(10 + (ll)a.limbs() * b.limbs());
    sum = sum + a * b;
}

vector<Num> checked(vector<Num> terms, Limits &limits) {  // their size, which List looks at
    List list(limits);
    for (Num &term : terms) list.add(std::move(term));
    return list.terms;
}

vector<Num> dirichlet(const Input &in, size_t count, Limits &limits) {
    vector<Num> sums(count, 0);
    for (size_t d = 1; d <= count; d++) {
        if (in.terms[0][d - 1] == Num(0)) continue;
        for (size_t k = 1; k * d <= count; k++) add_product(sums[k * d - 1], in.terms[0][d - 1], in.terms[1][k - 1], limits);
    }
    return checked(std::move(sums), limits);
}

// c(1) = 1 / b(1), and b(1) c(n) = -(the sum of b(n/d) c(d) for d < n). When the loop comes to n, that sum is complete.
vector<Num> inverse_dirichlet(const Input &in, size_t count, Limits &limits) {
    const vector<Num> &b = in.terms[0];
    if (b[0].abs() != Num(1)) throw EvalError(Failure::Internal, "the Dirichlet inverse needs 1 or -1 as the first term");
    vector<Num> c(count, 0);
    for (size_t n = 1; n <= count; n++) {
        c[n - 1] = n == 1 ? b[0] : -(b[0] * c[n - 1]);
        if (c[n - 1] == Num(0)) continue;
        for (size_t k = 2; k * n <= count; k++) add_product(c[k * n - 1], c[n - 1], b[k - 1], limits);
    }
    return checked(std::move(c), limits);
}

// The n-th term of a Dirichlet power only needs the first n terms, so the powers grow together with the sequence. It takes each
// power that is needed for the p-th from two smaller ones: e = e/2 + e/2, or (e - 1) + 1.
vector<Num> shifted_by_dirichlet(const Input &in, size_t count, Limits &limits) {
    const ll wanted = in.numbers[0];
    if (wanted < 2 || wanted > 1000000 || in.numbers.size() < 2)
        throw EvalError(Failure::Internal, "shifted_by_dirichlet needs a power of at least 2, and the first terms");
    map<ll, vector<Num>> powers{{1, {}}};  // in order, so the smaller ones come first
    for (ll e = wanted; e > 1; e = e % 2 ? e - 1 : e / 2) powers[e];
    List list(limits);
    for (size_t i = 1; i < in.numbers.size(); i++) list.add(in.numbers[i]);
    for (size_t n = 1; list.terms.size() < count; n++) {
        for (auto &[e, terms] : powers) {
            if (e == 1) {
                terms.push_back(list.terms[n - 1]);
                continue;
            }
            const vector<Num> &a = powers[e % 2 ? e - 1 : e / 2], &b = powers[e % 2 ? 1 : e / 2];
            Num sum = 0;
            for (size_t d = 1; d * d <= n; d++) {
                limits.tick(1);
                if (n % d != 0) continue;
                add_product(sum, a[d - 1], b[n / d - 1], limits);
                if (d * d != n) add_product(sum, a[n / d - 1], b[d - 1], limits);
            }
            terms.push_back(sum);
        }
        list.add(powers[wanted].back());
    }
    list.terms.resize(count);
    return list.terms;
}

vector<Num> moebius_transform(const Input &in, size_t count, Limits &limits) {
    vector<Num> ones(count, 1);
    const Input all{{std::move(ones)}, {}, 1};
    return dirichlet({{in.terms[0], inverse_dirichlet(all, count, limits)}, {}, 1}, count, limits);
}

vector<int> prime_factors_up_to(size_t count) {  // how many, with multiplicity. Place i is for n = i + 1
    vector<int> number(count, 0);
    for (size_t p = 2; p <= count; p++) {
        if (number[p - 1]) continue;
        for (size_t power = p; power <= count; power *= p)
            for (size_t n = power; n <= count; n += power) number[n - 1]++;
    }
    return number;
}

// The root is the sum of binomial(1/2,k) x^k, where x is b without b(1) = 1 and the powers are Dirichlet convolutions. The
// k-th power of x is 0 at all n with fewer than k prime factors, and 4^k binomial(1/2,k) is a whole number. So with w prime
// factors, 4^w c(n) is one too. As 4^w is completely multiplicative, these are the root of 4^w b(n), without fractions:
//   2 c(n) = b(n) - (the sum of c(d) c(n/d) for 1 < d < n)
template <bool denominators>
vector<Num> dirichlet_root(const Input &in, size_t count, Limits &limits) {
    if (in.terms[0][0] != Num(1)) throw EvalError(Failure::Internal, "the Dirichlet root needs 1 as the first term");
    const vector<int> factors = prime_factors_up_to(count);
    vector<Num> powers{1}, rest(count, 0), root(count, 0), found;
    while (powers.size() < 64) powers.push_back(powers.back() * Num(4));
    for (size_t n = 1; n <= count; n++) {
        const Num twice = in.terms[0][n - 1] * powers[factors[n - 1]] - rest[n - 1];
        root[n - 1] = n == 1 ? Num(1) : twice / Num(2);
        if (n == 1 || root[n - 1] == Num(0)) continue;
        // each pair of d and k once, when the loop comes to the larger one
        for (size_t k = 2; k <= n && k * n <= count; k++)
            add_product(rest[k * n - 1], root[n - 1], k == n ? root[k - 1] : root[k - 1] * Num(2), limits);
    }
    List list(limits);
    for (size_t i = 0; i < count; i++) {
        Num top = root[i], bottom = powers[factors[i]];
        while (bottom != Num(1) && top % Num(2) == Num(0)) top = top / Num(2), bottom = bottom / Num(2);
        list.add(denominators ? bottom : top);
    }
    return list.terms;
}

struct Transform {
    string name;
    int sequences, numbers;  // in the brackets. -1 of them are one or more
    // How many terms of the sequences are enough for "count" terms. If there is no such number, it is empty, and the
    // transform gets more and more until it has found enough.
    ll (*needs)(ll count, const vector<ll> &numbers);
    vector<Num> (*apply)(const Input &in, size_t count, Limits &limits);
    string description;  // # and $ stand for the sequences, & for all of them, and @ for the numbers
    bool direct = false;  // can one term come from a few terms of the sequence, see term_at?
    bool from_one = false;  // do the sequences have to start at n = 1?
};

ll as_many(ll count, const vector<ll> &) { return count; }
ll some_more(ll count, const vector<ll> &numbers) { return count + numbers[0]; }

const vector<Transform> TRANSFORMS{
    {"sums", 1, 0, as_many, sums, "the partial sums of #"},
    {"products", 1, 0, as_many, products, "the partial products of #"},
    {"differences", 1, 1, some_more, differences, "the differences of #, taken this many times: @", true},
    {"every", 1, 2, [](ll count, const vector<ll> &numbers) { return (count - 1) * numbers[0] + numbers[1] + 1; },
     every, "every k-th term of # after the first s, for k, s = @", true},
    {"skip", 1, 1, some_more, skip, "# without the first terms, this many: @", true},
    {"prepend", 1, -1, [](ll count, const vector<ll> &numbers) { return max(count - (ll)numbers.size(), 0LL); },
     prepend, "@ and then #", true},
    {"convolution", 2, 0, as_many, convolution, "the convolution of # and $"},
    {"inverse_convolution", 1, 0, as_many, inverse_convolution, "the inverse of # for convolutions"},
    {"binomial_transform", 1, 0, as_many, by_triangle<Triangle::Binomial>, "the binomial transform of #, with a triangle of sums"},
    {"inverse_binomial_transform", 1, 0, as_many, by_triangle<Triangle::InverseBinomial>,
     "the inverse binomial transform of #, with a triangle of differences"},
    {"boustrophedon", 1, 0, as_many, by_triangle<Triangle::Boustrophedon>,
     "the boustrophedon transform of #, with Seidel's triangle, where every other row goes backward"},
    {"shifted_by_binomial", 0, -1, as_many, shifted_by<Triangle::Binomial>,
     "the sequence that the binomial transform shifts left, from its first terms @"},
    {"shifted_by_boustrophedon", 0, -1, as_many, shifted_by<Triangle::Boustrophedon>,
     "the sequence that the boustrophedon transform shifts left, from its first terms @"},
    {"positions", 1, 1, nullptr, positions, "the positions of @ in #"},
    {"records", 1, 0, nullptr, records, "the records in #"},
    {"record_positions", 1, 0, nullptr, record_positions, "the positions of the records in #"},
    {"missing_from", 1, 1, nullptr, missing_from, "the numbers from @ on that aren't in #"},
    {"inverse", 1, 0, nullptr, inverse, "the inverse of the permutation #"},
    {"first_positions", 1, 1, nullptr, first_positions, "the first positions of @, @+1, ... in #"},
    {"run_lengths", 1, 0, nullptr, run_lengths, "the lengths of runs of equal terms in #"},
    {"run_lengths_of", 1, 1, nullptr, run_lengths_of, "the lengths of runs of @ in #"},
    {"fixed_points", 1, 0, nullptr, fixed_points, "the fixed points of #"},
    {"prime_positions", 1, 0, nullptr, prime_positions, "the positions of primes in #"},
    {"plus", 2, 0, as_many, combined<true>, "the sum of # and $, term by term"},
    {"minus", 2, 0, as_many, combined<false>, "# minus $, term by term"},
    {"modulo", 1, 1, as_many, modulo, "# mod @"},
    {"restricted_growth", -1, 0, as_many, restricted_growth,
     "a number for each n that is the same as for an earlier n if these are the same: &. New numbers are 1, 2, 3, ... in order"},
    {"ordinal", 1, 0, as_many, ordinal, "how many terms so far are the same, for #"},
    {"dirichlet", 2, 0, as_many, dirichlet, "the Dirichlet convolution of # and $", false, true},
    {"shifted_by_dirichlet", 0, -1, as_many, shifted_by_dirichlet,
     "the sequence that goes on with a Dirichlet power of itself. The power and the first terms are @"},
    {"inverse_dirichlet", 1, 0, as_many, inverse_dirichlet, "the Dirichlet inverse of #", false, true},
    {"dirichlet_root", 1, 0, as_many, dirichlet_root<false>,
     "the numerators of the sequence whose Dirichlet convolution with itself is #", false, true},
    {"dirichlet_root_denominators", 1, 0, as_many, dirichlet_root<true>,
     "the denominators of the sequence whose Dirichlet convolution with itself is #", false, true},
    {"moebius_transform", 1, 0, as_many, moebius_transform, "the Moebius transform of #", false, true},
};

// ---- reading them ----

const string RECORDS = "multiplicative_records";

struct Source {
    int id = 0;                       // a sequence, or
    optional<NativeSequence> values = {};  // a formula, or
    const Transform *transform = nullptr;
    vector<Source> sources = {};
    vector<ll> numbers = {};
    string text = {};
};

// The parts between the commas, but not those inside of brackets
vector<string> split_arguments(const string &text) {
    vector<string> parts(1);
    int depth = 0;
    for (char c : text) {
        depth += (c == '(') - (c == ')');
        if (c == ',' && depth == 0) parts.emplace_back();
        else parts.back() += c;
        if (depth < 0) throw runtime_error("a bracket is missing in " + text);
    }
    if (depth != 0) throw runtime_error("a bracket is missing in " + text);
    return parts;
}

bool is_sequence(const string &text) {
    return text.size() == 7 && text[0] == 'A' && text.find_first_not_of("0123456789", 1) == string::npos;
}

// The word before the first bracket, if that is closed by the last character of the text
string name_before_brackets(const string &text) {
    const size_t open = text.find('(');
    if (open == string::npos || text.back() != ')') return "";
    int depth = 0;
    for (size_t i = open; i < text.size(); i++) {
        depth += (text[i] == '(') - (text[i] == ')');
        if (depth == 0 && i + 1 < text.size()) return "";
    }
    return text.substr(0, open);
}

const Transform *find_transform(const string &name) {
    for (const Transform &transform : TRANSFORMS)
        if (transform.name == name) return &transform;
    return nullptr;
}

ll read_small(const string &text) {
    const vector<Num> numbers = read_numbers(text);
    if (numbers.size() != 1 || !numbers[0].is_small()) throw runtime_error("a number is too large");
    return numbers[0].small();
}

bool is_number(const string &text) {
    const size_t digits = text.rfind('-', 0) == 0 ? 1 : 0;
    return text.size() > digits && text.find_first_not_of("0123456789", digits) == string::npos;
}

void check_numbers(const Transform &transform, const vector<ll> &numbers) {
    if (transform.name == "positions" || transform.name == "missing_from" || transform.numbers < 0) return;  // any number
    constexpr ll MOST = 1000000000;
    const bool fine = all_of(numbers.begin(), numbers.end(), [](ll x) { return x >= 0 && x <= MOST; });
    if (!fine || ((transform.name == "every" || transform.name == "modulo") && numbers[0] == 0) || (transform.name == "differences" && numbers[0] > 60))
        throw runtime_error("a number of " + transform.name + " is out of range");
}

Source read_source(const string &text, const FindSequence &find) {
    if (is_sequence(text)) return {.id = stoi(text.substr(1)), .text = text};
    const string name = name_before_brackets(text);
    if (name.empty()) throw runtime_error("cannot read the transform " + text);
    const string inside = text.substr(name.size() + 1, text.size() - name.size() - 2);
    if (name == "terms") {
        const size_t comma = inside.find(',');
        if (comma == string::npos || !is_number(inside.substr(0, comma))) throw runtime_error("terms() needs the first n and a formula");
        NativeSequence values = formula_sequence(inside.substr(comma + 1), read_small(inside.substr(0, comma)), {}, find);
        if (values.list) throw runtime_error("terms() can't have a recurrence");
        return {.values = std::move(values), .text = text};
    }
    if (name == RECORDS) return {.values = multiplicative_records(split_arguments(inside), 1), .text = text};
    Source source{.transform = find_transform(name), .text = text};
    if (!source.transform) throw runtime_error("there is no transform " + name);
    for (const string &part : split_arguments(inside)) {
        if (is_number(part)) source.numbers.push_back(read_small(part));
        else source.sources.push_back(read_source(part, find));
    }
    const Transform &transform = *source.transform;
    const bool enough = transform.numbers < 0 ? !source.numbers.empty() : (int)source.numbers.size() == transform.numbers;
    const bool all_sequences = transform.sequences < 0 ? !source.sources.empty() : (int)source.sources.size() == transform.sequences;
    if (!enough || !all_sequences) throw runtime_error("wrong number of arguments in " + text);
    check_numbers(transform, source.numbers);
    return source;
}

string describe(const Source &source) {
    if (source.values && source.values->list) return source.values->method;
    if (source.values) {
        const size_t comma = source.text.find(',');
        const string first = source.text.substr(6, comma - 6), formula = source.text.substr(comma + 1);
        return "the numbers " + formula.substr(0, formula.size() - 1) + " from n = " + first + " on";
    }
    if (!source.transform) return source.text;
    string numbers, result;
    for (ll x : source.numbers) numbers += (numbers.empty() ? "" : ", ") + std::to_string(x);
    for (char c : source.transform->description) {
        if (c == '#') result += describe(source.sources[0]);
        else if (c == '$') result += describe(source.sources[1]);
        else if (c == '&') {
            for (const Source &inside : source.sources) result += (&inside == &source.sources[0] ? "" : "; ") + describe(inside);
        }
        else if (c == '@') result += numbers;
        else result += c;
    }
    return result;
}

// ---- calculating ----

constexpr ll MOST_BEFORE_ONE = 100;

ll first_index(const Source &source, OtherTerms &others) {
    if (source.values) return source.values->offset;
    if (source.id) return others.sequence(source.id).offset;
    if (source.sources.empty()) return 0;
    if (source.transform->from_one) return 1;
    const ll inside = first_index(source.sources[0], others);
    if (source.transform->name == "skip") return inside + source.numbers[0];
    if (source.transform->name == "prepend") return inside - (ll)source.numbers.size();
    return inside;
}

vector<Num> first_terms(const Source &source, size_t count, OtherTerms &others, Limits &limits);

vector<Num> terms_of_sequence(const NativeSequence &sequence, size_t count, Limits &limits) {
    const ll last = sequence.offset + (ll)count - 1;
    if (sequence.largest && last > *sequence.largest)
        throw EvalError(Failure::TooLarge, "it needs a term of another sequence whose algorithm only goes up to n = " +
                                               std::to_string(*sequence.largest));
    if (sequence.list) {
        vector<Num> terms = sequence.list(last, limits);
        terms.resize(count);
        return terms;
    }
    const ComputeOne compute = compute_several(sequence);
    List list(limits);
    for (ll n = sequence.offset; n <= last; n++) {
        limits.tick(1000);  // even a quick one, such as to factor a small number, takes about a microsecond
        list.add(compute(n, limits));
    }
    return list.terms;
}

Input input_for(const Source &source, size_t needed, OtherTerms &others, Limits &limits) {
    Input in{{}, source.numbers, first_index(source, others)};
    if (source.transform->from_one) in.first = 1;
    for (const Source &inside : source.sources) {
        const ll before = source.transform->from_one ? 1 - first_index(inside, others) : 0;  // terms such as b(0)
        if (before < 0 || before > MOST_BEFORE_ONE)
            throw EvalError(Failure::Internal, source.transform->name + " needs sequences that start at n = 1");
        vector<Num> terms = first_terms(inside, needed + (size_t)before, others, limits);
        terms.erase(terms.begin(), terms.begin() + before);
        in.terms.push_back(std::move(terms));
    }
    return in;
}

// Takes more and more terms of the sequence until the transform has found enough in them. If the sequence doesn't have as
// many, it looks for the most that it has.
vector<Num> search(const Source &source, size_t count, OtherTerms &others, Limits &limits) {
    size_t too_few = 0, too_many = MOST_TERMS + 1, needed = 2 * count + 60;
    optional<EvalError> reason;
    while (needed > too_few) {
        try {
            const Input in = input_for(source, needed, others, limits);
            limits.tick(20 * (ll)needed);
            vector<Num> found = source.transform->apply(in, count, limits);
            if (found.size() >= count) {
                found.resize(count);
                return found;
            }
            too_few = needed;
        }
        catch (const EvalError &error) {
            if (error.kind != Failure::TooLarge) throw;
            too_many = needed;
            reason = error;
        }
        needed = min(2 * needed, too_few + (too_many - too_few) / 2);
    }
    if (reason) throw *reason;
    throw EvalError(Failure::TooLarge, "it needs too many terms of another sequence");
}

vector<Num> first_terms(const Source &source, size_t count, OtherTerms &others, Limits &limits) {
    if (count == 0) return {};
    if (source.values) return terms_of_sequence(*source.values, count, limits);
    if (source.id) return terms_of_sequence(others.sequence(source.id), count, limits);
    if (!source.transform->needs) return search(source, count, others, limits);
    const ll needed = source.transform->needs((ll)count, source.numbers);
    if (needed > (ll)MOST_TERMS) throw EvalError(Failure::TooLarge, "it needs too many terms of another sequence");
    const Input in = input_for(source, (size_t)needed, others, limits);
    return source.transform->apply(in, count, limits);
}

bool is_direct(const Source &source) {
    if (source.values && source.values->list) return false;
    return !source.transform || (source.transform->direct && is_direct(source.sources[0]));
}

// One term of a direct transform, without all those before it. place 0 is the first.
Num term_at(const Source &source, ll place, OtherTerms &others, Limits &limits) {
    if (source.values) return compute_native(*source.values, source.values->offset + place, limits);
    if (source.id) return others.at(source.id, others.sequence(source.id).offset + place, limits);
    const Source &inside = source.sources[0];
    const vector<ll> &numbers = source.numbers;
    const string &name = source.transform->name;
    if (name == "every") return term_at(inside, place * numbers[0] + numbers[1], others, limits);
    if (name == "skip") return term_at(inside, place + numbers[0], others, limits);
    if (name == "prepend") return place < (ll)numbers.size() ? Num(numbers[place]) : term_at(inside, place - (ll)numbers.size(), others, limits);
    Num sum = 0, binomial = 1;  // the k-th differences: the sum of (-1)^(k-j) binomial(k,j) b(place + j)
    const ll k = numbers[0];
    for (ll j = 0; j <= k; j++) {
        const Num part = binomial * term_at(inside, place + j, others, limits);
        sum = (k - j) % 2 ? sum - part : sum + part;
        binomial = binomial * (k - j) / (j + 1);
        limits.tick(10 + part.limbs());
    }
    return sum;
}

constexpr ll LARGEST_PLACE = 1000000000000000;  // so that places times the k of every() fit

}  // namespace

bool is_transform(const string &text) {
    const string name = name_before_brackets(text);
    return is_sequence(text) || name == "terms" || name == RECORDS || find_transform(name);
}

NativeSequence transform_sequence(const string &text, ll offset, const vector<Num> &first, const FindSequence &find) {
    vector<int> ids;
    static const regex SEQUENCE("A([0-9]{6})");
    for (sregex_iterator it(text.begin(), text.end(), SEQUENCE), end; it != end; ++it) ids.push_back(stoi((*it)[1]));
    sort(ids.begin(), ids.end());
    ids.erase(unique(ids.begin(), ids.end()), ids.end());

    if (!is_transform(text)) {
        NativeSequence sequence = formula_sequence(text, offset, first, find);
        sequence.sources = ids;
        return sequence;
    }
    if (!first.empty()) throw runtime_error("first terms are only for formulas: use prepend(skip(...),...)");
    const auto source = make_shared<const Source>(read_source(text, find));
    NativeSequence sequence;
    sequence.offset = offset;
    sequence.sources = ids;
    sequence.method = "Calculates " + describe(*source) + ".";
    if (is_direct(*source)) {
        auto compute = [source, offset](const Num &n, OtherTerms &others, Limits &limits) {
            if (n - offset > Num(LARGEST_PLACE)) throw EvalError(Failure::TooLarge, "n is too large for this transform");
            Num value = term_at(*source, (n - offset).small(), others, limits);
            limits.check_digits((double)value.digits());
            return value;
        };
        sequence.compute = [compute, find](const Num &n, Limits &limits) {
            OtherTerms others(find);
            return compute(n, others, limits);
        };
        sequence.remembering = [compute, find]() -> ComputeOne {
            return [compute, others = make_shared<OtherTerms>(find)](const Num &n, Limits &limits) { return compute(n, *others, limits); };
        };
        return sequence;
    }
    sequence.list = [source, offset, find](ll n, Limits &limits) {
        OtherTerms others(find);
        return first_terms(*source, (size_t)(n - offset + 1), others, limits);
    };
    sequence.compute = [list = sequence.list](const Num &n, Limits &limits) { return list(n.small(), limits).back(); };
    sequence.slow_alone = true;
    return sequence;
}

// A row such as A001463,1,transform,,1000000,,sums(A001462)
// The columns are as for a formula: the largest n, the terms before a formula holds, and the text.
NativeSequence read_transform(const TableRow &row, const FindSequence &find) {
    if (!row.status.empty()) throw runtime_error("a transform has no status");
    if (!row.coefficients.empty() && !is_number(row.coefficients)) throw runtime_error("the largest n isn't a number");
    NativeSequence sequence = transform_sequence(row.formula, row.offset, read_numbers(row.first_terms), find);
    if (!row.coefficients.empty()) sequence.largest = read_small(row.coefficients);
    else if (sequence.list) throw runtime_error("a transform of whole sequences needs a largest n");
    if (sequence.largest && *sequence.largest < row.offset) throw runtime_error("the largest n is too small");
    return sequence;
}
