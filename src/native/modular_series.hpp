#pragma once

// Power series modulo a prime p, and whole numbers from their remainders modulo many primes. Only for use in src/native.
//
// Calculating modulo one prime at a time keeps every coefficient small, also where the exact ones are long fractions such
// as 1/n!. All primes are above the number of coefficients, so dividing by n! works.

#include "native/native.hpp"
#include "num/several_primes.hpp"

using Residue = uint32_t;  // a number modulo p in Montgomery form: x stands for x / 2^32, so products need no division
using Series = vector<Residue>;  // the coefficients of 1, x, x^2, ... as far as they are known

// thrown if a formula has no value modulo this prime. If that is because this number has no square root, "root" says so.
struct UnusablePrime {
    ll root = 0;
};

// Numbers modulo a prime p below 2^30
struct Modulus {
    explicit Modulus(uint32_t prime);

    uint32_t p, minus_inverse;  // -1/p modulo 2^32
    Residue square, unit;       // 2^64 mod p, to get into Montgomery form, and 2^32 mod p, which stands for 1

    uint32_t reduce(uint64_t a) const {  // a / 2^32 mod p, for a < 2^32 p
        uint32_t q = (uint32_t)a * minus_inverse;
        uint32_t result = (uint32_t)((a + (uint64_t)q * p) >> 32);
        return result >= p ? result - p : result;
    }
    Residue add(Residue a, Residue b) const { return a + b >= p ? a + b - p : a + b; }
    Residue sub(Residue a, Residue b) const { return a >= b ? a - b : a + p - b; }
    Residue negative(Residue a) const { return a ? p - a : 0; }
    Residue mul(Residue a, Residue b) const { return reduce((uint64_t)a * b); }
    Residue power(Residue a, ll exponent) const;  // exponent >= 0
    Residue invert(Residue a) const;              // a != 0
    Residue divide(Residue a, Residue b) const { return mul(a, invert(b)); }

    Residue one() const { return unit; }
    Residue from(ll value) const {
        if (value < 0 || value >= (ll)p) value = (value % (ll)p + (ll)p) % (ll)p;
        return mul((uint32_t)value, square);
    }
    uint32_t remainder(Residue a) const { return reduce(a); }  // 0 to p - 1
    // (low + 2^32 high) / 2^32 for sums of up to 2^29 numbers of 32 bits, such as those in ColumnSums
    Residue reduce_sum(uint64_t low, uint64_t high) const { return add(reduce(low), mul(reduce(high), square)); }

    bool has_root(ll q) const { return power(from(q), (p - 1) / 2) == one(); }  // Is q a square, and not 0?
    Residue root_of_prime(ll q) const;      // the same one each time. Throws UnusablePrime if there is none
    Residue root_of_unity(ll order) const;  // the order is a power of 2 that divides p - 1
};

// What only depends on the prime and on "step", the length of the longest transform, which is a power of 2. It never
// changes, so other calculations and threads use it too.
struct FieldTables : Modulus {
    FieldTables(uint32_t prime, ll step);
    size_t bytes() const;

    vector<Residue> inverses, factorials, inverse_factorials;  // for n < step / 2
    vector<Residue> roots;  // roots[h + j] is w^j for the 2h-th root of unity w, for h = 1, 2, 4, ... and j < h
    array<uint32_t, 32> inverse_lengths{};  // 1 / 2^k for 2^k <= step, not in Montgomery form
    SimdModTable simd;                      // the roots in the order that SIMD needs
};

// The numbers modulo p, for series with up to "size" coefficients. Making one is fast if its tables are still there.
//
// SeveralField, below, has the same functions for several primes at a time. So the algorithms for series are templates, and
// work with both. The functions for lists are the loops that take the most time.
class Field : public Modulus {
public:
    using Number = Residue;
    using Series = ::Series;

    Field(uint32_t prime, ll size, Limits &limits);  // see prime_for
    ll size() const { return length; }
    // The largest prime below a number that works for series of this length: p - 1 is a multiple of a power of 2.
    // Throws if there is none left above 2^29. It remembers those that follow each other from 2^30 on.
    static uint32_t prime_for(ll size, ll below = 1 << 30);  // so that products of two residues can be reduced

    Limits &limits;

    using Modulus::add, Modulus::from;
    Residue from(const Num &value) const;
    optional<ll> small_value(Residue a, ll most) const;  // the whole number from -most to most that it stands for

    Residue inverse(ll n) const { return tables->inverses[n]; }    // 1 / n for 0 < n < size
    const Residue *inverses() const { return tables->inverses.data(); }
    Residue factorial(ll n) const { return tables->factorials[n]; }  // for 0 <= n < size
    Residue inverse_factorial(ll n) const { return tables->inverse_factorials[n]; }
    Residue imaginary_unit() const { return tables->roots.at(tables->roots.size() * 3 / 4); }  // its square is -1
    // The same root of a number for every formula, so that sqrt(2) * sqrt(3) is sqrt(6). Throws UnusablePrime if there
    // is none modulo p, which is the case for half of all primes.
    Residue square_root(ll value) const;

    // For lists of "count" numbers: to[i] = a[i] + b[i], and so on. The result can be one of the two lists.
    void add(Residue *to, const Residue *a, const Residue *b, size_t count) const;
    void subtract(Residue *to, const Residue *a, const Residue *b, size_t count) const;
    void scale(Residue *to, const Residue *from, size_t count, Residue factor) const;
    void multiply(Residue *to, const Residue *a, const Residue *b, size_t count) const;
    void multiply_by_index(Residue *to, const Residue *from, size_t count, ll start) const;  // from[i] * (start + i)
    // to[i * step] = to[i * step] + from[i] * factor, for two different lists
    void add_multiple(Residue *to, const Residue *from, size_t count, Residue factor, size_t step = 1) const;
    // the sum of a[i] b[count - 1 - i], such as for one coefficient of a product
    Residue reversed_products(const Residue *a, const Residue *b, size_t count) const {
        const SplitSum sum = ::reversed_products(a, b, count);
        return reduce_sum(sum.low, sum.high);
    }
    // For n = from, ..., count - 1, one after the other: adds the terms of the recurrence to r[n], then multiplies that by
    // factors[n * factor_step], if there are factors.
    void continue_recurrence(Residue *r, size_t from, size_t count, const RecurrenceTerms<Residue> &terms,
                             const Residue *factors = nullptr, size_t factor_step = 1) const;
    static size_t next_not_zero(const Residue *a, size_t from, size_t count);  // its position, or "count"

    void transform(Series &a) const;       // the number theoretic transform; the length is a power of 2
    void transform_back(Series &a) const;
    void transform_scalar(Series &a) const;  // fallback without SIMD, also used to test the SIMD path
    void transform_back_scalar(Series &a) const;
    void pointwise_mul(Series &a, const Series &b) const;  // a[i] *= b[i] (both Montgomery); output below 2p
    mutable ll transform_work = 0;  // how much of the counted work was for transforms with SIMD

private:
    const ll length;
    const shared_ptr<const FieldTables> tables;
};

#ifdef HAS_SIMD_NTT
template <size_t COUNT>
using SeveralSeries = vector<Several<COUNT>, ReusingAllocator<Several<COUNT>>>;

// thrown if a number is 0 modulo some of several primes, but not all, and something is divided by it. That happens about
// once in 10^8 times by chance. Then these primes have to be used one by one.
struct DifferentPrimes {};

// What FieldTables has, for several primes
template <size_t COUNT>
struct SeveralTables {
    using Primes = array<uint32_t, COUNT>;
    using Number = Several<COUNT>;
    SeveralTables(const Primes &primes, ll step);
    size_t bytes() const;

    vector<Modulus> each;
    SeveralModuli<COUNT> moduli;
    Number square, one;
    vector<Number> inverses, factorials, inverse_factorials, roots, inverse_lengths;  // all in Montgomery form
};

// The same as Field for four or eight primes at a time. Only use this if can_use_simd() is true.
template <size_t COUNT>
class SeveralField {
public:
    using Number = Several<COUNT>;
    using Series = SeveralSeries<COUNT>;
    using Primes = SeveralTables<COUNT>::Primes;

    SeveralField(const Primes &primes, ll size, Limits &limits);
    ll size() const { return length; }

    Limits &limits;

    Number add(const Number &a, const Number &b) const { return one_by_one<&Simd::add>(a, b); }
    Number sub(const Number &a, const Number &b) const { return one_by_one<&Simd::subtract>(a, b); }
    Number mul(const Number &a, const Number &b) const { return one_by_one<&Simd::multiply>(a, b); }
    Number negative(const Number &a) const { return sub(0, a); }
    Number power(Number a, ll exponent) const;
    Number invert(const Number &a) const;  // throws DifferentPrimes if a is 0 for some primes
    Number divide(const Number &a, const Number &b) const { return mul(a, invert(b)); }

    Number one() const { return tables->one; }
    Number from(ll value) const;
    Number from(const Num &value) const;
    optional<ll> small_value(const Number &a, ll most) const;
    const Number &inverse(ll n) const { return tables->inverses[n]; }
    const Number *inverses() const { return tables->inverses.data(); }
    const Number &factorial(ll n) const { return tables->factorials[n]; }
    const Number &inverse_factorial(ll n) const { return tables->inverse_factorials[n]; }
    Number imaginary_unit() const { return tables->roots.at(tables->roots.size() * 3 / 4); }
    Number square_root(ll value) const;

    void add(Number *to, const Number *a, const Number *b, size_t count) const { simd.add(to, a, b, count); }
    void subtract(Number *to, const Number *a, const Number *b, size_t count) const { simd.subtract(to, a, b, count); }
    void scale(Number *to, const Number *from, size_t count, const Number &factor) const {
        simd.scale(to, from, count, factor);
    }
    void multiply(Number *to, const Number *a, const Number *b, size_t count) const { simd.multiply(to, a, b, count); }
    void multiply_by_index(Number *to, const Number *from, size_t count, ll start) const {
        simd.multiply_by_index(to, from, count, this->from(start), one());
    }
    void add_multiple(Number *to, const Number *from, size_t count, const Number &factor, size_t step = 1) const {
        simd.add_multiple(to, from, count, factor, step);
    }
    Number reversed_products(const Number *a, const Number *b, size_t count) const {
        return simd.reversed_products(a, b, count, tables->square);
    }
    void continue_recurrence(Number *r, size_t from, size_t count, const RecurrenceTerms<Number> &terms,
                             const Number *factors = nullptr, size_t factor_step = 1) const {
        simd.continue_recurrence(r, from, count, terms, factors, factor_step);
    }
    static size_t next_not_zero(const Number *a, size_t from, size_t count) {
        return Simd::next_not_zero(a, from, count);
    }

    void transform(Series &a) const;  // the result is below 2p
    void transform_back(Series &a) const;
    void pointwise_mul(Series &a, const Series &b) const { multiply(a.data(), a.data(), b.data(), a.size()); }

private:
    using Simd = SimdSeveral<COUNT>;
    using ForLists = void (Simd::*)(Number *, const Number *, const Number *, size_t) const;

    const ll length;
    const shared_ptr<const SeveralTables<COUNT>> tables;
    const Simd simd;

    template <ForLists FUNCTION>
    Number one_by_one(const Number &a, const Number &b) const {
        Number result;
        (simd.*FUNCTION)(&result, &a, &b, 1);
        return result;
    }
};
using FourField = SeveralField<4>;
using EightField = SeveralField<8>;  // only if HAS_EIGHT_LANES is defined
#endif

// Calls the function with a Field of the next prime below the given one for which it works, and says which that was.
template <class Function>
auto with_next_prime(ll size, ll &below, Limits &limits, Function function) {
    static constexpr int MOST_REFUSED = 500;
    for (int refused = 0; refused < MOST_REFUSED; refused++) {
        const Field f(Field::prime_for(size, below), size, limits);
        below = f.p;
        try {
            return function(f);
        }
        catch (const UnusablePrime &) {
        }
    }
    throw EvalError(Failure::Internal, "the formula has too many different roots");
}

// Series for a Field or a SeveralField
template <class F>
using SeriesOf = typename F::Series;

// The result has as many coefficients as both have, because the others aren't known.
template <class F> SeriesOf<F> add(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b);
template <class F> SeriesOf<F> subtract(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b);
template <class F> SeriesOf<F> scale(const F &f, SeriesOf<F> a, typename F::Number factor);
template <class F> SeriesOf<F> multiply(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b);
// b can start with zeros if a starts with as many. Each one costs a coefficient at the end.
template <class F> SeriesOf<F> divide(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b);
template <class F> SeriesOf<F> exp(const F &f, const SeriesOf<F> &a);  // a starts with 0
template <class F> SeriesOf<F> log(const F &f, const SeriesOf<F> &a);  // a starts with 1
// a^(top / bottom). For a root, the first number of a that isn't 0 has to be the power of a small whole number, or for a
// square root any small whole number, or 1 divided by one of these.
template <class F> SeriesOf<F> power(const F &f, const SeriesOf<F> &a, ll top, ll bottom);
// the g with a(g(x)) = x; a starts with 0 and a number that isn't 0
template <class F> SeriesOf<F> reverse(const F &f, const SeriesOf<F> &a);
// a(b(x)); b starts with 0
template <class F> SeriesOf<F> compose(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b);
template <class F> SeriesOf<F> derivative(const F &f, const SeriesOf<F> &a);  // one coefficient less
template <class F> SeriesOf<F> integral(const F &f, const SeriesOf<F> &a);  // starts with 0, and has one more
// the product of 1 / (1 - x^k)^a(k) for k >= 1; a starts with 0
template <class F> SeriesOf<F> euler_transform(const F &f, const SeriesOf<F> &a);

// Whole numbers, positive or negative, from their remainders. remainders() gives those of all "count" numbers modulo one
// prime, in Montgomery form, and is called for one prime after the other. "size" is for the Field.
//
// A number x is found digit by digit, as x = d0 + d1 p0 + d2 p0 p1 + ... (Garner's algorithm). It is complete when the
// next digits are all 0, or all as large as possible, which is how a negative number ends. Three such digits in a row
// have a chance of about 2^-90 if the number isn't complete. A number that isn't whole never gets there.
//
// If there are remainders for several primes at a time too, it uses them if this computer can, which is much faster. The
// primes, the numbers and the counted work are the same as without.
struct Remainders {
    function<Series(const Field &)> one;
#ifdef HAS_SIMD_NTT
    function<SeveralSeries<4>(const FourField &)> four = {};
    function<SeveralSeries<8>(const EightField &)> eight = {};  // isn't used without HAS_EIGHT_LANES
#endif
    // How much work was for what is the same for all primes, so that only the first one needed it
    function<ll()> shared_work = [] { return 0; };
};
vector<BigInt> whole_numbers(size_t count, ll size, const Remainders &remainders, Limits &limits);
vector<BigInt> whole_numbers(size_t count, ll size, const function<Series(const Field &)> &remainders, Limits &limits);

// The same for fractions, as (numerator, denominator) in lowest terms with a denominator above 0. A fraction is accepted
// when the primes have at least 27 digits more than the two numbers together, so by chance it is wrong once in 10^27.
vector<pair<BigInt, BigInt>> fractions(size_t count, ll size, const Remainders &remainders, Limits &limits);
vector<pair<BigInt, BigInt>> fractions(size_t count, ll size, const function<Series(const Field &)> &remainders,
                                       Limits &limits);
