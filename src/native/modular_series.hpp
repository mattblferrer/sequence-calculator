#pragma once

// Power series modulo a prime p, and whole numbers from their remainders modulo many primes. Only for use in src/native.
//
// Calculating modulo one prime at a time keeps every coefficient small, also where the exact ones are long fractions such
// as 1/n!. All primes are above the number of coefficients, so dividing by n! works.

#include "native/native.hpp"

using Residue = uint32_t;  // a number modulo p in Montgomery form: x stands for x / 2^32, so products need no division
using Series = vector<Residue>;  // the coefficients of 1, x, x^2, ... as far as they are known

struct UnusablePrime {};  // thrown if a formula has no value modulo this prime

// What only depends on the prime and on "step", the length of the longest transform, which is a power of 2. It never
// changes, so other calculations and threads use it too.
struct FieldTables {
    FieldTables(uint32_t prime, ll step);
    size_t bytes() const;

    uint32_t p, minus_inverse;  // -1/p modulo 2^32
    Residue square, one;        // 2^64 mod p, to get into Montgomery form, and 2^32 mod p, which stands for 1
    vector<Residue> inverses, factorials, inverse_factorials;  // for n < step / 2
    vector<Residue> roots;  // roots[h + j] is w^j for the 2h-th root of unity w, for h = 1, 2, 4, ... and j < h
    array<uint32_t, 32> inverse_lengths{};  // 1 / 2^k for 2^k <= step, not in Montgomery form
    SimdModTable simd;                      // the roots in the order that SIMD needs

    Residue mul(Residue a, Residue b) const { return reduce((uint64_t)a * b); }
    Residue power(Residue a, ll exponent) const;  // exponent >= 0
    uint32_t reduce(uint64_t a) const {           // a / 2^32 mod p, for a < 2^32 p
        uint32_t q = (uint32_t)a * minus_inverse;
        uint32_t result = (uint32_t)((a + (uint64_t)q * p) >> 32);
        return result >= p ? result - p : result;
    }
};

// The numbers modulo p, for series with up to "size" coefficients. Making one is fast if its tables are still there.
class Field {
public:
    Field(uint32_t prime, ll size, Limits &limits);  // see prime_for
    ll size() const { return length; }
    // The largest prime below a number that works for series of this length: p - 1 is a multiple of a power of 2.
    // Throws if there is none left above 2^29. It remembers those that follow each other from 2^30 on.
    static uint32_t prime_for(ll size, ll below = 1 << 30);  // so that products of two residues can be reduced

    const uint32_t p;
    Limits &limits;

    Residue add(Residue a, Residue b) const { return a + b >= p ? a + b - p : a + b; }
    Residue sub(Residue a, Residue b) const { return a >= b ? a - b : a + p - b; }
    Residue negative(Residue a) const { return a ? p - a : 0; }
    Residue mul(Residue a, Residue b) const { return reduce((uint64_t)a * b); }
    Residue power(Residue a, ll exponent) const { return tables->power(a, exponent); }  // exponent >= 0
    Residue invert(Residue a) const;                                                    // a != 0
    Residue divide(Residue a, Residue b) const { return mul(a, invert(b)); }

    Residue from(ll value) const {
        if (value < 0 || value >= (ll)p) value = (value % (ll)p + (ll)p) % (ll)p;
        return mul((uint32_t)value, square);
    }
    Residue from(const Num &value) const;
    uint32_t remainder(Residue a) const { return reduce(a); }  // 0 to p - 1
    // (low + 2^32 high) / 2^32 for sums of up to 2^29 numbers of 32 bits, such as those in ColumnSums
    Residue reduce_sum(uint64_t low, uint64_t high) const { return add(reduce(low), mul(reduce(high), square)); }

    // the sum of a[i] b[count - 1 - i], such as for one coefficient of a product
    Residue reversed_products(const Residue *a, const Residue *b, size_t count) const {
        const SplitSum sum = ::reversed_products(a, b, count);
        return reduce_sum(sum.low, sum.high);
    }
    // to[i] = to[i] + from[i] * factor for the first "count" numbers of two different lists
    void add_multiple(Residue *to, const Residue *from, size_t count, Residue factor) const {
        ::add_multiple(to, from, count, reduce(factor), factor * minus_inverse, p);  // the quotient is as in FieldTables
    }

    Residue one() const { return unit; }
    Residue inverse(ll n) const { return tables->inverses[n]; }    // 1 / n for 0 < n < size
    Residue factorial(ll n) const { return tables->factorials[n]; }  // for 0 <= n < size
    Residue inverse_factorial(ll n) const { return tables->inverse_factorials[n]; }
    Residue imaginary_unit() const { return tables->roots.at(tables->roots.size() * 3 / 4); }  // its square is -1
    // The same root of a number for every formula, so that sqrt(2) * sqrt(3) is sqrt(6). Throws UnusablePrime if there
    // is none modulo p, which is the case for half of all primes.
    Residue square_root(ll value) const;

    void transform(Series &a) const;       // the number theoretic transform; the length is a power of 2
    void transform_back(Series &a) const;
    void transform_scalar(Series &a) const;  // fallback without SIMD, also used to test the SIMD path
    void transform_back_scalar(Series &a) const;
    void pointwise_mul(Series &a, const Series &b) const;  // a[i] *= b[i] (both Montgomery); output below 2p

private:
    Residue root_of_prime(ll q) const;

    const ll length;
    const shared_ptr<const FieldTables> tables;
    const uint32_t minus_inverse;  // these three as in the tables, because nearly everything needs them
    const Residue square, unit;

    uint32_t reduce(uint64_t a) const {  // the same as FieldTables::reduce
        uint32_t q = (uint32_t)a * minus_inverse;
        uint32_t result = (uint32_t)((a + (uint64_t)q * p) >> 32);
        return result >= p ? result - p : result;
    }
};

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

// The result has as many coefficients as both have, because the others aren't known.
Series add(const Field &f, const Series &a, const Series &b);
Series subtract(const Field &f, const Series &a, const Series &b);
Series scale(const Field &f, Series a, Residue factor);
Series multiply(const Field &f, const Series &a, const Series &b);
// b can start with zeros if a starts with as many. Each one costs a coefficient at the end.
Series divide(const Field &f, const Series &a, const Series &b);
Series exp(const Field &f, const Series &a);  // a starts with 0
Series log(const Field &f, const Series &a);  // a starts with 1
Series power(const Field &f, const Series &a, ll top, ll bottom);  // a^(top / bottom). See below
// For a root, the first number of a that isn't 0 has to be the power of a small whole number, or for a square root any
// small whole number, or 1 divided by one of these.
Series reverse(const Field &f, const Series &a);  // the g with a(g(x)) = x; a starts with 0 and a number that isn't 0
Series compose(const Field &f, const Series &a, const Series &b);  // a(b(x)); b starts with 0
Series derivative(const Field &f, const Series &a);  // one coefficient less
Series integral(const Field &f, const Series &a);    // starts with 0, and has one coefficient more
Series euler_transform(const Field &f, const Series &a);  // the product of 1 / (1 - x^k)^a(k) for k >= 1; a starts with 0

// Whole numbers, positive or negative, from their remainders. remainders() gives those of all "count" numbers modulo one
// prime, in Montgomery form, and is called for one prime after the other. "size" is for the Field.
//
// A number x is found digit by digit, as x = d0 + d1 p0 + d2 p0 p1 + ... (Garner's algorithm). It is complete when the
// next digits are all 0, or all as large as possible, which is how a negative number ends. Three such digits in a row
// have a chance of about 2^-90 if the number isn't complete. A number that isn't whole never gets there.
vector<BigInt> whole_numbers(size_t count, ll size, const function<Series(const Field &)> &remainders, Limits &limits);

// The same for fractions, as (numerator, denominator) in lowest terms with a denominator above 0. A fraction is accepted
// when the primes have at least 27 digits more than the two numbers together, so by chance it is wrong once in 10^27.
vector<pair<BigInt, BigInt>> fractions(size_t count, ll size, const function<Series(const Field &)> &remainders,
                                       Limits &limits);
