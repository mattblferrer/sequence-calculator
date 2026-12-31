#pragma once

// Arithmetic modulo an odd number of several words, for the tests in big_primes.cpp and the proofs in prime_proofs.cpp.

#include "native/tools.hpp"

using Words = vector<ull>;  // the least significant first

Words words_of(const BigInt &n, Limits &limits);  // n >= 0, without zeros at the end, but at least one word
bool is_zero(const Words &a);
bool bit(const Words &a, size_t i);
size_t bit_length(const Words &a);
Words shifted(Words a, size_t shift);     // a / 2^shift
size_t trailing_zeros(const Words &a);    // a > 0

// ---- numbers with "size" words ----

inline bool long_less(const ull *a, const ull *b, size_t size) {
    for (size_t i = size; i-- > 0;)
        if (a[i] != b[i]) return a[i] < b[i];
    return false;
}

inline ull long_add(ull *a, const ull *b, size_t size) {  // a += b, and returns the carry
    ull carry = 0;
    for (size_t i = 0; i < size; i++) {
        const unsigned __int128 word = (unsigned __int128)a[i] + b[i] + carry;
        a[i] = (ull)word;
        carry = (ull)(word >> 64);
    }
    return carry;
}

inline bool long_subtract(ull *a, const ull *b, size_t size) {  // a -= b, and returns whether it borrowed
    ull borrow = 0;
    for (size_t i = 0; i < size; i++) {
        const unsigned __int128 word = (unsigned __int128)a[i] - b[i] - borrow;
        a[i] = (ull)word;
        borrow = (ull)(word >> 64) & 1;
    }
    return borrow;
}

// sum += a b, where the sum has 2 size + 1 words. With SIZE > 0, the compiler knows the number of words, which is much faster for a few of them.
template <size_t SIZE>
void add_product(ull *sum, const ull *a, const ull *b, size_t any_size) {
    const size_t size = SIZE ? SIZE : any_size;
    ull above = 0;
    for (size_t i = 0; i < size; i++) {
        ull carry = 0;
        for (size_t j = 0; j < size; j++) {
            const unsigned __int128 word = (unsigned __int128)a[i] * b[j] + sum[i + j] + carry;
            sum[i + j] = (ull)word;
            carry = (ull)(word >> 64);
        }
        const unsigned __int128 word = (unsigned __int128)sum[i + size] + carry + above;
        sum[i + size] = (ull)word;
        above = (ull)(word >> 64);
    }
    sum[2 * size] += above;
}

// sum / 2^(64 size) mod n, for a sum below n 2^(64 size). It adds multiples of n that make the lowest words 0, and drops these.
// The inverse is -1 / n mod 2^64.
template <size_t SIZE>
void reduce(ull *result, ull *sum, const ull *n, ull inverse, size_t any_size) {
    const size_t size = SIZE ? SIZE : any_size;
    ull above = 0;
    for (size_t i = 0; i < size; i++) {
        const ull factor = sum[i] * inverse;
        ull carry = 0;
        for (size_t j = 0; j < size; j++) {
            const unsigned __int128 word = (unsigned __int128)factor * n[j] + sum[i + j] + carry;
            sum[i + j] = (ull)word;
            carry = (ull)(word >> 64);
        }
        const unsigned __int128 word = (unsigned __int128)sum[i + size] + carry + above;
        sum[i + size] = (ull)word;
        above = (ull)(word >> 64);
    }
    const ull *high = sum + size;
    if (above + sum[2 * size] || !long_less(high, n, size)) long_subtract(sum + size, n, size);
    copy(high, high + size, result);
}

// Calls function<SIZE>(), where SIZE is the number of words if there are few, and otherwise 0.
template <class Function>
void with_size(size_t size, Function function) {
    switch (size) {
        case 1: return function.template operator()<1>();
        case 2: return function.template operator()<2>();
        case 3: return function.template operator()<3>();
        case 4: return function.template operator()<4>();
        case 5: return function.template operator()<5>();
        case 6: return function.template operator()<6>();
        case 7: return function.template operator()<7>();
        case 8: return function.template operator()<8>();
        default: return function.template operator()<0>();
    }
}

// Arithmetic modulo an odd n > 1 of several words, as in the class OddModulus: a number x stands for x 2^(64 size) mod n.
class LongOddModulus {
public:
    // With spare bits, n is below 2^(64 size - spare), so that sums of several products fit in 2 size words.
    LongOddModulus(const BigInt &number, Limits &limits, size_t spare = 0);

    size_t size() const { return length; }
    Words from(ll x) const;                 // any x, also negative
    Words plain(const Words &a) const;      // the number that a stands for
    Words plus(const Words &a, const Words &b) const;
    Words minus(const Words &a, const Words &b) const;
    Words half(Words a) const;              // the x with 2x = a
    Words times(const Words &a, const Words &b) const;
    Words power(const Words &a, const Words &exponent) const;

    ull factor() const { return inverse; }  // for reduce() above
    ll work_of_product() const { return 4 + (ll)(length * length) * 4 / 5; }  // for Limits; the same for reduce

    Limits &limits;
    Words n, one, square;  // square is 2^(128 size) mod n, which stands for 2^(64 size)

private:
    size_t length;
    ull inverse;  // -1 / n mod 2^64
    // for this many words
    void (*kernel_add)(ull *, const ull *, const ull *, size_t);
    void (*kernel_reduce)(ull *, ull *, const ull *, ull, size_t);
};

// The last step in prime_proofs.cpp: is n^i or c n^i mod m a divisor of n from 2 to sqrt(n), for an i from 0 to t - 1? n and m
// have to be odd. If m > sqrt(n) and all divisors have such a form, n is prime if there is none.
bool has_divisor_among_powers(const BigInt &n, const BigInt &modulus, const BigInt &c, ll t, Limits &limits);
