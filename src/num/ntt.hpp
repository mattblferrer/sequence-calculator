#pragma once

// How BigInt multiplies long numbers
//   Montgomery  arithmetic mod a fixed odd number, without division
//   NTT         number theoretic transform

#include <algorithm>
#include <array>
#include <mutex>
#include <utility>
#include <vector>
using namespace std;
using ull = unsigned long long;

// Arithmetic mod an odd P < 2^30 without division (Montgomery reduction): instead of x, it stores x * 2^32 mod P.
// Results are below 2P, not P, which saves a comparison in most places.
template <unsigned P>
struct Montgomery {
    static_assert(P % 2 == 1 && P < (1u << 30), "4P must fit in 32 bits");
    static constexpr unsigned NEG_INV = [] {  // -1 / P mod 2^32, by Newton's method
        unsigned inv = P;
        for (int i = 0; i < 4; i++) inv *= 2 - P * inv;
        return -inv;
    }();
    static constexpr unsigned SQUARE = -(ull)P % P;  // 2^64 mod P

    // a * b / 2^32 mod P, for a * b < 2^32 * P: one of them can be any unsigned if the other is below P
    static constexpr unsigned multiply(unsigned a, unsigned b) {
        const ull product = (ull)a * b;
        return (unsigned)((product + (ull)((unsigned)product * NEG_INV) * P) >> 32);  // the low 32 bits become 0
    }
    static constexpr unsigned from(unsigned x) { return multiply(x, SQUARE); }  // x * 2^32
    static constexpr unsigned reduce_once(unsigned x) { return x >= P ? x - P : x; }
    static constexpr unsigned power(unsigned base, unsigned e) {
        unsigned res = from(1);
        for (; e > 0; e >>= 1, base = multiply(base, base))
            if (e & 1) res = multiply(res, base);
        return reduce_once(res);
    }
    static constexpr unsigned inverse(unsigned x) { return power(x, P - 2); }  // P prime
};

// number theoretic transform mod a prime P < 2^30 with primitive root 3; lengths are powers of 2 that divide P - 1
template <unsigned P>
struct NTT {
    using Mod = Montgomery<P>;

    // One table for each level, never changed once it is built: the first 2^level powers of a 2^(level + 1)-th root of
    // unity. All threads share them. Don't make them thread_local: MinGW frees the memory of a thread before it runs
    // the destructors, which corrupts the heap.
    static const vector<unsigned> &roots(int level) {
        static array<vector<unsigned>, 32> tables;
        static array<once_flag, 32> built;
        call_once(built[level], [&] {
            vector<unsigned> table(1 << level, Mod::reduce_once(Mod::from(1)));
            const unsigned root = Mod::power(Mod::from(3), P >> (level + 1));
            for (size_t i = 1; i < table.size(); i++) table[i] = Mod::reduce_once(Mod::multiply(table[i - 1], root));
            tables[level] = std::move(table);
        });
        return tables[level];
    }

    // x + y mod P, below 2P if x is; y can be 2P. If x + y is less than 2P, subtracting that wraps around to a large
    // number. With x + y >= 2 * P ? ..., GCC can make a jump that the processor can't predict, which made squares 4
    // times slower.
    static unsigned add(unsigned x, unsigned y) { return min(x + y, x + y - 2 * P); }

    // The level with k = 1: its only root is 1, so it needs no multiplication. This makes the transform twice as fast
    // in WebAssembly.
    static void transform_pairs(vector<unsigned> &f) {
        for (size_t i = 0; i + 1 < f.size(); i += 2) {
            const unsigned x = f[i], y = f[i + 1];
            f[i] = add(x, y);
            f[i + 1] = add(x, 2 * P - y);
        }
    }

    // Both work in place on numbers below 2P. The first one leaves the result in bit-reversed order, and the second
    // one expects it like that, so nothing has to be reordered.
    static void transform(vector<unsigned> &f) {
        const size_t n = f.size();
        for (size_t k = n / 2; k > 1; k /= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j++) {
                    const unsigned x = a[j], y = b[j];
                    a[j] = add(x, y);
                    b[j] = Mod::multiply(x + 2 * P - y, root[j]);
                }
            }
        }
        transform_pairs(f);
    }
    static void transform_back(vector<unsigned> &f) {  // also multiplies by f.size()
        const size_t n = f.size();
        transform_pairs(f);
        for (size_t k = 2; k < n; k *= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j++) {
                    const unsigned x = a[j], y = Mod::multiply(b[j], root[j]);
                    a[j] = add(x, y);
                    b[j] = add(x, 2 * P - y);
                }
            }
        }
        reverse(f.begin() + 1, f.end());  // turns the transform with the root w into the one with 1 / w
    }

    // the limbs mod P, with zeros up to length n, transformed
    static vector<unsigned> transformed(const int *limbs, size_t len, size_t n) {
        vector<unsigned> f(n);
        for (size_t i = 0; i < len; i++) f[i] = Mod::from((unsigned)limbs[i]);
        transform(f);
        return f;
    }

    // Multiplies two transforms of the same length n, and transforms that back into f, below P. Those are the sums of
    // x[i] * y[j] over i + j = k for each k, but the ones from k = n on are added to those from 0 on.
    static void multiply_back(vector<unsigned> &f, const vector<unsigned> &g) {
        // 1 / n, without the factor 2^32, so that the results don't have it either
        const unsigned inverse_n = Mod::reduce_once(Mod::multiply(Mod::inverse(Mod::from((unsigned)f.size())), 1));
        for (size_t i = 0; i < f.size(); i++) f[i] = Mod::multiply(Mod::multiply(f[i], g[i]), inverse_n);
        transform_back(f);
        for (unsigned &value : f) value = Mod::reduce_once(value);
    }

    // the sums of x[i] * y[j] over i + j = k, mod P (below P), for each k; nx, ny > 0, with numbers >= 0
    static vector<unsigned> convolve(const int *x, size_t nx, const int *y, size_t ny) {
        const size_t size = nx + ny - 1;
        size_t n = 1;
        while (n < size) n *= 2;
        vector<unsigned> f = transformed(x, nx, n);
        const bool square = x == y || (nx == ny && equal(x, x + nx, y));  // needs only one transform, not two
        const vector<unsigned> other = square ? vector<unsigned>() : transformed(y, ny, n);
        multiply_back(f, square ? f : other);
        f.resize(size);
        return f;
    }
    static vector<unsigned> convolve(const vector<int> &x, const vector<int> &y) {
        return convolve(x.data(), x.size(), y.data(), y.size());
    }
};
