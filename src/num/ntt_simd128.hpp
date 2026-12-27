#pragma once

// The NTT for WebAssembly, with SIMD128: it calculates with four numbers at a time, and is about twice as fast as the
// one in ntt.hpp. The steps are the same, so look there first.
//
// Only this file uses SIMD instructions. With -msimd128 for the whole program, Clang also uses them in NTT, and makes
// that slower.

#include <wasm_simd128.h>

#include "num/ntt.hpp"

#pragma clang attribute push(__attribute__((target("simd128"))), apply_to = function)

template <unsigned P>
struct SimdNTT {
    using Mod = Montgomery<P>;
    using Four = v128_t;  // four unsigned numbers

    // To multiply by the same number often (Shoup): its quotient floor(value * 2^32 / P) is calculated once, and then
    // says which multiple of P to subtract. That takes half as many long multiplications as Montgomery reduction.
    struct Factor { Four value, quotient; };
    static unsigned quotient(unsigned value) { return (unsigned)(((ull)value << 32) / P); }
    static Factor factor(unsigned value) { return {wasm_u32x4_splat(value), wasm_u32x4_splat(quotient(value))}; }

    static Four load(const unsigned *from) { return wasm_v128_load(from); }
    static void store(unsigned *to, Four x) { wasm_v128_store(to, x); }

    // the upper 32 bits of each product
    static Four multiply_high(Four a, Four b) {
        return wasm_i32x4_shuffle(wasm_u64x2_extmul_low_u32x4(a, b), wasm_u64x2_extmul_high_u32x4(a, b), 1, 3, 5, 7);
    }
    // x * factor mod P, below 2P for any x
    static Four multiply(Four x, Factor factor) {
        const Four multiple = wasm_i32x4_mul(multiply_high(x, factor.quotient), wasm_u32x4_splat(P));
        return wasm_i32x4_sub(wasm_i32x4_mul(x, factor.value), multiple);
    }
    // a * b / 2^32 mod P, below 2P if a and b are (Montgomery reduction)
    static Four multiply_both(Four a, Four b) {
        Four p = wasm_u32x4_splat(P);
        // hides from Clang that p is constant. Otherwise it multiplies 64-bit numbers, which is several times slower
        asm("" : "+r"(p));
        const Four multiple = wasm_i32x4_mul(wasm_i32x4_mul(a, b), wasm_u32x4_splat(-Mod::NEG_INV));
        return wasm_i32x4_add(wasm_i32x4_sub(multiply_high(a, b), multiply_high(multiple, p)), p);
    }
    static Four add(Four x, Four y) {
        const Four sum = wasm_i32x4_add(x, y);
        return wasm_u32x4_min(sum, wasm_i32x4_sub(sum, wasm_u32x4_splat(2 * P)));
    }
    static Four minus(Four x) { return wasm_i32x4_sub(wasm_u32x4_splat(2 * P), x); }
    static Four reduce_once(Four x) { return wasm_u32x4_min(x, wasm_i32x4_sub(x, wasm_u32x4_splat(P))); }

    // The same powers as in NTT::roots, but in turns four of them and their four quotients. Only for level >= 2.
    static const vector<unsigned> &roots(int level) {
        static array<vector<unsigned>, 32> tables;
        static array<once_flag, 32> built;
        call_once(built[level], [&] {
            vector<unsigned> table(2 << level);
            const unsigned root = Mod::power(Mod::from(3), P >> (level + 1));
            unsigned value = 1;
            for (size_t i = 0; i < table.size(); i += 8)
                for (size_t j = i; j < i + 4; j++) {
                    table[j] = value;
                    table[j + 4] = quotient(value);
                    value = Mod::reduce_once(Mod::multiply(value, root));
                }
            tables[level] = std::move(table);
        });
        return tables[level];
    }
    static Factor load_factor(const unsigned *roots, size_t j) {
        return {load(roots + 2 * j), load(roots + 2 * j + 4)};
    }
    // the roots for k = 2, twice: 1 and a square root of -1
    static Factor roots_of_two() {
        const unsigned root = Mod::reduce_once(Mod::multiply(Mod::power(Mod::from(3), P >> 2), 1));
        return {wasm_u32x4_make(1, root, 1, root),
                wasm_u32x4_make(quotient(1), quotient(root), quotient(1), quotient(root))};
    }

    // For k = 1 and k = 2, the two numbers of a pair are in the same four, so they are sorted into x and y, and back.
    static void transform_pairs(vector<unsigned> &f) {
        for (size_t i = 0; i < f.size(); i += 8) {
            const Four left = load(&f[i]), right = load(&f[i + 4]);
            const Four x = wasm_i32x4_shuffle(left, right, 0, 2, 4, 6), y = wasm_i32x4_shuffle(left, right, 1, 3, 5, 7);
            const Four sum = add(x, y), difference = add(x, minus(y));
            store(&f[i], wasm_i32x4_shuffle(sum, difference, 0, 4, 1, 5));
            store(&f[i + 4], wasm_i32x4_shuffle(sum, difference, 2, 6, 3, 7));
        }
    }
    template <bool BACK>
    static void transform_twos(vector<unsigned> &f) {
        const Factor root = roots_of_two();
        for (size_t i = 0; i < f.size(); i += 8) {
            const Four left = load(&f[i]), right = load(&f[i + 4]);
            const Four x = wasm_i64x2_shuffle(left, right, 0, 2);
            Four y = wasm_i64x2_shuffle(left, right, 1, 3);
            if (BACK) y = multiply(y, root);
            const Four sum = add(x, y);
            const Four difference = BACK ? add(x, minus(y)) : multiply(wasm_i32x4_add(x, minus(y)), root);
            store(&f[i], wasm_i64x2_shuffle(sum, difference, 0, 2));
            store(&f[i + 4], wasm_i64x2_shuffle(sum, difference, 1, 3));
        }
    }

    static void transform(vector<unsigned> &f) {  // at least 8 numbers
        const size_t n = f.size();
        for (size_t k = n / 2; k > 2; k /= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j += 4) {
                    const Four x = load(a + j), y = load(b + j);
                    store(a + j, add(x, y));
                    store(b + j, multiply(wasm_i32x4_add(x, minus(y)), load_factor(root, j)));
                }
            }
        }
        transform_twos<false>(f);
        transform_pairs(f);
    }
    static void transform_back(vector<unsigned> &f) {  // also multiplies by f.size()
        const size_t n = f.size();
        transform_pairs(f);
        transform_twos<true>(f);
        for (size_t k = 4; k < n; k *= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j += 4) {
                    const Four x = load(a + j), y = multiply(load(b + j), load_factor(root, j));
                    store(a + j, add(x, y));
                    store(b + j, add(x, minus(y)));
                }
            }
        }
        reverse(f.begin() + 1, f.end());
    }

    // the same as NTT::convolve
    static vector<unsigned> convolve(const vector<int> &x, const vector<int> &y) {
        const size_t size = x.size() + y.size() - 1;
        size_t n = 8;
        while (n < size) n *= 2;
        auto transformed = [&](const vector<int> &limbs) {
            vector<unsigned> f(limbs.begin(), limbs.end());
            f.resize(n);
            const Factor one = factor(1);
            for (size_t i = 0; i < n; i += 4) store(&f[i], multiply(load(&f[i]), one));  // now below 2P
            transform(f);
            return f;
        };
        vector<unsigned> f = transformed(x);
        const bool square = x == y;
        const vector<unsigned> other = square ? vector<unsigned>() : transformed(y);
        const vector<unsigned> &g = square ? f : other;
        const Factor inverse_n = factor(Mod::inverse(Mod::from((unsigned)n)));  // 2^32 / n, against the / 2^32
        for (size_t i = 0; i < n; i += 4)
            store(&f[i], multiply(multiply_both(load(&f[i]), load(&g[i])), inverse_n));
        transform_back(f);
        for (size_t i = 0; i < n; i += 4) store(&f[i], reduce_once(load(&f[i])));
        f.resize(size);
        return f;
    }
};

#pragma clang attribute pop
