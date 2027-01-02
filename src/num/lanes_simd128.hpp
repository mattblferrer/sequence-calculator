#pragma once

// The SIMD instructions that ntt_simd.hpp and several_primes.hpp need, for WebAssembly (SIMD128): four numbers at a time

#include <wasm_simd128.h>

#include <cstddef>

struct Lanes {
    using Numbers = v128_t;  // unsigned, 32 bits each
    static constexpr size_t COUNT = 4;

    static Numbers load(const unsigned *from) { return wasm_v128_load(from); }
    static void store(unsigned *to, Numbers x) { wasm_v128_store(to, x); }
    static Numbers all(unsigned x) { return wasm_u32x4_splat(x); }

    static Numbers add(Numbers x, Numbers y) { return wasm_i32x4_add(x, y); }
    static Numbers subtract(Numbers x, Numbers y) { return wasm_i32x4_sub(x, y); }
    static Numbers smaller(Numbers x, Numbers y) { return wasm_u32x4_min(x, y); }
    // the lower and the upper 32 bits of each product
    static Numbers multiply_low(Numbers x, Numbers y) { return wasm_i32x4_mul(x, y); }
    static Numbers multiply_high(Numbers x, Numbers y) {
        // hides from Clang whether y is constant. If it is, Clang multiplies 64-bit numbers, which is much slower
        asm("" : "+r"(y));
        return wasm_i32x4_shuffle(wasm_u64x2_extmul_low_u32x4(x, y), wasm_u64x2_extmul_high_u32x4(x, y), 1, 3, 5, 7);
    }

    // Sums of products, 64 bits each: those of the first two numbers and of the last two
    struct Sums { v128_t first, last; };
    static Sums zero() { return {wasm_i64x2_splat(0), wasm_i64x2_splat(0)}; }
    static void add_products(Sums &sums, Numbers x, unsigned factor) {
        const Numbers y = all(factor);
        sums.first = wasm_i64x2_add(sums.first, wasm_u64x2_extmul_low_u32x4(x, y));
        sums.last = wasm_i64x2_add(sums.last, wasm_u64x2_extmul_high_u32x4(x, y));
    }
    static void add_products(Sums &sums, Numbers x, Numbers y) {
        sums.first = wasm_i64x2_add(sums.first, wasm_u64x2_extmul_low_u32x4(x, y));
        sums.last = wasm_i64x2_add(sums.last, wasm_u64x2_extmul_high_u32x4(x, y));
    }
    static Numbers reversed(Numbers x) { return wasm_i32x4_shuffle(x, x, 3, 2, 1, 0); }  // the last number first
    // adds the lower and the upper 32 bits of each sum to two others
    static void add_halves(Sums &low, Sums &high, const Sums &sums) {
        const v128_t mask = wasm_i64x2_splat(0xffffffff);
        low.first = wasm_i64x2_add(low.first, wasm_v128_and(sums.first, mask));
        low.last = wasm_i64x2_add(low.last, wasm_v128_and(sums.last, mask));
        high.first = wasm_i64x2_add(high.first, wasm_u64x2_shr(sums.first, 32));
        high.last = wasm_i64x2_add(high.last, wasm_u64x2_shr(sums.last, 32));
    }
    static void store(unsigned long long *to, const Sums &sums) {  // in order
        wasm_v128_store(to, sums.first);
        wasm_v128_store(to + 2, sums.last);
    }

    // (s + q p) / 2^32 for each sum s, with the q for which that is whole (Montgomery reduction). For s below 2^63 and p
    // below 2^30, that is at most s / 2^32 + p.
    static Numbers reduce(const Sums &sums, Numbers p, Numbers minus_inverse) {
        const Numbers lower = wasm_i32x4_shuffle(sums.first, sums.last, 0, 2, 4, 6);
        Sums all = sums;
        add_products(all, wasm_i32x4_mul(lower, minus_inverse), p);
        return wasm_i32x4_shuffle(all.first, all.last, 1, 3, 5, 7);
    }
    static bool all_zero(Numbers x) { return !wasm_v128_any_true(x); }

    // Of the eight numbers in x and y, the first K go to x, the next K to y, the next K to x, and so on.
    template <size_t K>
    static void sort(Numbers &x, Numbers &y) {
        const Numbers left = x, right = y;
        if constexpr (K == 2) {
            x = wasm_i64x2_shuffle(left, right, 0, 2);
            y = wasm_i64x2_shuffle(left, right, 1, 3);
        } else {
            x = wasm_i32x4_shuffle(left, right, 0, 2, 4, 6);
            y = wasm_i32x4_shuffle(left, right, 1, 3, 5, 7);
        }
    }
    template <size_t K>
    static void sort_back(Numbers &x, Numbers &y) {
        const Numbers left = x, right = y;
        if constexpr (K == 2) {
            x = wasm_i64x2_shuffle(left, right, 0, 2);
            y = wasm_i64x2_shuffle(left, right, 1, 3);
        } else {
            x = wasm_i32x4_shuffle(left, right, 0, 4, 1, 5);
            y = wasm_i32x4_shuffle(left, right, 2, 6, 3, 7);
        }
    }
};
