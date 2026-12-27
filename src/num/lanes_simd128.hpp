#pragma once

// The SIMD instructions that ntt_simd.hpp needs, for WebAssembly (SIMD128): four numbers at a time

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
