#pragma once

// The SIMD instructions that ntt_simd.hpp needs, for Intel and AMD processors with AVX2: eight numbers at a time

#include <immintrin.h>

#include <cstddef>

struct Lanes {
    using Numbers = __m256i;  // unsigned, 32 bits each
    static constexpr size_t COUNT = 8;

    static Numbers load(const unsigned *from) { return _mm256_loadu_si256((const __m256i *)from); }
    static void store(unsigned *to, Numbers x) { _mm256_storeu_si256((__m256i *)to, x); }
    static Numbers all(unsigned x) { return _mm256_set1_epi32((int)x); }

    static Numbers add(Numbers x, Numbers y) { return _mm256_add_epi32(x, y); }
    static Numbers subtract(Numbers x, Numbers y) { return _mm256_sub_epi32(x, y); }
    static Numbers smaller(Numbers x, Numbers y) { return _mm256_min_epu32(x, y); }
    // the lower and the upper 32 bits of each product
    static Numbers multiply_low(Numbers x, Numbers y) { return _mm256_mullo_epi32(x, y); }
    static Numbers multiply_high(Numbers x, Numbers y) {
        const Numbers even = _mm256_mul_epu32(x, y);
        const Numbers odd = _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32));
        return _mm256_blend_epi32(_mm256_srli_epi64(even, 32), odd, 0b10101010);
    }

    // Sums of products, 64 bits each: those of the even numbers and of the odd ones
    struct Sums { __m256i even, odd; };
    static Sums zero() { return {_mm256_setzero_si256(), _mm256_setzero_si256()}; }
    static void add_products(Sums &sums, Numbers x, unsigned factor) {
        const Numbers y = all(factor);
        sums.even = _mm256_add_epi64(sums.even, _mm256_mul_epu32(x, y));
        sums.odd = _mm256_add_epi64(sums.odd, _mm256_mul_epu32(_mm256_srli_epi64(x, 32), y));
    }
    static void add_products(Sums &sums, Numbers x, Numbers y) {
        sums.even = _mm256_add_epi64(sums.even, _mm256_mul_epu32(x, y));
        sums.odd = _mm256_add_epi64(sums.odd, _mm256_mul_epu32(_mm256_srli_epi64(x, 32), _mm256_srli_epi64(y, 32)));
    }
    static Numbers reversed(Numbers x) {  // the last number first
        return _mm256_permutevar8x32_epi32(x, _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0));
    }
    // adds the lower and the upper 32 bits of each sum to two others
    static void add_halves(Sums &low, Sums &high, const Sums &sums) {
        const __m256i mask = _mm256_set1_epi64x(0xffffffff);
        low.even = _mm256_add_epi64(low.even, _mm256_and_si256(sums.even, mask));
        low.odd = _mm256_add_epi64(low.odd, _mm256_and_si256(sums.odd, mask));
        high.even = _mm256_add_epi64(high.even, _mm256_srli_epi64(sums.even, 32));
        high.odd = _mm256_add_epi64(high.odd, _mm256_srli_epi64(sums.odd, 32));
    }
    static void store(unsigned long long *to, const Sums &sums) {  // in order
        const __m256i left = _mm256_unpacklo_epi64(sums.even, sums.odd);
        const __m256i right = _mm256_unpackhi_epi64(sums.even, sums.odd);
        _mm256_storeu_si256((__m256i *)to, _mm256_permute2x128_si256(left, right, 0x20));
        _mm256_storeu_si256((__m256i *)(to + 4), _mm256_permute2x128_si256(left, right, 0x31));
    }

    // Of the 16 numbers in x and y, the first K go to x, the next K to y, the next K to x, and so on. For K = 2 and 1,
    // they aren't in order there, because most instructions work on each half of x and y alone. But the order is the
    // same in x and y, and sort_back undoes it.
    template <size_t K>
    static void sort(Numbers &x, Numbers &y) {
        const Numbers left = x, right = y;
        if constexpr (K == 4) {
            x = _mm256_permute2x128_si256(left, right, 0x20);
            y = _mm256_permute2x128_si256(left, right, 0x31);
        } else if constexpr (K == 2) {
            x = _mm256_unpacklo_epi64(left, right);
            y = _mm256_unpackhi_epi64(left, right);
        } else {
            const __m256 a = _mm256_castsi256_ps(left), b = _mm256_castsi256_ps(right);
            x = _mm256_castps_si256(_mm256_shuffle_ps(a, b, 0b10001000));
            y = _mm256_castps_si256(_mm256_shuffle_ps(a, b, 0b11011101));
        }
    }
    template <size_t K>
    static void sort_back(Numbers &x, Numbers &y) {
        if constexpr (K == 1) {
            const Numbers left = x, right = y;
            x = _mm256_unpacklo_epi32(left, right);
            y = _mm256_unpackhi_epi32(left, right);
        } else {
            sort<K>(x, y);
        }
    }
};
