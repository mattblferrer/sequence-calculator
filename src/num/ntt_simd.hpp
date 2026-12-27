#pragma once

// The NTT with SIMD, which calculates with several numbers at a time: four in WebAssembly, and eight on Intel and AMD
// processors with AVX2. It is about twice as fast as the one in ntt.hpp. The steps are the same, so look there first.
// Other processors use that one, and fast_convolve chooses.
//
// SIMD is only turned on in this file, and not for the whole program. Otherwise, the program would crash on processors
// without AVX2, and Clang would also use SIMD128 in the other NTT, which makes that slower.

#include "num/ntt.hpp"

#if defined __wasm__ || defined __x86_64__
#define HAS_SIMD_NTT

// The headers with the instructions come first, because they must not be in the part with SIMD.
#ifdef __wasm__
#include <wasm_simd128.h>
#pragma clang attribute push(__attribute__((target("simd128"))), apply_to = function)
#include "num/lanes_simd128.hpp"
#else
#include <immintrin.h>
#ifdef __clang__
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif
#include "num/lanes_avx2.hpp"
#endif

template <unsigned P>
struct SimdNTT {
    using Mod = Montgomery<P>;
    using Numbers = Lanes::Numbers;
    static constexpr size_t COUNT = Lanes::COUNT;

    // To multiply by the same number often (Shoup): its quotient floor(value * 2^32 / P) is calculated once, and then
    // says which multiple of P to subtract. That takes half as many long multiplications as Montgomery reduction.
    struct Factor { Numbers value, quotient; };
    static unsigned quotient(unsigned value) { return (unsigned)(((ull)value << 32) / P); }
    static Factor factor(unsigned value) { return {Lanes::all(value), Lanes::all(quotient(value))}; }

    // x * factor mod P, below 2P for any x
    static Numbers multiply(Numbers x, const Factor &factor) {
        const Numbers multiple = Lanes::multiply_low(Lanes::multiply_high(x, factor.quotient), Lanes::all(P));
        return Lanes::subtract(Lanes::multiply_low(x, factor.value), multiple);
    }
    // a * b / 2^32 mod P, below 2P if a and b are (Montgomery reduction)
    static Numbers multiply_both(Numbers a, Numbers b) {
        const Numbers p = Lanes::all(P);
        const Numbers multiple = Lanes::multiply_low(Lanes::multiply_low(a, b), Lanes::all(-Mod::NEG_INV));
        return Lanes::add(Lanes::subtract(Lanes::multiply_high(a, b), Lanes::multiply_high(multiple, p)), p);
    }
    static Numbers add(Numbers x, Numbers y) {
        const Numbers sum = Lanes::add(x, y);
        return Lanes::smaller(sum, Lanes::subtract(sum, Lanes::all(2 * P)));
    }
    static Numbers minus(Numbers x) { return Lanes::subtract(Lanes::all(2 * P), x); }
    static Numbers reduce_once(Numbers x) { return Lanes::smaller(x, Lanes::subtract(x, Lanes::all(P))); }

    // The same powers as in NTT::roots, but in turns COUNT of them and their quotients. If there are less than COUNT,
    // they are repeated.
    static const unsigned *roots(int level) {
        static array<vector<unsigned>, 32> tables;
        static array<once_flag, 32> built;
        call_once(built[level], [&] {
            const size_t k = (size_t)1 << level;
            const unsigned one = Mod::reduce_once(Mod::from(1)), root = Mod::power(Mod::from(3), P >> (level + 1));
            vector<unsigned> table(2 * max(k, COUNT));
            unsigned power = one;
            for (size_t i = 0; i < max(k, COUNT); i++) {
                if (i % k == 0) power = one;
                const size_t place = i / COUNT * 2 * COUNT + i % COUNT;
                table[place] = Mod::reduce_once(Mod::multiply(power, 1));
                table[place + COUNT] = quotient(table[place]);
                power = Mod::reduce_once(Mod::multiply(power, root));
            }
            tables[level] = std::move(table);
        });
        return tables[level].data();
    }
    static Factor load_factor(const unsigned *roots, size_t j) {
        return {Lanes::load(roots + 2 * j), Lanes::load(roots + 2 * j + COUNT)};
    }

    // What both transforms do with x = a[j] and y = b[j]
    static void step(Numbers &x, Numbers &y, const Factor &root) {
        const Numbers difference = Lanes::add(x, minus(y));
        x = add(x, y);
        y = multiply(difference, root);
    }
    static void step_back(Numbers &x, Numbers &y, const Factor &root) {
        const Numbers product = multiply(y, root);
        y = add(x, minus(product));
        x = add(x, product);
    }

    // The levels from K down to 1 or back, where a[j] and b[j] are both in x or both in y, so they are sorted first.
    // The last level needs no multiplication.
    template <size_t K>
    static void short_steps(Numbers &x, Numbers &y, const array<Factor, 3> &factors) {
        Lanes::sort<K>(x, y);
        if constexpr (K == 1) {
            const Numbers difference = add(x, minus(y));
            x = add(x, y);
            y = difference;
        } else {
            step(x, y, factors[__builtin_ctz(K)]);
        }
        Lanes::sort_back<K>(x, y);
        if constexpr (K > 1) short_steps<K / 2>(x, y, factors);
    }
    template <size_t K>
    static void short_steps_back(Numbers &x, Numbers &y, const array<Factor, 3> &factors) {
        if constexpr (K > 1) short_steps_back<K / 2>(x, y, factors);
        Lanes::sort<K>(x, y);
        if constexpr (K == 1) {
            const Numbers difference = add(x, minus(y));
            x = add(x, y);
            y = difference;
        } else {
            step_back(x, y, factors[__builtin_ctz(K)]);
        }
        Lanes::sort_back<K>(x, y);
    }
    template <bool BACK>
    static void short_levels(vector<unsigned> &f) {
        const array<Factor, 3> factors{load_factor(roots(0), 0), load_factor(roots(1), 0), load_factor(roots(2), 0)};
        unsigned *a = f.data();
        for (size_t i = 0; i < f.size(); i += 2 * COUNT) {
            Numbers x = Lanes::load(a + i), y = Lanes::load(a + i + COUNT);
            if constexpr (BACK) short_steps_back<COUNT / 2>(x, y, factors);
            else short_steps<COUNT / 2>(x, y, factors);
            Lanes::store(a + i, x);
            Lanes::store(a + i + COUNT, y);
        }
    }
    template <bool BACK>
    static void long_level(vector<unsigned> &f, size_t k) {
        const unsigned *root = roots(__builtin_ctz((unsigned)k));
        for (size_t i = 0; i < f.size(); i += 2 * k) {
            unsigned *a = &f[i], *b = a + k;
            for (size_t j = 0; j < k; j += COUNT) {
                Numbers x = Lanes::load(a + j), y = Lanes::load(b + j);
                if constexpr (BACK) step_back(x, y, load_factor(root, j));
                else step(x, y, load_factor(root, j));
                Lanes::store(a + j, x);
                Lanes::store(b + j, y);
            }
        }
    }
    static void transform(vector<unsigned> &f) {  // at least 2 * COUNT numbers
        for (size_t k = f.size() / 2; k >= COUNT; k /= 2) long_level<false>(f, k);
        short_levels<false>(f);
    }
    static void transform_back(vector<unsigned> &f) {  // also multiplies by f.size()
        short_levels<true>(f);
        for (size_t k = COUNT; k < f.size(); k *= 2) long_level<true>(f, k);
        reverse(f.begin() + 1, f.end());
    }

    // the limbs mod P, with zeros up to length n, transformed
    static vector<unsigned> transformed(const vector<int> &limbs, size_t n) {
        vector<unsigned> f(n);
        copy(limbs.begin(), limbs.end(), f.begin());
        const Factor one = factor(1);
        for (size_t i = 0; i < n; i += COUNT) Lanes::store(&f[i], multiply(Lanes::load(&f[i]), one));  // now below 2P
        transform(f);
        return f;
    }

    // the same as NTT::convolve
    static vector<unsigned> convolve(const vector<int> &x, const vector<int> &y) {
        const size_t size = x.size() + y.size() - 1;
        size_t n = 2 * COUNT;
        while (n < size) n *= 2;
        vector<unsigned> f = transformed(x, n);
        const bool square = x == y;
        const vector<unsigned> other = square ? vector<unsigned>() : transformed(y, n);
        const vector<unsigned> &g = square ? f : other;
        const Factor inverse_n = factor(Mod::inverse(Mod::from((unsigned)n)));  // 2^32 / n, against the / 2^32
        for (size_t i = 0; i < n; i += COUNT)
            Lanes::store(&f[i], multiply(multiply_both(Lanes::load(&f[i]), Lanes::load(&g[i])), inverse_n));
        transform_back(f);
        for (size_t i = 0; i < n; i += COUNT) Lanes::store(&f[i], reduce_once(Lanes::load(&f[i])));
        f.resize(size);
        return f;
    }
};

#ifdef __clang__
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif

#endif

// Whether this computer can run SimdNTT. In WebAssembly, the browser checks that when it loads the program.
inline bool can_use_simd() {
#if defined __wasm__
    return true;
#elif defined __x86_64__
    static const bool avx2 = __builtin_cpu_supports("avx2");
    return avx2;
#else
    return false;
#endif
}

// the same as NTT::convolve, in the fastest way that this computer can
template <unsigned P>
vector<unsigned> fast_convolve(const vector<int> &x, const vector<int> &y) {
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) return SimdNTT<P>::convolve(x, y);
#endif
    return NTT<P>::convolve(x, y);
}
