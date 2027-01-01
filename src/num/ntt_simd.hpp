#pragma once

// The NTT with SIMD, which calculates with several numbers at a time: four in WebAssembly, and eight on Intel and AMD
// processors with AVX2. It is about twice as fast as the one in ntt.hpp. The steps are the same, so look there first.
// Other processors use that one, and fast_convolve chooses.
//
// SIMD is only turned on in this file, and not for the whole program. Otherwise, the program would crash on processors
// without AVX2, and Clang would also use SIMD128 in the other NTT, which makes that slower.

#include "num/ntt.hpp"

// Root tables for DynamicSimdNTT (power series modulo a runtime prime p < 2^30). Built in normal C++ so no AVX2
// instructions are emitted outside DynamicSimdNTT.
struct SimdModTable {
    unsigned p = 0, neg_inv = 0;
    array<vector<unsigned>, 32> levels;  // levels[L] has 2 * max(2^L, lanes) entries: values and Shoup quotients
};

// Sums of products for 16 columns at a time, which modular_series.cpp needs to put whole numbers back together
struct ColumnSums {
    static constexpr size_t COLUMNS = 16;
    static constexpr size_t AT_ONCE = 16;  // so many products of two numbers below 2^30 fit in 64 bits
    // The sum in a column is low + 2^32 high. For less than 2^30 rows, both are far below 2^60.
    array<ull, COLUMNS> low{}, high{};
};

// One such sum: low + 2^32 high
struct SplitSum {
    ull low = 0, high = 0;
    void add(ull part) {
        low += (unsigned)part;
        high += part >> 32;
    }
};

// to[i] = to[i] + from[i] * factor, modulo p. All numbers are below p, p is below 2^30, and the quotient is
// floor(2^32 factor / p), see SimdNTT::Factor. The two lists can't overlap.
inline void add_multiple_without_simd(unsigned *to, const unsigned *from, size_t count, unsigned factor, unsigned quotient,
                                      unsigned p) {
    for (size_t i = 0; i < count; i++) {
        const unsigned product = from[i] * factor - (unsigned)((ull)from[i] * quotient >> 32) * p;  // below 2p
        const unsigned sum = to[i] + product, less = min(sum, sum - 2 * p);  // a - b wraps around if a < b
        to[i] = min(less, less - p);
    }
}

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
    static vector<unsigned> transformed(const int *limbs, size_t len, size_t n) {
        vector<unsigned> f(n);
        copy(limbs, limbs + len, f.begin());
        const Factor one = factor(1);
        for (size_t i = 0; i < n; i += COUNT) Lanes::store(&f[i], multiply(Lanes::load(&f[i]), one));  // now below 2P
        transform(f);
        return f;
    }

    // the same as NTT::multiply_back
    static void multiply_back(vector<unsigned> &f, const vector<unsigned> &g) {
        const size_t n = f.size();
        const Factor inverse_n = factor(Mod::inverse(Mod::from((unsigned)n)));  // 2^32 / n, against the / 2^32
        for (size_t i = 0; i < n; i += COUNT)
            Lanes::store(&f[i], multiply(multiply_both(Lanes::load(&f[i]), Lanes::load(&g[i])), inverse_n));
        transform_back(f);
        for (size_t i = 0; i < n; i += COUNT) Lanes::store(&f[i], reduce_once(Lanes::load(&f[i])));
    }

    // the same as NTT::convolve
    static vector<unsigned> convolve(const int *x, size_t nx, const int *y, size_t ny) {
        const size_t size = nx + ny - 1;
        size_t n = 2 * COUNT;
        while (n < size) n *= 2;
        vector<unsigned> f = transformed(x, nx, n);
        const bool square = x == y || (nx == ny && equal(x, x + nx, y));
        const vector<unsigned> other = square ? vector<unsigned>() : transformed(y, ny, n);
        multiply_back(f, square ? f : other);
        f.resize(size);
        return f;
    }
    static vector<unsigned> convolve(const vector<int> &x, const vector<int> &y) {
        return convolve(x.data(), x.size(), y.data(), y.size());
    }
};

// The same SIMD NTT, but for a prime p < 2^30 known at run time (for power series in modular_series.cpp).
// Works directly on Montgomery residues because multiplying a Montgomery value by a plain root stays in Montgomery form.
struct DynamicSimdNTT {
    using Numbers = Lanes::Numbers;
    static constexpr size_t COUNT = Lanes::COUNT;

    struct Factor { Numbers value, quotient; };
    static Factor load_factor(const unsigned *roots, size_t j) {
        return {Lanes::load(roots + 2 * j), Lanes::load(roots + 2 * j + COUNT)};
    }
    static Numbers multiply(Numbers x, const Factor &factor, Numbers vp) {
        const Numbers multiple = Lanes::multiply_low(Lanes::multiply_high(x, factor.quotient), vp);
        return Lanes::subtract(Lanes::multiply_low(x, factor.value), multiple);
    }
    static Numbers multiply_both(Numbers a, Numbers b, Numbers vp, Numbers vpos_inv) {
        const Numbers multiple = Lanes::multiply_low(Lanes::multiply_low(a, b), vpos_inv);
        return Lanes::add(Lanes::subtract(Lanes::multiply_high(a, b), Lanes::multiply_high(multiple, vp)), vp);
    }
    static Numbers add(Numbers x, Numbers y, Numbers v2p) {
        const Numbers sum = Lanes::add(x, y);
        return Lanes::smaller(sum, Lanes::subtract(sum, v2p));
    }
    static Numbers minus(Numbers x, Numbers v2p) { return Lanes::subtract(v2p, x); }
    static Numbers reduce_once(Numbers x, Numbers vp) { return Lanes::smaller(x, Lanes::subtract(x, vp)); }

    static void step(Numbers &x, Numbers &y, const Factor &root, Numbers vp, Numbers v2p) {
        const Numbers difference = Lanes::add(x, minus(y, v2p));
        x = add(x, y, v2p);
        y = multiply(difference, root, vp);
    }
    static void step_back(Numbers &x, Numbers &y, const Factor &root, Numbers vp, Numbers v2p) {
        const Numbers product = multiply(y, root, vp);
        y = add(x, minus(product, v2p), v2p);
        x = add(x, product, v2p);
    }

    template <size_t K>
    static void short_steps(Numbers &x, Numbers &y, const array<Factor, 3> &factors, Numbers vp, Numbers v2p) {
        Lanes::sort<K>(x, y);
        if constexpr (K == 1) {
            const Numbers difference = add(x, minus(y, v2p), v2p);
            x = add(x, y, v2p);
            y = difference;
        } else {
            step(x, y, factors[__builtin_ctz(K)], vp, v2p);
        }
        Lanes::sort_back<K>(x, y);
        if constexpr (K > 1) short_steps<K / 2>(x, y, factors, vp, v2p);
    }
    template <size_t K>
    static void short_steps_back(Numbers &x, Numbers &y, const array<Factor, 3> &factors, Numbers vp, Numbers v2p) {
        if constexpr (K > 1) short_steps_back<K / 2>(x, y, factors, vp, v2p);
        Lanes::sort<K>(x, y);
        if constexpr (K == 1) {
            const Numbers difference = add(x, minus(y, v2p), v2p);
            x = add(x, y, v2p);
            y = difference;
        } else {
            step_back(x, y, factors[__builtin_ctz(K)], vp, v2p);
        }
        Lanes::sort_back<K>(x, y);
    }
    template <bool BACK>
    static void short_levels(vector<unsigned> &f, const SimdModTable &table, Numbers vp, Numbers v2p) {
        const array<Factor, 3> factors{load_factor(table.levels[0].data(), 0), load_factor(table.levels[1].data(), 0),
                                       load_factor(table.levels[2].data(), 0)};
        unsigned *a = f.data();
        for (size_t i = 0; i < f.size(); i += 2 * COUNT) {
            Numbers x = Lanes::load(a + i), y = Lanes::load(a + i + COUNT);
            if constexpr (BACK) short_steps_back<COUNT / 2>(x, y, factors, vp, v2p);
            else short_steps<COUNT / 2>(x, y, factors, vp, v2p);
            Lanes::store(a + i, x);
            Lanes::store(a + i + COUNT, y);
        }
    }
    template <bool BACK>
    static void long_level(vector<unsigned> &f, size_t k, const SimdModTable &table, Numbers vp, Numbers v2p) {
        const unsigned *root = table.levels[__builtin_ctz((unsigned)k)].data();
        for (size_t i = 0; i < f.size(); i += 2 * k) {
            unsigned *a = &f[i], *b = a + k;
            for (size_t j = 0; j < k; j += COUNT) {
                Numbers x = Lanes::load(a + j), y = Lanes::load(b + j);
                if constexpr (BACK) step_back(x, y, load_factor(root, j), vp, v2p);
                else step(x, y, load_factor(root, j), vp, v2p);
                Lanes::store(a + j, x);
                Lanes::store(b + j, y);
            }
        }
    }
    // Forward transform in place; input below 2p, output normalized to [0, p - 1]. Length >= 2 * COUNT, power of 2.
    static void transform(vector<unsigned> &f, const SimdModTable &table) {
        const Numbers vp = Lanes::all(table.p), v2p = Lanes::all(2 * table.p);
        for (size_t k = f.size() / 2; k >= COUNT; k /= 2) long_level<false>(f, k, table, vp, v2p);
        short_levels<false>(f, table, vp, v2p);
        for (size_t i = 0; i < f.size(); i += COUNT) Lanes::store(&f[i], reduce_once(Lanes::load(&f[i]), vp));
    }
    // Inverse transform in place, scaled by inv_n = 1/n mod p (plain residue, not Montgomery), normalized to [0, p - 1].
    static void transform_back(vector<unsigned> &f, const SimdModTable &table, unsigned inv_n) {
        const Numbers vp = Lanes::all(table.p), v2p = Lanes::all(2 * table.p);
        short_levels<true>(f, table, vp, v2p);
        for (size_t k = COUNT; k < f.size(); k *= 2) long_level<true>(f, k, table, vp, v2p);
        const Factor scale{Lanes::all(inv_n), Lanes::all((unsigned)(((ull)inv_n << 32) / table.p))};
        for (size_t i = 0; i < f.size(); i += COUNT)
            Lanes::store(&f[i], reduce_once(multiply(Lanes::load(&f[i]), scale, vp), vp));
        reverse(f.begin() + 1, f.end());
    }
    // Pointwise Montgomery multiplication a[i] = a[i] * b[i] / 2^32 mod p, output below 2p. Length a multiple of COUNT.
    static void pointwise_mul(vector<unsigned> &a, const vector<unsigned> &b, unsigned p, unsigned neg_inv) {
        const Numbers vp = Lanes::all(p), vpos_inv = Lanes::all(0u - neg_inv);
        for (size_t i = 0; i < a.size(); i += COUNT)
            Lanes::store(&a[i], multiply_both(Lanes::load(&a[i]), Lanes::load(&b[i]), vp, vpos_inv));
    }
};

// the same as column_sums, below
struct SimdColumnSums {
    static constexpr size_t COUNT = Lanes::COUNT;
    static ColumnSums of(const unsigned *rows, const unsigned *weights, size_t count) {
        ColumnSums result;
        for (size_t column = 0; column < ColumnSums::COLUMNS; column += 2 * COUNT) {
            Lanes::Sums low[2] = {Lanes::zero(), Lanes::zero()}, high[2] = {Lanes::zero(), Lanes::zero()};
            for (size_t from = 0; from < count; from += ColumnSums::AT_ONCE) {
                Lanes::Sums left = Lanes::zero(), right = Lanes::zero();
                for (size_t i = from; i < min(from + ColumnSums::AT_ONCE, count); i++) {
                    const unsigned *row = rows + i * ColumnSums::COLUMNS + column;
                    Lanes::add_products(left, Lanes::load(row), weights[i]);
                    Lanes::add_products(right, Lanes::load(row + COUNT), weights[i]);
                }
                Lanes::add_halves(low[0], high[0], left);
                Lanes::add_halves(low[1], high[1], right);
            }
            for (size_t half = 0; half < 2; half++) {
                Lanes::store(&result.low[column + half * COUNT], low[half]);
                Lanes::store(&result.high[column + half * COUNT], high[half]);
            }
        }
        return result;
    }
};

// the same as sum_of_rows and sum_of_numbers, below, for at least COUNT numbers
struct SimdRows {
    static constexpr size_t COUNT = Lanes::COUNT, AT_ONCE = 3;  // four numbers below 2^30 fit in 32 bits
    static void sum(unsigned *to, const unsigned *const *rows, size_t row_count, size_t count, unsigned p) {
        const Lanes::Numbers once = Lanes::all(p), twice = Lanes::all(2 * p);
        for (size_t i = 0;; i = min(i + COUNT, count - COUNT)) {  // the last numbers can overlap with those before them
            Lanes::Numbers sum = Lanes::load(rows[0] + i);
            for (size_t row = 1; row < row_count;) {
                for (const size_t end = min(row + AT_ONCE, row_count); row < end; row++)
                    sum = Lanes::add(sum, Lanes::load(rows[row] + i));
                sum = Lanes::smaller(sum, Lanes::subtract(sum, twice));
                sum = Lanes::smaller(sum, Lanes::subtract(sum, once));
            }
            Lanes::store(to + i, sum);
            if (i + COUNT == count) return;
        }
    }
    static ull sum(const unsigned *numbers, size_t count) {
        Lanes::Sums sums = Lanes::zero();
        size_t i = 0;
        for (; i + COUNT <= count; i += COUNT) Lanes::add_products(sums, Lanes::load(numbers + i), 1u);
        array<ull, COUNT> parts;
        Lanes::store(parts.data(), sums);
        ull sum = 0;
        for (ull part : parts) sum += part;
        for (; i < count; i++) sum += numbers[i];
        return sum;
    }
};

// the same as reversed_products, below
struct SimdReversedProducts {
    static constexpr size_t COUNT = Lanes::COUNT, AT_ONCE = ColumnSums::AT_ONCE;
    static SplitSum of(const unsigned *a, const unsigned *b, size_t count) {
        Lanes::Sums low = Lanes::zero(), high = Lanes::zero();
        size_t i = 0;
        while (i + COUNT <= count) {
            Lanes::Sums sums = Lanes::zero();
            for (size_t round = 0; round < AT_ONCE && i + COUNT <= count; round++, i += COUNT)
                Lanes::add_products(sums, Lanes::load(a + i), Lanes::reversed(Lanes::load(b + count - COUNT - i)));
            Lanes::add_halves(low, high, sums);
        }
        array<ull, COUNT> lows, highs;
        Lanes::store(lows.data(), low);
        Lanes::store(highs.data(), high);
        SplitSum result;
        for (size_t lane = 0; lane < COUNT; lane++) {
            result.low += lows[lane];
            result.high += highs[lane];
        }
        for (; i < count; i++) result.add((ull)a[i] * b[count - 1 - i]);
        return result;
    }
};

// the same as add_multiple, below
struct SimdMultiples {
    static constexpr size_t COUNT = Lanes::COUNT;
    static void add(unsigned *to, const unsigned *from, size_t count, unsigned factor, unsigned quotient, unsigned p) {
        const Lanes::Numbers once = Lanes::all(p), twice = Lanes::all(2 * p);
        const DynamicSimdNTT::Factor factors{Lanes::all(factor), Lanes::all(quotient)};
        size_t i = 0;
        for (; i + COUNT <= count; i += COUNT) {
            const Lanes::Numbers product = DynamicSimdNTT::multiply(Lanes::load(from + i), factors, once);
            const Lanes::Numbers sum = Lanes::add(Lanes::load(to + i), product);
            Lanes::store(to + i, DynamicSimdNTT::reduce_once(Lanes::smaller(sum, Lanes::subtract(sum, twice)), once));
        }
        add_multiple_without_simd(to + i, from + i, count - i, factor, quotient, p);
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

inline size_t simd_lanes() {
#ifdef HAS_SIMD_NTT
    return Lanes::COUNT;
#else
    return 0;
#endif
}

// the same as NTT::convolve, in the fastest way that this computer can
template <unsigned P>
vector<unsigned> fast_convolve(const int *x, size_t nx, const int *y, size_t ny) {
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) return SimdNTT<P>::convolve(x, nx, y, ny);
#endif
    return NTT<P>::convolve(x, nx, y, ny);
}

template <unsigned P>
vector<unsigned> fast_convolve(const vector<int> &x, const vector<int> &y) {
    return fast_convolve<P>(x.data(), x.size(), y.data(), y.size());
}

// For each column, the sum of row[column] * weight over all rows. The rows follow each other in memory, and all numbers
// are below 2^30.
inline ColumnSums column_sums_without_simd(const unsigned *rows, const unsigned *weights, size_t count) {
    ColumnSums result;
    for (size_t from = 0; from < count; from += ColumnSums::AT_ONCE) {
        array<ull, ColumnSums::COLUMNS> sums{};
        for (size_t i = from; i < min(from + ColumnSums::AT_ONCE, count); i++)
            for (size_t column = 0; column < ColumnSums::COLUMNS; column++)
                sums[column] += (ull)rows[i * ColumnSums::COLUMNS + column] * weights[i];
        for (size_t column = 0; column < ColumnSums::COLUMNS; column++) {
            result.low[column] += (unsigned)sums[column];
            result.high[column] += sums[column] >> 32;
        }
    }
    return result;
}

inline ColumnSums column_sums(const unsigned *rows, const unsigned *weights, size_t count) {
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) return SimdColumnSums::of(rows, weights, count);
#endif
    return column_sums_without_simd(rows, weights, count);
}

// The sum of several rows of numbers, modulo p: to[i] = rows[0][i] + rows[1][i] + ... All numbers are below p, p is below
// 2^30, and the row for the result is another one.
inline void sum_of_rows_without_simd(unsigned *to, const unsigned *const *rows, size_t row_count, size_t count, unsigned p) {
    fill(to, to + count, 0);
    for (size_t row = 0; row < row_count; row++)
        for (size_t i = 0; i < count; i++) {  // a + b - p wraps around if a + b < p, so the smaller one is right
            const unsigned sum = to[i] + rows[row][i];
            to[i] = min(sum, sum - p);
        }
}

inline void sum_of_rows(unsigned *to, const unsigned *const *rows, size_t row_count, size_t count, unsigned p) {
#ifdef HAS_SIMD_NTT
    if (count >= Lanes::COUNT && row_count && can_use_simd()) return SimdRows::sum(to, rows, row_count, count, p);
#endif
    sum_of_rows_without_simd(to, rows, row_count, count, p);
}

// The sum of up to 2^32 numbers
inline ull sum_of_numbers(const unsigned *numbers, size_t count) {
#ifdef HAS_SIMD_NTT
    if (count >= Lanes::COUNT && can_use_simd()) return SimdRows::sum(numbers, count);
#endif
    ull sum = 0;
    for (size_t i = 0; i < count; i++) sum += numbers[i];
    return sum;
}

// The sum of a[i] b[count - 1 - i], such as for one coefficient of a product. All numbers are below 2^30, and the count too.
inline SplitSum reversed_products_without_simd(const unsigned *a, const unsigned *b, size_t count) {
    SplitSum result;
    for (size_t i = 0; i < count; i++) result.add((ull)a[i] * b[count - 1 - i]);
    return result;
}

inline SplitSum reversed_products(const unsigned *a, const unsigned *b, size_t count) {
#ifdef HAS_SIMD_NTT
    if (count >= Lanes::COUNT && can_use_simd()) return SimdReversedProducts::of(a, b, count);
#endif
    return reversed_products_without_simd(a, b, count);
}

inline void add_multiple(unsigned *to, const unsigned *from, size_t count, unsigned factor, unsigned quotient, unsigned p) {
#ifdef HAS_SIMD_NTT
    if (count >= Lanes::COUNT && can_use_simd()) return SimdMultiples::add(to, from, count, factor, quotient, p);
#endif
    add_multiple_without_simd(to, from, count, factor, quotient, p);
}

// The two halves of a product, also in the fastest way: see NTT::transformed and NTT::multiply_back. The length n is a
// power of 2, and at least 16.
template <unsigned P>
vector<unsigned> fast_transformed(const int *limbs, size_t len, size_t n) {
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) return SimdNTT<P>::transformed(limbs, len, n);
#endif
    return NTT<P>::transformed(limbs, len, n);
}

template <unsigned P>
void fast_multiply_back(vector<unsigned> &f, const vector<unsigned> &g) {
#ifdef HAS_SIMD_NTT
    if (can_use_simd()) return SimdNTT<P>::multiply_back(f, g);
#endif
    NTT<P>::multiply_back(f, g);
}
