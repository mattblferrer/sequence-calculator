#pragma once

// Calculating modulo several primes at the same time, with SIMD. Each number here is four or eight residues, one for each
// prime. So every loop can use SIMD, also one where a number depends on the one before it, and nothing has to be sorted.
// The algorithms for power series that use this are in modular_series.cpp.
//
// The residues are in Montgomery form: x stands for x / 2^32, see ntt.hpp. All primes are between 2^29 and 2^30.

#include <bit>
#include <new>

#include "num/ntt_simd.hpp"

template <size_t COUNT>
struct Several {
    alignas(4 * COUNT) array<unsigned, COUNT> lanes{};

    Several() = default;
    consteval Several(int zero) {  // so that 0 can be written as for other numbers. Any other number doesn't compile
        if (zero != 0) throw "use SeveralField::from";
    }
    unsigned &operator[](size_t lane) { return lanes[lane]; }
    unsigned operator[](size_t lane) const { return lanes[lane]; }
    // for all primes. So a number that is 0 modulo only some of them isn't 0
    friend bool operator==(const Several &, const Several &) = default;
};

// Memory for lists of these numbers. They are up to eight times as long as others, and a calculation makes new ones all
// the time. Getting that from the system took longer than calculating with it. So each thread keeps some of what it
// doesn't need anymore.
class ReusedMemory {
public:
    static void *take(size_t bytes) {
        const size_t kind = kind_of(bytes);
        if (kind < KINDS && !closed && !kept().blocks[kind].empty()) {
            void *block = kept().blocks[kind].back();
            kept().blocks[kind].pop_back();
            kept().bytes -= (size_t)1 << kind;
            return block;
        }
        return ::operator new(kind < KINDS ? (size_t)1 << kind : bytes, ALIGNMENT);
    }
    static void give_back(void *block, size_t bytes) noexcept {
        const size_t kind = kind_of(bytes);
        if (kind < KINDS && !closed && kept().bytes + ((size_t)1 << kind) <= MOST_BYTES) {
            try {
                kept().blocks[kind].push_back(block);
                kept().bytes += (size_t)1 << kind;
                return;
            }
            catch (const bad_alloc &) {
            }
        }
        ::operator delete(block, ALIGNMENT);
    }

private:
    static constexpr align_val_t ALIGNMENT{32};
    static constexpr size_t KINDS = 24, MOST_BYTES = 32 << 20;  // blocks of 2^kind bytes, and all of them together

    static size_t kind_of(size_t bytes) { return (size_t)bit_width(bytes - 1); }

    struct Kept {
        array<vector<void *>, KINDS> blocks;
        size_t bytes = 0;
        ~Kept() {
            closed = true;
            for (const vector<void *> &list : blocks)
                for (void *block : list) ::operator delete(block, ALIGNMENT);
        }
    };
    static Kept &kept() {
        static thread_local Kept kept;
        return kept;
    }
    static inline thread_local bool closed = false;  // at the end of the thread, lists can outlive the others
};

template <class T>
struct ReusingAllocator {
    using value_type = T;
    ReusingAllocator() = default;
    template <class Other>
    ReusingAllocator(const ReusingAllocator<Other> &) {}
    T *allocate(size_t count) { return (T *)ReusedMemory::take(count * sizeof(T)); }
    void deallocate(T *list, size_t count) noexcept { ReusedMemory::give_back(list, count * sizeof(T)); }
    friend bool operator==(const ReusingAllocator &, const ReusingAllocator &) { return true; }
};

// The primes, and for each one what Montgomery reduction needs
template <size_t COUNT>
struct SeveralModuli {
    Several<COUNT> p, minus_inverse;  // -1/p modulo 2^32
};

// What a linear recurrence with few terms adds up: weights[t] r[n - back[t]], where the numbers in "back" go up. If there
// are slopes, they are added to the weights after each n.
template <class Number>
struct RecurrenceTerms {
    vector<size_t> back;
    vector<Number> weights, slopes = {};
};

#ifdef HAS_SIMD_NTT

#ifdef __wasm__
#pragma clang attribute push(__attribute__((target("simd128"))), apply_to = function)
#elif defined __clang__
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#else
#pragma GCC push_options
#pragma GCC target("avx2")
#endif

// Which instructions calculate with so many numbers at a time
template <size_t COUNT> struct LanesFor;
#ifdef __wasm__
template <> struct LanesFor<4> { using Kind = Lanes; };
#else
#define HAS_EIGHT_LANES
template <> struct LanesFor<4> { using Kind = HalfLanes; };
template <> struct LanesFor<8> { using Kind = Lanes; };
#endif

// Only use this if can_use_simd() is true.
template <size_t COUNT>
class SimdSeveral {
    using Lanes = LanesFor<COUNT>::Kind;
    using Numbers = Lanes::Numbers;
    using Sums = Lanes::Sums;
    using Number = Several<COUNT>;
    static constexpr size_t AT_ONCE = 8;  // so many products below 2^60 can be added up before reduce

    const Numbers p, twice, minus_inverse;

    static Numbers load(const Number &x) { return Lanes::load(x.lanes.data()); }
    static void store(Number &to, Numbers x) { Lanes::store(to.lanes.data(), x); }

    // Below p from below 2p, and the same with 2p and 4p: a - b wraps around if a < b
    Numbers below_p(Numbers x) const { return Lanes::smaller(x, Lanes::subtract(x, p)); }
    Numbers below_2p(Numbers x) const { return Lanes::smaller(x, Lanes::subtract(x, twice)); }

    Numbers add(Numbers x, Numbers y) const { return below_p(Lanes::add(x, y)); }
    Numbers subtract(Numbers x, Numbers y) const {
        const Numbers difference = Lanes::subtract(x, y);
        return Lanes::smaller(difference, Lanes::add(difference, p));
    }
    // below 2p if one of them is below 4p and the other one below p, or both are below 2p
    Numbers multiply_lazy(Numbers x, Numbers y) const {
        Sums product = Lanes::zero();
        Lanes::add_products(product, x, y);
        return Lanes::reduce(product, p, minus_inverse);
    }
    Numbers multiply(Numbers x, Numbers y) const { return below_p(multiply_lazy(x, y)); }
    // below p, for the sum of up to AT_ONCE products of numbers below p: it is below 5p before the last steps
    Numbers reduce(const Sums &sums) const {
        const Numbers x = Lanes::reduce(sums, p, minus_inverse);
        return below_p(below_2p(Lanes::smaller(x, Lanes::subtract(x, Lanes::add(twice, twice)))));
    }

    Numbers minus(Numbers x, Numbers y) const { return Lanes::add(x, Lanes::subtract(twice, y)); }  // below 4p
    void step(Numbers &x, Numbers &y, Numbers root) const {
        const Numbers difference = minus(x, y);
        x = below_2p(Lanes::add(x, y));
        y = multiply_lazy(difference, root);
    }
    void step_back(Numbers &x, Numbers &y, Numbers root) const {
        const Numbers product = multiply_lazy(y, root);
        y = below_2p(minus(x, product));
        x = below_2p(Lanes::add(x, product));
    }
    void last_level(Number *a, size_t length) const {  // the only root is 1
        for (size_t i = 0; i < length; i += 2) {
            const Numbers x = load(a[i]), y = load(a[i + 1]);
            store(a[i], below_2p(Lanes::add(x, y)));
            store(a[i + 1], below_2p(minus(x, y)));
        }
    }

public:
    explicit SimdSeveral(const SeveralModuli<COUNT> &moduli)
        : p(load(moduli.p)), twice(Lanes::add(p, p)), minus_inverse(load(moduli.minus_inverse)) {}

    // For lists, as in Field: to[i] = a[i] + b[i], and so on. The result can be one of the two lists.
    void add(Number *to, const Number *a, const Number *b, size_t count) const {
        for (size_t i = 0; i < count; i++) store(to[i], add(load(a[i]), load(b[i])));
    }
    void subtract(Number *to, const Number *a, const Number *b, size_t count) const {
        for (size_t i = 0; i < count; i++) store(to[i], subtract(load(a[i]), load(b[i])));
    }
    // also if both are below 2p
    void multiply(Number *to, const Number *a, const Number *b, size_t count) const {
        for (size_t i = 0; i < count; i++) store(to[i], multiply(load(a[i]), load(b[i])));
    }
    void scale(Number *to, const Number *from, size_t count, const Number &by) const {
        const Numbers factor = load(by);
        for (size_t i = 0; i < count; i++) store(to[i], multiply(load(from[i]), factor));
    }
    // to[i * step] += from[i] * factor
    void add_multiple(Number *to, const Number *from, size_t count, const Number &by, size_t step) const {
        const Numbers factor = load(by);
        for (size_t i = 0; i < count; i++) {
            Number &sum = to[i * step];
            store(sum, add(load(sum), multiply(load(from[i]), factor)));
        }
    }
    // to[i] = from[i] * (start + i)
    void multiply_by_index(Number *to, const Number *from, size_t count, const Number &start, const Number &one) const {
        Numbers index = load(start);
        const Numbers step = load(one);
        for (size_t i = 0; i < count; i++) {
            store(to[i], multiply(load(from[i]), index));
            index = add(index, step);
        }
    }

    // The sum of a[i] b[count - 1 - i], where "square" is 2^64
    Number reversed_products(const Number *a, const Number *b, size_t count, const Number &square) const {
        Number result;
        if (count <= AT_ONCE) {
            Sums sums = Lanes::zero();
            for (size_t i = 0; i < count; i++) Lanes::add_products(sums, load(a[i]), load(b[count - 1 - i]));
            store(result, reduce(sums));
            return result;
        }
        static constexpr size_t MORE_AT_ONCE = ColumnSums::AT_ONCE;
        Sums low = Lanes::zero(), high = Lanes::zero();
        for (size_t from = 0; from < count; from += MORE_AT_ONCE) {
            Sums sums = Lanes::zero();
            for (size_t i = from; i < min(from + MORE_AT_ONCE, count); i++)
                Lanes::add_products(sums, load(a[i]), load(b[count - 1 - i]));
            Lanes::add_halves(low, high, sums);
        }
        const Numbers rest = below_p(Lanes::reduce(low, p, minus_inverse));  // the result is (low + 2^32 high) / 2^32
        store(result, add(rest, multiply(Lanes::reduce(high, p, minus_inverse), load(square))));
        return result;
    }

    // Each sum needs the numbers before it, so this does one after the other.
    void continue_recurrence(Number *r, size_t from, size_t count, const RecurrenceTerms<Number> &terms,
                             const Number *factors, size_t factor_step) const {
        vector<Number> weights = terms.weights;
        size_t active = 0;
        for (size_t n = from; n < count; n++) {
            while (active < terms.back.size() && terms.back[active] <= n) active++;
            Numbers total = load(r[n]);
            for (size_t start = 0; start < active; start += AT_ONCE) {
                Sums sums = Lanes::zero();
                for (size_t t = start; t < min(start + AT_ONCE, active); t++)
                    Lanes::add_products(sums, load(weights[t]), load(r[n - terms.back[t]]));
                total = add(total, reduce(sums));
            }
            store(r[n], factors ? multiply(total, load(factors[n * factor_step])) : total);
            for (size_t t = 0; t < terms.slopes.size(); t++)
                store(weights[t], add(load(weights[t]), load(terms.slopes[t])));
        }
    }

    // The same steps as in ntt.hpp, two levels at a time. All numbers stay below 2p. The roots are in the order of
    // FieldTables::roots.
    void transform(Number *a, size_t length, const Number *roots) const {
        size_t half = length / 2;
        for (; half >= 2; half /= 4) {
            const size_t k = half / 2;
            for (size_t start = 0; start < length; start += 2 * half)
                for (size_t j = 0; j < k; j++) {
                    Number *x = a + start + j;
                    Numbers x0 = load(x[0]), x1 = load(x[k]), x2 = load(x[2 * k]), x3 = load(x[3 * k]);
                    step(x0, x2, load(roots[half + j]));
                    step(x1, x3, load(roots[half + k + j]));
                    const Numbers root = load(roots[k + j]);
                    step(x0, x1, root);
                    step(x2, x3, root);
                    store(x[0], x0), store(x[k], x1), store(x[2 * k], x2), store(x[3 * k], x3);
                }
        }
        if (half == 1) last_level(a, length);
    }
    void transform_back(Number *a, size_t length, const Number *roots) const {
        size_t k = 1;
        if (__builtin_ctzll(length) % 2) last_level(a, length), k = 2;
        for (; k < length; k *= 4) {
            const size_t half = 2 * k;
            for (size_t start = 0; start < length; start += 2 * half)
                for (size_t j = 0; j < k; j++) {
                    Number *x = a + start + j;
                    Numbers x0 = load(x[0]), x1 = load(x[k]), x2 = load(x[2 * k]), x3 = load(x[3 * k]);
                    const Numbers root = load(roots[k + j]);
                    step_back(x0, x1, root);
                    step_back(x2, x3, root);
                    step_back(x0, x2, load(roots[half + j]));
                    step_back(x1, x3, load(roots[half + k + j]));
                    store(x[0], x0), store(x[k], x1), store(x[2 * k], x2), store(x[3 * k], x3);
                }
        }
    }
    // The position of the first number from "from" on that isn't 0, or "count"
    static size_t next_not_zero(const Number *a, size_t from, size_t count) {
        while (from < count && Lanes::all_zero(load(a[from]))) from++;
        return from;
    }
};

#ifdef __clang__
#pragma clang attribute pop
#else
#pragma GCC pop_options
#endif

#endif
