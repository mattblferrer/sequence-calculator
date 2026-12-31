#include "native/native.hpp"

static vector<NativeSequence> single_sequences() {
    return {
        {720, 1, 10000000000000, prime_count, "Counts primes without listing them, with the Lucy_Hedgehog sieve."},
        {2110, 0, 10000000, primorial, "Sieves the first n primes and multiplies them in pairs of similar size."},
        {5, 1, ANY_64_BIT, divisor_count, "Factors n with Pollard's rho, then multiplies (exponent + 1) over its primes."},
        {203, 1, ANY_64_BIT, divisor_sum, "Factors n with Pollard's rho, then multiplies 1 + p + ... + p^e over its primes."},
        {10, 1, ANY_64_BIT, euler_phi, "Factors n with Pollard's rho, then multiplies p^(e-1) (p - 1) over its primes."},
        {8683, 1, ANY_64_BIT, moebius, "Factors n with Pollard's rho: 0 if a prime repeats, otherwise -1 to the number of primes."},
        {1221, 1, ANY_64_BIT, distinct_primes, "Factors n with Pollard's rho, then counts the different primes."},
        {1222, 1, ANY_64_BIT, prime_factors, "Factors n with Pollard's rho, then counts the primes with repeats."},
        {2322, 1, ANY_64_BIT, carmichael_lambda,
         "Factors n with Pollard's rho, then takes the least common multiple of lambda(p^e) over its primes."},
        {45, 0, nullopt, fibonacci, "Fast doubling: F(2k) and F(2k+1) from F(k) and F(k+1)."},
        {32, 0, nullopt, lucas, "Fast doubling for Fibonacci numbers, then L(n) = 2 F(n+1) - F(n)."},
        {108, 0, 10000000, catalan, "binomial(2n, n) / (n + 1), with the binomial from its prime factors."},
        {110, 0, 3000, bell, "The Bell triangle, one row after the other."},
        {142, 0, nullopt, factorial, "Multiplies 1 to n in halves of similar size."},
        {984, 0, 10000000, central_binomial, "binomial(2n, n) from its prime factors, found with Legendre's formula."},
        {120, 0, nullopt, binary_ones, "Converts n to binary and counts the ones."},
        {6577, 1, nullopt, collatz_steps, "Follows n -> n / 2 or 3n + 1 step by step until it reaches 1."},
    };
}

static vector<NativeSequence> make_list() {
    vector<NativeSequence> all = single_sequences();
    for (auto table : {prime_functions, simple_formulas, divisor_power_sums, multiplicative_functions, modular_forms, factor_functions, partition_counts, partition_table, walk_table, grid_table,
                       factor_formulas, factor_sequences, factor_searches, factor_values, number_searches, prime_sequences, number_sequences, square_sums, value_sequences, greedy_sequences, power_series, structure_counts, triangles, triangle_table, triangle_functions,
                       constant_digits, formula_table, formula_functions, digit_functions, digit_sequences, digit_searches, digit_patterns, digit_powers, digit_bases, digit_maps, other_recurrences, products_and_permutations,
                       square_roots, rational_fractions, elementary_automata, automaton_cycles, plane_automata, polynomial_automata,
                       automaton_sums, plane_growth, automaton_steps, automaton_rows, toothpick_automata,
                       transform_functions})
        for (NativeSequence &sequence : table()) all.push_back(std::move(sequence));
    sort(all.begin(), all.end(), [](const auto &x, const auto &y) { return x.id < y.id; });
    return all;
}

const vector<NativeSequence> &native_sequences() {
    static const vector<NativeSequence> all = make_list();
    return all;
}

const NativeSequence *find_native(int id) {
    const vector<NativeSequence> &all = native_sequences();
    auto found = lower_bound(all.begin(), all.end(), id, [](const NativeSequence &x, int id) { return x.id < id; });
    return found != all.end() && found->id == id ? &*found : nullptr;
}

NativeSequence from_list(int id, ll offset, ll largest, ComputeAll list, const string &method) {
    auto last = [list](const Num &n, Limits &limits) { return list(n.small(), limits).back(); };
    return {.id = id, .offset = offset, .largest = largest, .compute = last, .method = method, .list = list,
            .slow_alone = true};
}

NativeSequence listed(int id, ll offset, ll largest, ComputeAll list, const string &method) {
    NativeSequence sequence = from_list(id, offset, largest, std::move(list), method);
    sequence.slow_alone = true;
    return sequence;
}

static void check_largest(const NativeSequence &sequence, const Num &n) {
    if (sequence.largest && n > Num(*sequence.largest))
        throw EvalError(Failure::TooLarge,
                        "the algorithm for this sequence goes up to n = " + std::to_string(*sequence.largest));
}

Num compute_native(const NativeSequence &sequence, const Num &n, Limits &limits) {
    check_largest(sequence, n);
    return sequence.compute(n, limits);
}

ComputeOne compute_several(const NativeSequence &sequence) {
    const ComputeOne compute = sequence.remembering ? sequence.remembering() : sequence.compute;
    return [&sequence, compute](const Num &n, Limits &limits) {
        check_largest(sequence, n);
        return compute(n, limits);
    };
}
