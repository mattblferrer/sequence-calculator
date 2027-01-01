#pragma once

// The sequences this project can compute, each by a real algorithm. There is one file per family, and registry.cpp puts
// them all in one list. A family with a table of parameters has a function that returns one entry for each row. The newer
// families return their entries themselves too, so their algorithms aren't listed here.

#include <functional>
#include <optional>

#include "num/limits.hpp"
#include "num/num.hpp"

constexpr ll ANY_64_BIT = LLONG_MAX;  // for "largest"
constexpr ll HUGE_ROWS = 1000000000000000000;  // the same for triangles, where 8n + 1 has to fit in 64 bits

using ComputeAll = function<vector<Num>(ll n, Limits &limits)>;
using ComputeOne = function<Num(const Num &n, Limits &limits)>;

struct NativeSequence {
    int id = 0;
    ll offset = 0;         // the first n, as in the OEIS
    optional<ll> largest;  // the largest practical n; empty if the digit limit alone decides
    ComputeOne compute;    // only called for offset <= n <= largest
    string method;         // how it works, for the user
    bool from_oeis = false;  // does it use a recurrence or formula from the OEIS, instead of its own algorithm?
    bool proven = true;      // false for a recurrence that the OEIS calls a conjecture
    ll given = 0;          // how many of the first terms aren't computed, because the calculation starts from them
    ComputeAll list = {};  // all terms from the offset to n at once, if that is much faster than one at a time; or empty
    ll list_up_to = LLONG_MAX;  // after this n, a term alone is much quicker than the list of all terms up to it
    bool slow_alone = false;  // does one term take as long as the list of all terms up to it?
    // makes a function like "compute" that remembers what the next terms can use, for several of them; or empty
    function<ComputeOne()> remembering = {};
    string layout = {};  // for a triangle or an array, which n and k the terms have: see triangle_formulas.hpp
    vector<int> sources = {};  // the sequences that it is calculated from, if they can be in a table: see transforms.cpp
};

// Finds a sequence by its number, or gives a nullptr. The engine has one that also knows the tables that are loaded.
using FindSequence = function<const NativeSequence *(int id)>;

// for a sequence where a term needs all the ones before it anyway
NativeSequence from_list(int id, ll offset, ll largest, ComputeAll list, const string &method);
// the same, where each term alone takes as long as the list of all up to it
NativeSequence listed(int id, ll offset, ll largest, ComputeAll list, const string &method);

const vector<NativeSequence> &native_sequences();  // sorted by id
const NativeSequence *find_native(int id);  // nullptr if there is none; those from data files are in the engine
Num compute_native(const NativeSequence &sequence, const Num &n, Limits &limits);  // checks "largest" first
// The same for several terms. They can have any order, but it is quicker for those that are close to each other. The
// sequence has to exist for as long as the function.
ComputeOne compute_several(const NativeSequence &sequence);

// primes.cpp
Num nth_prime(const Num &n, Limits &limits);
Num prime_count(const Num &n, Limits &limits);
Num primorial(const Num &n, Limits &limits);
vector<NativeSequence> prime_functions();

// divisors.cpp
struct Factor {
    ll prime;
    int exponent;
};
bool is_prime(ll n);                                // Miller-Rabin, certain for every long long
ll next_prime(ll n);                                // the least prime above n, for n <= 10^18
ll previous_prime(ll n);                            // the largest prime below n, for n > 2
vector<Factor> factorize(ll n, Limits &limits);     // n >= 1, primes in increasing order
Num divisor_count(const Num &n, Limits &limits);
Num divisor_sum(const Num &n, Limits &limits);
Num euler_phi(const Num &n, Limits &limits);
Num moebius(const Num &n, Limits &limits);
Num distinct_primes(const Num &n, Limits &limits);
Num prime_factors(const Num &n, Limits &limits);
Num carmichael_lambda(const Num &n, Limits &limits);
vector<NativeSequence> divisor_functions();   // these, without those from divisor_power_sums
vector<NativeSequence> divisor_power_sums();  // sigma_2, sigma_3, ...

// multiplicative.cpp, the family MU: a(n) is the product of a(p^e) over the prime powers p^e of n
using PrimePowerValue = Num (*)(ll p, int e, Limits &limits);
Num multiplicative(ll n, PrimePowerValue value, Limits &limits);  // n >= 1
vector<NativeSequence> multiplicative_functions();
int jacobi(ll a, ll n);     // the Jacobi symbol (a / n), for odd n > 0
int kronecker(ll a, ll n);  // the same for every n > 0

// {x, y} with x^2 + d y^2 = m p and x, y >= 0, for m = 1 or 4, a prime p up to 10^18 and a small d > 0. For m = 4, d has
// to be 3 mod 4. {0, 0} if there are none. (Cornacchia's algorithm)
pair<ll, ll> cornacchia(ll d, ll p, int m = 1);

// The trace of Frobenius at p of the elliptic curve y^2 + a1 x y + a3 y = x^3 + a2 x^2 + a4 x + a6: p - (the number of
// solutions mod p). It takes p steps, so p is at most LARGEST_FOR_CURVE.
struct Curve {
    ll a1, a2, a3, a4, a6;
};
ll curve_trace(ll p, const Curve &curve, Limits &limits);
constexpr ll LARGEST_FOR_CURVE = 10000000;

// tables.cpp, for the files in web/data/tables
inline const string TABLE_COLUMNS = "sequence,offset,kind,status,coefficients,first_terms,formula";
struct TableRow {
    ll offset;
    string status, coefficients, first_terms, formula;
};
// find: for a row about other sequences. They don't have to be there yet, but it has to work for as long as the sequence.
NativeSequence read_table_row(const string &line, const FindSequence &find = find_native);
vector<Num> read_numbers(const string &text);  // "1 2 3"

// linear_recurrences.cpp. first: the terms from the offset on, of which the last coefficients.size() start the recurrence
Num linear_recurrence_term(const vector<Num> &coefficients, const vector<Num> &first, const Num &index, Limits &limits);
NativeSequence read_linear_recurrence(const TableRow &row);

// generating_functions.cpp
NativeSequence read_generating_function(const TableRow &row);

// formulas.cpp
NativeSequence read_formula(const TableRow &row);
// first: the terms before the formula starts. See formulas.cpp for what a formula can have.
// find: for the terms of other sequences in it, such as A000040(n).
NativeSequence formula_sequence(const string &formula, ll offset, const vector<Num> &first = {},
                                const FindSequence &find = find_native);
bool is_recurrence(const string &formula);  // does it have earlier terms, such as a(n-1)?
// What a recurrence gives for each of the first terms, if all terms before it are the known ones. Nothing where it fails.
vector<optional<Num>> terms_from_known(const string &formula, ll offset, const vector<Num> &known, size_t count,
                                       Limits &limits, const FindSequence &find = find_native);

// A formula in n and k for many values of them, such as 2*n+1 for each prime n. It gives nothing where the result isn't a
// whole number. The function for one calculation remembers what the next value can use.
using FormulaValue = function<optional<Num>(const Num &n, const Num &k)>;
function<FormulaValue(Limits &)> formula_in_n_and_k(const string &text);

// prime_table.cpp
NativeSequence read_prime_search(const TableRow &row, const FindSequence &find = find_native);

// number_table.cpp
NativeSequence read_number_search(const TableRow &row);

// value_table.cpp, the family VS: the least or the largest number with a condition
NativeSequence read_value_search(const TableRow &row);

// multiplicative_formulas.cpp
NativeSequence read_multiplicative(const TableRow &row);

// automaton_table.cpp
NativeSequence read_automaton(const TableRow &row);

// digit_table.cpp
NativeSequence read_digit_function(const TableRow &row);

// digit_lists.cpp, for the family DF: expressions with lists, such as sum(digits(n,10)). See there for the language.
NativeSequence read_digit_list(const TableRow &row, const FindSequence &find = find_native);

// transforms.cpp, the family TF: sequences made from others. See there for the language.
bool is_transform(const string &text);  // of whole sequences, not a formula in n
NativeSequence transform_sequence(const string &text, ll offset, const vector<Num> &first, const FindSequence &find);
NativeSequence read_transform(const TableRow &row, const FindSequence &find);

// triangle_formulas.cpp
NativeSequence read_triangle(const TableRow &row, const FindSequence &find = find_native);
// first: the entries that the formula doesn't give, such as the top one. See triangle_formulas.hpp for the two texts.
// find: for the terms and entries of other sequences in them, such as A007318(n,k).
NativeSequence triangle_sequence(const string &layout, const string &formula, ll offset, const vector<Num> &first = {},
                                 const FindSequence &find = find_native);

// partitions.cpp, the family PT: partitions and compositions with a rule for their parts, such as "parts=k^2;count<=3".
// part_rules.hpp has the language. find: for the sequences whose terms are the parts, as in "parts=A000045"
NativeSequence partition_sequence(int id, ll offset, ll largest, const string &rule,
                                  const FindSequence &find = find_native);
NativeSequence read_partition(const TableRow &row, const FindSequence &find = find_native);

// walks.cpp, the family WL: walks on a lattice with a given set of steps, such as "steps=1 0 -1;region=x>=0;end=x=0"
NativeSequence read_walk(const TableRow &row);

// grids.cpp, the family GT: arrays with a condition around each element, "rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2"
NativeSequence read_grid(const TableRow &row);

// words.cpp, the family PW: words and permutations with a condition, "letters=0..1;length=n;where=count(001)=count(010)"
// find: for words made from another sequence, as in "word=A003849;replace=0->0 1"
NativeSequence read_word(const TableRow &row, const FindSequence &find = find_native);

// recurrences.cpp
Num fibonacci(const Num &n, Limits &limits);
Num lucas(const Num &n, Limits &limits);
vector<NativeSequence> other_recurrences();

// combinatorics.cpp
Num catalan(const Num &n, Limits &limits);
Num bell(const Num &n, Limits &limits);
Num factorial(const Num &n, Limits &limits);
Num central_binomial(const Num &n, Limits &limits);

vector<NativeSequence> products_and_permutations();

// digits.cpp
Num binary_ones(const Num &n, Limits &limits);
Num collatz_steps(const Num &n, Limits &limits);
vector<NativeSequence> digit_functions();

// one file each, with the same name
vector<NativeSequence> modular_forms();
vector<NativeSequence> factor_functions();
vector<NativeSequence> factor_formulas();
vector<NativeSequence> factor_sequences();
vector<NativeSequence> factor_searches();
vector<NativeSequence> factor_values();
vector<NativeSequence> digit_sequences();
vector<NativeSequence> digit_searches();
vector<NativeSequence> digit_patterns();
vector<NativeSequence> digit_powers();
vector<NativeSequence> digit_bases();
vector<NativeSequence> digit_maps();
vector<NativeSequence> partition_counts();
vector<NativeSequence> partition_table();  // partition_sequences.cpp, the sequences of PT-1
Num partitions(const Num &n, Limits &limits);  // in partition_counts.cpp, A000041
vector<Num> all_partitions(ll n, Limits &limits);  // from 0 to n
vector<NativeSequence> walk_table();  // walk_sequences.cpp, the sequences of WL-1
vector<NativeSequence> grid_table();  // grid_sequences.cpp, the sequences of GT-1
vector<NativeSequence> permutation_table();  // permutation_sequences.cpp, the sequences of PW-1
vector<NativeSequence> number_searches();
vector<NativeSequence> prime_sequences();
vector<NativeSequence> number_sequences();
vector<NativeSequence> square_sums();
vector<NativeSequence> value_sequences();  // value_sequences.cpp, the family VS
vector<NativeSequence> greedy_sequences();
vector<NativeSequence> elementary_automata();
vector<NativeSequence> automaton_cycles();
vector<NativeSequence> plane_automata();
vector<NativeSequence> polynomial_automata();
vector<NativeSequence> automaton_sums();
vector<NativeSequence> plane_growth();
vector<NativeSequence> automaton_steps();
vector<NativeSequence> automaton_rows();
vector<NativeSequence> toothpick_automata();
vector<NativeSequence> power_series();
vector<NativeSequence> structure_counts();
vector<NativeSequence> transform_functions();  // the sequences of TF written by hand
vector<NativeSequence> triangles();
vector<NativeSequence> triangle_table();      // triangle_table.cpp, the family TR
vector<NativeSequence> triangle_functions();  // triangle_functions.cpp, the sequences of TR written by hand
vector<NativeSequence> simple_formulas();
vector<NativeSequence> constant_digits();
vector<NativeSequence> square_roots();       // the periods of sqrt(1), sqrt(2), ..., in the family CF
vector<NativeSequence> rational_fractions();  // the terms for harmonic numbers and others, in the family CF
vector<NativeSequence> formula_table();      // formula_table.cpp, the family FM
vector<NativeSequence> formula_functions();  // formula_functions.cpp, the sequences of FM written by hand
NativeSequence read_constant(const TableRow &row);
NativeSequence read_continued_fraction(const TableRow &row);  // continued_fractions.cpp, the family CF
