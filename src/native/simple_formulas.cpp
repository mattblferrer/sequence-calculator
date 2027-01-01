// Formulas in n with roots, factorials, binomials and powers.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// ---- with square roots, for n of any size ----

static Num root(const Num &n, Limits &limits) {  // floor of the square root, n >= 0
    return n < Num(4000000000000000000) ? Num(isqrt(n.small())) : Num(big_root(n.to_big(), 2, limits));
}

static bool is_square(const Num &n, Limits &limits) {
    Num r = root(n, limits);
    return r * r == n;
}

// A000196: https://oeis.org/A000196
static Num square_root(const Num &n, Limits &limits) { return root(n, limits); }

// A010052, 1 for a square and 0 for other numbers: https://oeis.org/A010052
static Num is_it_square(const Num &n, Limits &limits) { return is_square(n, limits); }

// A010054, the same for triangular numbers k (k + 1) / 2: https://oeis.org/A010054
// n is one if 8n + 1 = (2k + 1)^2.
static Num is_it_triangular(const Num &n, Limits &limits) { return is_square(n * 8 + 1, limits); }

// A003056, the largest k with k (k + 1) / 2 <= n: https://oeis.org/A003056
static Num triangular_root(const Num &n, Limits &limits) { return (root(n * 8 + 1, limits) - 1) / 2; }

// A002024, k appears k times: https://oeis.org/A002024
static Num k_times_k(const Num &n, Limits &limits) { return triangular_root(n - 1, limits) + 1; }

// A000201, floor(n phi) with the golden ratio phi = (1 + sqrt(5)) / 2: https://oeis.org/A000201
// sqrt(5 n^2) can be rounded down first, because (n + x) / 2 reaches a whole number only where x does.
static Num lower_wythoff(const Num &n, Limits &limits) { return (n + root(n * n * 5, limits)) / 2; }

// A001950, floor(n phi^2), and phi^2 = phi + 1: https://oeis.org/A001950
static Num upper_wythoff(const Num &n, Limits &limits) { return lower_wythoff(n, limits) + n; }

// ---- products ----

// A006125, 2^(n (n - 1) / 2), graphs with n labeled nodes: https://oeis.org/A006125
static Num labeled_graphs(const Num &n, Limits &limits) {
    if (n > Num(1000000000)) throw EvalError(Failure::TooLarge, "a number got far too large");
    const ll exponent = n.small() * (n.small() - 1) / 2;
    limits.check_digits((double)exponent * log10(2.0));
    return big_pow(2, exponent, limits);
}

// A000178, 1! 2! 3! ... n!: https://oeis.org/A000178
static Num superfactorial(const Num &n, Limits &limits) {
    const double m = (double)n.small();
    if (m > 1) limits.check_digits(m * m / 2 * (log(m) - 1.5) / log(10.0));  // a bit less than its length
    vector<ll> factors;
    for (ll k = 2; k <= n.small(); k++) factors.insert(factors.end(), n.small() - k + 1, k);
    return product_of(factors, limits);
}

struct LastProduct {
    Num value;
};
static LastProduct superfactorial_at(ll n, Limits &limits) { return {superfactorial(n, limits)}; }
static void next_superfactorial(LastProduct &last, ll n, Limits &limits) {
    last.value = big_mul(last.value.to_big(), factorial(n, limits).to_big(), limits);
}

// A002293, dissections of a polygon into pentagons, binomial(4n, n) / (3n + 1): https://oeis.org/A002293
static Num quaternary_trees(const Num &n, Limits &limits) {
    return Num(binomial((n * 4).to_big(), n.small(), limits)) / (n * 3 + 1);
}

// A056040, swinging factorial, n! / floor(n / 2)!^2: https://oeis.org/A056040
static Num swinging_factorial(const Num &n, Limits &limits) {
    const Num middle = binomial(n.to_big(), n.small() / 2, limits);
    return n.is_odd() ? middle * (n / 2 + 1) : middle;
}

// ---- sums ----

// A014137, Catalan(0) + ... + Catalan(n): https://oeis.org/A014137
// A014138, without Catalan(0): https://oeis.org/A014138
struct CatalanSum {
    BigInt catalan, value;  // value is the sum up to this Catalan number, or that minus 1 for A014138
};
static void next_catalan_sum(CatalanSum &sum, ll n, Limits &limits) {  // Catalan(n) = Catalan(n - 1) 2 (2n - 1) / (n + 1)
    sum.catalan *= 4 * n - 2;
    sum.catalan /= n + 1;
    sum.value += sum.catalan;
    limits.tick(4 * (1 + (ll)sum.value.a.size()));
}

static NativeSequence catalan_sums(int id, ll first, const string &method) {
    auto at = [first](ll n, Limits &limits) {
        CatalanSum sum{1, first};
        for (ll k = 1; k <= n; k++) next_catalan_sum(sum, k, limits);
        return sum;
    };
    auto one = [at](const Num &n, Limits &limits) -> Num { return at(n.small(), limits).value; };
    return with_steps<CatalanSum>({id, 0, 60000, one, method}, at, next_catalan_sum, 5000, 60000);
}

// x -> factor x + plus
struct Step {
    BigInt factor, plus;
};

// the steps x -> k x + 1 for k = from, ..., to - 1, one after the other
static Step arrangement_steps(ll from, ll to, Limits &limits) {
    if (to - from == 1) return {from, 1};
    Step first = arrangement_steps(from, (from + to) / 2, limits), second = arrangement_steps((from + to) / 2, to, limits);
    return {big_mul(first.factor, second.factor, limits), big_mul(first.plus, second.factor, limits) + second.plus};
}

// A000522, arrangements of any number of n elements: https://oeis.org/A000522
// a(n) = n a(n - 1) + 1, because the first element can be any of them, or there is none.
static Num arrangements(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    const double m = (double)n.small();
    limits.check_digits(m * log10((m + 1) / exp(1.0)) - 1);  // n! is at least (n/e)^n
    Step all = arrangement_steps(1, n.small() + 1, limits);
    return all.factor + all.plus;
}

// {top, bottom} of 1/from + ... + 1/(to - 1), where bottom is the product of these numbers
static pair<BigInt, BigInt> harmonic_part(ll from, ll to, Limits &limits) {
    if (to - from == 1) return {1, from};
    auto [top1, bottom1] = harmonic_part(from, (from + to) / 2, limits);
    auto [top2, bottom2] = harmonic_part((from + to) / 2, to, limits);
    return {big_mul(top1, bottom2, limits) + big_mul(top2, bottom1, limits), big_mul(bottom1, bottom2, limits)};
}

// The harmonic number 1 + 1/2 + ... + 1/n in lowest terms. Its denominator divides lcm(1, ..., n), so with that as the
// denominator, only primes up to n can be left in both.
static pair<BigInt, BigInt> harmonic(ll n, Limits &limits) {
    auto [top, product] = harmonic_part(1, n + 1, limits);
    vector<ll> powers;
    for (ll p : primes_up_to(n, limits)) {
        ll q = p;
        while (q <= n / p) q *= p;
        powers.push_back(q);
    }
    BigInt bottom = product_of(powers, limits);
    top = big_mul(top, bottom, limits) / product;
    for (ll q : powers) {
        const ll p = factorize(q, limits)[0].prime;
        for (; q > 1 && top.mod_small(p) == 0; q /= p) {
            top /= p;
            bottom /= p;
        }
        limits.tick(2 * (1 + (ll)top.a.size()));
    }
    return {top, bottom};
}

// A001008: https://oeis.org/A001008
static Num harmonic_numerator(const Num &n, Limits &limits) { return harmonic(n.small(), limits).first; }

// A002805: https://oeis.org/A002805
static Num harmonic_denominator(const Num &n, Limits &limits) { return harmonic(n.small(), limits).second; }

vector<NativeSequence> simple_formulas() {
    static const string HARMONIC =
        "Adds up 1 + 1/2 + ... + 1/n in halves of similar size, then removes the primes that are in both the numerator "
        "and the denominator.";
    return {
        {196, 0, nullopt, square_root, "The square root, by Newton's method, rounded down."},
        {10052, 0, nullopt, is_it_square, "Squares the rounded square root of n, and compares."},
        {10054, 0, nullopt, is_it_triangular, "n is triangular if 8n + 1 is a square."},
        {3056, 0, nullopt, triangular_root, "(sqrt(8n + 1) - 1) / 2, rounded down."},
        {2024, 1, nullopt, k_times_k, "(sqrt(8n - 7) + 1) / 2, rounded down."},
        {201, 1, nullopt, lower_wythoff, "(n + sqrt(5 n^2)) / 2, rounded down."},
        {1950, 1, nullopt, upper_wythoff, "n + (n + sqrt(5 n^2)) / 2, rounded down."},
        {6125, 0, nullopt, labeled_graphs, "2 to the power n (n - 1) / 2, by repeated squaring."},
        with_steps<LastProduct>(
            {178, 0, 2000, superfactorial, "Multiplies 2^(n-1) 3^(n-2) 4^(n-3) ... n in halves of similar size."},
            superfactorial_at, next_superfactorial, 500, 10),
        {2293, 0, 5000000, quaternary_trees, "binomial(4n, n) / (3n + 1), with the binomial from its prime factors."},
        {56040, 0, 20000000, swinging_factorial,
         "binomial(n, n / 2) from its prime factors, times (n + 1) / 2 if n is odd."},
        catalan_sums(14137, 1, "Adds up the Catalan numbers, each from the one before."),
        catalan_sums(14138, 0, "Adds up the Catalan numbers, each from the one before, without the first."),
        {522, 0, 10000000, arrangements, "Repeats x -> k x + 1 for k = 1 to n, joined in halves of similar size."},
        {1008, 1, 180000, harmonic_numerator, HARMONIC},
        {2805, 1, 180000, harmonic_denominator, HARMONIC},
    };
}
