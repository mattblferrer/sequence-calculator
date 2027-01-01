// Fibonacci and Lucas numbers, by the method of fib in the developer's cpp_templates/math, but exact.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// {F(n), F(n + 1)}: F(2k) = F(k) (2 F(k + 1) - F(k)) and F(2k + 1) = F(k)^2 + F(k + 1)^2
static pair<BigInt, BigInt> fibonacci_pair(ll n, Limits &limits) {
    if (n == 0) return {0, 1};
    auto [a, b] = fibonacci_pair(n / 2, limits);
    BigInt even = big_mul(a, b + b - a, limits), odd = big_mul(a, a, limits) + big_mul(b, b, limits);
    if (n % 2 == 0) return {even, odd};
    return {odd, even + odd};
}

static ll checked_index(const Num &n, Limits &limits) {
    if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    limits.check_digits((double)n.small() * log10((1 + sqrt(5.0)) / 2) - 1);  // F(n) is about 1.618^n / 2.236
    return n.small();
}

// A000045: https://oeis.org/A000045
Num fibonacci(const Num &n, Limits &limits) { return fibonacci_pair(checked_index(n, limits), limits).first; }

// A000032, L(n) = F(n - 1) + F(n + 1): https://oeis.org/A000032
Num lucas(const Num &n, Limits &limits) {
    auto [a, b] = fibonacci_pair(checked_index(n, limits), limits);
    return b + b - a;
}

// ---- a(n) from the two terms before it, with factors that depend on n ----

// c(n) a(n) = b1(n) a(n - 1) + b2(n) a(n - 2) for n >= 2
struct TwoTerms {
    int id;
    ll first, second;  // a(0) and a(1)
    ll (*divisor)(ll n), (*factor1)(ll n), (*factor2)(ll n);
    ll largest;
    const char *formula;
};

struct LastTwo {
    BigInt before, value;  // a(n - 1) and a(n)
};

static void next_of_two(const TwoTerms &rule, LastTwo &last, ll n, Limits &limits) {
    BigInt next = n == 1 ? BigInt(rule.second) : last.value * rule.factor1(n) + last.before * rule.factor2(n);
    if (ll divisor = rule.divisor(n); n > 1 && divisor != 1) next /= divisor;
    last.before = std::move(last.value);
    last.value = std::move(next);
    limits.tick(4 * (1 + (ll)last.value.a.size()));
    limits.check_digits(last.value.size());
}

static LastTwo two_terms(const TwoTerms &rule, ll n, Limits &limits) {
    LastTwo last{0, rule.first};
    for (ll i = 1; i <= n; i++) next_of_two(rule, last, i, limits);
    return last;
}

static ll one(ll) { return 1; }

static const TwoTerms TWO_TERMS[] = {
    // A000085, involutions: n is a fixed point, or in a pair with one of the others. https://oeis.org/A000085
    {85, 1, 1, one, one, [](ll n) { return n - 1; }, 90000, "a(n) = a(n-1) + (n-1) a(n-2)"},
    // A000166, derangements (Euler). https://oeis.org/A000166
    {166, 1, 0, one, [](ll n) { return n - 1; }, [](ll n) { return n - 1; }, 60000, "a(n) = (n-1) (a(n-1) + a(n-2))"},
    // A000262, sets of lists: https://oeis.org/A000262, "Formula"
    {262, 1, 1, one, [](ll n) { return 2 * n - 1; }, [](ll n) { return -(n - 1) * (n - 2); }, 50000,
     "a(n) = (2n-1) a(n-1) - (n-1) (n-2) a(n-2)"},
    // A001006, Motzkin numbers: https://oeis.org/A001006, "Formula"
    {1006, 1, 1, [](ll n) { return n + 2; }, [](ll n) { return 2 * n + 1; }, [](ll n) { return 3 * n - 3; }, 130000,
     "(n+2) a(n) = (2n+1) a(n-1) + (3n-3) a(n-2)"},
    // A002426, central trinomial coefficients: https://oeis.org/A002426, "Formula"
    {2426, 1, 1, [](ll n) { return n; }, [](ll n) { return 2 * n - 1; }, [](ll n) { return 3 * n - 3; }, 130000,
     "n a(n) = (2n-1) a(n-1) + 3 (n-1) a(n-2)"},
    // A006318 and A001003, large and little Schroeder numbers: https://oeis.org/A006318, "Formula"
    {6318, 1, 2, [](ll n) { return n + 1; }, [](ll n) { return 6 * n - 3; }, [](ll n) { return 2 - n; }, 100000,
     "(n+1) a(n) = (6n-3) a(n-1) - (n-2) a(n-2)"},
    {1003, 1, 1, [](ll n) { return n + 1; }, [](ll n) { return 6 * n - 3; }, [](ll n) { return 2 - n; }, 100000,
     "(n+1) a(n) = (6n-3) a(n-1) - (n-2) a(n-2)"},
};

// ---- terms that have about twice as many digits as the one before ----

// A000058, Sylvester's sequence: https://oeis.org/A000058
static Num sylvester(const Num &n, Limits &limits) {
    BigInt a = 2;
    for (Num i = 0; i < n; i = i + 1) a = big_mul(a, a - BigInt(1), limits) + BigInt(1);
    return a;
}

// A006894, planted 3-trees of height below n: https://oeis.org/A006894
// The root has no subtree, or one or two of those with a smaller height: a(n + 1) = 1 + a(n) (a(n) + 1) / 2.
static Num planted_3_trees(const Num &n, Limits &limits) {
    BigInt a = 1;
    for (Num i = 1; i < n; i = i + 1) a = big_mul(a, a + BigInt(1), limits) / 2 + BigInt(1);
    return a;
}

// A002658, 3-trees of height exactly n: https://oeis.org/A002658
// One subtree has height n - 1, and the other is lower, or just as high (without order).
static Num exact_3_trees(const Num &n, Limits &limits) {
    BigInt a = 1, lower = 0;
    for (Num i = 0; i < n; i = i + 1) {
        BigInt next = big_mul(a, lower, limits) + big_mul(a, a + BigInt(1), limits) / 2;
        lower += a;
        a = std::move(next);
    }
    return a;
}

// A001699, binary trees of height n, where left and right are different: https://oeis.org/A001699
static Num ordered_binary_trees(const Num &n, Limits &limits) {
    BigInt a = 1, lower = 0;
    for (Num i = 0; i < n; i = i + 1) {
        BigInt next = big_mul(a, a + lower * 2, limits);
        lower += a;
        a = std::move(next);
    }
    return a;
}

// ---- others ----

// A002083, Narayana-Zidek-Capell numbers: https://oeis.org/A002083
// a(2n) = 2 a(2n - 1) and a(2n + 1) = 2 a(2n) - a(n). Only the terms up to n / 2 are kept.
static Num narayana_zidek_capell(const Num &n, Limits &limits) {
    const ll size = n.small();
    vector<BigInt> kept(size / 2 + 1);
    BigInt a = 1;
    for (ll i = 1; i <= size; i++) {
        if (i > 2) a = i % 2 ? a * 2 - kept[i / 2] : a * 2;
        if (i <= size / 2) kept[i] = a;
        limits.tick(4 * (1 + (ll)a.a.size()));
    }
    return a;
}

// A002487, Stern's diatomic series: https://oeis.org/A002487
// Dijkstra (EWD 570): keep a(n) = x a(m) + y a(m + 1) while m loses its last binary digit.
static Num stern_diatomic(const Num &n, Limits &limits) {
    Num x = 1, y = 0;
    vector<ll> digits;
    if (n.is_small()) for (ll m = n.small(); m; m /= 2) digits.push_back(m % 2);
    else digits = to_base(n.to_big(), 2, limits);
    for (ll digit : digits) {
        limits.tick(x.limbs() + y.limbs());
        if (digit) y = x + y;
        else x = x + y;
    }
    return y;
}

// A005230, Stern's sequence: https://oeis.org/A005230
// a(n + 1) is the sum of the m terms before it, where m (m - 1) / 2 < n <= m (m + 1) / 2. With s(n) = a(1) + ... + a(n),
// that is s(n) - s(n - m), and older sums aren't needed again.
static Num stern_sequence(const Num &n, Limits &limits) {
    const ll size = n.small();
    vector<BigInt> sums(size + 1);
    BigInt a = 1;
    sums[1] = 1;
    for (ll i = 1, m = 1; i < size; i++) {
        if (i > m * (m + 1) / 2) m++;
        a = sums[i] - sums[i - m];
        sums[i + 1] = sums[i] + a;
        if (i > m) sums[i - m - 1] = BigInt();
        limits.tick(4 * (1 + (ll)a.a.size()));
    }
    return a;
}

// A004001, Hofstadter-Conway sequence, a(n) = a(a(n - 1)) + a(n - a(n - 1)): https://oeis.org/A004001
static vector<int> hofstadter_conway_terms(ll n, Limits &limits) {
    vector<int> a{0, 1, 1};  // a[0] isn't used
    for (ll i = 3; i <= n; i++) {
        a.push_back(a[a[i - 1]] + a[i - a[i - 1]]);
        limits.tick(3);
    }
    a.resize(n + 1);
    return a;
}

static Num hofstadter_conway(const Num &n, Limits &limits) { return hofstadter_conway_terms(n.small(), limits).back(); }

static vector<Num> hofstadter_conway_list(ll n, Limits &limits) {
    vector<int> a = hofstadter_conway_terms(n, limits);
    return {a.begin() + 1, a.end()};
}

// A002987, a(1) = 1, a(2) = 2 and a(n) = a(k) mod n - k for all k from 1 to n - 1: https://oeis.org/A002987
// a(n) is the smallest such number above 0. It is enough to look at n - k = q for the largest power q <= n - 1 of each
// prime p. For any other m = n - k that p^f divides, the places n - q and n - m are a multiple of p^f apart, so the terms
// there are equal mod p^f already. The Chinese remainder theorem gives a(n).
static vector<Num> congruent_list(ll n, Limits &limits) {
    vector<Num> a{0, 1, 2};  // a[0] isn't used
    const vector<ll> primes = primes_up_to(n, limits);
    for (ll i = 3; i <= n; i++) {
        Num x = 0, product = 1;  // x is right mod all q so far, and product is the product of these
        for (ll p : primes) {
            if (p > i - 1) break;
            ll q = p;
            while (q * p <= i - 1) q *= p;
            const ll wanted = (a[(size_t)(i - q)] % Num(q)).small(), found = (x % Num(q)).small();
            const ll step = (product % Num(q)).small();
            ll times = 0;
            for (ll value = found; value != wanted; value = (value + step) % q) times++;
            x = x + product * Num(times);
            product = product * Num(q);
            limits.tick(times + 4 * product.limbs() + 20);
        }
        a.push_back(x.is_zero() ? product : x);
    }
    a.erase(a.begin());
    a.resize((size_t)n);
    return a;
}

// A003318, a(n+1) = 1 + a(floor(n/1)) + a(floor(n/2)) + ... + a(floor(n/n)): https://oeis.org/A003318
// From n to n + 1, floor(n/k) only changes where k divides n. So the difference d(n+1) = a(n+1) - a(n) is the sum of
// d(n/k) for these k, where d(1) = a(1) = 1.
static vector<Num> floor_sums_list(ll n, Limits &limits) {
    vector<Num> d((size_t)n + 2, Num(0));
    d[1] = 1;
    for (ll i = 1; i < n; i++) {
        for (ll multiple = i; multiple < n; multiple += i) d[(size_t)multiple + 1] = d[(size_t)multiple + 1] + d[(size_t)i];
        limits.tick(10 * (n / i));
    }
    vector<Num> a{1};
    for (ll i = 2; i <= n; i++) a.push_back(a.back() + d[(size_t)i]);
    return a;
}

// RC-1: these are recurrences that formulas.cpp can evaluate, but that can't be read from the entry. The rows of the
// others are in web/data/tables.
struct RecurrenceRow {
    int id;
    ll offset, largest;
    const char *formula;
    vector<Num> first;
};

static const vector<RecurrenceRow> RECURRENCES{
    // a(1) = 0 and a(2) = -1, then the primes from 3 on: https://oeis.org/A002121
    {2121, 0, 10000, "sum(k=2,A000720(n),a(n-A000040(k)))-a(n-2)", {1, 0, -1}},
    {3687, 0, 45, "a(n-1)-a(n-2)^2+a(n-1)*a(n-2)", {1, 2, 1}},  // https://oeis.org/A003687, Comments, Somos
    {3820, 1, 12, "(a(n-1)^5+1)/a(n-2)", {1, 1}},               // https://oeis.org/A003820
    {3821, 1, 11, "(a(n-1)^6+1)/a(n-2)", {1, 1}},               // https://oeis.org/A003821
    {4208, 1, 500, "n*A001147(n)-sum(k=1,n-1,a(k)*A001147(n-k))", {}},  // https://oeis.org/A004208
};

vector<NativeSequence> other_recurrences() {
    vector<NativeSequence> sequences{
        {58, 0, nullopt, sylvester, "a(n+1) = a(n)^2 - a(n) + 1, step by step."},
        {6894, 1, nullopt, planted_3_trees, "a(n+1) = 1 + a(n) (a(n) + 1) / 2, step by step."},
        {2658, 0, nullopt, exact_3_trees, "a(n+1) = a(n) (a(0) + ... + a(n-1)) + a(n) (a(n) + 1) / 2, step by step."},
        {1699, 0, nullopt, ordered_binary_trees, "a(n+1) = a(n)^2 + 2 a(n) (a(0) + ... + a(n-1)), step by step."},
        {2083, 1, 60000, narayana_zidek_capell, "a(2n) = 2 a(2n-1) and a(2n+1) = 2 a(2n) - a(n), step by step."},
        {2487, 0, nullopt, stern_diatomic,
         "Dijkstra's method: goes through the binary digits of n once, with two numbers."},
        {5230, 1, 200000, stern_sequence,
         "Each term is a sum of the ones before it, found as the difference of two running totals."},
        from_list(2987, 1, 2000, congruent_list, "The Chinese remainder theorem, step by step, for the powers of primes."),
        from_list(3318, 1, 1000000, floor_sums_list,
                  "a(n+1) - a(n) is the sum of the earlier differences at the divisors of n, step by step."),
        {.id = 4001, .offset = 1, .largest = 50000000, .compute = hofstadter_conway,
         .method = "a(n) = a(a(n-1)) + a(n-a(n-1)), step by step, with all terms kept.", .list = hofstadter_conway_list},
    };
    for (const TwoTerms &rule : TWO_TERMS) {
        auto at = [&rule](ll n, Limits &limits) { return two_terms(rule, n, limits); };
        auto next = [&rule](LastTwo &last, ll n, Limits &limits) { next_of_two(rule, last, n, limits); };
        auto compute = [at](const Num &n, Limits &limits) -> Num { return at(n.small(), limits).value; };
        sequences.push_back(with_steps<LastTwo>(
            {rule.id, 0, rule.largest, compute, string(rule.formula) + ", step by step."}, at, next, 5000, rule.largest));
    }
    for (const RecurrenceRow &row : RECURRENCES) {
        NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
        sequence.id = row.id;
        sequence.largest = row.largest;
        sequences.push_back(std::move(sequence));
    }
    return sequences;
}
