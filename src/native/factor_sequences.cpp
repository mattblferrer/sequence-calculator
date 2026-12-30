// The family FF, divisors and factors: sequences with an algorithm of their own, one term at a time. Each one cites its
// entry, https://oeis.org/A..., for the definition.

#include <cmath>
#include <map>
#include <numeric>

#include "native/tools.hpp"
#include "num/big_math.hpp"

static vector<ll> divisors_of(ll n, Limits &limits) {
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n, limits)) {
        const size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    limits.tick((ll)divisors.size());
    return divisors;
}

// ---- divisors in residue classes ----

static Num divisors_in_class(const Num &n, ll modulus, ll residue, Limits &limits) {
    if (n.is_zero()) return 0;
    ll count = 0;
    for (ll d : divisors_of(n.small(), limits)) count += d % modulus == residue;
    return count;
}

// A001826, divisors 4k + 1: https://oeis.org/A001826
static Num divisors_1_mod_4(const Num &n, Limits &limits) { return divisors_in_class(n, 4, 1, limits); }
// A001842, divisors 4k + 3, with a(0) = 0: https://oeis.org/A001842
static Num divisors_3_mod_4(const Num &n, Limits &limits) { return divisors_in_class(n, 4, 3, limits); }
// A001876, A001877, A001878 and A001899, divisors 5k + 1, 5k + 2, 5k + 3 and 5k + 4, with a(0) = 0
static Num divisors_1_mod_5(const Num &n, Limits &limits) { return divisors_in_class(n, 5, 1, limits); }
static Num divisors_2_mod_5(const Num &n, Limits &limits) { return divisors_in_class(n, 5, 2, limits); }
static Num divisors_3_mod_5(const Num &n, Limits &limits) { return divisors_in_class(n, 5, 3, limits); }
static Num divisors_4_mod_5(const Num &n, Limits &limits) { return divisors_in_class(n, 5, 4, limits); }

// ---- numbers coprime to n ----

// A001783, the product of the numbers from 1 to n that are coprime to n: https://oeis.org/A001783
static Num coprime_product(const Num &n, Limits &limits) {
    vector<ll> coprime;
    for (ll k = 1; k <= n.small(); k++)
        if (gcd(k, n.small()) == 1) coprime.push_back(k);
    limits.tick(n.small());
    return product_of(coprime, limits);
}

// A002016, how many of the first n tetrahedral numbers k (k + 1) (k + 2) / 6 are coprime to n: https://oeis.org/A002016
static Num coprime_tetrahedral(const Num &n, Limits &limits) {
    const ll m = n.small();
    ll count = 0;
    for (ll k = 1; k <= m; k++) {
        const i128 tetrahedral = (i128)k * (k + 1) * (k + 2) / 6;
        count += gcd((ll)(tetrahedral % m), m) == 1;
    }
    limits.tick(m);
    return count;
}

// ---- sums up to n ----

// For f with f * 1 = g (Dirichlet convolution), the sum F(n) of f(1) to f(n) satisfies F(n) = G(n) - (the sum of F(n / d)
// for d = 2 to n), where G is the sum of g. The values n / d take only 2 sqrt(n) different values, and F is sieved up to
// about n^(2/3), so it takes about n^(2/3) steps. "small" has F(0) to F(L), and the result is F(n).
static i128 dirichlet_sum(ll n, const vector<ll> &small, i128 (*total)(ll v), Limits &limits) {
    const ll last = (ll)small.size() - 1;
    if (n <= last) return small[n];
    const ll count = n / (last + 1);  // F(n / i) is needed for i = 1 to count, beyond the sieve
    vector<i128> large(count + 1);
    for (ll i = count; i >= 1; i--) {
        const ll v = n / i;
        i128 sum = total(v);
        for (ll d = 2, next; d <= v; d = next) {
            const ll q = v / d;
            next = v / q + 1;
            sum -= (i128)(next - d) * (q <= last ? small[q] : large[i * d]);
        }
        limits.tick(2 * isqrt(v));
        large[i] = sum;
    }
    return large[1];
}

static ll sieve_bound(ll n) { return max((ll)pow((double)n, 2.0 / 3.0), isqrt(n)) + 10; }

// A002088, phi(1) + ... + phi(n): https://oeis.org/A002088
// phi * 1 is n, so G(n) = n (n + 1) / 2.
static Num totient_sum(const Num &n, Limits &limits) {
    const ll last = min(n.small(), sieve_bound(n.small()));
    vector<ll> sums(last + 1);  // phi(k), then phi(1) + ... + phi(k)
    iota(sums.begin(), sums.end(), 0LL);
    for (ll p = 2; p <= last; p++)
        if (sums[p] == p)
            for (ll m = p; m <= last; m += p) sums[m] -= sums[m] / p;
    limits.tick(4 * last);
    partial_sum(sums.begin(), sums.end(), sums.begin());
    return to_num(dirichlet_sum(n.small(), sums, [](ll v) -> i128 { return (i128)v * (v + 1) / 2; }, limits));
}

// A002321, Mertens's function mu(1) + ... + mu(n): https://oeis.org/A002321
// mu * 1 is 1 at n = 1 and 0 otherwise, so G(n) = 1.
static Num mertens(const Num &n, Limits &limits) {
    const ll last = min(n.small(), sieve_bound(n.small()));
    vector<ll> small(last + 1);
    vector<signed char> mu(last + 1, 1);
    vector<char> composite(last + 1);
    for (ll p = 2; p <= last; p++) {
        if (composite[p]) continue;
        for (ll m = p; m <= last; m += p) composite[m] = m > p, mu[m] = (signed char)-mu[m];
        for (ll m = p * p; m <= last; m += p * p) mu[m] = 0;
    }
    limits.tick(4 * last);
    for (ll k = 1; k <= last; k++) small[k] = small[k - 1] + mu[k];
    return to_num(dirichlet_sum(n.small(), small, [](ll) -> i128 { return 1; }, limits));
}

// ---- iterations ----

// A002217, how many numbers n, s(n), s(s(n)), ... there are until 0 or a fixed point, where s is the sum of the prime
// factors with repeats: https://oeis.org/A002217
// s(x) < x unless x is 4 or a prime, so it always ends.
static Num prime_sum_steps(const Num &n, Limits &limits) {
    ll x = n.small(), count = 1;
    while (true) {
        ll next = 0;
        for (auto [p, e] : factorize(x, limits)) next += p * e;
        if (next == x) return count;
        count++;
        if (next == 0) return count;
        x = next;
    }
}

// A002715: a(0) = 3, a(2k + 1) = 2 a(2k) + 1 and a(2k) = (a(2k - 1)^2 - 3) / 2: https://oeis.org/A002715
static Num coprime_recursion_1(const Num &n, Limits &limits) {
    BigInt a = 3;
    for (ll k = 1; k <= n.small(); k++) {
        if (k % 2) a = a * 2 + BigInt(1);
        else a = (big_mul(a, a, limits) - BigInt(3)) / 2;
        limits.tick(1 + (ll)a.a.size());
    }
    return a;
}

// A002716: a(0) = 3, a(1) = 5, a(2k) = a(2k - 1)^2 - 3 a(2k - 1) + 3 and a(2k + 1) = a(2k) + a(2k - 1) - 1, from the
// entry's "Formula" section (Somos): https://oeis.org/A002716
static Num coprime_recursion_2(const Num &n, Limits &limits) {
    BigInt before = 3, a = 5;  // a(k - 1) and a(k)
    if (n.is_zero()) return before;
    for (ll k = 2; k <= n.small(); k++) {
        BigInt next = k % 2 ? a + before - BigInt(1) : big_mul(a, a, limits) - a * 3 + BigInt(3);
        before = std::move(a);
        a = std::move(next);
        limits.tick(1 + (ll)a.a.size());
    }
    return a;
}

// ---- products of fractions ----

// A001901, the numerators of Wallis's products 1/1 * 2/1 * 2/3 * 4/3 * 4/5 * ...: https://oeis.org/A001901
// The k-th fraction is N(k) / D(k), with N(0) = 1, N(k) = 2 floor((k + 1) / 2) and D(k) = 2 floor(k / 2) + 1, as in the
// entry. It counts how often each prime goes into the numerators and the denominators.
static Num wallis_numerator(const Num &n, Limits &limits) {
    const ll last = n.small();
    vector<ll> smallest(last + 3);  // the smallest prime factor
    for (ll p = 2; p <= last + 2; p++)
        if (!smallest[p])
            for (ll m = p; m <= last + 2; m += p)
                if (!smallest[m]) smallest[m] = p;
    vector<ll> exponent(last + 3);
    auto add = [&](ll m, int sign) {
        for (; m > 1; m /= smallest[m]) exponent[smallest[m]] += sign;
    };
    for (ll k = 1; k <= last; k++) add(2 * ((k + 1) / 2), 1), add(2 * (k / 2) + 1, -1);
    limits.tick(10 * last);
    vector<ll> factors;
    for (ll p = 3; p <= last + 2; p++)
        for (ll i = 0; i < exponent[p]; i++) factors.push_back(p);
    limits.check_digits((double)exponent[2] * log10(2.0));
    return big_mul(big_pow(2, max(exponent[2], 0LL), limits), product_of(factors, limits), limits);
}

// The Cotesian numbers of one n, for A002176 and its relatives below.
//
// A002176 is the least common multiple of the denominators of the Cotesian numbers C(n, k): https://oeis.org/A002176
// C(n, k) is the weight of f(k) in the Newton-Cotes rule for the integral of f from 0 to n, divided by n (A100640): the
// integral of the Lagrange polynomial L_k(t) = product of (t - j) / (k - j) for j != k, from 0 to n, divided by n. With
// P(t) = (t - 0) (t - 1) ... (t - n), the product is P(t) / (t - k), and the denominator of L_k is (-1)^(n - k) k! (n - k)!.
struct CotesianNumbers {
    BigInt multiple;     // A002176
    BigInt top, bottom;  // C(n, k) = top / bottom, for the k that was asked for
};

static CotesianNumbers cotesian_numbers(ll m, ll wanted, Limits &limits) {  // for n = m
    CotesianNumbers numbers;
    vector<BigInt> p{1};  // the coefficients of P(t), lowest first
    for (ll j = 0; j <= m; j++) {
        p.insert(p.begin(), BigInt(0));
        for (size_t i = 0; i + 1 < p.size(); i++) p[i] -= p[i + 1] * j;
        limits.tick((ll)p.size() * (1 + (ll)p.back().a.size()));
    }
    BigInt lcm_all = 1;  // of 1, ..., m + 1, so each t^i integrates to n^(i + 1) lcm_all / (i + 1) over lcm_all
    for (ll i = 2; i <= m + 1; i++) lcm_all = lcm_all / big_gcd(lcm_all, i, limits) * i;
    vector<BigInt> weight(m + 1);  // n^(i + 1) lcm_all / (i + 1)
    BigInt power = m;
    for (ll i = 0; i <= m; i++, power *= m) weight[i] = power * (lcm_all / BigInt(i + 1));
    BigInt result = 1;
    for (ll k = 0; k <= m / 2; k++) {  // C(n, k) = C(n, n - k)
        vector<BigInt> q(m + 1);  // P(t) / (t - k), by synthetic division from the top
        q[m] = p[m + 1];
        for (ll i = m; i >= 1; i--) q[i - 1] = p[i] + q[i] * k;
        SumOfProducts integral;
        for (ll i = 0; i <= m; i++) integral.add(q[i], weight[i], limits);
        BigInt top = integral.value(), bottom = lcm_all * m;
        bottom = big_mul(bottom, product_range(1, k, limits), limits);
        bottom = big_mul(bottom, product_range(1, m - k, limits), limits);
        const BigInt denominator = bottom / big_gcd(top, bottom, limits);
        if (k == min(wanted, m - wanted)) numbers.top = (m - k) % 2 ? -top : top, numbers.bottom = bottom;
        result = result / big_gcd(result, denominator, limits) * denominator;
    }
    numbers.multiple = result;
    return numbers;
}

static Num cotes_denominators(const Num &n, Limits &limits) { return cotesian_numbers(n.small(), 0, limits).multiple; }

// A002177 and A002178, the numerators A002176(m) C(m, k) for k = 0 and 1, with m = n: https://oeis.org/A002177
// A002179 is for k = 2. It starts with C(1, 2) = 0 at n = 2, so there, m is n - 1: https://oeis.org/A002179
template <ll k, ll shift>
static Num cotesian_numerator(const Num &n, Limits &limits) {
    const ll m = n.small() - shift;
    if (k > m) return 0;
    const CotesianNumbers numbers = cotesian_numbers(m, k, limits);
    return big_mul(numbers.multiple, numbers.top, limits) / numbers.bottom;
}

// ---- quadratic residues ----

// the longest run of consecutive numbers in 1, ..., p - 1 that are quadratic residues mod p (or nonresidues)
static Num longest_run(const Num &n, bool residues, Limits &limits) {
    const ll p = nth_prime(n, limits).small();
    vector<char> residue(p);
    for (ll x = 1; x <= p / 2 || x == 1; x++) residue[x * x % p] = 1;
    limits.tick(2 * p);
    ll longest = 0, run = 0;
    for (ll a = 1; a < p; a++) {
        run = residue[a] == residues ? run + 1 : 0;
        longest = max(longest, run);
    }
    return longest;
}

// A002307: https://oeis.org/A002307
static Num residue_run(const Num &n, Limits &limits) { return longest_run(n, true, limits); }
// A002308: https://oeis.org/A002308
static Num nonresidue_run(const Num &n, Limits &limits) { return longest_run(n, false, limits); }

// ---- binomial coefficients ----

// A004788, how many primes divide at least one of binomial(n, 0), ..., binomial(n, n): https://oeis.org/A004788
// By Kummer's theorem, the prime p divides none of them exactly when every digit of n in base p but the first is p - 1,
// so when n + 1 = b p^m with b < p.
static Num binomial_row_primes(const Num &n, Limits &limits) {
    ll count = 0;
    for (ll p : primes_up_to(n.small(), limits)) {
        ll rest = n.small() + 1;
        while (rest % p == 0) rest /= p;
        count += rest >= p;
    }
    return count;
}

// ---- imaginary quadratic fields ----

// The field Q(sqrt(-k)) for the n-th squarefree k (A005117) has the discriminant -k if k = 3 mod 4, and -4k otherwise.
static ll field_discriminant(const Num &n, Limits &limits) {
    const ll k = compute_native(*find_native(5117), n, limits).small();
    return k % 4 == 3 ? k : 4 * k;  // its absolute value
}

// The class number of a fundamental discriminant -d < 0 is the number of reduced forms a x^2 + b xy + c y^2 with
// b^2 - 4ac = -d: |b| <= a <= c, and b >= 0 if |b| = a or a = c. Then 3 b^2 <= d. For each b >= 0, it goes through the
// divisors a of (b^2 + d) / 4. Forms with b != 0 count twice, for b and -b, unless one of the equalities holds.
static ll class_number(ll d, Limits &limits) {
    ll count = 0;
    for (ll b = d % 2; 3 * b * b <= d; b += 2) {
        const ll m = (b * b + d) / 4;
        for (ll a : divisors_of(m, limits)) {
            if (a < max(b, 1LL) || a * a > m) continue;
            count += b == 0 || a == b || a * a == m ? 1 : 2;
        }
    }
    return count;
}

// 2^(t - 1), where t is the number of primes that divide the discriminant (Gauss)
static ll genus_count(ll d, Limits &limits) { return 1LL << (factorize(d, limits).size() - 1); }

// A000924: https://oeis.org/A000924
static Num imaginary_class_number(const Num &n, Limits &limits) {
    return class_number(field_discriminant(n, limits), limits);
}

// A003639, classes per genus, the class number divided by the number of genera: https://oeis.org/A003639
static Num classes_per_genus(const Num &n, Limits &limits) {
    const ll d = field_discriminant(n, limits);
    return class_number(d, limits) / genus_count(d, limits);
}

// A003643, the number of genera: https://oeis.org/A003643
static Num genera(const Num &n, Limits &limits) { return genus_count(field_discriminant(n, limits), limits); }

// A006643, the class number of discriminant -4k for the n-th squarefree k = 1 or 2 mod 4 (A089269):
// https://oeis.org/A006643
// About 4 / pi^2 of all numbers are such k, so it sieves the squares up to 3n, or further if that wasn't enough.
static Num class_number_4k(const Num &n, Limits &limits) {
    for (ll bound = 3 * n.small() + 100;; bound *= 2) {
        vector<char> squarefree(bound + 1, 1);
        for (ll p = 2; p * p <= bound; p++) {
            limits.tick(1 + bound / (p * p));
            for (ll q = p * p; q <= bound; q += p * p) squarefree[q] = 0;
        }
        ll count = 0;
        for (ll k = 1; k <= bound; k++)
            if (squarefree[k] && (k % 4 == 1 || k % 4 == 2) && ++count == n.small()) return class_number(4 * k, limits);
    }
}

// ---- coprime chains ----

// A003139, coprime chains with largest member n: sets of numbers > 1 such that each prime up to the largest one divides
// exactly one of them (Entringer): https://oeis.org/A003139
//
// So the numbers are pairwise coprime, and those other than n are coprime to n. Call the primes p with p^2 <= n - 1 that
// don't divide n small, and the other primes below n that don't divide n large. Each number contains at most one large
// prime p, and then it is p k with k <= (n - 1) / p < p, so k has only small primes. It goes through the large primes and
// keeps, for each set of small primes that is still free, the number of ways so far. In the end, the small primes left
// are split into groups, each with as many choices as there are numbers below n that have exactly those primes.
static Num coprime_chains(const Num &n, Limits &limits) {
    const ll m = n.small();
    if (m == 1) return 1;  // the empty chain, as in the entry
    vector<ll> small, large;
    for (ll p : primes_up_to(m - 1, limits)) {
        if (m % p == 0) continue;
        (p * p <= m - 1 ? small : large).push_back(p);
    }
    const size_t full = (size_t{1} << small.size()) - 1;
    // the set of small primes of each number up to n - 1 that has only small primes, or -1
    auto small_primes_of = [&](ll x) -> ll {
        ll set = 0;
        for (size_t i = 0; i < small.size() && x > 1; i++)
            if (x % small[i] == 0) {
                set |= 1LL << i;
                while (x % small[i] == 0) x /= small[i];
            }
        return x == 1 ? set : -1;
    };
    vector<ll> set_of(m);
    for (ll x = 1; x < m; x++) set_of[x] = small_primes_of(x);
    limits.tick(m * (1 + (ll)small.size()));

    vector<Num> ways(full + 1);
    ways[full] = 1;
    for (ll p : large) {
        vector<pair<ll, ll>> choices;  // a set of small primes, and how many k have exactly these
        for (ll k = 1; k <= (m - 1) / p; k++) {
            if (set_of[k] < 0) continue;
            auto found = find_if(choices.begin(), choices.end(), [&](auto c) { return c.first == set_of[k]; });
            if (found == choices.end()) choices.push_back({set_of[k], 1});
            else found->second++;
        }
        vector<Num> next(full + 1);
        for (size_t free = 0; free <= full; free++) {
            if (ways[free].is_zero()) continue;
            for (auto [set, count] : choices)
                if ((free & set) == (size_t)set) next[free & ~set] = next[free & ~set] + ways[free] * count;
        }
        limits.tick((ll)(full + 1) * (ll)choices.size());
        ways = std::move(next);
    }
    // groups[s] = the numbers from 2 to n - 1 with exactly the small primes s; split[s] = the ways to cover s with them
    vector<ll> groups(full + 1);
    for (ll x = 2; x < m; x++)
        if (set_of[x] > 0) groups[set_of[x]]++;
    vector<Num> split(full + 1);
    split[0] = 1;
    for (size_t s = 1; s <= full; s++) {
        const size_t lowest = s & (~s + 1);  // the group with the lowest prime of s
        for (size_t group = s; group; group = (group - 1) & s)
            if ((group & lowest) && groups[group]) split[s] = split[s] + split[s & ~group] * groups[group];
        limits.tick(1 + (ll)small.size());
    }
    Num total = 0;
    for (size_t free = 0; free <= full; free++)
        if (!ways[free].is_zero()) total = total + ways[free] * split[free];
    return total;
}

// A003140, the same with largest member prime(n): https://oeis.org/A003140
static Num prime_coprime_chains(const Num &n, Limits &limits) { return coprime_chains(nth_prime(n, limits), limits); }

// ---- real quadratic fields ----

// A003649, the class number of Q(sqrt f) for the n-th squarefree f (A005117), from n = 2 on: https://oeis.org/A003649
//
// The discriminant D is f if f = 1 mod 4 and 4f otherwise. The forms a x^2 + b xy + c y^2 with b^2 - 4ac = D that are
// reduced, 0 < b < sqrt(D) and sqrt(D) - b < 2|a| < sqrt(D) + b, fall into cycles under the step from (a, b, c) to
// (c, b', a') with b' = -b mod 2|c| and sqrt(D) - 2|c| < b' < sqrt(D). The cycles are the classes in the narrow sense
// (Gauss; Buchmann and Vollmer, Binary Quadratic Forms, 2007). Their number is the class number if the fundamental unit
// has norm -1, which is when (-1, b, c) is in the cycle of (1, b, c), and twice the class number otherwise. As sqrt(D)
// isn't whole, x < sqrt(D) is the same as x <= s for whole x, with s = floor(sqrt(D)).
static Num real_class_number(const Num &n, Limits &limits) {
    const ll f = compute_native(*find_native(5117), n, limits).small(), d = f % 4 == 1 ? f : 4 * f, s = isqrt(d);
    map<pair<ll, ll>, bool> seen;  // the reduced forms (a, b), and whether they are in a cycle that was counted
    for (ll b = 2 - d % 2; b <= s; b += 2) {
        const ll ac = (b * b - d) / 4;  // below 0
        for (ll a : divisors_of(-ac, limits))
            if (s < b + 2 * a && 2 * a <= s + b)  // sqrt(D) - b < 2a < sqrt(D) + b
                seen[{a, b}] = false, seen[{-a, b}] = false;
    }
    limits.tick(10 * (ll)seen.size());
    ll cycles = 0;
    bool minus_one = false;  // is (-1, b, c) in the cycle of (1, b, c)?
    for (auto &[form, counted] : seen) {
        if (counted) continue;
        cycles++;
        bool one = false, minus = false;
        for (auto [a, b] = form;;) {
            seen[{a, b}] = true;
            one |= a == 1, minus |= a == -1;
            const ll c = (b * b - d) / (4 * a), m = 2 * llabs(c), next = s - ((s + b) % m + m) % m;
            a = c, b = next;
            limits.tick(20);
            if (pair{a, b} == form) break;
        }
        if (one) minus_one = minus;
    }
    return minus_one ? cycles : cycles / 2;
}

// ---- tournaments ----

// The number of tournaments on n nodes up to isomorphism, A000568, by Davis's formula (Proc. AMS 4 (1953)): the sum over
// the partitions of n into odd parts, with m_k parts k, of 2^t / z, where z is the product of k^m_k m_k!, and t is the
// sum of (k - 1) / 2 over the parts plus the sum of gcd(k, l) over the pairs of parts. n! / z is a whole number.
static BigInt tournaments(ll n, Limits &limits) {
    const BigInt all = product_range(1, n, limits);
    vector<BigInt> twos{1};  // 2^t
    for (ll t = 1; t <= n * (n - 1) / 2; t++) twos.push_back(twos.back() * 2);
    SumOfProducts sum;
    vector<ll> parts;
    auto visit = [&](auto &self, ll left, ll most, ll t) -> void {
        if (left == 0) {
            BigInt z = 1;
            for (size_t i = 0; i < parts.size();) {
                size_t j = i;
                while (j < parts.size() && parts[j] == parts[i]) j++;
                z = z * big_pow(parts[i], (ll)(j - i), limits) * product_range(1, (ll)(j - i), limits);
                i = j;
            }
            sum.add(twos[t], all / z, limits);
            limits.tick(10 + (ll)twos[t].a.size());
            return;
        }
        for (ll k = min(most, left - (left % 2 == 0)); k >= 1; k -= 2) {
            ll more = (k - 1) / 2;
            for (ll l : parts) more += gcd(k, l);
            parts.push_back(k);
            self(self, left - k, k, t + more);
            parts.pop_back();
        }
    };
    visit(visit, n, n, 0);
    return sum.value() / all;
}

// A002638, prime tournaments that aren't transitive, minus mu(n): https://oeis.org/A002638
// From the entry's "Formula" section (Irvine): a(1) = -1, and a(n) = T(n) - the sum of a(d) T(n / d) over the divisors d
// of n other than 1 and n, where T is A000568.
static Num prime_tournaments(const Num &n, Limits &limits) {
    const ll m = n.small();
    map<ll, BigInt> a;
    for (ll d : divisors_of(m, limits)) {  // increasing, so each needs only those before it
        if (d == 1) {
            a[1] = -1;
            continue;
        }
        BigInt value = tournaments(d, limits);
        for (ll e : divisors_of(d, limits))
            if (e != 1 && e != d) value -= a[e] * tournaments(d / e, limits);
        a[d] = value;
    }
    return a[m];
}

vector<NativeSequence> factor_sequences() {
    vector<NativeSequence> all{
        {1826, 1, ANY_64_BIT, divisors_1_mod_4, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1842, 0, ANY_64_BIT, divisors_3_mod_4, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1876, 0, ANY_64_BIT, divisors_1_mod_5, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1877, 0, ANY_64_BIT, divisors_2_mod_5, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1878, 0, ANY_64_BIT, divisors_3_mod_5, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1899, 0, ANY_64_BIT, divisors_4_mod_5, "Factors n with Pollard's rho, lists the divisors, and counts."},
        {1783, 1, 200000, coprime_product, "Multiplies the numbers coprime to n in halves of similar size."},
        {2016, 1, 30000000, coprime_tetrahedral, "Goes through the tetrahedral numbers and takes the gcd of each with n."},
        {2088, 0, 10000000000, totient_sum,
         "Sieves phi up to n^(2/3), and gets the rest from n (n + 1) / 2 = the sum of S(n / d) over all d >= 1."},
        {2321, 1, 10000000000, mertens,
         "Sieves the Moebius function up to n^(2/3), and gets the rest from 1 = the sum of M(n / d) over all d >= 1."},
        {2217, 1, ANY_64_BIT, prime_sum_steps, "Factors each number with Pollard's rho and adds up its prime factors."},
        {2715, 0, 40, coprime_recursion_1, "The recursion of the definition, with big integers."},
        {2716, 0, 40, coprime_recursion_2, "The recursion of the definition, with big integers."},
        {1901, 0, 1500000, wallis_numerator,
         "Counts how often each prime goes into the numerators and the denominators, and multiplies what is left."},
        {2176, 1, 600, cotes_denominators,
         "Integrates the Lagrange polynomials of the Newton-Cotes rule exactly, with big integers."},
        {2177, 1, 600, cotesian_numerator<0, 0>,
         "Integrates the Lagrange polynomials of the Newton-Cotes rule exactly, with big integers."},
        {2178, 1, 600, cotesian_numerator<1, 0>,
         "Integrates the Lagrange polynomials of the Newton-Cotes rule exactly, with big integers."},
        {2179, 2, 600, cotesian_numerator<2, 1>,
         "Integrates the Lagrange polynomials of the Newton-Cotes rule exactly, with big integers."},
        {2307, 1, 1000000, residue_run, "Marks the squares mod p, then finds the longest run."},
        {2308, 1, 1000000, nonresidue_run, "Marks the squares mod p, then finds the longest run."},
        {4788, 0, 100000000, binomial_row_primes,
         "Kummer's theorem: p divides none of the binomials when n + 1 = b p^m with b < p."},
        {924, 1, 100000000, imaginary_class_number, "Counts the reduced quadratic forms of the discriminant."},
        {3639, 1, 100000000, classes_per_genus,
         "Counts the reduced quadratic forms, and divides by 2^(t - 1) for the t primes of the discriminant."},
        {3643, 1, 100000000000000, genera, "2^(t - 1) for the t primes of the discriminant, from Gauss's genus theory."},
        {6643, 1, 10000000, class_number_4k,
         "Sieves the squarefree numbers, and counts the reduced quadratic forms of the discriminant."},
        {3139, 1, 3000, coprime_chains,
         "Goes through the primes above sqrt(n), keeping the number of ways for each set of smaller primes still free."},
        {3140, 1, 430, prime_coprime_chains,
         "Goes through the primes above sqrt(p), keeping the number of ways for each set of smaller primes still free."},
        {3649, 2, 100000000000, real_class_number,
         "Lists the reduced quadratic forms of the discriminant, and counts their cycles."},
        {2638, 1, 100, prime_tournaments,
         "Counts tournaments with Davis's formula, a sum over the partitions of n into odd parts."},
    };
    for (NativeSequence &sequence : all)  // a recursion or formula from the entry's "Formula" section
        if (sequence.id == 2716 || sequence.id == 2638) sequence.from_oeis = true;
    return all;
}
