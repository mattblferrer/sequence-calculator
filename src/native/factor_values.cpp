// The family FF, divisors and factors: functions of n from its prime factors, recursions over divisors, and words. Each
// one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <bit>
#include <map>
#include <numeric>
#include <unordered_map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

static Num num_gcd(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small()) return std::gcd(a.small(), b.small());
    return big_gcd(a.to_big(), b.to_big(), limits);
}

static Num num_lcm(const Num &a, const Num &b, Limits &limits) { return a / num_gcd(a, b, limits) * b; }

static vector<ll> divisors_of(ll n, Limits &limits) {  // in increasing order
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n, limits)) {
        const size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    limits.tick((ll)divisors.size());
    sort(divisors.begin(), divisors.end());
    return divisors;
}

static ll power_mod(ll base, ll exponent, ll modulus) {
    i128 result = 1 % modulus, b = base % modulus;
    for (; exponent; exponent >>= 1, b = b * b % modulus)
        if (exponent & 1) result = result * b % modulus;
    return (ll)result;
}

// ---- gcd and lcm of n, d(n), sigma(n) and phi(n) ----

enum Function { N, TAU, SIGMA, PHI };

static Num value_of(Function f, const Num &n, Limits &limits) {
    switch (f) {
    case N: return n;
    case TAU: return divisor_count(n, limits);
    case SIGMA: return divisor_sum(n, limits);
    case PHI: return euler_phi(n, limits);
    }
    return 0;
}

struct Pair {
    int id;
    Function first, second;
    bool lcm;  // or the gcd
};

// A009191 to A009286: https://oeis.org/A009191 and so on
const vector<Pair> PAIRS{
    {9191, N, TAU, false},     {9194, N, SIGMA, false},   {9195, N, PHI, false},    {9205, TAU, SIGMA, false},
    {9213, TAU, PHI, false},   {9223, SIGMA, PHI, false}, {9230, N, TAU, true},     {9242, N, SIGMA, true},
    {9262, N, PHI, true},      {9278, TAU, SIGMA, true},  {9279, TAU, PHI, true},   {9286, SIGMA, PHI, true},
};

static NativeSequence pair_sequence(const Pair &pair) {
    auto compute = [pair](const Num &n, Limits &limits) {
        const Num x = value_of(pair.first, n, limits), y = value_of(pair.second, n, limits);
        return pair.lcm ? num_lcm(x, y, limits) : num_gcd(x, y, limits);
    };
    return {.id = pair.id, .offset = 1, .largest = ANY_64_BIT, .compute = compute,
            .method = "Factors n with Pollard's rho, gets both functions from its prime factors, and takes the gcd "
                      "or lcm."};
}

// ---- sums of negative powers of the divisors ----

// sigma_{-k}(n) = sigma_k(n) / n^k, as a fraction in lowest terms: https://oeis.org/A017665 to A017677
static Num negative_power_sum(const Num &n, int k, bool numerator, Limits &limits) {
    BigInt sum = 1, power = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        const BigInt q = big_pow(p, k, limits), top = big_pow(q, e + 1, limits);
        sum = big_mul(sum, (top - 1) / (q - 1), limits);  // 1 + p^k + ... + p^(ek)
        power = big_mul(power, big_pow(q, e, limits), limits);
    }
    const BigInt g = big_gcd(sum, power, limits);
    return numerator ? sum / g : power / g;
}

static NativeSequence negative_power_sequence(int id, int k, bool numerator) {
    auto compute = [=](const Num &n, Limits &limits) { return negative_power_sum(n, k, numerator, limits); };
    return {.id = id, .offset = 1, .largest = ANY_64_BIT, .compute = compute,
            .method = "Factors n with Pollard's rho, gets sigma_k(n) from its prime factors, and divides both it and "
                      "n^k by their gcd."};
}

// ---- other functions of the prime factors ----

// A011773, lcm((p - 1) p^(e - 1)) over the prime powers p^e of n, also for p = 2: https://oeis.org/A011773
static Num totient_lcm(const Num &n, Limits &limits) {
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) result = std::lcm(result, (p - 1) * power(p, e - 1));
    return result;
}

// A014973, n / gcd(n, (n - 1)!): https://oeis.org/A014973
// Legendre's formula gives the exponent of each prime p of n in (n - 1)!, the sum of floor((n - 1) / p^i).
static Num over_factorial(const Num &n, Limits &limits) {
    const ll m = n.small() - 1;
    ll result = 1;
    for (auto [p, e] : factorize(n.small(), limits)) {
        ll in_factorial = 0;
        for (ll q = m / p; q > 0; q /= p) in_factorial += q;
        if (in_factorial < e) result *= power(p, e - in_factorial);
    }
    return result;
}

// A014491, gcd(n, 2^n - 1), from 2^n mod n: https://oeis.org/A014491
static Num gcd_with_power(const Num &n, Limits &) {
    const ll m = n.small();
    return std::gcd(m, (power_mod(2, m, m) - 1 + m) % m);
}

// A014965, lcm(n, F(n)), from F(n) mod n: https://oeis.org/A014965
static Num lcm_with_fibonacci(const Num &n, Limits &limits) {
    const Num f = fibonacci(n, limits);
    return f / num_gcd(f % n, n, limits) * n;
}

// A008480, ordered factorizations into primes, the multinomial coefficient Omega(n)! / (e1! e2! ...):
// https://oeis.org/A008480
static Num ordered_prime_factorizations(const Num &n, Limits &limits) {
    BigInt count = 1;
    ll parts = 0;
    for (auto [p, e] : factorize(n.small(), limits))
        for (ll i = 1; i <= e; i++) count = count * ++parts / i;  // binomial(parts, i) at each step stays whole
    return count;
}

// the numbers up to n whose primes are among the given ones, in decreasing order, with each of them if "all" is true.
// For the last and smallest prime, it counts the powers that fit without going through them.
static ll products_up_to(const vector<ll> &primes, size_t i, ll product, ll n, bool all, Limits &limits) {
    const ll p = primes[i], room = n / product;
    if (i + 1 == primes.size()) {
        ll powers = 0;
        for (ll q = 1; q <= room / p; q *= p) powers++;  // p^1 to p^powers are at most room
        return powers + !all;
    }
    ll count = all ? 0 : products_up_to(primes, i + 1, product, n, all, limits);
    for (ll q = p; q <= room; q *= p) {
        limits.tick(1);
        count += products_up_to(primes, i + 1, product * q, n, all, limits);
        if (q > room / p) break;
    }
    return count;
}

static ll products_of_primes(const Num &n, bool all, Limits &limits) {
    vector<ll> primes;
    for (auto [p, e] : factorize(n.small(), limits)) primes.insert(primes.begin(), p);
    return primes.empty() ? 1 : products_up_to(primes, 0, 1, n.small(), all, limits);
}

// A008479, the numbers k <= n with the same primes as n: https://oeis.org/A008479
static Num same_primes(const Num &n, Limits &limits) { return products_of_primes(n, true, limits); }

// A010847, the numbers k <= n with a prime that doesn't divide n, so n minus those with primes of n only:
// https://oeis.org/A010847
static Num other_primes(const Num &n, Limits &limits) { return n - products_of_primes(n, false, limits); }

// A007457, the j + k = n with j and k squarefree and coprime to n: https://oeis.org/A007457
static Num squarefree_pairs(const Num &n, Limits &limits) {
    const ll m = n.small();
    vector<char> squarefree(m + 1, 1);
    for (ll p = 2; p * p <= m; p++) {
        limits.tick(1 + m / (p * p));
        for (ll q = p * p; q <= m; q += p * p) squarefree[q] = 0;
    }
    vector<char> coprime(m + 1, 1);  // to n
    for (auto [p, e] : factorize(m, limits)) {
        limits.tick(1 + m / p);
        for (ll q = p; q <= m; q += p) coprime[q] = 0;
    }
    ll count = 0;
    for (ll j = 1; j < m; j++) count += coprime[j] && squarefree[j] && squarefree[m - j];
    return count;
}

// A014454, the sum of gcd(k!, n! / k!) for 1 <= k < n: https://oeis.org/A014454
// For each prime p <= n, the gcd has the smaller of the exponents of p in k! and in n! / k!.
static Num factorial_gcd_sum(const Num &n, Limits &limits) {
    const ll m = n.small();
    const vector<ll> primes = primes_up_to(m, limits);
    vector<ll> in_n(primes.size()), in_k(primes.size());  // the exponents in n! and in k!
    for (size_t i = 0; i < primes.size(); i++)
        for (ll q = m / primes[i]; q > 0; q /= primes[i]) in_n[i] += q;
    BigInt sum = 0;
    for (ll k = 1; k < m; k++) {
        for (size_t i = 0; i < primes.size() && primes[i] <= k; i++)
            for (ll r = k; r % primes[i] == 0; r /= primes[i]) in_k[i]++;
        vector<ll> factors;
        for (size_t i = 0; i < primes.size(); i++)
            for (ll j = min(in_k[i], in_n[i] - in_k[i]); j > 0; j--) factors.push_back(primes[i]);
        sum += product_of(factors, limits);
    }
    return sum;
}

// A007896, psi_c(n): the product of 1 / (1 - k^-s)^phi(k) over all k > 1 is the sum of psi_c(n) / n^s:
// https://oeis.org/A007896
// So psi_c(n) counts the multisets of numbers k > 1 with product n, where each k comes in phi(k) colors. It multiplies
// in one factor 1 / (1 - x^k)^phi(k) after the other, for the divisors k of n only: c = phi(k) colors give
// binomial(c + j - 1, j) multisets of j times k.
static Num colored_factorizations(const Num &n, Limits &limits) {
    const vector<ll> divisors = divisors_of(n.small(), limits);  // in increasing order
    unordered_map<ll, size_t> place;
    for (size_t i = 0; i < divisors.size(); i++) place[divisors[i]] = i;
    vector<i128> count(divisors.size());
    count[0] = 1;  // for the divisor 1
    for (size_t ki = 1; ki < divisors.size(); ki++) {
        const ll k = divisors[ki], c = euler_phi(k, limits).small();
        for (size_t di = divisors.size(); di-- > ki;) {
            ll d = divisors[di];
            if (d % k) continue;
            i128 ways = 1;  // binomial(c + j - 1, j)
            for (ll j = 1; d % k == 0; j++) {
                d /= k;
                ways = ways * (c + j - 1) / j;
                limits.tick(1);
                count[di] += ways * count[place[d]];
            }
        }
    }
    return to_num(count.back());
}

// ---- recursions ----

// A007463, a(n) = the sum of lcm(a(i), a(n - 1 - i)) for 0 <= i < n: https://oeis.org/A007463
static vector<Num> lcm_convolution(ll n, Limits &limits) {
    vector<Num> a{1};
    for (ll m = 1; m <= n; m++) {
        Num sum = 0;
        for (ll i = 0; 2 * i < m - 1; i++) sum = sum + num_lcm(a[i], a[m - 1 - i], limits);  // each pair twice
        sum = sum + sum;
        if (m % 2) sum = sum + a[(m - 1) / 2];  // lcm(x, x) = x
        a.push_back(sum);
    }
    return a;
}

// A007464, the same with the gcd: https://oeis.org/A007464
static vector<Num> gcd_convolution(ll n, Limits &limits) {
    vector<ll> a{1};
    for (ll m = 1; m <= n; m++) {
        limits.tick(m);
        ll sum = 0;
        for (ll i = 0; i < m; i++) sum += std::gcd(a[i], a[m - 1 - i]);
        a.push_back(sum);
    }
    return {a.begin(), a.end()};
}

// a(1) = 1 and a(m + 1) = the sum of c(m / d) a(d) over the divisors d of m. It adds c(j) a(d) to the sum for m = dj as
// soon as a(d) is known.
static vector<Num> divisor_recursion(ll n, const vector<ll> &c, Limits &limits) {
    vector<i128> sum(n + 1), a(n + 1);
    for (ll d = 1; d <= n; d++) {
        a[d] = d == 1 ? 1 : sum[d - 1];
        limits.tick(1 + n / d);
        for (ll j = 1; d * j < n; j++) {
            i128 &s = sum[d * j];
            if (__builtin_add_overflow(s, c[j] * a[d], &s) || s > ((i128)1 << 120) || s < -((i128)1 << 120))
                throw EvalError(Failure::TooLarge, "the terms got too large");
        }
    }
    vector<Num> terms;
    for (ll d = 1; d <= n; d++) terms.push_back(to_num(a[d]));
    return terms;
}

// the values of a multiplicative function up to n, from its values at prime powers
static vector<ll> multiplicative_up_to(ll n, ll (*at)(ll p, int e), Limits &limits) {
    vector<ll> f(n + 1, 1);
    for (ll p : primes_up_to(n, limits)) {
        limits.tick(1 + n / p);
        for (ll q = p, e = 1; q <= n; q *= p, e++) {
            for (ll m = q; m <= n; m += q)
                if (m / q % p) f[m] *= at(p, (int)e);  // p^e exactly divides m
            if (q > n / p) break;
        }
    }
    return f;
}

// A007551, a(m + 1) is the Moebius transform of the Moebius transform of a, at m: https://oeis.org/A007551
// Twice the Moebius transform is the convolution with mu * mu, which is -2 at p, 1 at p^2 and 0 at higher powers.
static vector<Num> twice_moebius(ll n, Limits &limits) {
    auto at = [](ll, int e) -> ll { return e == 1 ? -2 : e == 2 ? 1 : 0; };
    return divisor_recursion(n, multiplicative_up_to(n, at, limits), limits);
}

// A007557, the same with the inverse Moebius transform: the convolution with 1 * 1, the number of divisors:
// https://oeis.org/A007557
static vector<Num> twice_inverse_moebius(ll n, Limits &limits) {
    auto at = [](ll, int e) -> ll { return e + 1; };
    return divisor_recursion(n, multiplicative_up_to(n, at, limits), limits);
}

// ---- squarefree words ----

// the fixed point of a substitution, from the first letter, as far as n letters
static vector<Num> fixed_point(ll n, const vector<vector<int>> &images, int first, Limits &limits) {
    vector<int> word{first};
    while ((ll)word.size() < n) {
        vector<int> next;
        for (int letter : word) {
            const vector<int> &image = images[letter];
            next.insert(next.end(), image.begin(), image.end());
        }
        limits.tick((ll)next.size());
        word = std::move(next);
    }
    return {word.begin(), word.begin() + n};
}

// A007413, from 1 -> 123, 2 -> 13, 3 -> 2: https://oeis.org/A007413
static vector<Num> squarefree_word(ll n, Limits &limits) {
    return fixed_point(n, {{}, {1, 2, 3}, {1, 3}, {2}}, 1, limits);
}

// A005679, from a -> abc, b -> ac, c -> b, written with a = 2, b = 1, c = 3: https://oeis.org/A005679
static vector<Num> squarefree_word_2(ll n, Limits &limits) {
    return fixed_point(n, {{}, {2, 3}, {2, 1, 3}, {1}}, 2, limits);
}

// A005678, from 1 -> 1213, 2 -> 2123, and 3 -> 2313 after a 1 or 1323 after a 2 (the comment by Irvine):
// https://oeis.org/A005678
static vector<Num> squarefree_word_3(ll n, Limits &limits) {
    vector<int> word{1};
    while ((ll)word.size() < n) {
        vector<int> next;
        for (size_t i = 0; i < word.size(); i++) {
            const int letter = word[i];
            if (letter == 1) next.insert(next.end(), {1, 2, 1, 3});
            if (letter == 2) next.insert(next.end(), {2, 1, 2, 3});
            if (letter == 3 && word[i - 1] == 1) next.insert(next.end(), {2, 3, 1, 3});
            if (letter == 3 && word[i - 1] == 2) next.insert(next.end(), {1, 3, 2, 3});
        }
        limits.tick((ll)next.size());
        word = std::move(next);
    }
    return {word.begin(), word.begin() + n};
}

// ---- linear extensions ----

// A016021, the orders of 1, ..., n in which each number comes after its proper divisors: https://oeis.org/A016021
// The numbers above n / 2 divide no other one. So it goes through the sets of numbers up to n / 2 that hold all
// divisors of each member, and keeps the number of larger ones placed so far: each of those can be any one whose
// divisors are all in the set already, and not yet placed.
static Num divisor_orders(const Num &n, Limits &limits) {
    const int m = (int)n.small(), half = m / 2;
    vector<ll> below(m + 1);  // the proper divisors of k, as a set of numbers up to n / 2
    for (int k = 2; k <= m; k++)
        for (int d = 1; d < k && d <= half; d++)
            if (k % d == 0) below[k] |= 1LL << (d - 1);
    auto free_large = [&](ll set) {  // the numbers above n / 2 with all their divisors in the set
        int count = 0;
        for (int k = half + 1; k <= m; k++) count += (below[k] & set) == below[k];
        return count;
    };
    const int large = m - half;
    auto at = [large](map<ll, vector<Num>> &ways, ll set) -> vector<Num> & {
        vector<Num> &counts = ways[set];
        if (counts.empty()) counts.resize(large + 1);
        return counts;
    };
    map<ll, vector<Num>> ways{{0, vector<Num>(large + 1)}};  // for each set, by the number of large ones placed
    ways[0][0] = 1;
    for (int placed = 0; placed < m; placed++) {
        map<ll, vector<Num>> next;
        for (auto &[set, counts] : ways) {
            const int free = free_large(set), size = popcount((unsigned long long)set);
            for (int t = 0; t <= large; t++) {
                if (counts[t].is_zero() || size + t != placed) continue;
                limits.tick(1 + half);
                if (t < free) at(next, set)[t + 1] = at(next, set)[t + 1] + counts[t] * (free - t);
                for (int k = 1; k <= half; k++) {
                    const ll bit = 1LL << (k - 1);
                    if ((set & bit) || (below[k] & set) != below[k]) continue;
                    at(next, set | bit)[t] = at(next, set | bit)[t] + counts[t];
                }
            }
        }
        ways = std::move(next);
    }
    return m == 0 ? Num(1) : ways.begin()->second[large];
}

vector<NativeSequence> factor_values() {
    vector<NativeSequence> all;
    for (const Pair &pair : PAIRS) all.push_back(pair_sequence(pair));
    for (int k = 1; k <= 7; k++) {
        all.push_back(negative_power_sequence(17663 + 2 * k, k, true));
        if (k < 7) all.push_back(negative_power_sequence(17664 + 2 * k, k, false));
    }
    const string FACTORS = "Factors n with Pollard's rho, ";
    const vector<NativeSequence> others{
        {11773, 1, ANY_64_BIT, totient_lcm, FACTORS + "and takes the lcm of (p - 1) p^(e - 1) for its prime powers."},
        {14973, 1, ANY_64_BIT, over_factorial,
         FACTORS + "and gets the exponent of each of its primes in (n - 1)! from Legendre's formula."},
        {14491, 1, ANY_64_BIT, gcd_with_power, "Computes 2^n mod n by repeated squaring, and takes the gcd with n."},
        {14965, 1, 4000000, lcm_with_fibonacci, "Computes F(n) by doubling, and divides n F(n) by gcd(n, F(n) mod n)."},
        {8480, 1, ANY_64_BIT, ordered_prime_factorizations, FACTORS + "and computes the multinomial coefficient."},
        {8479, 1, ANY_64_BIT, same_primes, FACTORS + "and counts the products of powers of its primes up to n."},
        {10847, 1, ANY_64_BIT, other_primes, FACTORS + "and counts the products of powers of its primes up to n."},
        {7457, 1, 100000000, squarefree_pairs, "Sieves the squarefree numbers up to n and those coprime to it."},
        {14454, 1, 3000, factorial_gcd_sum,
         "Keeps the exponent of each prime in k! and in n!, and multiplies the smaller ones for each k."},
        {7896, 1, 1000000000000, colored_factorizations,
         "Multiplies in the factors 1 / (1 - x^k)^phi(k) of the Dirichlet series for the divisors k of n only."},
        {16021, 0, 45, divisor_orders,
         "Goes through the sets of numbers up to n / 2 that are closed under divisors, and counts the ways to place "
         "the larger ones in between."},
    };
    all.insert(all.end(), others.begin(), others.end());
    all.push_back(from_list(7463, 0, 600, lcm_convolution, "The recursion of the definition, with big integers."));
    all.push_back(from_list(7464, 0, 12000, gcd_convolution, "The recursion of the definition."));
    all.push_back(from_list(7551, 1, 200000, twice_moebius,
                            "Adds c(j) a(d) to the sum for a(dj + 1) as soon as a(d) is known, with c = mu * mu."));
    all.push_back(from_list(7557, 1, 180000, twice_inverse_moebius,
                            "Adds d(j) a(d) to the sum for a(dj + 1) as soon as a(d) is known."));
    const string WORD = "Applies the substitution until the word is long enough.";
    all.push_back(from_list(7413, 1, 10000000, squarefree_word, WORD));
    all.push_back(from_list(5679, 1, 10000000, squarefree_word_2, WORD));
    all.push_back(from_list(5678, 1, 10000000, squarefree_word_3, WORD));
    for (NativeSequence &sequence : all)
        if (sequence.list) sequence.slow_alone = true;
    return all;
}
