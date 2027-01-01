// Functions of the prime factors and divisors of n that are not multiplicative.

#include <numeric>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// A001065, sum of the divisors below n: https://oeis.org/A001065
static Num aliquot_sum(const Num &n, Limits &limits) { return divisor_sum(n, limits) - n; }

// A003415, arithmetic derivative: https://oeis.org/A003415
// From the product rule, n' = n times the sum of e/p over its prime powers p^e.
static Num arithmetic_derivative(const Num &n, Limits &limits) {
    Num sum = 0;
    if (n.is_zero()) return sum;
    for (auto [p, e] : factorize(n.small(), limits)) sum = sum + n / p * e;
    return sum;
}

// A006530: https://oeis.org/A006530
static Num greatest_prime_factor(const Num &n, Limits &limits) {
    return n == Num(1) ? 1 : factorize(n.small(), limits).back().prime;
}

// A020639: https://oeis.org/A020639
static Num least_prime_factor(const Num &n, Limits &limits) {
    return n == Num(1) ? 1 : factorize(n.small(), limits).front().prime;
}

// A056239, sum of k over the prime factors prime(k) of n, with repeats: https://oeis.org/A056239
static Num prime_index_sum(const Num &n, Limits &limits) {
    ll sum = 0;
    for (auto [p, e] : factorize(n.small(), limits)) sum += e * count_primes(p, limits);
    return sum;
}

// A112798, the indices of the prime factors of 2, 3, 4, ... one after the other: https://oeis.org/A112798
// The first term has n = 2. So it looks for the number m in whose factors the (n - 1)-th place falls.
static Num prime_index_table(const Num &n, Limits &limits) {
    ll place = n.small() - 1;
    ll low = 2;
    for (ll size = 1000;; size = min(size * 2, 1LL << 20)) {
        const ll high = low + size;  // this block has low, ..., high - 1
        vector<char> factors(size);
        vector<ll> rest(size);
        iota(rest.begin(), rest.end(), low);
        for (ll p : primes_up_to(isqrt(high), limits)) {
            limits.tick(1 + 3 * size / p);
            for (ll m = (low + p - 1) / p * p; m < high; m += p)
                for (ll &left = rest[m - low]; left % p == 0; left /= p) factors[m - low]++;
        }
        for (ll m = low; m < high; m++) {
            ll count = factors[m - low] + (rest[m - low] > 1);
            if (place > count) {
                place -= count;
                continue;
            }
            for (auto [p, e] : factorize(m, limits)) {
                if (place <= e) return count_primes(p, limits);
                place -= e;
            }
        }
        low = high;
    }
}

// The number of ways to write n as a product of k factors above 1, where order matters, for k = 0, 1, 2, ...
// With factors of 1 allowed there are binomial(e + k - 1, e) for each p^e, and inclusion and exclusion removes those.
static vector<Num> ordered_factorizations(ll n, Limits &limits) {
    vector<Factor> factors = factorize(n, limits);
    int most = 0;
    for (auto [p, e] : factors) most += e;
    vector<Num> with_ones(most + 1), result(most + 1);
    for (int k = 0; k <= most; k++) {
        with_ones[k] = 1;
        for (auto [p, e] : factors) with_ones[k] = with_ones[k] * (k ? Num(binomial(e + k - 1, e, limits)) : Num(0));
        for (int j = 0; j <= k; j++) {  // j of the k factors aren't forced to be 1
            Num part = with_ones[j] * binomial(k, j, limits);
            result[k] = (k - j) % 2 ? result[k] - part : result[k] + part;
        }
    }
    return result;
}

// A074206: https://oeis.org/A074206
static Num count_ordered_factorizations(const Num &n, Limits &limits) {
    Num sum = 0;
    if (n.is_zero()) return sum;
    for (const Num &count : ordered_factorizations(n.small(), limits)) sum = sum + count;
    return sum;
}

// A002033, perfect partitions of n: https://oeis.org/A002033
// MacMahon: as many as there are ordered factorizations of n + 1.
static Num perfect_partitions(const Num &n, Limits &limits) { return count_ordered_factorizations(n + 1, limits); }

// A104725, complementing systems of subsets of {0, ..., n - 1}: https://oeis.org/A104725, "Formula"
// The sum over k of the ordered factorizations into k factors times Bell(k - 1)
static Num complementing_systems(const Num &n, Limits &limits) {
    if (n < Num(2)) return n;
    vector<Num> count = ordered_factorizations(n.small(), limits);
    Num sum = 0;
    for (size_t k = 1; k < count.size(); k++) sum = sum + count[k] * bell((ll)k - 1, limits);
    return sum;
}

// A001055, ways to write n as a product of factors above 1, without order: https://oeis.org/A001055
// Like counting change, with the divisors of n as coins: ways[t] for a divisor t grows by ways[t / d] for each coin d.
// A divisor is stored at a number with one digit for each prime, its exponent. So the place of a product is the sum of
// the places. The largest result is below n, so 64 bits are enough.
static Num factorizations(const Num &n, Limits &limits) {
    vector<Factor> factors = factorize(n.small(), limits);
    vector<ll> step;  // what one more of each prime adds to the place
    ll divisors = 1;
    for (auto [p, e] : factors) {
        step.push_back(divisors);
        divisors *= e + 1;
    }
    vector<ll> ways(divisors);
    ways[0] = 1;
    for (ll coin = 1; coin < divisors; coin++) {
        vector<ll> room;  // the exponents of n / coin
        for (size_t i = 0; i < factors.size(); i++) {
            room.push_back(factors[i].exponent - coin / step[i] % (factors[i].exponent + 1));
        }
        // every divisor t of n / coin in increasing order of place, so that a coin can be used again
        auto visit = [&](auto &self, int prime, ll t) -> void {
            if (prime < 0) {
                ways[t + coin] += ways[t];
                return;
            }
            limits.tick(room[prime] + 1);
            for (ll i = 0; i <= room[prime]; i++) self(self, prime - 1, t + i * step[prime]);
        };
        visit(visit, (int)factors.size() - 1, 0);
    }
    return ways[divisors - 1];
}

// A226898, Hooley's Delta, the most divisors of n between u and e u for any u: https://oeis.org/A226898
// It is enough to start at each divisor. To compare b / a with e = 2.718... exactly, e is replaced by a convergent P / Q
// of its continued fraction 2; 1, 2, 1, 1, 4, 1, 1, 6, ... with Q > 2^63: no fraction with a smaller denominator lies
// between the two.
static Num hooley_delta(const Num &n, Limits &limits) {
    static const pair<u128, u128> E = [] {
        u128 p = 2, q = 1, p_before = 1, q_before = 0;
        for (ull i = 1; q <= (u128)1 << 63; i++) {
            u128 term = i % 3 == 2 ? (i + 1) / 3 * 2 : 1;
            tie(p, p_before) = make_pair(term * p + p_before, p);
            tie(q, q_before) = make_pair(term * q + q_before, q);
        }
        return make_pair(p, q);
    }();
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n.small(), limits)) {
        size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    sort(divisors.begin(), divisors.end());
    size_t most = 0, end = 0;
    for (size_t start = 0; start < divisors.size(); start++) {
        // b Q < P a would need more than 128 bits, so it compares the whole parts of b / a and P / Q first
        while (end < divisors.size()) {
            u128 b = divisors[end], a = divisors[start], q = E.second, p = E.first;
            if (b / a != 2 ? b / a > 2 : (b - 2 * a) * q > (p - 2 * q) * a) break;
            end++;
        }
        most = max(most, end - start);
    }
    return (ll)most;
}

// ---- one value from the primes and exponents ----

// A032742, largest divisor below n: https://oeis.org/A032742
static Num largest_proper_divisor(const Num &n, Limits &limits) { return n / least_prime_factor(n, limits); }

// A001414, sum of the prime factors with repeats: https://oeis.org/A001414
static Num prime_factor_sum(const Num &n, Limits &limits) {
    ll sum = 0;
    for (auto [p, e] : factorize(n.small(), limits)) sum += p * e;
    return sum;
}

// A008472, sum of the different prime factors: https://oeis.org/A008472
static Num distinct_prime_sum(const Num &n, Limits &limits) {
    ll sum = 0;
    for (auto [p, e] : factorize(n.small(), limits)) sum += p;
    return sum;
}

// A051903, largest exponent: https://oeis.org/A051903
static Num largest_exponent(const Num &n, Limits &limits) {
    int most = 0;
    for (auto [p, e] : factorize(n.small(), limits)) most = max(most, e);
    return most;
}

// A046523, smallest number with the same exponents: https://oeis.org/A046523
// The largest exponent goes to 2, the next one to 3, and so on.
static Num smallest_with_signature(const Num &n, Limits &limits) {
    vector<int> exponents;
    for (auto [p, e] : factorize(n.small(), limits)) exponents.push_back(e);
    sort(exponents.rbegin(), exponents.rend());
    ll result = 1, p = 1;
    for (int e : exponents) result *= power(p = next_prime(p), e);  // at most n
    return result;
}

// A051953, n - phi(n): https://oeis.org/A051953
static Num cototient(const Num &n, Limits &limits) { return n - euler_phi(n, limits); }

// A033879, 2n - sigma(n): https://oeis.org/A033879
static Num deficiency(const Num &n, Limits &limits) { return n * 2 - divisor_sum(n, limits); }

// A007955, product of the divisors: https://oeis.org/A007955
// The divisors d and n / d have the product n. If n is a square, its root has no partner.
static Num divisor_product(const Num &n, Limits &limits) {
    ll count = divisor_count(n, limits).small();
    if (count % 2) return big_pow(isqrt(n.small()), count, limits);
    return big_pow(n.to_big(), count / 2, limits);
}

// A048673, (m + 1) / 2, where m is n with the next prime in place of each of its primes: https://oeis.org/A048673
static Num half_of_shifted(const Num &n, Limits &limits) {
    Num shifted = 1;
    for (auto [p, e] : factorize(n.small(), limits))
        for (ll q = next_prime(p); e > 0; e--) shifted = shifted * q;
    return (shifted + 1) / 2;
}

// A006218, d(1) + d(2) + ... + d(n): https://oeis.org/A006218
// Dirichlet's hyperbola method: the pairs x y <= n are those with x <= r and those with y <= r, for r = floor(sqrt(n)),
// minus the r^2 that are in both.
static Num divisor_summatory(const Num &n, Limits &limits) {
    const ll m = n.small(), r = isqrt(m);
    ll sum = 0;
    for (ll x = 1; x <= r; x++) {
        sum += m / x;
        if (x % 4096 == 0) limits.tick(4096);
    }
    return Num(sum) * 2 - Num(r) * r;
}

// ---- with k for the k-th prime ----

// k for each prime factor prime(k), with repeats and in increasing order
static vector<ll> prime_indices(const Num &n, Limits &limits) {
    vector<ll> indices;
    for (auto [p, e] : factorize(n.small(), limits)) indices.insert(indices.end(), e, count_primes(p, limits));
    return indices;
}

// A061395, of the largest prime factor: https://oeis.org/A061395
static Num largest_prime_index(const Num &n, Limits &limits) {
    return n == Num(1) ? 0 : count_primes(greatest_prime_factor(n, limits).small(), limits);
}

// A055396, of the smallest prime factor: https://oeis.org/A055396
static Num smallest_prime_index(const Num &n, Limits &limits) {
    return n == Num(1) ? 0 : count_primes(least_prime_factor(n, limits).small(), limits);
}

// A048675, the sum of 2^(k - 1): https://oeis.org/A048675
static Num sum_of_powers(const Num &n, Limits &limits) {
    BigInt sum;
    for (ll k : prime_indices(n, limits)) sum += big_pow(2, k - 1, limits);
    return sum;
}

// A156552: https://oeis.org/A156552
// In binary, from the lowest digit on: a 1 for each prime factor in increasing order, and before it a 0 for each step from
// the last prime to this one, or from 2 for the first. So the j-th factor (from 0 on) has its 1 in place k - 1 + j.
static Num unary_factorization(const Num &n, Limits &limits) {
    BigInt sum;
    ll j = 0;
    for (ll k : prime_indices(n, limits)) sum += big_pow(2, k - 1 + j++, limits);
    return sum;
}

// A122111: https://oeis.org/A122111
// The indices k are a partition. Its conjugate has a part c for each i up to the largest index, where c is how many of them
// are at least i. That is the same c for every i after one index and up to the next.
static Num conjugate_partition(const Num &n, Limits &limits) {
    const vector<ll> indices = prime_indices(n, limits);
    const Primes primes = first_primes((ll)indices.size(), limits);
    BigInt product = 1;
    ll before = 0;
    for (size_t j = 0; j < indices.size(); j++) {
        product = big_mul(product, big_pow(primes[indices.size() - 1 - j], indices[j] - before, limits), limits);
        before = indices[j];
    }
    return product;
}

// A276085, the sum of the primorials p# / p over the prime factors p: https://oeis.org/A276085
static Num primorial_base_log(const Num &n, Limits &limits) {
    Num sum = 0;
    for (auto [p, e] : factorize(n.small(), limits)) {
        limits.check_digits(0.3 * (double)p - 10);  // far below its length
        sum = sum + Num(product_of(vector<ll>(primes_up_to(p - 1, limits)), limits)) * e;
    }
    return sum;
}

// ---- divisibility, for n of any size ----

// how often p divides n
static ll valuation(const Num &n, ll p, Limits &limits) {
    BigInt rest = n.to_big();
    return remove_factor(rest, p, limits);
}

// A007814: https://oeis.org/A007814
static Num valuation_2(const Num &n, Limits &limits) {
    return n.is_small() ? __builtin_ctzll(n.small()) : valuation(n, 2, limits);
}

// A007949: https://oeis.org/A007949
static Num valuation_3(const Num &n, Limits &limits) { return valuation(n, 3, limits); }

// A053669, smallest prime that doesn't divide n: https://oeis.org/A053669
static Num smallest_missing_prime(const Num &n, Limits &limits) {
    ll p = 2;
    for (; (n % p).is_zero(); p = next_prime(p)) limits.tick(n.limbs());
    return p;
}

vector<NativeSequence> factor_functions() {
    static constexpr ll WITH_PRIME_COUNT = 10000000000000;  // as for A000720
    static const string FACTOR = "Factors n with Pollard's rho, then ";
    return {
        {1065, 1, ANY_64_BIT, aliquot_sum,
         "Factors n with Pollard's rho, finds the sum of its divisors, and subtracts n."},
        {3415, 0, ANY_64_BIT, arithmetic_derivative,
         "Factors n with Pollard's rho, then adds up e n / p over its prime powers p^e."},
        {6530, 1, ANY_64_BIT, greatest_prime_factor, "Factors n with Pollard's rho, and takes the largest prime."},
        {20639, 1, ANY_64_BIT, least_prime_factor, "Factors n with Pollard's rho, and takes the smallest prime."},
        {56239, 1, 10000000000000, prime_index_sum, "Factors n, then counts the primes up to each of its prime factors."},
        {112798, 2, 30000000, prime_index_table,
         "Sieves the number of prime factors of 2, 3, 4, ... to find the place, then counts the primes up to that "
         "factor."},
        {74206, 0, ANY_64_BIT, count_ordered_factorizations,
         "Factors n, then counts the ways to share out its primes with inclusion and exclusion."},
        {2033, 0, ANY_64_BIT - 1, perfect_partitions,
         "Counts the ordered factorizations of n + 1, from its prime factors."},
        {104725, 0, ANY_64_BIT, complementing_systems,
         "Counts the ordered factorizations of n into k factors, times the Bell number k - 1, for every k."},
        {1055, 1, ANY_64_BIT, factorizations,
         "Factors n, then adds one divisor after the other as a possible factor and counts the ways."},
        {226898, 1, ANY_64_BIT, hooley_delta, "Lists the divisors of n, and moves a window from u to e u over them."},
        {32742, 1, ANY_64_BIT, largest_proper_divisor, FACTOR + "divides it by its smallest prime."},
        {1414, 1, ANY_64_BIT, prime_factor_sum, FACTOR + "adds up its primes with repeats."},
        {8472, 1, ANY_64_BIT, distinct_prime_sum, FACTOR + "adds up its different primes."},
        {51903, 1, ANY_64_BIT, largest_exponent, FACTOR + "takes the largest exponent."},
        {46523, 1, ANY_64_BIT, smallest_with_signature,
         FACTOR + "gives its exponents, from the largest on, to 2, 3, 5, ..."},
        {51953, 1, ANY_64_BIT, cototient, FACTOR + "subtracts Euler's phi(n) from n."},
        {33879, 1, ANY_64_BIT, deficiency, FACTOR + "subtracts the sum of its divisors from 2n."},
        {7955, 1, ANY_64_BIT, divisor_product, FACTOR + "raises n to half the number of its divisors."},
        {48673, 1, 1000000000000000000, half_of_shifted,
         FACTOR + "replaces each prime by the next one, adds 1 and halves the result."},
        {6218, 0, 10000000000000000, divisor_summatory,
         "Counts the pairs x y <= n with Dirichlet's hyperbola method, in sqrt(n) steps."},
        {61395, 1, WITH_PRIME_COUNT, largest_prime_index, FACTOR + "counts the primes up to its largest one."},
        {55396, 1, WITH_PRIME_COUNT, smallest_prime_index, FACTOR + "counts the primes up to its smallest one."},
        {48675, 1, WITH_PRIME_COUNT, sum_of_powers, FACTOR + "adds up 2^(k-1) for each prime factor prime(k)."},
        {156552, 1, WITH_PRIME_COUNT, unary_factorization,
         FACTOR + "adds up 2^(k-1+j) for its prime factors prime(k), where j = 0, 1, 2, ... counts them in increasing "
                  "order."},
        {122111, 1, WITH_PRIME_COUNT, conjugate_partition,
         FACTOR + "reads the indices of its primes as a partition, and takes the conjugate one."},
        {276085, 1, ANY_64_BIT, primorial_base_log,
         FACTOR + "adds up, for each prime factor, the product of all smaller primes."},
        {7814, 1, nullopt, valuation_2, "Divides n by 2 as often as possible, and counts."},
        {7949, 1, nullopt, valuation_3, "Divides n by 3 as often as possible, and counts."},
        {53669, 1, nullopt, smallest_missing_prime, "Tries to divide n by 2, 3, 5, ... until one doesn't fit."},
    };
}
