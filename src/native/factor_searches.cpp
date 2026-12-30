// The family FF, divisors and factors: sets of numbers, found by going through all numbers or by listing them, and record
// holders. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>
#include <queue>

#include "native/tools.hpp"
#include "num/big_math.hpp"

static ll power_mod(ll base, ll exponent, ll modulus) {
    i128 result = 1, b = base % modulus;
    for (; exponent; exponent >>= 1, b = b * b % modulus)
        if (exponent & 1) result = result * b % modulus;
    return (ll)result;
}

// ---- by going through all numbers ----

// A new in_block for nth_by_sweep and list_by_sweep, which may keep what it needs from one block to the next.
using Blocks = function<vector<char>(ll low, ll high)>;
using MakeBlocks = Blocks (*)(Limits &limits);

// a sequence of the numbers from "first" on that in_block marks, one at a time or all at once
static NativeSequence by_sweep(int id, ll largest, ll first, MakeBlocks blocks, const string &method) {
    auto one = [=](const Num &n, Limits &limits) -> Num { return nth_by_sweep(n.small(), first, blocks(limits), limits); };
    auto all = [=](ll n, Limits &limits) { return list_by_sweep(n, first, blocks(limits), limits); };
    return {.id = id, .offset = 1, .largest = largest, .compute = one, .method = method, .list = all};
}

// from_list, for a list where each term alone takes as long as all up to it
static NativeSequence listed(int id, ll offset, ll largest, ComputeAll list, const string &method) {
    NativeSequence sequence = from_list(id, offset, largest, std::move(list), method);
    sequence.slow_alone = true;
    return sequence;
}

// A000028, numbers whose exponents together have an odd number of ones in binary: https://oeis.org/A000028
static Blocks odd_exponent_bits(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<char> marks(high - low);
        factor_block(low, high, [&](ll i, ll, int e) { marks[i] ^= popcount((unsigned)e) & 1; }, limits);
        return marks;
    };
}

// A003624, Duffinian numbers: composite numbers k coprime to sigma(k): https://oeis.org/A003624
static Blocks duffinian(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<ll> sigma(high - low, 1), parts(high - low);
        factor_block(low, high, [&](ll i, ll p, int e) {
            ll sum = 1, q = 1;
            for (int j = 0; j < e; j++) sum += q *= p;
            sigma[i] *= sum;
            parts[i] += e;
        }, limits);
        vector<char> marks(high - low);
        for (ll i = 0; i < high - low; i++) marks[i] = parts[i] > 1 && gcd(low + i, sigma[i]) == 1;
        return marks;
    };
}

// A003658, 1 and the fundamental discriminants above 0: the squarefree k = 1 mod 4, and 4k for the squarefree k = 2 or 3
// mod 4: https://oeis.org/A003658
static Blocks real_fundamental_discriminant(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<char> squarefree(high - low, 1);  // of k, or of k / 4 if 4 divides k
        factor_block(low, high, [&](ll i, ll p, int e) {
            if (e >= 2 + 2 * (p == 2) || (p == 2 && e == 1)) squarefree[i] = 0;
        }, limits);
        vector<char> marks(high - low);
        for (ll i = 0; i < high - low; i++) {
            const ll k = low + i;
            marks[i] = squarefree[i] && (k % 4 == 1 || (k % 4 == 0 && k / 4 % 4 >= 2));
        }
        return marks;
    };
}

// A005236, barriers for omega: numbers n with m + omega(m) <= n for all m < n: https://oeis.org/A005236
// The blocks come in order, so it keeps the largest m + omega(m) so far.
static Blocks omega_barrier(Limits &limits) {
    return [&limits, reach = 1LL](ll low, ll high) mutable {  // reach starts with 1 + omega(1)
        vector<ll> omega(high - low);
        factor_block(low, high, [&](ll i, ll, int) { omega[i]++; }, limits);
        vector<char> marks(high - low);
        for (ll i = 0; i < high - low; i++) {
            marks[i] = reach <= low + i;
            reach = max(reach, low + i + omega[i]);
        }
        return marks;
    };
}

// ---- k^2 + 1 ----

// Størmer: k is "reducible" if the largest prime factor of k^2 + 1 is below 2k. Otherwise k^2 + 1 has exactly one prime
// factor q >= 2k, because q^2 > k^2 + 1, and it is primitive: it divides no m^2 + 1 with m < k, because the two roots of
// -1 mod q are k and q - k > k. A prime p < 2k divides k^2 + 1 exactly when k = r or -r mod p, for a square root r of -1.
// Then k^2 + 1 with all primes p < 2k divided out is 1 or that q. The roots are kept from one block to the next.
class Stormer {
public:
    explicit Stormer(Limits &limits): limits(limits) {}

    // for each k in [low, high), the primitive prime factor of k^2 + 1, or 1; high <= 3e9
    vector<ll> primitive_factors(ll low, ll high) {
        const ll most = 2 * high;
        if (most > known) add_roots(most);
        vector<ll> rest(high - low);
        for (ll k = low; k < high; k++) rest[k - low] = k * k + 1;
        for (auto [p, r] : roots) {
            limits.tick(1 + 2 * (high - low) / p);
            for (ll root : {r, p - r}) {
                const ll start = max(low, p / 2 + 1);  // p < 2k
                for (ll k = start + ((root - start) % p + p) % p; k < high; k += p)
                    while (rest[k - low] % p == 0) rest[k - low] /= p;
                if (p == 2) break;  // 1 is the only root
            }
        }
        return rest;
    }

private:
    Limits &limits;
    vector<pair<ll, ll>> roots;  // p and a root r of -1 mod p, for p = 2 and the primes 4k + 1 up to "known"
    ll known = 0;

    void add_roots(ll most) {
        for (ll p : primes_between(known + 1, most, limits)) {
            if (p == 2) roots.push_back({2, 1});
            if (p % 4 != 1) continue;
            for (ll c = 2;; c++)  // c^((p - 1) / 4) for a nonresidue c is a root
                if (jacobi(c, p) == -1) {
                    roots.push_back({p, power_mod(c, (p - 1) / 4, p)});
                    break;
                }
            limits.tick(60);
        }
        known = most;
    }
};

// A002312, the k whose k^2 + 1 has no prime factor >= 2k: https://oeis.org/A002312
static vector<Num> stormer_reducible(ll n, Limits &limits) {
    Stormer stormer(limits);
    vector<Num> found;
    for (ll low = 1, size = 1024; (ll)found.size() < n; low += size, size = min(2 * size, 1LL << 20))
        for (ll k = low; ll q : stormer.primitive_factors(low, low + size)) {
            if (q == 1 && (ll)found.size() < n) found.push_back(k);
            k++;
        }
    return found;
}

// A005529, the primitive prime factors of k^2 + 1, k = 1, 2, 3, ...: https://oeis.org/A005529
static vector<Num> primitive_factors_of_squares(ll n, Limits &limits) {
    Stormer stormer(limits);
    vector<Num> found;
    for (ll low = 1, size = 1024; (ll)found.size() < n; low += size, size = min(2 * size, 1LL << 20))
        for (ll q : stormer.primitive_factors(low, low + size))
            if (q > 1 && (ll)found.size() < n) found.push_back(q);
    return found;
}

// ---- primes ----

// A001914, 2 and the primes p for which 10 is a quadratic residue and 1/p has the period (p - 1) / 2:
// https://oeis.org/A001914
// So 10 has the order (p - 1) / 2 mod p. The entry starts with 2; 3 and 5 aren't in it.
static Blocks half_period_primes(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<char> marks(high - low);
        for (ll p : primes_between(low, high - 1, limits)) {
            if (p < 7) {  // 2 is in it, 3 and 5 aren't
                marks[p - low] = p == 2;
                continue;
            }
            const ll half = (p - 1) / 2;
            bool order = power_mod(10, half, p) == 1;
            for (auto [q, e] : factorize(half, limits))
                if (order && power_mod(10, half / q, p) == 1) order = false;
            marks[p - low] = order;
            limits.tick(100);
        }
        return marks;
    };
}

// ---- values of functions ----

// All values phi(m) <= bound, from the products of p^(e - 1) (p - 1) over distinct primes p.
static vector<char> totient_values(ll bound, Limits &limits) {
    vector<char> seen(bound + 1);
    const vector<ll> primes = primes_up_to(bound + 1, limits);
    auto visit = [&](auto &self, size_t first, ll value) -> void {
        seen[value] = 1;
        limits.tick(1);
        for (size_t i = first; i < primes.size() && value <= bound / (primes[i] - 1); i++)
            for (ll v = value * (primes[i] - 1); ; v *= primes[i]) {
                self(self, i + 1, v);
                if (v > bound / primes[i]) break;
            }
    };
    visit(visit, 0, 1);
    return seen;
}

// the first n numbers k >= first with keep(seen, k), for the values "seen" up to a bound that grows
static vector<Num> first_values(ll n, ll first, vector<char> (*values)(ll, Limits &),
                                bool (*keep)(const vector<char> &, ll), Limits &limits) {
    for (ll bound = 1000;; bound *= 2) {
        const vector<char> seen = values(bound, limits);
        vector<Num> found;
        for (ll k = first; k <= bound && (ll)found.size() < n; k++)
            if (keep(seen, k)) found.push_back(k);
        if ((ll)found.size() == n) return found;
    }
}

static bool is_seen(const vector<char> &seen, ll k) { return seen[k]; }
static bool even_unseen(const vector<char> &seen, ll k) { return k % 2 == 0 && !seen[k]; }

// A002202, the values of phi: https://oeis.org/A002202
static vector<Num> totients(ll n, Limits &limits) { return first_values(n, 1, totient_values, is_seen, limits); }

// A002180, the values of phi(m) / 2, from n = 2 on: https://oeis.org/A002180
static vector<Num> half_totients(ll n, Limits &limits) {
    vector<Num> found = first_values(n, 1, totient_values, is_seen, limits);  // A002202(1), ..., A002202(n)
    found.erase(found.begin());
    for (Num &value : found) value = value / 2;
    return found;
}

// A005277, nontotients, the even numbers that aren't values of phi: https://oeis.org/A005277
static vector<Num> nontotients(ll n, Limits &limits) { return first_values(n, 2, totient_values, even_unseen, limits); }

// All values sigma(m) <= bound: m < sigma(m), so it sieves sigma up to the bound.
static vector<char> divisor_sum_values(ll bound, Limits &limits) {
    vector<ll> sigma(bound + 1);
    for (ll d = 1; d <= bound; d++) {
        limits.tick(1 + bound / d);
        for (ll m = d; m <= bound; m += d) sigma[m] += d;
    }
    vector<char> seen(bound + 1);
    for (ll m = 1; m <= bound; m++)
        if (sigma[m] <= bound) seen[sigma[m]] = 1;
    return seen;
}

// A002191, the values of sigma: https://oeis.org/A002191
static vector<Num> divisor_sums(ll n, Limits &limits) { return first_values(n, 1, divisor_sum_values, is_seen, limits); }

// All values m - phi(m) <= bound. 0 is m = 1, and 1 is the primes. A composite m = p y, with p its least prime factor and
// y >= p, has more than y numbers up to m that aren't coprime to it, the multiples of p. So m - phi(m) >= y, and y <= bound.
// With y prime, m - phi(m) = p + y - 1 (or p if y = p); otherwise y >= p^2.
static vector<char> cototient_values(ll bound, Limits &limits) {
    vector<char> seen(bound + 1);
    seen[0] = seen[1] = 1;
    vector<ll> phi(bound + 1), least(bound + 1);
    iota(phi.begin(), phi.end(), 0LL);
    for (ll p = 2; p <= bound; p++)
        if (!least[p])
            for (ll m = p; m <= bound; m += p) {
                if (!least[m]) least[m] = p;
                phi[m] -= phi[m] / p;
            }
    const vector<ll> primes = primes_up_to(bound, limits);
    auto mark = [&](ll p, ll y) {
        const ll value = p * y - (y % p ? (p - 1) * phi[y] : p * phi[y]);
        if (value <= bound) seen[value] = 1;
    };
    for (size_t i = 0; i < primes.size(); i++) {
        const ll p = primes[i];
        mark(p, p);
        for (size_t j = i + 1; j < primes.size() && p + primes[j] - 1 <= bound; j++) mark(p, primes[j]);
        limits.tick((ll)(primes.size() - i));
        if (p > bound / p) continue;
        for (ll y = p * p; y <= bound; y++)
            if (least[y] >= p && least[y] != y) mark(p, y);
        limits.tick(bound);
    }
    return seen;
}

// A005278, noncototients: https://oeis.org/A005278
static vector<Num> noncototients(ll n, Limits &limits) {
    return first_values(n, 2, cototient_values, [](const vector<char> &seen, ll k) { return !seen[k]; }, limits);
}

// ---- values of the reduced totient lambda (Carmichael) ----

// lambda(m) is the least common multiple of lambda(p^e) over the prime powers of m: p^(e - 1) (p - 1) for odd p, and 1, 2,
// 2^(e - 2) for 2, 4, 2^e (e >= 3). So v is a value exactly when the lambda(p^e) that divide v have the least common
// multiple v. Those cover all of the power of 2 in v, with 2^(a + 2). An odd prime power q^b of v is covered if q^b
// divides some divisor d of v with d + 1 prime, or if q - 1 divides v, with q^(b + 1).
static bool is_lambda_value(ll v, const vector<Factor> &factors, const function<bool(ll)> &prime) {
    if (v == 1) return true;
    if (v % 2) return false;
    vector<ll> divisors{1};
    for (auto [p, e] : factors) {
        const size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    for (auto [q, b] : factors) {
        if (q == 2 || v % (q - 1) == 0) continue;
        const ll part = power(q, b);
        if (none_of(divisors.begin(), divisors.end(), [&](ll d) { return d % part == 0 && prime(d + 1); })) return false;
    }
    return true;
}

static vector<ll> sorted_divisors(ll n, Limits &limits) {
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n, limits)) {
        const size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    sort(divisors.begin(), divisors.end());
    limits.tick(3 * (ll)divisors.size());
    return divisors;
}

// A002174, the values of lambda: https://oeis.org/A002174
static Blocks lambda_values(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<int> least(high + 1);  // the least prime factor, up to high, for d + 1 <= v + 1
        for (ll p = 2; p <= high; p++)
            if (!least[p])
                for (ll m = p; m <= high; m += p)
                    if (!least[m]) least[m] = (int)p;
        limits.tick(3 * high);
        auto prime = [&](ll x) { return x >= 2 && least[x] == x; };
        vector<char> marks(high - low);
        for (ll v = low; v < high; v++) {
            if (v > 1 && v % 2) continue;
            vector<Factor> factors;
            for (ll rest = v; rest > 1;) {
                const int p = least[rest];
                int e = 0;
                for (; rest % p == 0; e++) rest /= p;
                factors.push_back({p, e});
            }
            marks[v - low] = is_lambda_value(v, factors, prime);
            limits.tick(10 * (1 + (ll)factors.size()));
        }
        return marks;
    };
}

// A002396, the least m with lambda(m) = A002174(n): https://oeis.org/A002396
// It chooses for each prime at most one power p^e whose lambda divides v. Each choice covers some of the prime powers of
// v, and together they must cover all. For each set of prime powers of v, it keeps the least product that covers it.
static Num least_with_lambda_value(ll v, Limits &limits) {
    const vector<Factor> parts = factorize(v, limits);
    const size_t all = (size_t{1} << parts.size()) - 1;
    auto covers = [&](ll value) {  // the set of prime powers of v that divide value
        size_t set = 0;
        for (size_t i = 0; i < parts.size(); i++)
            if (value % power(parts[i].prime, parts[i].exponent) == 0) set |= size_t{1} << i;
        return set;
    };
    constexpr i128 NONE = -1, MOST = (i128)1 << 120;
    vector<i128> least(all + 1, NONE);
    least[0] = 1;
    auto choose = [&](const vector<pair<ll, ll>> &options) {  // the powers p^e of one prime, and their lambda
        vector<i128> next = least;
        for (size_t set = 0; set <= all; set++) {
            if (least[set] == NONE) continue;
            for (auto [p_e, lambda] : options) {
                const size_t to = set | covers(lambda);
                if (least[set] > MOST / p_e) continue;
                const i128 product = least[set] * p_e;
                if (next[to] == NONE || product < next[to]) next[to] = product;
            }
        }
        least = std::move(next);
        limits.tick((ll)(all + 1) * (ll)options.size());
    };
    vector<pair<ll, ll>> twos{{4, 2}};  // 2 has lambda 1 and never helps
    for (ll e = 3, lambda = 2; v % lambda == 0 && e < 62; e++, lambda *= 2) twos.push_back({1LL << e, lambda});
    choose(twos);
    for (ll d : sorted_divisors(v, limits)) {
        const ll p = d + 1;
        if (p < 3 || !is_prime(p)) continue;
        vector<pair<ll, ll>> options;
        for (ll p_e = p, lambda = d; v % lambda == 0; p_e *= p, lambda *= p) {
            options.push_back({p_e, lambda});
            if (p_e > LLONG_MAX / p) break;
        }
        choose(options);
    }
    if (least[all] == NONE) throw EvalError(Failure::TooLarge, "the least m is beyond 2^120");
    return to_num(least[all]);
}

static Num least_with_lambda(const Num &n, Limits &limits) {
    return least_with_lambda_value(nth_by_sweep(n.small(), 1, lambda_values(limits), limits), limits);
}

static vector<Num> all_least_with_lambda(ll n, Limits &limits) {
    vector<Num> found = list_by_sweep(n, 1, lambda_values(limits), limits);
    for (Num &value : found) value = least_with_lambda_value(value.small(), limits);
    return found;
}

// ---- other sets ----

// A002473, 7-smooth numbers 2^a 3^b 5^c 7^d: https://oeis.org/A002473
// There are 80,421 of them below 2^63. It lists them all and sorts them.
static vector<Num> smooth_7(ll n, Limits &limits) {
    vector<ll> found;
    for (ll a = 1;; a *= 2) {
        for (ll b = a;; b *= 3) {
            for (ll c = b;; c *= 5) {
                for (ll d = c;; d *= 7) {
                    found.push_back(d);
                    if (d > LLONG_MAX / 7) break;
                }
                if (c > LLONG_MAX / 5) break;
            }
            if (b > LLONG_MAX / 3) break;
        }
        if (a > LLONG_MAX / 2) break;
    }
    limits.tick(20 * (ll)found.size());
    sort(found.begin(), found.end());
    return vector<Num>(found.begin(), found.begin() + n);
}

// A001598, how many of the first n perfect powers b(1), ..., b(n) (A001597) are coprime to b(n): https://oeis.org/A001598
static Num coprime_perfect_powers(const Num &n, Limits &limits) {
    const ll count = n.small();
    for (ll bound = 4 * count * count + 100;; bound *= 4) {
        vector<ll> powers{1};
        for (ll base = 2; base * base <= bound; base++)
            for (ll x = base * base; x <= bound; x *= base) {
                powers.push_back(x);
                if (x > bound / base) break;
            }
        sort(powers.begin(), powers.end());
        powers.erase(unique(powers.begin(), powers.end()), powers.end());
        limits.tick(4 * (ll)powers.size());
        if ((ll)powers.size() < count) continue;
        const ll last = powers[count - 1];
        ll coprime = 0;
        for (ll i = 0; i < count; i++) coprime += gcd(powers[i], last) == 1;
        limits.tick(20 * count);
        return coprime;
    }
}

// ---- record holders ----

// A002183, the number of divisors of the n-th highly composite number (A002182): https://oeis.org/A002183
// Its primes are the first few, so dividing by 2, 3, 5, ... in turn factors it.
static vector<Num> highly_composite_divisors(ll n, Limits &limits) {
    vector<Num> found;
    for (const Num &number : find_native(2182)->list(n, limits)) {
        BigInt rest = number.to_big();
        Num count = 1;
        for (ll p = 2; rest != BigInt(1); p = next_prime(p)) count = count * (remove_factor(rest, p, limits) + 1);
        found.push_back(count);
    }
    return found;
}

// A004394, superabundant numbers, where sigma(n) / n is larger than for all smaller numbers: https://oeis.org/A004394
//
// This is the search of A002182 in number_searches.cpp with sigma(n) / n in place of the number of divisors. Both are
// multiplicative, so the same arguments hold. If r is the smallest prime that doesn't divide such a number, a larger
// prime q^e in it could be replaced by r^e. For p^m > r, the exponent e of p is at most 2m - 2: with e >= 2m - 1, r in
// place of p^m makes the number smaller, and multiplies sigma(n) / n by (1 + 1/r) sigma(p^(e - m)) p^m / sigma(p^e), which
// is above 1 because sigma(p^e) / (p^m sigma(p^(e - m))) - 1 = (1 - p^-m) / (p^(e - m + 1) - 1) < 1 / r.
// Of two products of powers of the primes so far, the larger one is out if its ratio is not larger.
struct Abundant {
    BigInt number, sigma;
};

static vector<Abundant> superabundant_up_to(const BigInt &bound, Limits &limits) {
    ll r = 2;
    for (BigInt product = 2; product <= bound; product *= r) r = next_prime(r);
    vector<Abundant> best{{1, 1}};
    for (ll p : primes_up_to(r - 1, limits)) {
        int m = 1;
        for (ll q = p; q <= r; q *= p) m++;
        vector<Abundant> all = best;
        BigInt factor = 1, sum = 1;  // p^e and sigma(p^e)
        for (int e = 1; e <= 2 * m - 2; e++) {
            factor *= p;
            sum += factor;
            const size_t before = all.size();
            for (const Abundant &a : best) {
                BigInt number = a.number * factor;
                if (number > bound) break;
                limits.tick(10 + 6 * (ll)number.a.size());
                all.push_back({std::move(number), a.sigma * sum});
            }
            inplace_merge(all.begin(), all.begin() + (ll)before, all.end(),
                          [](const Abundant &x, const Abundant &y) { return x.number < y.number; });
        }
        best.clear();
        for (Abundant &a : all) {  // sigma(a) / a > sigma(b) / b for the last b kept
            if (!best.empty()) limits.tick(4 * (ll)a.number.a.size());
            if (best.empty() || a.sigma * best.back().number > best.back().sigma * a.number) best.push_back(std::move(a));
        }
    }
    return best;
}

static vector<Num> superabundant(ll n, Limits &limits) {
    for (ll digits = 20;; digits += digits / 2) {
        vector<Abundant> found = superabundant_up_to(big_pow(10, digits, limits), limits);
        if ((ll)found.size() < n) continue;
        vector<Num> numbers;
        for (ll i = 0; i < n; i++) numbers.push_back(found[i].number);
        return numbers;
    }
}

// Superior highly composite and colossally abundant numbers: for each epsilon > 0, the n that maximizes f(n) / n^epsilon
// has the exponent k of p exactly when epsilon is between two critical values c(p, k + 1) < epsilon < c(p, k). Both
// decrease in p and in k. So the numbers are the products of the primes of the first critical values, from the largest
// down (Ramanujan; Alaoglu and Erdős). If two critical values were equal, two primes would come at once: the entries
// assume that this doesn't happen, and this stops if two values are too close to tell apart with long doubles.
static vector<ll> primes_by_critical_values(ll n, long double (*critical)(ll p, ll k), Limits &limits) {
    using Item = tuple<long double, ll, ll>;  // c(p, k), p and k
    priority_queue<Item> next;
    next.push({critical(2, 1), 2, 1});
    vector<ll> primes;
    while ((ll)primes.size() < n) {
        auto [c, p, k] = next.top();
        next.pop();
        next.push({critical(p, k + 1), p, k + 1});
        if (k == 1) {
            const ll q = next_prime(p);
            next.push({critical(q, 1), q, 1});
        }
        if (get<0>(next.top()) > c * (1 - 1e-15L))
            throw EvalError(Failure::TooLarge, "two critical values are too close to tell apart");
        primes.push_back(p);
        limits.tick(50);
    }
    return primes;
}

static vector<Num> by_critical_values(ll n, long double (*critical)(ll p, ll k), Limits &limits) {
    vector<Num> found;
    BigInt product = 1;
    for (ll p : primes_by_critical_values(n, critical, limits)) {
        product *= p;
        limits.tick(1 + (ll)product.a.size());
        limits.check_digits((double)product.size());
        found.push_back(product);
    }
    return found;
}

// A002201, superior highly composite numbers, with f = the number of divisors: c(p, k) = log(1 + 1/k) / log p
// https://oeis.org/A002201
static long double divisor_critical(ll p, ll k) { return log1pl(1.0L / (long double)k) / logl((long double)p); }
static vector<Num> superior_highly_composite(ll n, Limits &limits) { return by_critical_values(n, divisor_critical, limits); }

// A000705, the prime that each one has more than the last: https://oeis.org/A000705
static vector<Num> superior_highly_composite_primes(ll n, Limits &limits) {
    const vector<ll> primes = primes_by_critical_values(n, divisor_critical, limits);
    return {primes.begin(), primes.end()};
}

// A004490, colossally abundant numbers, with f = sigma: c(p, k) = log(1 + 1/(p + p^2 + ... + p^k)) / log p
// https://oeis.org/A004490
static long double sigma_critical(ll p, ll k) {
    const long double x = (long double)p, sum = x * (powl(x, (long double)k) - 1) / (x - 1);
    return log1pl(1 / sum) / logl(x);
}
static vector<Num> colossally_abundant(ll n, Limits &limits) { return by_critical_values(n, sigma_critical, limits); }

// ---- FF-2: sets of numbers ----

// A001092, powers of primes with another one at a distance of 2. Here 1 is one too, because of 1 and 3:
// https://oeis.org/A001092
static Blocks twin_prime_powers(Limits &limits) {
    return [&limits](ll low, ll high) {
        const ll start = max(low - 2, 1LL), end = high + 2;
        vector<int> primes(end - start);
        factor_block(start, end, [&](ll i, ll, int) { primes[i]++; }, limits);
        const auto is_power = [&](ll n) { return n >= start && n < end && primes[n - start] <= 1; };
        vector<char> marks(high - low);
        for (ll n = low; n < high; n++) marks[n - low] = is_power(n) && (is_power(n - 2) || is_power(n + 2));
        return marks;
    };
}

// A007304, sphenic numbers, the products of three distinct primes: https://oeis.org/A007304
static Blocks sphenic(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<int> primes(high - low), parts(high - low);
        factor_block(low, high, [&](ll i, ll, int e) { primes[i]++, parts[i] += e; }, limits);
        vector<char> marks(high - low);
        for (ll i = 0; i < high - low; i++) marks[i] = primes[i] == 3 && parts[i] == 3;
        return marks;
    };
}

// A008367, composite numbers without a prime factor below 17: https://oeis.org/A008367
static Blocks rough_composite(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<ll> least(high - low);
        vector<int> parts(high - low);
        factor_block(low, high, [&](ll i, ll p, int e) {
            if (!least[i] || p < least[i]) least[i] = p;
            parts[i] += e;
        }, limits);
        vector<char> marks(high - low);
        for (ll i = 0; i < high - low; i++) marks[i] = parts[i] >= 2 && least[i] >= 17;
        return marks;
    };
}

// A008365, 13-rough numbers, without a prime factor below 13: those coprime to 2310 = 2 3 5 7 11, which repeat with that
// period: https://oeis.org/A008365
static Num rough_13(const Num &n, Limits &) {
    static const vector<ll> residues = [] {
        vector<ll> coprime;
        for (ll r = 1; r <= 2310; r++)
            if (gcd(r, 2310LL) == 1) coprime.push_back(r);
        return coprime;
    }();
    const ll i = n.small() - 1, count = (ll)residues.size();
    return 2310 * (i / count) + residues[i % count];
}

// phi(m) + shift divides sigma(m + shift), for A015784 and A015785: it factors the block up to high + shift.
static vector<char> shifted_divisors(ll low, ll high, ll shift, Limits &limits) {
    vector<ll> phi(high + shift - low, 1), sigma(high + shift - low, 1);
    factor_block(low, high + shift, [&](ll i, ll p, int e) {
        ll q = 1, sum = 1;
        for (int j = 0; j < e; j++) sum += q *= p;
        phi[i] *= q / p * (p - 1);
        sigma[i] *= sum;
    }, limits);
    vector<char> marks(high - low);
    for (ll i = 0; i < high - low; i++) marks[i] = sigma[i + shift] % (phi[i] + shift) == 0;
    return marks;
}

// A015784: https://oeis.org/A015784
static Blocks shifted_by_5(Limits &limits) {
    return [&limits](ll low, ll high) { return shifted_divisors(low, high, 5, limits); };
}

// A015785: https://oeis.org/A015785
static Blocks shifted_by_6(Limits &limits) {
    return [&limits](ll low, ll high) { return shifted_divisors(low, high, 6, limits); };
}

static bool squarefree_number(ll m, Limits &limits) {
    for (auto [p, e] : factorize(m, limits))
        if (e > 1) return false;
    return true;
}

// The partial sums s(k) of the numbers m that are squarefree (or not), and the k or m for which s(k) is squarefree too
// (or not): A013930, A013931 and A013935.
static vector<Num> squarefree_sums(ll n, bool squarefree, bool the_number, Limits &limits) {
    vector<Num> found;
    ll k = 0, sum = 0;
    for (ll m = 1; (ll)found.size() < n; m++) {
        if (squarefree_number(m, limits) != squarefree) continue;
        k++;
        if (__builtin_add_overflow(sum, m, &sum)) throw EvalError(Failure::TooLarge, "the sums got too large");
        if (squarefree_number(sum, limits) == squarefree) found.push_back(the_number ? m : k);
    }
    return found;
}

// A013930: https://oeis.org/A013930
static vector<Num> squarefree_sum_places(ll n, Limits &limits) { return squarefree_sums(n, true, false, limits); }

// A013931: https://oeis.org/A013931
static vector<Num> squarefree_sum_ends(ll n, Limits &limits) { return squarefree_sums(n, true, true, limits); }

// A013935, the sums themselves: https://oeis.org/A013935
static vector<Num> nonsquarefree_sums(ll n, Limits &limits) {
    vector<Num> found;
    ll sum = 0;
    for (ll m = 2; (ll)found.size() < n; m++) {
        if (squarefree_number(m, limits)) continue;
        if (__builtin_add_overflow(sum, m, &sum)) throw EvalError(Failure::TooLarge, "the sums got too large");
        if (!squarefree_number(sum, limits)) found.push_back(sum);
    }
    return found;
}

// ---- FF-2: values of phi and sigma with repeats ----

// how many m have phi(m) = v, for each v <= bound. For each odd prime p, it multiplies by (p - 1) p^(e - 1) for each e,
// going down through v so that p is used once. Then 2^e, where e = 0 and e = 1 give the same.
static vector<ll> totient_counts(ll bound, Limits &limits) {
    vector<ll> count(bound + 1);
    count[1] = 1;
    for (ll p : primes_up_to(bound + 1, limits)) {
        if (p == 2) continue;
        limits.tick(1 + bound / (p - 1));
        for (ll v = bound / (p - 1); v >= 1; v--) {
            if (!count[v]) continue;
            for (i128 w = (i128)v * (p - 1); w <= bound; w *= p) count[(ll)w] += count[v];
        }
    }
    vector<ll> total(bound + 1);
    for (ll v = 1; v <= bound; v++) {
        total[v] = 2 * count[v];
        for (ll power = 2; v % power == 0; power *= 2) total[v] += count[v / power];  // 2^e with e >= 2
    }
    return total;
}

// A014197, how many m have phi(m) = n: https://oeis.org/A014197
static vector<Num> totient_multiplicities(ll n, Limits &limits) {
    const vector<ll> total = totient_counts(n, limits);
    return {total.begin() + 1, total.end()};
}

// A007614, the values of phi with repeats, in increasing order: https://oeis.org/A007614
static vector<Num> totients_with_repeats(ll n, Limits &limits) {
    for (ll bound = n / 2 + 100;; bound *= 2) {
        const vector<ll> total = totient_counts(bound, limits);
        vector<Num> found;
        for (ll v = 1; v <= bound && (ll)found.size() < n; v++)
            for (ll i = 0; i < total[v] && (ll)found.size() < n; i++) found.push_back(v);
        if ((ll)found.size() == n) return found;
    }
}

// A007609, the values of sigma with repeats, in increasing order: m < sigma(m) for m > 1, so it sieves sigma up to a
// bound: https://oeis.org/A007609
static vector<Num> divisor_sums_with_repeats(ll n, Limits &limits) {
    for (ll bound = n + 100;; bound *= 2) {
        vector<ll> sigma(bound + 1);
        for (ll d = 1; d <= bound; d++) {
            limits.tick(1 + bound / d);
            for (ll m = d; m <= bound; m += d) sigma[m] += d;
        }
        vector<ll> values;
        for (ll m = 1; m <= bound; m++)
            if (sigma[m] <= bound) values.push_back(sigma[m]);
        if ((ll)values.size() < n) continue;
        sort(values.begin(), values.end());
        return {values.begin(), values.begin() + n};
    }
}

// ---- FF-2: least numbers ----

// A015808, the least k with phi(k) + n dividing sigma(k): https://oeis.org/A015808
static Num least_divisible_sum(const Num &n, Limits &limits) {
    for (ll k = 1;; k++)
        if (divisor_sum(k, limits) % (euler_phi(k, limits) + n) == Num(0)) return k;
}

// A015971, the least k with phi(k + n) dividing sigma(k): https://oeis.org/A015971
static Num least_divisible_shifted(const Num &n, Limits &limits) {
    for (ll k = 1;; k++)
        if (divisor_sum(k, limits) % euler_phi(k + n, limits) == Num(0)) return k;
}

// A015975, the least k > n with n^k = -1 mod k, where k is not a power of a prime factor of n + 1:
// https://oeis.org/A015975
static Num least_power_divisor(const Num &n, Limits &limits) {
    const ll m = n.small();
    const vector<Factor> factors = factorize(m + 1, limits);
    auto is_power = [](ll k, ll base) {
        while (k % base == 0) k /= base;
        return k == 1;
    };
    auto excluded = [&](ll k) {
        if (is_power(k, m + 1)) return true;
        for (auto [p, e] : factors)
            if (is_power(k, p)) return true;
        return false;
    };
    for (ll k = m + 1;; k++) {
        limits.tick(64);
        if (k < (1LL << 32)) {  // then the products fit in 64 bits, which is several times faster
            unsigned long long result = 1, base = (unsigned long long)m % k;
            for (ll e = k; e; e >>= 1, base = base * base % k)
                if (e & 1) result = result * base % k;
            if ((ll)result == k - 1 && !excluded(k)) return k;
        } else if (power_mod(m, k, k) == k - 1 && !excluded(k)) {
            return k;
        }
    }
}

// ---- FF-2: records ----

// A005934, highly powerful numbers, where the product of the exponents is larger than for all smaller numbers:
// https://oeis.org/A005934
//
// The search of A002182 with this product in place of the number of divisors: it is multiplicative too. Exponents of 1
// don't change the product, so a record has none. All primes of a record are below r, the smallest prime that doesn't
// divide it. If p^j > r^2 and the exponent e of p were 2j or more, p^(e - j) r^2 would be smaller and have a product
// 2 (e - j) >= e, so e <= 2j - 1.
struct Powerful {
    BigInt number;
    Num product;
};

static vector<Powerful> highly_powerful_up_to(const BigInt &bound, Limits &limits) {
    ll r = 2;
    for (BigInt product = 4; product <= bound; product *= r * r) r = next_prime(r);
    vector<Powerful> best{{1, 1}};
    for (ll p : primes_up_to(r - 1, limits)) {
        int j = 1;
        for (BigInt q = p; q <= BigInt(r) * r; q *= p) j++;
        vector<Powerful> all = best;
        BigInt factor = p;
        for (int e = 2; e <= 2 * j - 1; e++) {
            factor *= p;
            const size_t before = all.size();
            for (const Powerful &c : best) {
                BigInt number = c.number * factor;
                if (number > bound) break;
                limits.tick(10 + 4 * (ll)number.a.size());
                all.push_back({std::move(number), c.product * e});
            }
            inplace_merge(all.begin(), all.begin() + (ll)before, all.end(),
                          [](const Powerful &x, const Powerful &y) { return x.number < y.number; });
        }
        best.clear();
        for (Powerful &c : all)
            if (best.empty() || c.product > best.back().product) best.push_back(std::move(c));
    }
    return best;
}

static vector<Num> highly_powerful(ll n, Limits &limits) {
    for (ll digits = 20;; digits += digits / 2) {
        vector<Powerful> found = highly_powerful_up_to(big_pow(10, digits, limits), limits);
        if ((ll)found.size() < n) continue;
        vector<Num> numbers;
        for (ll i = 0; i < n; i++) numbers.push_back(found[i].number);
        return numbers;
    }
}

vector<NativeSequence> factor_searches() {
    return {
        by_sweep(28, 20000000, 1, odd_exponent_bits,
                 "Factors the numbers block by block with a sieve, and adds up the bits."),
        by_sweep(3624, 5000000, 4, duffinian, "Sieves sigma block by block, and takes the gcd with each number."),
        by_sweep(3658, 20000000, 1, real_fundamental_discriminant,
                 "Sieves the squarefree numbers block by block, and keeps those with the right remainder mod 4."),
        by_sweep(5236, 100000, 2, omega_barrier,
                 "Sieves omega block by block, and keeps the largest m + omega(m) so far."),
        listed(2312, 1, 1000000, stormer_reducible,
                  "Divides k^2 + 1 by the primes p < 2k with a sieve on k, from the square roots of -1 mod p."),
        listed(5529, 1, 1000000, primitive_factors_of_squares,
                  "Divides k^2 + 1 by the primes p < 2k with a sieve on k, from the square roots of -1 mod p."),
        by_sweep(1914, 300000, 2, half_period_primes, "Goes through the primes and finds the order of 10 mod p."),
        listed(2202, 1, 1000000, totients, "Lists all values of phi up to a bound, from the prime powers."),
        listed(2180, 2, 1000000, half_totients, "Lists all values of phi up to a bound, from the prime powers."),
        listed(5277, 1, 1000000, nontotients, "Lists all values of phi up to a bound, from the prime powers."),
        listed(2191, 1, 1000000, divisor_sums, "Sieves sigma up to a bound and marks its values."),
        listed(5278, 1, 30000, noncototients,
                  "Lists all values of m - phi(m) up to a bound, from m = p y with p the least prime factor."),
        by_sweep(2174, 1000000, 1, lambda_values,
                 "Checks for each number that the lambda(p^e) that divide it have it as their least common multiple."),
        {.id = 2396, .offset = 1, .largest = 1000000, .compute = least_with_lambda,
         .method = "Chooses a prime power for each prime, keeping the least product for each set of prime powers covered.",
         .list = all_least_with_lambda},
        listed(2473, 1, 80421, smooth_7, "Lists all 2^a 3^b 5^c 7^d below 2^63 and sorts them."),
        {1598, 1, 1000000, coprime_perfect_powers, "Lists the perfect powers, and takes the gcd of each with b(n)."},
        listed(2183, 1, 10000, highly_composite_divisors,
                  "Finds the highly composite numbers as for A002182, and divides each by its primes."),
        listed(4394, 1, 2000, superabundant,
                  "Builds products of prime powers one prime at a time, and drops those that a smaller one beats."),
        listed(2201, 1, 30000, superior_highly_composite,
                  "Multiplies the primes of the largest critical values log(1 + 1/k) / log p, in order."),
        listed(705, 1, 1000000, superior_highly_composite_primes,
                  "Lists the primes of the largest critical values log(1 + 1/k) / log p, in order."),
        listed(4490, 1, 30000, colossally_abundant,
                  "Multiplies the primes of the largest critical values log(1 + 1/(p + ... + p^k)) / log p, in order."),
        // FF-2
        by_sweep(1092, 1000000, 1, twin_prime_powers, "Counts the primes of each number block by block, with a sieve."),
        by_sweep(7304, 20000000, 1, sphenic, "Factors the numbers block by block with a sieve, and counts the primes."),
        by_sweep(8367, 10000000, 1, rough_composite,
                 "Factors the numbers block by block with a sieve, and keeps the composite ones with no prime below 17."),
        {8365, 1, 1000000000000000000, rough_13, "The numbers coprime to 2310 repeat with the period 2310."},
        by_sweep(15784, 100000, 1, shifted_by_5, "Sieves phi and sigma block by block."),
        by_sweep(15785, 100000, 1, shifted_by_6, "Sieves phi and sigma block by block."),
        listed(13930, 1, 100000, squarefree_sum_places, "Adds up the squarefree numbers, and factors each sum."),
        listed(13931, 1, 100000, squarefree_sum_ends, "Adds up the squarefree numbers, and factors each sum."),
        listed(13935, 1, 100000, nonsquarefree_sums, "Adds up the numbers that aren't squarefree, and factors each sum."),
        from_list(14197, 1, 5000000, totient_multiplicities,
                  "Counts the m with phi(m) = v for all v at once, one prime after the other."),
        listed(7614, 1, 5000000, totients_with_repeats,
               "Counts the m with phi(m) = v for all v up to a bound, one prime after the other."),
        listed(7609, 1, 5000000, divisor_sums_with_repeats, "Sieves sigma up to a bound and sorts its values."),
        {15808, 0, 1000, least_divisible_sum, "Tries k = 1, 2, 3, ..., factoring each with Pollard's rho."},
        {15971, 0, 1000, least_divisible_shifted, "Tries k = 1, 2, 3, ..., factoring each with Pollard's rho."},
        {15975, 2, 50, least_power_divisor, "Tries k = n + 1, n + 2, ..., computing n^k mod k by repeated squaring."},
        listed(5934, 1, 10000, highly_powerful,
               "Builds products of prime powers one prime at a time, and drops those that a smaller one beats."),
    };
}
