// Proofs that large numbers n are prime, for those that pass the Baillie-PSW test. Each step says something about the
// divisors r of n. In the end, only a few numbers up to sqrt(n) can still be divisors, and all of them are tried.
//
// 1. The small prime powers f^e that divide n - 1 or n + 1 exactly (Brillhart, Lehmer and Selfridge, Math. Comp. 29, 1975):
//    - If a^(n-1) = 1 and a^((n-1)/f) - 1 has no common factor with n, then r = 1 mod f^e.
//    - The same for n + 1 and an element of norm 1 in the numbers x + y sqrt(D), where (D / n) = -1: then r = (D / r) mod f^e.
//      The sign (D / r) is the same for all f.
//    If the product of the f^e on one side is above sqrt(n) + 1, nothing is left to try.
// 2. The Jacobi sum test (Adleman, Pomerance and Rumely, Ann. of Math. 117, 1983; Cohen and Lenstra, Math. Comp. 42, 1984;
//    Cohen and A. K. Lenstra, Math. Comp. 48, 1987). It follows algorithm 9.1.28 in Cohen, A Course in Computational Algebraic
//    Number Theory, 1993. For a number t and some primes q where q - 1 divides t, it tests a congruence for each prime power
//    p^k that divides q - 1 exactly. Then r is a power n^i mod q for all of these q, with the same i < t. If q divides t, then
//    also mod q^(v+1), where q^v divides t exactly.
// Together, r = c n^i modulo the product of all f^e and q^(v+1), where c = 1, or c = 1 except mod the f^e from n + 1, and -1
// there. If that product is above sqrt(n), this leaves 2t numbers.
//
// No step can fail for a prime n, and none relies on luck. Numbers with 50 digits take less than a millisecond, and those with
// 300 digits about a second.

#include <cmath>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>

#include "native/long_modulus.hpp"
#include "num/big_math.hpp"

namespace {

// ---- small helpers ----

ll rest_of(const Words &n, ll m) {  // n mod m
    unsigned __int128 rest = 0;
    for (size_t i = n.size(); i-- > 0;) rest = (rest << 64 | n[i]) % (ull)m;
    return (ll)rest;
}

Words divided(Words n, ll m) {  // floor(n / m)
    unsigned __int128 rest = 0;
    for (size_t i = n.size(); i-- > 0;) {
        rest = rest << 64 | n[i];
        n[i] = (ull)(rest / (ull)m);
        rest %= (ull)m;
    }
    return n;
}

// The Jacobi symbol (a / n) for a small a. It only depends on n mod 4a.
int symbol(ll a, const Words &n) { return kronecker(a, rest_of(n, 4 * llabs(a))); }

BigInt number_of(const Words &a) {
    BigInt value = 0;
    for (size_t i = a.size(); i-- > 0;)
        for (int half : {32, 0}) value = value * BigInt(1LL << 32) + BigInt((ll)(a[i] >> half & 0xFFFFFFFF));
    return value;
}

struct PrimePower {
    ll prime;
    int exponent;
    double bits() const { return exponent * log2((double)prime); }
};

double bits_of(const vector<PrimePower> &factors) {
    double bits = 0;
    for (const PrimePower &factor : factors) bits += factor.bits();
    return bits;
}

BigInt product_of_powers(const vector<PrimePower> &factors, Limits &limits) {
    BigInt product = 1;
    for (const PrimePower &factor : factors) product *= big_pow(factor.prime, factor.exponent, limits);
    return product;
}

// Notes in the limits how much of the work was for proofs, also if one is stopped.
class ProofWork {
public:
    explicit ProofWork(Limits &limits): limits(limits), before(limits.work()) {}
    ~ProofWork() { limits.work_of_proofs += limits.work() - before; }
    ProofWork(const ProofWork &) = delete;
    ProofWork &operator=(const ProofWork &) = delete;

private:
    Limits &limits;
    ll before;
};

// ---- the number n ----

struct Candidate {
    Candidate(const BigInt &number, Limits &limits)
        : number(number), mod(number, limits, 6), n(mod.n), before(mod.n), after(words_of(number + BigInt(1), limits)),
          minus_one(mod.minus(Words(mod.size()), mod.one)), limits(limits) {
        before[0]--;
    }

    const BigInt &number;
    LongOddModulus mod;  // the 6 spare bits are for sums of up to 64 products, see Ring
    Words n, before, after, minus_one;
    Limits &limits;
};

// ---- the primes that divide n - 1 and n + 1 ----

struct SmallFactors {
    vector<PrimePower> before, after;  // of n - 1 and n + 1
};

// The values of the cyclotomic polynomials 1, 2, 3, 4, 5, 6, 8, 10 and 12 at x, as far as they are below 2^62. If n is a
// polynomial in x, then n - 1 or n + 1 is often a product of a few of them and of x.
vector<ll> related_numbers(ll x) {
    vector<ll> found{x, x - 1, x + 1};
    if (x < 1LL << 30) for (ll value : {x * x + x + 1, x * x + 1, x * x - x + 1}) found.push_back(value);
    if (x < 1LL << 15) {
        const ll square = x * x, fourth = square * square;
        for (ll value : {fourth + x * square + square + x + 1, fourth + 1, fourth - x * square + square - x + 1, fourth - square + 1})
            found.push_back(value);
    }
    return found;
}

// The primes up to "most", and those of numbers related to the hint, if there is one
SmallFactors small_factors(const Candidate &c, ll most, ll hint) {
    struct Group { ull product; vector<int> primes; };
    static const vector<Group> GROUPS = [] {  // the odd primes up to 10^6, in products below 2^64
        vector<Group> groups{{1, {}}};
        vector<char> composite(1000000);
        for (ll p = 3; p < 1000000; p += 2) {
            if (composite[(size_t)p]) continue;
            for (ll i = p * p; i < 1000000; i += 2 * p) composite[(size_t)i] = 1;
            if ((unsigned __int128)groups.back().product * (ull)p >> 64) groups.push_back({1, {}});
            groups.back().product *= (ull)p;
            groups.back().primes.push_back((int)p);
        }
        return groups;
    }();
    const auto exponent = [&](Words left, ll p) {
        int e = 0;
        for (; rest_of(left, p) == 0; e++) left = divided(std::move(left), p);
        return e;
    };
    SmallFactors found;
    found.before.push_back({2, exponent(c.before, 2)});
    found.after.push_back({2, exponent(c.after, 2)});
    for (const Group &group : GROUPS) {
        if (group.primes[0] > most) break;
        c.limits.tick(10 * (ll)c.n.size() + 2 * (ll)group.primes.size());
        unsigned __int128 rest = 0;
        for (size_t i = c.n.size(); i-- > 0;) rest = (rest << 64 | c.n[i]) % group.product;
        for (int p : group.primes) {
            const ll left = (ll)((ull)rest % (ull)p);
            if (left == 1) found.before.push_back({p, exponent(c.before, p)});
            else if (left == p - 1) found.after.push_back({p, exponent(c.after, p)});
        }
    }
    if (hint < 3) return found;
    for (ll number : related_numbers(hint)) {
        c.limits.tick(20 * (ll)c.n.size() + 200);
        const ll rest = rest_of(c.n, number);
        for (const bool is_before : {true, false}) {
            auto &factors = is_before ? found.before : found.after;
            ll common = gcd(is_before ? rest - 1 : rest + 1, number);
            for (const PrimePower &factor : factors)
                while (common % factor.prime == 0) common /= factor.prime;
            if (common == 1) continue;
            for (auto [p, e] : factorize(common, c.limits)) factors.push_back({p, exponent(is_before ? c.before : c.after, p)});
        }
    }
    return found;
}

// Does x have an inverse mod n, so that they have no common factor? If n is prime, x^(n-2) is it.
bool has_inverse(const Candidate &c, const Words &x, Words &inverse) {
    Words exponent = c.before;
    for (size_t i = 0; i < exponent.size() && exponent[i]-- == 0; i++) {}  // n - 2
    inverse = c.mod.power(x, exponent);
    return c.mod.times(x, inverse) == c.mod.one;
}

[[noreturn]] void no_luck() { throw EvalError(Failure::Internal, "the proof that a number is prime didn't find a base"); }

// Step 1 for n - 1. It returns false if n is composite, and multiplies "product" by what must not have common factors with n.
bool fits_before(const Candidate &c, const vector<PrimePower> &factors, Words &product) {
    for (const PrimePower &factor : factors) {
        const Words part = divided(c.before, factor.prime);
        for (ll a = 2;; a = next_prime(a)) {
            if (a > 1000) no_luck();
            if (factor.prime == 2 && symbol(a, c.n) != -1) continue;  // then the power is 1 for a prime n
            const Words power = c.mod.power(c.mod.from(a), part);
            if (power == c.mod.one) continue;
            if (c.mod.power(power, {(ull)factor.prime}) != c.mod.one) return false;
            product = c.mod.times(product, c.mod.minus(power, c.mod.one));
            break;
        }
    }
    return true;
}

// V(k) = w^k + 1/w^k for V(1) = w + 1/w, from V(2k) = V(k)^2 - 2 and V(2k+1) = V(k) V(k+1) - V(1)
Words lucas_v(const Candidate &c, const Words &first, const Words &k) {
    const Words two = c.mod.plus(c.mod.one, c.mod.one);
    Words v = two, next = first;
    for (size_t i = bit_length(k); i-- > 0;) {
        const Words middle = c.mod.minus(c.mod.times(v, next), first);
        if (bit(k, i)) next = c.mod.minus(c.mod.times(next, next), two), v = middle;
        else v = c.mod.minus(c.mod.times(v, v), two), next = middle;
    }
    return v;
}

// Step 1 for n + 1, with w = (b + sqrt(D)) / (b - sqrt(D)), so that w + 1/w = 2 (b^2 + D) / (b^2 - D). If V(k) = 2 mod a
// prime r, then w^k = 1 there, because r doesn't divide D. It returns false if n is composite.
bool fits_after(const Candidate &c, const vector<PrimePower> &factors, Words &product) {
    if (factors.empty()) return true;
    ll d = 2;
    while (symbol(d, c.n) != -1) {
        if (d > 1000) no_luck();
        d = d > 0 ? -d : -d + 1;
    }
    const Words two = c.mod.plus(c.mod.one, c.mod.one);
    vector<Words> firsts;  // V(1) for b = 1, 2, ...
    const auto first_for = [&](ll b) {
        while ((ll)firsts.size() < b) {
            const ll next = (ll)firsts.size() + 1;
            const Words below = c.mod.from(next * next - d);
            Words inverse;
            if (!has_inverse(c, below, inverse)) return false;
            firsts.push_back(c.mod.times(c.mod.from(2 * (next * next + d)), inverse));
        }
        return true;
    };
    for (const PrimePower &factor : factors) {
        const Words part = divided(c.after, factor.prime);
        for (ll b = 1;; b++) {
            if (b > 1000) no_luck();
            if (b * b == d) continue;
            if (!first_for(b)) return false;
            const Words v = lucas_v(c, firsts[(size_t)b - 1], part);
            if (v == two) continue;
            if (lucas_v(c, v, {(ull)factor.prime}) != two) return false;
            product = c.mod.times(product, c.mod.minus(v, two));
            break;
        }
    }
    return true;
}

// ---- Jacobi sums ----

// Reduces a polynomial in the root of unity z of order m = p^k, given by m coefficients, to the powers below d = m - m/p. It
// uses 1 + z^(m/p) + z^(2m/p) + ... = 0.
void reduce_powers(vector<ll> &x, ll p) {
    const size_t m = x.size(), step = m / (size_t)p, d = m - step;
    for (size_t i = 0; i < d; i++) x[i] -= x[d + i % step];
    x.resize(d);
}

struct JacobiSums {  // for a character mod q of the order m = p^k
    ll p, m;
    vector<ll> sum, second, third;  // J(p,q), and J2(q) and J3(q) for p = 2 and k >= 3, as polynomials in z
};

// J is the sum of z^(x + f(x)) over 0 < x < q - 1, where 1 - g^x = g^f(x) for a primitive root g mod q. For p = 2, J3 is J times
// the sum of z^(2x + f(x)), and J2 is the square of the sum of y^(3x + f(x)), where y = z^(m/8).
vector<JacobiSums> jacobi_sums(ll q) {
    vector<ll> primes;
    vector<JacobiSums> all;
    ll left = q - 1;
    for (ll p = 2; left > 1; p++) {
        if (left % p) continue;
        primes.push_back(p);
        ll m = 1;
        while (left % p == 0) left /= p, m *= p;
        all.push_back({p, m, {}, {}, {}});
    }
    ll g = 1;
    while (any_of(primes.begin(), primes.end(), [&](ll p) { return pow_mod(g, (q - 1) / p, q) == 1; })) g++;
    vector<int> logarithm((size_t)q), other((size_t)q);  // other[x] = f(x)
    for (ll x = 0, y = 1; x < q - 1; x++, y = y * g % q) logarithm[(size_t)y] = (int)x;
    for (ll x = 1, y = g; x < q - 1; x++, y = y * g % q) other[(size_t)x] = logarithm[(size_t)(1 - y + q)];
    for (JacobiSums &sums : all) {
        const auto sum_for = [&](ll times, ll scale) {
            vector<ll> counts((size_t)sums.m);
            for (ll x = 1; x < q - 1; x++) counts[(size_t)((times * x + other[(size_t)x]) % (sums.m / scale) * scale)]++;
            reduce_powers(counts, sums.p);
            return counts;
        };
        const auto product = [&](const vector<ll> &a, const vector<ll> &b) {
            vector<ll> result((size_t)sums.m);
            for (size_t i = 0; i < a.size(); i++)
                for (size_t j = 0; j < b.size(); j++) result[(i + j) % result.size()] += a[i] * b[j];
            reduce_powers(result, sums.p);
            return result;
        };
        if (sums.m == 2) continue;
        sums.sum = sum_for(1, 1);
        if (sums.p != 2 || sums.m == 4) continue;
        const vector<ll> root = sum_for(3, sums.m / 8);
        sums.second = product(root, root);
        sums.third = product(sums.sum, sum_for(2, 1));
    }
    return all;
}

// They don't depend on n, so they are kept. The time to make them is small, and isn't counted in Limits, because it would
// depend on what was calculated before.
shared_ptr<const vector<JacobiSums>> kept_jacobi_sums(ll q) {
    static mutex lock;
    static map<ll, shared_ptr<const vector<JacobiSums>>> kept;
    {
        const lock_guard<mutex> guard(lock);
        if (const auto found = kept.find(q); found != kept.end()) return found->second;
    }
    auto sums = make_shared<const vector<JacobiSums>>(jacobi_sums(q));
    const lock_guard<mutex> guard(lock);
    return kept.emplace(q, std::move(sums)).first->second;
}

// ---- polynomials in a root of unity, modulo n ----

// The numbers x0 + x1 z + ... + x(d-1) z^(d-1) for a root of unity z of order m = p^k, with d = m - m/p <= LARGEST_DEGREE
constexpr ll LARGEST_DEGREE = 32;
template <size_t SIZE>  // the number of words of n, or 0 if there are many
class Ring {
public:
    using Element = Words;  // the words of x0, then those of x1, ...

    Ring(const Candidate &c, ll p, ll m)
        : c(c), mod(c.mod), size(SIZE ? SIZE : mod.size()), wide(2 * size + 1), p((size_t)p), m((size_t)m), step(this->m / this->p), d(this->m - step),
          sums(this->m * wide), large(wide), rest(wide) {
        add_product<SIZE>(large.data(), c.n.data(), c.n.data(), size);
        for (int i = 0; i < 5; i++) add(large.data(), large.data());  // 32 n^2, which is at least every sum of up to 32 products
    }

    Element from(const vector<ll> &x) const {
        Element result;
        for (ll coefficient : x) {
            const Words word = mod.from(coefficient);
            result.insert(result.end(), word.begin(), word.end());
        }
        return result;
    }

    void multiply(Element &a, const Element &b) {  // a *= b
        c.limits.tick((ll)(d * d + d) * mod.work_of_product());
        fill(sums.begin(), sums.end(), 0);
        for (size_t i = 0; i < d; i++)
            for (size_t j = 0; j < d; j++) add_product<SIZE>(sum((i + j) % m), &a[i * size], &b[j * size], size);
        finish(a);
    }

    void square(Element &a) {
        c.limits.tick((ll)(d * (d + 1) / 2 + d) * mod.work_of_product());
        fill(sums.begin(), sums.end(), 0);
        for (size_t i = 0; i < d; i++)
            for (size_t j = i + 1; j < d; j++) add_product<SIZE>(sum((i + j) % m), &a[i * size], &a[j * size], size);
        for (size_t i = 0; i < m; i++) add(sum(i), sum(i));
        for (size_t i = 0; i < d; i++) add_product<SIZE>(sum(2 * i % m), &a[i * size], &a[i * size], size);
        finish(a);
    }

    Element power(Element a, const Words &exponent) {  // exponent > 0, with a sliding window
        const size_t length = bit_length(exponent), window = length < 60 ? 3 : length < 300 ? 4 : length < 900 ? 5 : 6;
        vector<Element> odd{a};  // a, a^3, a^5, ...
        Element squared = a;
        square(squared);
        while (odd.size() < size_t{1} << (window - 1)) odd.push_back(odd.back()), multiply(odd.back(), squared);
        Element result;
        for (size_t end = length; end > 0;) {
            if (!bit(exponent, end - 1)) {
                square(result), end--;
                continue;
            }
            size_t start = end > window ? end - window : 0;
            while (!bit(exponent, start)) start++;
            size_t value = 0;
            for (size_t i = end; i-- > start;) value = 2 * value + bit(exponent, i);
            if (result.empty()) result = odd[value / 2];
            else {
                for (size_t i = start; i < end; i++) square(result);
                multiply(result, odd[value / 2]);
            }
            end = start;
        }
        return result;
    }

    // The product of s_x(a)^e over the {x, e}, where s_x takes z to z^(1/x)
    Element product_of_conjugates(const Element &a, const vector<pair<ll, ll>> &powers) {
        vector<Element> conjugates;
        ll all = 0;
        for (auto [x, e] : powers) conjugates.push_back(conjugate(a, (size_t)inverse_mod(x, (ll)m))), all |= e;
        Element result;
        for (int i = 62; i >= 0; i--) {
            if (!result.empty()) square(result);
            if (!(all >> i)) continue;
            for (size_t j = 0; j < powers.size(); j++) {
                if (!(powers[j].second >> i & 1)) continue;
                if (result.empty()) result = conjugates[j];
                else multiply(result, conjugates[j]);
            }
        }
        if (result.empty()) result = root(0);
        return result;
    }

    Element root(size_t h) const {  // z^h
        Element result(d * size);
        const auto set = [&](size_t i, const Words &value) { copy(value.begin(), value.end(), result.begin() + (ptrdiff_t)(i * size)); };
        if (h < d) set(h, mod.one);
        else for (size_t i = h - d; i < d; i += step) set(i, c.minus_one);
        return result;
    }

    optional<size_t> which_root(const Element &a) const {  // the h with a = z^h, if there is one
        for (size_t h = 0; h < m; h++)
            if (a == root(h)) return h;
        return {};
    }

private:
    const Candidate &c;
    const LongOddModulus &mod;
    size_t size, wide, p, m, step, d;
    Words sums, large, rest;

    ull *sum(size_t i) { return &sums[i * wide]; }

    void add(ull *a, const ull *b) const { long_add(a, b, SIZE ? 2 * SIZE + 1 : wide); }

    // From the sums of products for z^0, ..., z^(m-1) to an element. In place of subtracting the sum for z^(d+i), it adds
    // 32 n^2 minus that. So all sums stay below 64 n^2 < 2^(64 size) n.
    void finish(Element &result) {
        for (size_t i = 0; i < step; i++) {
            copy(large.begin(), large.end(), rest.begin());
            long_subtract(rest.data(), sum(d + i), wide);
            for (size_t j = i; j < d; j += step) add(sum(j), rest.data());
        }
        for (size_t i = 0; i < d; i++) reduce<SIZE>(&result[i * size], sum(i), c.n.data(), mod.factor(), size);
    }

    Element conjugate(const Element &a, size_t y) const {  // z becomes z^y
        Words x(m * size);
        for (size_t i = 0; i < d; i++) copy_n(&a[i * size], size, &x[i * y % m * size]);
        Element result(x.begin(), x.begin() + (ptrdiff_t)(d * size));
        for (size_t i = 0; i < d; i++)
            if (long_subtract(&result[i * size], &x[(d + i % step) * size], size)) long_add(&result[i * size], c.n.data(), size);
        return result;
    }
};

// ---- the Jacobi sum test ----

template <size_t SIZE>
bool passes_with_size(const Candidate &c, ll q, const JacobiSums &sums, map<ll, bool> &powers) {
    const auto [p, m, sum, second, third] = sums;
    const auto is_minus_one = [&](ll a) { return c.mod.power(c.mod.from(a), divided(c.before, 2)) == c.minus_one; };
    if (m == 2) {
        const Words found = c.mod.power(c.mod.from(-q), divided(c.before, 2));
        if (found == c.minus_one) powers[2] |= c.n[0] % 4 == 1;
        return found == c.mod.one || found == c.minus_one;
    }
    Ring<SIZE> ring(c, p, m);
    const ll rest = rest_of(c.n, m);
    Words found;
    if (m == 4) {
        const Words base = ring.from(sum);
        Words squared = base;
        ring.square(squared);
        Words scaled = squared;
        ring.multiply(scaled, ring.from({q, 0}));
        found = ring.power(scaled, divided(c.n, 4));
        if (rest == 3) ring.multiply(found, squared);
    }
    else {
        vector<pair<ll, ll>> first, last;
        for (ll x = 1; x < m; x++)
            if (p == 2 ? x % 8 == 1 || x % 8 == 3 : x % p != 0) first.push_back({x, x}), last.push_back({x, rest * x / m});
        const Words base = ring.from(p == 2 ? third : sum);
        found = ring.power(ring.product_of_conjugates(base, first), divided(c.n, m));
        ring.multiply(found, ring.product_of_conjugates(base, last));
        if (p == 2 && rest % 8 != 1 && rest % 8 != 3) ring.multiply(found, ring.from(second));
    }
    const optional<size_t> root = ring.which_root(found);
    if (!root) return false;
    if (*root % (size_t)p && !powers[p]) powers[p] = p != 2 || is_minus_one(q);
    return true;
}

// The test for a prime q and a prime power m = p^k that divides q - 1 exactly. It fails only if n is composite. In "powers", it
// notes if n^i can be used for all powers of p, which the root of unity shows if it has the order m.
bool passes_jacobi_test(const Candidate &c, ll q, const JacobiSums &sums, map<ll, bool> &powers) {
    bool passes = false;
    with_size(c.mod.size(), [&]<size_t SIZE>() { passes = passes_with_size<SIZE>(c, q, sums, powers); });
    return passes;
}

// What to test for a product of the q^(v+1) with at least some number of bits
struct Plan {
    ll t = 0;
    vector<PrimePower> moduli;  // the q^(v+1)
};

constexpr ll LARGEST_Q = 2000000;  // the Jacobi sums for q take about q steps and 8 q bytes

// Those that are the fastest for some number of digits from 20 to 1000, of all products of small primes
const vector<ll> CHOICES_OF_T = {
    120, 180, 360, 420, 540, 840, 1080, 1260, 2520, 3780, 5040, 7560, 15120, 27720, 55440, 110880, 166320, 360360, 720720,
    1441440, 2162160, 4324320, 12252240, 24504480,
};

double work_for_order(ll p, ll m, double length, double product) {  // m = p^k
    if (m == 2) return 2 * length * product + 500;
    const double d = (double)(m - m / p), before = m == 4 ? 2 : 2 * d;
    return ((length + 6) * (d * (d + 1) / 2 + d) + (length / 5 + before) * (d * d + d)) * product + 2000;
}

struct Test {
    PrimePower modulus;      // q^(v+1)
    vector<pair<ll, ll>> orders;  // the p and p^k for the prime powers that divide q - 1 exactly
};

// All q for each t
const vector<pair<ll, vector<Test>>> &possible_tests() {
    static const vector<pair<ll, vector<Test>>> TESTS = [] {
        vector<pair<ll, vector<Test>>> all;
        for (ll t : CHOICES_OF_T) {
            vector<Test> tests;
            for (ll a = 1; a * a <= t; a++) {
                if (t % a) continue;
                for (ll q : a * a == t ? vector<ll>{a + 1} : vector<ll>{a + 1, t / a + 1}) {
                    if (q == 2 || q > LARGEST_Q || !is_prime(q)) continue;
                    Test test{{q, 1}, {}};
                    for (ll left = t; left % q == 0; left /= q) test.modulus.exponent++;
                    ll left = q - 1;
                    for (ll p = 2; left > 1; p++) {
                        ll m = 1;
                        while (left % p == 0) left /= p, m *= p;
                        if (m > 1) test.orders.push_back({p, m});
                    }
                    tests.push_back(std::move(test));
                }
            }
            all.push_back({t, std::move(tests)});
        }
        return all;
    }();
    return TESTS;
}

Plan best_plan(double bits, double length, double product, bool both_signs) {
    Plan best;
    double least = INFINITY;
    for (const auto &[t, tests] : possible_tests()) {
        struct Choice { PrimePower modulus; double bits, work; };
        vector<Choice> choices;
        for (const auto &[modulus, orders] : tests) {
            double work = 0;
            for (auto [p, m] : orders) work += work_for_order(p, m, length, product);
            choices.push_back({modulus, modulus.bits(), work});
        }
        sort(choices.begin(), choices.end(), [](const Choice &a, const Choice &b) {
            return a.work * b.bits < b.work * a.bits;
        });
        Plan plan{t, {}};
        double found = 0, words = floor(bits / 64) + 1;
        double work = (double)t * (both_signs ? 2 : 1) * (15 + 2 * words * words);
        for (const Choice &choice : choices) {
            if (found >= bits) break;
            plan.moduli.push_back(choice.modulus);
            found += choice.bits, work += choice.work;
        }
        if (found >= bits && work < least) least = work, best = plan;
    }
    if (best.t == 0) throw EvalError(Failure::TooLarge, NO_PROOF);
    return best;
}

Plan kept_plan(double bits, const Candidate &c, bool both_signs) {
    static mutex lock;
    static map<tuple<int, size_t, bool>, Plan> kept;
    const tuple<int, size_t, bool> key{(int)ceil(bits), bit_length(c.n) / 8, both_signs};
    const lock_guard<mutex> guard(lock);
    const auto found = kept.find(key);
    if (found != kept.end()) return found->second;
    const double length = (double)(8 * get<1>(key)), words = floor((length + 69) / 64);
    return kept[key] = best_plan(ceil(bits), length, 4 + 0.8 * words * words, both_signs);
}

// All p that divide t need a q that shows that n^i can be used, see passes_jacobi_test, or n^(p-1) != 1 mod p^2 for p > 2.
bool powers_can_be_used(const Candidate &c, ll t, map<ll, bool> &powers) {
    for (auto [p, e] : factorize(t, c.limits)) {
        if (p > 2 && pow_mod(rest_of(c.n, p * p), p - 1, p * p) != 1) continue;
        const ll step = p == 2 ? 4 : 2 * p;
        for (ll q = step + 1; !powers[p]; q += step) {
            if (q > LARGEST_Q) no_luck();
            if (!is_prime(q) || t % (q - 1) == 0 || pow_mod(rest_of(c.n, q), (q - 1) / p, q) == 1) continue;
            const auto all = kept_jacobi_sums(q);
            for (const JacobiSums &sums : *all)
                if (sums.p == p && sums.m - sums.m / p <= LARGEST_DEGREE && !passes_jacobi_test(c, q, sums, powers)) return false;
        }
    }
    return true;
}

// ---- what is left ----

// Does r > 1 divide n? For an odd r: n times 1 / 2^64 mod r, as often as n has words, is 0 exactly if r divides n.
bool divides_exactly(const Words &r, const Words &n, Words &left) {
    if (r[0] % 2 == 0) return false;
    size_t size = r.size();
    while (size > 1 && r[size - 1] == 0) size--;
    if (size == 1 && r[0] == 1) return false;
    ull inverse = r[0];
    for (int i = 0; i < 5; i++) inverse *= 2 - r[0] * inverse;
    inverse = 0 - inverse;
    left.assign(n.begin(), n.end());
    left.resize(n.size() + size + 1);
    for (size_t i = 0; i < n.size(); i++) {  // adds multiples of r that make the lowest words 0
        const ull factor = left[i] * inverse;
        ull carry = 0;
        for (size_t j = 0; j < size || carry; j++) {
            const unsigned __int128 word = (unsigned __int128)factor * (j < size ? r[j] : 0) + left[i + j] + carry;
            left[i + j] = (ull)word;
            carry = (ull)(word >> 64);
        }
    }
    // what is left is below 2 r, or n / 2^(64 size) + r if r is short
    const auto high = left.begin() + (ptrdiff_t)n.size();
    if (all_of(high, left.end(), [](ull word) { return word == 0; })) return true;
    return left[n.size() + size] == 0 && equal(r.begin(), r.begin() + (ptrdiff_t)size, high);
}

}  // namespace

bool has_divisor_among_powers(const BigInt &number, const BigInt &modulus, const BigInt &other_sign, ll t, Limits &limits) {
    const Words n = words_of(number, limits);
    const LongOddModulus mod(modulus, limits);
    const size_t half = (bit_length(n) + 1) / 2;  // sqrt(n) < 2^half
    const auto residue = [&](const BigInt &x) {
        Words words = words_of(x % modulus, limits);
        words.resize(mod.size());
        return words;
    };
    const Words factor = mod.times(residue(number), mod.square);  // n 2^(64 size), so that reduce() gives x n
    Words left, one(mod.size());
    one[0] = 1;
    bool found = false;
    with_size(mod.size(), [&]<size_t SIZE>() {
        const size_t size = mod.size();
        Words sum(2 * size + 1);
        for (Words x : other_sign == BigInt(1) ? vector<Words>{one} : vector<Words>{one, residue(other_sign)}) {
            const Words start = x;
            for (ll i = 0; i < t && !found; i++) {
                limits.tick(10 + 2 * mod.work_of_product());
                if (bit_length(x) <= half) {
                    limits.tick((ll)(x.size() * n.size()));
                    found = divides_exactly(x, n, left);
                }
                fill(sum.begin(), sum.end(), 0);  // x = x n
                add_product<SIZE>(sum.data(), x.data(), factor.data(), size);
                reduce<SIZE>(x.data(), sum.data(), mod.n.data(), mod.factor(), size);
                if (x == start) break;  // n^i = 1
            }
        }
    });
    return found;
}

namespace {

// The x mod a b with x = 1 mod a and x = -1 mod b, for a and b without common factors
BigInt one_and_minus_one(const BigInt &a, const vector<PrimePower> &factors_of_b, Limits &limits) {
    if (factors_of_b.empty()) return 1;
    const BigInt b = product_of_powers(factors_of_b, limits);
    BigInt exponent = b;  // phi(b) - 1, so that a to this power is 1 / a mod b (Euler)
    for (const PrimePower &factor : factors_of_b) exponent = exponent / BigInt(factor.prime) * BigInt(factor.prime - 1);
    exponent -= BigInt(1);
    const LongOddModulus mod(b, limits);
    Words base = words_of(a % b, limits);
    base.resize(mod.size());
    const Words inverse = mod.plain(mod.power(mod.times(base, mod.square), words_of(exponent, limits)));
    return BigInt(2) * a * b + BigInt(1) - BigInt(2) * a * number_of(inverse);  // 1 / a mod b is below b
}

}  // namespace

bool prove_prime(const BigInt &number, Limits &limits, ll hint, bool use_factors) {
    const ProofWork count(limits);
    const Candidate c(number, limits);
    const double length = (double)bit_length(c.n), half = floor(length / 2) + 1;  // sqrt(n) < 2^half
    Words product = c.mod.one, inverse;
    SmallFactors factors;
    if (use_factors) {
        factors = small_factors(c, min(1000000LL, (ll)(length * length / 4)), hint);
        if (bits_of(factors.before) > half + 1) return fits_before(c, factors.before, product) && has_inverse(c, product, inverse);
        if (bits_of(factors.after) > half + 1) return fits_after(c, factors.after, product) && has_inverse(c, product, inverse);
        for (auto *side : {&factors.before, &factors.after}) side->erase(side->begin());  // the moduli below have to be odd
    }

    // Some q can divide n - 1 or n + 1. Then only the larger power of q is used, so there have to be more q.
    Plan plan;
    double missing = max(0.0, half - bits_of(factors.before) - bits_of(factors.after));
    for (double found = 0, wanted = missing; missing > 0; wanted += 8) {
        plan = kept_plan(wanted, c, !factors.after.empty());
        SmallFactors others = factors;
        erase_if(plan.moduli, [&](const PrimePower &modulus) {
            for (const auto *side : {&factors.before, &factors.after})
                for (const PrimePower &factor : *side)
                    if (factor.prime == modulus.prime && factor.exponent >= modulus.exponent) return true;
            return false;
        });
        for (auto *side : {&others.before, &others.after})
            erase_if(*side, [&](const PrimePower &factor) {
                return any_of(plan.moduli.begin(), plan.moduli.end(), [&](const PrimePower &q) { return q.prime == factor.prime; });
            });
        found = bits_of(plan.moduli) + bits_of(others.before) + bits_of(others.after);
        if (found >= half) {
            factors = others;
            break;
        }
    }

    if (!fits_before(c, factors.before, product) || !fits_after(c, factors.after, product)) return false;
    if (product != c.mod.one && !has_inverse(c, product, inverse)) return false;
    map<ll, bool> powers;
    for (const PrimePower &modulus : plan.moduli) {
        if (rest_of(c.n, modulus.prime) == 0) return false;
        const auto all = kept_jacobi_sums(modulus.prime);
        for (const JacobiSums &sums : *all)
            if (!passes_jacobi_test(c, modulus.prime, sums, powers)) return false;
    }
    if (plan.t && !powers_can_be_used(c, plan.t, powers)) return false;
    const BigInt first = product_of_powers(plan.moduli, limits) * product_of_powers(factors.before, limits);
    const BigInt modulus = first * product_of_powers(factors.after, limits);
    return !has_divisor_among_powers(number, modulus, one_and_minus_one(first, factors.after, limits), max(plan.t, 1LL), limits);
}

bool is_certainly_prime(const Num &n, Limits &limits) {
    const Primality found = primality(n, limits);
    return found == Primality::Prime || (found == Primality::Probable && prove_prime(n.to_big(), limits));
}
