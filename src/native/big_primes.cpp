// Tests for primes of any size. Up to 64 bits, is_prime in divisors.cpp is certain. Above that:
// - Up to 3.3 * 10^24, Miller-Rabin with the first 13 primes as bases is certain (Sorenson and Webster, Math. Comp. 86, 2017).
// - For larger numbers, the Baillie-PSW test: a strong test to base 2, and a strong Lucas test with Selfridge's parameters
//   (Baillie and Wagstaff, Math. Comp. 35, 1980). A number that fails it is composite. No composite number is known to pass,
//   but that isn't proven. prime_proofs.cpp proves that such a number is prime.
// - If the primes that divide n - 1 are known, Lucas's converse of Fermat's theorem is a proof: n is prime exactly when for
//   each of these primes q there is an a with a^(n-1) = 1 and a^((n-1)/q) != 1 mod n.

#include "native/long_modulus.hpp"
#include "num/big_math.hpp"

namespace {

// Can n be prime by the strong test to this base? n - 1 = 2^s d for an odd d: then a^d = 1, or a^(2^r d) = -1 for an r < s.
bool passes_strong_test(const LongOddModulus &mod, ll base) {
    Words even = mod.n;
    even[0]--;
    const size_t s = trailing_zeros(even);
    const Words minus_one = mod.minus(Words(mod.n.size()), mod.one);
    Words x = mod.power(mod.from(base), shifted(even, s));
    if (x == mod.one || x == minus_one) return true;
    for (size_t r = 1; r < s; r++) {
        x = mod.times(x, x);
        if (x == minus_one) return true;
    }
    return false;
}

// The Jacobi symbol (a / n) for a small odd a and a large odd n > 0, by quadratic reciprocity
int symbol(ll a, const BigInt &n) {
    const ll size = llabs(a), n_mod_4 = Num(n % 4).small();
    int result = size == 1 ? 1 : jacobi(Num(n % size).small(), size);
    if (size % 4 == 3 && n_mod_4 == 3) result = -result;
    if (a < 0 && n_mod_4 == 3) result = -result;
    return result;
}

// The strong Lucas test with P = 1 and Q = (1 - D) / 4, for the first D of 5, -7, 9, -11, ... with (D / n) = -1. With
// n + 1 = 2^s d for an odd d, a prime n divides U(d) or a V(2^r d) with r < s.
bool passes_lucas_test(const BigInt &number, const LongOddModulus &mod, Limits &limits) {
    ll d = 5;
    for (int i = 0; symbol(d, number) != -1; i++) {
        if (symbol(d, number) == 0 && BigInt(llabs(d)) < number) return false;  // they have a common factor
        if (i == 10) {  // a square has no such D
            const BigInt root = big_root(number, 2, limits);
            if (root * root == number) return false;
        }
        d = d > 0 ? -d - 2 : -d + 2;
    }
    const ll q = (1 - d) / 4;
    Words above = words_of(number + BigInt(1), limits);
    const size_t s = trailing_zeros(above);
    above = shifted(above, s);
    const Words big_d = mod.from(d), big_q = mod.from(q);
    Words u = mod.one, v = mod.one, q_power = big_q;  // U(k), V(k) and Q^k, for the first bits k of d
    for (size_t i = bit_length(above) - 1; i-- > 0;) {
        u = mod.times(u, v);
        v = mod.minus(mod.times(v, v), mod.plus(q_power, q_power));
        q_power = mod.times(q_power, q_power);
        if (!bit(above, i)) continue;
        const Words next = mod.half(mod.plus(u, v));
        v = mod.half(mod.plus(mod.times(big_d, u), v));
        u = next;
        q_power = mod.times(q_power, big_q);
    }
    if (is_zero(u) || is_zero(v)) return true;
    for (size_t r = 1; r < s; r++) {
        v = mod.minus(mod.times(v, v), mod.plus(q_power, q_power));
        if (is_zero(v)) return true;
        q_power = mod.times(q_power, q_power);
    }
    return false;
}

bool has_small_factor(const BigInt &n) {  // n > 10^18
    static const vector<vector<ll>> GROUPS = [] {  // primes whose product is below 2^32
        vector<vector<ll>> groups(1);
        for (ll p = 2, product = 1; p < 500; p = next_prime(p)) {
            if (product * p >= 1LL << 32) groups.emplace_back(), product = 1;
            groups.back().push_back(p);
            product *= p;
        }
        return groups;
    }();
    for (const vector<ll> &group : GROUPS) {
        ll product = 1;
        for (ll p : group) product *= p;
        const ll rest = Num(n % product).small();
        for (ll p : group)
            if (rest % p == 0) return true;
    }
    return false;
}

}  // namespace

Primality primality(const Num &n, Limits &limits) {
    if (n.is_small()) {
        limits.tick(500);
        return is_prime(n.small()) ? Primality::Prime : Primality::Composite;
    }
    if (n.sign() < 0) return Primality::Composite;
    const BigInt number = n.to_big();
    limits.tick(20 * (ll)n.limbs() * 20);
    if (has_small_factor(number)) return Primality::Composite;
    const LongOddModulus mod(number, limits);
    if (!passes_strong_test(mod, 2)) return Primality::Composite;
    static const BigInt CERTAIN("3317044064679887385961981");
    if (number < CERTAIN) {
        for (ll base : {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41})
            if (!passes_strong_test(mod, base)) return Primality::Composite;
        return Primality::Prime;
    }
    return passes_lucas_test(number, mod, limits) ? Primality::Probable : Primality::Composite;
}

bool is_prime_with_factors(const Num &n, const vector<ll> &primes, Limits &limits) {
    if (n.is_small()) return is_prime(n.small());
    const BigInt number = n.to_big();
    if (has_small_factor(number)) return false;
    const LongOddModulus mod(number, limits);
    if (!passes_strong_test(mod, 2)) return false;
    const BigInt before = number - BigInt(1);
    const Words all = words_of(before, limits);
    for (ll q : primes) {
        const Words part = words_of(before / BigInt(q), limits);
        for (ll a = 2;; a = next_prime(a)) {
            const Words base = mod.from(a);
            if (mod.power(base, all) != mod.one) return false;  // Fermat
            if (mod.power(base, part) != mod.one) break;
        }
    }
    return true;
}
