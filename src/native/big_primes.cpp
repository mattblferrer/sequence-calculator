// Tests for primes of any size. Up to 64 bits, is_prime in divisors.cpp is certain. Above that:
// - Up to 3.3 * 10^24, Miller-Rabin with the first 13 primes as bases is certain (Sorenson and Webster, Math. Comp. 86, 2017).
// - For larger numbers, the Baillie-PSW test: a strong test to base 2, and a strong Lucas test with Selfridge's parameters
//   (Baillie and Wagstaff, Math. Comp. 35, 1980). A number that fails it is composite. No composite number is known to pass,
//   but that isn't proven.
// - If the primes that divide n - 1 are known, Lucas's converse of Fermat's theorem is a proof: n is prime exactly when for
//   each of these primes q there is an a with a^(n-1) = 1 and a^((n-1)/q) != 1 mod n.

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using Words = vector<ull>;  // the least significant first

Words words_of(const BigInt &n, Limits &limits) {
    vector<ll> halves = to_base(n, 1LL << 32, limits);
    while (halves.size() > 2 && halves.back() == 0) halves.pop_back();
    if (halves.size() % 2) halves.push_back(0);
    Words words;
    for (size_t i = 0; i < halves.size(); i += 2) words.push_back((ull)halves[i] | (ull)halves[i + 1] << 32);
    while (words.size() > 1 && words.back() == 0) words.pop_back();
    return words;
}

bool is_zero(const Words &a) { return all_of(a.begin(), a.end(), [](ull word) { return word == 0; }); }

bool bit(const Words &a, size_t i) { return a[i / 64] >> (i % 64) & 1; }

size_t bit_length(const Words &a) {
    size_t length = 64 * a.size();
    while (length && !bit(a, length - 1)) length--;
    return length;
}

// a / 2^shift
Words shifted(Words a, size_t shift) {
    const size_t whole = shift / 64, rest = shift % 64;
    a.erase(a.begin(), a.begin() + (ptrdiff_t)whole);
    for (size_t i = 0; rest && i < a.size(); i++)
        a[i] = a[i] >> rest | (i + 1 < a.size() ? a[i + 1] << (64 - rest) : 0);
    return a;
}

size_t trailing_zeros(const Words &a) {  // a > 0
    size_t zeros = 0;
    while (!bit(a, zeros)) zeros++;
    return zeros;
}

// Arithmetic modulo an odd n > 1 of several words, as in the class OddModulus: a number x stands for x 2^(64 size) mod n.
class LongOddModulus {
public:
    LongOddModulus(const BigInt &number, Limits &limits): limits(limits), n(words_of(number, limits)), size(n.size()) {
        inverse = n[0];
        for (int i = 0; i < 5; i++) inverse *= 2 - n[0] * inverse;
        inverse = 0 - inverse;
        one = words_of(big_pow(2, 64 * (ll)size, limits) % number, limits);
        one.resize(size);
    }

    Words from(ll x) const {  // a small x, also negative
        Words result(size), power = one;
        for (ull left = x < 0 ? 0 - (ull)x : (ull)x; left; left >>= 1, power = plus(power, power))
            if (left & 1) result = plus(result, power);
        return x < 0 ? minus(Words(size), result) : result;
    }

    Words plus(const Words &a, const Words &b) const {
        Words sum(size);
        ull carry = 0;
        for (size_t i = 0; i < size; i++) {
            const unsigned __int128 word = (unsigned __int128)a[i] + b[i] + carry;
            sum[i] = (ull)word;
            carry = (ull)(word >> 64);
        }
        if (carry || !less(sum, n)) subtract(sum, n);
        return sum;
    }

    Words minus(const Words &a, const Words &b) const {
        Words difference = a;
        if (subtract(difference, b)) add(difference, n);
        return difference;
    }

    Words half(Words a) const {  // the x with 2x = a
        const ull carry = a[0] & 1 ? add(a, n) : 0;
        a = shifted(std::move(a), 1);
        a[size - 1] |= carry << 63;
        return a;
    }

    // One word of a at a time: adds a[i] b, and the multiple of n that makes the lowest word 0, and drops that word.
    Words times(const Words &a, const Words &b) const {
        limits.tick(5 + 2 * (ll)(size * size));
        Words t(size + 2);
        for (size_t i = 0; i < size; i++) {
            unsigned __int128 word = 0;
            for (size_t j = 0; j < size; j++) {
                word += (unsigned __int128)a[i] * b[j] + t[j];
                t[j] = (ull)word;
                word >>= 64;
            }
            word += t[size];
            t[size] = (ull)word;
            t[size + 1] = (ull)(word >> 64);
            const ull factor = t[0] * inverse;
            word = ((unsigned __int128)factor * n[0] + t[0]) >> 64;
            for (size_t j = 1; j < size; j++) {
                word += (unsigned __int128)factor * n[j] + t[j];
                t[j - 1] = (ull)word;
                word >>= 64;
            }
            word += t[size];
            t[size - 1] = (ull)word;
            t[size] = t[size + 1] + (ull)(word >> 64);
        }
        const bool above = t[size];
        t.resize(size);
        if (above || !less(t, n)) subtract(t, n);
        return t;
    }

    Words power(const Words &a, const Words &exponent) const {
        Words result = one;
        for (size_t i = bit_length(exponent); i-- > 0;) {
            result = times(result, result);
            if (bit(exponent, i)) result = times(result, a);
        }
        return result;
    }

    Limits &limits;
    Words n, one;

private:
    size_t size;
    ull inverse;  // -1 / n mod 2^64

    static bool less(const Words &a, const Words &b) {
        return lexicographical_compare(a.rbegin(), a.rend(), b.rbegin(), b.rend());
    }
    static ull add(Words &a, const Words &b) {  // a += b, and returns the carry
        ull carry = 0;
        for (size_t i = 0; i < a.size(); i++) {
            const unsigned __int128 word = (unsigned __int128)a[i] + b[i] + carry;
            a[i] = (ull)word;
            carry = (ull)(word >> 64);
        }
        return carry;
    }
    static bool subtract(Words &a, const Words &b) {  // a -= b, and returns whether it borrowed
        ull borrow = 0;
        for (size_t i = 0; i < a.size(); i++) {
            const unsigned __int128 word = (unsigned __int128)a[i] - b[i] - borrow;
            a[i] = (ull)word;
            borrow = (ull)(word >> 64) & 1;
        }
        return borrow;
    }
};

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
