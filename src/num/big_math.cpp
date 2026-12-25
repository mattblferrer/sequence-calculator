#include "num/big_math.hpp"

#include <cmath>

BigInt big_mul(const BigInt &a, const BigInt &b, Limits &limits) {
    limits.check_digits((double)a.size() + b.size() - 1);
    limits.tick(1 + (ll)a.a.size() + (ll)b.a.size());
    return a * b;
}

BigInt big_pow(BigInt base, ll exponent, Limits &limits) {
    BigInt result = 1;
    while (true) {
        if (exponent % 2) result = big_mul(result, base, limits);
        exponent /= 2;
        if (exponent == 0) return result;
        base = big_mul(base, base, limits);
    }
}

BigInt big_gcd(BigInt a, BigInt b, Limits &limits) {
    a = a.abs_val();
    b = b.abs_val();
    while (!b.is_zero()) {
        limits.tick(1 + (ll)a.a.size());
        BigInt rest = a % b;
        a = std::move(b);
        b = std::move(rest);
    }
    return a;
}

double log10_abs(const BigInt &a) {
    double top = 0;  // the three highest limbs hold at least 19 digits, more than a double can
    int used = min((int)a.a.size(), 3);
    for (int i = 1; i <= used; i++) top = top * BigInt::BASE + a.a[a.a.size() - i];
    return log10(top) + (double)(a.a.size() - used) * BigInt::BASE_DIGITS;
}

// Newton's method, starting slightly above the root; from there it only goes down until it reaches the floor.
BigInt big_root(const BigInt &a, ll k, Limits &limits) {
    if (a.is_zero() || k == 1) return a;
    double digits = log10_abs(a);
    if ((double)k * log10(2.0) > digits + 1e-6) return 1;  // a < 2^k

    // 10^(digits / k), rounded up by one part in 10^7, which is far more than the error in these doubles
    double target = digits / (double)k;
    int zeros = max(0, (int)target - 14);
    BigInt x = BigInt((ll)(pow(10.0, target - zeros) * (1 + 1e-7)) + 1);
    if (zeros) x = x * big_pow(10, zeros, limits);

    while (true) {
        limits.check_time();
        BigInt quotient;  // a / x^(k - 1); it stays 0 if the power is clearly larger than a
        if (log10_abs(x) * (double)(k - 1) < digits + 1) quotient = a / big_pow(x, k - 1, limits);
        BigInt next = (x * (k - 1) + quotient) / k;
        if (next >= x) return x;
        x = std::move(next);
    }
}

ll big_log(const BigInt &a, const BigInt &base, Limits &limits) {
    if (a < base) return 0;
    ll e = (ll)(log10_abs(a) / log10_abs(base));  // right, or off by one
    BigInt power = big_pow(base, max(e - 1, 0LL), limits);
    e = max(e - 1, 0LL);
    while (true) {
        limits.tick(1 + (ll)a.a.size());
        power = power * base;
        if (power > a) return e;
        e++;
    }
}

BigInt product_range(const BigInt &first, ll count, Limits &limits) {
    if (count <= 0) return 1;
    if (count <= 8) {
        BigInt result = first;
        for (ll i = 1; i < count; i++) result = big_mul(result, first + BigInt(i), limits);
        return result;
    }
    // halves of similar size let the fast multiplication do its work
    ll half = count / 2;
    BigInt low = product_range(first, half, limits);
    return big_mul(low, product_range(first + BigInt(half), count - half, limits), limits);
}

BigInt binomial(const BigInt &n, ll k, Limits &limits) {
    if (n < BigInt(k) * 2) k = (n - BigInt(k)).to_ll();
    if (k == 0) return 1;
    // binomial(n, k) >= (n / k)^k, so this rejects hopeless sizes before doing any work
    limits.check_digits((double)k * (log10_abs(n) - log10((double)k)));
    if (k <= 100) {
        BigInt result = 1;
        for (ll i = 0; i < k; i++) result = big_mul(result, n - BigInt(i), limits) / (i + 1);
        return result;
    }
    // Split by primes instead of dividing by k! when n is small enough to sieve: no intermediate is ever too large.
    if (n <= BigInt(20000000)) {
        int top = (int)n.to_ll(), m = (int)k;
        vector<bool> composite(top + 1);
        vector<BigInt> factors;
        BigInt chunk = 1;
        for (int p = 2; p <= top; p++) {
            if (p % 4096 == 0) limits.tick(4096);
            if (composite[p]) continue;
            for (ll j = (ll)p * p; j <= top; j += p) composite[j] = true;
            // Legendre: the exponent of p in n! / (k! (n - k)!)
            for (ll q = p; q <= top; q *= p) {
                if (top / q - m / q - (top - m) / q > 0) chunk *= (ll)p;
            }
            if (chunk.a.size() >= 8) {
                factors.push_back(chunk);
                chunk = 1;
            }
        }
        factors.push_back(chunk);
        while (factors.size() > 1) {  // multiply neighbors, so both sides stay about the same length
            vector<BigInt> next;
            for (size_t i = 0; i + 1 < factors.size(); i += 2) next.push_back(big_mul(factors[i], factors[i + 1], limits));
            if (factors.size() % 2) next.push_back(factors.back());
            factors = std::move(next);
        }
        return factors[0];
    }
    // here the product on top is longer than the result, so it can pass the digit limit a little early
    return product_range(n - BigInt(k - 1), k, limits) / product_range(1, k, limits);
}

ll remove_factor(BigInt &a, const BigInt &b, Limits &limits) {
    limits.tick(1 + (ll)a.a.size());
    BigInt quotient, rest;
    BigInt::divmod(a, b, quotient, rest);
    if (!rest.is_zero()) return 0;
    a = std::move(quotient);
    // now remove b^2 as often as possible, then at most one more b is left
    ll count = 1;
    if (2 * (ll)b.a.size() - 1 <= (ll)a.a.size()) count += 2 * remove_factor(a, b * b, limits);
    while (true) {
        BigInt::divmod(a, b, quotient, rest);
        if (!rest.is_zero()) return count;
        a = std::move(quotient);
        count++;
    }
}

// writes the 2^level digits of x < base^(2^level) to out[pos...], where powers[i] = base^(2^i)
static void split_digits(BigInt x, int level, ll base, const vector<BigInt> &powers, vector<ll> &out, size_t pos,
                         Limits &limits) {
    limits.tick(1 + (ll)x.a.size());
    if (level == 0 || x.a.size() <= 30) {
        for (; !x.is_zero(); pos++) {
            out[pos] = x.mod_small(base);
            x /= base;
        }
        return;
    }
    BigInt high, low;
    BigInt::divmod(x, powers[level - 1], high, low);
    split_digits(std::move(low), level - 1, base, powers, out, pos, limits);
    split_digits(std::move(high), level - 1, base, powers, out, pos + ((size_t)1 << (level - 1)), limits);
}

vector<ll> to_base(const BigInt &a, ll base, Limits &limits) {
    vector<BigInt> powers{BigInt(base)};
    while (powers.back() <= a) {
        limits.tick(1 + (ll)a.a.size());
        powers.push_back(powers.back() * powers.back());
    }
    int level = (int)powers.size() - 1;  // a < base^(2^level)
    vector<ll> digits((size_t)1 << level);
    split_digits(a, level, base, powers, digits, 0, limits);
    return digits;
}

BigInt from_base(const vector<ll> &digits, ll base, Limits &limits) {
    vector<BigInt> parts(digits.begin(), digits.end());
    if (parts.empty()) return 0;
    for (BigInt power = base; parts.size() > 1; power = power * power) {
        vector<BigInt> next;
        for (size_t i = 0; i < parts.size(); i += 2) {
            limits.tick(1 + (ll)power.a.size());
            next.push_back(i + 1 < parts.size() ? parts[i] + parts[i + 1] * power : parts[i]);
        }
        parts = std::move(next);
        if (parts.size() == 1) break;  // skip one last, useless squaring
    }
    return parts[0];
}

BigInt digit_sum(const BigInt &a, const BigInt &base, Limits &limits) {
    if (base == BigInt(10)) {
        ll sum = 0;
        for (int limb : a.a)
            for (; limb; limb /= 10) sum += limb % 10;
        return sum;
    }
    if (base > BigInt(1000000000)) {  // few digits, and each may be large
        BigInt rest = a, sum = 0, quotient, digit;
        while (!rest.is_zero()) {
            limits.tick(1 + (ll)rest.a.size());
            BigInt::divmod(rest, base, quotient, digit);
            sum += digit;
            rest = std::move(quotient);
        }
        return sum;
    }
    // work in the largest power of the base up to 10^9, then take those blocks apart
    ll small = base.to_ll(), block = small;
    while (block * small <= 1000000000) block *= small;
    BigInt sum = 0;
    ll part = 0;
    for (ll digits : to_base(a, block, limits)) {
        for (; digits; digits /= small) part += digits % small;
        if (part > (1LL << 61)) sum += BigInt(part), part = 0;
    }
    return sum + BigInt(part);
}

BigInt bitwise(const BigInt &a, const BigInt &b, BitOp op, Limits &limits) {
    const ll WORD = 1LL << 30, ONES = WORD - 1;
    // In two's complement a negative x has the inverted bits of -x - 1 = |x| - 1.
    auto words = [&](const BigInt &x) {
        return x.sign < 0 ? to_base(x.abs_val() - BigInt(1), WORD, limits) : to_base(x, WORD, limits);
    };
    vector<ll> x = words(a), y = words(b);
    size_t length = max(x.size(), y.size());
    x.resize(length);
    y.resize(length);
    ll flip_x = a.sign < 0 ? ONES : 0, flip_y = b.sign < 0 ? ONES : 0;
    auto apply = [&](ll u, ll v) { return op == BitOp::And ? u & v : op == BitOp::Or ? u | v : u ^ v; };
    ll flip = apply(flip_x, flip_y);  // the sign bits of the result
    vector<ll> result(length);
    for (size_t i = 0; i < length; i++) result[i] = apply(x[i] ^ flip_x, y[i] ^ flip_y) ^ flip;
    BigInt magnitude = from_base(result, WORD, limits);
    return flip ? -(magnitude + BigInt(1)) : magnitude;
}
