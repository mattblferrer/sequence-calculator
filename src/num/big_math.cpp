#include "num/big_math.hpp"

#include <cmath>

BigInt big_mul(const BigInt &a, const BigInt &b, Limits &limits) {
    limits.check_digits((double)a.size() + b.size() - 1);
    tick_product((ll)a.a.size(), (ll)b.a.size(), limits);
    return a * b;
}

void tick_product(ll x, ll y, Limits &limits) {
    // what the multiplication in big_integer.hpp costs: limb by limb if one factor is short, otherwise by NTT, which
    // takes about 2 to 4 times as long for each unit of (x + y) log2(x + y) as one old limb product
    limits.tick(1 + (min(x, y) <= 100 ? (x * y + 2) / 3 : 4 * (x + y) * (ll)std::log2((double)(x + y))));
}

void tick_division(const BigInt &a, const BigInt &b, Limits &limits) {
    tick_division((ll)a.a.size(), (ll)b.a.size(), limits);
}

void tick_division(ll x, ll y, Limits &limits) {
    // limb by limb if the divisor or the quotient is short, otherwise by Newton's method. That takes about 7 to 12
    // times as long as a limb product for each unit of (3x - 2y) log2(x + y): a long quotient costs more.
    if (x < y) return limits.tick();
    limits.tick(1 + (min(y, x - y + 1) <= 64 ? y * (x - y + 1) : 12 * (3 * x - 2 * y) * (ll)std::log2((double)(x + y))));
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

// ---- Lehmer's version of Euclid's algorithm ----
// Knuth, "The Art of Computer Programming", volume 2, section 4.5.2, algorithm L. The quotients are nearly always small,
// and the first digits of a and b already tell what they are, for as long as rounding them can't matter.

// The first 18 digits of the larger number a, and the digits of x at the same places
static pair<ll, ll> leading_digits(const BigInt &a, const BigInt &b) {
    ll factor = 1;  // moves the digits up, so that the highest limb is full
    while (a.a.back() * factor * 10 < BigInt::BASE) factor *= 10;
    const size_t top = a.a.size() - 1;
    auto digits = [&](const BigInt &x) {
        auto limb = [&](size_t i) { return i < x.a.size() ? (ll)x.a[i] : 0LL; };
        const ll low = top >= 2 ? limb(top - 2) : 0;
        return (limb(top) * BigInt::BASE + limb(top - 1)) * factor + low / (BigInt::BASE / factor);
    };
    return {digits(a), digits(b)};
}

EuclidSteps euclid_steps(const BigInt &a, const BigInt &b, vector<ll> *quotients) {
    EuclidSteps now;
    if (a.a.size() < 2 || b.a.size() + 1 < a.a.size()) return now;
    auto [high, low] = leading_digits(a, b);
    while (low + now.r != 0 && low + now.s != 0) {
        const ll quotient = (high + now.p) / (low + now.r);
        if (quotient != (high + now.q) / (low + now.s)) break;
        const __int128 r = now.p - (__int128)quotient * now.r, s = now.q - (__int128)quotient * now.s;
        if (max(r < 0 ? -r : r, s < 0 ? -s : s) >= BigInt::BASE) break;
        now = {now.r, now.s, (ll)r, (ll)s};
        if (quotients) quotients->push_back(quotient);
        const ll rest = high - quotient * low;
        high = low;
        low = rest;
    }
    return now;
}

void EuclidSteps::apply(BigInt &a, BigInt &b, Limits &limits) const {
    const size_t size = max(a.a.size(), b.a.size());
    limits.tick(20 + 8 * (ll)size);  // with the steps that led to it
    auto combined = [&](ll x, ll y) {
        x *= a.sign;
        y *= b.sign;
        BigInt result;
        result.a.reserve(size + 2);
        for (int sign : {1, -1}) {  // the second time only if the result is negative
            result.a.clear();
            ll carry = 0;
            for (size_t i = 0; i < size || carry > 0; i++) {
                if (i < a.a.size()) carry += sign * x * a.a[i];
                if (i < b.a.size()) carry += sign * y * b.a[i];
                ll digit = carry % BigInt::BASE;
                if (digit < 0) digit += BigInt::BASE;
                carry = (carry - digit) / BigInt::BASE;
                result.a.push_back((int)digit);
            }
            result.sign = sign;
            if (carry == 0) break;
        }
        result.trim();
        return result;
    };
    BigInt next = combined(p, q);
    b = combined(r, s);
    a = std::move(next);
}

namespace {
struct Matrix {  // the product of {{q, 1}, {1, 0}} over some quotients q, which takes a and b after these steps to those before
    BigInt a = 1, b = 0, c = 0, d = 1;
    bool negative = false;  // the sign of the determinant, 1 or -1

    void append(const BigInt &q) {
        tie(a, b) = make_pair(a * q + b, a);
        tie(c, d) = make_pair(c * q + d, c);
        negative = !negative;
    }
    void append(const Matrix &m, Limits &limits) {
        *this = {big_mul(a, m.a, limits) + big_mul(b, m.c, limits), big_mul(a, m.b, limits) + big_mul(b, m.d, limits),
                 big_mul(c, m.a, limits) + big_mul(d, m.c, limits), big_mul(c, m.b, limits) + big_mul(d, m.d, limits),
                 negative != m.negative};
    }
};
}  // namespace

static constexpr size_t LONG_ENOUGH = 400;  // limbs, from where splitting the numbers is faster than Lehmer alone

// a * x + b * y for non-negative a, b and 0 <= x, y < BASE
static BigInt linear_combine(const BigInt &a, ll x, const BigInt &b, ll y) {
    const size_t n = max(a.a.size(), b.a.size());
    BigInt res;
    res.a.reserve(n + 2);
    ull carry = 0;
    for (size_t i = 0; i < n || carry > 0; i++) {
        if (i < a.a.size()) carry += (ull)x * a.a[i];
        if (i < b.a.size()) carry += (ull)y * b.a[i];
        res.a.push_back((int)(carry % BigInt::BASE));
        carry /= BigInt::BASE;
    }
    res.trim();
    return res;
}

// Multiplies matrix on the right by the inverse of steps, which is {{s, -q}, {-r, p}} or its negative.
static void append_euclid_steps(Matrix &matrix, const EuclidSteps &steps, Limits &limits) {
    limits.tick(4 * (1 + (ll)matrix.a.a.size()));
    const bool odd = steps.q > 0;  // q alternates sign with each step: positive after an odd number of steps
    const ll sign = odd ? -1 : 1, x = sign * steps.s, y = -sign * steps.q, z = -sign * steps.r, w = sign * steps.p;
    BigInt na = linear_combine(matrix.a, x, matrix.b, z), nb = linear_combine(matrix.a, y, matrix.b, w);
    BigInt nc = linear_combine(matrix.c, x, matrix.d, z), nd = linear_combine(matrix.c, y, matrix.d, w);
    matrix.a = std::move(na), matrix.b = std::move(nb), matrix.c = std::move(nc), matrix.d = std::move(nd);
    matrix.negative ^= odd;
}

// The lowest "count" limbs of non-negative x
static BigInt low_limbs(const BigInt &x, size_t count) {
    BigInt res;
    const size_t n = min(count, x.a.size());
    res.a.assign(x.a.begin(), x.a.begin() + (ptrdiff_t)n);
    res.trim();
    return res;
}

// Applies steps^-1 to (a, b) using the already-transformed top limbs (r_a, r_b) = steps^-1 * (a >> unused, b >> unused).
// Multiplying only by the low "unused" limbs cuts the operand sizes roughly in half.
static pair<BigInt, BigInt> apply_steps_split(const BigInt &a, const BigInt &b, const BigInt &r_a, const BigInt &r_b,
                                              int unused, const Matrix &steps, Limits &limits) {
    const BigInt a_lo = low_limbs(a, (size_t)unused), b_lo = low_limbs(b, (size_t)unused);
    BigInt err_a = big_mul(steps.d, a_lo, limits) - big_mul(steps.b, b_lo, limits);
    BigInt err_b = big_mul(steps.a, b_lo, limits) - big_mul(steps.c, a_lo, limits);
    if (steps.negative) err_a = -err_a, err_b = -err_b;
    return {r_a.shift(unused) + err_a, r_b.shift(unused) + err_b};
}

// One division, or several steps at once. b > 0. The matrix can be empty.
static void short_steps(BigInt &a, BigInt &b, vector<Num> &quotients, Matrix *matrix, Limits &limits) {
    vector<ll> found;
    if (const EuclidSteps steps = a < b ? EuclidSteps() : euclid_steps(a, b, &found); steps.q != 0) {
        steps.apply(a, b, limits);
        quotients.insert(quotients.end(), found.begin(), found.end());
        if (matrix) append_euclid_steps(*matrix, steps, limits);
        return;
    }
    tick_division(a, b, limits);
    BigInt quotient, rest;
    BigInt::divmod(a, b, quotient, rest);
    if (rest.sign < 0) {  // only for the first quotient of a negative number
        quotient -= BigInt(1);
        rest += b;
    }
    if (matrix) matrix->append(quotient);
    quotients.push_back(std::move(quotient));
    a = std::move(b);
    b = std::move(rest);
}

// Takes steps until b has about half as many limbs as a, for a > b >= 0. The first half of the limbs decides the first half
// of these steps (Knuth and Schoenhage). At the end of that, some can be wrong. All are right exactly if a > b >= 0 still
// holds for the whole numbers, at the end and so also after each step before, because then every quotient was the only
// possible one. Only builds "out" when it is not null, so the top level skips matrix-matrix multiplications.
static void half_of_the_steps(BigInt &a, BigInt &b, vector<Num> &quotients, Matrix *out, Limits &limits) {
    Matrix matrix;
    const size_t end = a.a.size() / 2 + 1, initial_half = a.a.size() / 2 + 2;
    while (b.a.size() > end) {
        const size_t size = a.a.size();
        if (size < LONG_ENOUGH || b.a.size() + 5 < size || 2 * (size - end) < LONG_ENOUGH / 2) {
            short_steps(a, b, quotients, out ? &matrix : nullptr, limits);
            continue;
        }
        const size_t take = min(2 * (size - end) + 2, min(initial_half, size - 4));
        const int unused = (int)(size - take);
        BigInt first_a = a.shift(-unused), first_b = b.shift(-unused);
        vector<Num> found;
        Matrix steps;
        half_of_the_steps(first_a, first_b, found, &steps, limits);
        auto [next_a, next_b] = apply_steps_split(a, b, first_a, first_b, unused, steps, limits);
        const auto is_wrong = [&] {
            if (next_b.sign < 0 || next_a <= next_b) return true;
            return next_b.is_zero() && found.back() == Num(1);  // before this step, both numbers were the same
        };
        while (!found.empty() && is_wrong()) {  // takes the last step back
            const BigInt q = found.back().to_big();
            found.pop_back();
            tie(next_a, next_b) = make_pair(next_a * q + next_b, next_a);
            tie(steps.a, steps.b) = make_pair(steps.b, steps.a - steps.b * q);
            tie(steps.c, steps.d) = make_pair(steps.d, steps.c - steps.d * q);
            steps.negative = !steps.negative;
        }
        if (found.empty()) {
            short_steps(a, b, quotients, out ? &matrix : nullptr, limits);
            continue;
        }
        a = std::move(next_a);
        b = std::move(next_b);
        if (out) matrix.append(steps, limits);
        quotients.insert(quotients.end(), found.begin(), found.end());
    }
    if (out) *out = std::move(matrix);
}

vector<Num> euclid_quotients(BigInt a, BigInt b, size_t most, Limits &limits) {
    vector<Num> quotients;
    while (quotients.size() < most && !b.is_zero()) {
        const bool similar = b.a.size() > a.a.size() / 2 + 1;  // otherwise there would be no step
        if (a.sign > 0 && b < a && similar && b.a.size() >= LONG_ENOUGH) half_of_the_steps(a, b, quotients, nullptr, limits);
        else short_steps(a, b, quotients, nullptr, limits);
    }
    return quotients;
}

// Whether a - b >= BASE^end for a >= b >= 0, without allocating a - b
static bool diff_at_least(const BigInt &a, const BigInt &b, size_t end) {
    if (a.a.size() <= end) return false;
    auto limb = [](const BigInt &x, size_t i) { return i < x.a.size() ? x.a[i] : 0; };
    size_t i = a.a.size();
    while (i > end && limb(a, i - 1) == limb(b, i - 1)) i--;
    if (i == end) return false;
    // Now a[i - 1] > b[i - 1]. Check whether (a >> end) - (b >> end) == 1.
    if (limb(a, i - 1) > limb(b, i - 1) + 1) return true;
    for (size_t j = i - 1; j > end; j--)
        if (limb(a, j - 1) != 0 || limb(b, j - 1) != BigInt::BASE - 1) return true;
    for (size_t j = end; j-- > 0;)
        if (limb(a, j) != limb(b, j)) return limb(a, j) > limb(b, j);
    return true;
}

// Guarded Euclid step for half-GCD without quotients (Moeller): keeps a >= b >= BASE^end.
// Returns false once a - b < BASE^end, where no further step can keep both numbers >= BASE^end.
static bool guarded_step(BigInt &a, BigInt &b, size_t end, Matrix *matrix, Limits &limits) {
    if (!diff_at_least(a, b, end)) return false;
    if (const EuclidSteps steps = euclid_steps(a, b); steps.q != 0) {
        // Check r * a + s * b first; if it stays >= BASE^end, apply without copying a and b.
        const size_t size = max(a.a.size(), b.a.size());
        auto combine = [&](ll x, ll y) {
            BigInt result;
            result.a.reserve(size + 1);
            ll carry = 0;
            for (size_t i = 0; i < size || carry > 0; i++) {
                if (i < a.a.size()) carry += x * a.a[i];
                if (i < b.a.size()) carry += y * b.a[i];
                ll digit = carry % BigInt::BASE;
                if (digit < 0) digit += BigInt::BASE;
                carry = (carry - digit) / BigInt::BASE;
                result.a.push_back((int)digit);
            }
            result.trim();
            return result;
        };
        limits.tick(20 + 8 * (ll)size);
        BigInt nb = combine(steps.r, steps.s);
        if (nb.a.size() > end) {
            a = combine(steps.p, steps.q);
            b = std::move(nb);
            if (matrix) append_euclid_steps(*matrix, steps, limits);
            return true;
        }
    }
    tick_division(a, b, limits);
    BigInt q, r;
    BigInt::divmod(a, b, q, r);
    if (r.a.size() > end) {
        if (matrix) matrix->append(q);
        a = std::move(b);
        b = std::move(r);
        return true;
    }
    if (q > BigInt(1)) {
        q -= BigInt(1);
        a = r + b;  // a >= b >= BASE^end and a - b = r < BASE^end
        if (matrix) {
            matrix->b += big_mul(matrix->a, q, limits);
            matrix->d += big_mul(matrix->c, q, limits);
        }
    }
    return false;
}

// Half-GCD without collecting quotients (Moeller, "On Schoenhage's algorithm and subquadratic integer GCD computation"):
// reduces a >= b >= BASE^end (where end = a.a.size() / 2 + 1) until a - b < BASE^end. Because both remainders stay
// >= BASE^end, the recursive matrix never causes a negative remainder or needs a rollback.
static void hgcd(BigInt &a, BigInt &b, Matrix *out, Limits &limits) {
    Matrix matrix;
    const size_t end = a.a.size() / 2 + 1, initial_half = a.a.size() / 2 + 2;
    while (b.a.size() > end) {
        const size_t size = a.a.size();
        if (size < LONG_ENOUGH || b.a.size() + 5 < size || 2 * (size - end) < LONG_ENOUGH / 2) {
            if (!guarded_step(a, b, end, out ? &matrix : nullptr, limits)) break;
            continue;
        }
        const size_t take = min(2 * (size - end), min(initial_half, size - 4));
        const int unused = (int)(size - take);
        BigInt first_a = a.shift(-unused), first_b = b.shift(-unused);
        Matrix steps;
        hgcd(first_a, first_b, &steps, limits);
        if (steps.b.is_zero() && steps.c.is_zero()) {
            if (!guarded_step(a, b, end, out ? &matrix : nullptr, limits)) break;
            continue;
        }
        tie(a, b) = apply_steps_split(a, b, first_a, first_b, unused, steps, limits);
        if (a < b) {
            swap(a, b);
            swap(steps.a, steps.b);
            swap(steps.c, steps.d);
            steps.negative = !steps.negative;
        }
        if (out) matrix.append(steps, limits);
        // One guarded step right after the recursive call drops b down to roughly size - take / 2 limbs.
        if (!guarded_step(a, b, end, out ? &matrix : nullptr, limits)) break;
    }
    if (out) *out = std::move(matrix);
}

void euclid_half(BigInt &a, BigInt &b, BigInt &u, BigInt &v, Limits &limits) {
    if (a.sign <= 0 || b.sign <= 0 || a <= b || b.a.size() < LONG_ENOUGH || b.a.size() <= a.a.size() / 2 + 1) return;
    Matrix steps;
    hgcd(a, b, &steps, limits);
    BigInt nu = big_mul(steps.d, u, limits) - big_mul(steps.b, v, limits);
    BigInt nv = big_mul(steps.a, v, limits) - big_mul(steps.c, u, limits);
    if (steps.negative) nu = -nu, nv = -nv;
    u = std::move(nu);
    v = std::move(nv);
}

BigInt big_gcd(BigInt a, BigInt b, Limits &limits) {
    a = a.abs_val();
    b = b.abs_val();
    if (a < b) swap(a, b);
    while (!b.is_zero()) {
        if (b.a.size() >= LONG_ENOUGH && b.a.size() > a.a.size() / 2 + 1) {
            hgcd(a, b, nullptr, limits);
            if (b.is_zero()) break;
        }
        if (const EuclidSteps steps = euclid_steps(a, b); steps.q != 0) {
            steps.apply(a, b, limits);
            continue;
        }
        tick_division(a, b, limits);
        BigInt rest = a % b;
        a = std::move(b);
        b = std::move(rest);
    }
    return a;
}

void SumOfProducts::add(const BigInt &a, const BigInt &b, Limits &limits) {
    const size_t n = a.a.size(), m = b.a.size();
    limits.tick(1 + (ll)(n * m) / 4);
    if (n == 0 || m == 0) return;
    if (limbs.size() < n + m) limbs.resize(n + m);
    for (size_t i = 0; i < n; i++) {
        const ll factor = a.sign * b.sign * a.a[i];
        for (size_t j = 0; j < m; j++) limbs[i + j] += factor * b.a[j];
    }
}

void SumOfProducts::add(const BigInt &a, ll b, Limits &limits) {
    limits.tick(1 + (ll)a.a.size() / 4);
    if (limbs.size() < a.a.size()) limbs.resize(a.a.size());
    const __int128 factor = (__int128)b * a.sign;
    for (size_t i = 0; i < a.a.size(); i++) limbs[i] += factor * a.a[i];
}

BigInt SumOfProducts::value() const {
    BigInt result;
    for (int sign : {1, -1}) {  // the second time only if the sum is negative
        result = BigInt();
        __int128 carry = 0;
        for (size_t i = 0; i < limbs.size() || carry > 0; i++) {
            carry += i < limbs.size() ? sign * limbs[i] : 0;
            // most sums fit in 64 bits, where division is much faster
            ll digit = carry == (ll)carry ? (ll)carry % BigInt::BASE : (ll)(carry % BigInt::BASE);
            if (digit < 0) digit += BigInt::BASE;
            carry -= digit;
            carry = carry == (ll)carry ? (ll)carry / BigInt::BASE : carry / BigInt::BASE;
            result.a.push_back((int)digit);
        }
        result.sign = sign;
        result.trim();
        if (carry == 0) break;
    }
    return result;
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

    BigInt x;
    if (int half = (int)((ll)a.a.size() / (2 * k)); half >= 2) {
        x = (big_root(a.shift(-half * (int)k), k, limits) + BigInt(1)).shift(half);  // right in the upper half already
    }
    else {
        // 10^(digits / k), rounded up by one part in 10^7, which is far more than the error in these doubles
        double target = digits / (double)k;
        int zeros = max(0, (int)target - 14);
        x = BigInt((ll)(pow(10.0, target - zeros) * (1 + 1e-7)) + 1);
        for (; zeros > 0; zeros--) x *= 10;  // at most about 30
    }

    while (true) {
        limits.check_time();
        BigInt quotient;  // a / x^(k - 1); it stays 0 if the power is clearly larger than a
        if (log10_abs(x) * (double)(k - 1) < digits + 1) quotient = a / (k == 2 ? x : big_pow(x, k - 1, limits));
        BigInt next = (x * (k - 1) + quotient) / k;
        if (next >= x) return x;
        x = std::move(next);
        if (k == 2 && x * x <= a) return x;  // it is never below the floor, and this is faster than one more division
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

static BigInt product_of(const vector<ll> &numbers, size_t first, size_t end, Limits &limits) {
    if (first == end) return 1;
    if (end - first == 1) return BigInt(numbers[first]);
    size_t middle = (first + end) / 2;
    return big_mul(product_of(numbers, first, middle, limits), product_of(numbers, middle, end, limits), limits);
}

BigInt product_of(const vector<ll> &numbers, Limits &limits) { return product_of(numbers, 0, numbers.size(), limits); }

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
