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
    // limb by limb if the divisor or the quotient is short, otherwise by Newton's method. That takes up to about 6 times
    // as long as a limb product for each unit of (3x - 2y) log2(x + y): a long quotient costs more.
    if (x < y) return limits.tick();
    limits.tick(1 + min(y * (x - y + 1), 6 * (3 * x - 2 * y) * (ll)std::log2((double)(x + y))));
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
// and the leading bits of a and b already tell what they are, for as long as rounding them can't matter.

static constexpr ll STEP_LIMIT = 4000000000LL;  // safe in signed apply ((|p|+|q|) * BASE < LLONG_MAX) and unsigned matrix update

// The top 63 bits of a (in [2^62, 2^63)) and the corresponding bits of b, without division.
static pair<ull, ull> leading_bits(const BigInt &a, const BigInt &b) {
    const size_t top = a.a.size() - 1;
    const u128 base = (u128)BigInt::BASE;
    auto limb = [](const BigInt &x, size_t i) -> u128 { return i < x.a.size() ? (u128)(unsigned)x.a[i] : 0; };
    const u128 ah = (limb(a, top) * base + limb(a, top - 1)) * base + (top >= 2 ? limb(a, top - 2) : 0);
    const u128 bh = (limb(b, top) * base + limb(b, top - 1)) * base + (top >= 2 ? limb(b, top - 2) : 0);
    const ull hi = (ull)(ah >> 64);
    const int bits = hi ? 128 - __builtin_clzll(hi) : 64 - __builtin_clzll((ull)ah);
    const int shift = bits - 63;
    if (shift > 0) return {(ull)(ah >> shift), (ull)(bh >> shift)};
    return {(ull)ah, (ull)bh};
}

// Unrolled 2-step unsigned Lehmer (GMP hgcd2 style). At most 47 steps fit below STEP_LIMIT (F_48 > 4 * 10^9).
static EuclidSteps euclid_steps_into(const BigInt &a, const BigInt &b, ll *out_q, int &out_n) {
    EuclidSteps res;
    out_n = 0;
    if (a.a.size() < 2 || b.a.size() + 1 < a.a.size()) return res;
    auto [ah, bh] = leading_bits(a, b);
    // Invariant: true a' = u0*a - v0*b in (ah - v0, ah + u0), true b' = -u1*a + v1*b in (bh - u1, bh + v1).
    ull u0 = 1, v0 = 0, u1 = 0, v1 = 1;
    int count = 0;
    auto next_quotient = [](ull n_min, ull d_max, ull n_max, ull d_min) -> ull {
        if (n_min < d_max) return 0;
        if (n_min - d_max < d_max) return n_max - d_min < d_min ? 1 : 0;
        if (n_min - 2 * d_max < d_max) return n_max - 2 * d_min < d_min ? 2 : 0;
        const ull q = n_min / d_max;
        return n_max - q * d_min < d_min ? q : 0;
    };
    while (true) {
        if (bh <= u1 || ah < v0) break;
        ull q = next_quotient(ah - v0, bh + v1, ah + u0, bh - u1);
        if (q == 0 || q >= (ull)STEP_LIMIT) break;
        const u128 nu0 = (u128)u0 + (u128)q * u1, nv0 = (u128)v0 + (u128)q * v1;
        if (nu0 >= (u128)STEP_LIMIT || nv0 >= (u128)STEP_LIMIT) break;
        u0 = (ull)nu0, v0 = (ull)nv0;
        ah -= q * bh;
        if (out_q) out_q[out_n] = (ll)q;
        out_n++;
        count++;

        if (ah <= v0 || bh < u1) break;
        q = next_quotient(bh - u1, ah + u0, bh + v1, ah - v0);
        if (q == 0 || q >= (ull)STEP_LIMIT) break;
        const u128 nu1 = (u128)u1 + (u128)q * u0, nv1 = (u128)v1 + (u128)q * v0;
        if (nu1 >= (u128)STEP_LIMIT || nv1 >= (u128)STEP_LIMIT) break;
        u1 = (ull)nu1, v1 = (ull)nv1;
        bh -= q * ah;
        if (out_q) out_q[out_n] = (ll)q;
        out_n++;
        count++;
    }
    if (count == 0) return res;
    if (count & 1) return {-(ll)u1, (ll)v1, (ll)u0, -(ll)v0};
    return {(ll)u0, -(ll)v0, -(ll)u1, (ll)v1};
}

EuclidSteps euclid_steps(const BigInt &a, const BigInt &b, vector<ll> *quotients) {
    ll found[64];
    int count = 0;
    const EuclidSteps steps = euclid_steps_into(a, b, quotients ? found : nullptr, count);
    if (quotients && count > 0) quotients->insert(quotients->end(), found, found + count);
    return steps;
}

void EuclidSteps::apply(BigInt &a, BigInt &b, Limits &limits) const {
    const size_t size = max(a.a.size(), b.a.size());
    limits.tick(20 + 8 * (ll)size);  // with the steps that led to it
    constexpr ll base = BigInt::BASE;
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
                const ll q = carry / base, digit = carry - q * base, neg = digit >> 63;
                result.a.push_back((int)(digit + (neg & base)));
                carry = q + neg;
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

// Single-pass in-place update for non-negative a >= b > 0 where steps was computed from (a, b),
// so both results are guaranteed non-negative.
static void apply_nonnegative_inplace(const EuclidSteps &steps, BigInt &a, BigInt &b, Limits &limits) {
    const size_t na = a.a.size();
    limits.tick(20 + 8 * (ll)na);
    if (b.a.size() < na) b.a.resize(na);
    int *ap = a.a.data(), *bp = b.a.data();
    const ll p = steps.p, q = steps.q, r = steps.r, s = steps.s;
    constexpr ll base = BigInt::BASE;
    ll ca = 0, cb = 0;
    for (size_t i = 0; i < na; i++) {
        const ll ai = ap[i], bi = bp[i];
        ca += p * ai + q * bi;
        cb += r * ai + s * bi;
        const ll qa = ca / base, da = ca - qa * base, nega = da >> 63;
        ap[i] = (int)(da + (nega & base));
        ca = qa + nega;
        const ll qb = cb / base, db = cb - qb * base, negb = db >> 63;
        bp[i] = (int)(db + (negb & base));
        cb = qb + negb;
    }
    while (ca > 0) a.a.push_back((int)(ca % base)), ca /= base;
    while (cb > 0) b.a.push_back((int)(cb % base)), cb /= base;
    a.trim();
    b.trim();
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

// Compact quotient buffer: stores almost all quotients as plain 64-bit integers and only uses BigInt for huge ones.
struct QuotientList {
    static constexpr ll BIG_MARK = LLONG_MIN;
    vector<ll> small;
    vector<BigInt> big;

    size_t size() const { return small.size(); }
    void push_big(BigInt &&v) {
        if (v.fits_ll() && v.to_ll() != BIG_MARK) small.push_back(v.to_ll());
        else small.push_back(BIG_MARK), big.push_back(std::move(v));
    }
    bool back_is_one() const { return small.back() == 1; }
    BigInt pop_back_big() {
        const ll v = small.back();
        small.pop_back();
        if (v != BIG_MARK) return BigInt(v);
        BigInt out = std::move(big.back());
        big.pop_back();
        return out;
    }
    vector<Num> to_nums() && {
        vector<Num> out;
        out.reserve(small.size());
        size_t big_index = 0;
        for (const ll v : small) {
            if (v != BIG_MARK) out.emplace_back(v);
            else out.emplace_back(std::move(big[big_index++]));
        }
        return out;
    }
};
}  // namespace

static constexpr size_t LONG_ENOUGH = 120;  // limbs, from where splitting the numbers is faster than Lehmer alone

// In-place (u, v) = (x*u + z*v, y*u + w*v) for non-negative u, v and 0 <= x, y, z, w < STEP_LIMIT.
static void combine_pair_inplace(BigInt &u, BigInt &v, ull x, ull y, ull z, ull w) {
    const size_t n = max(u.a.size(), v.a.size());
    u.a.reserve(n + 2);
    v.a.reserve(n + 2);
    if (u.a.size() < n) u.a.resize(n);
    if (v.a.size() < n) v.a.resize(n);
    int *up = u.a.data(), *vp = v.a.data();
    constexpr ull base = (ull)BigInt::BASE;
    ull cu = 0, cv = 0;
    for (size_t i = 0; i < n; i++) {
        const ull ui = (unsigned)up[i], vi = (unsigned)vp[i];
        cu += x * ui + z * vi;
        cv += y * ui + w * vi;
        up[i] = (int)(cu % base);
        cu /= base;
        vp[i] = (int)(cv % base);
        cv /= base;
    }
    while (cu > 0) u.a.push_back((int)(cu % base)), cu /= base;
    while (cv > 0) v.a.push_back((int)(cv % base)), cv /= base;
    u.trim();
    v.trim();
}

// Multiplies matrix on the right by the inverse of steps, which is {{s, -q}, {-r, p}} or its negative.
static void append_euclid_steps(Matrix &matrix, const EuclidSteps &steps, Limits &limits) {
    limits.tick(4 * (1 + (ll)max(matrix.a.a.size(), matrix.b.a.size())));
    const bool odd = steps.q > 0;  // q alternates sign with each step: positive after an odd number of steps
    const ll sign = odd ? -1 : 1;
    const ull x = (ull)(sign * steps.s), y = (ull)(-sign * steps.q), z = (ull)(-sign * steps.r), w = (ull)(sign * steps.p);
    combine_pair_inplace(matrix.a, matrix.b, x, y, z, w);
    combine_pair_inplace(matrix.c, matrix.d, x, y, z, w);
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
static void short_steps(BigInt &a, BigInt &b, QuotientList &quotients, Matrix *matrix, Limits &limits) {
    ll found[64];
    int count = 0;
    if (const EuclidSteps steps = a < b ? EuclidSteps() : euclid_steps_into(a, b, found, count); steps.q != 0) {
        apply_nonnegative_inplace(steps, a, b, limits);
        quotients.small.insert(quotients.small.end(), found, found + count);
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
    quotients.push_big(std::move(quotient));
    a = std::move(b);
    b = std::move(rest);
}

// Takes steps until b has about half as many limbs as a, for a > b >= 0. The first half of the limbs decides the first half
// of these steps (Knuth and Schoenhage). At the end of that, some can be wrong. All are right exactly if a > b >= 0 still
// holds for the whole numbers, at the end and so also after each step before, because then every quotient was the only
// possible one. Only builds "out" when it is not null, so the top level skips matrix-matrix multiplications.
static void half_of_the_steps(BigInt &a, BigInt &b, QuotientList &quotients, Matrix *out, Limits &limits) {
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
        const size_t mark = quotients.size();
        Matrix steps;
        half_of_the_steps(first_a, first_b, quotients, &steps, limits);
        auto [next_a, next_b] = apply_steps_split(a, b, first_a, first_b, unused, steps, limits);
        const auto is_wrong = [&] {
            if (next_b.sign < 0 || next_a <= next_b) return true;
            return next_b.is_zero() && quotients.back_is_one();  // before this step, both numbers were the same
        };
        while (quotients.size() > mark && is_wrong()) {  // takes the last step back
            const BigInt q = quotients.pop_back_big();
            tie(next_a, next_b) = make_pair(next_a * q + next_b, next_a);
            tie(steps.a, steps.b) = make_pair(steps.b, steps.a - steps.b * q);
            tie(steps.c, steps.d) = make_pair(steps.d, steps.c - steps.d * q);
            steps.negative = !steps.negative;
        }
        if (quotients.size() == mark) {
            short_steps(a, b, quotients, out ? &matrix : nullptr, limits);
            continue;
        }
        a = std::move(next_a);
        b = std::move(next_b);
        if (out) matrix.append(steps, limits);
    }
    if (out) *out = std::move(matrix);
}

static QuotientList collect_euclid_quotients(BigInt a, BigInt b, size_t most, Limits &limits) {
    QuotientList quotients;
    if (a.a.size() >= 16) quotients.small.reserve(min(most, a.a.size() * 20));
    while (quotients.size() < most && !b.is_zero()) {
        const bool similar = b.a.size() > a.a.size() / 2 + 1;  // otherwise there would be no step
        if (a.sign > 0 && b < a && similar && b.a.size() >= LONG_ENOUGH) half_of_the_steps(a, b, quotients, nullptr, limits);
        else short_steps(a, b, quotients, nullptr, limits);
    }
    return quotients;
}

vector<Num> euclid_quotients(BigInt a, BigInt b, size_t most, Limits &limits) {
    return collect_euclid_quotients(std::move(a), std::move(b), most, limits).to_nums();
}

ll euclid_length(BigInt a, BigInt b, Limits &limits) {
    if (b.is_zero()) return 0;
    if (a.sign > 0 && b.sign > 0 && a.fits_ll() && b.fits_ll()) {
        limits.tick(10);
        ll x = a.to_ll(), y = b.to_ll(), count = 0;
        while (y != 0) count++, x = exchange(y, x % y);
        return count;
    }
    return (ll)collect_euclid_quotients(std::move(a), std::move(b), SIZE_MAX, limits).size();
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
    int unused_count = 0;
    if (const EuclidSteps steps = euclid_steps_into(a, b, nullptr, unused_count); steps.q != 0) {
        // Check r * a + s * b first; if it stays >= BASE^end, update a in place without copying b twice.
        const size_t na = a.a.size(), nb = b.a.size();
        constexpr ll base = BigInt::BASE;
        limits.tick(20 + 8 * (ll)na);
        const int *ap = a.a.data(), *bp = b.a.data();
        BigInt next_b;
        next_b.a.resize_uninit(na + 1);
        int *nbp = next_b.a.data();
        ll cb = 0;
        for (size_t i = 0; i < na; i++) {
            cb += steps.r * (ll)ap[i] + (i < nb ? steps.s * (ll)bp[i] : 0);
            const ll q = cb / base, d = cb - q * base, neg = d >> 63;
            nbp[i] = (int)(d + (neg & base));
            cb = q + neg;
        }
        nbp[na] = (int)cb;
        next_b.trim();
        if (next_b.a.size() > end) {
            int *amut = a.a.data();
            ll ca = 0;
            for (size_t i = 0; i < na; i++) {
                ca += steps.p * (ll)amut[i] + (i < nb ? steps.q * (ll)bp[i] : 0);
                const ll q = ca / base, d = ca - q * base, neg = d >> 63;
                amut[i] = (int)(d + (neg & base));
                ca = q + neg;
            }
            while (ca > 0) a.a.push_back((int)(ca % base)), ca /= base;
            a.trim();
            b = std::move(next_b);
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
        int unused_count = 0;
        if (const EuclidSteps steps = euclid_steps_into(a, b, nullptr, unused_count); steps.q != 0) {
            apply_nonnegative_inplace(steps, a, b, limits);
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

// The largest power of a base that is at most 10^9, or the base itself if that is larger. Working in blocks of so many
// digits needs fewer divisions of long numbers.
struct Block {
    ll size;
    int digits = 1;
    explicit Block(ll base): size(base) {
        for (; size <= 1000000000 / base; digits++) size *= base;
    }
};

// Divides x >= 0 by a block and returns the remainder
static ll take_block(BigInt &x, ll size) {
    ll rest = 0;
    for (size_t i = x.a.size(); i-- > 0;) {
        const ll value = rest * BigInt::BASE + x.a[i];  // below 9.3 * 10^18, as no base is above 9.2 * 10^9
        x.a[i] = (int)(value / size);
        rest = value % size;
    }
    x.trim();
    return rest;
}

// writes the 2^level digits of x < base^(2^level) to out[pos...], where powers[i] = base^(2^i)
static void split_digits(BigInt x, int level, ll base, const vector<BigInt> &powers, vector<ll> &out, size_t pos,
                         Limits &limits) {
    limits.tick(1 + (ll)x.a.size());
    if (level == 0 || x.a.size() <= 30) {
        const Block block(base);
        while (!x.is_zero()) {
            limits.tick(1 + (ll)x.a.size());
            ll part = take_block(x, block.size);
            for (int i = 0; i < block.digits && (part || !x.is_zero()); i++, part /= base) out[pos++] = part % base;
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
    if (digits.empty()) return 0;
    const Block block(base);
    vector<BigInt> parts;
    for (size_t end = digits.size(), start; end > 0; end = start) {
        start = (end - 1) / (size_t)block.digits * (size_t)block.digits;
        ll part = 0;
        for (size_t i = end; i-- > start;) part = part * base + digits[i];
        parts.push_back(part);
    }
    reverse(parts.begin(), parts.end());
    for (BigInt power = block.size; parts.size() > 1; power = power * power) {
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
