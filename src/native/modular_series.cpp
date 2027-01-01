// Power series modulo primes. See modular_series.hpp.

#include <cmath>
#include <map>
#include <mutex>
#include <unordered_map>

#include "native/modular_series.hpp"
#include "num/big_math.hpp"

// ---- numbers modulo p ----

static ll prime_step(ll size) {
    ll step = 8;
    while (step < 2 * size) step *= 2;  // a product of two series has up to twice the length
    return step;
}

static uint32_t search_prime(ll step, ll below) {
    for (ll candidate = (below - 2) / step * step + 1; candidate >= 1 << 29; candidate -= step)
        if (is_prime(candidate)) return (uint32_t)candidate;
    throw EvalError(Failure::TooLarge, "the numbers got far too large");
}

FieldTables::FieldTables(uint32_t prime, ll step): p(prime) {
    uint32_t inverse = 1;  // of p modulo 2^32: each step doubles the number of correct bits
    for (int round = 0; round < 5; round++) inverse *= 2 - p * inverse;
    minus_inverse = 0 - inverse;
    one = (uint32_t)(((uint64_t)1 << 32) % p);
    square = (uint32_t)((uint64_t)one * one % p);
    auto plus = [&](Residue a, Residue b) { return a + b >= p ? a + b - p : a + b; };

    const size_t size = (size_t)step / 2;
    inverses = factorials = inverse_factorials = Series(size, one);
    Residue number = one;
    for (size_t n = 2; n < size; n++) {
        number = plus(number, one);
        factorials[n] = mul(factorials[n - 1], number);
    }
    inverse_factorials[size - 1] = power(factorials[size - 1], p - 2);
    for (size_t n = size - 1; n >= 2; n--) {
        inverses[n] = mul(inverse_factorials[n], factorials[n - 1]);
        inverse_factorials[n - 1] = mul(inverse_factorials[n], number);
        number = plus(number, p - one);
    }

    // a root of unity w of order "step" is one with w^(step / 2) = -1
    Residue root = 0;
    for (Residue base = plus(one, one); root == 0; base = plus(base, one)) {
        const Residue candidate = power(base, (p - 1) / step);
        if (power(candidate, step / 2) == p - one) root = candidate;
    }
    roots.resize(step);
    roots[size] = one;
    for (size_t j = 1; j < size; j++) roots[size + j] = mul(roots[size + j - 1], root);
    for (size_t j = size - 1; j >= 1; j--) roots[j] = roots[2 * j];  // w^2 is the root of half the order

    uint32_t half_of = 1;  // 1 / 2^k
    for (int k = 0; (1LL << k) <= step; k++) {
        inverse_lengths[k] = half_of;
        half_of = half_of % 2 ? (half_of + p) / 2 : half_of / 2;
    }

    if (!can_use_simd()) return;
    const size_t lanes = simd_lanes();
    simd.p = p;
    simd.neg_inv = minus_inverse;
    for (int level = 0; (1LL << level) < step; level++) {
        const size_t k = (size_t)1 << level, count = max(k, lanes);
        vector<unsigned> table(2 * count);
        for (size_t j = 0; j < count; j++) {
            const Residue w = roots[k + (j & (k - 1))];
            const size_t place = (j / lanes) * 2 * lanes + (j % lanes);
            table[place] = reduce(w);
            // This is floor(2^32 r / p) for that number r: 2^32 r - w is a multiple of p, and w is less than p.
            table[place + lanes] = w * minus_inverse;
        }
        simd.levels[level] = std::move(table);
    }
}

size_t FieldTables::bytes() const {
    size_t numbers = inverses.size() + factorials.size() + inverse_factorials.size() + roots.size();
    for (const auto &level : simd.levels) numbers += level.size();
    return sizeof(FieldTables) + numbers * sizeof(uint32_t);
}

Residue FieldTables::power(Residue a, ll exponent) const {
    Residue result = one;
    for (; exponent; exponent >>= 1, a = mul(a, a))
        if (exponent & 1) result = mul(result, a);
    return result;
}

namespace {
// The primes below 2^30 and their tables, for all threads. Every calculation starts with the same primes, so if there is
// no more room, the first ones stay.
class FieldCache {
public:
    // the next prime below a number, for transforms up to this length
    uint32_t prime(ll step, ll below) {
        {
            lock_guard<mutex> guard(lock);
            const vector<uint32_t> &known = groups[step].primes;  // from the largest on
            if (below == FIRST && !known.empty()) return known.front();
            const auto here = lower_bound(known.begin(), known.end(), below, greater<ll>());
            if (here != known.end() && *here == below && here + 1 != known.end()) return here[1];
        }
        const uint32_t found = search_prime(step, below);
        lock_guard<mutex> guard(lock);
        vector<uint32_t> &known = groups[step].primes;
        if (known.empty() ? below == FIRST : known.back() == below) known.push_back(found);
        return found;
    }

    shared_ptr<const FieldTables> tables(uint32_t prime, ll step) {
        {
            lock_guard<mutex> guard(lock);
            Group &group = groups[step];
            group.last_use = ++uses;
            if (const auto found = group.tables.find(prime); found != group.tables.end()) return found->second;
        }
        const auto made = make_shared<const FieldTables>(prime, step);  // without the lock, because it can take long
        lock_guard<mutex> guard(lock);
        Group &group = groups[step];
        make_room(made->bytes(), step);
        if (bytes + made->bytes() <= MOST_BYTES && group.tables.emplace(prime, made).second) bytes += made->bytes();
        return made;
    }

private:
    static constexpr ll FIRST = 1 << 30;
    static constexpr size_t MOST_BYTES = 64 << 20;

    struct Group {  // for one step
        vector<uint32_t> primes;
        unordered_map<uint32_t, shared_ptr<const FieldTables>> tables;
        ll last_use = 0;
    };

    // Forgets the tables of the other groups, those that weren't used for the longest time first. A Field that is still
    // there keeps its own.
    void make_room(size_t needed, ll step) {
        while (bytes + needed > MOST_BYTES) {
            Group *oldest = nullptr;
            for (auto &[other, group] : groups)
                if (other != step && !group.tables.empty() && (!oldest || group.last_use < oldest->last_use)) oldest = &group;
            if (!oldest) return;
            for (const auto &[prime, tables] : oldest->tables) bytes -= tables->bytes();
            oldest->tables.clear();
        }
    }

    mutex lock;
    map<ll, Group> groups;
    size_t bytes = 0;
    ll uses = 0;
};
}  // namespace

static FieldCache &field_cache() {
    static FieldCache cache;
    return cache;
}

uint32_t Field::prime_for(ll size, ll below) { return field_cache().prime(prime_step(size), below); }

Field::Field(uint32_t prime, ll size, Limits &limits)
    : p(prime), limits(limits), length(max(size, 2LL)), tables(field_cache().tables(prime, prime_step(size))),
      minus_inverse(tables->minus_inverse), square(tables->square), unit(tables->one) {
    limits.tick(20 * size);  // the same with and without new tables, so that the count doesn't depend on what came before
}

Residue Field::invert(Residue a) const {
    if (a == 0) throw EvalError(Failure::Internal, "the generating function divides by 0");
    return a == unit ? a : power(a, p - 2);  // most series start with 1
}

// The algorithm of Tonelli and Shanks: p - 1 = 2^e odd, and r^2 = q t, where the order of t is a smaller and smaller
// power of 2. If t is 1, r is the root.
Residue Field::root_of_prime(ll q) const {
    const Residue value = from(q);
    if (value == 0 || power(value, (p - 1) / 2) != one()) throw UnusablePrime();
    ll odd = p - 1, e = 0;
    while (odd % 2 == 0) odd /= 2, e++;
    Residue not_a_square = from(2);
    while (power(not_a_square, (p - 1) / 2) == one()) not_a_square = add(not_a_square, one());
    Residue c = power(not_a_square, odd), t = power(value, odd), r = power(value, (odd + 1) / 2);
    while (t != one()) {
        ll order = 0;
        for (Residue square = t; square != one(); square = mul(square, square)) order++;
        const Residue b = power(c, 1LL << (e - order - 1));
        r = mul(r, b), c = mul(b, b), t = mul(t, c), e = order;
    }
    // of r and -r, always the smaller one, so that it is the same each time
    return min(remainder(r), remainder(negative(r))) == remainder(r) ? r : negative(r);
}

Residue Field::square_root(ll value) const {
    if (value == 0) return 0;
    Residue result = value < 0 ? imaginary_unit() : one();
    for (auto [prime, exponent] : factorize(abs(value), limits)) {
        result = mul(result, power(from(prime), exponent / 2));
        if (exponent % 2) result = mul(result, root_of_prime(prime));
    }
    return result;
}

Residue Field::from(const Num &value) const {
    if (value.is_small()) return from(value.small());
    const BigInt big = value.to_big();
    limits.tick((ll)big.a.size());
    uint64_t rest = 0;
    for (size_t at = big.a.size(); at-- > 0;) rest = (rest * BigInt::BASE + big.a[at]) % p;
    return from(big.sign < 0 ? -(ll)rest : (ll)rest);
}

void Field::transform_scalar(Series &a) const {
    limits.tick((ll)a.size() * 16);
    for (size_t half = a.size() / 2; half >= 1; half /= 2) {
        const Residue *w = &tables->roots[half];
        for (size_t start = 0; start < a.size(); start += 2 * half) {
            Residue *low = &a[start], *high = low + half;
            for (size_t j = 0; j < half; j++) {
                Residue u = low[j], v = high[j];
                low[j] = add(u, v);
                high[j] = mul(sub(u, v), w[j]);
            }
        }
    }
}

void Field::transform_back_scalar(Series &a) const {
    limits.tick((ll)a.size() * 16);
    for (size_t half = 1; half < a.size(); half *= 2) {
        const Residue *w = &tables->roots[half];
        for (size_t start = 0; start < a.size(); start += 2 * half) {
            Residue *low = &a[start], *high = low + half;
            for (size_t j = 0; j < half; j++) {
                Residue u = low[j], v = mul(high[j], w[j]);
                low[j] = add(u, v);
                high[j] = sub(u, v);
            }
        }
    }
    // this used w where it should be 1 / w, which puts the result in the opposite order
    std::reverse(a.begin() + 1, a.end());
    const Residue factor = from((ll)tables->inverse_lengths[__builtin_ctzll(a.size())]);
    for (Residue &x : a) x = mul(x, factor);
}

void Field::transform(Series &a) const {
#ifdef HAS_SIMD_NTT
    if (can_use_simd() && a.size() >= 2 * simd_lanes()) {
        limits.tick((ll)a.size() * 16);
        DynamicSimdNTT::transform(a, tables->simd);
        return;
    }
#endif
    transform_scalar(a);
}

void Field::transform_back(Series &a) const {
#ifdef HAS_SIMD_NTT
    if (can_use_simd() && a.size() >= 2 * simd_lanes()) {
        limits.tick((ll)a.size() * 16);
        DynamicSimdNTT::transform_back(a, tables->simd, tables->inverse_lengths[__builtin_ctzll(a.size())]);
        return;
    }
#endif
    transform_back_scalar(a);
}

void Field::pointwise_mul(Series &a, const Series &b) const {
#ifdef HAS_SIMD_NTT
    if (can_use_simd() && a.size() >= 2 * simd_lanes()) {
        DynamicSimdNTT::pointwise_mul(a, b, p, minus_inverse);
        return;
    }
#endif
    for (size_t i = 0; i < a.size(); i++) a[i] = mul(a[i], b[i]);
}

// ---- series ----

// With so few terms, taking one after the other is faster than a transform. A long division, exp or power needs several
// of those.
static constexpr size_t FEW = 16, FEW_FOR_LONG = 64;

// Up to these lengths, calculating one coefficient after the other, each as a sum over the earlier ones, is faster than
// transforms. A division needs several of those, exp even more, and a product only three.
static constexpr size_t SHORT_PRODUCT = 90, SHORT_DIVISION = 900, SHORT_EXP = 1800;
static size_t few_for(size_t size) { return clamp(size / 16, FEW, FEW_FOR_LONG); }  // for a division or exp
static ll ticks_for_short(size_t size) { return (ll)(size * (size / 8 + 10)); }

static constexpr size_t AT_ONCE = 16;  // so many zeros in a row are found faster than one by one
static bool only_zeros(const Residue *a) {
    Residue any = 0;
    for (size_t i = 0; i < AT_ONCE; i++) any |= a[i];
    return any == 0;
}

// The positions of the terms that aren't 0, or nothing if there are more than that. A term with a high power of x counts
// less, because it is only multiplied by the few terms that aren't above the last power then.
static optional<vector<size_t>> few_terms(const Series &a, size_t most) {
    vector<size_t> found;
    found.reserve(min(most, a.size()) + 1);
    size_t rest = most * a.size();
    for (size_t i = 0; i < a.size();) {
        if (a[i] == 0) {
            i += i + AT_ONCE <= a.size() && only_zeros(&a[i]) ? AT_ONCE : 1;
            continue;
        }
        const size_t work = a.size() - i;
        if (work > rest) return nullopt;
        rest -= work;
        found.push_back(i++);
    }
    return found;
}

static Series first_terms(const Series &a, size_t count) {
    return Series(a.begin(), a.begin() + (ptrdiff_t)min(count, a.size()));
}

Series add(const Field &f, const Series &a, const Series &b) {
    Series result(min(a.size(), b.size()));
    for (size_t i = 0; i < result.size(); i++) result[i] = f.add(a[i], b[i]);
    f.limits.tick((ll)result.size());
    return result;
}

Series subtract(const Field &f, const Series &a, const Series &b) {
    Series result(min(a.size(), b.size()));
    for (size_t i = 0; i < result.size(); i++) result[i] = f.sub(a[i], b[i]);
    f.limits.tick((ll)result.size());
    return result;
}

Series scale(const Field &f, Series a, Residue factor) {
    for (Residue &x : a) x = f.mul(x, factor);
    f.limits.tick((ll)a.size());
    return a;
}

// a times the few terms of b
static Series multiply_few(const Field &f, const Series &a, const Series &b, const vector<size_t> &terms) {
    Series result(min(a.size(), b.size()));
    for (size_t shift : terms) {
        if (shift >= result.size()) break;
        f.add_multiple(&result[shift], a.data(), result.size() - shift, b[shift]);
        f.limits.tick((ll)(result.size() - shift));
    }
    return result;
}

Series multiply(const Field &f, const Series &a, const Series &b) {
    if (auto terms = few_terms(b, FEW)) return multiply_few(f, a, b, *terms);
    if (auto terms = few_terms(a, FEW)) return multiply_few(f, b, a, *terms);
    const size_t size = min(a.size(), b.size());
    if (size <= SHORT_PRODUCT) {
        Series result(size);
        for (size_t n = 0; n < size; n++) result[n] = f.reversed_products(a.data(), b.data(), n + 1);
        f.limits.tick(ticks_for_short(size));
        return result;
    }
    size_t length = 1;
    while (length < 2 * size) length *= 2;
    Series x = first_terms(a, size);
    x.resize(length);
    f.transform(x);
    if (&a == &b || equal(a.begin(), a.begin() + (ptrdiff_t)size, b.begin())) {
        f.pointwise_mul(x, x);
    } else {
        Series y = first_terms(b, size);
        y.resize(length);
        f.transform(y);
        f.pointwise_mul(x, y);
    }
    f.transform_back(x);
    x.resize(size);
    return x;
}

static Series divide_short(const Field &f, const Series &a, const Series &b) {  // b doesn't start with 0
    Series result(min(a.size(), b.size()));
    const Residue factor = f.invert(b[0]);
    for (size_t n = 0; n < result.size(); n++)
        result[n] = f.mul(f.sub(a[n], f.reversed_products(result.data(), b.data() + 1, n)), factor);
    f.limits.tick(ticks_for_short(result.size()));
    return result;
}

// With how many coefficients Newton's method starts, if there is another method for short series
static size_t short_start(size_t size, size_t most) {
    while (size > most) size = (size + 1) / 2;
    return size;
}

// 1 / a by Newton's method: if g is correct up to x^k, then g (2 - a g) is correct up to x^(2k)
static Series invert(const Field &f, const Series &a) {
    Series one(short_start(a.size(), SHORT_DIVISION / 3));
    one[0] = f.one();
    Series g = divide_short(f, one, a);
    while (g.size() < a.size()) {
        const size_t size = min(2 * g.size(), a.size());
        g.resize(size);
        Series rest = scale(f, multiply(f, first_terms(a, size), g), f.from(-1));
        rest[0] = f.add(rest[0], f.from(2));
        g = multiply(f, g, rest);
    }
    return g;
}

Series divide(const Field &f, const Series &a, const Series &b) {
    size_t zeros = 0;
    while (zeros < b.size() && b[zeros] == 0) zeros++;
    if (zeros == b.size()) throw EvalError(Failure::Internal, "the generating function divides by 0");
    if (zeros) {
        for (size_t i = 0; i < min(zeros, a.size()); i++)
            if (a[i]) throw EvalError(Failure::Internal, "the generating function isn't a power series");
        if (a.size() <= zeros) return {};
        return divide(f, Series(a.begin() + (ptrdiff_t)zeros, a.end()), Series(b.begin() + (ptrdiff_t)zeros, b.end()));
    }
    Series result(min(a.size(), b.size()));  // long division
    const bool is_short = result.size() <= SHORT_DIVISION;
    const auto terms = few_terms(b, few_for(result.size()));
    if (!terms) return is_short ? divide_short(f, a, b) : multiply(f, a, invert(f, b));
    if (b[0] == f.one() && terms->size() <= 2) {  // by 1 + c x^k, or by 1
        copy(a.begin(), a.begin() + (ptrdiff_t)result.size(), result.begin());
        f.limits.tick((ll)result.size());
        if (terms->size() == 1) return result;
        const size_t k = (*terms)[1];
        const Residue minus = f.negative(b[k]);
        if (minus == f.one())
            for (size_t i = k; i < result.size(); i++) result[i] = f.add(result[i], result[i - k]);
        else
            for (size_t i = k; i < result.size(); i++) result[i] = f.add(result[i], f.mul(result[i - k], minus));
        f.limits.tick(max(0LL, (ll)result.size() - (ll)k));
        return result;
    }
    const Residue factor = f.invert(b[0]);
    for (size_t i = 0; i < result.size(); i++) {
        Residue rest = a[i];
        for (size_t t = 1; t < terms->size() && (*terms)[t] <= i; t++)
            rest = f.sub(rest, f.mul(b[(*terms)[t]], result[i - (*terms)[t]]));
        result[i] = f.mul(rest, factor);
    }
    f.limits.tick((ll)(result.size() * terms->size()));
    return result;
}

Series log(const Field &f, const Series &a) {
    if (!a.empty() && a[0] != f.one()) throw EvalError(Failure::Internal, "log needs a series that starts with 1");
    Series slope(a.size());  // x a'(x), because x log(a)' = x a' / a
    for (size_t n = 0; n < a.size(); n++) slope[n] = f.mul(a[n], f.from((ll)n));
    Series result = divide(f, slope, a);
    for (size_t n = 1; n < result.size(); n++) result[n] = f.mul(result[n], f.inverse((ll)n));
    return result;
}

Series exp(const Field &f, const Series &a) {
    if (!a.empty() && a[0] != 0) throw EvalError(Failure::Internal, "exp needs a series that starts with 0");
    if (a.empty()) return {};
    if (const auto terms = few_terms(a, few_for(a.size()))) {  // from e' = a' e, one coefficient after the other
        Series weighted, e(a.size());
        if (terms->size() == 1) {  // the sum of (c x^k)^n / n!
            const size_t k = terms->front();
            Residue power = f.one();
            for (size_t n = 0; n * k < e.size(); n++) {
                e[n * k] = f.mul(power, f.inverse_factorial((ll)n));
                power = f.mul(power, a[k]);
            }
            f.limits.tick((ll)e.size());
            return e;
        }
        for (size_t k : *terms) weighted.push_back(f.mul(a[k], f.from((ll)k)));
        e[0] = f.one();
        for (size_t n = 1; n < e.size(); n++) {
            Residue sum = 0;
            for (size_t t = 0; t < terms->size() && (*terms)[t] <= n; t++)
                sum = f.add(sum, f.mul(weighted[t], e[n - (*terms)[t]]));
            e[n] = f.mul(sum, f.inverse((ll)n));
        }
        f.limits.tick((ll)(e.size() * (terms->size() + 1)));
        return e;
    }
    // the same with all terms, and if there are too many for that, Newton's method: if e is correct up to x^k, then
    // e (1 + a - log e) is up to x^(2k)
    Series weighted(short_start(a.size(), SHORT_EXP)), e(weighted.size());
    for (size_t n = 0; n < e.size(); n++) weighted[n] = f.mul(a[n], f.from((ll)n));
    e[0] = f.one();
    for (size_t n = 1; n < e.size(); n++)
        e[n] = f.mul(f.reversed_products(weighted.data() + 1, e.data(), n), f.inverse((ll)n));
    f.limits.tick(ticks_for_short(e.size()));
    while (e.size() < a.size()) {
        const size_t size = min(2 * e.size(), a.size());
        e.resize(size);
        Series rest = subtract(f, first_terms(a, size), log(f, e));
        rest[0] = f.add(rest[0], f.one());
        e = multiply(f, e, rest);
    }
    return e;
}

// The root of a small whole number, or of 1 divided by one, as power() needs it
static Residue root_of_start(const Field &f, Residue start, ll degree) {
    static constexpr ll SMALL = 100000;
    auto root_of = [&](Residue number) -> optional<Residue> {
        ll value = f.remainder(number);
        if (value > (ll)f.p / 2) value -= f.p;
        if (value == 0 || abs(value) > SMALL) return nullopt;
        if (degree == 2) return f.square_root(value);
        const ll root = llround(std::pow((double)abs(value), 1.0 / (double)degree));
        ll check = 1;
        for (ll i = 0; i < degree && check <= SMALL; i++) check *= root;
        if (check != abs(value) || (value < 0 && degree % 2 == 0)) return nullopt;
        return f.from(value < 0 ? -root : root);
    };
    if (auto root = root_of(start)) return *root;
    if (auto root = root_of(f.invert(start))) return f.invert(*root);
    throw EvalError(Failure::Internal, "a root needs a series that starts with 1 or a small number");
}

Series power(const Field &f, const Series &a, ll top, ll bottom) {
    if (a.empty()) return a;
    if (bottom == 1 && top < 0) {
        Series one(a.size());
        one[0] = f.one();
        return power(f, divide(f, one, a), -top, 1);
    }
    if (const size_t zeros = (size_t)(find_if(a.begin(), a.end(), [](Residue c) { return c != 0; }) - a.begin());
        bottom != 1 && zeros > 0 && zeros < a.size() && top > 0 && (ll)zeros * top % bottom == 0) {
        const Series root = power(f, Series(a.begin() + (ptrdiff_t)zeros, a.end()), top, bottom);  // of a / x^zeros
        Series result(zeros * (size_t)top / (size_t)bottom);
        result.insert(result.end(), root.begin(), root.end());
        result.resize(min(result.size(), a.size()));
        return result;
    }
    if (bottom != 1 && a[0] != f.one()) {  // the root of the first number, times that of a series that starts with 1
        const Residue root = root_of_start(f, a[0], bottom);
        const Residue factor = top < 0 ? f.invert(f.power(root, -top)) : f.power(root, top);
        return scale(f, power(f, scale(f, a, f.invert(a[0])), top, bottom), factor);
    }
    const auto terms = few_terms(a, FEW_FOR_LONG);
    if (terms && terms->size() == 1 && bottom == 1) {  // (c x^k)^top
        const ll k = (ll)terms->front();
        Series result(a.size());
        if (k == 0 || top <= ((ll)a.size() - 1) / k) result[k * top] = f.power(a[k], top);
        return result;
    }
    if (terms && a[0] != 0) {  // from a r' = e a' r for r = a^e, one coefficient after the other
        const Residue exponent = f.divide(f.from(top), f.from(bottom)), factor = f.invert(a[0]);
        Series r(a.size());
        r[0] = bottom == 1 ? f.power(a[0], top) : f.one();
        for (size_t n = 1; n < r.size(); n++) {
            Residue sum = 0;
            for (size_t t = 1; t < terms->size() && (*terms)[t] <= n; t++) {
                const size_t k = (*terms)[t];
                Residue weight = f.sub(f.mul(exponent, f.from((ll)k)), f.from((ll)(n - k)));
                sum = f.add(sum, f.mul(weight, f.mul(a[k], r[n - k])));
            }
            r[n] = f.mul(f.mul(sum, factor), f.inverse((ll)n));
        }
        f.limits.tick((ll)(5 * r.size() * terms->size()));
        return r;
    }
    if (bottom != 1) return exp(f, scale(f, log(f, a), f.divide(f.from(top), f.from(bottom))));
    Series result(a.size()), square = a;
    result[0] = f.one();
    for (ll rest = top; rest; rest /= 2) {
        if (rest % 2) result = multiply(f, result, square);
        if (rest > 1) square = multiply(f, square, square);
    }
    return result;
}

// Lagrange: the coefficient of x^n is 1/n times that of x^(n-1) in (x / a)^n. With n = j s + i, that power is a product
// of one of the first s powers and a power of the s-th one. So about 2 sqrt(size) series are enough, and of each
// product only one coefficient is needed.
Series reverse(const Field &f, const Series &a) {
    if (a.size() < 2) return Series(a.size());  // it starts with 0
    if (a[0] != 0 || a[1] == 0) throw EvalError(Failure::Internal, "this series can't be reversed");
    Series one(a.size() - 1), result(a.size());
    one[0] = f.one();
    const Series base = divide(f, one, Series(a.begin() + 1, a.end()));
    size_t s = 1;
    while (s * s < a.size()) s++;
    vector<Series> small(1, one);
    for (size_t i = 1; i < s; i++) small.push_back(multiply(f, small.back(), base));
    const Series step = multiply(f, small.back(), base);
    Series large = one;  // step^j
    for (size_t n = 1; n < a.size(); n++) {
        if (n % s == 0) large = multiply(f, large, step);
        result[n] = f.mul(f.reversed_products(large.data(), small[n % s].data(), n), f.inverse((ll)n));
        f.limits.tick((ll)n);
    }
    return result;
}

// The powers of b in between the s-th ones are used again and again: about 2 sqrt(size) products are enough.
Series compose(const Field &f, const Series &a, const Series &b) {
    const size_t size = min(a.size(), b.size());
    if (size == 0) return {};
    if (b[0] != 0) throw EvalError(Failure::Internal, "a series can only be put into another if it starts with 0");
    const auto terms = few_terms(b, 1);
    if (terms && terms->size() <= 1) {  // a(c x^k)
        Series result(size);
        result[0] = a[0];
        if (terms->empty()) return result;
        const size_t k = terms->front();
        Residue scale = f.one();
        for (size_t i = 1; i * k < size; i++) {
            scale = f.mul(scale, b[k]);
            result[i * k] = f.mul(a[i], scale);
        }
        f.limits.tick((ll)size);
        return result;
    }
    size_t s = 1;
    while (s * s < size) s++;
    Series one(size), result(size);
    one[0] = f.one();
    vector<Series> small(1, one);
    for (size_t i = 1; i < s; i++) small.push_back(multiply(f, small.back(), b));
    const Series step = multiply(f, small.back(), b);
    for (size_t block = (size - 1) / s + 1; block-- > 0;) {  // Horner's method in b^s
        result = multiply(f, result, step);
        for (size_t i = 0; i < s && block * s + i < size; i++) {
            const Residue factor = a[block * s + i];
            if (factor == 0) continue;
            f.add_multiple(&result[i], &small[i][i], size - i, factor);  // small[i] starts with i zeros
            f.limits.tick((ll)size);
        }
    }
    return result;
}

Series derivative(const Field &f, const Series &a) {
    Series result;
    for (size_t n = 1; n < a.size(); n++) result.push_back(f.mul(a[n], f.from((ll)n)));
    f.limits.tick((ll)a.size());
    return result;
}

Series integral(const Field &f, const Series &a) {
    Series result(1);
    for (size_t n = 1; n <= a.size() && (ll)n < f.size(); n++) result.push_back(f.mul(a[n - 1], f.inverse((ll)n)));
    f.limits.tick((ll)a.size());
    return result;
}

Series euler_transform(const Field &f, const Series &a) {  // exp(a(x) + a(x^2)/2 + a(x^3)/3 + ...)
    if (!a.empty() && a[0] != 0)
        throw EvalError(Failure::Internal, "the Euler transform needs a series that starts with 0");
    Series sum(a.size());
    for (size_t m = 1; m < a.size(); m++)
        for (size_t k = 1; k * m < a.size(); k++) sum[k * m] = f.add(sum[k * m], f.mul(a[k], f.inverse((ll)m)));
    f.limits.tick(20 * (ll)a.size());
    return exp(f, sum);
}

// ---- whole numbers from remainders ----

namespace {
// The primes so far, their products, and numbers from their digits: d0 + d1 p0 + d2 p0 p1 + ...
//
// The first LEAF digits are added one by one, each times the product of the primes before it, and so are the next ones.
// Then two such parts are put together at a time, then four, and so on. The products for that are the same for all
// numbers, so they are only calculated once.
class PrimeProducts {
public:
    vector<uint32_t> primes;

    // The number with these digits, or with the digits p - 1 - d
    BigInt number(const vector<uint32_t> &digits, bool complement, Limits &limits) {
        limits.tick((ll)min(digits.size(), LEAF) * (ll)digits.size() / 4);
        return number(digits, complement, 0, digits.size(), limits);
    }

    BigInt product(Limits &limits) { return product(0, primes.size(), limits); }

private:
    static constexpr size_t LEAF = 32;
    static_assert(BigInt::BASE < 1 << 30);

    vector<vector<vector<uint32_t>>> leaves;  // for each part of LEAF primes, the limbs of 1, p0, p0 p1, ...
    map<pair<size_t, size_t>, BigInt> nodes;  // the products of "count" primes from "first" on, for {first, count}

    static BigInt from_limbs(const vector<uint32_t> &limbs) {
        BigInt result;
        result.a = Limbs(vector<int>(limbs.begin(), limbs.end()));
        result.trim();
        return result;
    }

    // the product of the primes from "first" on, a multiple of LEAF, for "count" up to LEAF
    const vector<uint32_t> &leaf_product(size_t first, size_t count) {
        if (leaves.size() <= first / LEAF) leaves.resize(first / LEAF + 1);
        auto &products = leaves[first / LEAF];
        if (products.empty()) products.push_back({1});
        while (products.size() <= count) {
            vector<uint32_t> next = products.back();
            uint64_t carry = 0;
            for (uint32_t &limb : next) {
                carry += (uint64_t)limb * primes[first + products.size() - 1];
                limb = (uint32_t)(carry % BigInt::BASE);
                carry /= BigInt::BASE;
            }
            for (; carry; carry /= BigInt::BASE) next.push_back((uint32_t)(carry % BigInt::BASE));
            products.push_back(std::move(next));
        }
        return products[count];
    }

    // the largest LEAF * 2^k below count, which is above LEAF
    static size_t lower_part(size_t count) {
        size_t part = LEAF;
        while (2 * part < count) part *= 2;
        return part;
    }

    BigInt product(size_t first, size_t count, Limits &limits) {
        if (count <= LEAF) return from_limbs(leaf_product(first, count));
        const size_t part = lower_part(count);
        if (count == 2 * part) return node(first, count, limits);
        return big_mul(node(first, part, limits), product(first + part, count - part, limits), limits);
    }

    const BigInt &node(size_t first, size_t count, Limits &limits) {
        const auto found = nodes.find({first, count});
        if (found != nodes.end()) return found->second;
        if (count == LEAF) return nodes[{first, count}] = from_limbs(leaf_product(first, count));
        const size_t half = count / 2;
        BigInt value = big_mul(node(first, half, limits), node(first + half, half, limits), limits);
        return nodes[{first, count}] = std::move(value);
    }

    BigInt number(const vector<uint32_t> &digits, bool complement, size_t first, size_t count, Limits &limits) {
        if (count > LEAF) {
            const size_t part = lower_part(count);
            const BigInt low = number(digits, complement, first, part, limits);
            const BigInt high = number(digits, complement, first + part, count - part, limits);
            return low + big_mul(high, node(first, part, limits), limits);
        }
        static constexpr size_t AT_ONCE = 15;  // products below 2^60, together with a limb
        array<uint64_t, LEAF + 2> sums{};
        size_t used = 0;
        for (size_t from = 0; from < count; from += AT_ONCE) {
            for (size_t i = from; i < min(from + AT_ONCE, count); i++) {
                const uint64_t digit = complement ? primes[first + i] - 1 - digits[first + i] : digits[first + i];
                const vector<uint32_t> &limbs = leaf_product(first, i);
                for (size_t j = 0; j < limbs.size(); j++) sums[j] += digit * limbs[j];
                used = limbs.size();
            }
            uint64_t carry = 0;
            for (size_t j = 0; j < used || carry; j++) {
                carry += sums[j];
                sums[j] = carry % BigInt::BASE;
                carry /= BigInt::BASE;
            }
        }
        BigInt result;
        result.a = Limbs(sums.size());
        copy(sums.begin(), sums.end(), result.a.begin());
        result.trim();
        return result;
    }
};

// The digits of all numbers that aren't complete yet. The next one always comes from the remainders modulo the next
// prime.
//
// The digits so far stand for x = d0 + d1 p0 + d2 p0 p1 + ..., and the next one is (value - x) / (p0 p1 ...) modulo p.
// That is a sum over all digits with weights that are the same for all numbers. So it takes several numbers at a time,
// and those that follow each other are together in a tile: first digit 0 of all of them, then digit 1, and so on.
class Digits {
public:
    PrimeProducts products;

    explicit Digits(size_t count): open(count, true), tiles((count + WIDTH - 1) / WIDTH), left(count) {
        for (size_t i = 0; i < count; i++) tiles[i / WIDTH].open++;
    }

    bool all_complete() const { return left == 0; }
    bool is_open(size_t which) const { return open[which]; }

    void close(size_t which) {
        open[which] = false;
        left--;
        Tile &tile = tiles[which / WIDTH];
        if (--tile.open == 0) vector<uint32_t>().swap(tile.digits);
    }

    // Calculates the remainders for the next prime that works, and the next digit of all open numbers.
    void next(ll size, const function<Series(const Field &)> &remainders, Limits &limits) {
        with_next_prime(size, below, limits, [&](const Field &f) {
            const Series values = remainders(f);
            if (values.size() < open.size()) throw out_of_range("too few remainders");
            Series weights;  // -p0 p1 ... p(i-1) / (p0 p1 ...), in Montgomery form
            Residue product = f.one();
            for (uint32_t prime : products.primes) {
                weights.push_back(product);
                product = f.mul(product, f.from((ll)prime));
            }
            const Residue factor = f.invert(product), minus = f.negative(factor);
            for (Residue &weight : weights) weight = f.mul(weight, minus);
            const uint32_t plain_factor = f.remainder(factor);

            for (size_t t = 0; t < tiles.size(); t++) {
                vector<uint32_t> &digits = tiles[t].digits;
                if (tiles[t].open == 0) continue;
                limits.tick((ll)(WIDTH * (4 + weights.size() / 4)));
                const ColumnSums sums = column_sums(digits.data(), weights.data(), weights.size());
                for (size_t column = 0; column < WIDTH; column++) {
                    const size_t which = t * WIDTH + column;
                    // A product of a number in Montgomery form and one that isn't, isn't.
                    const uint32_t value = which < open.size() ? f.mul(values[which], plain_factor) : 0;
                    digits.push_back(f.add(value, f.reduce_sum(sums.low[column], sums.high[column])));
                }
            }
            products.primes.push_back(f.p);
        });
    }

    // the digit of an open number for the prime with this index
    uint32_t digit(size_t which, size_t at) const { return tiles[which / WIDTH].digits[at * WIDTH + which % WIDTH]; }
    vector<uint32_t> first_digits(size_t which, size_t count) const {
        vector<uint32_t> result(count);
        for (size_t at = 0; at < count; at++) result[at] = digit(which, at);
        return result;
    }

private:
    static constexpr size_t WIDTH = ColumnSums::COLUMNS;
    struct Tile {
        vector<uint32_t> digits;  // digit i of the number in this column is at i * WIDTH + column
        size_t open = 0;          // how many of them aren't complete
    };

    ll below = 1 << 30;
    vector<char> open;
    vector<Tile> tiles;
    size_t left;
};
}  // namespace

static constexpr double DIGITS_PER_PRIME = 8.7;  // decimal, at least

vector<BigInt> whole_numbers(size_t count, ll size, const function<Series(const Field &)> &remainders, Limits &limits) {
    static constexpr size_t EXTRA = 3;  // digits that show that a number is complete
    vector<BigInt> result(count);
    Digits digits(count);
    const vector<uint32_t> &primes = digits.products.primes;
    while (!digits.all_complete()) {
        digits.next(size, remainders, limits);
        const size_t length = primes.size();
        for (size_t which = 0; which < count && length > EXTRA; which++) {
            if (!digits.is_open(which)) continue;
            bool zeros = true, largest = true;
            for (size_t i = length; i-- > length - EXTRA && (zeros || largest);) {
                const uint32_t digit = digits.digit(which, i);
                zeros &= digit == 0;
                largest &= digit == primes[i] - 1;
            }
            if (!zeros && !largest) continue;
            result[which] = digits.products.number(digits.first_digits(which, length - EXTRA), largest, limits);
            if (largest) result[which] = -(result[which] + BigInt(1));
            limits.check_digits((double)result[which].size());
            digits.close(which);
        }
        limits.check_digits(DIGITS_PER_PRIME * ((double)length - (double)EXTRA - 1));
    }
    return result;
}

// The fraction a / b with a = b x modulo m where both are small, or nothing if there is none. Euclid's algorithm for m
// and x gives such pairs, with a smaller and smaller a and a larger and larger b.
static optional<pair<BigInt, BigInt>> small_fraction(const BigInt &x, const BigInt &m, Limits &limits) {
    static constexpr int EXTRA_DIGITS = 27;
    BigInt a = m, next_a = x, b, next_b = 1;
    euclid_half(a, next_a, b, next_b, limits);
    while (2 * next_a.size() > m.size()) {
        // These steps can't go past a pair with a small a and b, because the quotient after it is far too large.
        if (const EuclidSteps steps = euclid_steps(a, next_a); steps.q != 0) {
            steps.apply(a, next_a, limits);
            steps.apply(b, next_b, limits);
            continue;
        }
        const BigInt quotient = a / next_a;
        limits.tick((ll)(a.a.size() + b.a.size()) * (ll)(quotient.a.size() + 1));
        a = a - quotient * next_a;
        b = b - quotient * next_b;
        swap(a, next_a);
        swap(b, next_b);
    }
    if (next_a.size() + next_b.size() + EXTRA_DIGITS > m.size()) return nullopt;
    if (big_gcd(next_a, next_b, limits) != BigInt(1)) return nullopt;
    if (next_b.sign < 0) return pair{-next_a, -next_b};
    return pair{next_a, next_b};
}

vector<pair<BigInt, BigInt>> fractions(size_t count, ll size, const function<Series(const Field &)> &remainders,
                                       Limits &limits) {
    vector<pair<BigInt, BigInt>> result(count);
    Digits digits(count);
    for (size_t next_try = 5; !digits.all_complete(); next_try += next_try / 2) {
        while (digits.products.primes.size() < next_try) digits.next(size, remainders, limits);
        const BigInt product = digits.products.product(limits);
        for (size_t which = 0; which < count; which++) {
            if (!digits.is_open(which)) continue;
            const BigInt number = digits.products.number(digits.first_digits(which, next_try), false, limits);
            if (auto found = small_fraction(number, product, limits)) {
                result[which] = *found;
                digits.close(which);
            }
        }
        limits.check_digits(DIGITS_PER_PRIME * (double)next_try / 4);
    }
    return result;
}
