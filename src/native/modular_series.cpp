// Power series modulo primes. See modular_series.hpp.

#include <cmath>
#include <deque>
#include <map>
#include <mutex>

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

Modulus::Modulus(uint32_t prime): p(prime) {
    uint32_t inverse = 1;  // of p modulo 2^32: each step doubles the number of correct bits
    for (int round = 0; round < 5; round++) inverse *= 2 - p * inverse;
    minus_inverse = 0 - inverse;
    unit = (uint32_t)(((uint64_t)1 << 32) % p);
    square = (uint32_t)((uint64_t)unit * unit % p);
}

Residue Modulus::power(Residue a, ll exponent) const {
    Residue result = unit;
    for (; exponent; exponent >>= 1, a = mul(a, a))
        if (exponent & 1) result = mul(result, a);
    return result;
}

Residue Modulus::root_of_unity(ll order) const {  // w has this order if w^(order / 2) = -1
    for (Residue base = add(unit, unit);; base = add(base, unit)) {
        const Residue root = power(base, (p - 1) / order);
        if (power(root, order / 2) == p - unit) return root;
    }
}

static constexpr const char *DIVIDES_BY_0 = "the generating function divides by 0";

Residue Modulus::invert(Residue a) const {
    if (a == 0) throw EvalError(Failure::Internal, DIVIDES_BY_0);
    return a == unit ? a : power(a, p - 2);  // most series start with 1
}

// The algorithm of Tonelli and Shanks: p - 1 = 2^e odd, and r^2 = q t, where the order of t is a smaller and smaller
// power of 2. If t is 1, r is the root.
Residue Modulus::root_of_prime(ll q) const {
    if (!has_root(q)) throw UnusablePrime{q};
    const Residue value = from(q);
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

FieldTables::FieldTables(uint32_t prime, ll step): Modulus(prime) {
    const size_t size = (size_t)step / 2;
    inverses = factorials = inverse_factorials = Series(size, unit);
    Residue number = unit;
    for (size_t n = 2; n < size; n++) {
        number = add(number, unit);
        factorials[n] = mul(factorials[n - 1], number);
    }
    inverse_factorials[size - 1] = power(factorials[size - 1], p - 2);
    for (size_t n = size - 1; n >= 2; n--) {
        inverses[n] = mul(inverse_factorials[n], factorials[n - 1]);
        inverse_factorials[n - 1] = mul(inverse_factorials[n], number);
        number = sub(number, unit);
    }

    const Residue root = root_of_unity(step);
    roots.resize(step);
    roots[size] = unit;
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

#ifdef HAS_SIMD_NTT
template <size_t COUNT>
SeveralTables<COUNT>::SeveralTables(const Primes &primes, ll step) {
    const size_t size = (size_t)step / 2;
    Number root, half;
    for (size_t lane = 0; lane < COUNT; lane++) {
        const Modulus &m = each.emplace_back(primes[lane]);
        moduli.p[lane] = m.p, moduli.minus_inverse[lane] = m.minus_inverse;
        square[lane] = m.square, one[lane] = m.unit;
        root[lane] = m.root_of_unity(step), half[lane] = m.invert(m.from(2));
    }
    const SimdSeveral<COUNT> simd(moduli);
    // List n from its first number, where list[n] = list[n - 1] factors[n], or list[n - 1] factors[0] for a step of 0
    const RecurrenceTerms<Number> only_before{{1}, {one}};
    auto products = [&](Number *list, size_t count, const Number &first, const Number *factors, size_t factor_step) {
        list[0] = first;
        simd.continue_recurrence(list, 1, count, only_before, factors, factor_step);
    };
    vector<Number> numbers(size, one);
    simd.multiply_by_index(numbers.data(), numbers.data(), size, 0, one);
    inverses.resize(size), factorials.resize(size), inverse_factorials.resize(size);
    products(factorials.data(), size, one, numbers.data(), 1);

    std::reverse(numbers.begin() + 1, numbers.end());  // the inverse ones from the last one to the first one
    Number last;
    for (size_t lane = 0; lane < COUNT; lane++) last[lane] = each[lane].invert(factorials[size - 1][lane]);
    products(inverse_factorials.data(), size, last, numbers.data(), 1);
    std::reverse(inverse_factorials.begin(), inverse_factorials.end());
    simd.multiply(&inverses[1], &inverse_factorials[1], factorials.data(), size - 1);
    inverses[0] = one;

    roots.resize((size_t)step);
    products(&roots[size], size, one, &root, 0);
    for (size_t j = size - 1; j >= 1; j--) roots[j] = roots[2 * j];
    inverse_lengths.resize((size_t)__builtin_ctzll((unsigned long long)step) + 1);
    products(inverse_lengths.data(), inverse_lengths.size(), one, &half, 0);
}

template <size_t COUNT>
size_t SeveralTables<COUNT>::bytes() const {
    const size_t numbers = inverses.size() + factorials.size() + inverse_factorials.size() + roots.size();
    return sizeof(SeveralTables) + numbers * sizeof(Number);
}
#endif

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

    shared_ptr<const FieldTables> tables(uint32_t prime, ll step) { return find<FieldTables>(prime, step); }
#ifdef HAS_SIMD_NTT
    template <size_t COUNT>
    shared_ptr<const SeveralTables<COUNT>> tables(const array<uint32_t, COUNT> &primes, ll step) {
        return find<SeveralTables<COUNT>>(primes, step);
    }
#endif

private:
    static constexpr ll FIRST = 1 << 30;
    static constexpr size_t MOST_BYTES = 64 << 20;

    template <class Primes, class Tables>
    using Known = map<Primes, shared_ptr<const Tables>>;

    struct Group {  // for one step
        vector<uint32_t> primes;
#ifdef HAS_SIMD_NTT
        tuple<Known<uint32_t, FieldTables>, Known<array<uint32_t, 4>, SeveralTables<4>>,
              Known<array<uint32_t, 8>, SeveralTables<8>>> tables;
#else
        tuple<Known<uint32_t, FieldTables>> tables;
#endif
        size_t bytes = 0;  // of all tables
        ll last_use = 0;
    };

    template <class Tables, class Primes>
    shared_ptr<const Tables> find(const Primes &primes, ll step) {
        using List = Known<Primes, Tables>;
        {
            lock_guard<mutex> guard(lock);
            Group &group = groups[step];
            group.last_use = ++uses;
            const List &list = get<List>(group.tables);
            if (const auto found = list.find(primes); found != list.end()) return found->second;
        }
        const auto made = make_shared<const Tables>(primes, step);  // without the lock, because it can take long
        lock_guard<mutex> guard(lock);
        Group &group = groups[step];
        make_room(made->bytes(), step);
        if (bytes + made->bytes() <= MOST_BYTES && get<List>(group.tables).emplace(primes, made).second) {
            bytes += made->bytes();
            group.bytes += made->bytes();
        }
        return made;
    }

    // Forgets the tables of the other groups, those that weren't used for the longest time first. A Field that is still
    // there keeps its own.
    void make_room(size_t needed, ll step) {
        while (bytes + needed > MOST_BYTES) {
            Group *oldest = nullptr;
            for (auto &[other, group] : groups)
                if (other != step && group.bytes > 0 && (!oldest || group.last_use < oldest->last_use)) oldest = &group;
            if (!oldest) return;
            bytes -= oldest->bytes;
            oldest->bytes = 0;
            oldest->tables = {};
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
    : Modulus(prime), limits(limits), length(max(size, 2LL)), tables(field_cache().tables(prime, prime_step(size))) {
    limits.tick(20 * size);  // the same with and without new tables, so that the count doesn't depend on what came before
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

optional<ll> Field::small_value(Residue a, ll most) const {
    const ll value = remainder(a), other = value - p;
    return value <= most ? optional(value) : -other <= most ? optional(other) : nullopt;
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
        transform_work += (ll)a.size() * 16;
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
        transform_work += (ll)a.size() * 16;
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

// ---- lists ----

void Field::add(Residue *to, const Residue *a, const Residue *b, size_t count) const {
    for (size_t i = 0; i < count; i++) to[i] = add(a[i], b[i]);
}
void Field::subtract(Residue *to, const Residue *a, const Residue *b, size_t count) const {
    for (size_t i = 0; i < count; i++) to[i] = sub(a[i], b[i]);
}
void Field::scale(Residue *to, const Residue *from, size_t count, Residue factor) const {
    for (size_t i = 0; i < count; i++) to[i] = mul(from[i], factor);
}
void Field::multiply(Residue *to, const Residue *a, const Residue *b, size_t count) const {
    for (size_t i = 0; i < count; i++) to[i] = mul(a[i], b[i]);
}
void Field::multiply_by_index(Residue *to, const Residue *from, size_t count, ll start) const {
    Residue index = this->from(start);
    for (size_t i = 0; i < count; i++, index = add(index, unit)) to[i] = mul(from[i], index);
}

void Field::add_multiple(Residue *to, const Residue *from, size_t count, Residue factor, size_t step) const {
    if (step == 1) {  // the quotient is as in FieldTables
        ::add_multiple(to, from, count, reduce(factor), factor * minus_inverse, p);
        return;
    }
    for (size_t i = 0; i < count; i++) to[i * step] = add(to[i * step], mul(from[i], factor));
}

void Field::continue_recurrence(Residue *r, size_t from, size_t count, const RecurrenceTerms<Residue> &terms,
                                const Residue *factors, size_t factor_step) const {
    if (terms.back.size() == 1 && terms.slopes.empty() && !factors) {  // such as for dividing by 1 - x^k
        const size_t k = terms.back[0];
        const Residue weight = terms.weights[0];
        if (weight == unit)
            for (size_t n = max(from, k); n < count; n++) r[n] = add(r[n], r[n - k]);
        else
            for (size_t n = max(from, k); n < count; n++) r[n] = add(r[n], mul(r[n - k], weight));
        return;
    }
    Series weights = terms.weights;
    for (size_t n = from; n < count; n++) {
        Residue sum = r[n];
        for (size_t t = 0; t < terms.back.size() && terms.back[t] <= n; t++)
            sum = add(sum, mul(weights[t], r[n - terms.back[t]]));
        r[n] = factors ? mul(sum, factors[n * factor_step]) : sum;
        for (size_t t = 0; t < terms.slopes.size(); t++) weights[t] = add(weights[t], terms.slopes[t]);
    }
}

size_t Field::next_not_zero(const Residue *a, size_t from, size_t count) {
    static constexpr size_t AT_ONCE = 16;  // so many zeros in a row are found faster than one by one
    while (from < count && a[from] == 0) {
        Residue any = 1;
        if (from + AT_ONCE <= count) {
            any = 0;
            for (size_t i = 0; i < AT_ONCE; i++) any |= a[from + i];
        }
        from += any == 0 ? AT_ONCE : 1;
    }
    return from;
}

// ---- several primes at a time ----

#ifdef HAS_SIMD_NTT
template <size_t COUNT>
SeveralField<COUNT>::SeveralField(const Primes &primes, ll size, Limits &limits)
    : limits(limits), length(max(size, 2LL)), tables(field_cache().tables(primes, prime_step(size))),
      simd(tables->moduli) {
    limits.tick(20 * size);  // as for a Field
}

template <size_t COUNT>
auto SeveralField<COUNT>::power(Number a, ll exponent) const -> Number {
    Number result = one();
    for (; exponent; exponent >>= 1) {
        if (exponent & 1) result = mul(result, a);
        if (exponent > 1) a = mul(a, a);
    }
    return result;
}

template <size_t COUNT>
auto SeveralField<COUNT>::invert(const Number &a) const -> Number {  // a^(p - 2), where each prime has other bits
    if (a == one()) return a;
    if (a == 0) throw EvalError(Failure::Internal, DIVIDES_BY_0);
    if (count(a.lanes.begin(), a.lanes.end(), 0u)) throw DifferentPrimes();
    static constexpr int BITS = 30;
    Number result = one(), power = a;
    for (int bit = 0; bit < BITS; bit++) {
        Number factor = one();
        for (size_t lane = 0; lane < COUNT; lane++)
            if ((tables->moduli.p[lane] - 2) >> bit & 1) factor[lane] = power[lane];
        result = mul(result, factor);
        power = mul(power, power);
    }
    return result;
}

template <size_t COUNT>
auto SeveralField<COUNT>::from(ll value) const -> Number {
    Number result;
    if (value > -(1 << 29) && value < 1 << 29) {  // below all primes
        result.lanes.fill((unsigned)abs(value));
        result = mul(result, tables->square);
        return value < 0 ? negative(result) : result;
    }
    for (size_t lane = 0; lane < COUNT; lane++) result[lane] = tables->each[lane].from(value);
    return result;
}

template <size_t COUNT>
auto SeveralField<COUNT>::from(const Num &value) const -> Number {
    if (value.is_small()) return from(value.small());
    const BigInt big = value.to_big();
    limits.tick((ll)big.a.size());
    const Number base = from((ll)BigInt::BASE);
    Number result, limb;
    for (size_t at = big.a.size(); at-- > 0;) {
        limb.lanes.fill((unsigned)big.a[at]);  // below 2^30, which is below 2p
        result = add(mul(result, base), mul(limb, tables->square));
    }
    return big.sign < 0 ? negative(result) : result;
}

template <size_t COUNT>
optional<ll> SeveralField<COUNT>::small_value(const Number &a, ll most) const {
    const ll value = tables->each[0].remainder(a[0]), other = value - tables->moduli.p[0];
    const ll found = value <= most ? value : other;
    return -found <= most && from(found) == a ? optional(found) : nullopt;
}

template <size_t COUNT>
auto SeveralField<COUNT>::square_root(ll value) const -> Number {
    if (value == 0) return 0;
    Number result = value < 0 ? imaginary_unit() : one();
    for (auto [prime, exponent] : factorize(abs(value), limits)) {
        result = mul(result, power(from(prime), exponent / 2));
        if (exponent % 2 == 0) continue;
        Number root;
        for (size_t lane = 0; lane < COUNT; lane++) root[lane] = tables->each[lane].root_of_prime(prime);
        result = mul(result, root);
    }
    return result;
}

template <size_t COUNT>
void SeveralField<COUNT>::transform(Series &a) const {
    limits.tick((ll)a.size() * 16);
    simd.transform(a.data(), a.size(), tables->roots.data());
}
template <size_t COUNT>
void SeveralField<COUNT>::transform_back(Series &a) const {
    limits.tick((ll)a.size() * 16);
    simd.transform_back(a.data(), a.size(), tables->roots.data());
    std::reverse(a.begin() + 1, a.end());  // as in Field::transform_back_scalar
    scale(a.data(), a.data(), a.size(), tables->inverse_lengths[(size_t)__builtin_ctzll(a.size())]);
}

template class SeveralField<4>;
#ifdef HAS_EIGHT_LANES
template class SeveralField<8>;
#endif
#endif

// ---- series ----
//
// These are templates for a Field or a SeveralField.

// With so few terms, taking one after the other is faster than a transform. A long division, exp or power needs several
// of those.
static constexpr size_t FEW = 16, FEW_FOR_LONG = 64;

// Up to these lengths, calculating one coefficient after the other, each as a sum over the earlier ones, is faster than
// transforms. A division needs several of those, exp even more, and a product only three.
static constexpr size_t SHORT_PRODUCT = 90, SHORT_DIVISION = 900, SHORT_EXP = 1800;
static size_t few_for(size_t size) { return clamp(size / 16, FEW, FEW_FOR_LONG); }  // for a division or exp
static ll ticks_for_short(size_t size) { return (ll)(size * (size / 8 + 10)); }

// The positions of the terms that aren't 0, or nothing if there are more than that. A term with a high power of x counts
// less, because it is only multiplied by the few terms that aren't above the last power then.
template <class F>
static optional<vector<size_t>> few_terms(const F &, const SeriesOf<F> &a, size_t most) {
    vector<size_t> found;
    found.reserve(min(most, a.size()) + 1);
    size_t rest = most * a.size();
    for (size_t i = 0; (i = F::next_not_zero(a.data(), i, a.size())) < a.size();) {
        const size_t work = a.size() - i;
        if (work > rest) return nullopt;
        rest -= work;
        found.push_back(i++);
    }
    return found;
}

template <class Numbers>
static Numbers first_terms(const Numbers &a, size_t count) {
    return Numbers(a.begin(), a.begin() + (ptrdiff_t)min(count, a.size()));
}

template <class F>
SeriesOf<F> add(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    SeriesOf<F> result(min(a.size(), b.size()));
    f.add(result.data(), a.data(), b.data(), result.size());
    f.limits.tick((ll)result.size());
    return result;
}

template <class F>
SeriesOf<F> subtract(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    SeriesOf<F> result(min(a.size(), b.size()));
    f.subtract(result.data(), a.data(), b.data(), result.size());
    f.limits.tick((ll)result.size());
    return result;
}

template <class F>
SeriesOf<F> scale(const F &f, SeriesOf<F> a, typename F::Number factor) {
    f.scale(a.data(), a.data(), a.size(), factor);
    f.limits.tick((ll)a.size());
    return a;
}

// a times the few terms of b
template <class F>
static SeriesOf<F> multiply_few(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b, const vector<size_t> &terms) {
    SeriesOf<F> result(min(a.size(), b.size()));
    for (size_t shift : terms) {
        if (shift >= result.size()) break;
        f.add_multiple(&result[shift], a.data(), result.size() - shift, b[shift]);
        f.limits.tick((ll)(result.size() - shift));
    }
    return result;
}

template <class F>
SeriesOf<F> multiply(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    if (auto terms = few_terms(f, b, FEW)) return multiply_few(f, a, b, *terms);
    if (auto terms = few_terms(f, a, FEW)) return multiply_few(f, b, a, *terms);
    const size_t size = min(a.size(), b.size());
    if (size <= SHORT_PRODUCT) {
        SeriesOf<F> result(size);
        for (size_t n = 0; n < size; n++) result[n] = f.reversed_products(a.data(), b.data(), n + 1);
        f.limits.tick(ticks_for_short(size));
        return result;
    }
    size_t length = 1;
    while (length < 2 * size) length *= 2;
    SeriesOf<F> x = first_terms(a, size);
    x.resize(length);
    f.transform(x);
    if (&a == &b || equal(a.begin(), a.begin() + (ptrdiff_t)size, b.begin())) {
        f.pointwise_mul(x, x);
    } else {
        SeriesOf<F> y = first_terms(b, size);
        y.resize(length);
        f.transform(y);
        f.pointwise_mul(x, y);
    }
    f.transform_back(x);
    x.resize(size);
    return x;
}

template <class F>
static SeriesOf<F> divide_short(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {  // b doesn't start with 0
    SeriesOf<F> result(min(a.size(), b.size()));
    const typename F::Number factor = f.invert(b[0]);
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
template <class F>
static SeriesOf<F> invert(const F &f, const SeriesOf<F> &a) {
    SeriesOf<F> one(short_start(a.size(), SHORT_DIVISION / 3));
    one[0] = f.one();
    SeriesOf<F> g = divide_short(f, one, a);
    while (g.size() < a.size()) {
        const size_t size = min(2 * g.size(), a.size());
        g.resize(size);
        SeriesOf<F> rest = scale(f, multiply(f, first_terms(a, size), g), f.from(-1));
        rest[0] = f.add(rest[0], f.from(2));
        g = multiply(f, g, rest);
    }
    return g;
}

template <class F>
SeriesOf<F> divide(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    using Number = typename F::Number;
    size_t zeros = 0;
    while (zeros < b.size() && b[zeros] == 0) zeros++;
    if (zeros == b.size()) throw EvalError(Failure::Internal, DIVIDES_BY_0);
    if (zeros) {
        for (size_t i = 0; i < min(zeros, a.size()); i++)
            if (a[i] != 0) throw EvalError(Failure::Internal, "the generating function isn't a power series");
        if (a.size() <= zeros) return {};
        return divide(f, SeriesOf<F>(a.begin() + (ptrdiff_t)zeros, a.end()),
                      SeriesOf<F>(b.begin() + (ptrdiff_t)zeros, b.end()));
    }
    SeriesOf<F> result(min(a.size(), b.size()));  // long division
    const bool is_short = result.size() <= SHORT_DIVISION;
    const auto terms = few_terms(f, b, few_for(result.size()));
    if (!terms) return is_short ? divide_short(f, a, b) : multiply(f, a, invert(f, b));
    if (b[0] == f.one() && terms->size() <= 2) {  // by 1 + c x^k, or by 1
        copy(a.begin(), a.begin() + (ptrdiff_t)result.size(), result.begin());
        f.limits.tick((ll)result.size());
        if (terms->size() == 1) return result;
        const size_t k = (*terms)[1];
        f.continue_recurrence(result.data(), k, result.size(), {{k}, {f.negative(b[k])}});
        f.limits.tick(max(0LL, (ll)result.size() - (ll)k));
        return result;
    }
    const Number factor = f.invert(b[0]);
    RecurrenceTerms<Number> others;
    for (size_t t = 1; t < terms->size(); t++) {
        others.back.push_back((*terms)[t]);
        others.weights.push_back(f.negative(b[(*terms)[t]]));
    }
    copy(a.begin(), a.begin() + (ptrdiff_t)result.size(), result.begin());
    f.continue_recurrence(result.data(), 0, result.size(), others, &factor, 0);
    f.limits.tick((ll)(result.size() * terms->size()));
    return result;
}

template <class F>
SeriesOf<F> log(const F &f, const SeriesOf<F> &a) {
    if (!a.empty() && a[0] != f.one()) throw EvalError(Failure::Internal, "log needs a series that starts with 1");
    SeriesOf<F> slope(a.size());  // x a'(x), because x log(a)' = x a' / a
    f.multiply_by_index(slope.data(), a.data(), a.size(), 0);
    SeriesOf<F> result = divide(f, slope, a);
    if (result.size() > 1) f.multiply(&result[1], &result[1], f.inverses() + 1, result.size() - 1);
    return result;
}

template <class F>
SeriesOf<F> exp(const F &f, const SeriesOf<F> &a) {
    using Number = typename F::Number;
    if (!a.empty() && a[0] != 0) throw EvalError(Failure::Internal, "exp needs a series that starts with 0");
    if (a.empty()) return {};
    if (const auto terms = few_terms(f, a, few_for(a.size()))) {  // from e' = a' e, one coefficient after the other
        SeriesOf<F> e(a.size());
        if (terms->size() == 1) {  // the sum of (c x^k)^n / n!
            const size_t k = terms->front();
            Number power = f.one();
            for (size_t n = 0; n * k < e.size(); n++) {
                e[n * k] = f.mul(power, f.inverse_factorial((ll)n));
                power = f.mul(power, a[k]);
            }
            f.limits.tick((ll)e.size());
            return e;
        }
        RecurrenceTerms<Number> weighted{*terms, {}};
        for (size_t k : *terms) weighted.weights.push_back(f.mul(a[k], f.from((ll)k)));
        e[0] = f.one();
        f.continue_recurrence(e.data(), 1, e.size(), weighted, f.inverses());
        f.limits.tick((ll)(e.size() * (terms->size() + 1)));
        return e;
    }
    // the same with all terms, and if there are too many for that, Newton's method: if e is correct up to x^k, then
    // e (1 + a - log e) is up to x^(2k)
    SeriesOf<F> weighted(short_start(a.size(), SHORT_EXP)), e(weighted.size());
    f.multiply_by_index(weighted.data(), a.data(), e.size(), 0);
    e[0] = f.one();
    for (size_t n = 1; n < e.size(); n++)
        e[n] = f.mul(f.reversed_products(weighted.data() + 1, e.data(), n), f.inverse((ll)n));
    f.limits.tick(ticks_for_short(e.size()));
    while (e.size() < a.size()) {
        const size_t size = min(2 * e.size(), a.size());
        e.resize(size);
        SeriesOf<F> rest = subtract(f, first_terms(a, size), log(f, e));
        rest[0] = f.add(rest[0], f.one());
        e = multiply(f, e, rest);
    }
    return e;
}

// The root of a small whole number, or of 1 divided by one, as power() needs it
template <class F>
static typename F::Number root_of_start(const F &f, typename F::Number start, ll degree) {
    using Number = typename F::Number;
    static constexpr ll SMALL = 100000;
    auto root_of = [&](const Number &number) -> optional<Number> {
        const ll value = f.small_value(number, SMALL).value_or(0);
        if (value == 0) return nullopt;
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

template <class F>
SeriesOf<F> power(const F &f, const SeriesOf<F> &a, ll top, ll bottom) {
    using Number = typename F::Number;
    if (a.empty()) return a;
    if (bottom == 1 && top < 0) {
        SeriesOf<F> one(a.size());
        one[0] = f.one();
        return power(f, divide(f, one, a), -top, 1);
    }
    if (const size_t zeros = (size_t)(find_if(a.begin(), a.end(), [](const Number &c) { return c != 0; }) - a.begin());
        bottom != 1 && zeros > 0 && zeros < a.size() && top > 0 && (ll)zeros * top % bottom == 0) {
        const SeriesOf<F> rest(a.begin() + (ptrdiff_t)zeros, a.end());  // a / x^zeros
        const SeriesOf<F> root = power(f, rest, top, bottom);
        SeriesOf<F> result(zeros * (size_t)top / (size_t)bottom);
        result.insert(result.end(), root.begin(), root.end());
        result.resize(min(result.size(), a.size()));
        return result;
    }
    if (bottom != 1 && a[0] != f.one()) {  // the root of the first number, times that of a series that starts with 1
        const Number root = root_of_start(f, a[0], bottom);
        const Number factor = top < 0 ? f.invert(f.power(root, -top)) : f.power(root, top);
        return scale(f, power(f, scale(f, a, f.invert(a[0])), top, bottom), factor);
    }
    const auto terms = few_terms(f, a, FEW_FOR_LONG);
    if (terms && terms->size() == 1 && bottom == 1) {  // (c x^k)^top
        const ll k = (ll)terms->front();
        SeriesOf<F> result(a.size());
        if (k == 0 || top <= ((ll)a.size() - 1) / k) result[k * top] = f.power(a[k], top);
        return result;
    }
    if (terms && a[0] != 0) {  // from a r' = e a' r for r = a^e, one coefficient after the other
        // r[n] is the sum of ((e + 1) k - n) a[k] r[n - k], divided by n a[0]
        const Number next_exponent = f.divide(f.from(top + bottom), f.from(bottom)), factor = f.invert(a[0]);
        SeriesOf<F> r(a.size());
        r[0] = bottom == 1 ? f.power(a[0], top) : f.one();
        RecurrenceTerms<Number> others;
        for (size_t t = 1; t < terms->size(); t++) {
            const size_t k = (*terms)[t];
            const Number from_a = f.mul(a[k], factor), at_1 = f.sub(f.mul(next_exponent, f.from((ll)k)), f.one());
            others.back.push_back(k);
            others.weights.push_back(f.mul(at_1, from_a));
            others.slopes.push_back(f.negative(from_a));
        }
        f.continue_recurrence(r.data(), 1, r.size(), others, f.inverses());
        f.limits.tick((ll)(5 * r.size() * terms->size()));
        return r;
    }
    if (bottom != 1) return exp(f, scale(f, log(f, a), f.divide(f.from(top), f.from(bottom))));
    SeriesOf<F> result(a.size()), square = a;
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
template <class F>
SeriesOf<F> reverse(const F &f, const SeriesOf<F> &a) {
    if (a.size() < 2) return SeriesOf<F>(a.size());  // it starts with 0
    if (a[0] != 0 || a[1] == 0) throw EvalError(Failure::Internal, "this series can't be reversed");
    SeriesOf<F> one(a.size() - 1), result(a.size());
    one[0] = f.one();
    const SeriesOf<F> base = divide(f, one, SeriesOf<F>(a.begin() + 1, a.end()));
    size_t s = 1;
    while (s * s < a.size()) s++;
    vector<SeriesOf<F>> small(1, one);
    for (size_t i = 1; i < s; i++) small.push_back(multiply(f, small.back(), base));
    const SeriesOf<F> step = multiply(f, small.back(), base);
    SeriesOf<F> large = one;  // step^j
    for (size_t n = 1; n < a.size(); n++) {
        if (n % s == 0) large = multiply(f, large, step);
        result[n] = f.mul(f.reversed_products(large.data(), small[n % s].data(), n), f.inverse((ll)n));
        f.limits.tick((ll)n);
    }
    return result;
}

// The powers of b in between the s-th ones are used again and again: about 2 sqrt(size) products are enough.
template <class F>
SeriesOf<F> compose(const F &f, const SeriesOf<F> &a, const SeriesOf<F> &b) {
    using Number = typename F::Number;
    const size_t size = min(a.size(), b.size());
    if (size == 0) return {};
    if (b[0] != 0) throw EvalError(Failure::Internal, "a series can only be put into another if it starts with 0");
    const auto terms = few_terms(f, b, 1);
    if (terms && terms->size() <= 1) {  // a(c x^k)
        SeriesOf<F> result(size);
        result[0] = a[0];
        if (terms->empty()) return result;
        const size_t k = terms->front();
        Number scale = f.one();
        for (size_t i = 1; i * k < size; i++) {
            scale = f.mul(scale, b[k]);
            result[i * k] = f.mul(a[i], scale);
        }
        f.limits.tick((ll)size);
        return result;
    }
    size_t s = 1;
    while (s * s < size) s++;
    SeriesOf<F> one(size), result(size);
    one[0] = f.one();
    vector<SeriesOf<F>> small(1, one);
    for (size_t i = 1; i < s; i++) small.push_back(multiply(f, small.back(), b));
    const SeriesOf<F> step = multiply(f, small.back(), b);
    for (size_t block = (size - 1) / s + 1; block-- > 0;) {  // Horner's method in b^s
        result = multiply(f, result, step);
        for (size_t i = 0; i < s && block * s + i < size; i++) {
            const Number factor = a[block * s + i];
            if (factor == 0) continue;
            f.add_multiple(&result[i], &small[i][i], size - i, factor);  // small[i] starts with i zeros
            f.limits.tick((ll)size);
        }
    }
    return result;
}

template <class F>
SeriesOf<F> derivative(const F &f, const SeriesOf<F> &a) {
    SeriesOf<F> result(a.empty() ? 0 : a.size() - 1);
    f.multiply_by_index(result.data(), a.data() + 1, result.size(), 1);
    f.limits.tick((ll)a.size());
    return result;
}

template <class F>
SeriesOf<F> integral(const F &f, const SeriesOf<F> &a) {
    const size_t count = min(a.size(), (size_t)f.size() - 1);
    SeriesOf<F> result(count + 1);
    f.multiply(result.data() + 1, a.data(), f.inverses() + 1, count);
    f.limits.tick((ll)a.size());
    return result;
}

template <class F>
SeriesOf<F> euler_transform(const F &f, const SeriesOf<F> &a) {  // exp(a(x) + a(x^2)/2 + a(x^3)/3 + ...)
    if (!a.empty() && a[0] != 0)
        throw EvalError(Failure::Internal, "the Euler transform needs a series that starts with 0");
    SeriesOf<F> sum(a.size());
    for (size_t m = 1; m < a.size(); m++)
        f.add_multiple(&sum[m], &a[1], (a.size() - 1) / m, f.inverse((ll)m), m);
    f.limits.tick(20 * (ll)a.size());
    return exp(f, sum);
}

// All of them for one kind of field
#define INSTANTIATE_SERIES(F)                                                     \
    template SeriesOf<F> add(const F &, const SeriesOf<F> &, const SeriesOf<F> &);      \
    template SeriesOf<F> subtract(const F &, const SeriesOf<F> &, const SeriesOf<F> &); \
    template SeriesOf<F> scale(const F &, SeriesOf<F>, F::Number);                      \
    template SeriesOf<F> multiply(const F &, const SeriesOf<F> &, const SeriesOf<F> &); \
    template SeriesOf<F> divide(const F &, const SeriesOf<F> &, const SeriesOf<F> &);   \
    template SeriesOf<F> exp(const F &, const SeriesOf<F> &);                           \
    template SeriesOf<F> log(const F &, const SeriesOf<F> &);                           \
    template SeriesOf<F> power(const F &, const SeriesOf<F> &, ll, ll);                 \
    template SeriesOf<F> reverse(const F &, const SeriesOf<F> &);                       \
    template SeriesOf<F> compose(const F &, const SeriesOf<F> &, const SeriesOf<F> &);  \
    template SeriesOf<F> derivative(const F &, const SeriesOf<F> &);                    \
    template SeriesOf<F>(::integral)(const F &, const SeriesOf<F> &); /* not std */     \
    template SeriesOf<F> euler_transform(const F &, const SeriesOf<F> &);
INSTANTIATE_SERIES(Field)
#ifdef HAS_SIMD_NTT
INSTANTIATE_SERIES(FourField)
#endif
#ifdef HAS_EIGHT_LANES
INSTANTIATE_SERIES(EightField)
#endif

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
    size_t count_open() const { return left; }
    bool is_open(size_t which) const { return open[which]; }

    void close(size_t which) {
        open[which] = false;
        left--;
        Tile &tile = tiles[which / WIDTH];
        if (--tile.open == 0) vector<uint32_t>().swap(tile.digits);
    }

    // the next digit of all open numbers, from the remainders modulo the next prime
    void next(const Modulus &m, const Series &values, Limits &limits) {
        if (values.size() < open.size()) throw out_of_range("too few remainders");
        Series weights;  // -p0 p1 ... p(i-1) / (p0 p1 ...), in Montgomery form
        Residue product = m.one();
        for (uint32_t prime : products.primes) {
            weights.push_back(product);
            product = m.mul(product, m.from((ll)prime));
        }
        const Residue factor = m.invert(product), minus = m.negative(factor);
        for (Residue &weight : weights) weight = m.mul(weight, minus);
        const uint32_t plain_factor = m.remainder(factor);

        for (size_t t = 0; t < tiles.size(); t++) {
            vector<uint32_t> &digits = tiles[t].digits;
            if (tiles[t].open == 0) continue;
            limits.tick((ll)(WIDTH * (4 + weights.size() / 4)));
            const ColumnSums sums = column_sums(digits.data(), weights.data(), weights.size());
            for (size_t column = 0; column < WIDTH; column++) {
                const size_t which = t * WIDTH + column;
                // A product of a number in Montgomery form and one that isn't, isn't.
                const uint32_t value = which < open.size() ? m.mul(values[which], plain_factor) : 0;
                digits.push_back(m.add(value, m.reduce_sum(sums.low[column], sums.high[column])));
            }
        }
        products.primes.push_back(m.p);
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

    vector<char> open;
    vector<Tile> tiles;
    size_t left;
};

static constexpr const char *TOO_MANY_ROOTS = "the formula has too many different roots";
static constexpr int MOST_REFUSED = 500;  // primes in a row
static constexpr ll LONG_SERIES = 1100;   // For these, how many primes to use at once follows other rules

// The remainders modulo one prime after the other. If it can, it calculates those for several primes at once, and then
// gives them one by one. Everything that can be seen from outside is the same with and without that: the primes, the
// errors, and the counted work, which is that of one prime each time.
class NextRemainders {
public:
    NextRemainders(ll size, const Remainders &remainders, Limits &limits)
        : size(size), remainders(remainders), limits(limits) {}

    // "left" is about how many primes are still needed. That only decides how many to use at once.
    pair<Modulus, Series> next([[maybe_unused]] double left) {
#ifdef HAS_SIMD_NTT
        if (waiting.empty() && one_by_one == 0 && size <= MOST_FOR_SEVERAL && can_use_simd()) next_several(left);
        if (!waiting.empty()) {
            if (!first_waits) limits.tick(work_of_each);  // the first one has counted already
            first_waits = false;
            pair<Modulus, Series> result = std::move(waiting.front());
            waiting.pop_front();
            return result;
        }
        if (one_by_one) one_by_one--;
        primes_used++;
#endif
        for (int refused = 0; refused < MOST_REFUSED; refused++) {
            const ll start = below, work = own_work();
            try {
                const Field f(next_prime(), size, limits);
                pair<Modulus, Series> result{f, remainders.one(f)};
                static constexpr double MOST = 0.7;
                mostly_transforms = (double)f.transform_work > MOST * (double)(own_work() - work);
                return result;
            }
            catch (const UnusablePrime &unusable) {
                if (unusable.root) try_again(unusable.root, start, work);
            }
        }
        throw EvalError(Failure::Internal, TOO_MANY_ROOTS);
    }

private:
    const ll size;
    const Remainders &remainders;
    Limits &limits;
    ll below = 1 << 30;
    vector<ll> roots;  // Only primes where these numbers have a square root work
    bool mostly_transforms = false;  // Is that most of the work for the last single prime?

    uint32_t next_prime() {
        for (int refused = 0; refused < MOST_REFUSED; refused++) {
            below = Field::prime_for(size, below);
            const Modulus m((uint32_t)below);
            if (all_of(roots.begin(), roots.end(), [&m](ll q) { return m.has_root(q); })) return m.p;
        }
        throw EvalError(Failure::Internal, TOO_MANY_ROOTS);
    }

    ll own_work() const { return limits.work() - remainders.shared_work(); }

    // From the primes below "start" on, now that it is known which root they need. The work doesn't count, because it
    // depends on how many primes are used at once.
    void try_again(ll root, ll start, ll work) {
        roots.push_back(root);
        below = start;
        limits.take_back(own_work() - work);
    }

#ifdef HAS_SIMD_NTT
    static constexpr ll MOST_FOR_SEVERAL = 1 << 17;  // longer series need too much memory

    deque<pair<Modulus, Series>> waiting;
    bool first_waits = false;
    size_t primes_used = 0;
    ll work_of_each = 0;
    size_t one_by_one = 0;  // so many of the next primes can't be used together

    // Four primes take about half as long as eight for a recurrence, and as long as them for transforms, where SIMD is
    // fast for one prime too: there, eight take as long as six single ones. These rules were the best ones for 650
    // sequences. Every number needs at least four primes. Long series have more transforms.
    void next_several(double left) {
        static constexpr double FEW_LEFT = 3;
#ifdef HAS_EIGHT_LANES
        static constexpr size_t ALWAYS_NEEDED = 4;
        if (remainders.eight) {
            if (primes_used < ALWAYS_NEEDED) {
                if (remainders.four && size <= LONG_SERIES) next_several(remainders.four);
                else one_by_one = ALWAYS_NEEDED;
            } else {
                if (left >= FEW_LEFT) next_several(remainders.eight);
                else one_by_one = 8 - (primes_used - ALWAYS_NEEDED) % 8;
            }
            return;
        }
#endif
        // Without eight, four at once are never better for transforms. The first prime shows how many there are.
        if (!remainders.four) return;
        if (primes_used == 0) one_by_one = 1;
        else if (mostly_transforms || left < FEW_LEFT) one_by_one = 4;
        else next_several(remainders.four);
    }

    template <size_t COUNT>
    void next_several(const function<SeveralSeries<COUNT>(const SeveralField<COUNT> &)> &values_for) {
        SeveralSeries<COUNT> values;
        array<uint32_t, COUNT> primes;
        for (int refused = 0; values.empty(); refused++) {
            const ll start = below, work = own_work();
            auto use_one_by_one = [&] {
                below = start;
                one_by_one = COUNT;
                limits.take_back(own_work() - work);
            };
            try {
                for (uint32_t &prime : primes) prime = next_prime();
            }
            catch (const EvalError &) {  // there aren't so many left, but perhaps fewer are enough
                return use_one_by_one();
            }
            try {
                values = values_for(SeveralField<COUNT>(primes, size, limits));
                work_of_each = own_work() - work;
            }
            catch (const UnusablePrime &unusable) {
                if (!unusable.root || refused == MOST_REFUSED) return use_one_by_one();
                try_again(unusable.root, start, work);
            }
            catch (const DifferentPrimes &) {
                return use_one_by_one();
            }
        }
        for (size_t lane = 0; lane < COUNT; lane++) {
            Series &numbers = waiting.emplace_back(Modulus(primes[lane]), Series(values.size())).second;
            for (size_t i = 0; i < values.size(); i++) numbers[i] = values[i][lane];
        }
        first_waits = true;
        primes_used += COUNT;
    }
#endif
};
}  // namespace

static constexpr double DIGITS_PER_PRIME = 8.7;  // decimal, at least

vector<BigInt> whole_numbers(size_t count, ll size, const function<Series(const Field &)> &remainders, Limits &limits) {
    return whole_numbers(count, size, Remainders{remainders}, limits);
}

vector<BigInt> whole_numbers(size_t count, ll size, const Remainders &remainders, Limits &limits) {
    static constexpr size_t EXTRA = 3;  // digits that show that a number is complete
    vector<BigInt> result(count);
    Digits digits(count);
    NextRemainders source(size, remainders, limits);
    const vector<uint32_t> &primes = digits.products.primes;
    while (!digits.all_complete()) {
        // The n-th number often has about as many digits as n or, mostly in long lists, as the square root of n.
        const double known = (double)primes.size() - (double)EXTRA;
        const double growth = (double)count / max(0.01, (double)(count - digits.count_open()));
        const double left = known > 0 ? known * ((size > LONG_SERIES ? sqrt(growth) : growth) - 1) : HUGE_VAL;
        const auto [modulus, values] = source.next(left);
        digits.next(modulus, values, limits);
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
    return fractions(count, size, Remainders{remainders}, limits);
}

vector<pair<BigInt, BigInt>> fractions(size_t count, ll size, const Remainders &remainders, Limits &limits) {
    vector<pair<BigInt, BigInt>> result(count);
    Digits digits(count);
    NextRemainders source(size, remainders, limits);
    for (size_t next_try = 5; !digits.all_complete(); next_try += next_try / 2) {
        while (digits.products.primes.size() < next_try) {
            const size_t likely = next_try + next_try / 2;  // because the first try often has too few
            const auto [modulus, values] = source.next((double)(likely - digits.products.primes.size()));
            digits.next(modulus, values, limits);
        }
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
