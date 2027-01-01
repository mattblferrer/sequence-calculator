// The parts of a formula that are calculated from their last value, see formula_memory.hpp.

#include "native/formula_memory.hpp"

#include <algorithm>
#include <array>

#include "native/triangle_formulas.hpp"
#include "num/big_math.hpp"

// With more factors than this, calculating a value from nothing is quicker.
static constexpr ll MOST_FACTORS = 32;

// Factors to multiply and to divide by. Several small ones are joined, as each costs a pass over the number.
class Factors {
public:
    void change_factorial(ll from, ll to) {  // times to! / from!
        for (ll i = from + 1; i <= to; i++) join(above, i);
        for (ll i = to + 1; i <= from; i++) join(below, i);
    }
    void change_inverse_factorial(ll from, ll to) { change_factorial(to, from); }

    Num times(const Num &value, Limits &limits) const {
        BigInt result = value.to_big();
        for (ll factor : above) {
            limits.tick((ll)result.a.size());
            result *= factor;
        }
        for (ll factor : below) {
            limits.tick(4 * (ll)result.a.size());  // divisions are slower
            result /= factor;
        }
        limits.check_digits((double)result.size());
        return Num(std::move(result));
    }

private:
    static void join(vector<ll> &factors, ll factor) {
        if (!factors.empty() && factors.back() < BigInt::LL_LIMIT / factor) factors.back() *= factor;
        else factors.push_back(factor);
    }
    vector<ll> above, below;
};

Num LastFactorial::at(const Num &n, Limits &limits) {
    if (last >= 0 && n.is_small() && std::abs(n.small() - last) <= min(MOST_FACTORS, last)) {
        Factors factors;
        factors.change_factorial(last, n.small());
        value = factors.times(value, limits);
    }
    else value = factorial(n, limits);
    last = n.small();  // factorial throws if it isn't small
    return value;
}

Num LastBinomial::at(const Num &n, ll k, Limits &limits) {
    // n! / (k! (n - k)!), so each of the three factorials changes a bit
    if (last_n >= 0 && n < Num(BigInt::LL_LIMIT)) {
        const ll top = n.small(), rest = top - k, last_rest = last_n - last_k;
        if (std::abs(top - last_n) + std::abs(k - last_k) + std::abs(rest - last_rest) <= min(MOST_FACTORS, k)) {
            Factors factors;
            factors.change_factorial(last_n, top);
            factors.change_inverse_factorial(last_k, k);
            factors.change_inverse_factorial(last_rest, rest);
            value = factors.times(value, limits);
            last_n = top, last_k = k;
            return value;
        }
    }
    value = binomial(n.to_big(), k, limits);
    last_n = n < Num(BigInt::LL_LIMIT) ? n.small() : -1;
    last_k = k;
    return value;
}

Num LastPower::at(const Num &base, ll exponent, Limits &limits) {
    const ll change = exponent - last_exponent;
    if (change == 0 && base == last_base) return value;
    if (last_exponent > 0 && base == last_base && std::abs(change) <= min(MOST_FACTORS, last_exponent / 4)) {
        ll factor = 1;
        BigInt result = value.to_big();
        const bool is_short = base.is_small() && BigInt::is_short(base.small());
        auto multiply = [&](ll by) {
            limits.tick((change > 0 ? 1 : 4) * (ll)result.a.size());
            if (change > 0) result *= by;
            else result /= by;
        };
        if (is_short || change > 0) {
            for (ll i = 0; i < std::abs(change); i++) {
                if (!is_short) {
                    result = big_mul(result, base.to_big(), limits);
                    continue;
                }
                if (std::abs(factor) >= BigInt::LL_LIMIT / std::abs(base.small())) {
                    multiply(factor);
                    factor = 1;
                }
                factor *= base.small();
            }
            if (factor != 1) multiply(factor);
            limits.check_digits((double)result.size());
            last_exponent = exponent;
            return value = std::move(result);
        }
    }
    value = big_pow(base.to_big(), exponent, limits);
    last_base = base;
    last_exponent = exponent;
    return value;
}

void StirlingRow::start(size_t columns) {
    row = 0;
    values.assign(columns, 0);
    values[0] = 1;
}

// c(n, k) = c(n - 1, k - 1) + (n - 1) c(n - 1, k) for the first kind, without signs: permutations of n things with k cycles
// S(n, k) = S(n - 1, k - 1) + k S(n - 1, k) for the second: ways to split n things into k groups
Num StirlingRow::at(ll n, ll k, Limits &limits) {
    if (k < 0 || k > n) return 0;
    if (row < 0 || n < row) start(k + 1);
    if (k >= (ll)values.size()) {
        // Those of a sum over k come one by one, so it makes room for more. If the row is complete, the rest are zeros.
        if ((ll)values.size() > row) values.resize(2 * k + 2);
        else start(2 * k + 2);
    }
    while (row < n) {
        ll work = 0;
        for (ll j = min(row + 1, (ll)values.size() - 1); j >= 0; j--) {
            values[j] *= first_kind ? row : j;
            if (j > 0) values[j] += values[j - 1];
            work += 1 + (ll)values[j].a.size();
        }
        row++;
        limits.tick(work);  // it can stop here, but not in the middle of a row
    }
    return values[k];
}

// ---- terms of other sequences ----

OtherTerms::Terms &OtherTerms::terms_of(int id) {
    Terms &found = terms[id];
    if (!found.sequence) found.sequence = find(id);
    if (!found.sequence) throw EvalError(Failure::Internal, "it needs a sequence that isn't native");
    return found;
}

const NativeSequence &OtherTerms::sequence(int id) { return *terms_of(id).sequence; }

const Num *OtherTerms::Terms::known(ll place) const {
    if (place < (ll)listed.size()) return &listed[(size_t)place];
    if (place < (ll)near.size() && near[(size_t)place]) return &*near[(size_t)place];
    if (others.empty()) return nullptr;
    const auto found = others.find(place);
    return found == others.end() ? nullptr : &found->second;
}

bool OtherTerms::small_terms(int id, const ll *indices, size_t count, ll *result, Limits &limits) {
    Terms &terms = terms_of(id);
    limits.tick(2 * (ll)count);
    for (size_t i = 0; i < count; i++) {
        const ll place = indices[i] - terms.sequence->offset;
        const Num *known = place < 0 ? nullptr : terms.known(place);
        terms.asked += known != nullptr;
        const Num term = known ? Num() : at(id, indices[i], limits);
        const Num &value = known ? *known : term;
        if (!value.is_small() || value == Num(LLONG_MIN)) return false;
        result[i] = value.small();
    }
    return true;
}

// Does a list up to this place take at most about this much work? It calculates two that are 16 and 8 times shorter, and
// assumes that the work keeps growing like between them. That takes less than 1/5 of the work that is allowed.
static bool list_takes_at_most(const NativeSequence &sequence, ll last, ll most, Limits &limits) {
    array<double, 2> works;
    for (int i = 0; i < 2; i++) {
        const ll share = i ? 8 : 16, before = limits.work();
        const WorkLimit limit(limits, most / share);  // no list takes less for each term if it is longer
        try {
            sequence.list(sequence.offset + last / share, limits);
        }
        catch (const OutOfWork &) {
            return false;
        }
        works[i] = (double)max(1LL, limits.work() - before);
    }
    const double growth = max(2.0, works[1] / works[0]);
    return works[1] * growth * growth * growth <= (double)most;
}

// A list of all terms is worth it once it was asked for many of them, or for a few if one alone takes as long. In other
// cases, such as the terms from 5000 to 5200, nobody knows what the list takes, or how many terms follow. So each time
// that the work of the single ones has doubled, it estimates that of the list, and only makes it if that is 1/4 of theirs.
bool OtherTerms::make_list(Terms &terms, ll index, Limits &limits) {
    const NativeSequence &sequence = *terms.sequence;
    const ll place = index - sequence.offset;
    const ll cap = sequence.largest ? min(*sequence.largest, sequence.list_up_to) : sequence.list_up_to;
    if (!sequence.list || index > cap) return false;
    const bool worth_it = sequence.slow_alone ? terms.asked > 2 : terms.asked > 8 && place / 32 <= terms.asked;
    // Some lists reserve the memory for all terms before they count any work, so those can't be too long.
    const bool worth_trying = !sequence.slow_alone && terms.work >= max(terms.work_to_try, place) && place <= MOST_TRIED;
    if (!worth_it && !worth_trying) return false;
    const ll last = min(cap, index + place / 2 + 10), allowed = terms.work / 4;
    try {
        if (!worth_it) {
            terms.work_to_try = 2 * terms.work;
            if (!list_takes_at_most(sequence, last - sequence.offset, allowed, limits)) return false;
        }
        const WorkLimit limit(limits, worth_it ? LLONG_MAX / 2 : allowed);  // the estimate can be too low
        terms.listed = sequence.list(last, limits);
        terms.work = 0;
        terms.work_to_try = LEAST_WORK;
        return place < (ll)terms.listed.size();
    }
    catch (const OutOfWork &) {}  // if it was the limit of an outer list, the next step stops too
    catch (const EvalError &error) {
        if (error.kind != Failure::TooLarge) throw;  // maybe only the ones after it are too large
    }
    return false;
}

Num OtherTerms::at(int id, ll index, Limits &limits) {
    Terms &terms = terms_of(id);
    const NativeSequence &sequence = *terms.sequence;
    const ll place = index - sequence.offset;
    if (place < 0) throw EvalError(Failure::Internal, "it needs a term below the offset of another sequence");
    terms.asked++;
    if (const Num *known = terms.known(place)) return *known;
    if (make_list(terms, index, limits)) return terms.listed[(size_t)place];
    const ll before = limits.work();
    Num term = compute_native(sequence, index, limits);
    terms.work += limits.work() - before;
    if (place < min(MOST_NEAR, 16 * terms.asked + 1000)) {
        if (place >= (ll)terms.near.size()) terms.near.resize((size_t)max(place + 1, min(MOST_NEAR, 2 * (ll)terms.near.size())));
        terms.near[(size_t)place] = term;
    }
    else {
        if (terms.others.size() > MOST_REMEMBERED) terms.others.clear();
        terms.others[place] = term;
    }
    return term;
}

Num OtherTerms::entry(int id, ll n, ll k, Limits &limits) {
    Terms &terms = terms_of(id);
    if (!terms.layout) {
        if (terms.sequence->layout.empty()) throw EvalError(Failure::Internal, "it needs an entry of a sequence that isn't a triangle");
        terms.layout = make_shared<Layout>(terms.sequence->layout, find);
    }
    const optional<ll> index = terms.layout->index_of(n, k, limits);
    return index ? at(id, terms.sequence->offset + *index, limits) : Num(0);
}
