// Sequences with a(n) = c1 a(n-1) + c2 a(n-2) + ... + ck a(n-k), where the coefficients never change. They are in
// web/data/tables, made by scripts/recurrences.py, because they are too many to be part of the program.

#include <climits>

#include "native/native.hpp"

namespace {

using Polynomial = vector<BigInt>;  // the coefficient of x^i is at i

struct Coeff {
    size_t lag;       // 1..k for a(n - lag)
    ll small = 0;     // valid when is_small is true, with |small| < BigInt::LL_LIMIT
    bool is_small = true;
    BigInt big;
};

vector<Coeff> sparse_coefficients(const vector<Num> &coefficients) {
    vector<Coeff> terms;
    terms.reserve(coefficients.size());
    for (size_t j = 1; j <= coefficients.size(); j++) {
        const Num &c = coefficients[j - 1];
        if (c.is_zero()) continue;
        if (c.is_small() && BigInt::is_short(c.small())) terms.push_back({j, c.small(), true, {}});
        else terms.push_back({j, 0, false, c.to_big()});
    }
    return terms;
}

// Replaces x^k by c1 x^(k-1) + ... + ck until only k coefficients are left.
void reduce(Polynomial &p, const vector<Coeff> &terms, size_t k, Limits &limits) {
    BigInt prod;
    for (size_t i = p.size(); i-- > k;) {
        if (p[i].is_zero()) continue;
        const ll plimbs = (ll)p[i].a.size();
        for (const Coeff &t : terms) {
            if (t.is_small) {
                limits.tick(plimbs + 1);
                if (t.small == 1) p[i - t.lag] += p[i];
                else if (t.small == -1) p[i - t.lag] -= p[i];
                else {
                    prod = p[i];
                    prod *= t.small;
                    p[i - t.lag] += prod;
                }
            }
            else {
                limits.tick(plimbs + (ll)t.big.a.size());
                p[i - t.lag] += p[i] * t.big;
            }
        }
    }
    p.resize(k);
}

// Squares p[0..hi] (and multiplies by x if shift is true) using schoolbook multiplication with deferred doubling.
Polynomial squared_schoolbook(const Polynomial &p, size_t hi, bool shift, Limits &limits) {
    Polynomial result(2 * p.size() - 1 + shift);
    Polynomial off(2 * hi + 1);
    for (size_t i = 0; i <= hi; i++) {
        if (p[i].is_zero()) continue;
        const ll li = (ll)p[i].a.size();
        limits.tick(2 * li);
        result[2 * i + shift] = p[i] * p[i];
        for (size_t j = i + 1; j <= hi; j++) {
            if (p[j].is_zero()) continue;
            limits.tick(li + (ll)p[j].a.size());
            off[i + j] += p[i] * p[j];
        }
    }
    for (size_t m = 1; m < 2 * hi; m++) {
        if (off[m].is_zero()) continue;
        off[m] *= 2;
        result[m + shift] += off[m];
    }
    return result;
}

// Squares p[0..hi] (and multiplies by x if shift is true) via signed Kronecker substitution into one BigInt square.
// Every coefficient q[m] of p(x)^2 satisfies 2 * |q[m]| < BASE^stride, so each chunk unpacks uniquely in (-B/2, B/2).
Polynomial squared_kronecker(const Polynomial &p, size_t hi, size_t stride, bool shift, Limits &limits) {
    const bool flip = p[hi].sign < 0;  // (-p)^2 == p^2, and flipping ensures the packed integer is positive
    BigInt packed;
    packed.sign = 1;
    packed.a.assign((hi + 1) * stride, 0);
    int borrow = 0;  // 0 or -1 carried into slot i
    for (size_t i = 0; i <= hi; i++) {
        const size_t off = i * stride;
        if (p[i].is_zero()) {
            if (borrow < 0) {
                for (size_t t = 0; t < stride; t++) packed.a[off + t] = BigInt::BASE - 1;
            }
            continue;
        }
        const bool neg = flip ? p[i].sign > 0 : p[i].sign < 0;
        const auto &mag = p[i].a;
        if (!neg) {
            int b = -borrow;  // 0 or 1 to subtract from positive |p[i]| >= 1
            for (size_t t = 0; t < mag.size(); t++) {
                int d = mag[t] - b;
                if (d < 0) {
                    d += BigInt::BASE;
                    b = 1;
                }
                else b = 0;
                packed.a[off + t] = d;
            }
            borrow = 0;
        }
        else {
            // Write BASE^stride - (|p[i]| - borrow) and carry borrow = -1 into slot i + 1.
            int add_carry = -borrow;  // 0 or 1
            int sub_borrow = 0;
            for (size_t t = 0; t < stride; t++) {
                int m = (t < mag.size() ? mag[t] : 0) + add_carry;
                if (m >= BigInt::BASE) {
                    m -= BigInt::BASE;
                    add_carry = 1;
                }
                else add_carry = 0;
                int d = m + sub_borrow;
                if (d == 0) {
                    packed.a[off + t] = 0;
                    sub_borrow = 0;
                }
                else {
                    packed.a[off + t] = BigInt::BASE - d;
                    sub_borrow = 1;
                }
            }
            borrow = -1;
        }
    }
    packed.trim();
    limits.tick(max<ll>(1, (ll)packed.a.size() * 4));
    const BigInt sq = packed * packed;

    Polynomial result(2 * p.size() - 1 + shift);
    int carry = 0;  // 0 or 1 from a negative previous chunk
    const size_t qsize = sq.a.size();
    for (size_t m = 0; m <= 2 * hi; m++) {
        const size_t off = m * stride;
        BigInt &dst = result[m + shift];
        dst.a.resize_uninit(stride);
        int c = carry;
        for (size_t t = 0; t < stride; t++) {
            int d = (off + t < qsize ? sq.a[off + t] : 0) + c;
            if (d >= BigInt::BASE) {
                d -= BigInt::BASE;
                c = 1;
            }
            else c = 0;
            dst.a[t] = d;
        }
        if (c > 0) {
            dst.a.clear();
            dst.sign = 1;
            carry = 1;
        }
        else if (dst.a[stride - 1] >= BigInt::BASE / 2) {
            int sub_borrow = 0;
            for (size_t t = 0; t < stride; t++) {
                int d = dst.a[t] + sub_borrow;
                if (d == 0) {
                    dst.a[t] = 0;
                    sub_borrow = 0;
                }
                else {
                    dst.a[t] = BigInt::BASE - d;
                    sub_borrow = 1;
                }
            }
            dst.sign = -1;
            dst.trim();
            carry = 1;
        }
        else {
            dst.sign = 1;
            dst.trim();
            carry = 0;
        }
    }
    return result;
}

Polynomial squared(const Polynomial &p, bool shift, Limits &limits) {
    size_t hi = p.size();
    while (hi > 0 && p[hi - 1].is_zero()) hi--;
    if (hi == 0) return Polynomial(2 * p.size() - 1 + shift);
    hi--;
    size_t max_limbs = 0;
    for (size_t i = 0; i <= hi; i++) max_limbs = max(max_limbs, p[i].a.size());
    const size_t extra = 2 * (hi + 1) < (size_t)BigInt::BASE ? 1 : 2;
    const size_t stride = 2 * max_limbs + extra;
    // Kronecker substitution turns O(k^2) products into one BigInt NTT square when the packed size is large enough.
    if (hi >= 2 && max_limbs >= 4 && (hi + 1) * stride >= 180 && (hi + 1) * stride <= 30000000)
        return squared_kronecker(p, hi, stride, shift, limits);
    return squared_schoolbook(p, hi, shift, limits);
}

// x^m modulo x^k - c1 x^(k-1) - ... - ck. If it is p0 + p1 x + ..., then a(m + i) = p0 a(i) + p1 a(i+1) + ... for
// every i: that is how a term far away follows from the first ones (Fiduccia, 1985).
Polynomial power_of_x(Num m, const vector<Coeff> &terms, size_t k, Limits &limits) {
    vector<bool> bits;
    for (; !m.is_zero(); m = m / 2) bits.push_back(m.is_odd());
    Polynomial p(k);
    p[0] = BigInt(1);
    while (!bits.empty()) {
        const bool odd = bits.back();
        bits.pop_back();
        p = squared(p, odd, limits);
        reduce(p, terms, k, limits);
        // These grow like the terms, up to half the size of the result. If one is too large, the result would be too.
        ll limbs = 0;
        for (const BigInt &x : p) limbs = max(limbs, (ll)x.a.size());
        limits.check_digits(9.0 * (double)(limbs - 1));
    }
    return p;
}

vector<Num> linear_recurrence_list(const vector<Coeff> &terms, size_t k, const vector<Num> &first, ll offset, ll last,
                                   Limits &limits) {
    if (last < offset) return {};
    const size_t count = (size_t)(last - offset + 1);
    vector<Num> out;
    out.reserve(count);
    const size_t initial = min(count, first.size());
    for (size_t i = 0; i < initial; i++) out.push_back(first[i]);
    if (out.size() == count) return out;

    bool fast_small = terms.size() <= 1000;
    for (const Coeff &t : terms) fast_small = fast_small && t.is_small;
    for (size_t i = out.size() - k; fast_small && i < out.size(); i++) fast_small = out[i].is_small();

    // Fast 128-bit integer loop while recent terms fit in 64 bits and coefficients are short.
    while (fast_small && out.size() < count) {
        const size_t idx = out.size();
        __int128 sum = 0;
        for (const Coeff &t : terms) sum += (__int128)t.small * out[idx - t.lag].small();
        limits.tick(max<ll>(1, (ll)terms.size()));
        if (sum >= LLONG_MIN && sum <= LLONG_MAX) out.emplace_back((ll)sum);
        else {
            fast_small = false;
            u128 u = sum < 0 ? (u128)(-(sum + 1)) + 1 : (u128)sum;
            BigInt next;
            next.sign = sum < 0 ? -1 : 1;
            for (; u > 0; u /= BigInt::BASE) next.a.push_back((int)(u % BigInt::BASE));
            limits.check_digits((double)next.size());
            out.emplace_back(std::move(next));
        }
    }
    if (out.size() == count) return out;

    // BigInt path using a k-element ring buffer to avoid copying Num::to_big() on every lag.
    // A ~200 MB limb cap ensures huge exponential ranges fall back to single-term computation.
    static constexpr size_t MAX_LIST_LIMBS = 50000000;
    size_t total_limbs = 0;
    vector<BigInt> ring(k);
    for (size_t i = 0; i < k; i++) ring[(out.size() - k + i) % k] = out[out.size() - k + i].to_big();
    BigInt prod;
    while (out.size() < count) {
        const size_t idx = out.size();
        BigInt next;
        for (const Coeff &t : terms) {
            const BigInt &prev = ring[(idx - t.lag) % k];
            if (prev.is_zero()) continue;
            if (t.is_small) {
                if (t.small == 1) next += prev;
                else if (t.small == -1) next -= prev;
                else {
                    prod = prev;
                    prod *= t.small;
                    next += prod;
                }
            }
            else next += prev * t.big;
        }
        const size_t limbs = max<size_t>(1, next.a.size());
        limits.tick(max<ll>(1, (ll)terms.size() * (ll)limbs));
        limits.check_digits((double)next.size());
        total_limbs += limbs;
        if (total_limbs > MAX_LIST_LIMBS) throw EvalError(Failure::TooLarge, "the list of terms is too large");
        ring[idx % k] = next;
        out.emplace_back(std::move(next));
    }
    return out;
}

string describe(const vector<Num> &coefficients) {
    if (coefficients.size() > 12) return "A linear recurrence of order " + std::to_string(coefficients.size());
    string text = "a(n) =";
    for (size_t j = 1; j <= coefficients.size(); j++) {
        const Num &c = coefficients[j - 1];
        if (c.is_zero()) continue;
        bool is_first = text.back() == '=';
        text += c.sign() < 0 ? (is_first ? " -" : " - ") : (is_first ? " " : " + ");
        if (c.abs() != Num(1)) text += c.abs().to_string() + " ";
        text += "a(n-" + std::to_string(j) + ")";
    }
    return text.back() == '=' ? "a(n) = 0" : text;
}

Num linear_recurrence_term_sparse(const vector<Coeff> &terms, size_t k, const vector<Num> &first, const Num &index,
                                  Limits &limits) {
    if (index < Num((ll)first.size())) return first[index.small()];
    const size_t before = first.size() - k;  // the terms before that don't fit the recurrence
    const Num n = index - Num((ll)before);

    vector<Num> start(first.begin() + before, first.end());
    size_t enough = 4 * k + 64;  // up to here, one term after the other is fast
    if (n > Num((ll)enough)) enough = 2 * k;
    const ll need = n < Num((ll)enough) ? n.small() : (ll)enough;
    vector<Num> a = linear_recurrence_list(terms, k, start, 0, need, limits);
    if (n < Num((ll)a.size())) {
        limits.check_digits((double)a[n.small()].digits());
        return a[n.small()];
    }

    // Only go to x^(n/2), and use it twice: that saves the last and largest squaring.
    const Polynomial p = power_of_x(n / 2, terms, k, limits);
    const size_t odd = n.is_odd();
    BigInt result;
    for (size_t i = 0; i < k; i++) {
        if (p[i].is_zero()) continue;
        BigInt later;  // a(n/2 + i + odd)
        for (size_t j = 0; j < k; j++) {
            if (p[j].is_zero() || a[i + j + odd].is_zero()) continue;
            const Num &aj = a[i + j + odd];
            limits.tick((ll)p[j].a.size() + aj.limbs());
            if (aj.is_small() && BigInt::is_short(aj.small())) {
                if (aj.small() == 1) later += p[j];
                else if (aj.small() == -1) later -= p[j];
                else {
                    BigInt tmp = p[j];
                    tmp *= aj.small();
                    later += tmp;
                }
            }
            else later += p[j] * aj.to_big();
        }
        if (!later.is_zero()) {
            limits.tick((ll)p[i].a.size() + (ll)later.a.size());
            result += p[i] * later;
        }
    }
    limits.check_digits((double)result.size());
    return Num(std::move(result));
}

}  // namespace

Num linear_recurrence_term(const vector<Num> &coefficients, const vector<Num> &first, const Num &index, Limits &limits) {
    return linear_recurrence_term_sparse(sparse_coefficients(coefficients), coefficients.size(), first, index, limits);
}

// A row such as A000073,0,recurrence,proven,1 1 1,0 0 1,
// The status says whether it is proven. The first terms go up to where the recurrence starts to hold.
NativeSequence read_linear_recurrence(const TableRow &row) {
    vector<Num> coefficients = read_numbers(row.coefficients), first = read_numbers(row.first_terms);
    if (row.status != "proven" && row.status != "unproven")
        throw runtime_error("it isn't proven or unproven, but " + row.status);
    if (coefficients.empty() || !row.formula.empty())
        throw runtime_error("a recurrence has coefficients, and no formula");
    if (first.size() < coefficients.size()) throw runtime_error("too few first terms");

    const size_t k = coefficients.size();
    const vector<Coeff> terms = sparse_coefficients(coefficients);

    NativeSequence sequence;
    sequence.proven = row.status == "proven";
    sequence.given = (ll)first.size();
    sequence.method = describe(coefficients) + ". Repeated squaring of x modulo its characteristic polynomial gets to n "
                                               "without computing every term before it.";
    sequence.compute = [terms, k, first, offset = row.offset](const Num &n, Limits &limits) {
        return linear_recurrence_term_sparse(terms, k, first, n - Num(offset), limits);
    };
    sequence.list = [terms, k, first, offset = row.offset](ll last, Limits &limits) {
        return linear_recurrence_list(terms, k, first, offset, last, limits);
    };
    sequence.list_up_to = 100000;
    return sequence;
}
