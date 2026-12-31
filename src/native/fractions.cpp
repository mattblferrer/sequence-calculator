// Exact fractions, and the sum or product of many of them. See fractions.hpp.

#include "native/fractions.hpp"

#include <numeric>

#include "num/big_math.hpp"

namespace exact_fractions {

Num times(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small()) return a * b;
    if (a.is_small() || b.is_small()) {  // the same work and limit as big_mul, but without copying the long number
        const Num &longer = a.is_small() ? b : a;
        limits.check_digits((double)longer.digits());
        limits.tick(1 + longer.limbs());
        return a * b;
    }
    return big_mul(a.large(), b.large(), limits);
}

void tick_divide(const Num &a, const Num &b, Limits &limits) {
    if (!a.is_small() || !b.is_small()) tick_division(a.limbs(), b.limbs(), limits);
}

Num add_whole(const Num &a, const Num &b, Limits &limits) {
    // a pass over the limbs, which is quicker than a product of two limbs
    if (!a.is_small() || !b.is_small()) limits.tick(a.limbs() + b.limbs());
    return a + b;
}

Num common_divisor(const Num &a, const Num &b, Limits &limits) {
    if (a.is_small() && b.is_small() && a != Num(LLONG_MIN) && b != Num(LLONG_MIN)) return gcd(a.small(), b.small());
    return big_gcd(a.to_big(), b.to_big(), limits);
}

Fraction make_fraction(Num top, Num bottom, Limits &limits) {
    if (bottom.is_zero()) throw EvalError(Failure::Internal, "the formula divides by 0 here");
    if (bottom.sign() < 0) top = -top, bottom = -bottom;
    if (bottom == Num(1)) return {std::move(top), 1};
    if (top.is_small() && bottom.is_small()) {
        if ((top % bottom).is_zero()) return {top / bottom, 1};
        return {std::move(top), std::move(bottom)};
    }
    // one division for both the quotient and the rest
    const BigInt big_top = top.to_big(), big_bottom = bottom.to_big();
    tick_division(big_top, big_bottom, limits);
    BigInt quotient, rest;
    BigInt::divmod(big_top, big_bottom, quotient, rest);
    if (rest.is_zero()) return {Num(std::move(quotient)), 1};
    return {std::move(top), std::move(bottom)};
}

static Num divide_exactly(const Num &a, const Num &b, Limits &limits) {
    if (b == Num(1)) return a;
    tick_divide(a, b, limits);
    return a / b;
}

Fraction in_lowest_terms(const Fraction &x, Limits &limits) {
    if (x.bottom == Num(1)) return x;
    const Num common = common_divisor(x.top, x.bottom, limits);
    return {divide_exactly(x.top, common, limits), divide_exactly(x.bottom, common, limits)};
}

Fraction add(const Fraction &a, const Fraction &b, Limits &limits) {
    if (a.bottom == b.bottom) return make_fraction(add_whole(a.top, b.top, limits), a.bottom, limits);
    return make_fraction(add_whole(times(a.top, b.bottom, limits), times(b.top, a.bottom, limits), limits),
                         times(a.bottom, b.bottom, limits), limits);
}

// With g = gcd(b, d), a/b + c/d = (a (d/g) + c (b/g)) / (b (d/g)). A prime that divides the top and the bottom there
// divides g too, so only that has to be cancelled (Knuth, The Art of Computer Programming, volume 2, 4.5.1).
Fraction add_lowest(const Fraction &x, const Fraction &y, Limits &limits) {
    if (x.top.is_zero()) return y;
    if (y.top.is_zero()) return x;
    if (y.bottom == Num(1)) return {add_whole(x.top, times(y.top, x.bottom, limits), limits), x.bottom};
    if (x.bottom == Num(1)) return add_lowest(y, x, limits);
    const Num common = x.bottom == y.bottom ? x.bottom : common_divisor(x.bottom, y.bottom, limits);
    const Num rest_x = divide_exactly(x.bottom, common, limits), rest_y = divide_exactly(y.bottom, common, limits);
    Num top = add_whole(times(x.top, rest_y, limits), times(y.top, rest_x, limits), limits);
    if (top.is_zero()) return {0};
    if (common == Num(1)) return {std::move(top), times(x.bottom, y.bottom, limits)};
    const Num left = common_divisor(top, common, limits);
    return {divide_exactly(top, left, limits), times(rest_x, divide_exactly(y.bottom, left, limits), limits)};
}

Fraction multiply_lowest(const Fraction &x, const Fraction &y, Limits &limits) {
    if (x.top.is_zero() || y.top.is_zero()) return {0};
    const Num first = y.bottom == Num(1) ? Num(1) : common_divisor(x.top, y.bottom, limits);
    const Num second = x.bottom == Num(1) ? Num(1) : common_divisor(y.top, x.bottom, limits);
    return {times(divide_exactly(x.top, first, limits), divide_exactly(y.top, second, limits), limits),
            times(divide_exactly(x.bottom, second, limits), divide_exactly(y.bottom, first, limits), limits)};
}

// ---- the sum of many ----

void SumInHalves::add_whole(__int128 next) {
    if (next == (ll)next) whole += BigInt((ll)next);
    else whole += BigInt((ll)(next >> 62)) * BigInt(1LL << 62) + BigInt((ll)(next & ((1LL << 62) - 1)));
}

void SumInHalves::add(const Fraction &next, Limits &limits) {
    if (next.bottom == Num(1)) {
        limits.tick(next.top.limbs());
        if (next.top.is_small()) whole += BigInt(next.top.small());
        else whole += next.top.large();
        limits.check_digits((double)whole.size());
        return;
    }
    parts.push_back({in_lowest_terms(next, limits), 1});
    for (size_t n = parts.size(); n > 1 && parts[n - 2].terms <= parts[n - 1].terms; n--) {
        parts[n - 2] = {add_lowest(parts[n - 2].value, parts[n - 1].value, limits), parts[n - 2].terms + parts[n - 1].terms};
        parts.pop_back();
    }
}

Fraction SumInHalves::total(Limits &limits) const {
    Fraction result{0};
    for (size_t i = parts.size(); i-- > 0;) result = add_lowest(parts[i].value, result, limits);
    return add_lowest(result, {Num(whole)}, limits);
}

// ---- the product of many ----

// Multiplies the last two large factors. The product can be too large only because it still has something in common with
// the other half of the fraction.
void ProductInHalves::join_last(Factors &factors, Limits &limits) {
    const size_t n = factors.large.size();
    const auto join = [&] { return big_mul(factors.large[n - 2], factors.large[n - 1], limits); };
    try {
        factors.large[n - 2] = join();
    }
    catch (const EvalError &error) {
        if (error.kind != Failure::TooLarge || top.large.empty() || bottom.large.empty()) throw;
        cancel(limits);
        factors.large[n - 2] = join();
    }
    factors.large.pop_back();
}

void ProductInHalves::cancel(Limits &limits) {
    for (BigInt &above : top.large)
        for (BigInt &below : bottom.large) {
            const BigInt common = big_gcd(above, below, limits);
            if (common == BigInt(1)) continue;
            tick_division(above, common, limits);
            tick_division(below, common, limits);
            above = above / common;
            below = below / common;
        }
}

void ProductInHalves::include(Factors &factors, const Num &next, Limits &limits) {
    limits.tick(1);
    ll both;
    if (next.is_small() && !__builtin_mul_overflow(factors.small, next.small(), &both)) {
        factors.small = both;
        return;
    }
    if (factors.small != 1) add_large(factors, factors.small, limits);
    factors.small = next.is_small() ? next.small() : 1;
    if (!next.is_small()) add_large(factors, next.large(), limits);
}

void ProductInHalves::add_large(Factors &factors, const BigInt &next, Limits &limits) {
    vector<BigInt> &large = factors.large;
    large.push_back(next);
    while (large.size() > 1 && large[large.size() - 2].a.size() <= large.back().a.size()) join_last(factors, limits);
}

void ProductInHalves::multiply(const Fraction &next, Limits &limits) {
    if (top.small == 0) return;
    if (next.top.is_zero()) {
        top = {0, {}}, bottom = {};
        return;
    }
    include(top, next.top, limits);
    if (next.bottom != Num(1)) include(bottom, next.bottom, limits);
}

Fraction ProductInHalves::total(Limits &limits) {
    if (top.small == 0) return {0};
    for (Factors *factors : {&top, &bottom}) factors->large.push_back(factors->small), factors->small = 1;
    for (Factors *factors : {&top, &bottom})
        while (factors->large.size() > 1) join_last(*factors, limits);
    return in_lowest_terms(make_fraction(top.large[0], bottom.large[0], limits), limits);
}

}  // namespace exact_fractions
