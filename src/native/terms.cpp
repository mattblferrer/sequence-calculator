// Exact terms of infinite sums, and steps from one to the next, see terms.hpp.

#include "native/terms.hpp"

// ---- exact fractions ----

Quotient::Quotient(BigInt top, BigInt bottom, Limits *limits)
    : top(std::move(top)), bottom(std::move(bottom)), limits(limits) {
    if (this->bottom.is_zero()) throw EvalError(Failure::Internal, "a term of a sum divides by 0");
}

Quotient::Quotient(const Real &x): bottom(1), limits(x.precision.limits) {
    const optional<ll> whole = x.whole();
    if (!whole) throw Unsuited();
    top = *whole;
}

ll Quotient::whole() const {
    const optional<ll> n = Real(top / bottom, 0, {0, limits}).whole();
    if (!n || BigInt(*n) * bottom != top) throw Unsuited();
    return *n;
}

Quotient operator+(const Quotient &a, const Quotient &b) {
    Limits &limits = *a.limits;
    return {multiply(a.top, b.bottom, limits) + multiply(b.top, a.bottom, limits), multiply(a.bottom, b.bottom, limits), a.limits};
}
Quotient operator-(const Quotient &a) { return {-a.top, a.bottom, a.limits}; }
Quotient operator-(const Quotient &a, const Quotient &b) { return a + -b; }
Quotient operator*(const Quotient &a, const Quotient &b) {
    return {multiply(a.top, b.top, *a.limits), multiply(a.bottom, b.bottom, *a.limits), a.limits};
}
Quotient operator/(const Quotient &a, const Quotient &b) { return a * Quotient(b.bottom, b.top, b.limits); }

Quotient power(const Quotient &x, ll exponent) {
    const BigInt top = big_pow(x.top, abs(exponent), *x.limits), bottom = big_pow(x.bottom, abs(exponent), *x.limits);
    return exponent < 0 ? Quotient(bottom, top, x.limits) : Quotient(top, bottom, x.limits);
}

// ---- steps ----

static const size_t LONGEST_VALUE = 5;  // limbs of the top or bottom of f(k)

static optional<Quotient> if_short(const optional<Quotient> &x) {
    return x && x->top.a.size() <= LONGEST_VALUE && x->bottom.a.size() <= LONGEST_VALUE ? x : nullopt;
}

static optional<Quotient> divided(const optional<Quotient> &a, const optional<Quotient> &b) {
    if (!a || !b || b->top.is_zero()) return nullopt;
    return *a / *b;
}

TermStep::TermStep(const Real &constant): constant(constant), ratio(Quotient(1, 1, constant.precision.limits)) {
    if (constant.whole()) now = before = Quotient(constant);
}

TermStep::TermStep(const optional<Quotient> &now, const optional<Quotient> &before, const optional<Quotient> &ratio)
    : now(if_short(now)), before(if_short(before)), ratio(ratio) {
    if (ratio && ratio->top.is_zero()) this->ratio = nullopt;  // there is no way back from 0
    undefined = !this->ratio && !(this->now && this->before);
}

TermStep TermStep::index(ll k, Limits &limits) {
    const Quotient now(k, 1, &limits), before(k - 1, 1, &limits);
    return {now, before, divided(now, before)};
}

static TermStep undefined_step(const TermStep &like) {
    TermStep step = like;
    step.undefined = true;
    return step;
}

// The same Real for a constant, and exact values too, if both sides have them
static TermStep with_constant(const Real &constant, const TermStep &values) {
    TermStep step = values;
    step.constant = constant;
    step.ratio = Quotient(1, 1, constant.precision.limits);
    step.scale = nullopt;
    step.undefined = false;
    return step;
}

static optional<Quotient> both(const optional<Quotient> &a, const optional<Quotient> &b,
                               Quotient (*combine)(const Quotient &, const Quotient &)) {
    if (!a || !b) return nullopt;
    return combine(*a, *b);
}

TermStep operator+(const TermStep &a, const TermStep &b) {
    if (a.undefined || b.undefined) return undefined_step(a);
    const optional<Quotient> now = both(a.now, b.now, operator+), before = both(a.before, b.before, operator+);
    const TermStep step(now, before, divided(now, before));
    if (a.constant && b.constant) return with_constant(*a.constant + *b.constant, step);
    if (!now || !before) throw Unsuited();
    return step;
}

TermStep operator-(const TermStep &a) {
    TermStep step = a;
    if (a.constant) step.constant = -*a.constant;
    if (a.now) step.now = -*a.now;
    if (a.before) step.before = -*a.before;
    return step;
}

TermStep operator-(const TermStep &a, const TermStep &b) { return a + -b; }

TermStep operator*(const TermStep &a, const TermStep &b) {
    if (a.undefined || b.undefined) return undefined_step(a);
    TermStep step(both(a.now, b.now, operator*), both(a.before, b.before, operator*), both(a.ratio, b.ratio, operator*));
    if (a.constant && b.constant) return with_constant(*a.constant * *b.constant, step);
    step.scale = a.scale && b.scale ? *a.scale * *b.scale : a.scale ? a.scale : b.scale;
    return step;
}

TermStep operator/(const TermStep &a, const TermStep &b) {
    if (a.undefined || b.undefined) return undefined_step(a);
    if (b.constant) {
        const Real one(1, b.constant->precision);
        const optional<Quotient> exact = divided(Quotient(one), b.now);
        const TermStep inverse = with_constant(one / *b.constant, TermStep(exact, exact, exact));
        if (!a.constant) return a * inverse;
        TermStep step = a * inverse;
        step.constant = *a.constant / *b.constant;  // with a smaller error than from the inverse
        return step;
    }
    const Quotient one(1, 1, b.ratio ? b.ratio->limits : b.now->limits);
    TermStep inverse(divided(one, b.now), divided(one, b.before), divided(one, b.ratio));
    if (b.scale) inverse.scale = Real(1, b.scale->precision) / *b.scale;
    return a * inverse;
}

TermStep power(const TermStep &x, const TermStep &exponent) {
    if (x.undefined || exponent.undefined) return undefined_step(x);
    if (!exponent.now || !exponent.before) throw Unsuited();
    const ll n = exponent.now->whole(), change = n - exponent.before->whole();
    if (x.constant) {
        if (x.now && !x.now->top.is_zero()) return {nullopt, nullopt, power(*x.now, change)};
        if (x.now) throw Unsuited();
        TermStep step(nullopt, nullopt, Quotient(1, 1, x.constant->precision.limits));
        const Real size = power(*x.constant, abs(change));
        if (change != 0) step.scale = change > 0 ? size : Real(1, size.precision) / size;
        return step;
    }
    if (!exponent.constant) throw Unsuited();
    auto raised = [n](const optional<Quotient> &value) -> optional<Quotient> {
        if (!value || (n < 0 && value->top.is_zero())) return nullopt;
        return power(*value, n);
    };
    TermStep step(raised(x.now), raised(x.before), raised(x.ratio));
    if (x.scale) step.scale = n >= 0 ? power(*x.scale, n) : Real(1, x.scale->precision) / power(*x.scale, -n);
    return step;
}

TermStep factorial(const TermStep &n) {
    if (n.undefined) return n;
    if (!n.now || !n.before) throw Unsuited();
    const ll now = n.now->whole(), before = n.before->whole();
    if (min(now, before) < 0) return undefined_step(n);
    Limits &limits = *n.now->limits;
    BigInt product = 1;
    for (ll i = min(now, before) + 1; i <= max(now, before); i++) {
        product *= i;
        limits.tick(1 + (ll)product.a.size());
    }
    return {nullopt, nullopt, now >= before ? Quotient(product, 1, &limits) : Quotient(1, product, &limits)};
}
