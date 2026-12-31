// Power series one coefficient after the other. See online_series.hpp.

#include "native/online_series.hpp"

Linear Coefficients::at(size_t n) const {
    Linear result{value[n]};
    for (const auto &[at, slope] : slopes)
        if (at == n) result.slope = slope;
    return result;
}

bool OnlinePart::is_zero_at(size_t n) {
    need(n);
    return known.value[n] == 0 && known.at(n).slope == 0;
}

bool OnlinePart::one_more_zero() {
    const size_t at = zeros;
    if (!is_zero_at(at)) return false;
    zeros = max(zeros, at + 1);  // some kinds count them themselves
    return true;
}

void OnlinePart::push(Coefficients &to, Linear next) {
    if (next.slope != 0) {
        if (to.slopes.empty()) all.with_slopes.push_back(&to);
        to.slopes.push_back({to.size(), next.slope});
    }
    to.value.push_back(next.value);
}

// ---- calculating with them ----

namespace {
Linear add(const Field &f, Linear a, Linear b) { return {f.add(a.value, b.value), f.add(a.slope, b.slope)}; }
Linear subtract(const Field &f, Linear a, Linear b) { return {f.sub(a.value, b.value), f.sub(a.slope, b.slope)}; }
Linear scale(const Field &f, Linear a, Residue factor) {
    if (a.slope != 0) a.slope = f.mul(a.slope, factor);
    return {f.mul(a.value, factor), a.slope};
}
Linear multiply(const Field &f, Linear a, Linear b) {
    if (a.slope != 0 && b.slope != 0) throw NotOnline();  // e^2
    Linear result{f.mul(a.value, b.value)};
    if (a.slope != 0) result.slope = f.mul(a.slope, b.value);
    if (b.slope != 0) result.slope = f.mul(a.value, b.slope);
    return result;
}

// The sum of a[i] b[n - i] for i = first, ..., last
Linear sum_of_products(const Field &f, const Coefficients &a, const Coefficients &b, size_t first, size_t last, size_t n) {
    if (first > last) return {};
    const size_t count = last - first + 1;
    Linear result{f.reversed_products(&a.value[first], &b.value[n - last], count)};
    f.limits.tick(5 + (ll)count / 4);
    for (const auto &[i, slope] : a.slopes) {
        if (i < first || i > last) continue;
        for (const auto &[j, other] : b.slopes)
            if (i + j == n) throw NotOnline();  // e^2
        result.slope = f.add(result.slope, f.mul(slope, b.value[n - i]));
    }
    for (const auto &[j, slope] : b.slopes)
        if (j <= n - first && j >= n - last) result.slope = f.add(result.slope, f.mul(slope, a.value[n - j]));
    return result;
}

Residue without_variable(Linear a) {
    if (a.slope != 0) throw NotOnline();
    return a.value;
}

Residue inverse(const Field &f, size_t n) {
    if ((ll)n >= f.size()) throw NotOnline();
    return f.inverse((ll)n);
}

// ---- the kinds of series ----

struct Constant: OnlinePart {
    Constant(OnlineSeries &all, Series value): OnlinePart(all) { known.value = std::move(value); }
    void extend(size_t) override { throw NotOnline(); }
};

struct Number: OnlinePart {
    Number(OnlineSeries &all, Residue value): OnlinePart(all) { known.value = {value}; }
    Linear at(size_t n) override { return {n ? 0 : known.value[0]}; }
    void extend(size_t n) override { known.value.resize(n + 1); }
};

// The kinds that don't need their own earlier coefficients only say what one of them is.
struct Direct: OnlinePart {
    using OnlinePart::OnlinePart;
    Linear at(size_t n) override { return n < known.size() ? known.at(n) : calculate(n); }
    void extend(size_t n) override {
        while (known.size() <= n) push(calculate(known.size()));
    }
    virtual Linear calculate(size_t n) = 0;
};

struct Sum: Direct {
    Sum(OnlineSeries &all, OnlinePart *a, OnlinePart *b): Direct(all), a(a), b(b) {}
    Linear calculate(size_t n) override { return add(all.f, a->at(n), b->at(n)); }
    OnlinePart *a, *b;
};

struct Scaled: Direct {
    Scaled(OnlineSeries &all, OnlinePart *a, Residue factor): Direct(all), a(a), factor(factor) {}
    Linear calculate(size_t n) override { return scale(all.f, a->at(n), factor); }
    OnlinePart *a;
    Residue factor;
};

struct Shifted: Direct {
    Shifted(OnlineSeries &all, OnlinePart *a, size_t by): Direct(all), a(a), by(by) { zeros = by; }
    Linear calculate(size_t n) override { return n < by ? Linear() : a->at(n - by); }
    OnlinePart *a;
    size_t by;
};

struct Stretched: Direct {
    Stretched(OnlineSeries &all, OnlinePart *a, Residue factor, size_t power)
        : Direct(all), a(a), power(power), factor(factor), powers{all.f.one()} {}
    Linear calculate(size_t n) override {
        if (n % power) return {};
        while (powers.size() <= n / power) powers.push_back(all.f.mul(powers.back(), factor));
        return scale(all.f, a->at(n / power), powers[n / power]);
    }
    OnlinePart *a;
    size_t power;
    Residue factor;
    Series powers;  // of the factor
};

struct Product: Direct {
    Product(OnlineSeries &all, OnlinePart *a, OnlinePart *b): Direct(all), a(a), b(b) {}

    // Asks for no more coefficients than it needs. If a starts with x^2, then b[n - 1] doesn't matter, and it may depend
    // on this product. Returns whether the coefficient of x^n can be anything but 0.
    bool prepare(size_t n) {
        while (a->zeros + b->zeros <= n) {
            const bool zero_in_a = a->one_more_zero();
            if (a->zeros + b->zeros > n) break;
            const bool zero_in_b = b->one_more_zero();
            if (zero_in_a || zero_in_b) continue;
            a->need(n - b->zeros);
            b->need(n - a->zeros);
            return true;
        }
        return false;
    }
    Linear calculate(size_t n) override {
        if (!prepare(n)) return {};
        return sum_of_products(all.f, a->known, b->known, a->zeros, n - b->zeros, n);
    }
    void extend(size_t n) override {
        prepare(n);  // all at once
        Direct::extend(n);
    }
    OnlinePart *a, *b;
};

struct Quotient: OnlinePart {
    Quotient(OnlineSeries &all, OnlinePart *a, OnlinePart *b): OnlinePart(all), a(a), b(b) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        while (!found) {
            const size_t at = b->zeros;
            if (b->one_more_zero()) {
                if ((ll)at >= f.size() || !a->is_zero_at(at)) throw NotOnline();  // not a power series
                continue;
            }
            factor = f.invert(without_variable(b->known.at(b->zeros)));
            found = true;
        }
        const size_t start = b->zeros;
        a->need(start + n);
        while (known.size() <= n) {
            const size_t m = known.size();
            Linear rest = a->known.at(start + m);
            if (zeros < m) {
                b->need(start + n - zeros);
                rest = subtract(f, rest, sum_of_products(f, known, b->known, zeros, m - 1, start + m));
            }
            push(scale(f, rest, factor));
            if (zeros == m) one_more_zero();
        }
    }
    OnlinePart *a, *b;
    bool found = false;  // the first coefficient of b that isn't 0
    Residue factor = 0;  // 1 over it
};

// r = a^e for e = top / bottom, from a r' = e a' r. If a starts with x^v, that is for a / x^v, and r starts with x^(v e).
struct Power: OnlinePart {
    Power(OnlineSeries &all, OnlinePart *a, ll top, ll bottom)
        : OnlinePart(all), a(a), top(top), bottom(bottom), exponent(all.f.divide(all.f.from(top), all.f.from(bottom))) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        while (!found) {
            // so many zeros at least, also if a starts with more
            if (top > 0 && (__int128)a->zeros * top > (__int128)n * bottom) return fill(n);
            if (a->one_more_zero()) {
                if (top < 0) throw NotOnline();
                continue;
            }
            const ll all_zeros = (ll)a->zeros * top;
            if (all_zeros % bottom) throw NotOnline();
            zeros = (size_t)(all_zeros / bottom);
            const Residue first = without_variable(a->known.at(a->zeros));
            start = ::power(f, Series(1, first), top, bottom)[0];
            factor = f.invert(first);
            found = true;
        }
        if (n < zeros) return fill(n);
        if (known.size() < zeros) fill(zeros - 1);
        a->need(a->zeros + n - zeros);
        while (weighted.size() <= n - zeros) {
            const size_t k = weighted.size();
            push(weighted, scale(f, a->known.at(a->zeros + k), f.from((ll)k)));
        }
        while (known.size() <= n) {
            const size_t m = known.size() - zeros;
            if (m == 0) {
                push({start});
                continue;
            }
            // m r[m] a[0] is the sum of (e k - (m - k)) a[k] r[m - k] for k = 1, ..., m
            const Linear one = sum_of_products(f, weighted, known, 1, m, known.size());
            const Linear two = sum_of_products(f, a->known, known, a->zeros + 1, a->zeros + m, a->zeros + known.size());
            push(scale(f, subtract(f, scale(f, one, f.add(exponent, f.one())), scale(f, two, f.from((ll)m))),
                       f.mul(factor, inverse(f, m))));
        }
    }
    void fill(size_t n) {
        while (known.size() <= n) push({});
    }
    OnlinePart *a;
    ll top, bottom;
    Residue exponent, start = 0, factor = 0;
    bool found = false;
    Coefficients weighted;  // k a[k]
};

struct Exp: OnlinePart {  // e' = a' e
    Exp(OnlineSeries &all, OnlinePart *a): OnlinePart(all), a(a) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        a->need(n);
        while (weighted.size() <= n) push(weighted, scale(f, a->known.at(weighted.size()), f.from((ll)weighted.size())));
        while (known.size() <= n) {
            const size_t m = known.size();
            if (m == 0 && !a->is_zero_at(0)) throw NotOnline();
            push(m ? scale(f, sum_of_products(f, weighted, known, 1, m, m), inverse(f, m)) : Linear{f.one()});
        }
    }
    OnlinePart *a;
    Coefficients weighted;
};

struct Log: OnlinePart {  // a l' = a'
    Log(OnlineSeries &all, OnlinePart *a): OnlinePart(all), a(a) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        a->need(n);
        while (known.size() <= n) {
            const size_t m = known.size();
            Linear next;
            if (m == 0 && without_variable(a->known.at(0)) != f.one()) throw NotOnline();
            if (m) {
                next = scale(f, a->known.at(m), f.from((ll)m));
                next = subtract(f, next, sum_of_products(f, weighted, a->known, 1, m - 1, m));
            }
            push(weighted, next);
            push(m ? scale(f, next, inverse(f, m)) : next);
        }
    }
    OnlinePart *a;
    Coefficients weighted;  // k l[k]
};

struct Sine: OnlinePart {  // s' = a' c and c' = -a' s, or c' = a' s for the hyperbolic ones
    Sine(OnlineSeries &all, OnlinePart *a, bool hyperbolic, bool of_cosine)
        : OnlinePart(all), a(a), hyperbolic(hyperbolic), of_cosine(of_cosine) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        a->need(n);
        while (weighted.size() <= n) push(weighted, scale(f, a->known.at(weighted.size()), f.from((ll)weighted.size())));
        Coefficients &sine = of_cosine ? other : known, &cosine = of_cosine ? known : other;
        while (known.size() <= n) {
            const size_t m = known.size();
            if (m == 0) {
                if (!a->is_zero_at(0)) throw NotOnline();
                push(sine, {});
                push(cosine, {f.one()});
                continue;
            }
            const Residue factor = inverse(f, m);
            const Linear next = scale(f, sum_of_products(f, weighted, cosine, 1, m, m), factor);
            push(cosine, scale(f, sum_of_products(f, weighted, sine, 1, m, m), hyperbolic ? factor : f.negative(factor)));
            push(sine, next);
        }
    }
    OnlinePart *a;
    bool hyperbolic, of_cosine;
    Coefficients weighted, other;
};

struct Derivative: Direct {
    Derivative(OnlineSeries &all, OnlinePart *a): Direct(all), a(a) {}
    Linear calculate(size_t n) override { return scale(all.f, a->at(n + 1), all.f.from((ll)n + 1)); }
    OnlinePart *a;
};

struct Integral: Direct {
    Integral(OnlineSeries &all, OnlinePart *a): Direct(all), a(a) {}
    Linear calculate(size_t n) override { return n ? scale(all.f, a->at(n - 1), inverse(all.f, n)) : Linear(); }
    OnlinePart *a;
};

// b^2, b^3, ..., where b starts with x^low, or with a higher power. Of all of them, the coefficient of x^n is needed
// before the one of x^(n+1).
class Powers {
public:
    // b^k for k >= 2, with the coefficients up to x^n
    template <class Push>
    const Coefficients &upto(const Field &f, const Coefficients &b, size_t low, size_t k, size_t n, Push push) {
        while (powers.size() < k - 1) powers.push_back(make_unique<Coefficients>());
        Coefficients &power = *powers[k - 2];
        const Coefficients &before = k == 2 ? b : *powers[k - 3];
        while (power.size() <= n) {
            const size_t m = power.size();
            push(power, m < k * low ? Linear() : sum_of_products(f, before, b, (k - 1) * low, m - low, m));
        }
        return power;
    }

private:
    vector<unique_ptr<Coefficients>> powers;
};

struct Composed: Direct {  // the sum of a[k] b^k
    Composed(OnlineSeries &all, OnlinePart *a, OnlinePart *b): Direct(all), a(a), b(b) {}
    Linear at(size_t n) override { return OnlinePart::at(n); }  // in order, for the powers
    Linear calculate(size_t n) override {
        const Field &f = all.f;
        if (n == 0) {
            if (!b->is_zero_at(0)) throw NotOnline();
            return a->at(0);
        }
        b->zeros = max<size_t>(b->zeros, 1);
        while (b->zeros < n && b->one_more_zero()) {}
        const size_t low = b->zeros, most = n / low;  // for k = 2 and more, only b[0] to b[n - low] matter
        a->need(max<size_t>(most, 1));
        Linear sum;
        if (!a->is_zero_at(1)) sum = multiply(f, a->known.at(1), b->at(n));
        if (most >= 2) b->need(n - low);
        for (size_t k = 2; k <= most; k++) {
            const Coefficients &power =
                powers.upto(f, b->known, low, k, n, [&](Coefficients &to, Linear next) { push(to, next); });
            sum = add(f, sum, multiply(f, a->known.at(k), power.at(n)));
        }
        return sum;
    }
    OnlinePart *a, *b;
    Powers powers;
};

struct Reversed: OnlinePart {  // the g with a(g(x)) = x: a[1] g[n] is minus the sum of a[k] g^k for k >= 2
    Reversed(OnlineSeries &all, OnlinePart *a): OnlinePart(all), a(a) {}
    void extend(size_t n) override {
        const Field &f = all.f;
        while (known.size() <= n) {
            const size_t m = known.size();
            a->need(m);
            if (m == 0) {
                if (!a->is_zero_at(0)) throw NotOnline();
                push({});
                continue;
            }
            if (m == 1) {
                const Residue first = without_variable(a->known.at(1));
                if (first == 0) throw NotOnline();
                factor = f.invert(first);
                push({factor});
                continue;
            }
            Linear sum;
            for (size_t k = 2; k <= m; k++) {
                const Coefficients &power =
                    powers.upto(f, known, 1, k, m, [&](Coefficients &to, Linear next) { push(to, next); });
                sum = add(f, sum, multiply(f, a->known.at(k), power.at(m)));
            }
            push(scale(f, sum, f.negative(factor)));
        }
    }
    OnlinePart *a;
    Residue factor = 0;
    Powers powers;
};

struct Terms: Direct {
    Terms(OnlineSeries &all, function<ll(ll)> lowest, function<OnlinePart *(ll)> term)
        : Direct(all), lowest(std::move(lowest)), term(std::move(term)) {}
    Linear calculate(size_t n) override {
        static constexpr size_t TOO_HIGH = 16;
        while (!complete) {
            size_t last = found.size();
            while (last > 0 && found[last - 1].first > (ll)n) last--;
            if (found.size() - last >= TOO_HIGH) break;
            if ((ll)found.size() > 2 * all.f.size()) throw NotOnline();
            all.f.limits.tick(100);
            const ll low = lowest((ll)found.size());
            if (low < 0) complete = true;
            else found.push_back({low, nullptr});
        }
        Linear sum;
        for (size_t i = 0; i < found.size(); i++) {
            auto &[low, part] = found[i];
            if (low > (ll)n) continue;
            if (!part) part = term((ll)i);
            sum = add(all.f, sum, part->at(n));
        }
        return sum;
    }
    function<ll(ll)> lowest;
    function<OnlinePart *(ll)> term;
    vector<pair<ll, OnlinePart *>> found;
    bool complete = false;
};
}  // namespace

// ---- all of them ----

struct OnlineSeries::Unknown: OnlinePart {
    Unknown(OnlineSeries &all, const Series &start): OnlinePart(all) { known.value = start; }
    void extend(size_t n) override {
        if (all.has_variable || n > known.size()) throw NotOnline();
        push({0, all.f.one()});
        all.has_variable = true;
    }
};

template <class Kind, class... Arguments>
OnlinePart *OnlineSeries::make(Arguments &&...arguments) {
    auto &list = temporary ? temporary_parts : parts;
    list.push_back(make_unique<Kind>(*this, std::forward<Arguments>(arguments)...));
    return list.back().get();
}

OnlineSeries::OnlineSeries(const Field &f, const Series &start): f(f) { unknown = make<Unknown>(start); }

void OnlineSeries::set_next(Residue value) {
    unknown->need(known());
    for (Coefficients *part : with_slopes) {
        for (const auto &[at, slope] : part->slopes)
            part->value[at] = f.add(part->value[at], f.mul(slope, value));
        part->slopes.clear();
    }
    f.limits.tick((ll)with_slopes.size());
    with_slopes.clear();
    has_variable = false;
}

OnlinePart *OnlineSeries::constant(Series value) { return make<Constant>(std::move(value)); }
OnlinePart *OnlineSeries::number(Residue value) { return make<Number>(value); }
OnlinePart *OnlineSeries::sum(Part a, Part b) { return make<Sum>(a, b); }
OnlinePart *OnlineSeries::scale(Part a, Residue factor) { return make<Scaled>(a, factor); }
OnlinePart *OnlineSeries::shift(Part a, size_t zeros) { return make<Shifted>(a, zeros); }
OnlinePart *OnlineSeries::product(Part a, Part b) { return make<Product>(a, b); }
OnlinePart *OnlineSeries::quotient(Part a, Part b) { return make<Quotient>(a, b); }
OnlinePart *OnlineSeries::power(Part a, ll top, ll bottom) {
    if (top == 0) return number(f.one());
    if (top == bottom) return a;
    if (bottom == 1 && top == 2) return product(a, a);
    return make<Power>(a, top, bottom);
}
OnlinePart *OnlineSeries::exp(Part a) { return make<Exp>(a); }
OnlinePart *OnlineSeries::log(Part a) { return make<Log>(a); }
OnlinePart *OnlineSeries::sine(Part a, bool hyperbolic) { return make<Sine>(a, hyperbolic, false); }
OnlinePart *OnlineSeries::cosine(Part a, bool hyperbolic) { return make<Sine>(a, hyperbolic, true); }
OnlinePart *OnlineSeries::derivative(Part a) { return make<Derivative>(a); }
OnlinePart *OnlineSeries::integral(Part a) { return make<Integral>(a); }
OnlinePart *OnlineSeries::compose(Part a, Part b) { return make<Composed>(a, b); }
OnlinePart *OnlineSeries::stretch(Part a, Residue factor, size_t power) { return make<Stretched>(a, factor, power); }
OnlinePart *OnlineSeries::reverse(Part a) { return make<Reversed>(a); }
OnlinePart *OnlineSeries::sum_of(function<ll(ll)> lowest, function<Part(ll)> term) {
    return make<Terms>(std::move(lowest), std::move(term));
}
