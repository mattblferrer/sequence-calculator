// Power series one coefficient after the other. See online_series.hpp.

#include "native/online_series.hpp"

template <class F>
bool OnlinePart<F>::is_zero_at(size_t n) {
    need(n);
    return known.value[n] == 0 && known.at(n).slope == 0;
}

template <class F>
bool OnlinePart<F>::one_more_zero() {
    const size_t at = zeros;
    if (!is_zero_at(at)) return false;
    zeros = max(zeros, at + 1);  // some kinds count them themselves
    return true;
}

template <class F>
void OnlinePart<F>::push(Coefficients &to, Linear next) {
    if (next.slope != 0) {
        if (to.slopes.empty()) all.with_slopes.push_back(&to);
        to.slopes.push_back({to.size(), next.slope});
    }
    to.value.push_back(next.value);
}

// ---- calculating with them ----

namespace {
template <class F>
LinearOf<F> add(const F &f, const LinearOf<F> &a, const LinearOf<F> &b) {
    return {f.add(a.value, b.value), f.add(a.slope, b.slope)};
}
template <class F>
LinearOf<F> subtract(const F &f, const LinearOf<F> &a, const LinearOf<F> &b) {
    return {f.sub(a.value, b.value), f.sub(a.slope, b.slope)};
}
template <class F>
LinearOf<F> scale(const F &f, const LinearOf<F> &a, const typename F::Number &factor) {
    return {f.mul(a.value, factor), a.slope != 0 ? f.mul(a.slope, factor) : a.slope};
}
template <class F>
LinearOf<F> multiply(const F &f, const LinearOf<F> &a, const LinearOf<F> &b) {
    if (a.slope != 0 && b.slope != 0) throw NotOnline();  // e^2
    LinearOf<F> result{f.mul(a.value, b.value)};
    if (a.slope != 0) result.slope = f.mul(a.slope, b.value);
    if (b.slope != 0) result.slope = f.mul(a.value, b.slope);
    return result;
}

// The sum of a[i] b[n - i] for i = first, ..., last
template <class F>
LinearOf<F> sum_of_products(const F &f, const CoefficientsOf<F> &a, const CoefficientsOf<F> &b, size_t first,
                            size_t last, size_t n) {
    if (first > last) return {};
    const size_t count = last - first + 1;
    LinearOf<F> result{f.reversed_products(&a.value[first], &b.value[n - last], count)};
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

template <class F>
typename F::Number without_variable(const LinearOf<F> &a) {
    if (a.slope != 0) throw NotOnline();
    return a.value;
}

template <class F>
typename F::Number inverse(const F &f, size_t n) {
    if ((ll)n >= f.size()) throw NotOnline();
    return f.inverse((ll)n);
}

// ---- the kinds of series ----

// In a template, the names from a base class are only found if they are declared again. This does that for all kinds.
#define NAMES_OF_KIND(BASE)                                                                 \
    using typename BASE<F>::Linear, typename BASE<F>::Coefficients, typename BASE<F>::Part; \
    using typename BASE<F>::Residue, typename BASE<F>::Series;                              \
    using BASE<F>::known, BASE<F>::zeros, BASE<F>::all, BASE<F>::push, BASE<F>::one_more_zero;

template <class F>
struct Kind: OnlinePart<F> {
    using typename OnlinePart<F>::Linear, typename OnlinePart<F>::Coefficients;
    using Part = OnlinePart<F>;
    using Residue = typename F::Number;
    using Series = SeriesOf<F>;
    using OnlinePart<F>::OnlinePart, OnlinePart<F>::known, OnlinePart<F>::zeros, OnlinePart<F>::all, OnlinePart<F>::push;
    using OnlinePart<F>::one_more_zero;
};

template <class F>
struct Constant: Kind<F> {
    NAMES_OF_KIND(Kind)
    Constant(OnlineSeriesOf<F> &all, Series value): Kind<F>(all) { known.value = std::move(value); }
    void extend(size_t) override { throw NotOnline(); }
};

template <class F>
struct Number: Kind<F> {
    NAMES_OF_KIND(Kind)
    Number(OnlineSeriesOf<F> &all, Residue value): Kind<F>(all) { known.value = {value}; }
    Linear at(size_t n) override { return {n ? 0 : known.value[0]}; }
    void extend(size_t n) override { known.value.resize(n + 1); }
};

// The kinds that don't need their own earlier coefficients only say what one of them is.
template <class F>
struct Direct: Kind<F> {
    NAMES_OF_KIND(Kind)
    using Kind<F>::Kind;
    Linear at(size_t n) override { return n < known.size() ? known.at(n) : calculate(n); }
    void extend(size_t n) override {
        while (known.size() <= n) push(calculate(known.size()));
    }
    virtual Linear calculate(size_t n) = 0;
};

template <class F>
struct Sum: Direct<F> {
    NAMES_OF_KIND(Direct)
    Sum(OnlineSeriesOf<F> &all, Part *a, Part *b): Direct<F>(all), a(a), b(b) {}
    Linear calculate(size_t n) override { return add(all.f, a->at(n), b->at(n)); }
    Part *a, *b;
};

template <class F>
struct Scaled: Direct<F> {
    NAMES_OF_KIND(Direct)
    Scaled(OnlineSeriesOf<F> &all, Part *a, Residue factor): Direct<F>(all), a(a), factor(factor) {}
    Linear calculate(size_t n) override { return scale(all.f, a->at(n), factor); }
    Part *a;
    Residue factor;
};

template <class F>
struct Shifted: Direct<F> {
    NAMES_OF_KIND(Direct)
    Shifted(OnlineSeriesOf<F> &all, Part *a, size_t by): Direct<F>(all), a(a), by(by) { zeros = by; }
    Linear calculate(size_t n) override { return n < by ? Linear() : a->at(n - by); }
    Part *a;
    size_t by;
};

template <class F>
struct Stretched: Direct<F> {
    NAMES_OF_KIND(Direct)
    Stretched(OnlineSeriesOf<F> &all, Part *a, Residue factor, size_t power)
        : Direct<F>(all), a(a), power(power), factor(factor), powers{all.f.one()} {}
    Linear calculate(size_t n) override {
        if (n % power) return {};
        while (powers.size() <= n / power) powers.push_back(all.f.mul(powers.back(), factor));
        return scale(all.f, a->at(n / power), powers[n / power]);
    }
    Part *a;
    size_t power;
    Residue factor;
    Series powers;  // of the factor
};

template <class F>
struct Product: Direct<F> {
    NAMES_OF_KIND(Direct)
    Product(OnlineSeriesOf<F> &all, Part *a, Part *b): Direct<F>(all), a(a), b(b) {}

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
        Direct<F>::extend(n);
    }
    Part *a, *b;
};

template <class F>
struct Quotient: Kind<F> {
    NAMES_OF_KIND(Kind)
    Quotient(OnlineSeriesOf<F> &all, Part *a, Part *b): Kind<F>(all), a(a), b(b) {}
    void extend(size_t n) override {
        const F &f = all.f;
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
    Part *a, *b;
    bool found = false;  // the first coefficient of b that isn't 0
    Residue factor = 0;  // 1 over it
};

// r = a^e for e = top / bottom, from a r' = e a' r. If a starts with x^v, that is for a / x^v, and r starts with x^(v e).
template <class F>
struct Power: Kind<F> {
    NAMES_OF_KIND(Kind)
    Power(OnlineSeriesOf<F> &all, Part *a, ll top, ll bottom)
        : Kind<F>(all), a(a), top(top), bottom(bottom), exponent(all.f.divide(all.f.from(top), all.f.from(bottom))) {}
    void extend(size_t n) override {
        const F &f = all.f;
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
    Part *a;
    ll top, bottom;
    Residue exponent, start = 0, factor = 0;
    bool found = false;
    Coefficients weighted;  // k a[k]
};

template <class F>
struct Exp: Kind<F> {
    NAMES_OF_KIND(Kind)  // e' = a' e
    Exp(OnlineSeriesOf<F> &all, Part *a): Kind<F>(all), a(a) {}
    void extend(size_t n) override {
        const F &f = all.f;
        a->need(n);
        while (weighted.size() <= n) push(weighted, scale(f, a->known.at(weighted.size()), f.from((ll)weighted.size())));
        while (known.size() <= n) {
            const size_t m = known.size();
            if (m == 0 && !a->is_zero_at(0)) throw NotOnline();
            push(m ? scale(f, sum_of_products(f, weighted, known, 1, m, m), inverse(f, m)) : Linear{f.one()});
        }
    }
    Part *a;
    Coefficients weighted;
};

template <class F>
struct Log: Kind<F> {
    NAMES_OF_KIND(Kind)  // a l' = a'
    Log(OnlineSeriesOf<F> &all, Part *a): Kind<F>(all), a(a) {}
    void extend(size_t n) override {
        const F &f = all.f;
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
    Part *a;
    Coefficients weighted;  // k l[k]
};

template <class F>
struct Sine: Kind<F> {
    NAMES_OF_KIND(Kind)  // s' = a' c and c' = -a' s, or c' = a' s for the hyperbolic ones
    Sine(OnlineSeriesOf<F> &all, Part *a, bool hyperbolic, bool of_cosine)
        : Kind<F>(all), a(a), hyperbolic(hyperbolic), of_cosine(of_cosine) {}
    void extend(size_t n) override {
        const F &f = all.f;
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
    Part *a;
    bool hyperbolic, of_cosine;
    Coefficients weighted, other;
};

template <class F>
struct Derivative: Direct<F> {
    NAMES_OF_KIND(Direct)
    Derivative(OnlineSeriesOf<F> &all, Part *a): Direct<F>(all), a(a) {}
    Linear calculate(size_t n) override { return scale(all.f, a->at(n + 1), all.f.from((ll)n + 1)); }
    Part *a;
};

template <class F>
struct Integral: Direct<F> {
    NAMES_OF_KIND(Direct)
    Integral(OnlineSeriesOf<F> &all, Part *a): Direct<F>(all), a(a) {}
    Linear calculate(size_t n) override { return n ? scale(all.f, a->at(n - 1), inverse(all.f, n)) : Linear(); }
    Part *a;
};

// b^2, b^3, ..., where b starts with x^low, or with a higher power. Of all of them, the coefficient of x^n is needed
// before the one of x^(n+1).
template <class F>
class Powers {
public:
    using Linear = LinearOf<F>;
    using Coefficients = CoefficientsOf<F>;

    // b^k for k >= 2, with the coefficients up to x^n
    template <class Push>
    const Coefficients &upto(const F &f, const Coefficients &b, size_t low, size_t k, size_t n, Push push) {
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

template <class F>
struct Composed: Direct<F> {
    NAMES_OF_KIND(Direct)  // the sum of a[k] b^k
    Composed(OnlineSeriesOf<F> &all, Part *a, Part *b): Direct<F>(all), a(a), b(b) {}
    Linear at(size_t n) override { return OnlinePart<F>::at(n); }  // in order, for the powers
    Linear calculate(size_t n) override {
        const F &f = all.f;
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
    Part *a, *b;
    Powers<F> powers;
};

template <class F>
struct Reversed: Kind<F> {
    NAMES_OF_KIND(Kind)  // the g with a(g(x)) = x: a[1] g[n] is minus the sum of a[k] g^k for k >= 2
    Reversed(OnlineSeriesOf<F> &all, Part *a): Kind<F>(all), a(a) {}
    void extend(size_t n) override {
        const F &f = all.f;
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
    Part *a;
    Residue factor = 0;
    Powers<F> powers;
};

template <class F>
struct Terms: Direct<F> {
    NAMES_OF_KIND(Direct)
    Terms(OnlineSeriesOf<F> &all, function<ll(ll)> lowest, function<Part *(ll)> term)
        : Direct<F>(all), lowest(std::move(lowest)), term(std::move(term)) {}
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
    function<Part *(ll)> term;
    vector<pair<ll, Part *>> found;
    bool complete = false;
};
}  // namespace

// ---- all of them ----

template <class F>
struct OnlineSeriesOf<F>::Unknown: Kind<F> {
    NAMES_OF_KIND(Kind)
    Unknown(OnlineSeriesOf &all, const Series &start): Kind<F>(all) { known.value = start; }
    void extend(size_t n) override {
        if (all.has_variable || n > known.size()) throw NotOnline();
        push({0, all.f.one()});
        all.has_variable = true;
    }
};

template <class F>
template <class Kind, class... Arguments>
OnlinePart<F> *OnlineSeriesOf<F>::make(Arguments &&...arguments) {
    auto &list = temporary ? temporary_parts : parts;
    list.push_back(make_unique<Kind>(*this, std::forward<Arguments>(arguments)...));
    return list.back().get();
}

template <class F>
OnlineSeriesOf<F>::OnlineSeriesOf(const F &f, const Series &start): f(f) { unknown = make<Unknown>(start); }

template <class F>
void OnlineSeriesOf<F>::set_next(Residue value) {
    unknown->need(known());
    for (auto *part : with_slopes) {
        for (const auto &[at, slope] : part->slopes)
            part->value[at] = f.add(part->value[at], f.mul(slope, value));
        part->slopes.clear();
    }
    f.limits.tick((ll)with_slopes.size());
    with_slopes.clear();
    has_variable = false;
}

template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::constant(Series value) { return make<Constant<F>>(std::move(value)); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::number(Residue value) { return make<Number<F>>(value); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::sum(Part a, Part b) { return make<Sum<F>>(a, b); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::scale(Part a, Residue factor) { return make<Scaled<F>>(a, factor); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::shift(Part a, size_t zeros) { return make<Shifted<F>>(a, zeros); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::product(Part a, Part b) { return make<Product<F>>(a, b); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::quotient(Part a, Part b) { return make<Quotient<F>>(a, b); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::power(Part a, ll top, ll bottom) {
    if (top == 0) return number(f.one());
    if (top == bottom) return a;
    if (bottom == 1 && top == 2) return product(a, a);
    return make<Power<F>>(a, top, bottom);
}
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::exp(Part a) { return make<Exp<F>>(a); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::log(Part a) { return make<Log<F>>(a); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::sine(Part a, bool hyperbolic) { return make<Sine<F>>(a, hyperbolic, false); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::cosine(Part a, bool hyperbolic) { return make<Sine<F>>(a, hyperbolic, true); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::derivative(Part a) { return make<Derivative<F>>(a); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::integral(Part a) { return make<Integral<F>>(a); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::compose(Part a, Part b) { return make<Composed<F>>(a, b); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::stretch(Part a, Residue factor, size_t power) {
    return make<Stretched<F>>(a, factor, power);
}
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::reverse(Part a) { return make<Reversed<F>>(a); }
template <class F>
OnlinePart<F> *OnlineSeriesOf<F>::sum_of(function<ll(ll)> lowest, function<Part(ll)> term) {
    return make<Terms<F>>(std::move(lowest), std::move(term));
}

template class OnlinePart<Field>;
template class OnlineSeriesOf<Field>;
#ifdef HAS_SIMD_NTT
template class OnlinePart<FourField>;
template class OnlineSeriesOf<FourField>;
#endif
#ifdef HAS_EIGHT_LANES
template class OnlinePart<EightField>;
template class OnlineSeriesOf<EightField>;
#endif
