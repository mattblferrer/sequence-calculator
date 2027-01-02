#pragma once

// Power series that are calculated one coefficient after the other, each only when it is needed. Only for use in
// src/native.
//
// This solves equations such as A = 1 + x A(x A), for which Newton's method has no slope. There, a coefficient of the
// right side only depends on earlier ones of A. So one pass over all coefficients is enough, where each one is a short sum
// over earlier ones, instead of calculating all series again for each coefficient.
//
// The next coefficient of A isn't known yet, so it is a variable e, and every other coefficient is value + slope * e.
// One coefficient of the equation then says what e is. Where that isn't enough, such as for e^2, it throws NotOnline.

#include "native/modular_series.hpp"

struct NotOnline {};  // this can't be calculated one coefficient after the other, or not in this way

template <class F>
struct LinearOf {  // value + slope * e
    typename F::Number value = 0, slope = 0;
};

// The coefficients so far. Those with a slope are the last ones, because e is known before many more are needed.
template <class F>
struct CoefficientsOf {
    SeriesOf<F> value;
    vector<pair<size_t, typename F::Number>> slopes;  // of the coefficients where it isn't 0

    size_t size() const { return value.size(); }
    LinearOf<F> at(size_t n) const {
        LinearOf<F> result{value[n]};
        for (const auto &[at, slope] : slopes)
            if (at == n) result.slope = slope;
        return result;
    }
};

template <class F>
class OnlineSeriesOf;

// One of the series. Which other series it is made of depends on the kind, see online_series.cpp.
template <class F>
class OnlinePart {
public:
    using Linear = LinearOf<F>;
    using Coefficients = CoefficientsOf<F>;

    explicit OnlinePart(OnlineSeriesOf<F> &all): all(all) {}
    virtual ~OnlinePart() = default;
    OnlinePart(const OnlinePart &) = delete;
    OnlinePart &operator=(const OnlinePart &) = delete;

    // The coefficient of x^n. If no others are needed, some kinds don't calculate and keep them.
    virtual Linear at(size_t n) {
        need(n);
        return known.at(n);
    }
    void need(size_t n) {  // the coefficients up to x^n
        if (known.size() <= n) extend(n);
    }
    bool is_zero_at(size_t n);  // also false if that depends on e
    bool one_more_zero();       // Is the coefficient of x^zeros 0 too? Then it counts that one.

    Coefficients known;
    size_t zeros = 0;  // it starts with at least so many

protected:
    virtual void extend(size_t n) = 0;  // calculates those after the known ones, up to x^n
    void push(Linear next) { push(known, next); }
    void push(Coefficients &to, Linear next);

    OnlineSeriesOf<F> &all;
};

// All series of an equation, with the unknown A and what is known about it
template <class F>
class OnlineSeriesOf {
public:
    using Part = OnlinePart<F> *;
    using Residue = typename F::Number;
    using Series = SeriesOf<F>;

    OnlineSeriesOf(const F &f, const Series &start);
    OnlineSeriesOf(const OnlineSeriesOf &) = delete;
    OnlineSeriesOf &operator=(const OnlineSeriesOf &) = delete;

    const F &f;
    Part unknown = nullptr;
    size_t known() const { return unknown->known.size() - has_variable; }  // coefficients of A
    void set_next(Residue value);  // what e is. After that, e is the coefficient after it

    // They stay as long as this object, or if "temporary" is on, until drop_temporary().
    bool temporary = false;
    void drop_temporary() { temporary_parts.clear(); }

    Part constant(Series value);  // calculated already. Using more coefficients than it has throws NotOnline
    Part number(Residue value);
    Part sum(Part a, Part b);
    Part scale(Part a, Residue factor);
    Part shift(Part a, size_t zeros);  // times x^zeros
    Part product(Part a, Part b);
    Part quotient(Part a, Part b);
    Part power(Part a, ll top, ll bottom);
    Part exp(Part a);
    Part log(Part a);
    Part sine(Part a, bool hyperbolic);
    Part cosine(Part a, bool hyperbolic);
    Part derivative(Part a);
    Part integral(Part a);
    Part compose(Part a, Part b);  // a(b(x))
    Part stretch(Part a, Residue factor, size_t power);  // a(factor x^power)
    Part reverse(Part a);
    // A sum of terms number 0, 1, 2, ... For each one, "lowest" says below which power of x it has nothing, or -1 if there
    // are no more terms. These have to go up in the end, and the sum stops after several that are too high.
    Part sum_of(function<ll(ll)> lowest, function<Part(ll)> term);

private:
    friend class OnlinePart<F>;
    struct Unknown;

    template <class Kind, class... Arguments>
    Part make(Arguments &&...arguments);

    bool has_variable = false;
    vector<unique_ptr<OnlinePart<F>>> parts, temporary_parts;
    vector<CoefficientsOf<F> *> with_slopes;
};
using OnlineSeries = OnlineSeriesOf<Field>;
