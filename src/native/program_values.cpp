// Numbers, polynomials and lists. See program_values.hpp.

#include "native/program_values.hpp"

#include <algorithm>

#include "num/big_math.hpp"

using namespace exact_fractions;

static constexpr ll MOST_TERMS = 10000000;  // of a polynomial

[[noreturn]] static void wrong(const string &why) { throw EvalError(Failure::Internal, why); }

Value::Value(const Fraction &fraction, Limits &limits) {
    Fraction lowest = in_lowest_terms(fraction, limits);
    number = std::move(lowest.top);
    if (lowest.bottom != Num(1)) more = make_shared<More>(More{Kind::Fraction, std::move(lowest.bottom)});
}

Value Value::list(vector<Value> items) {
    Value value;
    value.more = make_shared<More>(More{.kind = Kind::List, .items = std::move(items)});
    return value;
}

Value Value::polynomial(ll low, vector<Num> terms, Num bottom, Limits &limits) {
    const auto is_there = [](const Num &term) { return !term.is_zero(); };
    const auto first = find_if(terms.begin(), terms.end(), is_there);
    if (first == terms.end()) return 0;
    terms.erase(find_if(terms.rbegin(), terms.rend(), is_there).base(), terms.end());
    if (first != terms.begin()) {
        low += first - terms.begin();
        terms.erase(terms.begin(), first);
    }
    if (bottom != Num(1)) {
        Num shared = bottom;
        for (const Num &term : terms) {
            if (shared == Num(1)) break;
            shared = common_divisor(shared, term, limits);
        }
        if (bottom.sign() < 0) shared = -shared;
        if (shared != Num(1)) {
            for (Num &term : terms) {
                tick_divide(term, shared, limits);
                term = term / shared;
            }
            bottom = bottom / shared;
        }
    }
    if (low == 0 && terms.size() == 1) return Value(Fraction{std::move(terms[0]), std::move(bottom)}, limits);
    Value value;
    value.more = make_shared<More>(More{.kind = Kind::Polynomial, .bottom = std::move(bottom), .low = low, .terms = std::move(terms)});
    return value;
}

Value Value::power_of_x(ll exponent) {
    if (exponent == 0) return 1;
    Value value;
    value.more = make_shared<More>(More{.kind = Kind::Polynomial, .low = exponent, .terms = {1}});
    return value;
}

const Num &Value::whole() const {
    if (!is_whole()) wrong("the program has something else here than a whole number");
    return number;
}

ll Value::small() const {
    if (!whole().is_small()) throw EvalError(Failure::TooLarge, "a number in the program got far too large");
    return number.small();
}

Fraction Value::fraction() const {
    if (!is_number()) wrong("the program has something else here than a number");
    return {number, more ? more->bottom : Num(1)};
}

const vector<Value> &Value::items() const {
    if (!is_list()) wrong("the program has something else here than a list");
    return more->items;
}

bool Value::is_true() const { return more || !number.is_zero(); }

Value::Terms Value::as_terms() const {
    if (is_list()) wrong("the program has a list here in place of a number");
    if (is_polynomial()) return {more->low, more->terms.data(), more->terms.size(), more->bottom};
    return {0, &number, (size_t)!number.is_zero(), more ? more->bottom : Num(1)};
}

ll Value::degree() const {
    const Terms terms = as_terms();
    return terms.count ? terms.low + (ll)terms.count - 1 : -1;
}

ll Value::lowest() const { return as_terms().low; }

Value Value::coefficient(ll exponent, Limits &limits) const {
    const Terms terms = as_terms();
    if (exponent < terms.low || exponent - terms.low >= (ll)terms.count) return 0;
    return Value(Fraction{terms.terms[exponent - terms.low], terms.bottom}, limits);
}

Value Value::derivative(Limits &limits) const {
    const Terms terms = as_terms();
    vector<Num> changed;
    for (size_t i = 0; i < terms.count; i++) changed.push_back(times(terms.terms[i], terms.low + (ll)i, limits));
    return polynomial(terms.low - 1, std::move(changed), terms.bottom, limits);
}

Value Value::at(const Value &x, Limits &limits) const {
    const Terms terms = as_terms();
    Value sum = 0;
    for (size_t i = terms.count; i-- > 0;) sum = add(multiply(sum, x, limits), Value(terms.terms[i]), limits);
    if (terms.low) sum = multiply(sum, power(x, terms.low, limits), limits);
    return terms.bottom == Num(1) ? sum : divide(sum, Value(terms.bottom), limits);
}

ll Value::size() const {
    ll limbs = number.limbs();
    if (!more) return limbs;
    for (const Num &term : more->terms) limbs += 6 + (term.is_small() ? 0 : term.limbs());
    for (const Value &item : more->items) limbs += 10 + item.size();
    return limbs + more->bottom.limbs();
}

static void write_number(string &key, const Num &number) { key += number.to_string() + ","; }

void Value::write_key(string &key) const {
    if (more) key += more->kind == Kind::Fraction ? '/' : more->kind == Kind::List ? '[' : 'x';
    write_number(key, number);
    if (!more) return;
    write_number(key, more->bottom);
    write_number(key, more->low);
    for (const Num &term : more->terms) write_number(key, term);
    for (const Value &item : more->items) item.write_key(key);
    key += ']';
}

// ---- arithmetic ----

static ll sum_of_exponents(ll a, ll b) {
    ll sum;
    if (__builtin_add_overflow(a, b, &sum) || abs(sum) > (1LL << 40)) throw EvalError(Failure::TooLarge, "an exponent got far too large");
    return sum;
}

template <class Function>
static Value for_each_item(const Value &list, Function function) {
    vector<Value> items;
    for (const Value &item : list.items()) items.push_back(function(item));
    return Value::list(std::move(items));
}

// Adds b to a, where a can be changed if nobody else has it. Sums often have many terms, so this matters.
Value add(Value a, const Value &b, Limits &limits) {
    if (a.is_whole() && b.is_whole()) return add_whole(a.number, b.number, limits);
    if (!b.is_true()) return a;
    if (!a.is_true()) return b;
    if (a.is_list() || b.is_list()) {
        if (!a.is_list()) return for_each_item(b, [&](const Value &item) { return add(a, item, limits); });
        if (!b.is_list()) return for_each_item(a, [&](const Value &item) { return add(item, b, limits); });
        if (a.more->items.size() != b.more->items.size()) wrong("the program adds lists of different lengths");
        if (a.more.use_count() > 1) a.more = make_shared<Value::More>(*a.more);
        limits.tick((ll)a.more->items.size());
        for (size_t i = 0; i < a.more->items.size(); i++)
            a.more->items[i] = add(std::move(a.more->items[i]), b.more->items[i], limits);
        return a;
    }
    if (a.is_number() && b.is_number()) return Value(exact_fractions::add(a.fraction(), b.fraction(), limits), limits);
    const Value::Terms y = b.as_terms();
    if (a.is_polynomial() && a.more.use_count() == 1 && a.more->bottom == Num(1) && y.bottom == Num(1) && y.low >= a.more->low &&
        y.low + (ll)y.count <= a.more->low + (ll)a.more->terms.size()) {  // it fits in
        const size_t start = (size_t)(y.low - a.more->low);
        limits.tick((ll)y.count);
        for (size_t i = 0; i < y.count; i++) a.more->terms[start + i] = add_whole(a.more->terms[start + i], y.terms[i], limits);
        if (!a.more->terms.front().is_zero() && !a.more->terms.back().is_zero()) return a;
        return Value::polynomial(a.more->low, std::move(a.more->terms), 1, limits);
    }
    const Value::Terms x = a.as_terms();
    const ll low = min(x.low, y.low), high = max(x.low + (ll)x.count, y.low + (ll)y.count);
    if (high - low > MOST_TERMS) throw EvalError(Failure::TooLarge, "a polynomial has too many terms");
    limits.tick(high - low);
    Num bottom = 1, times_x = 1, times_y = 1;
    if (x.bottom != y.bottom) {
        const Num shared = common_divisor(x.bottom, y.bottom, limits);
        times_x = y.bottom / shared;
        times_y = x.bottom / shared;
    }
    bottom = times(x.bottom, times_x, limits);
    vector<Num> terms((size_t)(high - low));
    for (size_t i = 0; i < x.count; i++) terms[(size_t)(x.low - low) + i] = times(x.terms[i], times_x, limits);
    for (size_t i = 0; i < y.count; i++) {
        Num &term = terms[(size_t)(y.low - low) + i];
        term = add_whole(term, times(y.terms[i], times_y, limits), limits);
    }
    return Value::polynomial(low, std::move(terms), std::move(bottom), limits);
}

Value negative(const Value &a, Limits &limits) {
    if (a.is_whole()) return -a.number;
    return multiply(a, -1, limits);
}

Value multiply(const Value &a, const Value &b, Limits &limits) {
    if (a.is_whole() && b.is_whole()) return times(a.number, b.number, limits);
    if (a.is_list() || b.is_list()) {
        if (!a.is_list()) return for_each_item(b, [&](const Value &item) { return multiply(a, item, limits); });
        if (!b.is_list()) return for_each_item(a, [&](const Value &item) { return multiply(item, b, limits); });
        if (a.items().size() != b.items().size()) wrong("the program multiplies lists of different lengths");
        vector<Value> items;
        for (size_t i = 0; i < a.items().size(); i++) items.push_back(multiply(a.items()[i], b.items()[i], limits));
        return Value::list(std::move(items));
    }
    if (!a.is_true() || !b.is_true()) return 0;
    if (a.is_number() && b.is_number()) {
        const Fraction x = a.fraction(), y = b.fraction();
        return Value(Fraction{times(x.top, y.top, limits), times(x.bottom, y.bottom, limits)}, limits);
    }
    const Value::Terms x = a.as_terms(), y = b.as_terms();
    const ll low = sum_of_exponents(x.low, y.low);
    const size_t count = x.count + y.count - 1;
    if ((ll)count > MOST_TERMS) throw EvalError(Failure::TooLarge, "a polynomial has too many terms");
    limits.tick(1 + (ll)x.count * (ll)y.count);
    vector<Num> terms(count);
    for (size_t i = 0; i < x.count; i++) {
        if (x.terms[i].is_zero()) continue;
        for (size_t j = 0; j < y.count; j++)
            if (!y.terms[j].is_zero()) terms[i + j] = add_whole(terms[i + j], times(x.terms[i], y.terms[j], limits), limits);
    }
    return Value::polynomial(low, std::move(terms), times(x.bottom, y.bottom, limits), limits);
}

// a / b for a polynomial b that divides a
Value Value::remainder_free(const Value &a, const Value &b, Limits &limits) {
    const Terms y = b.as_terms();
    const Value last = Value(Fraction{y.terms[y.count - 1], y.bottom}, limits);
    Value rest = a, quotient = 0;
    while (rest.is_true()) {
        const ll exponent = rest.degree() - b.degree();
        if (rest.degree() - rest.lowest() < b.degree() - b.lowest()) wrong("the program divides polynomials that leave a remainder");
        const Value term = multiply(divide(rest.coefficient(rest.degree(), limits), last, limits), power_of_x(exponent), limits);
        quotient = add(std::move(quotient), term, limits);
        rest = add(std::move(rest), multiply(multiply(term, b, limits), -1, limits), limits);
    }
    return quotient;
}

Value divide(const Value &a, const Value &b, Limits &limits) {
    if (!b.is_true()) wrong("the program divides by 0 here");
    if (b.is_list()) wrong("the program divides by a list");
    if (b.is_polynomial()) {
        if (a.is_list()) return for_each_item(a, [&](const Value &item) { return divide(item, b, limits); });
        return Value::remainder_free(a, b, limits);
    }
    const Fraction y = b.fraction();
    if (a.is_whole() && b.is_whole()) return Value(make_fraction(a.number, b.number, limits), limits);
    return multiply(a, Value(y.top.sign() < 0 ? Fraction{-y.bottom, -y.top} : Fraction{y.bottom, y.top}, limits), limits);
}

Value power(const Value &a, const Value &exponent, Limits &limits) {
    const ll n = exponent.small();
    if (n == 0) return 1;
    if (a.is_whole() && n > 0) {
        if (a.number == Num(1) || a.number.is_zero()) return a;
        if (a.number == Num(-1)) return n % 2 ? -1 : 1;
        limits.check_digits((double)(a.number.digits() - 1) * (double)n);
        return Value(Num(big_pow(a.number.to_big(), n, limits)));
    }
    if (a.is_polynomial() && a.more->terms.size() == 1) {  // c x^m
        ll low;
        if (__builtin_mul_overflow(a.more->low, n, &low)) throw EvalError(Failure::TooLarge, "an exponent got far too large");
        const Value factor = power(Value(Fraction{a.more->terms[0], a.more->bottom}, limits), n, limits);
        return multiply(factor, Value::power_of_x(sum_of_exponents(low, 0)), limits);
    }
    if (n < 0) return divide(1, power(a, -n, limits), limits);
    Value result = 1, square = a;
    for (ll left = n;;) {
        if (left % 2) result = multiply(result, square, limits);
        if (!(left /= 2)) return result;
        square = multiply(square, square, limits);
    }
}

// ---- comparing ----

strong_ordering compare(const Value &a, const Value &b) {
    if (a.is_list() && b.is_list()) {
        const vector<Value> &x = a.items(), &y = b.items();
        for (size_t i = 0; i < min(x.size(), y.size()); i++)
            if (const strong_ordering order = compare(x[i], y[i]); order != strong_ordering::equal) return order;
        return x.size() <=> y.size();
    }
    const Fraction x = a.fraction(), y = b.fraction();
    const Num left = x.top * y.bottom, right = y.top * x.bottom;
    return left < right ? strong_ordering::less : left == right ? strong_ordering::equal : strong_ordering::greater;
}

bool equal(const Value &a, const Value &b) {
    if (a.is_whole() || b.is_whole()) return a.is_whole() && b.is_whole() && a.number == b.number;
    if (a.more == b.more) return a.number == b.number;
    if (a.more->kind != b.more->kind || a.number != b.number || a.more->bottom != b.more->bottom || a.more->low != b.more->low) return false;
    return a.more->terms == b.more->terms && ranges::equal(a.more->items, b.more->items, [](const Value &x, const Value &y) { return equal(x, y); });
}

Num floor_of(const Value &a, Limits &limits) {
    if (a.is_whole()) return a.whole();
    const Fraction x = a.fraction();
    tick_divide(x.top, x.bottom, limits);
    return x.top / x.bottom - Num(x.top.sign() < 0 ? 1 : 0);  // it has a remainder, and / rounds toward 0
}
