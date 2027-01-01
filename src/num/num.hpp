#pragma once

// Num: the integer type for sequence values. Most values fit in 64 bits, so it holds a long long and only switches to
// a BigInt when a result doesn't fit. Big values are shared, not copied, so passing them around is cheap.

#include <memory>

#include "num/big_integer.hpp"

class Num {
public:
    Num(ll value = 0): value(value) {}
    Num(int value): value(value) {}
    Num(long value): value(value) {}  // on Linux, a large number in the code has this type
    Num(const BigInt &v) { set_big(v); }
    Num(BigInt &&v) { set_big(std::move(v)); }
    explicit Num(const string &text): Num(BigInt(text)) {}
    explicit Num(const char *text): Num(BigInt(text)) {}

    bool is_small() const { return !big; }    // true exactly when the value fits in a long long
    ll small() const { return value; }        // only valid if is_small()
    const BigInt &large() const { return *big; }  // only valid if !is_small()
    BigInt to_big() const { return big ? *big : BigInt(value); }
    int sign() const { return big ? big->sign : (value > 0) - (value < 0); }
    bool is_zero() const { return !big && value == 0; }
    bool is_odd() const { return big ? big->is_odd() : value % 2 != 0; }
    ll digits() const {  // 0 for 0
        if (big) return big->size();
        ll count = 0;
        for (ll rest = value; rest; rest /= 10) count++;
        return count;
    }
    ll limbs() const { return big ? (ll)big->a.size() : 1; }  // a measure of how much work it is
    string to_string() const { return big ? big->to_string() : std::to_string(value); }

    friend Num operator+(const Num &x, const Num &y) {
        ll r;
        if (x.is_small() && y.is_small() && !__builtin_add_overflow(x.value, y.value, &r)) return r;
        return x.to_big() + y.to_big();
    }
    friend Num operator-(const Num &x, const Num &y) {
        ll r;
        if (x.is_small() && y.is_small() && !__builtin_sub_overflow(x.value, y.value, &r)) return r;
        return x.to_big() - y.to_big();
    }
    friend Num operator*(const Num &x, const Num &y) {
        ll r;
        if (x.is_small() && y.is_small() && !__builtin_mul_overflow(x.value, y.value, &r)) return r;
        if (x.is_small()) return y.to_big() * x.value;
        if (y.is_small()) return *x.big * y.value;
        return *x.big * *y.big;
    }
    // division truncates toward zero, and the remainder has the sign of x; y must not be 0
    friend Num operator/(const Num &x, const Num &y) {
        if (y.is_small() && y.value == -1) return -x;  // LLONG_MIN / -1 doesn't fit in a long long
        if (x.is_small() && y.is_small()) return x.value / y.value;
        if (y.is_small()) return *x.big / y.value;
        return x.to_big() / *y.big;
    }
    friend Num operator%(const Num &x, const Num &y) {
        if (y.is_small() && y.value == -1) return 0;
        if (x.is_small() && y.is_small()) return x.value % y.value;
        if (y.is_small()) return x.big->mod_small(y.value);
        return x.to_big() % *y.big;
    }
    Num operator-() const {
        if (is_small() && value != LLONG_MIN) return -value;
        return -to_big();
    }
    Num abs() const { return sign() < 0 ? -*this : *this; }

    friend bool operator==(const Num &x, const Num &y) {
        if (x.big && y.big) return x.big == y.big || *x.big == *y.big;
        return !x.big && !y.big && x.value == y.value;
    }
    friend bool operator<(const Num &x, const Num &y) {
        if (x.big && y.big) return *x.big < *y.big;
        if (x.big) return x.big->sign < 0;  // a big value is beyond every small one
        if (y.big) return y.big->sign > 0;
        return x.value < y.value;
    }
    friend bool operator!=(const Num &x, const Num &y) { return !(x == y); }
    friend bool operator>(const Num &x, const Num &y) { return y < x; }
    friend bool operator<=(const Num &x, const Num &y) { return !(y < x); }
    friend bool operator>=(const Num &x, const Num &y) { return !(x < y); }

private:
    ll value = 0;                   // the value if big is empty
    shared_ptr<const BigInt> big;  // set only when the value doesn't fit in a long long

    template <class T>
    void set_big(T &&v) {
        if (v.fits_ll()) value = v.to_ll();
        else big = make_shared<const BigInt>(std::forward<T>(v));
    }
};
