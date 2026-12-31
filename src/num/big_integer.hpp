#pragma once

// Contents
//   BigIntBase  arbitrary-precision signed integer in any radix (limbs of DIGITS digits)
//   BigInt      BigIntBase<10, 9>: decimal, base 1e9 limbs
//   HexBigInt   BigIntBase<16, 7>: hexadecimal, base 2^28 limbs

// Copied from cpp_templates/math/big_integer.cpp in mattblferrer/competitive-programming at commit
// 6a4256bcedc8e6e2e1c9975e799fbf26c5e0d7be. What this project changed is marked "changed:" below:
//   - explicit includes, because Emscripten has no <bits/stdc++.h>
//   - long long operands of any size are safe (they used to overflow silently from about 9.2e9 on)
//   - LLONG_MIN converts correctly
//   - the NTT is another one, in ntt.hpp and ntt_simd.hpp. It is faster: SIMD, Montgomery multiplication, no reordering,
//     and one transform less for squares
//   - its tables are built once and shared by all threads, so the checks can run on all cores
//   - += adds in place when the signs agree
//   - is_odd(), fits_ll() and to_ll() are new
//   - long divisions leave out what they don't need: half of the length of most transforms, the limbs of a divisor that
//     can't matter, and the remainder if nobody asks for it
//   - Limbs stores up to 8 limbs inline without heap allocation, -= / /= / mod_small avoid copies, and short products
//     below the NTT cutoff accumulate in columns with a dedicated squaring path
// Larger additions (pow, gcd, roots, bitwise, digits) are in big_math.hpp.

#include <algorithm>
#include <climits>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <iostream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "num/ntt_simd.hpp"
using namespace std;
using ll = long long;
using ld = long double;
using pll = pair<ll, ll>;
using u128 = unsigned __int128;

// Small-buffer storage for BigInt limbs: up to INLINE limbs live inside the object without heap allocation.
struct Limbs {
    static constexpr size_t INLINE = 8;  // up to 72 decimal digits for BigInt without malloc/free

    Limbs() = default;
    explicit Limbs(size_t n, int value = 0) {
        if (n > INLINE) allocate(n);
        len = (uint32_t)n;
        if (n) {
            if (value == 0) memset(data(), 0, n * sizeof(int));
            else fill(data(), data() + n, value);
        }
    }
    Limbs(initializer_list<int> init) { assign(init.begin(), init.end()); }
    Limbs(const vector<int> &v) { assign(v.begin(), v.end()); }
    Limbs(const Limbs &other) {
        if (other.len > INLINE) allocate(other.len);
        len = other.len;
        if (len) memcpy(data(), other.data(), len * sizeof(int));
    }
    Limbs(Limbs &&other) noexcept: len(other.len), cap(other.cap) {
        if (cap > INLINE) {
            heap = other.heap;
            other.heap = nullptr;
            other.cap = INLINE;
        } else if (len) {
            memcpy(buf, other.buf, len * sizeof(int));
        }
        other.len = 0;
    }
    ~Limbs() {
        if (cap > INLINE) delete[] heap;
    }
    Limbs &operator=(const Limbs &other) {
        if (this == &other) return *this;
        if (other.len > cap) {
            int *fresh = new int[other.len];
            memcpy(fresh, other.data(), other.len * sizeof(int));
            if (cap > INLINE) delete[] heap;
            heap = fresh;
            cap = other.len;
        } else if (other.len) {
            memcpy(data(), other.data(), other.len * sizeof(int));
        }
        len = other.len;
        return *this;
    }
    Limbs &operator=(Limbs &&other) noexcept {
        if (this == &other) return *this;
        if (cap > INLINE) delete[] heap;
        len = other.len;
        cap = other.cap;
        if (cap > INLINE) {
            heap = other.heap;
            other.heap = nullptr;
            other.cap = INLINE;
        } else if (len) {
            memcpy(buf, other.buf, len * sizeof(int));
        }
        other.len = 0;
        return *this;
    }

    int *data() { return cap > INLINE ? heap : buf; }
    const int *data() const { return cap > INLINE ? heap : buf; }
    int *begin() { return data(); }
    int *end() { return data() + len; }
    const int *begin() const { return data(); }
    const int *end() const { return data() + len; }
    size_t size() const { return len; }
    bool empty() const { return len == 0; }
    int &operator[](size_t i) { return data()[i]; }
    int operator[](size_t i) const { return data()[i]; }
    int &back() { return data()[len - 1]; }
    int back() const { return data()[len - 1]; }
    void clear() { len = 0; }
    void pop_back() { len--; }
    void reserve(size_t n) {
        if (n > cap) grow(n);
    }
    void resize(size_t n) {
        if (n > cap) grow(n);
        if (n > len) memset(data() + len, 0, (n - len) * sizeof(int));
        len = (uint32_t)n;
    }
    void resize_uninit(size_t n) {  // caller must write all n limbs before reading them
        if (n > cap) {
            int *fresh = new int[n];
            if (cap > INLINE) delete[] heap;
            heap = fresh;
            cap = (uint32_t)n;
        }
        len = (uint32_t)n;
    }
    void push_back(int v) {
        if (len == cap) grow(max<size_t>(cap * 2, INLINE * 2));
        data()[len++] = v;
    }
    void assign(size_t n, int v) {
        resize_uninit(n);
        if (n) {
            if (v == 0) memset(data(), 0, n * sizeof(int));
            else fill(data(), data() + n, v);
        }
    }
    template <class It>
    void assign(It first, It last) {
        const size_t n = (size_t)(last - first);
        if (n == 0) {
            len = 0;
            return;
        }
        if (n > cap) {
            int *fresh = new int[n];
            copy(first, last, fresh);
            if (cap > INLINE) delete[] heap;
            heap = fresh;
            cap = (uint32_t)n;
        } else {
            copy(first, last, data());
        }
        len = (uint32_t)n;
    }
    void insert(int *, const int *first, const int *last) {
        const size_t add = (size_t)(last - first);
        if (add == 0) return;
        reserve(len + add);
        memcpy(data() + len, first, add * sizeof(int));
        len += (uint32_t)add;
    }
    bool operator==(const Limbs &other) const {
        return len == other.len && (len == 0 || memcmp(data(), other.data(), len * sizeof(int)) == 0);
    }
    bool operator==(const vector<int> &other) const {
        return len == other.size() && (len == 0 || memcmp(data(), other.data(), len * sizeof(int)) == 0);
    }

private:
    uint32_t len = 0, cap = INLINE;
    union {
        int *heap = nullptr;
        int buf[INLINE];
    };

    void allocate(size_t n) {
        heap = new int[n];
        cap = (uint32_t)n;
    }
    void grow(size_t n) {
        int *fresh = new int[n];
        if (len) memcpy(fresh, data(), len * sizeof(int));
        if (cap > INLINE) delete[] heap;
        heap = fresh;
        cap = (uint32_t)n;
    }
};

// arbitrary-precision signed integer, read and written in base RADIX (up to 36, digits 0-9 then A-Z, read in any
// case), stored in limbs of DIGITS digits, so BASE = RADIX^DIGITS (at most 2^30); use the aliases below
// n, m below = number of limbs; M(n) = cost of an n-limb multiply = O(n log n)
// products go through a 3-prime NTT, exact up to about 7.9e25 / BASE^2 limbs (7.9e7 for BigInt)
// the original, with another NTT, was verified on yosupo: addition / multiplication / division_of_big_integers
// (|x| up to 1e2000000) and _of_hex_big_integers (|x| up to 16^1600000)
//   BigInt x                    0; also from ll, or from a string with an optional sign, O(len)
//   cin >> x, cout << x         read / write in base RADIX (uppercase letters), O(len)
//   to_string()                 the digits in base RADIX, O(n)
//   x = v                       assign from ll, O(1)
//   <, >, <=, >=, ==, !=        comparisons, O(n)
//   -x, abs_val()               negation, absolute value, O(n)
//   +, -, +=, -=                signed addition and subtraction, O(max(n, m))
//   *, *=                       signed multiplication, O(M(n + m))
//   /, %, /=, %=                division and modulo by a big integer (truncated toward 0, like C++ ints), O(M(n))
//   x *= v, x * v (ll v)        multiply by a ll, O(n)
//   x /= v, x / v (ll v)        divide by a ll (truncates toward 0), O(n)
//   mod_small(v)                x % v as a ll (sign of x, like C++), O(n)
//   shift(k)                    x * BASE^k, or x / BASE^-k truncated toward 0 if k < 0, O(n + k)
//   size()                      number of digits in base RADIX (0 for zero), O(1)
//   x[idx]                      idx-th most significant digit, O(DIGITS)
//   is_zero(), bool(x)          zero checks, O(1)
// memory: 4 bytes per DIGITS digits (about 0.44 bytes per decimal digit for BigInt, 0.57 per hex digit for HexBigInt);
//         a product of n- and m-limb numbers temporarily uses up to about 32 (n + m) bytes more
template <int RADIX, int DIGITS>
struct BigIntBase {
    static constexpr int BASE = [] {
        int b = 1;
        for (int i = 0; i < DIGITS; i++) b *= RADIX;
        return b;
    }();
    static constexpr int BASE_DIGITS = DIGITS;
    static_assert(2 <= RADIX && RADIX <= 36 && BASE <= (1 << 30), "limb sums and products must fit");
    static constexpr const char *DIG = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    Limbs a;   // little-endian limbs; zero is stored as empty a
    int sign;  // 1 or -1 (zero has sign 1)

    BigIntBase(): sign(1) {}
    BigIntBase(ll v) { *this = v; }
    BigIntBase(int v): BigIntBase((ll)v) {}  // so BigInt(0) isn't ambiguous with the const char * one
    BigIntBase(const string &s) { read(s); }
    BigIntBase(const char *s) { read(s); }

    void trim() {  // remove leading zero limbs and make 0 non-negative
        while (!a.empty() && a.back() == 0) a.pop_back();
        if (a.empty()) sign = 1;
    }

    void read(const string &s) {
        sign = 1;
        a.clear();
        int pos = 0;
        while (pos < (int)s.size() && (s[pos] == '-' || s[pos] == '+')) {
            if (s[pos] == '-') sign = -sign;
            pos++;
        }
        a.reserve(((int)s.size() - pos) / BASE_DIGITS + 1);
        for (int i = (int)s.size() - 1; i >= pos; i -= BASE_DIGITS) {
            int x = 0;
            for (int j = max(pos, i - BASE_DIGITS + 1); j <= i; j++)
                x = x * RADIX + (isdigit(s[j]) ? s[j] - '0' : toupper(s[j]) - 'A' + 10);
            a.push_back(x);
        }
        trim();
    }

    BigIntBase &operator=(ll v) {
        sign = 1;
        if (v < 0) sign = -1;
        ull u = v < 0 ? 0 - (ull)v : (ull)v;  // changed: unsigned, because -LLONG_MIN doesn't fit in a ll
        a.clear();
        for (; u > 0; u /= BASE) a.push_back((int)(u % BASE));
        return *this;
    }

    string to_string() const {
        if (a.empty()) return "0";
        string s, top;
        for (int x = a.back(); x; x /= RADIX) top += DIG[x % RADIX];  // top limb, no leading zeros
        if (sign == -1) s = "-";
        s.append(top.rbegin(), top.rend());
        size_t at = s.size();
        s.resize(at + (a.size() - 1) * BASE_DIGITS);
        for (int i = (int)a.size() - 2; i >= 0; i--, at += BASE_DIGITS) {
            int x = a[i];
            for (int j = BASE_DIGITS - 1; j >= 0; j--, x /= RADIX) s[at + j] = DIG[x % RADIX];
        }
        return s;
    }

    friend istream &operator>>(istream &in, BigIntBase &v) {
        string s;
        in >> s;
        v.read(s);
        return in;
    }
    friend ostream &operator<<(ostream &out, const BigIntBase &v) { return out << v.to_string(); }

    static bool abs_less(const BigIntBase &x, const BigIntBase &y) {  // |x| < |y|
        if (x.a.size() != y.a.size()) return x.a.size() < y.a.size();
        for (int i = (int)x.a.size() - 1; i >= 0; --i)
            if (x.a[i] != y.a[i]) return x.a[i] < y.a[i];
        return false;
    }

    bool operator<(const BigIntBase &v) const {
        if (sign != v.sign) return sign < v.sign;
        return sign == 1 ? abs_less(*this, v) : abs_less(v, *this);
    }
    bool operator>(const BigIntBase &v) const { return v < *this; }
    bool operator<=(const BigIntBase &v) const { return !(v < *this); }
    bool operator>=(const BigIntBase &v) const { return !(*this < v); }
    bool operator==(const BigIntBase &v) const { return sign == v.sign && a == v.a; }
    bool operator!=(const BigIntBase &v) const { return !(*this == v); }

    BigIntBase operator-() const & {
        BigIntBase res = *this;
        if (!res.a.empty()) res.sign = -sign;
        return res;
    }
    BigIntBase operator-() && {
        if (!a.empty()) sign = -sign;
        return std::move(*this);
    }

    BigIntBase abs_val() const & {
        BigIntBase res = *this;
        res.sign = 1;
        return res;
    }
    BigIntBase abs_val() && {
        sign = 1;
        return std::move(*this);
    }

    BigIntBase shift(int k) const {
        BigIntBase res;
        if (a.empty()) return res;
        res.sign = sign;
        if (k >= 0) {
            res.a.reserve(a.size() + (size_t)k);
            res.a.assign((size_t)k, 0);
            res.a.insert(res.a.end(), a.begin(), a.end());
        }
        else if (-k < (int)a.size()) res.a.assign(a.begin() - k, a.end());
        res.trim();
        return res;
    }

    static Limbs add_vec(const Limbs &x, const Limbs &y) {  // |x| + |y| on limbs
        if (x.size() < y.size()) return add_vec(y, x);
        Limbs res;
        res.resize_uninit(x.size() + 1);
        const int *xp = x.data(), *yp = y.data();
        int *rp = res.data();
        int carry = 0;
        size_t i = 0, m = y.size(), n = x.size();
        for (; i < m; i++) {
            int cur = xp[i] - BASE + yp[i] + carry, no_carry = cur >> 31;
            rp[i] = cur + (BASE & no_carry);
            carry = 1 + no_carry;
        }
        for (; i < n; i++) {
            int cur = xp[i] - BASE + carry, no_carry = cur >> 31;
            rp[i] = cur + (BASE & no_carry);
            carry = 1 + no_carry;
        }
        rp[n] = carry;
        if (!carry) res.pop_back();
        return res;
    }

    static Limbs sub_vec(const Limbs &x, const Limbs &y) {  // |x| - |y| on limbs, |x| >= |y|
        Limbs res;
        res.resize_uninit(x.size());
        const int *xp = x.data(), *yp = y.data();
        int *rp = res.data();
        size_t i = 0, m = y.size(), n = x.size();
        int borrow = 0;
        for (; i < m; i++) {
            int cur = xp[i] - yp[i] - borrow, neg = cur >> 31;
            rp[i] = cur + (BASE & neg);
            borrow = -neg;
        }
        for (; i < n; i++) {
            int cur = xp[i] - borrow, neg = cur >> 31;
            rp[i] = cur + (BASE & neg);
            borrow = -neg;
        }
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }

    static void add_in_place(Limbs &a, const Limbs &b) {
        if (a.size() < b.size()) a.resize(b.size());
        size_t i = 0, n = b.size();
        int *x = a.data(), carry = 0;
        const int *y = b.data();
        for (; i < n; i++) {
            int cur = x[i] - BASE + y[i] + carry, no_carry = cur >> 31;
            x[i] = cur + (BASE & no_carry);
            carry = 1 + no_carry;
        }
        for (; carry && i < a.size(); i++) {
            carry = x[i] == BASE - 1;
            x[i] = carry ? 0 : x[i] + 1;
        }
        if (carry) a.push_back(1);
    }

    static void sub_in_place(Limbs &a, const Limbs &b) {  // |a| >= |b|, distinct objects
        size_t i = 0, n = b.size();
        int *x = a.data(), borrow = 0;
        const int *y = b.data();
        for (; i < n; i++) {
            int cur = x[i] - y[i] - borrow, neg = cur >> 31;
            x[i] = cur + (BASE & neg);
            borrow = -neg;
        }
        for (; borrow && i < a.size(); i++) {
            borrow = x[i] == 0;
            x[i] = borrow ? BASE - 1 : x[i] - 1;
        }
        while (!a.empty() && a.back() == 0) a.pop_back();
    }

    static BigIntBase add_signed(const BigIntBase &x, int sx, const BigIntBase &y, int sy) {
        BigIntBase res;
        if (sx == sy) {
            res.sign = sx;
            res.a = add_vec(x.a, y.a);
        }
        else if (abs_less(x, y)) {
            res.sign = sy;
            res.a = sub_vec(y.a, x.a);
        }
        else {
            res.sign = sx;
            res.a = sub_vec(x.a, y.a);
        }
        res.trim();
        return res;
    }

    BigIntBase operator+(const BigIntBase &v) const { return add_signed(*this, sign, v, v.sign); }
    BigIntBase operator-(const BigIntBase &v) const { return add_signed(*this, sign, v, -v.sign); }
    BigIntBase &operator+=(const BigIntBase &v) {
        if (v.a.empty()) return *this;
        if (sign == v.sign) {
            add_in_place(a, v.a);
            return *this;
        }
        if (abs_less(*this, v)) {
            a = sub_vec(v.a, a);
            sign = v.sign;
        } else {
            sub_in_place(a, v.a);
        }
        trim();
        return *this;
    }
    BigIntBase &operator-=(const BigIntBase &v) {
        if (this == &v) {
            a.clear();
            sign = 1;
            return *this;
        }
        if (v.a.empty()) return *this;
        if (sign != v.sign) {
            add_in_place(a, v.a);
            return *this;
        }
        if (abs_less(*this, v)) {
            a = sub_vec(v.a, a);
            sign = -v.sign;
        } else {
            sub_in_place(a, v.a);
        }
        trim();
        return *this;
    }

    // ---- multiplication ----
    // Reduces a 128-bit column sum mod BASE without 128-bit division (__udivti3), using 2^64 = Q64 * BASE + R64.
    static constexpr ull Q64 = (ull)(((u128)1 << 64) / BASE);
    static constexpr ull R64 = (ull)(((u128)1 << 64) % BASE);
    static int split_base(u128 sum, ull &carry) {
        const ull lo = (ull)sum, hi = (ull)(sum >> 64);
        if (hi == 0) {
            carry = lo / BASE;
            return (int)(lo % BASE);
        }
        const ull rem = hi * R64 + (lo % BASE);
        carry = hi * Q64 + (lo / BASE) + (rem / BASE);
        return (int)(rem % BASE);
    }

    // Squaring by columns: only multiplies pairs i < j once and doubles the sum.
    static Limbs sqr_simple(const int *x, size_t n) {
        Limbs res;
        res.resize_uninit(2 * n);
        int *rp = res.data();
        ull carry = 0;
        for (size_t k = 0; k < 2 * n - 1; k++) {
            const size_t lo = k < n ? 0 : k - n + 1, mid = (k + 1) / 2;
            u128 off = 0;
            for (size_t i = lo; i < mid;) {
                // 16 products per accumulator * 4 accumulators = 64 products: each stays below 16 * 2^60 = 2^64
                const size_t end = min(i + 64, mid);
                ull s0 = 0, s1 = 0, s2 = 0, s3 = 0;
                for (; i + 3 < end; i += 4) {
                    s0 += (ull)(unsigned)x[i] * (unsigned)x[k - i];
                    s1 += (ull)(unsigned)x[i + 1] * (unsigned)x[k - i - 1];
                    s2 += (ull)(unsigned)x[i + 2] * (unsigned)x[k - i - 2];
                    s3 += (ull)(unsigned)x[i + 3] * (unsigned)x[k - i - 3];
                }
                for (; i < end; i++) s0 += (ull)(unsigned)x[i] * (unsigned)x[k - i];
                off += (u128)s0 + s1 + s2 + s3;
            }
            u128 sum = (off << 1) + carry;
            if ((k & 1) == 0) sum += (ull)(unsigned)x[k >> 1] * (unsigned)x[k >> 1];
            rp[k] = split_base(sum, carry);
        }
        rp[2 * n - 1] = (int)carry;
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }

    // Schoolbook by columns: only one division by BASE per output limb instead of per product, and four independent
    // 64-bit accumulators to break carry chains.
    static Limbs mul_simple(const int *x, size_t n, const int *y, size_t m) {
        if (n == 0 || m == 0) return {};
        if (n > m) return mul_simple(y, m, x, n);
        if (n <= 15) {  // <= 15 products + carry < 15 * 2^60 + 2^35 < 2^64, so every column fits in 64 bits
            Limbs res;
            res.resize_uninit(n + m);
            int *rp = res.data();
            ull carry = 0;
            for (size_t k = 0; k < n + m - 1; k++) {
                const size_t lo = k < m ? 0 : k - m + 1, hi = min(k + 1, n);
                ull sum = carry;
                for (size_t i = lo; i < hi; i++) sum += (ull)(unsigned)x[i] * (unsigned)y[k - i];
                rp[k] = (int)(sum % BASE);
                carry = sum / BASE;
            }
            rp[n + m - 1] = (int)carry;
            while (!res.empty() && res.back() == 0) res.pop_back();
            return res;
        }
        if (x == y || (n == m && memcmp(x, y, n * sizeof(int)) == 0)) return sqr_simple(x, n);
        Limbs res;
        res.resize_uninit(n + m);
        int *rp = res.data();
        ull carry = 0;
        for (size_t k = 0; k < n + m - 1; k++) {
            const size_t lo = k < m ? 0 : k - m + 1, hi = min(k + 1, n);
            u128 sum = carry;
            for (size_t i = lo; i < hi;) {
                const size_t end = min(i + 64, hi);
                ull s0 = 0, s1 = 0, s2 = 0, s3 = 0;
                for (; i + 3 < end; i += 4) {
                    s0 += (ull)(unsigned)x[i] * (unsigned)y[k - i];
                    s1 += (ull)(unsigned)x[i + 1] * (unsigned)y[k - i - 1];
                    s2 += (ull)(unsigned)x[i + 2] * (unsigned)y[k - i - 2];
                    s3 += (ull)(unsigned)x[i + 3] * (unsigned)y[k - i - 3];
                }
                for (; i < end; i++) s0 += (ull)(unsigned)x[i] * (unsigned)y[k - i];
                sum += (u128)s0 + s1 + s2 + s3;
            }
            rp[k] = split_base(sum, carry);
        }
        rp[n + m - 1] = (int)carry;
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }
    static Limbs mul_simple(const Limbs &x, const Limbs &y) { return mul_simple(x.data(), x.size(), y.data(), y.size()); }

    // changed: with the faster NTT above. It keeps one array of residues for each prime, and only uses 64-bit numbers.
    // coefficients are < min(n, m) * BASE^2 < M1 * M2 * M3 (~7.9e25) for up to ~7e7 limbs.
    // Kept out-of-line so GCC doesn't inline it into cold functions (like main in benchmarks) and turn / BASE into divq.
    static constexpr unsigned M1 = 998244353, M2 = 167772161, M3 = 469762049;
    [[gnu::noinline]] static Limbs mul_ntt(const int *x, size_t nx, const int *y, size_t ny) {
        ull carry;
        Limbs res = from_residues(fast_convolve<M1>(x, nx, y, ny), fast_convolve<M2>(x, nx, y, ny),
                                  fast_convolve<M3>(x, nx, y, ny), carry);
        for (; carry > 0; carry /= BASE) res.push_back((int)(carry % BASE));
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }
    static Limbs mul_ntt(const Limbs &x, const Limbs &y) { return mul_ntt(x.data(), x.size(), y.data(), y.size()); }

    // the number with these coefficients mod M1, M2 and M3, one limb for each, and what is carried out of the last one
    [[gnu::noinline]] static Limbs from_residues(const vector<unsigned> &r1, const vector<unsigned> &r2,
                                                 const vector<unsigned> &r3, ull &carry) {
        using Mod2 = Montgomery<M2>;
        using Mod3 = Montgomery<M3>;
        constexpr unsigned M1_MOD_M3 = Mod3::from(M1), INV1 = Mod2::inverse(Mod2::from(M1)),
                           INV12 = Mod3::inverse(Mod3::multiply(M1_MOD_M3, Mod3::from(M2)));

        // each coefficient is c = r1 + M1 t2 + M1 M2 t3 (Garner), and M1 M2 = HIGH * BASE + LOW
        constexpr ull HIGH = (ull)M1 * M2 / BASE, LOW = (ull)M1 * M2 % BASE;
        static_assert(HIGH < (1ULL << 62) / M3, "the carry must fit in 64 bits");
        Limbs res;
        res.reserve(r1.size() + 3);
        res.resize_uninit(r1.size());
        int *rp = res.data();
        carry = 0;
        for (size_t i = 0; i < r1.size(); i++) {
            // the multiples of M2 and M3 keep the differences positive, and all of them are below 2^32
            const unsigned t2 = Mod2::reduce_once(Mod2::multiply(r2[i] + 6 * M2 - r1[i], INV1));
            const unsigned rest = r3[i] + 3 * M3 - r1[i] + 2 * M3 - Mod3::multiply(t2, M1_MOD_M3);
            const unsigned t3 = Mod3::reduce_once(Mod3::multiply(rest, INV12));
            const ull low = carry + r1[i] + (ull)M1 * t2 + LOW * t3;
            rp[i] = (int)(low % BASE);
            carry = low / BASE + HIGH * t3;
        }
        return res;
    }

    static constexpr size_t SHORT_FACTOR = 100;  // schoolbook multiplication is faster up to here
    static Limbs mul_vec(const Limbs &x, const Limbs &y) {  // schoolbook if small, else NTT
        if (min(x.size(), y.size()) <= SHORT_FACTOR) return mul_simple(x, y);
        return mul_ntt(x, y);
    }

    BigIntBase operator*(const BigIntBase &v) const {
        BigIntBase res;
        res.a = mul_vec(a, v.a);
        res.sign = sign * v.sign;
        res.trim();
        return res;
    }
    BigIntBase &operator*=(const BigIntBase &v) { return *this = *this * v; }

    // ---- small-int (ll) helpers ----
    // changed: a ll of LL_LIMIT or more would overflow in the loops below, so it takes the BigInt path instead
    static constexpr ll LL_LIMIT = LLONG_MAX / BASE;
    static bool is_short(ll v) { return -LL_LIMIT < v && v < LL_LIMIT; }

    BigIntBase &operator*=(ll v) {
        if (!is_short(v)) return *this *= BigIntBase(v);
        if (v < 0) { sign = -sign; v = -v; }
        ll carry = 0;
        for (size_t i = 0; i < a.size() || carry; ++i) {
            if (i == a.size()) a.push_back(0);
            ll cur = a[i] * v + carry;
            a[i] = (int)(cur % BASE);
            carry = cur / BASE;
        }
        trim();
        return *this;
    }
    BigIntBase operator*(ll v) const { BigIntBase res = *this; res *= v; return res; }

    static pair<Limbs, ll> div_small(const Limbs &x, ll b) {  // {limbs / b, remainder}
        Limbs res(x.size());
        ll rem = 0;
        for (int i = (int)x.size() - 1; i >= 0; --i) {
            ll cur = x[i] + rem * BASE;
            res[i] = (int)(cur / b);
            rem = cur % b;
        }
        while (!res.empty() && res.back() == 0) res.pop_back();
        return {std::move(res), rem};
    }
    BigIntBase &operator/=(ll v) {
        if (!is_short(v)) return *this /= BigIntBase(v);
        if (v < 0) { sign = -sign; v = -v; }
        ll rem = 0;
        int *xp = a.data();
        for (int i = (int)a.size() - 1; i >= 0; --i) {
            ll cur = xp[i] + rem * BASE;
            xp[i] = (int)(cur / v);
            rem = cur % v;
        }
        trim();
        return *this;
    }
    BigIntBase operator/(ll v) const { BigIntBase res = *this; res /= v; return res; }

    ll mod_small(ll v) const {
        if (!is_short(v)) return (*this % BigIntBase(v)).to_ll();
        const ll b = v < 0 ? -v : v;
        ll rem = 0;
        const int *xp = a.data();
        for (int i = (int)a.size() - 1; i >= 0; --i) rem = (xp[i] + rem * BASE) % b;
        return sign < 0 ? -rem : rem;
    }

    // ---- full bigint / bigint division & modulo ----
    // Knuth algorithm D on limbs: x = q y + r with 0 <= r < y, O(m (n - m + 1))
    static void divmod_simple(const Limbs &x, const Limbs &y, Limbs &q, Limbs &r) {
        int n = (int)x.size(), m = (int)y.size();
        if (n < m) { q.clear(); r = x; return; }
        if (m == 1) {
            ll rem;
            tie(q, rem) = div_small(x, y[0]);
            r.clear();
            if (rem) r.push_back((int)rem);
            return;
        }
        // normalize so the top limb of v is >= BASE / 2; then qhat is off by at most 2
        ll norm = BASE / (y.back() + 1), carry = 0;
        ll u_stack[65], v_stack[64];
        vector<ll> u_heap, v_heap;
        ll *u = n < 64 ? u_stack : (u_heap.resize((size_t)n + 1), u_heap.data());
        ll *v = m <= 64 ? v_stack : (v_heap.resize((size_t)m), v_heap.data());
        for (int i = 0; i < n; i++) { ll cur = x[i] * norm + carry; u[i] = cur % BASE; carry = cur / BASE; }
        u[n] = carry;
        carry = 0;
        for (int i = 0; i < m; i++) { ll cur = y[i] * norm + carry; v[i] = cur % BASE; carry = cur / BASE; }
        q.assign((size_t)(n - m + 1), 0);
        for (int j = n - m; j >= 0; j--) {
            ll num = u[j + m] * BASE + u[j + m - 1];
            ll qhat = num / v[m - 1], rhat = num % v[m - 1];
            while (qhat >= BASE || qhat * v[m - 2] > rhat * BASE + u[j + m - 2]) {
                qhat--;
                rhat += v[m - 1];
                if (rhat >= BASE) break;
            }
            ll borrow = 0;
            carry = 0;
            for (int i = 0; i < m; i++) {
                ll p = qhat * v[i] + carry;
                carry = p / BASE;
                ll t = u[i + j] - p % BASE - borrow;
                borrow = t < 0;
                u[i + j] = borrow ? t + BASE : t;
            }
            ll t = u[j + m] - carry - borrow;
            if (t < 0) {  // qhat was one too large: add v back
                qhat--;
                carry = 0;
                for (int i = 0; i < m; i++) {
                    ll s = u[i + j] + v[i] + carry;
                    carry = s >= BASE;
                    u[i + j] = carry ? s - BASE : s;
                }
                t += carry;
            }
            u[j + m] = t;
            q[(size_t)j] = (int)qhat;
        }
        while (!q.empty() && q.back() == 0) q.pop_back();
        r.resize((size_t)m);
        ll rem = 0;
        for (int i = m - 1; i >= 0; --i) {
            ll cur = u[i] + rem * BASE;
            r[(size_t)i] = (int)(cur / norm);
            rem = cur % norm;
        }
        while (!r.empty() && r.back() == 0) r.pop_back();
    }

    // changed: from here to operator%. The steps of Newton's division multiply numbers so that nearly everything
    // cancels, such as x - q d. So it is enough to know the product mod BASE^n - 1, for an n that is just long enough
    // for what is left: then the transforms are only half as long, and what is above limb n is added at the bottom again.

    // A number >= 0 that is multiplied mod BASE^n - 1, maybe several times. It keeps its transforms.
    struct Factor {
        BigIntBase number;
        size_t n;  // a power of 2, at least 16
        vector<unsigned> r1, r2, r3;

        Factor(BigIntBase number, size_t n): number(std::move(number)), n(n) {}
        void transform() {
            if (!r1.empty()) return;
            const Limbs &a = number.a;
            r1 = fast_transformed<M1>(a.data(), a.size(), n);
            r2 = fast_transformed<M2>(a.data(), a.size(), n);
            r3 = fast_transformed<M3>(a.data(), a.size(), n);
        }
    };
    static size_t transform_length(int limbs) {
        size_t n = 16;
        while (n < (size_t)limbs) n *= 2;
        return n;
    }

    // the same mod BASE^n - 1, with at most n limbs
    static BigIntBase wrapped(BigIntBase x, size_t n) {
        while (x.a.size() > n) {
            BigIntBase low;
            low.a.assign(x.a.data(), x.a.data() + n);
            low.sign = x.sign;
            low.trim();
            x = x.shift(-(int)n) + low;
        }
        return x;
    }

    // x y, or something in 0..BASE^n - 1 that is the same mod BASE^n - 1. Afterwards, x can't be used again.
    static BigIntBase wrapped_product(Factor &&x, Factor &y) {
        BigIntBase res;
        if (min(x.number.a.size(), y.number.a.size()) <= SHORT_FACTOR) {
            res.a = mul_simple(x.number.a, y.number.a);
            return res;
        }
        x.transform();
        y.transform();
        fast_multiply_back<M1>(x.r1, y.r1);
        fast_multiply_back<M2>(x.r2, y.r2);
        fast_multiply_back<M3>(x.r3, y.r3);
        ull carry;
        res.a = from_residues(x.r1, x.r2, x.r3, carry);
        for (size_t i = 0; carry > 0; i = i + 1 < x.n ? i + 1 : 0) {
            carry += (ull)res.a[i];
            res.a[i] = (int)(carry % BASE);
            carry /= BASE;
        }
        res.trim();
        return res;
    }

    // x - q d, if that is less than BASE^n / 2 in absolute value; d >= 0
    static BigIntBase wrapped_rest(const BigIntBase &x, const BigIntBase &q, Factor &d) {
        const size_t n = d.n;
        const BigIntBase product = wrapped_product(Factor(wrapped(q.abs_val(), n), n), d);
        const BigIntBase rest = wrapped(q.sign < 0 ? x + product : x - product, n);
        if (rest.a.size() < n || rest.a.back() < BASE / 2) return rest;
        BigIntBase modulus;  // BASE^n - 1
        modulus.a.assign(n, BASE - 1);
        return rest.sign < 0 ? rest + modulus : rest - modulus;
    }

    // BASE^(2p) / d, off by at most 2, for d with p limbs, of which the highest is at least BASE / 2. Newton's method:
    // if y is close to 1 / d, then y + y (1 - d y) has twice as many right digits.
    static BigIntBase inverse(const BigIntBase &d) {
        const int p = (int)d.a.size();
        if (p <= 16) {
            BigIntBase q, r;
            divmod_simple(BigIntBase(1).shift(2 * p).a, d.a, q.a, r.a);
            return q;
        }
        const int h = p / 2 + 1;
        const size_t n = transform_length(2 * h + 1);
        Factor y(inverse(d.shift(h - p)), n);  // off by less than 5 with h limbs, so nearly right after the step
        Factor whole(d, n);
        const BigIntBase error = wrapped_rest(BigIntBase(1).shift(p + h), y.number, whole).shift(h - p);
        BigIntBase change = wrapped_product(Factor(error.abs_val(), n), y).shift(p - 3 * h);
        change.sign = change.a.empty() ? 1 : error.sign;
        return y.number.shift(p - h) + change;
    }

    // How many blocks of the quotient to calculate at a time. The inverse only has to be as long as one block, but each
    // block needs two products. This counts n log(n) for each transform of length n.
    static int blocks_for(int length, int m) {
        auto cost = [](size_t n) { return (double)n * __builtin_ctzll(n); };
        const double rest = cost(transform_length(m + 1));
        int best = 1;
        double least = 1e300;
        for (size_t n = transform_length(2 * length + 2); n >= 16; n /= 2) {
            const int limbs = (int)n / 2 - 1, blocks = (length + limbs - 1) / limbs;
            const double total = (6 + 2.0 * blocks) * cost(n) + (blocks > 1 ? 2.0 * blocks - 1 : 0) * rest;
            if (total < least) least = total, best = blocks;
        }
        return best;
    }

    // x / d < BASE^length, off by at most 4, for d with a highest limb of at least BASE / 2, and x >= 0
    static BigIntBase near_quotient(const BigIntBase &x, const BigIntBase &d, int length) {
        const int m = (int)d.a.size(), blocks = blocks_for(length, m), size = (length + blocks - 1) / blocks;
        Factor inv(inverse(d.shift(size + 1 - m)), transform_length(2 * size + 2));
        Factor divisor(d, transform_length(m + 1));
        BigIntBase q, rest = x.shift(-blocks * size);
        for (int block = blocks - 1; ; block--) {
            // like long division, with BASE^size instead of 10. The rest can be negative, but is always below 4 d.
            const size_t from = min(x.a.size(), (size_t)(block * size)), to = min(x.a.size(), from + (size_t)size);
            BigIntBase next;
            next.a.assign(x.a.data() + from, x.a.data() + to);
            next.trim();
            rest = rest.shift(size) + next;
            const BigIntBase top = rest.shift(-m);
            BigIntBase digit = wrapped_product(Factor(top.abs_val(), inv.n), inv).shift(-size - 1);
            digit.sign = digit.a.empty() ? 1 : top.sign;
            q = q.shift(size) + digit;
            if (block == 0) return q;
            rest = wrapped_rest(rest, digit, divisor);
        }
    }

    // x = q y + r with 0 <= r < y for x >= y > 0, O(M(n)). Without r, it only calculates that if it isn't sure of q.
    // q or r can be the same object as x or y.
    static void divmod_newton(const BigIntBase &x, const BigIntBase &y, BigIntBase &q, BigIntBase *r) {
        // One more limb than the quotient has, to see if that is right. Only the highest limbs of y matter for it.
        const int length = (int)x.a.size() - (int)y.a.size() + 2, unused = max(0, (int)y.a.size() - length - 1);
        const ll norm = BASE / (y.a.back() + 1);
        const BigIntBase top_x = x.shift(1 - unused) * norm, top_y = y.shift(-unused) * norm;
        BigIntBase near, ignored;
        if (is_short_division(length - 1, (int)top_y.a.size())) divmod_simple(top_x.a, top_y.a, near.a, ignored.a);
        else near = near_quotient(top_x, top_y, length);
        const int below = near.a[0];  // off by at most 5
        near = near.shift(-1);
        if (r || below < 10 || below >= BASE - 10) {  // such as a division without a rest
            Factor divisor(y, transform_length((int)y.a.size() + 1));
            BigIntBase rest = wrapped_rest(x, near, divisor);
            if (rest.sign < 0) near -= 1, rest += y;
            else if (rest >= y) near += 1, rest -= y;
            if (r) *r = std::move(rest);
        }
        q = std::move(near);
    }

    // Whether Knuth's algorithm is faster, for a quotient with this many limbs and a divisor with m
    static bool is_short_division(int length, int m) { return min(length, m) <= 32; }

    // q = a1 / b1 (truncated), r = a1 % b1 (sign of a1), b1 != 0: Knuth D or Newton, whichever is faster for these
    // lengths. If the divisor is much longer than the quotient, most of its limbs don't matter for that, so
    // divmod_newton is also faster if both are short.
    static void divmod(const BigIntBase &a1, const BigIntBase &b1, BigIntBase &q, BigIntBase &r) {
        if (abs_less(a1, b1)) { r = a1; q = BigIntBase(); return; }
        const int a_sign = a1.sign, b_sign = b1.sign;
        const int m = (int)b1.a.size(), length = (int)a1.a.size() - m + 1;
        if (is_short_division(length, m) && m < length + 20) {
            if (&q == &a1 || &q == &b1 || &r == &a1 || &r == &b1) {
                BigIntBase x = a1, y = b1;
                divmod_simple(x.a, y.a, q.a, r.a);
            } else {
                divmod_simple(a1.a, b1.a, q.a, r.a);
            }
        }
        else divmod_newton(a1.abs_val(), b1.abs_val(), q, &r);
        q.sign = a_sign * b_sign;
        r.sign = a_sign;
        q.trim();
        r.trim();
    }

    BigIntBase operator/(const BigIntBase &v) const {
        BigIntBase q, r;
        const int m = (int)v.a.size(), length = (int)a.size() - m + 1;
        if (abs_less(*this, v)) return q;
        if (is_short_division(length, m) && m < length + 10) divmod_simple(a, v.a, q.a, r.a);
        else divmod_newton(abs_val(), v.abs_val(), q, nullptr);
        q.sign = sign * v.sign;
        q.trim();
        return q;
    }
    BigIntBase operator%(const BigIntBase &v) const { BigIntBase q, r; divmod(*this, v, q, r); return r; }
    BigIntBase &operator/=(const BigIntBase &v) { return *this = *this / v; }
    BigIntBase &operator%=(const BigIntBase &v) { return *this = *this % v; }

    bool is_zero() const { return a.empty(); }
    explicit operator bool() const { return !is_zero(); }

    // changed: the next three are new
    bool is_odd() const {  // for an even BASE, parity is that of the lowest limb
        static_assert(BASE % 2 == 0, "parity needs an even BASE");
        return !a.empty() && a[0] % 2 == 1;
    }
    bool fits_ll() const {
        if ((int)a.size() * BASE_DIGITS <= 18 && RADIX <= 10) return true;
        static const BigIntBase lo(LLONG_MIN), hi(LLONG_MAX);
        return lo <= *this && *this <= hi;
    }
    ll to_ll() const {  // only valid if fits_ll()
        ull u = 0;
        for (int i = (int)a.size() - 1; i >= 0; i--) u = u * BASE + a[i];
        return (ll)(sign < 0 ? 0 - u : u);
    }

    int size() const {
        if (a.empty()) return 0;
        int top = 0;
        for (int x = a.back(); x; x /= RADIX) top++;
        return ((int)a.size() - 1) * BASE_DIGITS + top;
    }

    int operator[](int idx) const {
        int pos = size() - 1 - idx, x = a[pos / BASE_DIGITS];
        for (int k = pos % BASE_DIGITS; k > 0; k--) x /= RADIX;
        return x % RADIX;
    }
};

using BigInt = BigIntBase<10, 9>;
using HexBigInt = BigIntBase<16, 7>;
// using BinBigInt = BigIntBase<2, 30>;
