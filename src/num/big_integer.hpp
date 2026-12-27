#pragma once

// Contents
//   Montgomery  arithmetic mod a fixed odd number, without division
//   NTT         number theoretic transform, which multiplies long numbers
//   BigIntBase  arbitrary-precision signed integer in any radix (limbs of DIGITS digits)
//   BigInt      BigIntBase<10, 9>: decimal, base 1e9 limbs
//   HexBigInt   BigIntBase<16, 7>: hexadecimal, base 2^28 limbs

// Copied from cpp_templates/math/big_integer.cpp in mattblferrer/competitive-programming at commit
// 6a4256bcedc8e6e2e1c9975e799fbf26c5e0d7be. What this project changed is marked "changed:" below:
//   - explicit includes, because Emscripten has no <bits/stdc++.h>
//   - long long operands of any size are safe (they used to overflow silently from about 9.2e9 on)
//   - LLONG_MIN converts correctly
//   - the NTT is faster: Montgomery multiplication, no reordering, and one transform less for squares
//   - its tables are built once and shared by all threads, so the checks can run on all cores
//   - += adds in place when the signs agree
//   - is_odd(), fits_ll() and to_ll() are new
// Larger additions (pow, gcd, roots, bitwise, digits) are in big_math.hpp.

#include <algorithm>
#include <array>
#include <climits>
#include <iostream>
#include <mutex>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using ll = long long;
using ld = long double;
using pll = pair<ll, ll>;
using ull = unsigned long long;
using u128 = unsigned __int128;

// changed: Montgomery and NTT are new, and replace an NTT that took every product mod a prime with %

// Arithmetic mod an odd P < 2^30 without division (Montgomery reduction): instead of x, it stores x * 2^32 mod P.
// Results are below 2P, not P, which saves a comparison in most places.
template <unsigned P>
struct Montgomery {
    static_assert(P % 2 == 1 && P < (1u << 30), "4P must fit in 32 bits");
    static constexpr unsigned NEG_INV = [] {  // -1 / P mod 2^32, by Newton's method
        unsigned inv = P;
        for (int i = 0; i < 4; i++) inv *= 2 - P * inv;
        return -inv;
    }();
    static constexpr unsigned SQUARE = -(ull)P % P;  // 2^64 mod P

    // a * b / 2^32 mod P, for a * b < 2^32 * P: one of them can be any unsigned if the other is below P
    static constexpr unsigned multiply(unsigned a, unsigned b) {
        const ull product = (ull)a * b;
        return (unsigned)((product + (ull)((unsigned)product * NEG_INV) * P) >> 32);  // the low 32 bits become 0
    }
    static constexpr unsigned from(unsigned x) { return multiply(x, SQUARE); }  // x * 2^32
    static constexpr unsigned reduce_once(unsigned x) { return x >= P ? x - P : x; }
    static constexpr unsigned power(unsigned base, unsigned e) {
        unsigned res = from(1);
        for (; e > 0; e >>= 1, base = multiply(base, base))
            if (e & 1) res = multiply(res, base);
        return reduce_once(res);
    }
    static constexpr unsigned inverse(unsigned x) { return power(x, P - 2); }  // P prime
};

// number theoretic transform mod a prime P < 2^30 with primitive root 3; lengths are powers of 2 that divide P - 1
template <unsigned P>
struct NTT {
    using Mod = Montgomery<P>;

    // One table for each level, never changed once it is built: the first 2^level powers of a 2^(level + 1)-th root of
    // unity. All threads share them. Don't make them thread_local: MinGW frees the memory of a thread before it runs
    // the destructors, which corrupts the heap.
    static const vector<unsigned> &roots(int level) {
        static array<vector<unsigned>, 32> tables;
        static array<once_flag, 32> built;
        call_once(built[level], [&] {
            vector<unsigned> table(1 << level, Mod::reduce_once(Mod::from(1)));
            const unsigned root = Mod::power(Mod::from(3), P >> (level + 1));
            for (size_t i = 1; i < table.size(); i++) table[i] = Mod::reduce_once(Mod::multiply(table[i - 1], root));
            tables[level] = std::move(table);
        });
        return tables[level];
    }

    // x + y mod P, below 2P if x is; y can be 2P. If x + y is less than 2P, subtracting that wraps around to a large
    // number. With x + y >= 2 * P ? ..., GCC can make a jump that the processor can't predict, which made squares 4 times
    // slower.
    static unsigned add(unsigned x, unsigned y) { return min(x + y, x + y - 2 * P); }

    // The level with k = 1: its only root is 1, so it needs no multiplication. This makes the transform twice as fast
    // in WebAssembly.
    static void transform_pairs(vector<unsigned> &f) {
        for (size_t i = 0; i + 1 < f.size(); i += 2) {
            const unsigned x = f[i], y = f[i + 1];
            f[i] = add(x, y);
            f[i + 1] = add(x, 2 * P - y);
        }
    }

    // Both work in place on numbers below 2P. The first one leaves the result in bit-reversed order, and the second
    // one expects it like that, so nothing has to be reordered.
    static void transform(vector<unsigned> &f) {
        const size_t n = f.size();
        for (size_t k = n / 2; k > 1; k /= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j++) {
                    const unsigned x = a[j], y = b[j];
                    a[j] = add(x, y);
                    b[j] = Mod::multiply(x + 2 * P - y, root[j]);
                }
            }
        }
        transform_pairs(f);
    }
    static void transform_back(vector<unsigned> &f) {  // also multiplies by f.size()
        const size_t n = f.size();
        transform_pairs(f);
        for (size_t k = 2; k < n; k *= 2) {
            const unsigned *root = roots(__builtin_ctz((unsigned)k)).data();
            for (size_t i = 0; i < n; i += 2 * k) {
                unsigned *a = &f[i], *b = a + k;
                for (size_t j = 0; j < k; j++) {
                    const unsigned x = a[j], y = Mod::multiply(b[j], root[j]);
                    a[j] = add(x, y);
                    b[j] = add(x, 2 * P - y);
                }
            }
        }
        reverse(f.begin() + 1, f.end());  // turns the transform with the root w into the one with 1 / w
    }

    // the sums of x[i] * y[j] over i + j = k, mod P (below P), for each k; x and y not empty, with numbers >= 0
    static vector<unsigned> convolve(const vector<int> &x, const vector<int> &y) {
        const size_t size = x.size() + y.size() - 1;
        size_t n = 1;
        while (n < size) n *= 2;
        auto transformed = [&](const vector<int> &limbs) {
            vector<unsigned> f(n);
            for (size_t i = 0; i < limbs.size(); i++) f[i] = Mod::from((unsigned)limbs[i]);
            transform(f);
            return f;
        };
        vector<unsigned> f = transformed(x);
        const bool square = x == y;  // needs only one transform, not two
        const vector<unsigned> other = square ? vector<unsigned>() : transformed(y);
        const vector<unsigned> &g = square ? f : other;
        // 1 / n, without the factor 2^32, so that the results don't have it either
        const unsigned inverse_n = Mod::reduce_once(Mod::multiply(Mod::inverse(Mod::from((unsigned)n)), 1));
        for (size_t i = 0; i < n; i++) f[i] = Mod::multiply(Mod::multiply(f[i], g[i]), inverse_n);
        transform_back(f);
        f.resize(size);
        for (unsigned &value : f) value = Mod::reduce_once(value);
        return f;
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
    vector<int> a;  // little-endian limbs; zero is stored as empty a
    int sign;       // 1 or -1 (zero has sign 1)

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

    BigIntBase operator-() const {
        BigIntBase res = *this;
        if (!res.a.empty()) res.sign = -sign;
        return res;
    }

    BigIntBase abs_val() const {
        BigIntBase res = *this;
        res.sign = 1;
        return res;
    }

    BigIntBase shift(int k) const {
        BigIntBase res;
        if (a.empty()) return res;
        res.sign = sign;
        if (k >= 0) {
            res.a.assign(k, 0);
            res.a.insert(res.a.end(), a.begin(), a.end());
        }
        else if (-k < (int)a.size()) res.a.assign(a.begin() - k, a.end());
        res.trim();
        return res;
    }

    static vector<int> add_vec(const vector<int> &x, const vector<int> &y) {  // |x| + |y| on limbs
        if (x.size() < y.size()) return add_vec(y, x);
        vector<int> res(x.size() + 1);
        int carry = 0;
        for (size_t i = 0; i < x.size(); i++) {
            int cur = x[i] + carry + (i < y.size() ? y[i] : 0);
            carry = cur >= BASE;
            res[i] = carry ? cur - BASE : cur;
        }
        res.back() = carry;
        if (!carry) res.pop_back();
        return res;
    }

    static vector<int> sub_vec(const vector<int> &x, const vector<int> &y) {  // |x| - |y| on limbs, |x| >= |y|
        vector<int> res = x;
        int borrow = 0;
        for (size_t i = 0; i < y.size() || borrow; ++i) {
            res[i] -= borrow + (i < y.size() ? y[i] : 0);
            borrow = res[i] < 0;
            if (borrow) res[i] += BASE;
        }
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }

    BigIntBase operator+(const BigIntBase &v) const {
        BigIntBase res;
        if (sign == v.sign) {
            res.sign = sign;
            res.a = add_vec(a, v.a);
        }
        else if (abs_less(*this, v)) {
            res.sign = v.sign;
            res.a = sub_vec(v.a, a);
        }
        else {
            res.sign = sign;
            res.a = sub_vec(a, v.a);
        }
        res.trim();
        return res;
    }
    BigIntBase operator-(const BigIntBase &v) const { return *this + (-v); }
    BigIntBase &operator+=(const BigIntBase &v) {
        if (sign != v.sign) return *this = *this + v;
        // changed: adds in place when the signs agree. No branches in the loop, because a carry is a coin toss that the
        // processor can't predict: cur is negative if there is no carry, and then its sign bits select BASE.
        if (a.size() < v.a.size()) a.resize(v.a.size());
        size_t i = 0, n = v.a.size();
        int *x = a.data(), carry = 0;
        const int *y = v.a.data();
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
        return *this;
    }
    BigIntBase &operator-=(const BigIntBase &v) { return *this = *this - v; }

    // ---- multiplication ----
    static vector<int> mul_simple(const vector<int> &x, const vector<int> &y) {  // schoolbook, O(n * m)
        if (x.empty() || y.empty()) return {};
        if (x.size() > y.size()) return mul_simple(y, x);
        vector<int> res(x.size() + y.size());
        for (size_t i = 0; i < x.size(); i++) {
            ull carry = 0, xi = x[i];
            for (size_t j = 0; j < y.size(); j++) {
                ull cur = res[i + j] + xi * y[j] + carry;
                res[i + j] = (int)(cur % BASE);
                carry = cur / BASE;
            }
            res[i + y.size()] = (int)carry;
        }
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }

    // changed: with the faster NTT above. It keeps one array of residues for each prime, and only uses 64-bit numbers.
    // coefficients are < min(n, m) * BASE^2 < M1 * M2 * M3 (~7.9e25) for up to ~7e7 limbs
    static vector<int> mul_ntt(const vector<int> &x, const vector<int> &y) {
        constexpr unsigned M1 = 998244353, M2 = 167772161, M3 = 469762049;
        using Mod2 = Montgomery<M2>;
        using Mod3 = Montgomery<M3>;
        const vector<unsigned> r1 = NTT<M1>::convolve(x, y), r2 = NTT<M2>::convolve(x, y), r3 = NTT<M3>::convolve(x, y);
        constexpr unsigned M1_MOD_M3 = Mod3::from(M1), INV1 = Mod2::inverse(Mod2::from(M1)),
                           INV12 = Mod3::inverse(Mod3::multiply(M1_MOD_M3, Mod3::from(M2)));

        // each coefficient is c = r1 + M1 t2 + M1 M2 t3 (Garner), and M1 M2 = HIGH * BASE + LOW
        constexpr ull HIGH = (ull)M1 * M2 / BASE, LOW = (ull)M1 * M2 % BASE;
        static_assert(HIGH < (1ULL << 62) / M3, "the carry must fit in 64 bits");
        vector<int> res(r1.size());
        ull carry = 0;
        for (size_t i = 0; i < r1.size(); i++) {
            // the multiples of M2 and M3 keep the differences positive, and all of them are below 2^32
            const unsigned t2 = Mod2::reduce_once(Mod2::multiply(r2[i] + 6 * M2 - r1[i], INV1));
            const unsigned rest = r3[i] + 3 * M3 - r1[i] + 2 * M3 - Mod3::multiply(t2, M1_MOD_M3);
            const unsigned t3 = Mod3::reduce_once(Mod3::multiply(rest, INV12));
            const ull low = carry + r1[i] + (ull)M1 * t2 + LOW * t3;
            res[i] = (int)(low % BASE);
            carry = low / BASE + HIGH * t3;
        }
        for (; carry > 0; carry /= BASE) res.push_back((int)(carry % BASE));
        while (!res.empty() && res.back() == 0) res.pop_back();
        return res;
    }

    static vector<int> mul_vec(const vector<int> &x, const vector<int> &y) {  // schoolbook if small, else NTT
        if (min(x.size(), y.size()) <= 60) return mul_simple(x, y);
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

    static pair<vector<int>, ll> div_small(const vector<int> &x, ll b) {  // {limbs / b, remainder}
        vector<int> res(x.size());
        ll rem = 0;
        for (int i = (int)x.size() - 1; i >= 0; --i) {
            ll cur = x[i] + rem * BASE;
            res[i] = (int)(cur / b);
            rem = cur % b;
        }
        while (!res.empty() && res.back() == 0) res.pop_back();
        return {res, rem};
    }
    BigIntBase &operator/=(ll v) {
        if (!is_short(v)) return *this /= BigIntBase(v);
        if (v < 0) { sign = -sign; v = -v; }
        a = div_small(a, v).first;
        trim();
        return *this;
    }
    BigIntBase operator/(ll v) const { BigIntBase res = *this; res /= v; return res; }

    ll mod_small(ll v) const {
        if (!is_short(v)) return (*this % BigIntBase(v)).to_ll();
        ll r = div_small(a, v < 0 ? -v : v).second;
        return sign < 0 ? -r : r;
    }

    // ---- full bigint / bigint division & modulo ----
    // Knuth algorithm D on limbs: x = q y + r with 0 <= r < y, O(m (n - m + 1))
    static void divmod_simple(const vector<int> &x, const vector<int> &y, vector<int> &q, vector<int> &r) {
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
        vector<ll> u(n + 1), v(m);
        for (int i = 0; i < n; i++) { ll cur = x[i] * norm + carry; u[i] = cur % BASE; carry = cur / BASE; }
        u[n] = carry;
        carry = 0;
        for (int i = 0; i < m; i++) { ll cur = y[i] * norm + carry; v[i] = cur % BASE; carry = cur / BASE; }
        q.assign(n - m + 1, 0);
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
            q[j] = (int)qhat;
        }
        while (!q.empty() && q.back() == 0) q.pop_back();
        r = div_small(vector<int>(u.begin(), u.begin() + m), norm).first;
    }

    static BigIntBase inverse(const BigIntBase &d) {  // floor(BASE^(2p) / d) for d > 0 with p limbs, Newton
        int p = (int)d.a.size();
        if (p <= 32) {
            vector<int> num(2 * p + 1, 0);
            num.back() = 1;
            BigIntBase q, r;
            divmod_simple(num, d.a, q.a, r.a);
            return q;
        }
        // y = floor(BASE^(2h) / top h limbs of d) ~ BASE^(p+h) / d, then one Newton step
        int h = p / 2 + 3;
        BigIntBase y = inverse(d.shift(h - p));
        BigIntBase e = BigIntBase(1).shift(p + h) - d * y;
        BigIntBase x = y.shift(p - h) + (y * e).shift(-2 * h);
        BigIntBase r = BigIntBase(1).shift(2 * p) - d * x;  // fix the last few units exactly
        while (r.sign < 0) { x -= 1; r += d; }
        while (r >= d) { x += 1; r -= d; }
        return x;
    }

    // x = q y + r with 0 <= r < y for x >= y > 0, O(M(n))
    static void divmod_newton(const BigIntBase &x, const BigIntBase &y, BigIntBase &q, BigIntBase &r) {
        int n = (int)x.a.size(), m = (int)y.a.size(), p = n - m + 2;
        BigIntBase inv = inverse(y.shift(p - m));  // ~ BASE^(p+m) / y with p limbs of precision
        q = (x * inv).shift(-(p + m));
        r = x - q * y;
        while (r.sign < 0) { q -= 1; r += y; }
        while (r >= y) { q += 1; r -= y; }
    }

    // q = a1 / b1 (truncated), r = a1 % b1 (sign of a1), b1 != 0: Knuth D or Newton, whichever is faster for these lengths
    static void divmod(const BigIntBase &a1, const BigIntBase &b1, BigIntBase &q, BigIntBase &r) {
        BigIntBase x = a1.abs_val(), y = b1.abs_val();
        if (abs_less(x, y)) { q = BigIntBase(); r = a1; return; }
        int n = (int)x.a.size(), m = (int)y.a.size();
        if (m <= 800 || n - m + 1 <= 200) divmod_simple(x.a, y.a, q.a, r.a);
        else divmod_newton(x, y, q, r);
        q.sign = a1.sign * b1.sign;
        r.sign = a1.sign;
        q.trim();
        r.trim();
    }

    BigIntBase operator/(const BigIntBase &v) const { BigIntBase q, r; divmod(*this, v, q, r); return q; }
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
