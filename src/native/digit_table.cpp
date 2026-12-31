// Table-driven digit functions for web/data/tables (kind "digit").
//
// Each row gives a space-separated spec in its "coefficients" column:
//   circular <base> <diff>
//   map <src> <op> ...
//   iter <start> <op> ...
//   pal <base> <first_digit> <add> <div>
//   pow_first <base> <digit> <min_exp>
//   concat <mode> <base> <to_base> [param]
//   filter <src> <cond> ...
//   comp <id1> <id2>

#include <algorithm>
#include <cmath>
#include <sstream>

#include "native/digit_tools.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// ---- base-b digit helpers ----

// Digits of x >= 0 in base b >= 2, most significant first. 0 gives {0}.
vector<ll> digits_msb(const Num &x, ll base, Limits &limits) {
    if (x.is_small()) {
        ll v = x.small();
        if (v == 0) return {0};
        vector<ll> d;
        while (v > 0) {
            d.push_back(v % base);
            v /= base;
        }
        reverse(d.begin(), d.end());
        return d;
    }
    if (base == 10) {
        const string s = x.to_string();
        vector<ll> d(s.size());
        for (size_t i = 0; i < s.size(); i++) d[i] = s[i] - '0';
        return d;
    }
    vector<ll> d = to_base(x.to_big(), base, limits);
    while (d.size() > 1 && d.back() == 0) d.pop_back();
    if (d.empty()) d.push_back(0);
    reverse(d.begin(), d.end());
    return d;
}

// Reconstructs a number from MSB-first digits in base b >= 2.
Num from_digits_msb(const vector<ll> &digits, ll base, Limits &limits) {
    if (digits.empty()) return 0;
    size_t start = 0;
    while (start + 1 < digits.size() && digits[start] == 0) start++;
    if (base == 10 && digits.size() - start > 18) {
        string text;
        text.reserve(digits.size() - start);
        for (size_t i = start; i < digits.size(); i++) text += char('0' + digits[i]);
        return Num(text);
    }
    // Divide-and-conquer for large digit vectors so conversion stays O(M(n) log n).
    const size_t len = digits.size() - start;
    if (len <= 64) {
        Num acc = 0;
        for (size_t i = start; i < digits.size(); i++) {
            limits.tick(1 + acc.limbs());
            acc = acc * base + digits[i];
        }
        return acc;
    }
    vector<ll> lsb(digits.rbegin(), digits.rend() - (ptrdiff_t)start);
    return Num(from_base(lsb, base, limits));
}

// ---- 1. circular <base> <diff> ----
// Number of base-b circular n-digit strings with |d_i - d_{i+1}| <= diff (mod n).
// a(0) = 1; for n >= 1, a(n) = Tr(M^n) where M[i][j] = 1 iff |i - j| <= diff.
using Matrix = vector<vector<BigInt>>;

Matrix mat_mul(const Matrix &a, const Matrix &b, Limits &limits) {
    const size_t m = a.size();
    Matrix c(m, vector<BigInt>(m, BigInt(0)));
    for (size_t i = 0; i < m; i++) {
        for (size_t k = 0; k < m; k++) {
            if (a[i][k].is_zero()) continue;
            for (size_t j = 0; j < m; j++) {
                if (b[k][j].is_zero()) continue;
                c[i][j] += big_mul(a[i][k], b[k][j], limits);
                limits.tick(1);
            }
        }
    }
    return c;
}

NativeSequence circular_sequence(ll offset, ll base, ll diff) {
    if (base < 2 || base > 64 || diff < 0 || diff >= base)
        throw runtime_error("bad circular parameters");
    const ll largest = min(2000LL, max(200LL, 200000LL / (base * base)));
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = largest;
    seq.method = "trace of the n-th power of the base-" + to_string(base) + " adjacency matrix (|i - j| <= " +
                 to_string(diff) + ")";
    seq.compute = [=](const Num &n_num, Limits &limits) -> Num {
        const ll n = n_num.small();
        if (n == 0) return 1;
        if (n == 1) return base;
        Matrix mat((size_t)base, vector<BigInt>((size_t)base, BigInt(0)));
        for (ll i = 0; i < base; i++)
            for (ll j = max(0LL, i - diff); j <= min(base - 1, i + diff); j++) mat[(size_t)i][(size_t)j] = BigInt(1);
        Matrix res((size_t)base, vector<BigInt>((size_t)base, BigInt(0)));
        for (ll i = 0; i < base; i++) res[(size_t)i][(size_t)i] = BigInt(1);
        for (ll e = n; e > 0; e /= 2) {
            if (e % 2) res = mat_mul(res, mat, limits);
            if (e > 1) mat = mat_mul(mat, mat, limits);
        }
        BigInt trace(0);
        for (ll i = 0; i < base; i++) trace += res[(size_t)i][(size_t)i];
        return Num(trace);
    };
    return seq;
}

// ---- 2. map <src> <op> ... ----

struct Source {
    function<Num(const Num &, Limits &)> eval;
    function<vector<Num>(ll, ll, Limits &)> list;  // optional fast range [offset..last]
    ll largest = ANY_64_BIT;
    string label;
    ll list_up_to = LLONG_MAX;  // as in NativeSequence
};

Source read_source(istringstream &in) {
    string kind;
    if (!(in >> kind)) throw runtime_error("missing source");
    if (kind == "n") {
        return {[](const Num &n, Limits &) { return n; }, {}, ANY_64_BIT, "n"};
    }
    if (kind == "lin") {
        ll a = 0, b = 0;
        if (!(in >> a >> b)) throw runtime_error("bad lin source");
        return {[=](const Num &n, Limits &) { return n * a + b; }, {}, 1000000000000000LL,
                to_string(a) + "*n+" + to_string(b)};
    }
    if (kind == "pow") {
        ll e = 0;
        if (!(in >> e) || e < 1 || e > 100) throw runtime_error("bad pow source");
        const ll lim = e <= 3 ? 1000000000000LL : 1000000LL;
        return {[=](const Num &n, Limits &limits) { return Num(big_pow(n.to_big(), e, limits)); }, {}, lim,
                "n^" + to_string(e)};
    }
    if (kind == "exp") {
        ll b = 0;
        if (!(in >> b) || b < 2 || b > 1000) throw runtime_error("bad exp source");
        const ll lim = (ll)(1000000.0 / log10((double)b));
        auto list = [=](ll off, ll last, Limits &limits) {
            vector<Num> out;
            out.reserve((size_t)(last - off + 1));
            BigInt cur = big_pow(b, off, limits);
            for (ll n = off; n <= last; n++) {
                out.push_back(Num(cur));
                if (n < last) cur = big_mul(cur, BigInt(b), limits);
            }
            return out;
        };
        return {[=](const Num &n, Limits &limits) { return Num(big_pow(b, n.small(), limits)); }, list,
                min(lim, 200000LL), to_string(b) + "^n"};
    }
    if (kind == "fact") {
        auto list = [](ll off, ll last, Limits &limits) {
            vector<Num> out;
            out.reserve((size_t)(last - off + 1));
            BigInt cur = factorial(off, limits).to_big();
            for (ll n = off; n <= last; n++) {
                out.push_back(Num(cur));
                if (n < last) cur = big_mul(cur, BigInt(n + 1), limits);
            }
            return out;
        };
        return {[](const Num &n, Limits &limits) { return factorial(n, limits); }, list, 100000, "n!"};
    }
    if (kind == "prime") {
        const NativeSequence *primes = find_native(40);
        function<vector<Num>(ll, ll, Limits &)> list;
        if (primes && primes->list) {
            list = [=](ll off, ll last, Limits &limits) {
                vector<Num> all = primes->list(last, limits);
                const ll drop = off - primes->offset;
                if (drop > 0) all.erase(all.begin(), all.begin() + min((ll)all.size(), drop));
                return all;
            };
        }
        return {[](const Num &n, Limits &limits) { return nth_prime(n, limits); }, list, 10000000, "prime(n)"};
    }
    if (kind == "fib") {
        auto list = [](ll off, ll last, Limits &limits) {
            vector<Num> out;
            out.reserve((size_t)(last - off + 1));
            BigInt a = fibonacci(off, limits).to_big();
            BigInt b = fibonacci(off + 1, limits).to_big();
            for (ll n = off; n <= last; n++) {
                out.push_back(Num(a));
                if (n < last) {
                    BigInt c = a + b;
                    a = std::move(b);
                    b = std::move(c);
                    limits.tick(1);
                }
            }
            return out;
        };
        return {[](const Num &n, Limits &limits) { return fibonacci(n, limits); }, list, 200000, "F(n)"};
    }
    if (kind == "tri") {
        return {[](const Num &n, Limits &) { return n * (n + 1) / 2; }, {}, 1000000000000LL, "n*(n+1)/2"};
    }
    if (kind == "seq") {
        int id = 0;
        ll shift = 0;
        if (!(in >> id >> shift)) throw runtime_error("bad seq source");
        const NativeSequence *target = find_native(id);
        if (!target) throw runtime_error("unknown source sequence A" + to_string(id));
        const ll lim = target->largest ? *target->largest - max(0LL, shift) : 100000LL;
        function<vector<Num>(ll, ll, Limits &)> list;
        if (target->list) {
            list = [=](ll off, ll last, Limits &limits) {
                vector<Num> all = target->list(last + shift, limits);
                const ll drop = (off + shift) - target->offset;
                if (drop < 0) throw runtime_error("seq shift below target offset");
                if (drop > 0) all.erase(all.begin(), all.begin() + min((ll)all.size(), drop));
                return all;
            };
        }
        return {[=](const Num &n, Limits &limits) { return compute_native(*target, n + shift, limits); }, list, lim,
                "A" + to_string(id) + "(n+" + to_string(shift) + ")",
                target->list_up_to == LLONG_MAX ? LLONG_MAX : target->list_up_to - max(0LL, shift)};
    }
    throw runtime_error("unknown source " + kind);
}

Num apply_digit_op(const Num &x, const string &op, ll base, ll p1, ll p2, Limits &limits) {
    if (x < Num(0)) throw EvalError(Failure::NotAvailable, "negative input to digit op");
    if (op == "droot") {
        if (x.is_zero()) return 0;
        return (x - 1) % (base - 1) + 1;
    }
    if (op == "last") return x % base;
    if (op == "len") {
        if (x.is_zero()) return 1;
        if (base == 10) return x.digits();
        return big_log(x.to_big(), BigInt(base), limits) + 1;
    }
    if (op == "count" && base == 10) {
        const string s = x.to_string();
        return (ll)count(s.begin(), s.end(), char('0' + p1));
    }
    if (op == "first") {
        if (x.is_small()) {
            ll v = x.small();
            while (v >= base) v /= base;
            return v;
        }
        const string s = x.to_string();
        if (base == 10) return s[0] - '0';
        if (s.size() >= 15 && s.size() <= 1000000) {
            const double mant = stod(s.substr(0, 15)) / 1e14;
            const double log_b = log10((double)base);
            const double log_x = (log10(mant) + (double)(s.size() - 1)) / log_b;
            const double frac = log_x - floor(log_x);
            ll cand = (ll)floor(pow((double)base, frac));
            cand = max(1LL, min(base - 1, cand));
            const double lo = log((double)cand) / log((double)base);
            const double hi = log((double)(cand + 1)) / log((double)base);
            constexpr double EPS = 1e-6;
            if (frac > lo + EPS && frac < hi - EPS) return cand;
        }
        const ll k = big_log(x.to_big(), BigInt(base), limits);
        return Num(x.to_big() / big_pow(base, k, limits));
    }
    if (op == "repr") return digit_tools::written_in_base(x, base, limits);
    if (op == "sum" && p1 == 1) return digit_sum(x.to_big(), base, limits);

    vector<ll> d = digits_msb(x, base, limits);
    if (op == "last_nz") {
        for (auto it = d.rbegin(); it != d.rend(); ++it)
            if (*it != 0) return *it;
        return 0;
    }
    if (op == "max") return *max_element(d.begin(), d.end());
    if (op == "min") return *min_element(d.begin(), d.end());
    if (op == "count") return (ll)count(d.begin(), d.end(), p1);
    if (op == "sum") {
        Num total = 0;
        for (ll v : d) {
            limits.tick(1);
            total = total + Num(big_pow(v, p1, limits));
        }
        return total;
    }
    if (op == "prod") {
        Num prod = 1;
        for (ll v : d) {
            if (v == 0) return 0;
            limits.tick(1 + prod.limbs());
            prod = prod * v;
        }
        return prod;
    }
    if (op == "prod_nz") {
        Num prod = 1;
        for (ll v : d) {
            if (v == 0) continue;
            limits.tick(1 + prod.limbs());
            prod = prod * v;
        }
        return prod;
    }
    if (op == "distinct") {
        sort(d.begin(), d.end());
        return (ll)(unique(d.begin(), d.end()) - d.begin());
    }
    if (op == "runs") {
        ll r = 1;
        for (size_t i = 1; i < d.size(); i++)
            if (d[i] != d[i - 1]) r++;
        return r;
    }
    if (op == "druns") {
        vector<pair<ll, ll>> runs;
        for (size_t i = 0; i < d.size();) {
            size_t j = i;
            while (j < d.size() && d[j] == d[i]) j++;
            runs.push_back({d[i], (ll)(j - i)});
            i = j;
        }
        sort(runs.begin(), runs.end());
        return (ll)(unique(runs.begin(), runs.end()) - runs.begin());
    }
    if (op == "rev") {
        reverse(d.begin(), d.end());
        return from_digits_msb(d, base, limits);
    }
    if (op == "sort_asc") {
        sort(d.begin(), d.end());
        return from_digits_msb(d, base, limits);
    }
    if (op == "sort_desc") {
        sort(d.begin(), d.end(), greater<ll>());
        return from_digits_msb(d, base, limits);
    }
    if (op == "swap") {
        for (ll &v : d) {
            if (v == p1) v = p2;
            else if (v == p2) v = p1;
        }
        return from_digits_msb(d, base, limits);
    }
    if (op == "replace") {
        for (ll &v : d)
            if (v == p1) v = p2;
        return from_digits_msb(d, base, limits);
    }
    if (op == "omit") {
        vector<ll> kept;
        for (ll v : d)
            if (v != p1) kept.push_back(v);
        return from_digits_msb(kept, base, limits);
    }
    if (op == "omit_mask") {
        vector<ll> kept;
        for (ll v : d)
            if (v >= 64 || !(((uint64_t)p1 >> v) & 1ULL)) kept.push_back(v);
        return from_digits_msb(kept, base, limits);
    }
    if (op == "from_base") {
        vector<ll> dec = digits_msb(x, 10, limits);
        return from_digits_msb(dec, base, limits);
    }
    throw runtime_error("unknown digit op " + op);
}

NativeSequence map_sequence(ll offset, istringstream &in) {
    Source src = read_source(in);
    string op;
    ll base = 10, p1 = 0, p2 = 0;
    if (!(in >> op >> base) || base < 2 || base > 1000) throw runtime_error("bad map op");
    if (op == "repr" && base > 10) throw runtime_error("repr needs base <= 10");
    if (op == "sum" || op == "count" || op == "omit" || op == "omit_mask") {
        if (!(in >> p1)) throw runtime_error("missing parameter for " + op);
    }
    else if (op == "swap" || op == "replace") {
        if (!(in >> p1 >> p2)) throw runtime_error("missing parameters for " + op);
    }
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = src.largest;
    seq.method = op + " in base " + to_string(base) + " of " + src.label;
    seq.compute = [=](const Num &n, Limits &limits) {
        return apply_digit_op(src.eval(n, limits), op, base, p1, p2, limits);
    };
    if (src.list) {
        seq.list = [=](ll last, Limits &limits) {
            vector<Num> vals = src.list(offset, last, limits);
            for (Num &v : vals) v = apply_digit_op(v, op, base, p1, p2, limits);
            return vals;
        };
        seq.list_up_to = src.list_up_to;
    }
    return seq;
}

// ---- 3. iter <start> <op> ... ----

NativeSequence iter_sequence(ll offset, istringstream &in) {
    string start_str, op;
    ll base = 10, k = 0;
    if (!(in >> start_str >> op >> base >> k) || base < 2 || base > 1000) throw runtime_error("bad iter spec");
    const Num start_val(start_str);
    const ll largest = (op == "inc_digits") ? 200 : (op == "sort_add" ? 50000 : 200000);
    auto list = [=](ll last, Limits &limits) {
        vector<Num> all;
        all.reserve((size_t)(last - offset + 1));
        Num cur = start_val;
        for (ll n = offset; n <= last; n++) {
            all.push_back(cur);
            if (n == last) break;
            limits.tick(1 + cur.limbs());
            if (op == "rev_add") {
                Num r = apply_digit_op(cur, "rev", base, 0, 0, limits);
                cur = (k == 0) ? cur + r : r + k;
            }
            else if (op == "rats") {
                Num r = apply_digit_op(cur, "rev", base, 0, 0, limits);
                cur = apply_digit_op(cur + r, "sort_asc", base, 0, 0, limits);
            }
            else if (op == "add_rev") {
                cur = apply_digit_op(cur + k, "rev", base, 0, 0, limits);
            }
            else if (op == "sort_add") {
                Num s = apply_digit_op(cur, "sort_asc", base, 0, 0, limits);
                cur = (k == 0) ? cur + s : s + k;
            }
            else if (op == "rot_add") {
                vector<ll> d = digits_msb(cur, base, limits);
                if (d.size() > 1) rotate(d.begin(), d.begin() + 1, d.end());
                cur = from_digits_msb(d, base, limits) + k;
            }
            else if (op == "inc_digits") {
                vector<ll> d = digits_msb(cur, base, limits);
                vector<ll> out;
                out.reserve(d.size());
                for (ll v : d) {
                    limits.tick(1);
                    vector<ll> part = digits_msb(Num(v + k), base, limits);
                    out.insert(out.end(), part.begin(), part.end());
                }
                limits.check_digits((double)out.size() * log10((double)base));
                cur = from_digits_msb(out, base, limits);
            }
            else {
                throw runtime_error("unknown iter op " + op);
            }
            limits.check_digits((double)cur.digits());
        }
        return all;
    };
    return from_list(0, offset, largest, list, "iterate " + op + " in base " + to_string(base) + " from " + start_str);
}

// ---- 4. pal <base> <first_digit> <add> <div> ----
// Direct O(log n) n-th base-b palindrome.
// first_digit > 0: positive base-b palindromes starting with first_digit (1-indexed).
// first_digit == 0: nonnegative base-b palindromes starting at 0 (1-indexed: a(1)=0, a(2)=1, ...).
// first_digit == -1: positive base-b palindromes (1-indexed: a(1)=1, ...).
Num build_palindrome(ll half, ll len, ll base, Limits &limits) {
    vector<ll> left = digits_msb(Num(half), base, limits);
    vector<ll> full = left;
    const size_t mirror_from = (len % 2 == 0) ? left.size() : left.size() - 1;
    for (size_t i = mirror_from; i > 0; i--) full.push_back(left[i - 1]);
    return from_digits_msb(full, base, limits);
}

Num nth_palindrome(ll idx, ll base, ll first_digit, Limits &limits) {
    // idx is 1-based.
    if (first_digit == 0) {
        if (idx == 1) return 0;
        idx--;
        first_digit = -1;
    }
    if (first_digit > 0) {
        if (idx == 1) return first_digit;
        if (idx == 2) return first_digit * base + first_digit;
        idx -= 2;
        ll power = base;  // number of palindromes of length 3 and 4 starting with first_digit
        for (ll len = 3;; len++) {
            limits.tick(1);
            if (idx <= power) {
                const ll half = first_digit * power + (idx - 1);
                return build_palindrome(half, len, base, limits);
            }
            idx -= power;
            if (len % 2 == 0) {
                if (power > LLONG_MAX / base) throw EvalError(Failure::TooLarge, "palindrome index overflow");
                power *= base;
            }
        }
    }
    // Positive palindromes with any leading digit 1..base-1.
    ll power = 1;
    for (ll len = 1;; len++) {
        limits.tick(1);
        const ll count = (base - 1) * power;
        if (idx <= count) {
            const ll half = power + (idx - 1);
            return build_palindrome(half, len, base, limits);
        }
        idx -= count;
        if (len % 2 == 0) {
            if (power > LLONG_MAX / base) throw EvalError(Failure::TooLarge, "palindrome index overflow");
            power *= base;
        }
    }
}

NativeSequence pal_sequence(ll offset, istringstream &in) {
    ll base = 10, first_digit = 0, add = 0, div = 1;
    if (!(in >> base >> first_digit >> add >> div) || base < 2 || base > 100 || div <= 0 || first_digit < -1 ||
        first_digit >= base)
        throw runtime_error("bad pal spec");
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = 1000000000000000LL;
    seq.method = "n-th base-" + to_string(base) + " palindrome";
    seq.compute = [=](const Num &n, Limits &limits) -> Num {
        const ll idx = n.small() - offset + 1;
        Num p = nth_palindrome(idx, base, first_digit, limits);
        return (p + add) / div;
    };
    return seq;
}

// ---- 5. pow_first <base> <digit> <min_exp> ----
// n-th power base^k (k >= min_exp) whose leading decimal digit is digit (1..9).
int leading_digit_of_pow(ll base, ll k, ll digit, double log_b, double lo, double hi, Limits &limits) {
    const double x = (double)k * log_b;
    const double frac = x - floor(x);
    constexpr double EPS = 1e-8;
    if (frac > lo + EPS && frac < hi - EPS) return 1;
    if (frac < lo - EPS || frac > hi + EPS) return 0;
    const string text = big_pow(base, k, limits).to_string();
    return text[0] - '0' == digit ? 1 : 0;
}

NativeSequence pow_first_sequence(ll offset, istringstream &in) {
    ll base = 2, digit = 1, min_exp = 0;
    if (!(in >> base >> digit >> min_exp) || base < 2 || base > 1000 || digit < 1 || digit > 9 || min_exp < 0)
        throw runtime_error("bad pow_first spec");
    const double log_b = log10((double)base);
    const double lo = log10((double)digit);
    const double hi = log10((double)(digit + 1));
    const ll largest = 5000;
    auto list = [=](ll last, Limits &limits) {
        vector<Num> all;
        const ll need = last - offset + 1;
        all.reserve((size_t)need);
        for (ll k = min_exp; (ll)all.size() < need; k++) {
            limits.tick(1);
            if (leading_digit_of_pow(base, k, digit, log_b, lo, hi, limits)) {
                all.push_back(Num(big_pow(base, k, limits)));
            }
        }
        return all;
    };
    return from_list(0, offset, largest, list,
                     "powers of " + to_string(base) + " with leading decimal digit " + to_string(digit));
}

// ---- 6. concat <mode> <base> <to_base> [param] ----

NativeSequence concat_sequence(ll offset, istringstream &in) {
    string mode;
    ll base = 10, to_base_val = 10, param = 0;
    if (!(in >> mode >> base >> to_base_val) || base < 2 || base > 100 || to_base_val < 2 || to_base_val > 100)
        throw runtime_error("bad concat spec");
    if (mode == "n_nk" && !(in >> param)) throw runtime_error("missing param for n_nk");

    if (mode == "n_nk") {
        NativeSequence seq;
        seq.offset = offset;
        seq.largest = 1000000000000000LL;
        seq.method = "concatenate n and n+" + to_string(param) + " in base " + to_string(base);
        seq.compute = [=](const Num &n, Limits &limits) {
            vector<ll> a = digits_msb(n, base, limits);
            vector<ll> b = digits_msb(n + param, base, limits);
            a.insert(a.end(), b.begin(), b.end());
            return from_digits_msb(a, to_base_val, limits);
        };
        return seq;
    }

    const ll largest = 2000;
    auto list = [=](ll last, Limits &limits) {
        vector<Num> all;
        all.reserve((size_t)(last - offset + 1));
        if (mode == "1_to_n" || mode == "0_to_n") {
            Num cur = 0;
            for (ll n = 0; n <= last; n++) {
                if (n > 0) {
                    vector<ll> d = digits_msb(Num(n), base, limits);
                    for (ll v : d) {
                        limits.tick(1 + cur.limbs());
                        cur = cur * to_base_val + v;
                    }
                    limits.check_digits((double)cur.digits());
                }
                if (n >= offset) all.push_back(cur);
            }
            return all;
        }
        for (ll n = offset; n <= last; n++) {
            vector<ll> d;
            if (mode == "n_to_1") {
                for (ll k = n; k >= 1; k--) {
                    vector<ll> p = digits_msb(Num(k), base, limits);
                    d.insert(d.end(), p.begin(), p.end());
                }
            }
            else if (mode == "1_to_n_to_1") {
                for (ll k = 1; k <= n; k++) {
                    vector<ll> p = digits_msb(Num(k), base, limits);
                    d.insert(d.end(), p.begin(), p.end());
                }
                for (ll k = n - 1; k >= 1; k--) {
                    vector<ll> p = digits_msb(Num(k), base, limits);
                    d.insert(d.end(), p.begin(), p.end());
                }
            }
            else {
                throw runtime_error("unknown concat mode " + mode);
            }
            limits.check_digits((double)d.size() * log10((double)to_base_val));
            all.push_back(from_digits_msb(d, to_base_val, limits));
        }
        return all;
    };
    return from_list(0, offset, largest, list, "concatenate " + mode + " in base " + to_string(base));
}

// ---- 7. filter <src> <cond> ... ----

bool fast_has_only_mask(ll x, ll base, uint64_t mask) {
    if (x == 0) return (mask & 1ULL) != 0;
    while (x > 0) {
        if (!((mask >> (x % base)) & 1ULL)) return false;
        x /= base;
    }
    return true;
}

bool fast_has_digit(ll x, ll base, ll d) {
    if (x == 0) return d == 0;
    while (x > 0) {
        if (x % base == d) return true;
        x /= base;
    }
    return false;
}

ll fast_runs(ll x, ll base) {
    if (x == 0) return 1;
    ll prev = x % base, r = 1;
    for (x /= base; x > 0; x /= base) {
        ll cur = x % base;
        if (cur != prev) {
            r++;
            prev = cur;
        }
    }
    return r;
}

NativeSequence filter_sequence(ll offset, istringstream &in) {
    string src_kind;
    ll a = 1, b = 0;
    if (!(in >> src_kind)) throw runtime_error("missing filter source");
    if (src_kind == "lin") {
        if (!(in >> a >> b) || a <= 0) throw runtime_error("bad filter lin");
    }
    string cond;
    ll base = 10, p1 = 0, p2 = 0;
    if (!(in >> cond >> base >> p1) || base < 2 || base > 64) throw runtime_error("bad filter cond");
    if (cond == "runs_mod" && !(in >> p2)) throw runtime_error("missing remainder for runs_mod");

    if (cond == "only_mask" && (src_kind == "n" || src_kind == "pos") && p1 > 0) {
        vector<ll> allowed;
        for (ll d = 0; d < base; d++)
            if (((uint64_t)p1 >> d) & 1ULL) allowed.push_back(d);
        const ll k = (ll)allowed.size();
        if (k >= 1 && !(k == 1 && allowed[0] == 0)) {
            const bool has_zero = (allowed[0] == 0);
            NativeSequence seq;
            seq.offset = offset;
            seq.largest = 1000000000000000LL;
            seq.method = "numbers using allowed base-" + to_string(base) + " digits";
            seq.compute = [=](const Num &n, Limits &limits) -> Num {
                ll idx = n.small() - offset;
                if (has_zero) {
                    if (src_kind == "pos") idx++;
                    if (idx == 0) return 0;
                    vector<ll> d;
                    while (idx > 0) {
                        limits.tick(1);
                        d.push_back(allowed[(size_t)(idx % k)]);
                        idx /= k;
                    }
                    reverse(d.begin(), d.end());
                    return from_digits_msb(d, base, limits);
                }
                idx++;  // 1-based bijective base-k
                vector<ll> d;
                while (idx > 0) {
                    limits.tick(1);
                    idx--;
                    d.push_back(allowed[(size_t)(idx % k)]);
                    idx /= k;
                }
                reverse(d.begin(), d.end());
                return from_digits_msb(d, base, limits);
            };
            return seq;
        }
    }

    const ll largest = 500000;
    auto list = [=](ll last, Limits &limits) {
        vector<Num> all;
        const ll need = last - offset + 1;
        all.reserve((size_t)need);
        auto match = [&](ll v) -> bool {
            if (cond == "only_mask") return fast_has_only_mask(v, base, (uint64_t)p1);
            if (cond == "has_digit") return fast_has_digit(v, base, p1);
            if (cond == "no_digit") return !fast_has_digit(v, base, p1);
            if (cond == "runs_mod") return fast_runs(v, base) % p1 == p2;
            throw runtime_error("unknown filter cond " + cond);
        };
        constexpr ll MAX_SCAN = 1000000;
        if (src_kind == "n") {
            for (ll v = 0; (ll)all.size() < need; v++) {
                if (v > MAX_SCAN) throw EvalError(Failure::TooLarge, "filter range exceeded");
                limits.tick(1);
                if (match(v)) all.push_back(v);
            }
        }
        else if (src_kind == "pos") {
            for (ll v = 1; (ll)all.size() < need; v++) {
                if (v > MAX_SCAN) throw EvalError(Failure::TooLarge, "filter range exceeded");
                limits.tick(1);
                if (match(v)) all.push_back(v);
            }
        }
        else if (src_kind == "lin") {
            const ll max_k = min(MAX_SCAN, (LLONG_MAX - max(0LL, b)) / a);
            for (ll k = 0; (ll)all.size() < need; k++) {
                if (k > max_k) throw EvalError(Failure::TooLarge, "filter range exceeded");
                limits.tick(1);
                const ll v = a * k + b;
                if (v >= 0 && match(v)) all.push_back(v);
            }
        }
        else if (src_kind == "tri") {
            for (ll k = 1; (ll)all.size() < need; k++) {
                if (k > MAX_SCAN) throw EvalError(Failure::TooLarge, "filter range exceeded");
                limits.tick(1);
                const ll v = k * (k + 1) / 2;
                if (match(v)) all.push_back(v);
            }
        }
        else if (src_kind == "sq") {
            for (ll k = 0; (ll)all.size() < need; k++) {
                if (k > MAX_SCAN) throw EvalError(Failure::TooLarge, "filter range exceeded");
                limits.tick(1);
                const ll v = k * k;
                if (match(v)) all.push_back(v);
            }
        }
        else {
            throw runtime_error("unknown filter source " + src_kind);
        }
        return all;
    };
    return from_list(0, offset, largest, list, "filter " + src_kind + " by " + cond + " in base " + to_string(base));
}

// ---- 8. comp <id1> <id2> ----

NativeSequence comp_sequence(ll offset, istringstream &in) {
    int id1 = 0, id2 = 0;
    if (!(in >> id1 >> id2)) throw runtime_error("bad comp spec");
    const NativeSequence *outer = find_native(id1);
    const NativeSequence *inner = find_native(id2);
    if (!outer || !inner) throw runtime_error("unknown sequence in comp");
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = inner->largest ? min(*inner->largest, 100000LL) : 100000LL;
    seq.method = "A" + to_string(id1) + "(A" + to_string(id2) + "(n))";
    seq.compute = [=](const Num &n, Limits &limits) {
        Num mid = compute_native(*inner, n, limits);
        return compute_native(*outer, mid, limits);
    };
    return seq;
}

// ---- 9. frac_base <p> <q> <op> ----
// Fractional base p/q (p > q >= 2, gcd(p, q) == 1): repeatedly take d = n % p, n = (n / p) * q.
NativeSequence frac_base_sequence(ll offset, istringstream &in) {
    ll p = 0, q = 0;
    string op;
    if (!(in >> p >> q >> op) || p <= q || q < 2 || p > 100) throw runtime_error("bad frac_base spec");
    if (op == "repr" && p > 10) throw runtime_error("frac_base repr needs p <= 10");
    if (op != "repr" && op != "sum") throw runtime_error("unknown frac_base op " + op);
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = 1000000000000000LL;
    seq.method = "fractional base " + to_string(p) + "/" + to_string(q) + " " + op;
    seq.compute = [=](const Num &n, Limits &limits) -> Num {
        if (n.is_zero()) return 0;
        Num cur = n;
        vector<ll> d;
        while (!cur.is_zero()) {
            limits.tick(1);
            const ll rem = (cur % p).small();
            d.push_back(rem);
            cur = (cur / p) * q;
        }
        if (op == "sum") {
            ll s = 0;
            for (ll v : d) s += v;
            return s;
        }
        reverse(d.begin(), d.end());
        return from_digits_msb(d, 10, limits);
    };
    return seq;
}

// ---- 10. digitwise <op> <base> <k> ----
// Base-b digitwise addition without carry of n and k (e.g. Tersum when base == 3).
NativeSequence digitwise_sequence(ll offset, istringstream &in) {
    string op;
    ll base = 0, k = 0;
    if (!(in >> op >> base >> k) || op != "add" || base < 2 || base > 1000 || k < 0)
        throw runtime_error("bad digitwise spec");
    NativeSequence seq;
    seq.offset = offset;
    seq.largest = ANY_64_BIT;
    seq.method = "base-" + to_string(base) + " digitwise sum of n and " + to_string(k);
    seq.compute = [=](const Num &n, Limits &limits) -> Num {
        vector<ll> a = digits_msb(n, base, limits);
        vector<ll> b = digits_msb(Num(k), base, limits);
        reverse(a.begin(), a.end());
        reverse(b.begin(), b.end());
        const size_t len = max(a.size(), b.size());
        a.resize(len, 0);
        b.resize(len, 0);
        vector<ll> out(len);
        for (size_t i = 0; i < len; i++) out[len - 1 - i] = (a[i] + b[i]) % base;
        return from_digits_msb(out, base, limits);
    };
    return seq;
}

}  // namespace

NativeSequence read_digit_function(const TableRow &row) {
    istringstream in(row.coefficients);
    string kind;
    if (!(in >> kind)) throw runtime_error("empty digit spec");
    if (kind == "circular") {
        ll base = 0, diff = 0;
        if (!(in >> base >> diff)) throw runtime_error("bad circular spec");
        return circular_sequence(row.offset, base, diff);
    }
    if (kind == "map") return map_sequence(row.offset, in);
    if (kind == "iter") return iter_sequence(row.offset, in);
    if (kind == "pal") return pal_sequence(row.offset, in);
    if (kind == "pow_first") return pow_first_sequence(row.offset, in);
    if (kind == "concat") return concat_sequence(row.offset, in);
    if (kind == "filter") return filter_sequence(row.offset, in);
    if (kind == "comp") return comp_sequence(row.offset, in);
    if (kind == "frac_base") return frac_base_sequence(row.offset, in);
    if (kind == "digitwise") return digitwise_sequence(row.offset, in);
    throw runtime_error("unknown digit kind " + kind);
}
