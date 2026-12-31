// The numbers k where the squares of k consecutive positive integers (A001032), or of k consecutive positive odd numbers
// (A001033), can add up to a square.
//
// Let z be the first of these numbers plus the last one, for A001032, or half of that, for A001033. Then the sum is a
// square if k (3 z^2 + k^2 - 1) / 3 is one, and z >= k + 1 with another parity than k, or z >= k with the same one. Let b
// be the squarefree part of k. That gives
//     X^2 - b Y^2 = -C      X = z and C = (k^2 - 1) / 3, or X = 3z and C = 3 (k^2 - 1) if 3 divides k
// If b = 1, then C = (Y - X)(Y + X), so the divisors of C show all solutions. Otherwise, each solution gives infinitely many
// with a larger X and the same parity, by Pell's equation, so it is enough to know if there is any. That is a question about
// quadratic forms: a form of discriminant D takes the value m for x and y without a common factor if it is equivalent to
// m x^2 + B xy + c y^2 for a B with B^2 = D mod 4m (Gauss). All reduced forms that are equivalent to each other make one
// cycle.

#include <algorithm>
#include <cmath>

#include "native/tools.hpp"

namespace {

using Factors = vector<pair<ll, int>>;

struct Form {  // a x^2 + b xy + c y^2
    ll a, b, c;
};

// The cycle of reduced forms that are equivalent to one form, whose discriminant is above 0 and no square
class Cycle {
public:
    Cycle(ll discriminant, const Form &form, Limits &limits) : discriminant(discriminant), root(isqrt(discriminant)) {
        const Form start = reduced(form);
        Form at = start;
        do {
            known.push_back({at.a, at.b});
            at = next(at);
        } while (at.a != start.a || at.b != start.b);
        limits.tick(60 * (ll)known.size());
        sort(known.begin(), known.end());
    }

    bool has(const Form &form) const {
        const Form other = reduced(form);
        return binary_search(known.begin(), known.end(), pair(other.a, other.b));
    }

private:
    bool is_reduced(const Form &form) const {  // |sqrt(D) - 2|a|| < b < sqrt(D)
        const ll twice = 2 * llabs(form.a);
        return form.b > 0 && form.b <= root && (twice <= root ? root - twice < form.b : twice - root <= form.b);
    }

    Form next(const Form &form) const {
        const ll c = llabs(form.c), step = 2 * c, most = c > root ? c : root;  // the largest b that it may get
        ll b = (most + form.b) % step;
        b = most - (b < 0 ? b + step : b);
        return {form.c, b, (ll)(((i128)b * b - discriminant) / (4 * (i128)form.c))};
    }

    Form reduced(Form form) const {
        while (!is_reduced(form)) form = next(form);
        return form;
    }

    ll discriminant, root;
    vector<pair<ll, ll>> known;
};

ll product_mod(ll a, ll b, ll m) { return (ll)((i128)a * b % m); }

ll power_mod(ll base, ll exponent, ll p) {
    ll result = 1 % p;
    for (; exponent; exponent >>= 1, base = product_mod(base, base, p))
        if (exponent & 1) result = product_mod(result, base, p);
    return result;
}

// The x with x^2 = a mod an odd prime p, for an a that has one and isn't 0 (Tonelli and Shanks)
ll root_mod_prime(ll a, ll p) {
    ll odd = p - 1, twos = 0;
    for (; odd % 2 == 0; odd /= 2) twos++;
    ll other = 2;
    while (jacobi(other, p) != -1) other++;
    ll x = power_mod(a, (odd + 1) / 2, p), left = power_mod(a, odd, p), unit = power_mod(other, odd, p);
    while (left != 1) {
        ll order = 0;
        for (ll t = left; t != 1; t = product_mod(t, t, p)) order++;
        for (ll i = order; i < twos - 1; i++) unit = product_mod(unit, unit, p);
        x = product_mod(x, unit, p), unit = product_mod(unit, unit, p), left = product_mod(left, unit, p);
        twos = order;
    }
    return x;
}

// All x with x^2 = a mod p^e. If p divides a, then e = 1 and p is odd here, or p = 2.
vector<ll> roots_mod_power(ll a, ll p, int e) {
    if (p == 2) {
        vector<ll> roots{0};
        for (ll m = 2; e > 0; e--, m *= 2) {
            vector<ll> more;
            for (ll x : roots)
                for (ll y : {x, x + m / 2})
                    if (((i128)y * y - a) % m == 0) more.push_back(y);
            roots = std::move(more);
        }
        return roots;
    }
    const ll rest = (a % p + p) % p;
    if (rest == 0) return {0};
    if (jacobi(rest, p) != 1) return {};
    ll x = root_mod_prime(rest, p), m = p;
    const ll inverse = inverse_mod(2 * x % p, p);
    for (; e > 1; e--, m *= p) {  // Hensel: one more digit in base p
        const ll wrong = (ll)((((i128)x * x - a) / m) % p);
        x += m * (product_mod(((-wrong % p) + p) % p, inverse, p));
    }
    return {x, m - x};
}

// Does the form of the cycle take the value -C, where C > 0 has these factors? With only_odd, x and y don't have an even
// common factor. The discriminant is D.
bool takes_value(const Cycle &cycle, ll discriminant, ll c, const Factors &factors, bool only_odd, Limits &limits) {
    // f is the largest common factor of x and y
    const auto with_factor = [&](const auto &self, size_t i, ll f) -> bool {
        if (i < factors.size()) {
            const auto [p, e] = factors[i];
            for (int j = 0; 2 * j <= e; j++, f *= p) {
                if (self(self, i + 1, f)) return true;
                if (p == 2 && only_odd) break;
            }
            return false;
        }
        const ll m = c / (f * f);
        vector<ll> all{0};  // the B so far, which count mod "modulus"
        ll modulus = 1;
        const auto combine = [&](const vector<ll> &roots, ll q) {
            limits.tick(100 + 20 * (ll)(all.size() * roots.size()));
            vector<ll> more;
            const ll inverse = inverse_mod(modulus, q);
            for (ll x : all)
                for (ll y : roots) more.push_back(x + modulus * product_mod(((y - x) % q + q) % q, inverse, q));
            all = std::move(more);
            modulus *= q;
        };
        int twos = 0;
        for (ll rest = m; rest % 2 == 0; rest /= 2) twos++;
        for (auto [p, e] : factors) {
            int left = 0;
            for (ll rest = m; p > 2 && rest % p == 0; rest /= p) left++;
            if (left) combine(roots_mod_power(discriminant, p, left), power(p, left));
            if (all.empty()) return false;
        }
        // B counts mod 2m, but the condition is mod 4m
        vector<ll> even = roots_mod_power(discriminant, 2, twos + 2);
        for (ll &x : even) x %= 2LL << twos;
        sort(even.begin(), even.end());
        even.erase(unique(even.begin(), even.end()), even.end());
        combine(even, 2LL << twos);
        limits.tick(300 * (ll)all.size());
        return any_of(all.begin(), all.end(), [&](ll b) {
            return cycle.has({-m, b, (ll)(((i128)b * b - discriminant) / (-4 * (i128)m))});
        });
    };
    return with_factor(with_factor, 0, 1);
}

class SquareSums {
public:
    SquareSums(ll bound, bool of_odd, Limits &limits) : of_odd(of_odd), limits(limits), least_prime((size_t)bound + 2) {
        limits.tick(5 * bound);
        for (ll p = 2; p <= bound + 1; p++)
            if (!least_prime[(size_t)p])
                for (ll m = p; m <= bound + 1; m += p)
                    if (!least_prime[(size_t)m]) least_prime[(size_t)m] = (int)p;
    }

    bool has(ll k) const {
        limits.tick(200);
        if (k == 1) return true;
        ll b = 1;
        for (auto [p, e] : factors_of(k))
            if (e % 2) b *= p;
        const bool by_3 = k % 3 == 0;
        if (by_3 && b % 3) return false;  // 3 z^2 + k^2 - 1 would have to be a square, which is never -1 mod 3
        ll c = by_3 ? 3 * (k * k - 1) : (k * k - 1) / 3;
        Factors factors = merged(factors_of(k - 1), factors_of(k + 1), by_3 ? 1 : -1);
        if (b == 1) return has_square(k, c, factors);

        // X^2 - b Y^2 = -C, where the parity of X is given
        const bool k_even = k % 2 == 0, b_even = b % 2 == 0;
        Form form{1, 0, -b};
        ll discriminant = 4 * b;
        if (!of_odd && !k_even) {  // X and Y are even
            c /= 4;
            for (auto &[p, e] : factors)
                if (p == 2) e -= 2;
        }
        else if (of_odd && !k_even) {  // both are odd
            if (b % 8 != 1) return false;
        }
        else if (of_odd) {  // X is even and Y is odd
            if (b_even) return false;
            form = {4, 0, -b}, discriminant = 16 * b;
        }
        else if (!b_even) form = {1, 0, -4 * b}, discriminant = 16 * b;  // X is odd and Y is even. If b is even, X has to be odd
        for (auto [p, e] : factors)
            if (e % 2 && p > 2 && b % p && jacobi(b % p, p) != 1) return false;  // no solution mod p
        limits.tick(1000);
        return takes_value(Cycle(discriminant, form, limits), discriminant, c, factors, of_odd && !k_even, limits);
    }

private:
    Factors factors_of(ll n) const {
        Factors factors;
        while (n > 1) {
            const ll p = least_prime[(size_t)n];
            int e = 0;
            for (; n % p == 0; n /= p) e++;
            factors.push_back({p, e});
        }
        return factors;
    }

    // the factors of a product, and of 3 with an exponent that can be -1
    static Factors merged(Factors x, const Factors &y, int threes) {
        x.insert(x.end(), y.begin(), y.end());
        x.push_back({3, threes});
        sort(x.begin(), x.end());
        Factors all;
        for (auto [p, e] : x) {
            if (!all.empty() && all.back().first == p) all.back().second += e;
            else all.push_back({p, e});
        }
        all.erase(remove_if(all.begin(), all.end(), [](const auto &factor) { return factor.second == 0; }), all.end());
        return all;
    }

    // for b = 1: C = (Y - X)(Y + X), so 2X is the difference between a divisor and its partner
    bool has_square(ll k, ll c, const Factors &factors) const {
        const ll least = of_odd ? k : k + 1;
        vector<ll> divisors{1};
        for (auto [p, e] : factors)
            for (size_t i = 0, before = divisors.size() * (size_t)e; i < before; i++) divisors.push_back(divisors[i] * p);
        limits.tick(10 * (ll)divisors.size());
        return any_of(divisors.begin(), divisors.end(), [&](ll d) {
            const ll twice = c / d - d;
            return twice >= 2 * least && twice % 2 == 0 && (twice / 2 - least) % 2 == 0;
        });
    }

    bool of_odd;
    Limits &limits;
    vector<int> least_prime;
};

template <bool of_odd>
vector<Num> with_square_sum(ll n, Limits &limits) {
    vector<Num> found;
    for (ll bound = 1024, k = 1;; bound *= 4) {
        const SquareSums sums(bound, of_odd, limits);
        for (; k <= bound; k++) {
            if (!sums.has(k)) continue;
            found.push_back(k);
            if ((ll)found.size() == n) return found;
        }
    }
}

}  // namespace

vector<NativeSequence> square_sums() {
    const string method =
        " adds up to a square if a generalized Pell equation has a solution. It finds out by comparing cycles of reduced "
        "quadratic forms.";
    return {
        // A001032 and A001033: https://oeis.org/A001032, https://oeis.org/A001033
        listed(1032, 1, 30000, with_square_sum<false>, "A run of k squares" + method),
        listed(1033, 1, 30000, with_square_sum<true>, "A run of k odd squares" + method),
    };
}
