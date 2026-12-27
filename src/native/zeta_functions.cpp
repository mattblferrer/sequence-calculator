// The Euler-Maclaurin formula for zeta functions, see zeta_functions.hpp.
//
// With t(k) = k + a and x = t(N), for any whole N >= 0 and M >= 1 (https://dlmf.nist.gov/25.11.E7, and Johansson, "Rigorous
// high-precision computation of the Hurwitz zeta function and its derivatives", 2015):
//   zeta(s, a) = the sum of t(k)^-s for k < N
//                + x^-s (x / (s - 1) + 1/2 + the sum of b(i) s (s + 1) ... (s + 2i - 2) / x^(2i - 1) for i = 1 to M) + rest,
// where b(i) = B(2i) / (2i)!, and the rest is the integral of -b(M, t) (d/dt)^2M t^-s from x on, with |b(M, t)| <= |b(M)|.
//
// To get derivatives in s, s + e takes the place of s everywhere, and only the powers of e up to e^most matter. Such a
// polynomial is a "Jet" here. The m-th derivative is m! times the coefficient of e^m.

#include "native/zeta_functions.hpp"

#include <cmath>
#include <numeric>

#include "native/constants.hpp"
#include "native/native.hpp"
#include "native/tools.hpp"

using Jet = vector<Real>;

Argument::Argument(ll top, ll bottom, const Precision &precision): value(Real(top, precision) / bottom) {
    const ll common = gcd(top, bottom);
    fraction = {top / common, bottom / common};
}

// x as a double, which only has to be close
static double approximately(const Real &x) {
    double value = 0;
    for (int i = (int)x.value.a.size() - 1, power = i - x.precision.limbs; i >= 0 && power > -30; i--, power--)
        value += x.value.a[i] * pow((double)BigInt::BASE, power);
    return x.value.sign < 0 ? -value : value;
}

// a b for a polynomial in e, without the powers that don't matter
static Jet operator*(const Jet &a, const Jet &b) {
    Jet result(a.size(), Real(0, a[0].precision));
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; i + j < a.size(); j++) result[i + j] = result[i + j] + a[i] * b[j];
    return result;
}

namespace {
// 1/n^(s + e) for whole numbers n, with the powers and logarithms of primes calculated only once
class Powers {
public:
    Powers(const Argument &s, int most, ll largest, const Precision &precision)
        : s(s), most(most), factor((size_t)largest + 1), precision(precision), logarithm(precision) {
        for (ll n = 2; n <= largest; n++)
            if (factor[n] == 0)
                for (ll k = n; k <= largest; k += n)
                    if (factor[k] == 0) factor[k] = (int)n;
    }

    // n^-(s + e) = n^-s (1 - e log(n) + e^2 log(n)^2 / 2 - ...)
    Jet operator()(ll n) { return with_logarithm(plain(n), most == 0 ? Real(0, precision) : logarithm(n), most); }

    // The sum of that for n = first, first + step, ..., with this many terms
    Jet sum(ll first, ll step, ll count) {
        Jet total(most + 1, Real(0, precision));
        // The coefficient of e needs the sum of log(n) / n^s. So each prime collects its share, and is multiplied only once.
        map<ll, Real> shares;
        for (ll n = first; count > 0; n += step, count--) {
            const Real power = plain(n);
            total[0] = total[0] + power;
            if (most == 1) {
                for (ll left = n; left > 1; left /= factor[left]) {
                    auto [share, is_new] = shares.try_emplace(factor[left], power);
                    if (!is_new) share->second = share->second + power;
                }
            }
            else if (most > 1) {
                const Jet term = with_logarithm(power, logarithm(n), most);
                for (int i = 1; i <= most; i++) total[i] = total[i] + term[i];
            }
        }
        for (const auto &[p, share] : shares) total[1] = total[1] - share * logarithm(p);
        return total;
    }

    static Jet with_logarithm(const Real &power, const Real &log_n, int most) {
        Jet jet{power};
        for (int i = 1; i <= most; i++) jet.push_back(-(jet.back() * log_n) / i);
        return jet;
    }

private:
    const Argument &s;
    int most;
    vector<int> factor;  // the smallest prime factor of each number
    Precision precision;
    Logarithms logarithm;
    map<ll, Real> known;

    Real plain(ll n) {  // n^-s
        if (n == 1) return {1, precision};
        if (s.fraction && s.fraction->second == 1) return whole_power(n, s.fraction->first);
        if (auto found = known.find(n); found != known.end()) return found->second;
        const ll p = factor[n];
        const Real result = p < n ? plain(p) * plain(n / p) : of_prime(n);
        if (p == n || 2 * n < (ll)factor.size()) known.emplace(n, result);  // the others aren't needed again
        return result;
    }
    Real whole_power(ll n, ll exponent) {
        Limits &limits = *precision.limits;
        if (exponent <= 0) return {big_pow(n, -exponent, limits).shift(precision.limbs), 0, precision};
        BigInt value = BigInt(1).shift(precision.limbs);
        ll divisor = 1;
        for (ll i = 0; i < exponent && !value.is_zero(); i++) {
            if (divisor > 4000000000LL / n) value /= divisor, divisor = 1;
            divisor *= n;
            limits.tick((ll)value.a.size() / 4 + 1);
        }
        value /= divisor;
        return {std::move(value), 2, precision};  // each division makes the error smaller, and then adds less than 1
    }
    Real of_prime(ll p) {
        if (!s.fraction || s.fraction->second > 250) return exp(-(s.value * logarithm(p)));
        // p^(-u/v) = root(p^(v w - u), v) / p^w, which only divides by short numbers
        const auto [u, v] = *s.fraction;
        const ll w = u > 0 ? (u + v - 1) / v : 0;
        Real result = root(Real(big_pow(p, v * w - u, *precision.limits).shift(precision.limbs), 0, precision), v);
        for (ll i = 0; i < w; i++) result = result / p;
        return result;
    }
};
}  // namespace

// t^-(s + e) for a real number t
static Jet power_of_real(const Real &t, const Argument &s, int most) {
    const bool by_root = s.fraction && s.fraction->second <= 250;
    const Real log_t = most > 0 || !by_root ? function_at("log", t) : Real(0, t.precision);
    if (!by_root) return Powers::with_logarithm(exp(-(s.value * log_t)), log_t, most);
    const auto [top, bottom] = *s.fraction;
    const Real part = power(bottom == 1 ? t : root(t, bottom), abs(top));
    return Powers::with_logarithm(top > 0 ? Real(1, t.precision) / part : part, log_t, most);
}

// Bounds, as logarithms with base 2, for (s + e) (s + 1 + e) ... (s + 2 M - 1 + e) / x^2M and for the rest after M parts, in
// every power of e up to e^most
//
// 1 can take the place of any |s + h| below 1, and then all coefficients are positive.
struct Sizes {
    double s, x;
    int most;
    ll parts = 0;                                // M
    double log2_factors = 0, inverses = 0;  // of the product, and the sum of the inverses of its factors

    void add_part() {
        for (int i = 0; i < 2; i++) {
            const double factor = max(1.0, abs(s + 2 * (double)parts + i));
            log2_factors += log2(factor / x), inverses += 1 / factor;
        }
        parts++;
    }
    double log2_product() const {
        double largest = 1;
        for (int i = 1; i <= most; i++) largest = max(largest, pow(inverses, i) / tgamma(i + 1));
        return log2_factors + log2(largest) + 0.01;
    }
    // The integral of |b(M)| (|s| + e) (|s + 1| + e) ... t^(-s - 2M) t^e from x on, where |b(M)| < 4 / (2 pi)^2M
    double log2_rest() const {
        const double c = s + 2 * (double)parts - 1, log_x = log(x);
        if (c < 1) return INFINITY;
        double largest = 0;
        for (int m = 0; m <= most; m++) {
            double sum = 0;
            for (int i = 0; i <= m; i++) {
                double inside = 0;  // the integral of log(t)^r / r! t^(-c - 1), over x^-c, with r = m - i
                for (int l = 0; l <= m - i; l++) inside += pow(log_x, m - i - l) / tgamma(m - i - l + 1) / pow(c, l + 1);
                sum += pow(inverses, i) / tgamma(i + 1) * inside;
            }
            largest = max(largest, sum);
        }
        return 2.01 + log2_factors - 2 * (double)parts * log2(2 * M_PI) - (s - 1) * log2(x) + log2(largest);
    }
};

// b(i) for i = 1 to places.size(), each with at least so many places. They get fewer and fewer.
//
// b(i) = 2 zeta(2i) / (2 pi)^(2i), with alternating signs. For a large i, a few terms of zeta(2i) are enough.
static vector<Real> bernoulli(const vector<ll> &places, const Precision &precision) {
    static const ll FEW = 50;
    auto log10_of_b = [](double i) { return 2 * i * log10(2 * M_PI); };
    size_t exact = 1;  // where those begin that only need a few terms
    while (exact < places.size() && (double)places[exact] + 5 - log10_of_b((double)exact + 1) > (2 * (double)exact + 1) * log10(FEW)) exact++;
    vector<Real> result = bernoulli_over_factorials(exact, precision);
    if (exact == places.size()) return result;

    Limits &limits = *precision.limits;
    const Real circle = function_at("arctan", Real(1, precision)) * 8, square = circle * circle;
    Real inverse = Real(1, precision) / square, power(2, precision);  // 2 / (2 pi)^(2i)
    for (ll left = (ll)exact, factor = 0; left > 0; left /= 2, factor++) {
        if (left % 2) power = power * inverse;
        inverse = inverse * inverse;
    }
    vector<BigInt> terms;  // 1 / k^(2i) for k = 2, 3, ...
    for (ll k = 2; k <= FEW; k++)  // off by less than 2
        terms.push_back(quotient(BigInt(1), big_pow(k, 2 * (ll)exact, limits), precision.limbs, limits));
    int limbs = precision.limbs;
    for (size_t i = exact; i < places.size(); i++) {  // for b(i + 1)
        const Precision needed = Precision::at_least(places[i] + 5, limits);
        const int fewer = max(0, limbs - needed.limbs);
        limbs -= fewer;
        BigInt sum = BigInt(1).shift(limbs);
        for (size_t j = 0; j < terms.size(); j++) {
            const ll k = (ll)j + 2;
            if (fewer > 0) terms[j] = terms[j].shift(-fewer);
            terms[j] /= k * k;
            sum += terms[j];
            limits.tick(2 + 2 * (ll)terms[j].a.size());
        }
        while (!terms.empty() && terms.back().is_zero()) terms.pop_back();
        const Precision now{limbs, &limits};
        power = power.to(now) / square.to(now);
        // Every term is off by less than 3. Those after k = FEW add up to less than FEW^(1 - 2i) / (2i - 1), and with the
        // factor 2 / (2 pi)^2i, that is below 1 / 10^(places + 5).
        const Real b = power * Real(sum, 3 * (double)FEW, now);
        result.push_back({i % 2 ? -b.value : b.value, b.error + 1, now});
    }
    return result;
}

// a b, where b can have fewer places. a has to be small enough for that.
static Real times(const Real &a, const Real &b) {
    const double unit = 1 / pow((double)BigInt::BASE, min(30, b.precision.limbs));
    // |a| b.error, in units of the last place of a
    double size = a.error;
    for (int i = (int)a.value.a.size() - 1; i >= 0; i--) {
        const int power = i - b.precision.limbs;
        if (power > -3) size += (a.value.a[i] + 1) * pow((double)BigInt::BASE, power);
    }
    return {multiply(a.value, b.value, *a.precision.limits).shift(-b.precision.limbs),
            1 + size * b.error * 1.001 + a.error * (b.size() + unit) * 1.001 + 1, a.precision};
}

vector<Real> zeta_derivatives(const Argument &given_s, const vector<Shift> &shifts, int most, const Precision &result) {
    const double about = approximately(given_s.value), result_places = (double)result.places();
    if (abs(about) > 1000 || most > 100) throw EvalError(Failure::Internal, "zeta needs a smaller argument");
    const bool at_1 = given_s.fraction && given_s.fraction->first == given_s.fraction->second;
    const bool fast = given_s.fraction && given_s.fraction->second == 1 && most <= 1;
    const double terms = (fast ? 2 : 1.2) * result_places + 20 + 2 * abs(about);
    // For a = p/q, the sum of 1/(q k + p)^s is multiplied by q^s, which needs that many more places.
    double scale = 0;
    for (const Shift &shift : shifts)
        if (shift.a.fraction) scale = max(scale, max(0.0, about) * log10((double)shift.a.fraction->second));
    if (scale > 150) throw EvalError(Failure::Internal, "zeta needs a smaller argument");
    const Precision precision =
        result.more(15 + (ll)(scale + max(0.0, 1 - about) * log10(terms) + most * log10(log(terms) + 1)));
    const double limit = -(double)precision.places();

    Sizes sizes{about, terms, most};
    vector<ll> places;  // how many each b(i) needs, as it is multiplied by the product
    while (places.empty() || sizes.log2_rest() > limit * log2(10)) {
        places.push_back((ll)(-limit + min(0.0, sizes.log2_product() / log2(10))) + 10);
        sizes.add_part();
        if ((double)sizes.parts > 3 * terms) throw EvalError(Failure::Internal, "zeta needs more terms");
    }
    for (size_t i = places.size() - 1; i > 0; i--) places[i - 1] = max(places[i - 1], places[i]);
    const vector<Real> b = bernoulli(places, precision);

    auto precisely = [&](const Argument &x) {
        return x.fraction ? Argument(x.fraction->first, x.fraction->second, precision) : Argument(x.value.to(precision));
    };
    const Argument s = precisely(given_s);
    const ll count = (ll)terms + 2;
    ll largest = 1;
    for (const Shift &shift : shifts)
        if (shift.a.fraction) largest = max(largest, count * shift.a.fraction->second + shift.a.fraction->first);
    Powers powers(s, most, largest, precision);
    const Real one(1, precision);
    Jet total(most + 1, Real(0, precision));
    for (const Shift &shift : shifts) {
        const Argument a = precisely(shift.a);
        const Real x = a.value + Real(count, precision);
        Jet sum(most + 1, Real(0, precision)), last;
        if (a.fraction) {
            const auto [first, q] = *a.fraction;
            sum = powers.sum(first, q, count);
            last = powers(count * q + first);
            if (q > 1) {  // t = n / q, so t^-(s + e) = n^-(s + e) q^(s + e). q^s comes from q, as 1 / (1/q)^s would lose places.
                const Argument minus_s = s.fraction ? Argument(-s.fraction->first, s.fraction->second, precision) : Argument(-s.value);
                const Jet scale = Powers::with_logarithm(power_of_real(Real(q, precision), minus_s, 0)[0],
                                                         -function_at("log", Real(q, precision)), most);
                sum = sum * scale, last = last * scale;
            }
        }
        else {
            for (ll k = 0; k < count; k++) {
                const Jet term = power_of_real(a.value + Real(k, precision), s, most);
                for (int i = 0; i <= most; i++) sum[i] = sum[i] + term[i];
            }
            last = power_of_real(x, s, most);
        }

        Jet parts(most + 1, Real(0, precision)), factors = parts;
        factors[0] = one;
        auto times_factor = [&](ll h) {  // (s + h + e) / x
            for (int i = most; i >= 0; i--) {
                Real next(0, precision);
                if (s.fraction) next = factors[i] * (s.fraction->first + h * s.fraction->second) / s.fraction->second;
                else next = factors[i] * (s.value + Real(h, precision));
                if (i > 0) next = next + factors[i - 1];
                factors[i] = a.fraction ? next * a.fraction->second / (count * a.fraction->second + a.fraction->first) : next / x;
            }
        };
        for (size_t i = 0; i < b.size(); i++) {
            if (i > 0) times_factor(2 * (ll)i - 1);
            times_factor(2 * (ll)i);
            for (int j = 0; j <= most; j++) parts[j] = parts[j] + times(factors[j], b[i]);
        }
        parts[0] = parts[0] + one / 2;
        if (!at_1) {  // x / (s - 1 + e)
            const Real inverse = one / (s.value - one);
            Real part = x * inverse;
            for (int i = 0; i <= most; i++, part = -(part * inverse)) parts[i] = parts[i] + part;
        }
        const Jet end = parts * last;
        for (int i = 0; i <= most; i++) sum[i] = sum[i] + end[i];
        if (at_1) {  // x^-e / e - 1/e = -log(x) + e log(x)^2 / 2 - ...
            const Real log_x = most > 0 ? -(last[1] / last[0]) : function_at("log", x);
            Real part = -log_x;
            for (int i = 0; i <= most; i++, part = -(part * log_x) / (i + 1)) sum[i] = sum[i] + part;
        }
        for (int i = 0; i <= most; i++) {
            sum[i].error += 1;  // the rest
            total[i] = total[i] + sum[i] * shift.weight;
        }
    }
    vector<Real> values;
    Real factorial(1, precision);
    for (int i = 0; i <= most; i++) {
        if (i > 0) factorial = factorial * i;
        values.push_back((total[i] * factorial).to(result));
    }
    return values;
}

// The Kronecker symbol only depends on k modulo |d|.
Real l_function(ll d, const Argument &s, int m, const Precision &result) {
    const ll q = abs(d);
    if (q < 3 || q > 10000 || (d % 4 != 0 && ((d % 4) + 4) % 4 != 1)) throw EvalError(Failure::Internal, "L needs a discriminant");
    // the sum is about q^s, and is multiplied by q^-s
    const double scale = max(0.0, approximately(s.value)) * log10((double)q);
    if (scale > 150) throw EvalError(Failure::Internal, "L needs a smaller argument");
    const Precision precision = result.more(10 + (ll)(scale + 3 * log10((double)q) + m * log10(log((double)q) + 1)));
    vector<Shift> shifts;
    for (ll k = 1; k < q; k++)
        if (const int sign = kronecker(d, k)) shifts.push_back({Argument(k, q, precision), sign});
    const Argument exact_s = s.fraction ? Argument(s.fraction->first, s.fraction->second, precision) : Argument(s.value.to(precision));
    const vector<Real> derivatives = zeta_derivatives(exact_s, shifts, m, precision);
    // L(s) = q^-s times the sum of (d/k) zeta(s, k/q), and D^m (f g) is the sum of binomial(m, i) D^i f D^(m - i) g
    const Real log_q = function_at("log", Real(q, precision));
    Real sum(0, precision), factor(1, precision);
    ll binomial = 1;
    for (int i = 0; i <= m; i++) {
        sum = sum + factor * derivatives[m - i] * binomial;
        factor = -(factor * log_q);
        binomial = binomial * (m - i) / (i + 1);
    }
    return (sum * exp(-(exact_s.value * log_q))).to(result);
}
