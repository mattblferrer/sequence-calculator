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

// From x^-s and log(x), x^-(s + e) = x^-s (1 - e log(x) + e^2 log(x)^2 / 2 - ...)
static Jet with_logarithm(const Real &power, const Real &log_x, int most) {
    Jet jet{power};
    for (int i = 1; i <= most; i++) jet.push_back(-(jet.back() * log_x) / i);
    return jet;
}

namespace {
// Sums of 1/n^(s + e) over whole numbers n: all n = a (mod q), or all n, times the Kronecker symbol (d/n).
//
// Only the powers of primes are calculated one by one. Every other n is m p for its largest prime p, and the numbers with
// the same m need only one product: 1/m^s times the sum of 1/p^s over those p. Such sums over a range of primes are
// differences of the sums from the start on. m is split up in the same way, one prime after the other, from the smallest on.
// So 3,600 numbers take 503 powers and 203 products.
class PowerSums {
public:
    PowerSums(const Argument &s, int most, const Precision &precision)
        : s(s), most(most), precision(precision), logarithm(precision) {}

    Jet power(ll n) { return power_of(n, plain(n)); }

    // over n = a, a + q, a + 2 q, ..., with this many terms, where a and q are coprime
    Jet progression(ll a, ll q, ll count) {
        if (q > 1000 || a / q > count) {
            Jet total = zero();
            for (ll i = 0; i < count; i++) add(total, power(a + i * q));
            return total;
        }
        modulus = q;
        Jet total = sum(a + (count - 1) * q, a % q, [&](ll p) { return gcd(p, q) == 1 ? 1 : 0; });
        for (ll n = a - q; n > 0; n -= q) {  // these came along
            const Jet unneeded = power(n);
            for (int i = 0; i <= most; i++) total[i] = total[i] - unneeded[i];
        }
        return total;
    }

    // over n <= largest, times (d/n)
    Jet with_symbol(ll largest, ll d) {
        modulus = 1;
        return sum(largest, 0, [&](ll p) { return kronecker(d, p); });
    }

private:
    struct SmallPrime {  // up to the square root of the largest n
        ll p, inverse;   // 1/p modulo q
        Jet power;       // 1/p^(s + e), times (d/p)
        ll divisor;      // p^s, times (d/p), if that is a short number, and otherwise 0. Then "power" is only 1/p^e.
    };
    struct PrimeClass {
        ll largest = 0;       // which primes matter
        vector<ll> primes;
        vector<Jet> sums;     // of the first 1, 2, 3, ... primes
    };

    const Argument &s;
    int most;
    Precision precision;
    Logarithms logarithm;
    ll modulus = 1;
    vector<SmallPrime> small;
    vector<PrimeClass> classes;

    Jet power_of(ll n, const Real &plain_power) {
        return with_logarithm(plain_power, most == 0 ? Real(0, precision) : logarithm(n), most);
    }
    Jet zero() const { return Jet(most + 1, Real(0, precision)); }

    Jet sum(ll largest, ll a, const function<int(ll p)> &weight) {
        const vector<ll> primes = primes_up_to(largest, *precision.limits);
        small.clear();
        classes.assign(modulus, {});
        for (ll p : primes) {
            if (p * p > largest) break;
            if (weight(p) == 0) continue;
            ll inverse = 0;
            while (inverse * p % modulus != 1 % modulus) inverse++;
            small.push_back({p, inverse, {}, 0});
        }
        find_classes(largest, 0, a);
        size_t next = 0;
        for (ll p : primes) {
            const int sign = weight(p);
            if (sign == 0) continue;
            PrimeClass &its_class = classes[p % modulus];
            const bool is_small = next < small.size();  // then p = small[next].p
            if (!is_small && p > its_class.largest) continue;
            Jet power_of_p = power(p);
            if (sign < 0) for (Real &x : power_of_p) x = -x;
            if (is_small) {
                SmallPrime &prime = small[next++];
                if (s.fraction && s.fraction->second == 1 && s.fraction->first > 0 &&
                    (double)s.fraction->first * log10((double)p) < 9.5) {
                    prime.divisor = sign * ::power(p, (int)s.fraction->first);
                    prime.power = power_of(p, Real(1, precision));
                }
                else prime.power = power_of_p;
            }
            if (p > its_class.largest) continue;
            its_class.primes.push_back(p);
            if (!its_class.sums.empty()) add(power_of_p, its_class.sums.back());
            its_class.sums.push_back(std::move(power_of_p));
        }
        Jet total = largest > 1 ? from_primes(largest, 0, a) : zero();
        if (a == 1 % modulus && largest >= 1) total[0] = total[0] + Real(1, precision);
        return total;
    }

    static void add(Jet &a, const Jet &b) {
        for (size_t i = 0; i < a.size(); i++) a[i] = a[i] + b[i];
    }

    // The numbers n <= largest with n = a (mod q), and with no prime before small[first], are the primes among them, and p m
    // for a small prime p and such an m, which has no prime before p.
    void find_classes(ll largest, size_t first, ll a) {
        precision.limits->tick();
        classes[a].largest = max(classes[a].largest, largest);
        for (size_t i = first; i < small.size() && small[i].p * small[i].p <= largest; i++)
            find_classes(largest / small[i].p, i, a * small[i].inverse % modulus);
    }

    Jet from_primes(ll largest, size_t first, ll a) {  // the sum over those numbers, without 1
        const PrimeClass &its_class = classes[a];
        auto count = [&](ll x) {  // of the primes up to x
            return upper_bound(its_class.primes.begin(), its_class.primes.end(), x) - its_class.primes.begin();
        };
        const auto end = count(largest), start = first > 0 ? count(small[first].p - 1) : 0;
        Jet total = end > start ? its_class.sums[end - 1] : zero();
        if (start > 0 && end > start)
            for (int i = 0; i <= most; i++) total[i] = total[i] - its_class.sums[start - 1][i];
        for (size_t i = first; i < small.size() && small[i].p * small[i].p <= largest; i++) {
            Jet rest = from_primes(largest / small[i].p, i, a * small[i].inverse % modulus);
            // Mostly because there are no numbers. With signs, rest[0] alone can also be 0 because 1 - 1 = 0.
            if (all_of(rest.begin(), rest.end(), [](const Real &x) { return x.error == 0 && x.value.is_zero(); })) continue;
            if (small[i].divisor)
                for (Real &x : rest) x = x / small[i].divisor;
            add(total, small[i].power * rest);
        }
        return total;
    }

    Real plain(ll n) {  // n^-s
        if (n == 1) return {1, precision};
        if (!s.fraction || s.fraction->second > 250) return exp(-(s.value * logarithm(n)));
        const auto [u, v] = *s.fraction;
        if (v == 1) return whole_power(n, u);
        // n^(-u/v) = root(n^(v w - u), v) / n^w, which only divides by short numbers
        const ll w = u > 0 ? (u + v - 1) / v : 0;
        Real result = root(Real(big_pow(n, v * w - u, *precision.limits).shift(precision.limbs), 0, precision), v);
        for (ll i = 0; i < w; i++) result = result / n;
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
};
}  // namespace

// t^-(s + e) for a real number t
static Jet power_of_real(const Real &t, const Argument &s, int most) {
    const bool by_root = s.fraction && s.fraction->second <= 250;
    const Real log_t = most > 0 || !by_root ? function_at("log", t) : Real(0, t.precision);
    if (!by_root) return with_logarithm(exp(-(s.value * log_t)), log_t, most);
    const auto [top, bottom] = *s.fraction;
    const Real part = power(bottom == 1 ? t : root(t, bottom), abs(top));
    return with_logarithm(top > 0 ? Real(1, t.precision) / part : part, log_t, most);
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
    const Real circle(pi_digits(precision.places(), limits) * 2, 200, precision);
    const Real inverse = Real(1, precision) / (circle * circle);
    Real power = ::power(inverse, (ll)exact) * 2;  // 2 / (2 pi)^(2i)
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
        power = power.to(now) * inverse.to(now);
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

// If d isn't 0, the shifts are k / |d| for 0 < k < |d|, with the weights (d/k).
static vector<Real> derivatives(const Argument &given_s, const vector<Shift> &shifts, ll d, int most, const Precision &result) {
    const double about = approximately(given_s.value), result_places = (double)result.places();
    if (abs(about) > 1000 || most > 100) throw EvalError(Failure::Internal, "zeta needs a smaller argument");
    const bool at_1 = given_s.fraction && given_s.fraction->first == given_s.fraction->second;
    // More terms of the sum need fewer Bernoulli numbers. Measured: powers of primes are fast for whole s, so then more terms
    // are better. With fewer than 0.8 for each place, the products below would get larger again at the end, and their errors too.
    const bool whole_s = given_s.fraction && given_s.fraction->second == 1;
    const double terms = (whole_s ? (most == 0 ? 1.6 : 1) : 0.8) * result_places + 20 + 2 * abs(about);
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
    PowerSums powers(s, most, precision);
    const Real one(1, precision);
    Jet total(most + 1, Real(0, precision));
    auto from_whole = [&](Jet &power, ll q) {  // from n^-(s + e) to (n / q)^-(s + e)
        if (q == 1) return;
        // q^s comes from q, as 1 / (1/q)^s would lose places
        const Argument minus_s = s.fraction ? Argument(-s.fraction->first, s.fraction->second, precision) : Argument(-s.value);
        const Real log_q = most > 0 ? function_at("log", Real(q, precision)) : Real(0, precision);
        power = power * with_logarithm(power_of_real(Real(q, precision), minus_s, 0)[0], -log_q, most);
    };
    if (d) {
        total = powers.with_symbol(count * abs(d), d);
        from_whole(total, abs(d));
    }
    for (const Shift &shift : shifts) {
        const Argument a = precisely(shift.a);
        const Real x = a.value + Real(count, precision);
        Jet sum(most + 1, Real(0, precision)), last;
        if (a.fraction) {
            const auto [first, q] = *a.fraction;
            if (!d) {
                sum = powers.progression(first, q, count);
                from_whole(sum, q);
            }
            last = powers.power(count * q + first);
            from_whole(last, q);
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

vector<Real> zeta_derivatives(const Argument &s, const vector<Shift> &shifts, int most, const Precision &precision) {
    return derivatives(s, shifts, 0, most, precision);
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
    const vector<Real> values = derivatives(exact_s, shifts, d, m, precision);
    // L(s) = q^-s times the sum of (d/k) zeta(s, k/q), and D^m (f g) is the sum of binomial(m, i) D^i f D^(m - i) g
    const Real log_q = function_at("log", Real(q, precision));
    Real sum(0, precision), factor(1, precision);
    ll binomial = 1;
    for (int i = 0; i <= m; i++) {
        sum = sum + factor * values[m - i] * binomial;
        factor = -(factor * log_q);
        binomial = binomial * (m - i) / (i + 1);
    }
    return (sum * exp(-(exact_s.value * log_q))).to(result);
}
