// The constants and functions that an expression can use, see constants.hpp.

#include "native/constants.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <regex>
#include <set>

#include "native/expansion.hpp"
#include "native/growth.hpp"
#include "native/prime_sums.hpp"
#include "native/terms.hpp"
#include "native/tools.hpp"
#include "native/zeta_functions.hpp"

static BigInt power_of_10(ll exponent, Limits &limits) {
    limits.check_time();
    return BigInt((ll)pow(10, (double)(exponent % 9))).shift((int)(exponent / 9));
}

// A sum of fractions, for the terms from..to-1 of a series: t / q is the sum, and p / q the factor for what comes after
// it.
struct Part {
    BigInt p, q, t;
};

static Part join(const Part &left, const Part &right, Limits &limits) {
    return {multiply(left.p, right.p, limits), multiply(left.q, right.q, limits),
            multiply(left.t, right.q, limits) + multiply(left.p, right.t, limits)};
}

// The parts "from" to "to" - 1 joined, in halves of similar size
static Part join_all(ll from, ll to, const function<Part(ll k)> &part, Limits &limits) {
    if (to - from == 1) return part(from);
    const ll middle = (from + to) / 2;
    return join(join_all(from, middle, part, limits), join_all(middle, to, part, limits), limits);
}

static BigInt product(initializer_list<ll> factors) {
    BigInt result = 1;
    for (ll factor : factors) result *= factor;
    return result;
}

// A000796, pi: https://oeis.org/A000796
// The Chudnovsky brothers: 426880 sqrt(10005) / pi is the sum over k of
// (-1)^k (6k)! (13591409 + 545140134 k) / ((3k)! k!^3 640320^(3k)), with over 14 digits from each term.
static BigInt pi(ll places, Limits &limits) {
    auto part = [](ll k) -> Part {
        BigInt p = 1, q = 1;
        if (k > 0) {
            p = product({-(6 * k - 5), 2 * k - 1, 6 * k - 1});
            q = product({k, k, k, 10939058860032000});  // 640320^3 / 24
        }
        return {p, q, p * BigInt(13591409 + 545140134 * k)};
    };
    Part sum = join_all(0, places / 14 + 2, part, limits);
    BigInt root = big_root(power_of_10(2 * places, limits) * 10005, 2, limits);
    return multiply(sum.q * 426880, root, limits) / sum.t;
}

// A001113, e, the sum of 1 / k!: https://oeis.org/A001113
static BigInt euler_number(ll places, Limits &limits) {
    ll terms = 10;
    // until terms! > 10^places
    while ((double)terms * log10((double)terms / exp(1.0)) < (double)places + 1) terms += terms / 100 + 1;
    Part sum = join_all(0, terms, [](ll k) -> Part { return {1, max(k, 1LL), 1}; }, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / sum.q;
}

// A002117, zeta(3): https://oeis.org/A002117
// Amdeberhan and Zeilberger, "Hypergeometric series acceleration via the WZ method", 1997: 64 zeta(3) is the sum over k of
// (-1)^k k!^10 (205 k^2 + 250 k + 77) / (2k + 1)!^5, with 3 digits from each term.
static BigInt zeta_3(ll places, Limits &limits) {
    auto part = [](ll k) -> Part {
        BigInt p = 1, q = 1;
        if (k > 0) {
            const ll odd = 2 * k + 1;
            p = product({-k, k, k, k, k});
            q = product({32, odd, odd, odd, odd, odd});
        }
        return {p, q, p * (205 * k * k + 250 * k + 77)};
    };
    Part sum = join_all(0, places / 3 + 5, part, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / (sum.q * 64);
}

// A006752, Catalan's constant, 1 - 1/3^2 + 1/5^2 - ...: https://oeis.org/A006752
// "Formula", from Lupas, 2000: 64 times it is the sum over k >= 1 of
// (-1)^(k - 1) 256^k (40 k^2 - 24 k + 3) / (k^3 (2k - 1) binomial(2k, k) binomial(4k, 2k)^2). Each term is about 1/4 of the
// one before.
static BigInt catalan_constant(ll places, Limits &limits) {
    auto part = [](ll k) -> Part {
        const ll a = 4 * k - 1, b = 4 * k - 3;
        BigInt p = k == 1 ? BigInt(32) : product({-32, k - 1, k - 1, k - 1, 2 * k - 3});
        return {p, product({a, a, b, b}), p * (40 * k * k - 24 * k + 3)};
    };
    Part sum = join_all(1, (ll)((double)places / log10(4.0)) + 10, part, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / (sum.q * 64);
}

// ---- logarithms ----

// artanh(1 / m) = 1/m + 1/(3 m^3) + 1/(5 m^5) + ...
static BigInt artanh_of_inverse(ll m, ll places, Limits &limits) {
    auto part = [m](ll k) -> Part {
        if (k == 0) return {1, 1, 1};
        return {2 * k - 1, product({2 * k + 1, m, m}), 2 * k - 1};
    };
    Part sum = join_all(0, (ll)((double)places / (2 * log10((double)m))) + 2, part, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / (sum.q * m);
}

// A002162, log(2): https://oeis.org/A002162
// 18 artanh(1/26) - 2 artanh(1/4801) + 8 artanh(1/8749). As 2 artanh(1/m) = log((m + 1) / (m - 1)), these are the logarithms
// of (27/25)^9, 4800/4802 and (8750/8748)^4, and their product is 2.
static BigInt log_2(ll places, Limits &limits) {
    BigInt sum = artanh_of_inverse(26, places + 5, limits) * 18 - artanh_of_inverse(4801, places + 5, limits) * 2 +
                 artanh_of_inverse(8749, places + 5, limits) * 8;
    return sum / 100000;
}

// A001620, Euler's constant: https://oeis.org/A001620
// Brent and McMillan, "Some new algorithms for high-precision computation of Euler's constant", 1980, algorithm B1: with
// b(k) = (m^k / k!)^2 and H(k) = 1 + 1/2 + ... + 1/k, it is (the sum of b(k) H(k)) / (the sum of b(k)) - log(m), off by less
// than 4 e^(-4m). The terms from 3.5911 m on don't matter. Here m is a power of 2.
struct EulerPart {
    Part b;             // b(k) / b(from - 1) summed up
    BigInt top, bottom;  // 1 / from + ... + 1 / (to - 1)
    BigInt weighted;     // divided by b.q and bottom: the same sum as in b, each times 1 / from + ... + 1 / k
};

static EulerPart euler_part(ll from, ll to, const BigInt &m_squared, Limits &limits) {
    if (to - from == 1) return {{m_squared, product({from, from}), m_squared}, 1, from, m_squared};
    const ll middle = (from + to) / 2;
    EulerPart x = euler_part(from, middle, m_squared, limits), y = euler_part(middle, to, m_squared, limits);
    BigInt weighted = multiply(multiply(x.weighted, y.b.q, limits), y.bottom, limits) +
                      multiply(x.b.p, multiply(multiply(x.top, y.b.t, limits), y.bottom, limits) +
                                          multiply(x.bottom, y.weighted, limits), limits);
    return {join(x.b, y.b, limits),
            multiply(x.top, y.bottom, limits) + multiply(y.top, x.bottom, limits),
            multiply(x.bottom, y.bottom, limits), weighted};
}

static BigInt euler_constant(ll places, Limits &limits) {
    int log_m = 3;
    while (4 * (double)(1LL << log_m) < (double)(places + 2) * log(10.0)) log_m++;
    const ll m = 1LL << log_m;
    EulerPart sum = euler_part(1, (ll)(3.5912 * (double)m) + 10, BigInt(m) * BigInt(m), limits);
    BigInt below = multiply(sum.bottom, sum.b.q + sum.b.t, limits);  // + q for b(0) = 1
    return multiply(power_of_10(places, limits), sum.weighted, limits) / below - log_2(places + 5, limits) * log_m / 100000;
}

// Divides by m and then by m again, for m below 9 * 10^9. Doing both in one pass is almost twice as fast, because the
// processor can start the second division while the first one goes on with the next limb.
static void divide_twice(BigInt &value, ll m) {
    ll rest1 = 0, rest2 = 0;
    for (size_t i = value.a.size(); i-- > 0;) {
        const ll x = rest1 * BigInt::BASE + value.a[i], once = x / m;
        rest1 = x - once * m;
        const ll y = rest2 * BigInt::BASE + once, twice = y / m;
        rest2 = y - twice * m;
        value.a[i] = (int)twice;
    }
    value.trim();
}

// The sum of (-1)^(k + 1) log(k) / k^2 over k >= 1.
//
// Cohen, Rodriguez Villegas and Zagier, "Convergence acceleration of alternating series", 2000, algorithm 1: N terms with
// certain weights are off by about 5.8^(-N). It works for terms that are the moments of a density on [0, 1], and that is
// true here, as log(k) / k^2 is the integral of e^(-k t) t (1 - gamma - log(t)).
//
// Only the logarithms of primes are needed, each with a weight. For p > 2, log(p) is half the logarithms of p - 1 and p + 1
// plus artanh(1 / (2 p^2 - 1)), because p^2 / ((p - 1) (p + 1)) = (m + 1) / (m - 1) for m = 2 p^2 - 1. So from the largest
// prime down, each one gives its weight to smaller ones, and only log(2) is left.
static BigInt alternating_log_sum(ll places, Limits &limits) {
    const ll guard = 20, terms = (ll)((double)(places + guard) / log10(3 + sqrt(8.0))) + 5;
    // d = ((3 + sqrt(8))^N + (3 - sqrt(8))^N) / 2, from the recurrence d(N + 1) = 6 d(N) - d(N - 1)
    BigInt d = 1, next = 3;
    for (ll i = 0; i < terms; i++) {
        BigInt after = next * 6 - d;
        d = std::move(next);
        next = std::move(after);
        limits.tick(4 * (1 + (ll)d.a.size()));
    }
    vector<ll> factor(terms + 2);  // a prime factor of each number
    for (ll p : primes_up_to(terms + 1, limits))
        for (ll k = p; k <= terms + 1; k += p) factor[k] = p;

    // weight[p] is that of log(p), times d and 10^guard
    vector<BigInt> weight(terms + 2);
    auto add_log = [&](ll k, const BigInt &w) {
        for (; k > 1; k /= factor[k]) weight[factor[k]] += w;
    };
    const BigInt scale = power_of_10(guard, limits);
    BigInt b = -1, c = -d;
    for (ll k = 0; k < terms; k++) {
        c = b - c;
        add_log(k + 1, multiply(c, scale, limits) / ((k + 1) * (k + 1)));
        b = b * (2 * (k + terms)) * (k - terms) / ((2 * k + 1) * (k + 1));
        limits.tick(20 * (1 + (ll)d.a.size()));
    }

    // The sum over p of weight[p] artanh(1 / m) goes by the powers of 1 / m. So the division by 1, 3, 5, ... is only needed
    // once for each.
    vector<pair<BigInt, ll>> powers;  // weight[p] / m^(2 i + 1), and m
    for (ll p = terms + 1; p > 2; p--) {
        if (factor[p] != p || weight[p].is_zero()) continue;
        const ll m = 2 * p * p - 1;
        BigInt half = weight[p] / 2;
        add_log(p - 1, half);
        add_log(p + 1, half);
        powers.push_back({weight[p] / m, m});
    }
    BigInt sum;
    for (ll i = 0; !powers.empty(); i++) {
        SumOfProducts part;
        for (auto &[power, m] : powers) {
            part.add(power, 1, limits);
            divide_twice(power, m);
            limits.tick(8 * (1 + (ll)power.a.size()));
        }
        sum += part.value() / (2 * i + 1);
        erase_if(powers, [](const auto &entry) { return entry.first.is_zero(); });
    }
    // now everything is divided by d, and the scale goes from 10^guard to 10^places
    BigInt logs = multiply(weight[2], log_2(places, limits), limits) + multiply(sum, power_of_10(places, limits), limits);
    return logs / multiply(d, scale, limits);
}

// for reals.cpp
BigInt pi_digits(ll places, Limits &limits) { return pi(places, limits); }
BigInt log_2_digits(ll places, Limits &limits) { return log_2(places, limits); }
BigInt euler_constant_digits(ll places, Limits &limits) { return euler_constant(places, limits); }

// The algorithms above give 10^places times a constant, off by less than 100.
static Real from(BigInt (*constant)(ll places, Limits &limits), const Precision &precision) {
    return {constant(precision.places(), *precision.limits), 100, precision};
}

// ---- logarithms of real numbers ----

// log(10) = 46 artanh(1/31) + 34 artanh(1/49) + 20 artanh(1/161). As in log_2, these are the logarithms of (32/30)^23,
// (50/48)^17 and (162/160)^10, and their product is 10.
static BigInt log_10(ll places, Limits &limits) {
    return artanh_of_inverse(31, places, limits) * 46 + artanh_of_inverse(49, places, limits) * 34 +
           artanh_of_inverse(161, places, limits) * 20;
}

Real Logarithms::operator()(ll n) {
    if (n == 10) return {log_10(precision.places(), *precision.limits), 200, precision};
    Real sum(0, precision);
    for (auto [p, exponent] : factorize(n, *precision.limits)) sum = sum + of_prime(p) * exponent;
    return sum;
}

static const ll LARGEST_MULTIPLE = 67000;  // 2 n^2 is a short number up to here

static vector<int> largest_primes() {  // in each number up to one more than that
    vector<int> primes(LARGEST_MULTIPLE + 2, 1);
    for (int p = 2; p < (int)primes.size(); p++)
        if (primes[p] == 1)
            for (int n = p; n < (int)primes.size(); n += p) primes[n] = p;
    return primes;
}

// k p with the largest k for which k, k p - 1 and k p + 1 only have primes below p, or p itself
static ll best_multiple(ll p) {
    static const vector<int> largest_prime = largest_primes();
    for (ll k = LARGEST_MULTIPLE / p; k > 1; k--)
        if (largest_prime[k] < p && largest_prime[k * p - 1] < p && largest_prime[k * p + 1] < p) return k * p;
    return p;
}

// artanh(1 / m) = (1 + (1/3 + (1/5 + ...) / m^2) / m^2) / m, off by less than 3. The shorter the parts, the fewer places they
// need. For few places, this is faster than artanh_of_inverse.
BigInt Logarithms::small_artanh(ll m) {
    const double limbs_each = 2 * log10((double)m) / BigInt::BASE_DIGITS;  // that dividing by m^2 takes away
    const ll terms = (ll)((double)(precision.limbs + 1) / limbs_each) + 1;
    while ((ll)odd_inverses.size() <= terms)
        odd_inverses.push_back(BigInt(1).shift(precision.limbs) / (2 * (ll)odd_inverses.size() + 1));
    BigInt sum;
    int fewer = precision.limbs;  // the places that sum doesn't have
    for (ll k = terms; k > 0; k--) {
        const int now = min(fewer, max(0, (int)((double)k * limbs_each) - 1));
        sum = sum.shift(fewer - now);
        fewer = now;
        sum += fewer ? odd_inverses[k].shift(-fewer) : odd_inverses[k];
        divide_twice(sum, m);
        precision.limits->tick(3 * (1 + (ll)sum.a.size()));
    }
    return (sum.shift(fewer) + odd_inverses[0]) / m;
}

Real Logarithms::of_prime(ll p) {
    if (auto found = known.find(p); found != known.end()) return found->second;
    Real result(0, precision);
    if (p == 2) result = from(log_2, precision);
    else {
        // (k p)^2 / ((k p - 1) (k p + 1)) = (m + 1) / (m - 1) for m = 2 (k p)^2 - 1
        const ll n = best_multiple(p), m = 2 * n * n - 1;
        // off by less than 1 because the series ends, and by less than 1 from rounding
        const BigInt rest = n > 300 && n <= LARGEST_MULTIPLE && precision.limbs < 300
                                ? small_artanh(m) : artanh_of_inverse(m, precision.places(), *precision.limits);
        result = ((*this)(n - 1) + (*this)(n + 1)) / 2 + Real(rest, 3, precision);
        if (n > p) result = result - (*this)(n / p);
    }
    known.emplace(p, result);
    return result;
}

// The arithmetic-geometric mean of 1 and k, for k = small / BASE^limbs between 10^-1000000 and 1, with two limbs more than
// the precision has.
//
// It only grows by the factor c if both numbers do. So what counts is how large the rounding errors are compared to the
// numbers. "limbs" always leaves b with at least two limbs more than the precision, so each step adds less than 10 parts in
// BASE^(precision.limbs + 1). There are fewer than 50 steps, and the mean is below 1.
static Real mean_of_1_and(const BigInt &small, int limbs, const Precision &precision) {
    BigInt a = BigInt(1).shift(limbs), b = small;
    while (true) {
        // b gets larger quickly, so fewer places are needed
        const int zeros = max(0, limbs - (int)b.a.size()), spare = limbs - zeros - precision.limbs - 2;
        if (spare > 0) {
            a = a.shift(-spare);
            b = b.shift(-spare);
            limbs -= spare;
        }
        BigInt middle = (a + b) / 2;
        // The mean is at most (a - b)^2 / (8 b) below that. If they agree in half of the limbs and one more, that is nothing.
        if ((int)(a - b).a.size() < limbs / 2) return {middle, 500e9, {limbs, precision.limits}};
        // a can be as small as 10^-6, so the product gets one limb more
        Real product = Real(a, 0, {limbs, precision.limits}).to({limbs + 1, precision.limits}) *
                       Real(b, 0, {limbs, precision.limits}).to({limbs + 1, precision.limits});
        product.error = 0;  // already part of the 10 above
        b = root(product, 2).value.shift(-1);
        a = std::move(middle);
    }
}

// Brent, "Fast multiple-precision evaluation of elementary functions", 1976: pi / (2 AGM(1, k)) is log(4 / k) plus about
// (k^2 / 4) (log(4 / k) - 1), so for 0 < k < 1 it is off by less than k^2 log(4 / k). Here k = 4 / (x BASE^m), with m so
// large that this doesn't matter.
static Real log(const Real &x) {
    const Precision &precision = x.precision;
    if (optional<ll> n = x.whole(); n && *n > 0 && *n <= 1000) return Logarithms(precision)(*n);
    if (x.value.sign < 0) throw EvalError(Failure::Internal, "the logarithm of a negative number");
    const double least = x.least_size();
    if (!(least > 0)) return {BigInt(), INFINITY, precision};

    const int above = (int)x.value.a.size() - precision.limbs;  // x is between BASE^(above - 1) and BASE^above
    const int m = (int)(precision.places() / 2 + 7) / BigInt::BASE_DIGITS + 2 - above;
    const int limbs = precision.limbs + 3 + m + above;  // k is at least 4 / BASE^(m + above)
    const BigInt k = BigInt(4).shift(limbs + precision.limbs - m) / x.value;
    const Real mean = mean_of_1_and(k, limbs, precision);
    const Real result = from(pi, mean.precision) / (mean * 2) - Logarithms(mean.precision)(10) * (m * BigInt::BASE_DIGITS);
    const Real rounded = result.to(precision);
    return {rounded.value, rounded.error + x.error / least * 1.001 + 1, precision};
}

// ---- constants from several others ----

// A074962, the Glaisher-Kinkelin constant A: https://oeis.org/A074962
// "Comments": log(A) = (log(2 pi) + gamma) / 12 - zeta'(2) / (2 pi^2). With s = 1 - 1/2^2 + 1/3^2 - ..., where
// 1/k^2 becomes log(k) / k^2 in the sum S above, zeta'(2) = -2 S - zeta(2) log(2). So A^12 = 4 pi e^(gamma + 12 S / pi^2).
static Real glaisher(const Precision &precision) {
    const Real circle = from(pi, precision);
    const Real exponent = from(euler_constant, precision) + from(alternating_log_sum, precision) * 12 / (circle * circle);
    return root(root(root(circle * 4 * exp(exponent), 2), 2), 3);
}

// A003957, the only x with cos(x) = x: https://oeis.org/A003957
// Newton's method. Each step doubles the number of right digits, so it starts with half of the places.
//
// With f(x) = cos(x) - x, the slope of -f is 1 + sin(x), which is at least 1 near there. So x is off by at most f = f(x).
// One step then leaves an error below f^2 / 2, and below 2 f^2 for using sqrt(1 - x^2) instead of sin(x).
static Real dottie(const Precision &precision) {
    Real x = precision.limbs <= 2 ? Real(739085133, precision).shifted(-1)
                                  : dottie({precision.limbs / 2 + 1, precision.limits}).to(precision);
    const Real one(1, precision);
    while (true) {
        x.error = 0;  // any x near the solution is fine to start from
        const Real f = cos(x) - x;
        x = x + f / (one + root(one - x * x, 2));
        // Is f^2 below 1 / 10^places?
        if (2 * (int)f.value.a.size() <= precision.limbs) return {x.value, x.error + 3, precision};
    }
}

// The tangent numbers T(n) = 1, 2, 16, 272, ... (A000182) for n = 1 to count, after a 0. Brent and Harvey, "Fast computation
// of Bernoulli, tangent and secant numbers", 2011, algorithm "TangentNumbers"
static vector<BigInt> tangent_numbers(ll count, Limits &limits) {
    vector<BigInt> tangent(count + 1);
    tangent[1] = 1;
    for (ll n = 2; n <= count; n++) tangent[n] = tangent[n - 1] * (n - 1);
    for (ll k = 2; k <= count; k++)
        for (ll n = k; n <= count; n++) {
            limits.tick(1 + (ll)tangent[n].a.size());
            tangent[n] = tangent[n] * (n - k + 2) + tangent[n - 1] * (n - k);
        }
    return tangent;
}

// zeta(2), zeta(4), ..., zeta(2 count). With these,
// zeta(2n) (1 - 4^-n) = T(n) (pi / 2)^(2n) / (2 (2n - 1)!).
static vector<Real> even_zeta_values(ll count, const Precision &precision) {
    const vector<BigInt> tangent = tangent_numbers(count, *precision.limits);
    const Real circle = from(pi, precision), step = circle * circle / 4;
    Real factor = step;  // (pi / 2)^(2n) / (2n - 1)!, times BASE^limbs, so that it stays above 1
    int limbs = 0;
    vector<Real> values;
    BigInt power = 1;  // 4^n
    for (ll n = 1; n <= count; n++) {
        if (n > 1) factor = factor * step / ((2 * n - 2) * (2 * n - 1));
        for (; (int)factor.value.a.size() <= precision.limbs; limbs++) factor = factor.shifted(1);
        power *= 4;
        const Real odd = Real(tangent[n].shift(precision.limbs - limbs), 1, precision) * factor / 2;
        values.push_back(odd + Real(odd.value / (power - BigInt(1)), odd.error + 1, precision));
    }
    return values;
}

// |B(2i)| = 2i T(i) / (4^i (4^i - 1)), and its denominator is the product of the primes p for which p - 1 divides 2i (von
// Staudt and Clausen). So with the numerator, B(2i) / (2i)! only needs one product, and divisions by short numbers.
vector<Real> bernoulli_over_factorials(size_t count, const Precision &precision) {
    Limits &limits = *precision.limits;
    const ll last = (ll)max(count, (size_t)1);
    vector<vector<ll>> denominators(last + 1, {1});  // short numbers with that product
    for (ll p : primes_up_to(2 * last + 1, limits))
        for (ll i = max(1LL, (p - 1) / 2); i <= last; i += max(1LL, (p - 1) / 2)) {
            ll &factor = denominators[i].back();
            if (factor * p < 4000000000LL) factor *= p;
            else denominators[i].push_back(p);
        }
    vector<BigInt> numerators = tangent_numbers(last, limits);
    size_t longest = 0;
    BigInt power = 1;  // 4^i
    for (ll i = 1; i <= last; i++) {
        power *= 4;
        BigInt &top = numerators[i];
        top *= 2 * i;
        for (ll factor : denominators[i]) top *= factor;
        const BigInt below = multiply(power, power - BigInt(1), limits);
        tick_division(top, below, limits);
        top /= below;
        longest = max(longest, top.a.size());
    }

    vector<Real> result;
    const int limbs = precision.limbs + (int)longest + 1;
    BigInt inverse = BigInt(1).shift(limbs);  // 1 / (2i)!, off by less than 2, which the numerator makes less than 1 / BASE
    for (ll i = 1; i <= last; i++) {
        inverse /= 2 * i * (2 * i - 1);
        const int unused = (int)(longest - numerators[i].a.size());
        BigInt value = multiply(inverse.shift(-unused), numerators[i], limits).shift(unused - (int)longest - 1);
        for (ll factor : denominators[i]) value /= factor;
        result.push_back({i % 2 ? value : -value, 3, precision});
    }
    return result;
}

// A002210, Khinchin's constant K: https://oeis.org/A002210
// Bailey, Borwein and Crandall, "On the Khintchine constant", 1997: for any N, log(2) log(K) is the sum of
// -log(1 - 1/k) log(1 + 1/k) for k = 2 to N, and of z(n) / n * (1 - 1/2 + 1/3 - ... + 1/(2n - 1)) for n >= 1, where z(n) is
// zeta(2n) without its first N terms, so about N^(1 - 2n) / (2n).
static Real khinchin(const Precision &result_precision) {
    const Precision precision = result_precision.more(30);
    const ll largest = precision.places() / 25 + 10;  // N. It only matters for the speed
    const ll count = (ll)((double)(precision.places() + 10) / (2 * log10((double)largest + 1))) + 2;
    Logarithms logarithm(precision);
    Real total(0, precision);
    for (ll k = 2; k <= largest; k++)
        total = total + (logarithm(k) - logarithm(k - 1)) * (logarithm(k + 1) - logarithm(k));

    vector<Real> z = even_zeta_values(count, precision);
    vector<BigInt> powers(largest + 1, BigInt(1).shift(precision.limbs));  // 1 / k^(2n), each off by less than 2
    for (ll n = 1; n <= count; n++) {
        Real &rest = z[n - 1];
        for (ll k = 1; k <= largest; k++) {
            if (powers[k].is_zero()) break;
            if (k > 1) divide_twice(powers[k], k);
            precision.limits->tick(8 * (1 + (ll)powers[k].a.size()));
            rest.value -= powers[k];
        }
        rest.error += 2 * (double)largest;
    }
    // From the last term on, "sum" is z(n) / n + z(n + 1) / (n + 1) + ... Each 1/(2n - 1) and 1/(2n - 2) is then only
    // needed once.
    Real sum(0, precision);
    for (ll n = count; n >= 1; n--) {
        sum = sum + z[n - 1] / n;
        total = n == 1 ? total + sum : total - sum / ((2 * n - 1) * (2 * n - 2));
    }
    total.error += 1;  // the terms after "count"
    return exp(total / logarithm(2)).to(result_precision);
}

// ---- angles ----

static Real sin(const Real &x) { return cos(from(pi, x.precision) / 2 - x); }

// With t = arctan(x) and any y near it, sin(t - y) = sin(t) cos(y) - cos(t) sin(y) = d. As arcsin(d) is d, off by less than
// |d|^3 for |d| < 1/2, so is y + d. So each step has three times as many right digits, and it starts with a third of them.
static Real arctan(const Real &x) {
    const Precision &precision = x.precision;
    if (x.least_size() > 1000) {  // arctan(x) + arctan(1/x) is pi / 2, or -pi / 2 for x < 0
        const Real right_angle = from(pi, precision) / 2;
        return (x.value.sign < 0 ? -right_angle : right_angle) - arctan(Real(1, precision) / x);
    }
    if (!(x.size() < 1e15)) return {BigInt(), INFINITY, precision};
    Real y(0, precision);
    if (precision.limbs <= 2) {
        const double start = atan((x.value.sign < 0 ? -1 : 1) * max(0.0, x.size()));
        y = Real((ll)(1e9 * start), precision).shifted(-1);
    }
    else y = arctan(x.to({precision.limbs / 3 + 1, precision.limits})).to(precision);
    const Real one(1, precision), exact(x.value, 0, precision), cos_t = one / root(one + exact * exact, 2);
    while (true) {
        y.error = 0;  // any y near the result is fine to start from
        const Real d = cos_t * (exact * cos(y) - sin(y));
        y = y + d;
        // Is |d|^3 below 1 / 10^places? The slope of arctan is at most 1.
        if (3 * (int)d.value.a.size() <= 2 * precision.limbs) return {y.value, y.error + 1 + x.error, precision};
    }
}

static Real arcsin(const Real &x) { return arctan(x / root(Real(1, x.precision) - x * x, 2)); }

static Real sinh(const Real &x) { return (exp(x) - exp(-x)) / 2; }
static Real cosh(const Real &x) { return (exp(x) + exp(-x)) / 2; }

// ---- powers, and the functions Gamma and zeta ----

static Real power(const Real &x, const Real &exponent) {
    if (optional<ll> n = exponent.whole()) {
        if (*n < 0) return Real(1, x.precision) / power(x, -*n);
        if (optional<ll> base = x.whole()) return {big_pow(*base, *n, *x.precision.limits).shift(x.precision.limbs), 0, x.precision};
        return power(x, *n);
    }
    return exp(exponent * log(x));
}

// A positive number, digits BASE^limbs, that only keeps its first limbs. So its error is always tiny compared to it.
struct Rounded {
    BigInt digits;
    ll limbs = 0;

    Rounded shortened(int most) const {
        const int unused = max(0, (int)digits.a.size() - most);
        return {digits.shift(-unused), limbs + unused};
    }
};

static Rounded multiply(const Rounded &a, const Rounded &b, int most, Limits &limits) {
    return Rounded{multiply(a.digits, b.digits, limits), a.limbs + b.limbs}.shortened(most);
}

static Rounded add(const Rounded &a, const Rounded &b, int most) {
    if (a.limbs < b.limbs) return add(b, a, most);
    const ll apart = a.limbs - b.limbs;
    if (apart > 2 * (ll)most + (ll)b.digits.a.size()) return a.shortened(most);
    return Rounded{a.digits.shift((int)apart) + b.digits, b.limbs}.shortened(most);
}

// The sum over k >= 0 of n^k / (x (x + 1) ... (x + k)) for k < terms, times x = top / bottom. As in join_all, t / q is the sum,
// and p / q the factor for what comes after it. All of them are positive, so rounding can't add up to much.
struct RoundedPart {
    Rounded p, q, t;
};

static RoundedPart gamma_part(ll from, ll to, ll n, ll top, ll bottom, int most, Limits &limits) {
    if (to - from <= 8) {
        Part sum{1, 1, 0};
        for (ll k = from; k < to; k++) {
            const BigInt p = k == 0 ? 1 : n * bottom, q = k == 0 ? 1 : top + k * bottom;
            sum = {sum.p * p, sum.q * q, sum.t * q + sum.p * p};
        }
        return {{sum.p}, {sum.q}, {sum.t}};
    }
    const ll middle = (from + to) / 2;
    const RoundedPart left = gamma_part(from, middle, n, top, bottom, most, limits),
                      right = gamma_part(middle, to, n, top, bottom, most, limits);
    return {multiply(left.p, right.p, most, limits), multiply(left.q, right.q, most, limits),
            add(multiply(left.t, right.q, most, limits), multiply(left.p, right.t, most, limits), most)};
}

// Gamma(x) for x = top / bottom between 0 and 1. For any N it is the integral of t^(x - 1) e^-t from 0 to N, which is
// N^x e^-N times the sum over k >= 0 of N^k / (x (x + 1) ... (x + k)) (https://dlmf.nist.gov/8.7.E1), plus the rest of the
// integral, which is below e^-N.
static Real gamma_from_series(ll top, ll bottom, const Precision &result_precision) {
    const Precision precision = result_precision.more(20);
    Limits &limits = *precision.limits;
    const double places = (double)precision.places();
    const ll n = (ll)(places * log(10.0)) + 5;  // so e^-N < 1 / 10^places
    // Everything is only off by 1 / BASE^(limbs + 2) of itself each time, which is nothing, even times 10 N.
    const int most = precision.limbs + 3;
    // For k > e N the terms are below 1 / x, and each is less than half of the one before. So the rest is below 1 / x.
    const RoundedPart sum = gamma_part(0, (ll)(2.7183 * (double)n) + 10, n, top, bottom, most, limits);
    Rounded power_of_e{1}, square{euler_number((ll)(most + 1) * BigInt::BASE_DIGITS, limits), -(ll)(most + 1)};
    for (ll left = n; left > 0; left /= 2) {
        if (left % 2) power_of_e = multiply(power_of_e, square, most, limits);
        if (left > 1) square = multiply(square, square, most, limits);
    }
    const Rounded below = multiply(sum.q, power_of_e, most, limits);
    // sum.t / below is e^-N times the sum, so it isn't large
    const int places_after = (int)(precision.limbs + sum.t.limbs - below.limbs);
    const Real whole(n, precision),
               power_of_n = bottom <= 250 ? power(root(whole, bottom), top) : exp(log(whole) * top / bottom);
    Real result = Real(quotient(sum.t.digits, below.digits, places_after, limits), 2, precision) * bottom / top * power_of_n;
    result.error += (double)n * (double)bottom + 1;  // the rest of the sum, as N^x <= N, and that of the integral
    return result.to(result_precision);
}

// The arithmetic-geometric mean of 1 and x for 1/2 < x < 1. Its slope in x is at most 1.
static Real mean_with_1(const Real &x) {
    const Precision &precision = x.precision;
    Real mean = mean_of_1_and(x.value.shift(3), precision.limbs + 3, precision).to(precision);
    mean.error += x.error;
    return mean;
}

// Gamma(1/4) = sqrt(2 pi^(3/2) / M(1, 1/sqrt(2))), with the arithmetic-geometric mean M. Gauss: M(1, 1/sqrt(2)) is
// pi / (2 K(1/sqrt(2))) for the elliptic integral K, and K(1/sqrt(2)) = Gamma(1/4)^2 / (4 sqrt(pi)).
static Real gamma_of_quarter(const Real &pi) {
    return root(pi * root(pi, 2) * 2 / mean_with_1(root(Real(1, pi.precision) / 2, 2)), 2);
}

// Gamma(1/3)^3 = 2^(4/3) pi^2 / (3^(1/4) M(1, (sqrt(6) + sqrt(2)) / 4)), from K(sin(pi/12)) in the same way:
// https://dlmf.nist.gov/19.7, and Borwein and Zucker, "Fast evaluation of the gamma function for small rational fractions
// using complete elliptic integrals of the first kind", 1992
static Real gamma_of_third(const Real &pi) {
    const Precision &precision = pi.precision;
    auto root_of = [&](ll n, ll k) { return root(Real(n, precision), k); };
    const Real cosine = (root_of(6, 2) + root_of(2, 2)) / 4;
    return root(pi * pi * root_of(16, 3) / (root_of(3, 4) * mean_with_1(cosine)), 3);
}

// Gamma(k / 12) for 0 < k < 12, from Gamma(1/3) and Gamma(1/4). The formula for 1/12 is in the same paper. The others come
// from Legendre's Gamma(x) Gamma(x + 1/2) = 2^(1 - 2x) sqrt(pi) Gamma(2x), and Gamma(x) Gamma(1 - x) = pi / sin(pi x).
//
// An expression often has several of these, so "known" keeps what they share, for one precision.
static Real gamma_of_twelfths(ll k, const Precision &precision, map<string, Real> &known) {
    auto once = [&](const string &name, const function<Real()> &value) -> const Real & {
        auto found = known.find(name);
        return found == known.end() ? known.emplace(name, value()).first->second : found->second;
    };
    const Real &pi = once("pi for Gamma", [&] { return from(::pi, precision); });
    const Real &half = once("Gamma(1/2)", [&] { return root(pi, 2); });
    auto quarter = [&]() -> const Real & { return once("Gamma(1/4)", [&] { return gamma_of_quarter(pi); }); };
    auto third = [&]() -> const Real & { return once("Gamma(1/3)", [&] { return gamma_of_third(pi); }); };
    auto root_of = [&](ll n, ll r) { return root(Real(n, precision), r); };
    auto root_3_and_1 = [&] { return root(root_of(3, 2) + Real(1, precision), 2); };
    switch (k) {
        case 1: return root_of(27, 8) * root_3_and_1() * third() * quarter() / (root_of(2, 4) * half);
        case 2: return third() * third() * root_of(3, 2) / (root_of(2, 3) * half);
        case 3: return quarter();
        case 4: return third();
        case 5: return pi * 4 / ((root_of(6, 2) + root_of(2, 2)) * gamma_of_twelfths(7, precision, known));
        case 6: return half;
        case 7: return root_of(8, 4) * root_of(3, 8) * half * third() / (root_3_and_1() * quarter());
        case 8: return pi * 2 / (root_of(3, 2) * third());
        case 9: return pi * root_of(2, 2) / quarter();
        case 10: return pi * 2 / gamma_of_twelfths(2, precision, known);
        default: return pi * 4 / ((root_of(6, 2) - root_of(2, 2)) * gamma_of_twelfths(1, precision, known));
    }
}

static Real gamma_function(ll top, ll bottom, const Precision &precision, map<string, Real> &known) {
    if (top <= 0 || top > bottom || bottom > 1000000) throw EvalError(Failure::Internal, "Gamma needs 0 < x <= 1");
    if (top == bottom) return {1, precision};
    if (12 * top % bottom == 0) return gamma_of_twelfths(12 * top / bottom, precision.more(5), known).to(precision);
    return gamma_from_series(top, bottom, precision);
}

static Real zeta(ll s, const Precision &precision) { return s == 3 ? from(zeta_3, precision) : zeta_of_whole(s, precision); }

// ---- expressions ----

static const map<string, function<Real(const Precision &)>> CONSTANTS{
    {"pi", [](const Precision &p) { return from(pi, p); }},
    {"e", [](const Precision &p) { return from(euler_number, p); }},
    {"phi", [](const Precision &p) { return (Real(1, p) + root(Real(5, p), 2)) / 2; }},
    {"gamma", [](const Precision &p) { return from(euler_constant, p); }},
    {"zeta3", [](const Precision &p) { return from(zeta_3, p); }},
    {"catalan", [](const Precision &p) { return from(catalan_constant, p); }},
    {"glaisher", glaisher},
    {"khinchin", khinchin},
    {"dottie", dottie},
};

static Real one(const Real &x) { return {1, x.precision}; }

struct Function {
    function<Real(const Real &)> value;
    function<Real(const Real &x, const Real &y)> slope;  // where y is the value at x
};

static const map<string, Function> FUNCTIONS{
    {"sqrt", {[](auto &x) { return root(x, 2); }, [](auto &, auto &y) { return one(y) / (y * 2); }}},
    {"cbrt", {[](auto &x) { return root(x, 3); }, [](auto &, auto &y) { return one(y) / (y * y * 3); }}},
    {"log", {[](auto &x) { return log(x); }, [](auto &x, auto &) { return one(x) / x; }}},
    {"exp", {[](auto &x) { return exp(x); }, [](auto &, auto &y) { return y; }}},
    {"sin", {[](auto &x) { return sin(x); }, [](auto &x, auto &) { return cos(x); }}},
    {"cos", {[](auto &x) { return cos(x); }, [](auto &x, auto &) { return -sin(x); }}},
    {"tan", {[](auto &x) { return sin(x) / cos(x); }, [](auto &, auto &y) { return one(y) + y * y; }}},
    {"arcsin", {[](auto &x) { return arcsin(x); }, [](auto &x, auto &) { return one(x) / root(one(x) - x * x, 2); }}},
    {"arccos", {[](auto &x) { return from(pi, x.precision) / 2 - arcsin(x); },
                [](auto &x, auto &) { return -one(x) / root(one(x) - x * x, 2); }}},
    {"arctan", {[](auto &x) { return arctan(x); }, [](auto &x, auto &) { return one(x) / (one(x) + x * x); }}},
    {"sinh", {[](auto &x) { return sinh(x); }, [](auto &x, auto &) { return cosh(x); }}},
    {"cosh", {[](auto &x) { return cosh(x); }, [](auto &x, auto &) { return sinh(x); }}},
    {"tanh", {[](auto &x) { return sinh(x) / cosh(x); }, [](auto &, auto &y) { return one(y) - y * y; }}},
    {"arcsinh", {[](auto &x) { return log(x + root(x * x + one(x), 2)); },
                 [](auto &x, auto &) { return one(x) / root(x * x + one(x), 2); }}},
    {"arccosh", {[](auto &x) { return log(x + root(x * x - one(x), 2)); },
                 [](auto &x, auto &) { return one(x) / root(x * x - one(x), 2); }}},
    {"arctanh", {[](auto &x) { return log((one(x) + x) / (one(x) - x)) / 2; },
                 [](auto &x, auto &) { return one(x) / (one(x) - x * x); }}},
};

// The value of a function of x, and its slope there. If x is only known up to an error, the slope is right for every x
// within it.
struct Sloped {
    Real value, slope;

    Sloped(const Real &constant): value(constant), slope(0, constant.precision) {}
    Sloped(const Real &value, const Real &slope): value(value), slope(slope) {}
    bool is_constant() const { return slope.value.is_zero() && slope.error == 0; }
};

static Sloped operator+(const Sloped &a, const Sloped &b) { return {a.value + b.value, a.slope + b.slope}; }
static Sloped operator-(const Sloped &a, const Sloped &b) { return {a.value - b.value, a.slope - b.slope}; }
static Sloped operator-(const Sloped &a) { return {-a.value, -a.slope}; }
static Sloped operator*(const Sloped &a, const Sloped &b) {
    return {a.value * b.value, a.slope * b.value + a.value * b.slope};
}
static Sloped operator/(const Sloped &a, const Sloped &b) {
    const Real value = a.value / b.value;
    return {value, (a.slope - value * b.slope) / b.value};
}
static Sloped root(const Sloped &x, ll k) {
    const Real value = root(x.value, k);
    return x.is_constant() ? Sloped(value) : Sloped(value, x.slope * value / (x.value * k));
}
static Sloped power(const Sloped &x, const Sloped &exponent) {
    if (x.is_constant() && exponent.is_constant()) return power(x.value, exponent.value);
    if (optional<ll> n = exponent.value.whole(); n && exponent.is_constant()) {
        if (*n == 0) return Real(1, x.value.precision);
        const Real before = power(x.value, Real(*n - 1, x.value.precision));
        return {before * x.value, before * *n * x.slope};
    }
    const Real logarithm = log(x.value), value = exp(exponent.value * logarithm);
    return {value, value * (exponent.slope * logarithm + exponent.value * x.slope / x.value)};
}

static Real call(const string &, const Function &function, const Real &x) { return function.value(x); }
static Sloped call(const string &, const Function &function, const Sloped &x) {
    const Real value = function.value(x.value);
    return x.is_constant() ? Sloped(value) : Sloped(value, function.slope(x.value, value) * x.slope);
}

// Growth is what bounds the terms of an infinite sum, see growth.hpp.
static Growth call(const string &name, const Function &function, const Growth &x) {
    return x.constant ? Growth(function.value(*x.constant)) : call(name, x);
}
static Growth power_of(const Growth &x, const Growth &exponent) {
    return x.constant && exponent.constant ? Growth(power(*x.constant, *exponent.constant)) : power(x, exponent);
}
static Real power_of(const Real &x, const Real &exponent) { return power(x, exponent); }
static Sloped power_of(const Sloped &x, const Sloped &exponent) { return power(x, exponent); }

// The two in terms.hpp are for the terms of sums too.
static Quotient root_of(const Quotient &, ll) { throw Unsuited(); }
static Quotient call(const string &, const Function &, const Quotient &) { throw Unsuited(); }
static Quotient power_of(const Quotient &x, const Quotient &exponent) { return power(x, exponent.whole()); }

static TermStep root_of(const TermStep &x, ll k) { return x.constant ? TermStep(root(*x.constant, k)) : throw Unsuited(); }
static TermStep call(const string &, const Function &function, const TermStep &x) {
    return x.constant ? TermStep(function.value(*x.constant)) : throw Unsuited();
}
static TermStep power_of(const TermStep &x, const TermStep &exponent) {
    if (!x.constant || !exponent.constant) return power(x, exponent);
    TermStep step(power(*x.constant, *exponent.constant));
    if (x.now && exponent.now && exponent.constant->whole() && !x.now->top.is_zero())
        step.now = step.before = power(*x.now, exponent.now->whole());
    return step;
}

// And the one in expansion.hpp
static Expansion call(const string &name, const Function &function, const Expansion &x) {
    return x.constant ? Expansion(function.value(*x.constant)) : call(name, x);
}
static Expansion power_of(const Expansion &x, const Expansion &exponent) {
    return x.constant && exponent.constant ? Expansion(power(*x.constant, *exponent.constant)) : power(x, exponent);
}
static Expansion root_of(const Expansion &x, ll k) { return x.constant ? Expansion(root(*x.constant, k)) : root(x, k); }

// The terms of a sum with logarithms, such as log(k+1)/k^2 = log(k)/k^2 + log(1 + 1/k)/k^2: parts[r] is what log(k)^r is
// multiplied by, as in expansion.hpp. Only what keeps them like that works: no log(k) in a denominator, root or other function.
namespace {
struct LogExpansion {
    static constexpr size_t MOST = 6;  // at most log(k)^5
    vector<Expansion> parts;

    LogExpansion(const Real &x): parts{Expansion(x)} {}
    explicit LogExpansion(const Expansion &x): parts{x} {}
    bool plain() const { return parts.size() == 1; }
    const Precision &precision() const {
        const Expansion &x = parts[0];
        return x.constant ? x.constant->precision : x.known[0].precision;
    }
};
}  // namespace

static LogExpansion operator+(const LogExpansion &a, const LogExpansion &b) {
    LogExpansion sum = a.parts.size() >= b.parts.size() ? a : b;
    const LogExpansion &other = a.parts.size() >= b.parts.size() ? b : a;
    for (size_t r = 0; r < other.parts.size(); r++) sum.parts[r] = sum.parts[r] + other.parts[r];
    return sum;
}
static LogExpansion operator-(const LogExpansion &a) {
    LogExpansion negative = a;
    for (Expansion &part : negative.parts) part = -part;
    return negative;
}
static LogExpansion operator-(const LogExpansion &a, const LogExpansion &b) { return a + -b; }
static LogExpansion operator*(const LogExpansion &a, const LogExpansion &b) {
    if (a.parts.size() + b.parts.size() - 1 > LogExpansion::MOST) throw Unsuited();
    vector<optional<Expansion>> parts(a.parts.size() + b.parts.size() - 1);
    for (size_t i = 0; i < a.parts.size(); i++)
        for (size_t j = 0; j < b.parts.size(); j++) {
            const Expansion product = a.parts[i] * b.parts[j];
            parts[i + j] = parts[i + j] ? *parts[i + j] + product : product;
        }
    LogExpansion result(*parts[0]);
    for (size_t r = 1; r < parts.size(); r++) result.parts.push_back(*parts[r]);
    return result;
}
static LogExpansion operator/(const LogExpansion &a, const LogExpansion &b) {
    if (!b.plain()) throw Unsuited();
    LogExpansion quotient = a;
    for (Expansion &part : quotient.parts) part = part / b.parts[0];
    return quotient;
}
static LogExpansion call(const string &name, const Function &function, const LogExpansion &x) {
    if (!x.plain()) throw Unsuited();
    const Expansion &f = x.parts[0];
    try {
        return LogExpansion(call(name, function, f));
    }
    catch (const Unsuited &) {
        if (name != "log" || f.constant) throw;
    }
    // f = (m/k)^order (d0 + d1 m/k + ...), so log(f) = log(f k^order) - order log(k), and f k^order has order 0
    const Expansion k = Expansion::index(f.m, (int)f.known.size(), f.parity, f.known[0].precision);
    Expansion power(Real(1, f.known[0].precision)), y = f;
    for (int i = 0; i < abs(f.order); i++) power = power * k;
    y = f.order > 0 ? f * power : f / power;
    LogExpansion result(call("log", y));
    result.parts.push_back(Expansion(Real(-f.order, f.known[0].precision)));
    return result;
}
static LogExpansion power_of(const LogExpansion &x, const LogExpansion &exponent) {
    if (x.plain() && exponent.plain()) return LogExpansion(power_of(x.parts[0], exponent.parts[0]));
    const optional<Real> &constant = exponent.plain() ? exponent.parts[0].constant : nullopt;
    const optional<ll> n = constant ? constant->whole() : nullopt;
    if (!n || *n < 1 || *n >= (ll)LogExpansion::MOST) throw Unsuited();
    LogExpansion result = x;
    for (ll i = 1; i < *n; i++) result = result * x;
    return result;
}
static LogExpansion root_of(const LogExpansion &x, ll k) {
    return x.plain() ? LogExpansion(root_of(x.parts[0], k)) : throw Unsuited();
}
static Real root_of(const Real &x, ll k) { return root(x, k); }

// What is known of a term f(k) for all k >= K: enough to prove that a sum of it can be accelerated, see
// Series::accelerated_value. A function is completely monotone if (-1)^n f^(n)(k) >= 0 for all n >= 0, as 1/k and 1/log(k).
// The rules are those of Schilling, Song and Vondracek, "Bernstein functions", 2012, chapter 3: sums and products of these
// are such functions too, and so is g(h) for a completely monotone g and an h whose derivative is completely monotone.
namespace {
struct Shape {
    Real at;                   // f(K)
    optional<Real> constant;   // f(k), if it is always the same number
    bool monotone = false;     // f is completely monotone
    bool rising = false;       // f' is completely monotone, as for log(k), sqrt(k) and -1/k
    bool log_rising = false;   // f > 0 and log(f) is rising, as for k^2
    bool alternating = false;  // (-1)^k f(k) or -(-1)^k f(k) is completely monotone
    optional<ll> shift;        // f(k) = k + shift

    Shape(const Real &x): at(x), constant(x) {}
    static Shape index(ll first, const Precision &precision) {
        Shape k = varying(Real(first, precision));
        k.rising = true, k.shift = 0;
        return k;
    }
    static Shape varying(const Real &at) {
        Shape f(at);
        f.constant.reset();
        return f;
    }
};
}  // namespace

static bool positive(const Real &x) { return x.value.sign > 0 && x.least_size() > 0; }
static bool not_zero(const Shape &x) { return x.constant && x.at.least_size() > 0; }
// A positive constant is completely monotone, and one with a sign has a derivative of 0, which is.
static bool is_monotone(const Shape &x) { return x.monotone || (x.constant && positive(x.at)); }
static bool is_rising(const Shape &x) { return x.rising || x.constant; }
// A rising function that is positive at K stays positive, and log(f)' = f'/f is a product of two completely monotone ones.
static bool is_log_rising(const Shape &x) { return x.log_rising || (is_rising(x) && positive(x.at)); }
static optional<ll> shifted(const Shape &a, const Shape &b, ll sign) {
    const optional<ll> n = b.constant ? b.constant->whole() : nullopt;
    if (a.shift && n) return *a.shift + sign * *n;
    return nullopt;
}

static Shape operator+(const Shape &a, const Shape &b) {
    if (a.constant && b.constant) return {*a.constant + *b.constant};
    Shape sum = Shape::varying(a.at + b.at);
    sum.monotone = is_monotone(a) && is_monotone(b);
    sum.rising = is_rising(a) && is_rising(b);
    sum.shift = a.shift ? shifted(a, b, 1) : shifted(b, a, 1);
    return sum;
}
static Shape operator-(const Shape &a) {
    if (a.constant) return {-*a.constant};
    Shape negative = Shape::varying(-a.at);
    negative.rising = a.monotone;  // (-f)' = -f' is completely monotone
    negative.alternating = a.alternating;
    return negative;
}
static Shape operator-(const Shape &a, const Shape &b) {
    if (a.constant && b.constant) return {*a.constant - *b.constant};
    Shape difference = Shape::varying(a.at - b.at);
    difference.monotone = a.monotone && b.constant && positive(-b.at);
    difference.rising = is_rising(a) && (b.constant || b.monotone);
    difference.shift = shifted(a, b, -1);
    return difference;
}
static Shape operator*(const Shape &a, const Shape &b) {
    if (a.constant && b.constant) return {*a.constant * *b.constant};
    Shape product = Shape::varying(a.at * b.at);
    product.monotone = is_monotone(a) && is_monotone(b);
    product.log_rising = is_log_rising(a) && is_log_rising(b);
    product.rising = (a.rising && b.constant && positive(b.at)) || (b.rising && a.constant && positive(a.at));
    product.alternating = (a.alternating && (b.monotone || not_zero(b))) || (b.alternating && (a.monotone || not_zero(a)));
    return product;
}
// 1/g is completely monotone for a log-rising g, as 1/g = exp(-log(g)) and exp(-x) is completely monotone.
static Shape operator/(const Shape &a, const Shape &b) {
    if (a.constant && b.constant) return {*a.constant / *b.constant};
    Shape quotient = Shape::varying(a.at / b.at);
    const bool by_positive = b.constant && positive(b.at);
    quotient.monotone = is_monotone(a) && is_log_rising(b);
    quotient.log_rising = is_log_rising(a) && by_positive;
    quotient.rising = a.rising && by_positive;
    quotient.alternating = a.alternating && (is_log_rising(b) || not_zero(b));
    return quotient;
}
static Shape power_of(const Shape &x, const Shape &exponent) {
    if (x.constant && exponent.constant) return {power(*x.constant, *exponent.constant)};
    if (x.constant && x.constant->whole() == -1 && exponent.shift) {  // (-1)^(k + shift)
        const optional<ll> n = exponent.at.whole();
        if (!n) throw Unsuited();
        Shape sign = Shape::varying(Real(*n % 2 ? -1 : 1, x.at.precision));
        sign.alternating = true;
        return sign;
    }
    Shape result = Shape::varying(power(x.at, exponent.at));
    if (!exponent.constant) return result;
    const Real &s = *exponent.constant;
    const optional<ll> n = s.whole();
    result.monotone = (x.monotone && n && *n >= 1) || (is_log_rising(x) && positive(-s));
    result.log_rising = is_log_rising(x) && positive(s);
    // x^s for 0 < s <= 1 has a derivative s x^(s - 1) x', a product of two completely monotone functions
    result.rising = x.rising && positive(x.at) && positive(s) && (n == 1 || positive(Real(1, s.precision) - s));
    return result;
}
static Shape root_of(const Shape &x, ll k) {
    return power_of(x, Shape(Real(1, x.at.precision) / k));
}
static Shape call(const string &name, const Function &function, const Shape &x) {
    if (x.constant) return {function.value(*x.constant)};
    if (name == "sqrt") return root_of(x, 2);
    if (name == "cbrt") return root_of(x, 3);
    Shape y = Shape::varying(function.value(x.at));
    if (name == "log") y.rising = is_log_rising(x);  // log(x)' = x'/x
    if (name == "exp") y.monotone = x.monotone;     // a sum of powers of x
    return y;
}
static Sloped root_of(const Sloped &x, ll k) { return root(x, k); }
static Growth root_of(const Growth &x, ll k) { return root(x, k); }
Real function_at(const string &name, const Real &x) { return FUNCTIONS.at(name).value(x); }

static Real solve(const string &equation, const string &start, const Precision &precision);
static Real series(const string &kind, const string &term, const string &start, const Precision &precision);

// What the terms of a sum have in common, so that it is only calculated once
struct Memory {
    map<string, Real> constants;
    map<size_t, pair<size_t, Real>> without_k;  // {where a function starts: (where it ends, its value)}
    map<size_t, pair<ll, BigInt>> factorials;    // the last n and n!, for each place in the expression
    map<size_t, pair<ll, Real>> harmonic;        // the same for harmonic(n,s)
    Primes primes{nullptr, 0};

    ll prime(ll n, Limits &limits) {
        if ((ll)primes.size() < n) primes = first_primes(2 * n + 10, limits);
        return primes[n - 1];
    }
    ll prime_count(ll n, Limits &limits) {
        while (primes.empty() || primes.back() < n) prime(2 * (ll)primes.size() + 1, limits);
        return upper_bound(primes.begin(), primes.end(), n) - primes.begin();
    }
};

// ---- functions of whole numbers ----

static BigInt factorial(ll n, pair<ll, BigInt> &last, Limits &limits) {
    if (last.first > n || last.second.is_zero()) last = {0, 1};
    for (ll k = last.first + 1; k <= n; k++) {
        last.second *= k;
        limits.tick(1 + (ll)last.second.a.size());
    }
    last.first = n;
    return last.second;
}

// 1 + 1/2^s + ... + 1/n^s
static Real harmonic(ll n, ll s, pair<ll, Real> &last) {
    const Precision precision = last.second.precision;
    if (last.first > n) last = {0, Real(0, precision)};
    for (ll k = last.first + 1; k <= n; k++) {
        Real part(1, precision);
        for (ll i = 0; i < s; i++) part = part / k;
        last.second = last.second + part;
    }
    last.first = n;
    return last.second;
}

static BigInt function_of_whole(const string &name, ll n, ll s, Memory &memory, Limits &limits) {
    if (name == "Fibonacci") return fibonacci(n, limits).to_big();
    if (name == "Lucas") return (fibonacci(n + 1, limits) * Num(2) - fibonacci(n, limits)).to_big();  // L(n) = 2 F(n+1) - F(n)
    if (name == "prime") return memory.prime(n, limits);
    if (name == "primepi") return memory.prime_count(n, limits);
    BigInt value = 1;
    for (ll left = n, p = 2; left > 1; p += 1 + (p > 2)) {  // n is small enough here to try all divisors
        if (p * p > left) p = left;
        ll exponent = 0;
        for (; left % p == 0; left /= p) exponent++;
        if (exponent == 0) continue;
        if (name == "lambda") value *= exponent % 2 ? -1 : 1;
        if (name == "mu") value *= exponent > 1 ? 0 : -1;
        if (name == "totient") value *= power(p, (int)exponent - 1) * (p - 1);
        if (name == "tau") value *= exponent + 1;
        if (name == "sigma") {
            BigInt sum = 1;
            for (ll i = 0; i < exponent; i++) sum = sum * big_pow(p, s, limits) + 1;
            value *= sum;
        }
    }
    return value;
}
static const set<string> OF_WHOLE{"factorial", "zeta", "Fibonacci", "Lucas", "prime", "primepi", "mu", "lambda", "totient", "tau",
                                  "sigma", "harmonic"};

// Calculates while it reads, with one function for each rank of operators. Number is Real, or for the slope of an
// equation Sloped, or for the terms of a sum Growth, Quotient, TermStep or Expansion.
template <class Number>
class ExpressionReader {
public:
    ExpressionReader(const string &text, const Precision &precision, const string &letter = "", optional<Number> x = {})
        : text(text), precision(precision), letter(letter), x(std::move(x)) {}
    ExpressionReader(const string &text, const Precision &precision, const string &letter, const Number &x, Memory &memory)
        : text(text), precision(precision), letter(letter), x(x), memory(memory) {}

    Number read_all() {
        const Number result = sum();
        if (at < text.size()) fail();
        return result;
    }

private:
    const string &text;
    const Precision &precision;
    string letter;       // x in an equation, k in a sum
    optional<Number> x;  // and what it stands for
    size_t at = 0;
    bool letter_used = false;
    Memory own;
    Memory &memory = own;

    [[noreturn]] void fail() { throw EvalError(Failure::Internal, "cannot read the expression " + text); }
    bool accept(char c) {
        if (at == text.size() || text[at] != c) return false;
        at++;
        return true;
    }
    string word(int (*belongs)(int)) {
        const size_t start = at;
        while (at < text.size() && belongs((unsigned char)text[at])) at++;
        return text.substr(start, at - start);
    }
    ll whole_number() {
        const string digits = word(isdigit);
        if (digits.empty() || digits.size() > 18) fail();
        return stoll(digits);
    }

    Number sum() {
        Number left = product();
        while (true) {
            if (accept('+')) left = left + product();
            else if (accept('-')) left = left - product();
            else return left;
        }
    }
    Number product() {
        Number left = sign();
        while (true) {
            if (accept('*')) left = left * sign();
            else if (accept('/')) left = left / sign();
            else return left;
        }
    }
    Number sign() {
        if (accept('-')) return -sign();
        const Number base = single();
        return accept('^') ? power_of(base, sign()) : base;
    }
    Number single() {
        if (at < text.size() && isdigit((unsigned char)text[at])) return Real(whole_number(), precision);
        if (accept('(')) return rest_of_brackets();
        const size_t start = at;
        const string name = word(isalnum);
        if (x && name == letter) return letter_used = true, *x;
        if (auto constant = CONSTANTS.find(name); constant != CONSTANTS.end()) {
            auto found = memory.constants.find(name);  // each constant is only calculated once
            if (found == memory.constants.end()) found = memory.constants.emplace(name, constant->second(precision)).first;
            return found->second;
        }
        if (!accept('(')) fail();
        if (auto found = memory.without_k.find(start); found != memory.without_k.end()) {
            at = found->second.first;
            return found->second.second;
        }
        const bool used_before = letter_used;
        letter_used = false;
        const Number value = function_called(name, start);
        if (!letter_used) remember(start, value);
        letter_used = letter_used || used_before;
        return value;
    }
    void remember(size_t start, const Real &value) { memory.without_k.emplace(start, make_pair(at, value)); }
    void remember(size_t, const Sloped &) {}
    void remember(size_t, const Quotient &) {}
    void remember(size_t start, const TermStep &value) {
        if (value.constant) remember(start, *value.constant);
    }
    void remember(size_t start, const Growth &value) {
        if (value.constant) remember(start, *value.constant);
    }
    void remember(size_t start, const Expansion &value) {
        if (value.constant) remember(start, *value.constant);
    }
    void remember(size_t start, const LogExpansion &value) {
        if (value.plain()) remember(start, value.parts[0]);
    }
    void remember(size_t start, const Shape &value) {
        if (value.constant) remember(start, *value.constant);
    }
    Number function_called(const string &name, size_t start) {  // after its first bracket
        if (name == "root") {
            const Number inside = sum();
            if (!accept(',')) fail();
            const ll k = whole_number();
            if (k < 1 || k > 250 || !accept(')')) fail();
            return root_of(inside, k);
        }
        if (name == "solve") {
            const string equation = up_to(','), start = up_to(')');
            return solve(equation, start, precision);
        }
        if (name == "sum" || name == "product") {
            const string term = up_to(','), start = up_to(')');
            return series(name, term, start, precision);
        }
        if (name == "Gamma") {
            const ll top = whole_number(), bottom = accept('/') ? whole_number() : 1;
            if (!accept(')')) fail();
            return gamma_function(top, bottom, precision, memory.constants);
        }
        if (name == "L" || name == "stieltjes" || (name == "zeta" && (exact_fraction() || has_comma()))) return zeta_function(name);
        if (OF_WHOLE.count(name)) {
            const Number n = sum();
            const ll s = (name == "sigma" || name == "harmonic") && accept(',') ? whole_number() : 1;
            if (s < 1 || s > 100 || !accept(')')) fail();
            return of_whole(name, start, n, s);
        }
        auto called = FUNCTIONS.find(name);
        if (called == FUNCTIONS.end()) fail();
        return call(name, called->second, rest_of_brackets());
    }
    Real of_whole(const string &name, size_t place, const Real &x, ll s) {
        const optional<ll> n = x.whole();
        if (name == "zeta") {
            if (n && *n >= 2) return zeta(*n, precision);
            return zeta_derivatives(Argument(x), {{Argument(1, 1, precision), 1}}, 0, precision)[0];
        }
        if (name == "harmonic" && n && *n > 0)
            return harmonic(*n, s, memory.harmonic.try_emplace(place, 0, Real(0, precision)).first->second);
        return {whole_function(name, place, n, s).shift(precision.limbs), 0, precision};
    }
    BigInt whole_function(const string &name, size_t place, const optional<ll> &n, ll s) {
        const ll least = name == "factorial" || name == "Fibonacci" || name == "Lucas" ? 0 : 1;
        if (!n || *n < least || *n > 1000000000) throw EvalError(Failure::Internal, name + " needs a small whole number");
        return name == "factorial" ? factorial(*n, memory.factorials[place], *precision.limits)
                                   : function_of_whole(name, *n, s, memory, *precision.limits);
    }
    Quotient of_whole(const string &name, size_t place, const Quotient &x, ll s) {
        if (name == "zeta" || name == "harmonic") throw Unsuited();
        return {whole_function(name, place, x.whole(), s), 1, x.limits};
    }
    TermStep of_whole(const string &name, size_t place, const TermStep &x, ll s) {
        if (x.constant) return of_whole(name, place, *x.constant, s);
        return name == "factorial" ? factorial(x) : throw Unsuited();
    }
    Expansion of_whole(const string &name, size_t place, const Expansion &x, ll s) {
        return x.constant ? of_whole(name, place, *x.constant, s) : throw Unsuited();
    }
    LogExpansion of_whole(const string &name, size_t place, const LogExpansion &x, ll s) {
        return x.plain() ? LogExpansion(of_whole(name, place, x.parts[0], s)) : throw Unsuited();
    }
    Shape of_whole(const string &name, size_t place, const Shape &x, ll s) {
        return x.constant ? Shape(of_whole(name, place, *x.constant, s)) : throw Unsuited();
    }
    Sloped of_whole(const string &name, size_t place, const Sloped &x, ll s) {
        if (!x.is_constant() && name == "zeta") return zeta_at(x, Argument(1, 1, precision), 0);
        if (!x.is_constant()) fail();
        return of_whole(name, place, x.value, s);
    }
    Growth of_whole(const string &name, size_t place, const Growth &x, ll s) {
        if (x.constant) return of_whole(name, place, *x.constant, s);
        Growth f = call(name, x, s);
        // Every prime after 3 is at least 2 more than the one before, so the prime at the start is a good bound.
        if (name == "prime" && x.low && x.low->at >= 2 && x.low->at < 100000 && x.low->slope >= 0) {
            f.low = Line{(double)memory.prime((ll)x.low->at, *precision.limits), 2 * floor(x.low->slope)};
            f.complete();
        }
        return f;
    }
    // Such as 1/3 or -2 before a comma or the last bracket, without reading it
    optional<pair<ll, ll>> exact_fraction() const {
        size_t place = at;
        auto number = [&]() -> ll {
            const size_t start = place;
            while (place < text.size() && isdigit((unsigned char)text[place])) place++;
            return place == start || place - start > 9 ? -1 : stoll(text.substr(start, place - start));
        };
        const bool negative = text[place] == '-';
        if (negative) place++;
        const ll top = number();
        ll bottom = 1;
        if (place < text.size() && text[place] == '/') place++, bottom = number();
        if (top < 0 || bottom < 1 || place >= text.size() || (text[place] != ',' && text[place] != ')')) return {};
        return make_pair(negative ? -top : top, bottom);
    }
    bool has_comma() const {  // before the bracket ends
        int depth = 0;
        for (size_t i = at; i < text.size() && depth >= 0; i++) {
            if (text[i] == ',' && depth == 0) return true;
            depth += (text[i] == '(') - (text[i] == ')');
        }
        return false;
    }
    void skip_argument() {
        while (text[at] != ',' && text[at] != ')') at++;
    }
    // zeta(s,a,m), stieltjes(m,a) and L(d,s,m), where a = 1 and m = 0 can be left out
    Number zeta_function(const string &name) {
        ll first = 0;
        if (name != "zeta") {
            const bool negative = accept('-');
            first = negative ? -whole_number() : whole_number();
            if (name == "stieltjes") {
                const Argument a = accept(',') ? constant_argument() : Argument(1, 1, precision);
                if (first < 0 || first > 100 || !accept(')')) fail();
                const Real value = zeta_derivatives(Argument(1, 1, precision), {{a, 1}}, (int)first, precision)[(size_t)first];
                return first % 2 ? -value : value;
            }
            if (!accept(',')) fail();
        }
        const optional<pair<ll, ll>> fraction = exact_fraction();
        optional<Number> s;
        if (fraction) skip_argument();
        else s = sum();
        const bool only_s = name == "zeta" && text[at] == ')';
        const Argument a = name == "zeta" && accept(',') ? constant_argument() : Argument(1, 1, precision);
        const ll m = accept(',') ? whole_number() : 0;
        if (m > 50 || !accept(')')) fail();
        if (fraction) {
            if (fraction->first == fraction->second && name == "zeta") fail();
            // 4 to 10 times as fast as the general method
            if (only_s && fraction->second == 1 && fraction->first >= 2) return zeta(fraction->first, precision);
            const Argument exact(fraction->first, fraction->second, precision);
            if (name == "L") return l_function(first, exact, (int)m, precision);
            return zeta_derivatives(exact, {{a, 1}}, (int)m, precision)[(size_t)m];
        }
        return name == "L" ? l_at(first, *s, (int)m) : zeta_at(*s, a, (int)m);
    }
    Argument constant_argument() {
        const optional<pair<ll, ll>> fraction = exact_fraction();
        if (fraction && fraction->first > 0) {
            skip_argument();
            return {fraction->first, fraction->second, precision};
        }
        const Argument a(only_value(sum()));
        if (a.value.value.sign < 0 || !(a.value.least_size() > 0)) fail();
        return a;
    }
    Real only_value(const Real &x) { return x; }
    Real only_value(const Sloped &x) { return x.is_constant() ? x.value : throw no_letter(); }
    Real only_value(const Growth &x) { return x.constant ? *x.constant : throw no_letter(); }
    static EvalError no_letter() { return {Failure::Internal, "a zeta function of the index of a sum has no bound"}; }
    template <class Other>
    Real only_value(const Other &x) { return x.constant ? *x.constant : throw Unsuited(); }
    Real only_value(const Quotient &) { throw Unsuited(); }
    Real only_value(const LogExpansion &x) { return x.plain() ? only_value(x.parts[0]) : throw Unsuited(); }
    template <class Other>
    Real zeta_at(const Other &s, const Argument &a, int m) {
        return zeta_derivatives(Argument(only_value(s)), {{a, 1}}, m, precision)[(size_t)m];
    }
    Sloped zeta_at(const Sloped &s, const Argument &a, int m) {
        const vector<Real> values = zeta_derivatives(Argument(s.value), {{a, 1}}, m + 1, precision);
        return {values[(size_t)m], values[(size_t)m + 1] * s.slope};
    }
    template <class Other>
    Real l_at(ll d, const Other &s, int m) { return l_function(d, Argument(only_value(s)), m, precision); }
    Sloped l_at(ll d, const Sloped &s, int m) {
        return {l_function(d, Argument(s.value), m, precision), l_function(d, Argument(s.value), m + 1, precision) * s.slope};
    }
    string up_to(char end) {  // not counting those inside of brackets
        const size_t start = at;
        for (int depth = 0; at < text.size() && (depth > 0 || text[at] != end); at++) depth += (text[at] == '(') - (text[at] == ')');
        if (!accept(end)) fail();
        return text.substr(start, at - 1 - start);
    }
    Number rest_of_brackets() {
        const Number inside = sum();
        if (!accept(')')) fail();
        return inside;
    }
};

// ---- equations ----

// Such as -1.25
static Real decimal(const string &text, const Precision &precision) {
    const bool negative = !text.empty() && text[0] == '-';
    const size_t point = min(text.find('.'), text.size()), first = negative;
    const string whole = text.substr(first, max(point, first) - first), rest = point < text.size() ? text.substr(point + 1) : "0";
    auto is_number = [](const string &part) {
        return !part.empty() && part.size() <= 18 && part.find_first_not_of("0123456789") == string::npos;
    };
    if (!is_number(whole) || !is_number(rest)) throw EvalError(Failure::Internal, "cannot read the number " + text);
    const Real x = Real(stoll(whole), precision) +
                   Real(stoll(rest), precision) / Real(big_pow(10, (ll)rest.size(), *precision.limits).shift(precision.limbs), 0, precision);
    return negative ? -x : x;
}

// |x| in units of its last place
static double in_units(const Real &x) {
    double size = 0;
    for (size_t i = x.value.a.size(); i-- > 0;) size = size * (double)BigInt::BASE + x.value.a[i];
    return (size + x.error) * (1 + 1e-9);
}

// A better y for the equation f(x) = 0, with about twice as many right digits, up to the precision of y.
//
// D has the slope of f everywhere within "reach" of y. If it can't be 0, and all of y - f(y) / D is within reach too, then
// f has exactly one zero within reach, and that is in y - f(y) / D (the interval Newton method). f(y) needs all places,
// but the slope only half of them, because f(y) starts with that many zeros. Nothing if that isn't certain.
static optional<Real> newton_step(const string &f, const Real &y, double slope) {
    const Precision &precision = y.precision, half{precision.limbs / 2 + 2, precision.limits};
    const Real exact(y.value, 0, precision), value = ExpressionReader<Real>(f, precision, "x", exact).read_all();
    const double reach = 2 * in_units(value.to(half)) / slope + 2;
    Real near = exact.to(half);
    near.error += reach;
    const Real slopes = ExpressionReader<Sloped>(f, half, "x", Sloped(near, one(near))).read_all().slope;
    // The same whole numbers stand for a number that is larger by the places in between. That undoes itself here.
    const Real step = Real(value.value, value.error, half) / slopes;
    const Real full_step(step.value, step.error, precision);
    if (!(slopes.least_size() > 0) || !(in_units(full_step.to(half)) < reach)) return {};
    return exact - full_step;
}

// The x near the start with f(x) = 0. Where it ends up is decided with 72 places, so it is always the same solution.
static Real solve(const string &f, const string &start, const Precision &precision) {
    const Precision first{8, precision.limits};
    Real y = decimal(start, first);
    double slope = 0;
    for (int steps = 0;; steps++) {
        const Sloped at_y = ExpressionReader<Sloped>(f, first, "x", Sloped(y, one(y))).read_all();
        const Real step = at_y.value / at_y.slope;
        if (!(step.error < 1e30) || steps == 100) throw EvalError(Failure::Internal, "no solution of " + f + " = 0 near " + start);
        y = Real(y.value - step.value, 0, first);
        slope = at_y.slope.size();
        if ((int)step.value.a.size() <= 4) break;  // below 1 / 10^36
    }
    // The slope everywhere near y can have a far larger error than f(y), if f has large parts that cancel, as zeta(1 - x)
    // near x = 19 does. Then more places make the range near y smaller, and the same zero certain.
    for (int most = precision.limbs + 2;; most *= 2) {
        vector<int> limbs{most};
        while (limbs.back() > first.limbs) limbs.push_back(limbs.back() / 2 + 3);
        optional<Real> z = y;
        for (; z && !limbs.empty(); limbs.pop_back()) z = newton_step(f, z->to({limbs.back(), precision.limits}), slope);
        if (z) return z->to(precision);
        if (most > max(16, 4 * (precision.limbs + 2)))
            throw EvalError(Failure::Internal, "it isn't certain that " + f + " has exactly one zero there");
    }
}

// ---- infinite sums and products ----

namespace {
// The sum of term(k) for k = first, first + 1, ..., or the product
struct Series {
    bool is_product;
    string term;
    ll first;
    bool exact = false, steady = false, scaled = false;  // which ways in terms.hpp work for it, and if a step has a scale

    Series(const string &kind, const string &term, const string &start, Limits &limits);
    ll end(double places, Limits &limits) const;
    Real value(const Precision &precision) const;
    ll scale = 0;  // m in expansion.hpp, if the sum converges too slowly to add up all terms that matter
    bool alternates = false;  // does it need one expansion for even k and one for odd ones?
    bool over_primes = false;  // then the term has "k" where it had "prime(k)"
    PrimeClass which;          // with prime(k,a,q), of the primes p = a (mod q)
    int logs = 0;              // a sum of log(p)^logs times a term, which is then without them
    string full_term;          // with them
    bool with_logs = false;    // does the expansion need powers of log(k), as LogExpansion?
    ll accelerated = 0;        // the k from which on Shape proves that the terms can be accelerated, or 0

private:
    void find_scale(Limits &limits);
    Expansion expansion(ll m, int length, int parity, const Precision &precision, Memory &memory) const;
    LogExpansion log_expansion(ll m, int length, int parity, const Precision &precision, Memory &memory) const;
    Real slow_value(const Precision &precision) const;
    void find_acceleration(Limits &limits);
    Real accelerated_value(const Precision &precision) const;
    Real value_over_primes(const Precision &precision) const;
    void find_ways(Limits &limits);
    bool stays_small(ll k, double places, Memory &memory, Limits &limits) const;
    Real alone(ll k, const Precision &precision, Memory &memory) const;
    optional<Real> after(const Real &last, ll k, Memory &memory) const;
};
}  // namespace

// Calls f for an odd and an even k, because of terms such as 2^(k/2)
template <class Try>
static bool works(ll first, const Try &f) {
    try {
        f(first + 5);
        f(first + 6);
        return true;
    }
    catch (const Unsuited &) {
        return false;
    }
}

// The term with p, written as k, instead of prime(k) or prime(k,a,q); or "" if it isn't a function of p. All of them have
// to be of the same class.
static string with_p(const string &term, PrimeClass &which) {
    static const regex PRIME(R"(^prime\(k(?:,(\d{1,3}),(\d{1,3}))?\))");
    string result;
    optional<pair<ll, ll>> found;
    for (size_t at = 0; at < term.size();) {
        const bool in_name = at > 0 && isalpha(term[at - 1]);
        smatch match;
        const string rest = term.substr(at, 20);
        if (!in_name && regex_search(rest, match, PRIME)) {
            const pair<ll, ll> kind = match[1].matched ? pair{stoll(match[1].str()), stoll(match[2].str())} : pair{1LL, 1LL};
            if (found && *found != kind) return "";
            found = kind, result += 'k', at += match.length();
        }
        else if (!in_name && term[at] == 'k' && (at + 1 == term.size() || !isalpha(term[at + 1]))) return "";
        else result += term[at++];
    }
    if (!found) return "";
    which = {found->first, found->second};
    return result;
}

// The term without its factors log(k) and log(k)^r, as in log(k)^2/(k^2-1), and r; or nothing if it has log(k) elsewhere.
static optional<pair<string, int>> without_logs(const string &term) {
    static const string LOG = "log(k)";
    vector<string> factors{""};  // what is between * and / outside of brackets, with the sign before each one
    int depth = 0;
    for (char letter : term) {
        if (depth == 0 && (letter == '*' || letter == '/')) factors.push_back(string(1, letter));
        else if (depth == 0 && (letter == '+' || (letter == '-' && !factors.back().empty() && factors.back() != "*" && factors.back() != "/" && factors.back().back() != '^')))
            return nullopt;
        else factors.back() += letter;
        depth += (letter == '(') - (letter == ')');
    }
    int logs = 0;
    string rest;
    for (const string &factor : factors) {
        const bool divides = factor[0] == '/', first = factor[0] != '*' && !divides;
        string inside = first ? factor : factor.substr(1);
        bool negative = !inside.empty() && inside[0] == '-';
        if (negative) inside = inside.substr(1);
        int power = 0;
        if (inside == LOG) power = 1;
        else if (inside.size() == LOG.size() + 2 && inside.compare(0, LOG.size() + 1, LOG + "^") == 0 && isdigit((unsigned char)inside.back()))
            power = inside.back() - '0';
        if (power > 0 && !divides) {
            logs += power;
            if (negative) rest += rest.empty() ? "-1" : "*(-1)";
            continue;
        }
        if (factor.find(LOG) != string::npos) return nullopt;
        rest += rest.empty() && !first ? (divides ? "1" + factor : factor.substr(1)) : factor;
    }
    if (logs == 0) return nullopt;
    return pair{rest.empty() ? "1" : rest, logs};
}

Series::Series(const string &kind, const string &term, const string &start, Limits &limits)
    : is_product(kind == "product"), term(term) {
    if (start.empty() || start.size() > 6 || start.find_first_not_of("0123456789") != string::npos)
        throw EvalError(Failure::Internal, "a sum needs a number to start at");
    first = stoll(start);
    PrimeClass of_class;
    const bool has_class = !with_p(term, of_class).empty() && of_class.q > 1;  // these can only be summed like that
    if (!has_class) find_ways(limits);
    try {
        if (has_class) throw EvalError(Failure::Internal, "primes of a class");
        end(100, limits);
        return;
    }
    catch (const EvalError &) {
        const string over_p = with_p(term, which);
        over_primes = !over_p.empty();
        if (over_primes) {
            this->term = full_term = over_p;
            if (const auto without = without_logs(over_p); without && !is_product) this->term = without->first, logs = without->second;
            find_ways(limits);
        }
        find_scale(limits);
        if (scale == 0 && !over_primes && !is_product) find_acceleration(limits);
        if (scale == 0 && !accelerated) throw;
    }
}

void Series::find_ways(Limits &limits) {
    const Precision precision{4, &limits};
    Memory memory;
    exact = works(first, [&](ll k) { ExpressionReader<Quotient>(term, precision, "k", Real(k, precision), memory).read_all(); });
    steady = !is_product && works(first, [&](ll k) {
        const TermStep step = ExpressionReader<TermStep>(term, precision, "k", TermStep::index(k, limits), memory).read_all();
        scaled = scaled || step.scale;
    });
}

// The term, or its logarithm for a product
Expansion Series::expansion(ll m, int length, int parity, const Precision &precision, Memory &memory) const {
    const Expansion f = ExpressionReader<Expansion>(term, precision, "k", Expansion::index(m, length, parity, precision), memory).read_all();
    return is_product && !f.constant ? call("log", f) : f;
}

LogExpansion Series::log_expansion(ll m, int length, int parity, const Precision &precision, Memory &memory) const {
    const LogExpansion index(Expansion::index(m, length, parity, precision));
    return ExpressionReader<LogExpansion>(term, precision, "k", index, memory).read_all();
}

// The smallest m that works, with steps of about a quarter. Without a (-1)^k in it, all k have the same expansion. Powers of
// log(k) are only tried if nothing else works, and not in products.
void Series::find_scale(Limits &limits) {
    const Precision rough{4, &limits};
    Memory memory;
    for (bool logarithms : is_product || over_primes ? vector<bool>{false} : vector<bool>{false, true}) {
        for (ll m = 1; m < 1000; m += 1 + m / 4) {
            for (bool apart : over_primes ? vector<bool>{false} : vector<bool>{false, true}) {
                try {
                    for (int parity : apart ? vector<int>{0, 1} : vector<int>{-1})
                        logarithms ? (void)log_expansion(m, 8, parity, rough, memory) : (void)expansion(m, 8, parity, rough, memory);
                    scale = m, alternates = apart, with_logs = logarithms;
                    return;
                }
                catch (const Unsuited &) {}
            }
        }
    }
}

// The sum of f(k) log(k)^r for k = a, a + step, a + 2 step, ..., for r >= 1. The sum of log(k)^r / k^s is (-1)^r times the
// r-th derivative in s of step^-s zeta(s, a/step). Throws Unsuited where that doesn't work.
static Real log_tail(const Expansion &f, int r, ll a, ll step, const Precision &result) {
    const auto is_zero = [](const Real &x) { return x.value.is_zero() && x.error == 0; };
    if (f.constant) {
        if (!is_zero(*f.constant)) throw Unsuited();
        return Real(0, result);
    }
    // m^s makes the errors larger, as in value_over_primes
    const ll last = f.order + (ll)f.known.size() - 1;
    const Precision precision = result.more(5 + (ll)((double)max(last, 0LL) * log10((double)f.m)));
    const Real log_step = function_at("log", Real(step, precision));
    Real sum(0, precision), m_power(1, precision);  // m^s
    for (ll s = min(0, f.order); s <= last; s++) {
        if (s > 0) m_power = m_power * f.m;
        if (s < f.order) continue;
        const Real &d = f.known[(size_t)(s - f.order)];
        if (is_zero(d)) continue;
        if (s <= 1) {  // log(k)^r / k doesn't converge, not even with (-1)^k
            if (d.least_size() > 0 || s == 1) throw Unsuited();
            continue;
        }
        const Argument exact_s(s, 1, precision);
        const vector<Real> z = zeta_derivatives(exact_s, {{Argument(a, step, precision), 1}}, r, precision);
        // the r-th derivative of step^-s zeta(s, a/step), which is the sum of binomial(r, i) (-log(step))^(r - i) times the
        // i-th derivative of zeta, all over step^s
        Real derivative(0, precision), factor(1, precision);
        ll binomial = 1;
        for (int i = r; i >= 0; i--) {
            derivative = derivative + factor * z[(size_t)i] * binomial;
            factor = -(factor * log_step);
            binomial = binomial * i / (r - i + 1);
        }
        if (step > 1) derivative = derivative / Real(big_pow(step, s, *precision.limits).shift(precision.limbs), 0, precision);
        const Real part = d.to(precision) * m_power * derivative;
        sum = sum + (r % 2 ? -part : part);
    }
    // The rest of f is at most rest (m/k)^S, for S = last + 1. Summed with log(k)^r, that is at most rest (m/a)^S log(a)^r
    // (1 + a / (step (S - 1) steep)), as log(x)^r / x^S falls from a on, and its integral from a on is at most
    // a^(1 - S) log(a)^r / ((S - 1) steep).
    const double S = (double)last + 1, log_a = log((double)a), steep = 1 - r / ((S - 1) * log_a);
    if (S < 2 || steep < 0.1) throw Unsuited();
    const double log2_rest = log2(f.rest + 1e-300) + S * log2((double)f.m / (double)a) + r * log2(log_a) +
                             log2(1 + (double)a / ((double)step * (S - 1) * steep)) + (double)precision.places() * log2(10);
    sum.error += exp2(log2_rest) * (1 + 1e-9);
    return sum.to(result);
}

// The first terms one by one, and the rest from expansions
Real Series::slow_value(const Precision &result) const {
    const Precision precision = result.more(15);
    const double places = (double)precision.places();
    const ll step = alternates ? 2 : 1;
    vector<Real> bernoulli;
    // More of the first terms make the rest shorter. That is worth it if they are fast.
    const double directly = places * (exact ? 3 : 0.6);
    for (ll start = max(first + 2, max((ll)directly, 10 * scale) * step); start < 10000000; start *= 2) {
        start += start % 2;
        const int length = 6 + (int)(places / log10((double)start / (double)scale));
        try {
            Memory memory;
            Real sum(0, precision), leading(0, precision);
            for (int parity : alternates ? vector<int>{0, 1} : vector<int>{-1}) {
                const LogExpansion parts = with_logs ? log_expansion(scale, length, parity, precision, memory)
                                                     : LogExpansion(expansion(scale, length, parity, precision, memory));
                const Expansion &f = parts.parts[0];
                const ll a = start + max(parity, 0);
                for (size_t r = 1; r < parts.parts.size(); r++) sum = sum + log_tail(parts.parts[r], (int)r, a, step, precision);
                if (const size_t needed = bernoulli_needed(f, a, step); needed > bernoulli.size())
                    bernoulli = bernoulli_over_factorials(needed, precision);
                const Tail tail = tail_of_sum(f, a, step, bernoulli);
                sum = sum + tail.sum;
                // sums of (-1)^k / k converge
                leading = leading + tail.leading;
                if (parity == 0 && !tail.leading.value.is_zero()) {
                    Real rest = -function_at("log", Real(2, precision));
                    for (ll k = 1; k < start; k++) rest = rest + Real(k % 2 ? 1 : -1, precision) / k;
                    sum = sum + tail.leading * rest;
                }
            }
            if (leading.least_size() > 0) throw EvalError(Failure::Internal, "the sum of " + term + " doesn't converge");
            Real total(is_product ? 1 : 0, precision);
            for (ll k = first; k < start; k++) {
                const Real value = alone(k, precision, memory);
                total = total + (is_product ? total * value : value);
            }
            return (is_product ? total * exp(sum) : total + sum).to(result);
        }
        catch (const Unsuited &) {}
    }
    throw EvalError(Failure::Internal, "no expansion of " + term + " is good enough");
}

// The first k from which on the term is (-1)^k times a completely monotone function, or the opposite. Shape only needs
// f(k) to be positive at that k for the rules, so it tries a few.
void Series::find_acceleration(Limits &limits) {
    const Precision rough{4, &limits};
    for (ll k = max(first, 1LL); k < first + 1000; k += k < first + 16 ? 1 : k - first) {
        try {
            Memory memory;
            if (ExpressionReader<Shape>(term, rough, "k", Shape::index(k, rough), memory).read_all().alternating) {
                accelerated = k;
                return;
            }
        }
        catch (const Unsuited &) {
            return;
        }
        catch (const EvalError &) {}  // such as the logarithm of a negative number, before k is large enough
    }
}

// Cohen, Rodriguez Villegas and Zagier, "Convergence acceleration of alternating series", 2000, algorithm 1, as in zeta(s):
// the sum of (-1)^j a(j) for j >= 0, where a(j) are the moments of a positive measure on [0, 1], is off by at most 2 a(0) / d
// with n terms and their weights. Here d >= (3 + sqrt(8))^n / 2. A completely monotone a is such a function, by Bernstein's
// theorem: a(x) is the integral of e^(-x t) over a positive measure, so a(j) is that of y^j with y = e^-t.
Real Series::accelerated_value(const Precision &result) const {
    const Precision precision = result.more(10);
    Limits &limits = *precision.limits;
    Memory memory;
    Real total(0, precision);
    for (ll k = first; k < accelerated; k++) total = total + alone(k, precision, memory);
    const ll terms = (ll)((double)(precision.places() + 5) / log10(3 + sqrt(8.0))) + 5;
    BigInt d = 1, next = 3;  // d = ((3 + sqrt(8))^n + (3 - sqrt(8))^n) / 2, from d(n + 1) = 6 d(n) - d(n - 1)
    for (ll i = 0; i < terms; i++) {
        BigInt after = next * 6 - d;
        d = std::move(next);
        next = std::move(after);
        limits.tick(4 * (1 + (ll)d.a.size()));
    }
    // The weights are c / d. Each is at most 1, while c is as large as d, too large for the error of a Real.
    const Real whole_d(d.shift(precision.limbs), 0, precision);
    BigInt b = -1, c = -d;
    Real tail(0, precision);
    double first_size = 0;
    for (ll j = 0; j < terms; j++) {
        c = b - c;
        // The term is (-1)^j a(j) or -(-1)^j a(j), and the weights are for a(j), so they need the sign (-1)^j.
        const Real term = alone(accelerated + j, precision, memory);
        if (j == 0) first_size = term.size();
        const Real weighted = Real(c.shift(precision.limbs), 0, precision) / whole_d * term;
        tail = j % 2 ? tail - weighted : tail + weighted;
        b = b * (2 * (j + terms)) * (j - terms) / ((2 * j + 1) * (j + 1));
        limits.tick(20 * (1 + (ll)d.a.size()));
    }
    const double log2_bound = 1 + log2(first_size + 1e-300) - ((double)terms * log2(3 + sqrt(8.0)) - 1);
    tail.error += exp2(log2_bound + (double)precision.places() * log2(10)) * (1 + 1e-9);
    return (total + tail).to(result);
}

// The first primes one by one, and the rest from an expansion
Real Series::value_over_primes(const Precision &result) const {
    Limits &limits = *result.limits;
    const double places = (double)result.places() + 10;
    // More of the first primes make the expansion shorter. That is worth it if they are fast.
    const ll largest = max((ll)(places * (exact ? 10 : 3)), 30 * scale) + 100;
    // The coefficients can grow like scale^s, so their errors do too.
    const double more_places = log10((double)scale), length = places / (log10((double)largest) - more_places) + 6;
    const Precision precision = result.more(10 + (ll)(length * more_places));
    Memory memory;
    const Expansion f = expansion(scale, (int)length, -1, precision, memory);
    const Real rest = sum_over_primes_above(largest, f, which, logs);
    Real total(is_product ? 1 : 0, precision);
    ll index = 0;
    for (ll p : primes_up_to(largest, limits)) {
        if (which.q > 2 && p % which.q != which.a % which.q) continue;
        if (++index < first) continue;
        const Real value = logs ? ExpressionReader<Real>(full_term, precision, "k", Real(p, precision), memory).read_all()
                                : alone(p, precision, memory);
        total = total + (is_product ? total * value : value);
    }
    if (index < first - 1) throw EvalError(Failure::Internal, "a sum over primes that starts too late");
    return (is_product ? total * exp(rest) : total + rest).to(result);
}

// Does growth.cpp prove that all terms from k on, without their signs, add up to less than 1 / 10^places? For a product,
// that is about term(k) - 1: with S for the sum of their sizes, the product of the rest is between e^-2S and e^S for
// S < 1/2, so it is less than 2.1 S away from 1.
bool Series::stays_small(ll k, double places, Memory &memory, Limits &limits) const {
    const Precision rough{4, &limits};
    const Growth growth = ExpressionReader<Growth>(term, rough, "k", Growth::index(k), memory).read_all();
    // 2^12 times smaller than it has to be, because these bounds are doubles
    return log2_of_sum(is_product ? growth.off_one : growth.most, (double)k) < -places * log2(10) - 12;
}

// The first k where the terms stay that small
ll Series::end(double places, Limits &limits) const {
    Memory memory;
    ll too_early = max(first, 1LL) - 1, end = too_early + 1;
    for (ll step = 1; !stays_small(end, places, memory, limits); step *= 2) {
        if (end > 10000000)
            throw EvalError(Failure::Internal, string("the ") + (is_product ? "product" : "sum") + " of " + term +
                                                   " doesn't converge fast enough");
        too_early = end;
        end += step;
    }
    while (end - too_early > 1) {
        const ll middle = (too_early + end) / 2;
        (stays_small(middle, places, memory, limits) ? end : too_early) = middle;
    }
    return end;
}

// term(k), or term(k) - 1 for a product
Real Series::alone(ll k, const Precision &precision, Memory &memory) const {
    const Real index(k, precision);
    if (exact) try {
        const Quotient value = ExpressionReader<Quotient>(term, precision, "k", index, memory).read_all();
        const BigInt top = is_product ? value.top - value.bottom : value.top;
        return {quotient(top, value.bottom, precision.limbs, *precision.limits), 1.001, precision};
    }
    catch (const Unsuited &) {}  // only for this k
    const Real value = ExpressionReader<Real>(term, precision, "k", index, memory).read_all();
    return is_product ? value - Real(1, precision) : value;
}

// term(k) from the one before, or nothing if that doesn't work for this k, because of a 0 for example
optional<Real> Series::after(const Real &last, ll k, Memory &memory) const try {
    const Precision &precision = last.precision;
    Limits &limits = *precision.limits;
    const TermStep step = ExpressionReader<TermStep>(term, precision, "k", TermStep::index(k, limits), memory).read_all();
    if (step.undefined || !step.ratio) return nullopt;
    const BigInt &top = step.ratio->top, &bottom = step.ratio->bottom;
    const double factor = pow(10, log10_abs(top) - log10_abs(bottom)) * (1 + 1e-6);
    const Real next(multiply(last.value, top, limits) / bottom, last.error * factor + 1, precision);
    return step.scale ? next * *step.scale : next;
}
catch (const Unsuited &) {
    return nullopt;
}

Real Series::value(const Precision &precision) const {
    if (over_primes) return value_over_primes(precision);
    if (accelerated) return accelerated_value(precision);
    if (scale > 0) return slow_value(precision);
    const ll stop = end((double)precision.places(), *precision.limits);
    Memory memory;
    Real total(is_product ? 1 : 0, precision);
    optional<Real> term;
    for (ll k = first; k < stop; k++) {
        term = steady && term ? after(*term, k, memory) : nullopt;
        if (!term) term = alone(k, precision, memory);
        total = total + (is_product ? total * *term : *term);
    }
    total.error += is_product ? total.size() + 1 : 1;
    return total;
}

static Real series(const string &kind, const string &term, const string &start, const Precision &precision) {
    return Series(kind, term, start, *precision.limits).value(precision);
}

// How long a term takes depends on how it is calculated, and it grows about like the number of places.
ll most_places_of_series(const string &kind, const string &term, const string &start, Limits &limits) {
    const Series series(kind, term, start, limits);
    if (series.over_primes && series.logs) return 600;  // measured, with sum(log(prime(k))^3/prime(k)^3,1)
    if (series.over_primes && series.which.q > 2) {  // with sums for each class, so it depends on how many there are
        ll classes = 0;
        for (ll r = 1; r < series.which.q; r++) classes += gcd(r, series.which.q) == 1;
        return classes <= 4 ? 2100 : 1100;  // measured with mod 5 and mod 24
    }
    if (series.over_primes) return !series.exact ? 1100 : series.scale == 1 ? 2100 : 1300;  // measured
    if (series.accelerated) return 1000;  // measured, with sum((-1)^k/log(log(log(k))),16): 7 s at 1,000 places, 36 s at 2,000
    if (series.with_logs) return 450;  // measured, with sum(log(k+1)/(k*(k+1)),1): 2 s at 300 places, 16 s at 600
    if (series.scale > 0) return series.exact ? 3000 : 500;  // measured, with product(1-1/k^3,2) and sum(arctan(1/k^2),1)
    if (!series.exact && !series.steady) return 250;  // each term takes long, and errors are infinite above 10^308
    const double seconds = series.steady ? (series.scaled ? 2e-7 : 3e-9) : 1.1e-7;  // for each term and place
    // From two points on, assume that the logarithm of the time is a line.
    auto log_time = [&](double places) { return log(seconds * places * (double)series.end(places, limits)); };
    const double low = log(1000), high = log(20000), at_low = log_time(1000), at_high = log_time(20000);
    return (ll)exp(min(low + (log(5.0) - at_low) * (high - low) / (at_high - at_low), log(100000.0)));
}

Real evaluate(const string &expression, const Precision &precision) {
    return ExpressionReader<Real>(expression, precision).read_all();
}
