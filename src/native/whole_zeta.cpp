// zeta(s) for whole s >= 2, see zeta_functions.hpp. There are four methods, and the fastest one depends on s and on the
// number of places.

#include <cmath>

#include "native/tools.hpp"
#include "native/zeta_functions.hpp"

// ---- a large s: the primes ----

// zeta(s) is the product of 1 / (1 - 1/p^s) over all primes. Those below m give all terms 1/k^s for k < m, so what is missing
// is less than the sum over k >= m, which is below 1/m^s + m^(1 - s) / (s - 1).
static Real from_primes(ll s, ll n, const Precision &precision) {
    Limits &limits = *precision.limits;
    BigInt inverse = BigInt(1).shift(precision.limbs);
    double error = 1.1, missing = pow(10, (double)precision.places() + (double)(1 - s) * log10((double)n) - log10((double)s - 1));
    for (ll p : primes_up_to(n, limits)) {
        const BigInt part = quotient(inverse, big_pow(p, s, limits), 0, limits);
        if (part.is_zero()) {  // 1/p^s is less than 1 in the last place, and so are the others
            missing = 1.1 + (double)p / (double)(s - 1);
            break;
        }
        inverse -= part;
        error += 1.1;
    }
    Real zeta = Real(1, precision) / Real(inverse, error, precision);
    zeta.error += missing;
    return zeta;
}

// ---- even s: Bernoulli numbers ----

// (2 pi)^s is (44/7)^s times the power of a number close to 1, so nothing gets too large for the errors.
static Real power_of_circle(ll s, const Precision &precision) {
    const Real pi(pi_digits(precision.places(), *precision.limits), 100, precision);
    return power(pi * 7 / 22, s);
}

// zeta(s) = |B(s)| (2 pi)^s / (2 s!) for the Bernoulli number B(s). Its denominator is the product of the primes p for which
// p - 1 divides s (von Staudt and Clausen). So a few places of zeta(s) are enough to find the numerator.
static Real even_zeta(ll s, const Precision &precision) {
    Limits &limits = *precision.limits;
    ll log2_bottom = 0;
    vector<ll> primes;
    for (ll p : primes_up_to(s + 1, limits))
        if (s % (p - 1) == 0) primes.push_back(p), log2_bottom += (ll)log2((double)p) + 1;
    const BigInt bottom = product_of(primes, limits), factorial = product_range(1, s, limits);
    const BigInt top_power = big_pow(44, s, limits), bottom_power = big_pow(7, s, limits);
    const BigInt whole = multiply(multiply(factorial, bottom * 2, limits), bottom_power, limits);

    // The numerator is zeta(s) whole / top_power / power_of_circle(s). It can be too large for the errors, so it is divided by
    // BASE^above here, which makes it less than 1.
    const double digits = max(1.0, log10_abs(whole) - log10_abs(top_power) + 1);
    const int above = (int)digits / BigInt::BASE_DIGITS + 1;
    const Precision enough = Precision::at_least((ll)digits + 20 + (ll)log10((double)s), limits);
    const ll last = (ll)pow(10, (digits + 2) / (double)(s - 1)) + 2;
    Real numerator = Real(quotient(whole, top_power, enough.limbs - above, limits), 2, enough) * from_primes(s, last, enough) /
                     power_of_circle(s, enough);
    numerator.precision.limbs -= above;
    const Precision &places = numerator.precision;
    const BigInt top = (numerator.value * 2 + BigInt(1).shift(places.limbs)).shift(-places.limbs) / 2;  // rounded
    if (!((numerator - Real(top.shift(places.limbs), 0, places)).size() < 0.4))
        throw EvalError(Failure::Internal, "a Bernoulli number isn't certain");

    const Precision more = precision.more(10 + (ll)log10((double)s));
    const Real ratio(quotient(multiply(top, top_power, limits), whole, more.limbs, limits), 2, more);
    return (ratio * power_of_circle(s, more)).to(precision);
}

// ---- odd s: a fast series ----
//
// With V(k) = k^4 - u k^2 + v and U(n, k) = C(n) (k + n/2) / (V(k) V(k + 1) ... V(k + n)), where C(0) = 1 and
//   C(n) = -C(n - 1) n (n^4 - 2 n^2 u + u^2 - 4 v) / (2 (2n - 1)),
// there is a polynomial R(n, k) of degree 2 in k with
//   U(n, k) - U(n + 1, k) = G(n, k + 1) - G(n, k), where G(n, k) = R(n, k) / (V(k) ... V(k + n)).
// (Both sides times the denominators are polynomials, and R comes from comparing them.) So the sum of U(n, k) over k > n is
// that of U(n + 1, k) over k > n + 1 plus t(n) = U(n + 1, n + 1) - G(n, n + 1), and the sum of k / V(k) over k >= 1 is the sum
// of t(n) over n >= 0. This is the series of Amdeberhan and Zeilberger for zeta(3) if u = v = 0. See also Pilehrood and
// Pilehrood, "Simultaneous generation for zeta values by the Markov-WZ method", 2008.
//
// The powers of u or v then give the other zeta(s):
//   for v = 0, the sum is zeta(3) + zeta(5) u + zeta(7) u^2 + ..., and for u = 0, with x = -v, it is
//   zeta(3) + zeta(7) x + zeta(11) x^2 + ..., which needs fewer powers, but only has every second one.
// Each t(n) gives 3 digits, for every s.

// The first coefficients of a power series in u or x
using Coefficients = vector<BigInt>;

// Many coefficients are faster as one long number, with enough places for each.
static BigInt packed(const Coefficients &a, int places) {
    BigInt positive, negative;
    positive.a = negative.a = Limbs((size_t)places * a.size());
    for (size_t i = 0; i < a.size(); i++)
        copy(a[i].a.begin(), a[i].a.end(), (a[i].sign > 0 ? positive : negative).a.begin() + (ptrdiff_t)(i * (size_t)places));
    positive.trim(), negative.trim();
    return positive - negative;
}

static Coefficients unpacked(const BigInt &number, size_t count, int places) {
    Coefficients result(count);
    const BigInt unit = BigInt(1).shift(places);
    bool carry = false;  // a negative coefficient takes 1 from the next one
    for (size_t i = 0; i < count; i++) {
        const size_t start = min(number.a.size(), i * (size_t)places), end = min(number.a.size(), start + (size_t)places);
        BigInt &value = result[i];
        value.a.assign(number.a.begin() + (ptrdiff_t)start, number.a.begin() + (ptrdiff_t)end);
        value.trim();
        if (carry) value += 1;
        carry = value.a.size() > (size_t)places || (value.a.size() == (size_t)places && value.a.back() >= BigInt::BASE / 2);
        if (carry) value -= unit;
        if (number.sign < 0) value = -value;
    }
    return result;
}

static int longest(const Coefficients &a) {
    size_t limbs = 0;
    for (const BigInt &value : a) limbs = max(limbs, value.a.size());
    return (int)limbs;
}

static Coefficients multiply(const Coefficients &a, const Coefficients &b, Limits &limits) {
    const size_t count = a.size();
    const int limbs_a = longest(a), limbs_b = longest(b);
    if (count >= 4 && min(limbs_a, limbs_b) >= 8) {
        const int places = limbs_a + limbs_b + 1;
        return unpacked(multiply(packed(a, places), packed(b, places), limits), count, places);
    }
    Coefficients result(count);
    for (size_t i = 0; i < count; i++) {
        if (a[i].is_zero()) continue;
        for (size_t j = 0; i + j < count; j++)
            if (!b[j].is_zero()) result[i + j] += multiply(a[i], b[j], limits);
    }
    return result;
}

static Coefficients operator+(Coefficients a, const Coefficients &b) {
    for (size_t i = 0; i < a.size(); i++) a[i] += b[i];
    return a;
}

// a (constant + slope u)
static Coefficients times(const Coefficients &a, const BigInt &constant, const BigInt &slope) {
    Coefficients result(a.size());
    for (size_t i = 0; i < a.size(); i++) {
        result[i] = a[i] * constant;
        if (i > 0) result[i] += a[i - 1] * slope;
    }
    return result;
}

// As in constants.cpp: t / q is the sum for some n, and p / q the factor for those after it.
struct ZetaPart {
    Coefficients p, q, t;
};

// t(n) / t(n - 1), without the last factor of t(n), which goes into t
static ZetaPart zeta_part(ll n, bool every_second, size_t count) {
    const BigInt m = n, odd = 2 * n + 1, even = 2 * n + 2, m2 = m * m, odd2 = odd * odd, even2 = even * even;
    Coefficients one(count);
    one[0] = 1;
    ZetaPart part{one, one, {}};
    if (every_second) {
        const BigInt m4 = m2 * m2;
        if (n == 0) part.q = times(times(one, 4, -4), 16, -1);
        else {
            part.p = times(times(one, -(m * m4), -(m * 4)), m4, -1);
            part.q = times(times(one, odd * 2 * odd2 * odd2, -(odd * 2)), even2 * even2, -1);
        }
        const BigInt last = ((((m * 205 + 1070) * m + 2307) * m + 2628) * m + 1667) * m * m + m * 558 + 77;
        part.t = times(part.p, last, -((m * 25 + 40) * m + 17));
    }
    else {
        if (n == 0) part.q = times(times(one, 16, -16), 4, -1);
        else {
            part.p = times(times(times(one, -(m * m2), m), m2, -1), m2, -1);
            const BigInt cube = odd * odd2 * 8;
            part.q = times(times(one, cube * odd2, -cube), even2, -1);
        }
        const BigInt last = (((m * 205 + 660) * m + 782) * m + 404) * m + 77;
        part.t = times(part.p, last, -((m * 62 + 84) * m + 30));
        for (size_t i = 2; i < count; i++) part.t[i] += part.p[i - 2];
    }
    return part;
}

// The parts "from" to "to" - 1 joined. Only t / q and p / q matter, so if q gets longer than "most" limbs, all three lose
// the same number of their last ones.
static ZetaPart zeta_parts(ll from, ll to, bool every_second, size_t count, bool last, int most, Limits &limits) {
    if (to - from == 1) return zeta_part(from, every_second, count);
    const ll middle = (from + to) / 2;
    const ZetaPart left = zeta_parts(from, middle, every_second, count, false, most, limits),
                   right = zeta_parts(middle, to, every_second, count, last, most, limits);
    ZetaPart both{{}, multiply(left.q, right.q, limits), multiply(left.t, right.q, limits) + multiply(left.p, right.t, limits)};
    if (!last) both.p = multiply(left.p, right.p, limits);  // nothing comes after the last one
    if (const int unused = (int)both.q[0].a.size() - most; unused > 0)
        for (Coefficients *part : {&both.p, &both.q, &both.t})
            for (BigInt &value : *part) value = value.shift(-unused);
    return both;
}

static size_t powers_for(ll s) { return (size_t)(s % 4 == 3 ? (s + 1) / 4 : (s - 1) / 2); }

static Real odd_zeta(ll s, const Precision &result_precision) {
    const bool every_second = s % 4 == 3;
    const size_t count = powers_for(s);
    const Precision precision = result_precision.more(10 + (ll)count / 2);
    Limits &limits = *precision.limits;
    // The coefficients of t(n) without signs are less than 5 (n + 1)^6 / 1024^n, and so is their sum from there on: a factor
    // of t(0) is 1 / (1 - u), with all coefficients 1. The rest is a power series for |u| < 3, so if all coefficients get the
    // sign +, its value at u = 1 is a bound for each. There t(n) / t(n - 1), without the last factor, is below 1 / 1024. The
    // same is true for x.
    ll terms = 1;
    while (3.0102 * (double)terms < (double)precision.places() + 1 + 6 * log10((double)terms + 1)) terms += terms / 1000 + 1;
    // Rounding the long numbers is off by less than 1 / BASE^2 of the last place each time. With the sign + everywhere and
    // u = 1, q / q[0] is below (1 + 1/1^2) (1 + 1/2^2) ... < 4, and t / q is small too, so that can't add up to 1.
    const ZetaPart sum = zeta_parts(0, terms, every_second, count, true, precision.limbs + 4, limits);

    // t / q as a power series, all divided by a power of 10 so that q[0] is just below 1
    const int moved = precision.limbs - (int)sum.q[0].a.size();
    auto rounded = [&](const BigInt &x) { return Real(x.shift(moved), 1, precision); };
    const Real inverse = Real(1, precision) / rounded(sum.q[0]);
    vector<Real> value, q;
    for (size_t i = 0; i < count; i++) {
        q.push_back(rounded(sum.q[i]) * inverse);
        value.push_back(rounded(sum.t[i]) * inverse);
        for (size_t j = 1; j <= i; j++) value[i] = value[i] - q[j] * value[i - j];
    }
    value.back().error += 2;
    return value.back().to(result_precision);
}

// ---- all others: an alternating series ----

// 1 - 1/2^s + 1/3^s - ... = (1 - 2^(1 - s)) zeta(s). Cohen, Rodriguez Villegas and Zagier, "Convergence acceleration of
// alternating series", 2000, algorithm 1: N terms with certain weights are off by about 5.8^-N, as 1/(k + 1)^s is the integral
// of x^k times a density on [0, 1].
static ll alternating_terms(const Precision &precision) {
    return (ll)((double)(precision.places() + 5) / log10(3 + sqrt(8.0))) + 5;
}

// The weights are c(k) / d for k < N, with c(k) = (-1)^k (|b(k + 1)| + ... + |b(N)|), where b(j) are the coefficients of a
// Chebyshev polynomial and d is the sum of all |b(j)|. From the last one down, w(n) = c(n - 1) + the sum of w(p n) / p^s over
// the primes p that aren't larger than those in n, so w(1) is the whole sum, with one product for each n.
//
// w(n) only counts divided by n^s. So it doesn't need its last e(n) limbs, where BASE^e(n) <= n^s, and an error of 1 there
// is at most 1 in w(1).
static Real alternating_zeta(ll s, const Precision &precision) {
    Limits &limits = *precision.limits;
    const ll terms = alternating_terms(precision);
    vector<int> factor(terms + 1);  // the smallest prime in each number
    vector<BigInt> inverse(terms + 1);  // 1 / p^s, for those where that is faster than a few divisions
    vector<vector<ll>> divisors(terms + 1);  // the others: numbers with the product p^s
    const int spare = 2;                // limbs
    const int limbs = (int)((double)terms * log10(3 + sqrt(8.0)) / BigInt::BASE_DIGITS) + 2 + spare;  // more than d has
    for (ll p : primes_up_to(terms, limits)) {
        for (ll n = p; n <= terms; n += p)
            if (factor[n] == 0) factor[n] = (int)p;
        ll at_once = 1, short_power = p;  // p^at_once is a short number
        while (at_once < s && BigInt::is_short(short_power * p)) at_once++, short_power *= p;
        if ((s + at_once - 1) / at_once <= 4 + min(limbs / 60, 8)) {
            for (ll left = s; left > 0; left -= at_once) divisors[p].push_back(left >= at_once ? short_power : power(p, (int)left));
        }
        else inverse[p] = quotient(BigInt(1), big_pow(p, s, limits), limbs, limits);
    }
    auto unneeded = [&](ll n) { return (int)min((double)limbs, floor((double)s * log10((double)n) / BigInt::BASE_DIGITS)); };

    vector<BigInt> weighted(terms / 2 + 1);
    BigInt b = big_pow(2, 2 * terms - 1, limits), c = b;  // |b(n)| and |c(n - 1)|
    for (ll n = terms; n > 1; n--) {
        const int fewer = unneeded(n);
        BigInt w = c.shift(spare - fewer);
        if (n % 2 == 0) w = -w;
        if (n <= terms / 2) w += weighted[n], weighted[n] = 0;
        const ll p = factor[n];
        const int gained = fewer - unneeded(n / p);
        if (!divisors[p].empty()) {
            w = w.shift(gained);
            for (ll divisor : divisors[p]) w /= divisor;
            weighted[n / p] += w;
            limits.tick((ll)divisors[p].size() * (1 + (ll)w.a.size()));
        }
        else {
            const int moved = limbs - gained, rough = max(0, min(moved, moved - (int)w.a.size()));
            weighted[n / p] += multiply(w, rough ? inverse[p].shift(-rough) : inverse[p], limits).shift(rough - moved);
        }
        b = b * (2 * n - 1) * n / (2 * (terms + n - 1)) / (terms - n + 1);
        c += b;
        limits.tick(6 * (1 + (ll)b.a.size()));
    }
    const BigInt d = c + 1;
    // Every n adds less than 4 to the error: from dropping limbs of c, of 1 / p^s twice, and of the product, or from dividing.
    // All of that is nothing compared to BASE^2, and d is over 10^(places + 5).
    const Real alternating(quotient(c.shift(spare) + weighted[1], d.shift(spare), precision.limbs, limits), 2, precision);
    return alternating + alternating / Real((big_pow(2, s - 1, limits) - BigInt(1)).shift(precision.limbs), 0, precision);
}

// ---- which one ----

Real zeta_of_whole(ll s, const Precision &precision) {
    if (s < 2 || s > 1000000) throw EvalError(Failure::Internal, "zeta needs a whole number from 2 to 1000000");
    const double places = (double)precision.places();
    // so many of the first numbers matter for the primes
    const double last = pow(10, (places + 1) / (double)(s - 1)) + 2;
    auto primes = [&] { return from_primes(s, (ll)last, precision.more(6)).to(precision); };
    if (s % 2 == 0) return last < max(30.0, (double)s / 15) ? primes() : even_zeta(s, precision);
    // measured for 100 to 10,000 places: how long each takes, compared to one power of u or x in the series
    const double by_series = (double)powers_for(s), by_weights = 0.09 * pow(places, 0.55),
                 by_primes = by_weights * 6 * last / log(last + 1) / (double)alternating_terms(precision);
    if (by_primes < min(by_weights, by_series)) return primes();
    return by_series < by_weights ? odd_zeta(s, precision) : alternating_zeta(s, precision);
}
