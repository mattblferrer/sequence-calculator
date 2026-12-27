// The rest of an infinite sum over primes, see prime_sums.hpp.
//
// f(p) = c2/p^2 + c3/p^3 + ..., so its sum only needs P(s), the sum of 1/p^s over the primes p > n. The Euler product gives
//   L(s) = log zeta(s) + the sum of log(1 - 1/p^s) over the primes p <= n = P(s) + P(2s)/2 + P(3s)/3 + ...
// and Moebius inversion P(s) = the sum of mu(k)/k L(k s) for k = 1, 2, 3, ...
// Cohen, "High precision computation of Hardy-Littlewood constants", 1998, does the same for products.

#include "native/prime_sums.hpp"

#include <cmath>

#include "native/constants.hpp"
#include "native/tools.hpp"

static const double UP = 1 + 1e-9;

// a / b for 0 < b < 10^9, in place, because there are millions of them
static void divide(BigInt &a, ll b) {
    ll rest = 0;
    for (size_t i = a.a.size(); i-- > 0;) {
        const ll x = rest * BigInt::BASE + a.a[i];
        a.a[i] = (int)(x / b);
        rest = x % b;
    }
    a.trim();
}

// zeta(0), zeta(1), ..., zeta(last), where the first two mean nothing.
//
// Cohen, Rodriguez Villegas and Zagier, "Convergence acceleration of alternating series", 2000, algorithm 1: N terms of
// 1 - 1/2^s + 1/3^s - ... = (1 - 2^(1-s)) zeta(s) with certain weights are off by less than 1/d, where d is about
// 5.8^N / 2. It works because 1/(k+1)^s is the integral of x^k times a density on [0, 1]. The weights are the same for
// every s, so each step from s to s + 1 only divides by k + 1.
static vector<Real> zeta_values(ll last, const Precision &precision) {
    Limits &limits = *precision.limits;
    const ll terms = (ll)((double)precision.places() / log10(3 + sqrt(8.0))) + 3;
    // d = ((3 + sqrt(8))^N + (3 - sqrt(8))^N) / 2, from the recurrence d(N + 1) = 6 d(N) - d(N - 1)
    BigInt d = 1, next = 3;
    for (ll i = 0; i < terms; i++) {
        BigInt after = next * 6 - d;
        d = std::move(next);
        next = std::move(after);
        limits.tick(4 * (1 + (ll)d.a.size()));
    }
    vector<BigInt> parts;  // weight / (k + 1)^s
    BigInt b = -1, c = -d;
    for (ll k = 0; k < terms; k++) {
        c = b - c;
        parts.push_back(quotient(c, d, precision.limbs, limits));
        divide(parts.back(), k + 1);
        b = b * (2 * (k + terms)) * (k - terms) / ((2 * k + 1) * (k + 1));
        limits.tick(20 * (1 + (ll)d.a.size()));
    }
    vector<Real> zeta(2, Real(0, precision));
    Real power(1, precision);  // 2^(1-s)
    for (ll s = 2; s <= last; s++) {
        BigInt sum;
        ll work = 0;
        for (ll k = 0; k < (ll)parts.size(); k++) {
            divide(parts[k], k + 1);
            sum += parts[k];
            work += 2 + 2 * (ll)parts[k].a.size();
        }
        while (!parts.empty() && parts.back().is_zero()) parts.pop_back();
        limits.tick(work);
        power = power / 2;
        // every part is off by less than 2, as each division adds less than 1 and halves what was there
        zeta.push_back(Real(std::move(sum), 2 * (double)terms + 2, precision) / (Real(1, precision) - power));
    }
    return zeta;
}

// log(zeta(s)). For a large s, it is close to 0, and then 2 artanh((zeta(s) - 1) / (zeta(s) + 1)) only needs a few terms.
static Real log_of_zeta(ll s, const Real &zeta) {
    if (s < 8) return function_at("log", zeta);
    const Real one(1, zeta.precision), x = (zeta - one) / (zeta + one), square = x * x;
    Real sum = x, power = x;
    for (ll i = 3; !power.value.is_zero(); i += 2) {
        power = power * square;
        sum = sum + power / i;
    }
    sum.error += power.error;  // for the terms after that, which are smaller than this together
    return sum * 2;
}

// L(0), L(1), ..., L(last), where the first two mean nothing
static vector<Real> logarithms_without(const vector<ll> &primes, ll last, const Precision &precision) {
    Limits &limits = *precision.limits;
    // log(1 - 1/p^s) = -(1/p^s + 1/p^(2s)/2 + ...), so this only needs their sums. From 1/2^end on, they are below 1.
    const ll end = (ll)((double)precision.places() * log2(10)) + 1;
    vector<BigInt> sums(end + 1);
    for (ll p : primes) {
        BigInt power = BigInt(1).shift(precision.limbs);
        for (ll s = 1; s <= end; s++) {
            divide(power, p);
            if (power.is_zero()) break;
            sums[s] += power;
            limits.tick(2 + 2 * (ll)power.a.size());
        }
    }
    vector<Real> result = zeta_values(last, precision);
    for (ll s = 2; s <= last; s++) {
        result[s] = log_of_zeta(s, result[s]);
        BigInt small;
        for (ll k = 1; k * s <= end; k++) small += sums[k * s] / k;
        // Every power is off by less than 2, and every division by 1. What is left out is less than
        // 3 / 2^end + 3 / 2^(end+1) + ..., as the sum of 1/k^s for k >= 2 is less than 3 / 2^s.
        const double count = (double)end / (double)s + 1;
        result[s] = result[s] - Real(std::move(small), 2 * (double)primes.size() * (1 + log(count)) + count + 6, precision);
    }
    return result;
}

static int moebius(ll n) {
    int result = 1;
    for (ll p = 2; p * p <= n; p++) {
        if (n % p) continue;
        n /= p;
        if (n % p == 0) return 0;
        result = -result;
    }
    return n > 1 ? -result : result;
}

Real sum_over_primes_above(ll n, const Expansion &f) {
    if (f.constant) {
        if (f.constant->least_size() > 0) throw EvalError(Failure::Internal, "a sum over primes that doesn't converge");
        return Real(0, f.constant->precision);
    }
    const Precision &precision = f.known[0].precision;
    const ll last = f.order + (ll)f.known.size() - 1;
    if (last < 2) throw EvalError(Failure::Internal, "too few parts for a sum over primes");
    vector<Real> c(last + 1, Real(0, precision));
    Real power(1, precision);  // m^s
    double size = 0;
    for (ll s = min(0, f.order); s <= last; s++) {
        if (s > 0) power = power * f.m;
        if (s < f.order) continue;
        const Real &d = f.known[s - f.order];
        size += d.size();
        if (s >= 2) c[s] = d * power;
        else if (d.least_size() > 0) throw EvalError(Failure::Internal, "a sum over primes that doesn't converge");
    }

    const vector<Real> logarithms = logarithms_without(primes_up_to(n, *precision.limits), last, precision);
    Real sum(0, precision);
    for (ll s = 2; s <= last; s++) {
        Real factor(0, precision);  // of L(s): the sum of mu(k)/k c(s/k)
        for (ll k = 1; 2 * k <= s; k++) {
            if (s % k) continue;
            if (const int sign = moebius(k)) factor = factor + c[s / k] * sign / k;
        }
        sum = sum + factor * logarithms[s];
    }
    // What is left out, with L(s) < 1.02 n^(1-s) / (s-1), as the primes are only some of the numbers above n:
    // The L(s) with s > last add up to less than 1.1 / (n^last last) for each c(j), as s goes up in steps of j, and that is at most its d times m^last.
    // The rest of f adds up to at most f.rest m^(last+1) / (n^last last).
    const double ratio = log10((double)f.m / (double)n) * (double)last;
    sum.error += (1.1 * size + f.rest * (double)f.m) * pow(10, ratio + (double)precision.places()) / (double)last * UP;
    return sum;
}
