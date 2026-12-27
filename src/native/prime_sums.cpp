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
#include "native/zeta_functions.hpp"

#include <numeric>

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

// ---- primes of a class, and sums with log(p) ----
//
// Q_c(t) is the sum of log(p)^r / p^t over the primes p > n with p = c (mod q). The Euler products of the L-functions of the
// characters chi mod q give, with orthogonality,
//   Lambda_c(t) = (-1)^r (d/dt)^r of (1/phi(q)) sum over chi of conj(chi(c)) log L_n(t, chi)
//               = the sum over m >= 1 of m^(r-1) times the sum of Q_b(m t) over the classes b with b^m = c,
// where L_n is L without the factors of the primes p <= n. So Q_c(t) is Lambda_c(t) minus the Q of larger t, which are
// smaller and smaller. Languasco and Zaccagnini, "Computing the Mertens and Meissel-Mertens constants for sums over
// arithmetic progressions", 2010, use the same identities.

namespace {
// The numbers below q without a common factor with q, and the characters of that group. chi(r) = e^(2 pi i j / order), with
// j = values[chi][r], or -1 if r has a common factor with q.
struct Characters {
    ll q, order = 1;
    vector<ll> residues;
    vector<vector<int>> values;
};
}  // namespace

static Characters characters_mod(ll q) {
    Characters result{q, 1, {}, {}};
    for (ll r = 1; r < q; r++)
        if (gcd(r, q) == 1) result.residues.push_back(r);
    for (ll r : result.residues) {
        ll order = 1;
        for (ll x = r; x != 1; x = x * r % q) order++;
        result.order = lcm(result.order, order);
    }
    vector<ll> generators;  // each one outside of what the earlier ones make
    vector<char> made(q, 0);
    made[1] = 1;
    for (ll r : result.residues) {
        if (made[r]) continue;
        generators.push_back(r);
        for (bool more = true; more;) {
            more = false;
            for (ll x = 1; x < q; x++)
                if (made[x] && !made[x * r % q]) made[x * r % q] = 1, more = true;
        }
    }
    // Every choice of values on the generators that is a homomorphism gives a character.
    vector<ll> choice(generators.size(), 0);
    while (true) {
        vector<int> value(q, -1);
        value[1] = 0;
        vector<ll> reached{1};
        bool fits = true;
        for (size_t i = 0; i < reached.size() && fits; i++)
            for (size_t g = 0; g < generators.size() && fits; g++) {
                const ll next = reached[i] * generators[g] % q;
                const int j = (int)((value[reached[i]] + choice[g]) % result.order);
                if (value[next] < 0) value[next] = j, reached.push_back(next);
                else fits = value[next] == j;
            }
        if (fits) result.values.push_back(value);
        size_t g = 0;
        while (g < choice.size() && ++choice[g] == result.order) choice[g++] = 0;
        if (g == choice.size()) break;
    }
    if (result.values.size() != result.residues.size()) throw EvalError(Failure::Internal, "the characters are wrong");
    return result;
}

// H_r(s) = the sum of 1/k^s over the k >= 1 with k = r (mod q), for s = 0 to last, where the first two mean nothing.
//
// The first N of these k one by one, and the rest from the Euler-Maclaurin formula, which for t^-s from x on in steps of q is
//   x^-s (x / (q (s - 1)) + 1/2 + the sum of b(i) (s)_(2i-1) (q / x)^(2i-1) for i = 1 to M),
// with b(i) = B(2i) / (2i)! and (s)_j = s (s + 1) ... (s + j - 1). As all derivatives of t^-s have the same sign, the rest
// is at most twice the last of these terms. They change from s to s + 1 by small factors, so each s takes little time.
static vector<vector<Real>> residue_zeta_values(ll q, const vector<ll> &residues, ll last, const Precision &result) {
    Limits &limits = *result.limits;
    const double places = (double)result.places();
    // log10 of the bound for the rest, which is largest for s = 2
    auto log10_rest = [&](double s, double x, ll m) {
        return log10(6.6) - 2 * (double)m * log10(2 * M_PI) + (lgamma(s + 2 * (double)m - 1) - lgamma(s)) / log(10) +
               (2 * (double)m - 1) * log10((double)q / x) - s * log10(x);
    };
    ll n = (ll)(0.6 * places) + 10, m = 1;
    while (log10_rest(2, (double)(n * q + 1), m) > -places - 3)
        if (++m > 4 * n) n *= 2, m = 1;
    const Precision precision = result.more(10 + (ll)log10((double)(n + m) * (double)last * (double)residues.size() + 1));
    const vector<Real> b = bernoulli_over_factorials((size_t)m, precision);

    vector<vector<Real>> values(residues.size());
    for (size_t index = 0; index < residues.size(); index++) {
        const ll r = residues[index], x = r + n * q;
        vector<BigInt> first;  // 1 / k^s for k = r, r + q, ..., each off by less than 2
        for (ll k = r; k < x; k += q) first.push_back(quotient(BigInt(1), BigInt(k), precision.limbs, limits));
        BigInt power = quotient(BigInt(1), BigInt(x), precision.limbs, limits);  // x^-s
        // the terms of the rest without x^-s, for s = 2
        vector<Real> terms;
        const Real ratio = Real(q, precision) / x, square = ratio * ratio;
        Real factor = ratio * 2;  // (2)_(2i-1) (q / x)^(2i-1) = (2i)! (q / x)^(2i-1)
        for (ll i = 1; i <= m; i++) {
            if (i > 1) factor = factor * square * ((2 * i - 1) * (2 * i));
            terms.push_back(b[i - 1] * factor);
        }
        values[index].assign(2, Real(0, result));
        for (ll s = 2; s <= last; s++) {
            BigInt sum;
            for (size_t j = 0; j < first.size(); j++) {
                const ll k = r + (ll)j * q;
                divide(first[j], k);
                sum += first[j];
                limits.tick(4 + 4 * (ll)first[j].a.size());
            }
            while (!first.empty() && first.back().is_zero()) first.pop_back();
            divide(power, x);
            Real bracket = Real(x, precision) / (q * (s - 1)) + Real(1, precision) / 2;
            for (size_t i = 0; i < terms.size(); i++) {  // (s)_(2i+1) / (s-1)_(2i+1) = (s + 2i) / (s - 1), counted from 0
                if (s > 2) terms[i] = terms[i] * (s + 2 * (ll)i) / (s - 1);
                bracket = bracket + terms[i];
            }
            const double rest = pow(10, log10_rest((double)s, (double)x, m) + (double)precision.places());
            const Real tail = bracket * Real(power, 2, precision);
            values[index].push_back((Real(sum, 2 * (double)first.size() + 2, precision) + tail).to(result));
            values[index].back().error += rest + 1;
        }
    }
    return values;
}

// log z for z > 0, faster near 1
static Real log_near_one(const Real &z) {
    const Real one(1, z.precision);
    if ((z - one).size() > 1.0 / 16) return function_at("log", z);
    const Real x = (z - one) / (z + one), square = x * x;  // log z = 2 artanh x
    Real sum = x, power = x;
    for (ll i = 3; !power.value.is_zero(); i += 2) {
        power = power * square;
        sum = sum + power / i;
    }
    sum.error += power.error + 1;
    return sum * 2;
}

static Real arctan_near_zero(const Real &y) {
    if (y.size() > 1.0 / 16) return function_at("arctan", y);
    const Real square = y * y;
    Real sum = y, power = y;
    for (ll i = 3; !power.value.is_zero(); i += 2) {
        power = -power * square;
        sum = sum + power / i;
    }
    sum.error += power.error + 1;
    return sum;
}

// The sum of log(p)^r / p^t over the primes p > n is at most this, for t > 1 + r / log(n)
static double log10_bound(ll n, int r, ll t) {
    const double log_n = log((double)n), steep = 1 - r / (((double)t - 1) * log_n);
    if (steep <= 0.1) return INFINITY;
    // in logarithms, as n^(1 - t) is often below the smallest double
    const double log10_n = log10((double)n);
    return (1 - (double)t) * log10_n + log10(1.1 / ((double)t - 1) / steep + 1 / (double)n) + r * log10(log_n);
}

// Lambda_c(t) for each class and t = 0 to last, without the primes p <= n. Both entries 0 and 1 mean nothing.
static vector<vector<Real>> lambdas(const Characters &group, const vector<ll> &primes, int r, ll last, const Precision &precision) {
    Limits &limits = *precision.limits;
    const size_t count = group.residues.size();
    vector<size_t> class_of(group.q, 0);
    for (size_t i = 0; i < count; i++) class_of[group.residues[i]] = i;

    // the sums of log(p)^r / p^u over the primes p <= n of each class. From 1/2^end on, they are below 1.
    const ll end = (ll)((double)precision.places() * log2(10)) + 1;
    vector<vector<Real>> small(count, vector<Real>(end + 1, Real(0, precision)));
    Logarithms logarithm(precision);
    for (ll p : primes) {
        if (gcd(p, group.q) != 1) continue;
        const Real factor = r ? power(logarithm(p), r) : Real(1, precision);
        BigInt power = BigInt(1).shift(precision.limbs);
        for (ll u = 1; u <= end; u++) {
            divide(power, p);
            if (power.is_zero()) break;
            Real &sum = small[class_of[p % group.q]][u];
            sum = sum + (r ? factor * Real(power, 2, precision) : Real(power, 2, precision));
            limits.tick(2 + 2 * (ll)power.a.size());
        }
    }

    // (-1)^r (d/dt)^r log L(t, chi), with its real and imaginary parts
    vector<vector<pair<Real, Real>>> logs(group.values.size());
    const Real zero(0, precision), circle = function_at("arctan", Real(1, precision)) * 8;
    vector<Real> cosine, sine;  // of 2 pi j / order
    for (ll j = 0; j < group.order; j++) {
        if (4 * j % group.order == 0) {  // exactly 1, 0, -1 or 0
            const int quarter = (int)(4 * j / group.order);
            cosine.push_back(Real(quarter == 0 ? 1 : quarter == 2 ? -1 : 0, precision));
            sine.push_back(Real(quarter == 1 ? 1 : quarter == 3 ? -1 : 0, precision));
        } else {
            cosine.push_back(function_at("cos", circle * j / group.order));
            sine.push_back(function_at("sin", circle * j / group.order));
        }
    }
    if (group.q == 1) {
        logs[0].assign(2, {zero, zero});
        for (ll t = 2; t <= last; t++) {
            const vector<Real> z = zeta_derivatives(Argument(t, 1, precision), {{Argument(1, 1, precision), 1}}, r, precision);
            // the power series of log zeta(t + e) in e, from that of zeta(t + e)
            vector<Real> series, logarithm{log_near_one(z[0])};
            Real factorial(1, precision);
            for (int i = 0; i <= r; i++) {
                if (i > 0) factorial = factorial * i;
                series.push_back(z[i] / factorial);
            }
            for (int i = 1; i <= r; i++) {
                Real sum = series[i];
                for (int k = 1; k < i; k++) sum = sum - logarithm[k] * series[i - k] * k / i;
                logarithm.push_back(sum / series[0]);
            }
            logs[0].push_back({logarithm[r] * factorial * (r % 2 ? -1 : 1), zero});
        }
    } else {
        if (r > 0) throw EvalError(Failure::Internal, "a sum over primes of a class with logarithms");
        const vector<vector<Real>> h = residue_zeta_values(group.q, group.residues, last, precision);
        for (size_t chi = 0; chi < group.values.size(); chi++) {
            logs[chi].assign(2, {zero, zero});
            for (ll t = 2; t <= last; t++) {
                Real a = zero, b = zero;
                for (size_t i = 0; i < count; i++) {
                    const int j = group.values[chi][group.residues[i]];
                    a = a + cosine[j] * h[i][t];
                    b = b + sine[j] * h[i][t];
                }
                // L(t, chi) is within 1 - zeta(2) + 1 < 1 of 1, so a > 0
                if (b.value.is_zero() && b.error == 0) logs[chi].push_back({log_near_one(a), zero});
                else logs[chi].push_back({log_near_one(a * a + b * b) / 2, arctan_near_zero(b / a)});
            }
        }
    }

    vector<vector<Real>> result(count, vector<Real>(2, zero));
    for (size_t c = 0; c < count; c++) {
        for (ll t = 2; t <= last; t++) {
            Real sum = zero;
            for (size_t chi = 0; chi < group.values.size(); chi++) {
                // the real part of conj(chi(c)) log L
                const int j = group.values[chi][group.residues[c]];
                sum = sum + cosine[j] * logs[chi][t].first + sine[j] * logs[chi][t].second;
            }
            sum = sum / (ll)count;
            // the primes p <= n: m^(r-1) times the sum over the classes b with b^m = c of log(p)^r / p^(m t)
            for (ll m = 1; m * t <= end; m++) {
                for (size_t b = 0; b < count; b++) {
                    ll power = 1;
                    for (ll i = 0; i < m; i++) power = power * group.residues[b] % group.q;
                    if (power != group.residues[c]) continue;
                    if (r == 0) sum = sum - small[b][m * t] / m;
                    else sum = sum - small[b][m * t] * (ll)pow((double)m, r - 1);
                }
            }
            sum.error += 3 * pow(log((double)primes.back() + 1), r) + 3;  // for u > end
            result[c].push_back(sum);
        }
    }
    return result;
}

Real sum_over_primes_above(ll n, const Expansion &f, const PrimeClass &which, int logs) {
    if (which.q <= 2 && logs == 0) return sum_over_primes_above(n, f);
    if (f.constant) {
        if (f.constant->least_size() > 0) throw EvalError(Failure::Internal, "a sum over primes that doesn't converge");
        return Real(0, f.constant->precision);
    }
    if (which.q > 100 || gcd(which.a, which.q) != 1 || logs > 10) throw EvalError(Failure::Internal, "a class of primes that is too large");
    const Precision &precision = f.known[0].precision;
    const double places = (double)precision.places();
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

    const Characters group = which.q <= 2 ? Characters{1, 1, {0}, {{0}}} : characters_mod(which.q);
    const size_t count = group.residues.size();
    // Q(t) for t > most is so small that it is left out
    ll most = 2;
    while (log10_bound(n, logs, most + 1) > -places - 5 - (logs + 1) * log10((double)most + 2) - log10((double)count))
        if (++most > 100000) throw EvalError(Failure::Internal, "a sum over primes that converges too slowly");
    const vector<vector<Real>> lambda = lambdas(group, primes_up_to(n, *precision.limits), logs, most, precision);

    // from the largest t down: Q_c(t) = Lambda_c(t) minus m^(r-1) Q_b(m t) for m >= 2 and b^m = c
    vector<vector<Real>> q(count, vector<Real>(most + 1, Real(0, precision)));
    for (ll t = most; t >= 2; t--) {
        for (size_t index = 0; index < count; index++) {
            Real sum = lambda[index][t];
            for (ll m = 2; m * t <= most; m++) {
                for (size_t b = 0; b < count; b++) {
                    ll power = 1;
                    for (ll i = 0; i < m; i++) power = power * group.residues[b] % group.q;
                    if (power != group.residues[index]) continue;
                    if (logs == 0) sum = sum - q[b][m * t] / m;
                    else sum = sum - q[b][m * t] * (ll)pow((double)m, logs - 1);
                }
            }
            sum.error += 1;  // for m t > most
            q[index][t] = sum;
        }
    }

    size_t index = 0;
    while (index < count && group.residues[index] != which.a % max(which.q, 1LL)) index++;
    if (which.q <= 2) index = 0;
    Real sum(0, precision);
    for (ll s = 2; s <= last; s++) {
        if (s <= most) sum = sum + c[s] * q[index][s];
        else sum.error += c[s].size() * pow(10, log10_bound(n, logs, s) + places) * UP;
    }
    // what is left out, as in the sum over all primes, where the logarithms make it larger
    const double ratio = log10((double)f.m / (double)n) * (double)last, larger = pow(log((double)n), logs);
    sum.error += 2 * larger * (1.1 * size + f.rest * (double)f.m) * pow(10, ratio + places) / (double)last * UP;
    return sum;
}
