// The constants and functions that an expression in constant_digits.cpp can use.

#include "native/constants.hpp"

#include <cmath>
#include <map>

#include "native/tools.hpp"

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

// The logarithms of whole numbers. Each prime is only calculated once, in the same way as in alternating_log_sum: log(p) is
// half the logarithms of p - 1 and p + 1, which only have smaller primes in them, plus artanh(1 / (2 p^2 - 1)).
class Logarithms {
public:
    explicit Logarithms(const Precision &precision): precision(precision) {}

    Real operator()(ll n) {
        if (n == 10) return {log_10(precision.places(), *precision.limits), 200, precision};
        Real sum(0, precision);
        for (auto [p, exponent] : factorize(n, *precision.limits)) sum = sum + of_prime(p) * exponent;
        return sum;
    }

private:
    Precision precision;
    map<ll, Real> known;

    Real of_prime(ll p) {
        if (auto found = known.find(p); found != known.end()) return found->second;
        Real result(0, precision);
        if (p == 2) result = from(log_2, precision);
        else {
            // off by less than 1 because the series ends, and by less than 1 from rounding
            const BigInt rest = artanh_of_inverse(2 * p * p - 1, precision.places(), *precision.limits);
            result = ((*this)(p - 1) + (*this)(p + 1)) / 2 + Real(rest, 2, precision);
        }
        known.emplace(p, result);
        return result;
    }
};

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

// zeta(2), zeta(4), ..., zeta(2 count). With the tangent numbers T(n) = 1, 2, 16, 272, ... (A000182),
// zeta(2n) (1 - 4^-n) = T(n) (pi / 2)^(2n) / (2 (2n - 1)!).
static vector<Real> even_zeta_values(ll count, const Precision &precision) {
    Limits &limits = *precision.limits;
    // Brent and Harvey, "Fast computation of Bernoulli, tangent and secant numbers", 2011, algorithm "TangentNumbers"
    vector<BigInt> tangent(count + 1);
    tangent[1] = 1;
    for (ll n = 2; n <= count; n++) tangent[n] = tangent[n - 1] * (n - 1);
    for (ll k = 2; k <= count; k++)
        for (ll n = k; n <= count; n++) {
            limits.tick(1 + (ll)tangent[n].a.size());
            tangent[n] = tangent[n] * (n - k + 2) + tangent[n - 1] * (n - k);
        }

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

static const map<string, function<Real(const Real &)>> FUNCTIONS{
    {"sqrt", [](const Real &x) { return root(x, 2); }},
    {"cbrt", [](const Real &x) { return root(x, 3); }},
    {"log", [](const Real &x) { return log(x); }},
    {"exp", [](const Real &x) { return exp(x); }},
    {"cos", [](const Real &x) { return cos(x); }},
};

// Calculates while it reads, with one function for each rank of operators.
class ExpressionReader {
public:
    ExpressionReader(const string &text, const Precision &precision): text(text), precision(precision) {}

    Real read_all() {
        const Real result = sum();
        if (at < text.size()) fail();
        return result;
    }

private:
    const string &text;
    const Precision &precision;
    size_t at = 0;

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

    Real sum() {
        Real left = product();
        while (true) {
            if (accept('+')) left = left + product();
            else if (accept('-')) left = left - product();
            else return left;
        }
    }
    Real product() {
        Real left = sign();
        while (true) {
            if (accept('*')) left = left * sign();
            else if (accept('/')) left = left / sign();
            else return left;
        }
    }
    Real sign() {
        if (accept('-')) return -sign();
        const Real base = single();
        return accept('^') ? power(base, whole_number()) : base;
    }
    Real single() {
        if (at < text.size() && isdigit((unsigned char)text[at])) return {whole_number(), precision};
        if (accept('(')) return rest_of_brackets();
        const string name = word(isalnum);
        if (auto constant = CONSTANTS.find(name); constant != CONSTANTS.end()) return constant->second(precision);
        auto called = FUNCTIONS.find(name);
        if (called == FUNCTIONS.end() || !accept('(')) fail();
        return called->second(rest_of_brackets());
    }
    Real rest_of_brackets() {
        const Real inside = sum();
        if (!accept(')')) fail();
        return inside;
    }
};

Real evaluate(const string &expression, const Precision &precision) {
    return ExpressionReader(expression, precision).read_all();
}
