// Decimal digits of constants. a(1) is the digit before the decimal point. If that is 0, the OEIS leaves it out, and a(0) is
// the first digit after the decimal point.

#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// Multiplies without a check of the length, because only one digit is the answer.
static BigInt multiply(const BigInt &a, const BigInt &b, Limits &limits) {
    limits.tick(4 * (1 + (ll)a.a.size() + (ll)b.a.size()));
    return a * b;
}

static BigInt power_of_10(ll exponent, Limits &limits) {
    limits.check_time();
    return BigInt((ll)pow(10, (double)(exponent % 9))).shift((int)(exponent / 9));
}

using Approximation = function<BigInt(ll places, Limits &limits)>;  // 10^places times the constant, off by less than 100

// The first "count" digits. The rest of the approximation shows whether its error could change them, and if so, it
// starts again with more places.
static string first_digits(const Approximation &constant, ll count, Limits &limits) {
    for (ll spare = 20;; spare *= 4) {
        BigInt value = constant(count - 1 + spare, limits);
        string low = (value - BigInt(100)).to_string(), high = (value + BigInt(100)).to_string();
        if (low.compare(0, count, high, 0, count) == 0) return low.substr(0, count);
    }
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
static BigInt e(ll places, Limits &limits) {
    ll terms = 10;
    // until terms! > 10^places
    while ((double)terms * log10((double)terms / exp(1.0)) < (double)places + 1) terms += terms / 100 + 1;
    Part sum = join_all(0, terms, [](ll k) -> Part { return {1, max(k, 1LL), 1}; }, limits);
    return multiply(power_of_10(places, limits), sum.t, limits) / sum.q;
}

// A013661, pi^2 / 6: https://oeis.org/A013661
static BigInt zeta_2(ll places, Limits &limits) {
    BigInt value = pi(places + 10, limits);
    return multiply(value, value, limits) / 6 / power_of_10(places + 20, limits);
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

// e^x for 0 <= x < 1, where x and the result are times 10^places. x is halved often enough that few terms of the series are
// needed, and then the result is squared as often.
static BigInt exponential(const BigInt &x, ll places, Limits &limits) {
    const int halvings = (int)sqrt((double)places) + 5;
    const int limbs = (int)((places + halvings / 3 + 20) / BigInt::BASE_DIGITS);  // "one" is 1 followed by so many limbs, so
    const ll guard = (ll)limbs * BigInt::BASE_DIGITS - places;                    // that a division by it only drops them
    const BigInt one = BigInt(1).shift(limbs);
    BigInt small = multiply(x, power_of_10(guard, limits), limits) / big_pow(2, halvings, limits), sum = one, term = one;
    for (ll k = 1; !term.is_zero(); k++) {
        term = multiply(term, small, limits).shift(-limbs) / k;
        sum += term;
    }
    for (int i = 0; i < halvings; i++) sum = multiply(sum, sum, limits).shift(-limbs);
    return sum / power_of_10(guard, limits);
}

// A074962, the Glaisher-Kinkelin constant A: https://oeis.org/A074962
// "Comments": log(A) = (log(2 pi) + gamma) / 12 - zeta'(2) / (2 pi^2). With s = 1 - 1/2^2 + 1/3^2 - ..., where
// 1/k^2 becomes log(k) / k^2 in the sum S above, zeta'(2) = -2 S - zeta(2) log(2). So A^12 = 4 pi e^(gamma + 12 S / pi^2).
static BigInt glaisher(ll places, Limits &limits) {
    const ll inner = places + 20;
    const BigInt circle = pi(inner, limits), one = power_of_10(inner, limits);
    BigInt sum = multiply(alternating_log_sum(inner, limits) * 12, multiply(one, one, limits), limits);
    BigInt exponent = euler_constant(inner, limits) + sum / multiply(circle, circle, limits);
    BigInt power = multiply(circle * 4, exponential(exponent, inner, limits), limits) / one;  // A^12 * 10^inner
    // the 12th root, as a square root of a square root of a cube root
    for (int k : {2, 2, 3}) power = big_root(k == 2 ? multiply(power, one, limits)
                                                    : multiply(power, multiply(one, one, limits), limits), k, limits);
    return power / power_of_10(20, limits);
}

// A001622, the golden ratio (1 + sqrt(5)) / 2: https://oeis.org/A001622
static BigInt golden_ratio(ll places, Limits &limits) {
    return (power_of_10(places, limits) + big_root(power_of_10(2 * places, limits) * 5, 2, limits)) / 2;
}

// A002194 and A002163: https://oeis.org/A002194, https://oeis.org/A002163
static Approximation square_root_of(ll n) {
    return [n](ll places, Limits &limits) { return big_root(power_of_10(2 * places, limits) * n, 2, limits); };
}

// "offset" is 0 for constants below 1
static NativeSequence digits_of(int id, ll offset, ll largest, const Approximation &constant, const string &method) {
    auto digit = [constant, offset](const Num &n, Limits &limits) {
        return first_digits(constant, n.small() - offset + 1, limits).back() - '0';
    };
    auto list = [constant, offset](ll n, Limits &limits) {
        vector<Num> digits;
        for (char c : first_digits(constant, n - offset + 1, limits)) digits.push_back(c - '0');
        return digits;
    };
    return {.id = id, .offset = offset, .largest = largest, .compute = digit, .method = method, .list = list};
}

BigInt pi_digits(ll places, Limits &limits) { return pi(places, limits); }
BigInt log_2_digits(ll places, Limits &limits) { return log_2(places, limits); }
BigInt euler_constant_digits(ll places, Limits &limits) { return euler_constant(places, limits); }

vector<NativeSequence> constant_digits() {
    return {
        digits_of(796, 1, 700000, pi,
         "The Chudnovsky series, with about 14 digits from each term, added up in halves of similar size."),
        digits_of(1113, 1, 1000000, e, "The sum of 1 / k!, added up in halves of similar size."),
        digits_of(1622, 1, 1000000, golden_ratio, "(1 + sqrt(5)) / 2, with the square root by Newton's method."),
        digits_of(2194, 1, 1000000, square_root_of(3), "The square root of 3 by Newton's method."),
        digits_of(2163, 1, 1000000, square_root_of(5), "The square root of 5 by Newton's method."),
        digits_of(13661, 1, 700000, zeta_2, "pi^2 / 6, with pi from the Chudnovsky series."),
        digits_of(2117, 1, 200000, zeta_3,
         "The series of Amdeberhan and Zeilberger, with 3 digits from each term, added up in halves of similar size."),
        digits_of(6752, 0, 60000, catalan_constant,
         "A series of Lupas, where each term is about 1/4 of the one before, added up in halves of similar size."),
        digits_of(2162, 0, 200000, log_2,
         "18 artanh(1/26) - 2 artanh(1/4801) + 8 artanh(1/8749), with each series added up in halves of similar size."),
        // with one more, m doubles, and it takes 10 seconds instead of 4
        digits_of(1620, 0, 28400, euler_constant,
         "Brent and McMillan's algorithm: a quotient of two sums, minus a logarithm."),
        digits_of(74962, 1, 10010, glaisher,
         "The 12th root of 4 pi e^(gamma + 12 S / pi^2), where S is the sum of (-1)^(k+1) log(k) / k^2, with the method "
         "of Cohen, Rodriguez Villegas and Zagier."),
    };
}
