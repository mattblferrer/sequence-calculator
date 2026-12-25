// Coefficients of power series.

#include "native/tools.hpp"
#include "num/big_math.hpp"

static vector<Num> to_nums(const vector<BigInt> &values) { return {values.begin(), values.end()}; }

// ---- tangent, secant and Bernoulli numbers ----

// The tangent numbers T(1), ..., T(count), where tan(x) is the sum of T(k) x^(2k - 1) / (2k - 1)!. Brent and Harvey,
// "Fast computation of Bernoulli, tangent and secant numbers" (2011), algorithm 3. It only needs small factors.
static vector<BigInt> tangent_numbers(ll count, Limits &limits) {
    vector<BigInt> t{1};
    for (ll k = 1; k < count; k++) t.push_back(t.back() * k);
    for (ll k = 1; k < count; k++) {
        for (ll j = k; j < count; j++) {
            t[j] = t[j - 1] * (j - k) + t[j] * (j - k + 2);
            limits.tick(4 * (1 + (ll)t[j].a.size()));
        }
    }
    return t;
}

// The secant numbers S(0), ..., S(count - 1), where 1 / cos(x) is the sum of S(k) x^(2k) / (2k)!. Algorithm 4 there.
static vector<BigInt> secant_numbers(ll count, Limits &limits) {
    vector<BigInt> s{1};
    for (ll k = 1; k < count; k++) s.push_back(s.back() * k);
    for (ll k = 1; k < count; k++) {
        for (ll j = k + 1; j < count; j++) {
            s[j] = s[j - 1] * (j - k) + s[j] * (j - k + 1);
            limits.tick(4 * (1 + (ll)s[j].a.size()));
        }
    }
    return s;
}

// A000182: https://oeis.org/A000182
static vector<Num> tangents(ll n, Limits &limits) { return to_nums(tangent_numbers(n, limits)); }

// A000364: https://oeis.org/A000364
static vector<Num> secants(ll n, Limits &limits) { return to_nums(secant_numbers(n + 1, limits)); }

// A000111, up/down numbers, for sec(x) + tan(x): https://oeis.org/A000111
static Num up_down(const Num &n, Limits &limits) {
    ll half = n.small() / 2;
    return n.is_odd() ? tangent_numbers(half + 1, limits).back() : secant_numbers(half + 1, limits).back();
}

static vector<Num> up_down_list(ll n, Limits &limits) {
    vector<BigInt> even = secant_numbers(n / 2 + 1, limits), odd = tangent_numbers(n / 2 + 1, limits);
    vector<Num> result;
    for (ll i = 0; i <= n; i++) result.push_back(i % 2 ? odd[i / 2] : even[i / 2]);
    return result;
}

// A027642, denominators of the Bernoulli numbers: https://oeis.org/A027642
// Von Staudt and Clausen: for even n, the product of the primes p for which p - 1 divides n.
static Num bernoulli_denominator(const Num &n, Limits &limits) {
    if (n == Num(1)) return 2;
    if (n.is_zero() || n.is_odd()) return 1;
    vector<ll> divisors{1};
    for (auto [p, e] : factorize(n.small(), limits)) {
        size_t before = divisors.size();
        for (size_t i = 0; i < before * e; i++) divisors.push_back(divisors[i] * p);
    }
    Num result = 1;
    for (ll d : divisors) {
        limits.tick(100);
        if (is_prime(d + 1)) result = result * (d + 1);
    }
    return result;
}

// A027641, their numerators: https://oeis.org/A027641
// B(2k) = (-1)^(k - 1) 2k T(k) / (4^k (4^k - 1)), and B(1) = -1/2.
static Num bernoulli_numerator(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    if (n == Num(1)) return -1;
    if (n.is_odd()) return 0;
    ll k = n.small() / 2;
    BigInt power = big_pow(4, k, limits);
    BigInt top = tangent_numbers(k, limits).back() * (2 * k) * bernoulli_denominator(n, limits).to_big();
    top = top / (power * (power - BigInt(1)));
    return k % 2 ? top : -top;
}

// ---- modular functions, as series in q ----

// Jacobi: the cube of (1 - x)(1 - x^2)(1 - x^3)... is the sum of (-1)^k (2k + 1) x^(k (k + 1) / 2). With so few terms,
// multiplying or dividing by it is fast. This does so eight times with x = q^step, for the 24th power.
static void multiply_by_24th_power(vector<BigInt> &series, ll step, Limits &limits) {
    for (int round = 0; round < 8; round++) {
        for (ll i = (ll)series.size() - 1; i >= 0; i--) {
            SumOfProducts sum;
            for (ll k = 0, at; (at = step * k * (k + 1) / 2) <= i; k++) {
                sum.add(series[i - at], k % 2 ? -2 * k - 1 : 2 * k + 1, limits);
            }
            series[i] = sum.value();
        }
    }
}

static void divide_by_24th_power(vector<BigInt> &series, ll step, Limits &limits) {
    for (int round = 0; round < 8; round++) {
        for (ll i = 0; i < (ll)series.size(); i++) {
            SumOfProducts sum;
            sum.add(series[i], 1, limits);
            for (ll k = 1, at; (at = step * k * (k + 1) / 2) <= i; k++) {
                sum.add(series[i - at], k % 2 ? 2 * k + 1 : -2 * k - 1, limits);
            }
            series[i] = sum.value();
        }
    }
}

// 1 + factor * (the sum of sigma_power(k) q^k), an Eisenstein series
static vector<BigInt> eisenstein(ll size, int power, ll factor, Limits &limits) {
    vector<BigInt> series(size);
    for (ll d = 1; d < size; d++) {
        BigInt part = big_pow(d, power, limits) * factor;
        for (ll k = d; k < size; k += d) series[k] += part;
        limits.tick(2 * size / d);
    }
    if (size) series[0] = 1;
    return series;
}

// A000521, the modular function j = E4^3 / Delta: https://oeis.org/A000521
// E4 = 1 + 240 (sum of sigma_3(k) q^k), its square is E8 = 1 + 480 (sum of sigma_7(k) q^k), and Delta is q times the 24th
// power of (1 - q)(1 - q^2)... So j starts with 1/q.
static vector<Num> j_function(ll n, Limits &limits) {
    const ll size = n + 2;
    vector<BigInt> e4 = eisenstein(size, 3, 240, limits), e8 = eisenstein(size, 7, 480, limits), series;
    for (ll i = 0; i < size; i++) {
        SumOfProducts sum;
        for (ll k = 0; k <= i; k++) sum.add(e4[k], e8[i - k], limits);
        series.push_back(sum.value());
    }
    divide_by_24th_power(series, 1, limits);
    return to_nums(series);
}

// A035099, McKay-Thompson series of class 2B with 40 as the constant term: https://oeis.org/A035099
// (eta(q) / eta(q^2))^24 + 64, where eta(q)^24 is q times the 24th power above. So it starts with 1/q too.
static vector<Num> mckay_thompson_2b(ll n, Limits &limits) {
    vector<BigInt> series(n + 2);
    series[0] = 1;
    multiply_by_24th_power(series, 1, limits);
    divide_by_24th_power(series, 2, limits);
    if (n >= 0) series[1] += BigInt(64);
    return to_nums(series);
}

vector<NativeSequence> power_series() {
    return {
        from_list(182, 1, 1500, tangents,
                 "The method of Brent and Harvey for tangent numbers, which only multiplies by small factors."),
        from_list(364, 0, 1500, secants,
                 "The method of Brent and Harvey for secant numbers, which only multiplies by small factors."),
        {.id = 111, .offset = 0, .largest = 3000, .compute = up_down,
         .method = "Tangent numbers for odd n and secant numbers for even n, by the method of Brent and Harvey.",
         .list = up_down_list},
        {27642, 0, ANY_64_BIT, bernoulli_denominator,
         "Von Staudt and Clausen: multiplies the primes p for which p - 1 divides n."},
        {27641, 0, 3000, bernoulli_numerator,
         "From the tangent number for n / 2, by the method of Brent and Harvey, and the denominator."},
        from_list(521, -1, 20000, j_function,
                 "E4^3 / Delta as power series, dividing by Jacobi's series for the cube of (1 - q)(1 - q^2)... eight "
                 "times."),
        from_list(35099, -1, 50000, mckay_thompson_2b,
                 "(eta(q) / eta(q^2))^24 + 64 as power series, with Jacobi's series for the cube of (1 - q)(1 - q^2)..."),
    };
}
