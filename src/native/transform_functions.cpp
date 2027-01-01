// Sequences of the family TF that are written by hand, because they aren't made from others by a transform or a formula
// that web/data/tables could have. See transforms.cpp for those.

#include <algorithm>
#include <cmath>
#include <numeric>

#include "native/formula_memory.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

// ---- points in a ball ----

// The number of (x, y, z) with x^2 + y^2 + z^2 = m, for m < size
static vector<int> points_on_spheres(ll size, Limits &limits) {
    vector<int> circles(size), spheres(size);
    for (ll x = 0; x * x < size; x++)
        for (ll y = 0; x * x + y * y < size; y++) circles[x * x + y * y] += (x ? 2 : 1) * (y ? 2 : 1);
    for (ll z = 0; z * z < size; z++) {
        const int times = z ? 2 : 1;
        for (ll m = z * z; m < size; m++) spheres[m] += times * circles[m - z * z];
        limits.tick(size - z * z);
    }
    return spheres;
}

// The number of points in the balls x^2 + y^2 + z^2 <= m for which it is further away from the volume than for all smaller m
static vector<Num> balls_with_record_error(size_t count, Limits &limits) {
    const long double pi = acosl(-1.0L);
    for (ll size = 1000;; size *= 2) {
        const vector<int> spheres = points_on_spheres(size, limits);
        vector<Num> records;
        long double record = -1;
        ll points = 0;
        for (ll m = 0; m < size && records.size() < count; m++) {
            points += spheres[m];
            const double rough = fabs((double)points - 4 * (double)pi / 3 * (double)m * sqrt((double)m));
            if (rough < (double)record - 0.01) continue;  // long doubles are slow in WebAssembly
            const long double error = fabsl((long double)points - 4 * pi / 3 * (long double)m * sqrtl((long double)m));
            if (fabsl(error - record) < 1e-7L) throw EvalError(Failure::TooLarge, "two errors are too close to tell apart");
            if (error > record) record = error, records.push_back(points);
        }
        if (records.size() == count) return records;
    }
}

// A000413: https://oeis.org/A000413
// Their m, A000092, has a b-file that goes to m = 79858350, which is too far for this.
static vector<Num> points_in_record_balls(ll n, Limits &limits) { return balls_with_record_error((size_t)n + 1, limits); }

// ---- Fibonacci numbers mod n ----

static ll fibonacci_mod(ll n, ll modulus) {  // F(n) mod modulus, by fast doubling
    i128 f = 0, next = 1 % modulus;          // F(k) and F(k + 1), for the k that the binary digits so far give
    for (int bit = 62; bit >= 0; bit--) {
        const i128 even = f * ((2 * next - f + modulus) % modulus) % modulus, odd = (f * f % modulus + next * next % modulus) % modulus;
        f = even, next = odd;
        if (n >> bit & 1) {
            const i128 sum = (f + next) % modulus;
            f = next, next = sum;
        }
    }
    return (ll)f;
}

// The least k >= 1 for which the prime power p^e divides F(k). The k where it does are the multiples of the least one, and
// one of them is (p - (p/5)) p^(e-1), where (p/5) is the Legendre symbol. So it divides that by primes for as long as it can.
static ll entry_point(ll p, int e, Limits &limits) {
    const ll q = power(p, e), fifth = p % 5;
    const ll start = p == 5 ? 5 : fifth == 1 || fifth == 4 ? p - 1 : p + 1;
    vector<Factor> factors = factorize(start, limits);
    if (e > 1) factors.push_back({p, e - 1});
    ll k = start * (q / p);
    for (const Factor &factor : factors)
        for (int i = 0; i < factor.exponent; i++) {
            limits.tick(4000);
            if (fibonacci_mod(k / factor.prime, q) != 0) break;
            k /= factor.prime;
        }
    return k;
}

// A001177, the least k >= 1 for which n divides F(k): https://oeis.org/A001177
// It is the least common multiple of those for the prime powers of n, and at most 2n.
static Num fibonacci_entry_point(const Num &n, Limits &limits) {
    ll result = 1;
    for (const Factor &factor : factorize(n.small(), limits)) result = lcm(result, entry_point(factor.prime, factor.exponent, limits));
    return result;
}

// ---- a triangle ----

// A001410, the sums of the rows of A001404: https://oeis.org/A001410
// T(0, 0) = 1, T(m, 0) = T(m-1, 0) + T(m-1, 1), and T(m, j) = T(m-j, 0) + ... + T(m-j, j+1), where T(m, j) = 0 for j > m.
static vector<Num> sums_of_triangle(ll n, Limits &limits) {
    vector<vector<BigInt>> sums{{1}};  // of T(m, 0), ..., T(m, j), for each m and j <= m
    const auto sum_up_to = [&](ll m, ll j) -> const BigInt & { return sums[m][min(j, m)]; };
    for (ll m = 1; m <= n; m++) {
        vector<BigInt> row{sum_up_to(m - 1, 1)};
        for (ll j = 1; j <= m; j++) {
            row.push_back(row.back() + sum_up_to(m - j, j + 1));
            limits.tick(10 + (ll)row.back().a.size());
        }
        sums.push_back(std::move(row));
    }
    vector<Num> found;
    for (const vector<BigInt> &row : sums) found.push_back(row.back());
    return found;
}

// ---- pi as a sum of unit fractions with signs ----

static BigInt absolute(BigInt x) {
    x.sign = 1;
    return x;
}

// round(a / b) for b != 0
static BigInt nearest(const BigInt &a, const BigInt &b) {
    const BigInt size = (absolute(a) * 2 + absolute(b)) / (absolute(b) * 2);
    return a.sign == b.sign ? size : -size;
}

// A001467: https://oeis.org/A001467
// Each step takes 1/d away from what is left of pi, x, where d is 1/x rounded to the nearest number, but at least 1. The
// terms get twice as long in each step, so it needs twice as many digits as the last one has.
static vector<Num> signed_fractions_of_pi(ll n, Limits &limits) {
    for (ll places = 100;; places *= 2) {
        const BigInt one = big_pow(10, places, limits);
        BigInt x = pi_digits(places, limits), error = 100;
        vector<Num> found;
        while ((ll)found.size() <= n) {
            BigInt d = 1;
            if (absolute(x) < one) {
                if (absolute(x) <= error) break;
                tick_division(one, x, limits);
                d = nearest(one, x - error);
                if (d != nearest(one, x + error)) break;
                if (d == BigInt(0)) d = 1;
            }
            tick_division(one, d, limits);
            x -= one / d;
            error += 1;
            found.push_back(d);
        }
        if ((ll)found.size() > n) return found;
    }
}

// ---- x^2 + 3 y^2 ----

// The x and y with x^2 + 3 y^2 = p, for p = 3 and the primes p = 1 mod 3 in order (A007645)
static vector<ll> cuban_primes(ll count, Limits &limits) {
    for (ll bound = 100 + 3 * count * (ll)(log((double)count + 1) + 2);; bound *= 2) {
        vector<ll> found;
        for (ll p : primes_up_to(bound, limits))
            if (p % 3 != 2) found.push_back(p);
        if ((ll)found.size() < count) continue;
        found.resize(count);
        return found;
    }
}

static pair<ll, ll> cuban_squares(ll p) { return p == 3 ? pair<ll, ll>{0, 1} : cornacchia(3, p); }

// A001479 and A001480: https://oeis.org/A001479 and https://oeis.org/A001480
template <ll pair<ll, ll>::*which>
static Num cuban_part(const Num &n, Limits &limits) {
    return cuban_squares(cuban_primes(n.small(), limits).back()).*which;
}

template <ll pair<ll, ll>::*which>
static vector<Num> cuban_parts(ll n, Limits &limits) {
    vector<Num> found;
    for (ll p : cuban_primes(n, limits)) {
        limits.tick(500);
        found.push_back(cuban_squares(p).*which);
    }
    return found;
}

// ---- polynomials ----

// A001898, the denominators of the Bernoulli polynomials of order x, B(s)(x): https://oeis.org/A001898
// B(0) = 1 and B(s) = (-x/s) times the sum of (-1)^t binomial(s, t) B_t B(s-t)(x) for t = 1 to s, with Bernoulli numbers B_t,
// which is the formula in the entry. The denominator of a polynomial is the least one that all its coefficients can have.
static vector<Num> bernoulli_polynomial_denominators(ll n, Limits &limits) {
    vector<vector<BigInt>> tops{{1}};  // the coefficients of B(s) times its denominator, that of x^0 first
    vector<BigInt> bottoms{1};
    OtherTerms others;
    vector<ll> used{1};  // 1 and the even numbers: the other Bernoulli numbers are 0
    vector<BigInt> numerators{others.at(27641, 1, limits).to_big()}, denominators{others.at(27642, 1, limits).to_big()};
    for (ll s = 1; s <= n; s++) {
        if (s % 2 == 0) {
            used.push_back(s);
            numerators.push_back(others.at(27641, s, limits).to_big());
            denominators.push_back(others.at(27642, s, limits).to_big());
        }
        BigInt common = 1;
        for (size_t i = 0; i < used.size(); i++) {
            const BigInt bottom = big_mul(bottoms[s - used[i]], denominators[i], limits);
            common = big_mul(common / big_gcd(common, bottom, limits), bottom, limits);
        }
        vector<SumOfProducts> sums(s);  // the coefficient of x^j is in the place j - 1, because of the factor x
        for (size_t i = 0; i < used.size(); i++) {
            const ll t = used[i];
            BigInt factor = common / big_mul(bottoms[s - t], denominators[i], limits) * numerators[i];
            factor = big_mul(factor, binomial(s, t, limits), limits);
            if (t % 2 == 0) factor = -factor;  // the sign of -(-1)^t
            for (size_t j = 0; j < tops[s - t].size(); j++) sums[j].add(tops[s - t][j], factor, limits);
        }
        vector<BigInt> top{0};
        BigInt bottom = common * s, divisor = bottom;
        for (const SumOfProducts &sum : sums) {
            top.push_back(sum.value());
            divisor = big_gcd(divisor, top.back(), limits);
        }
        for (BigInt &coefficient : top) coefficient = coefficient / divisor;
        tops.push_back(std::move(top));
        bottoms.push_back(bottom / divisor);
    }
    return {bottoms.begin(), bottoms.end()};
}

// top / bottom in lowest terms
struct Ratio {
    BigInt top, bottom;
};

static Ratio reduced(const BigInt &top, const BigInt &bottom, Limits &limits) {
    const BigInt divisor = big_gcd(top, bottom, limits);
    return {top / divisor, bottom / divisor};
}

// The coefficients of (u - 0^2) (u - 1^2) ... (u - n^2) / u, that of u^0 first
static void next_square_factor(vector<BigInt> &p, ll n, Limits &limits) {  // from those for n - 1
    p.insert(p.begin(), BigInt(0));
    for (size_t i = 0; i + 1 < p.size(); i++) p[i] -= p[i + 1] * (n * n), limits.tick(4 + (ll)p[i].a.size());
}

static BigInt least_common_multiple(ll n, Limits &limits) {  // of 1, 2, ..., n
    vector<ll> factors;
    for (ll p : primes_up_to(n, limits)) {
        ll q = p;
        while (q <= n / p) q *= p;
        factors.push_back(q);
    }
    return product_of(factors, limits);
}

// A002195 / A002196 = 2 / (2n+1)! times the integral of t (t^2 - 1^2) ... (t^2 - n^2) from 0 to 1, the formula of Emeric
// Deutsch in https://oeis.org/A002195. With u = t^2, 2 t dt is du.
static Ratio integral_to_1(const vector<BigInt> &p, Limits &limits) {
    const ll n = (ll)p.size() - 1;
    const BigInt multiple = least_common_multiple(n + 1, limits);
    SumOfProducts sum;
    for (ll i = 0; i <= n; i++) sum.add(p[i], multiple / BigInt(i + 1), limits);
    return reduced(sum.value(), big_mul(multiple, product_range(1, 2 * n + 1, limits), limits), limits);
}

// A002197 / A002198 = (-1)^n 2 / (2n+2)! times the integral of t^2 (t^2 - 1^2) ... (t^2 - n^2) from 0 to 1/2:
// https://oeis.org/A002197. These are the coefficients of Gauss's formula for integrals with central differences, see
// Salzer, "Coefficients for mid-interval numerical integration with central differences", Phil. Mag. 36 (1945).
static Ratio integral_to_half(const vector<BigInt> &p, Limits &limits) {
    const ll n = (ll)p.size() - 1;
    const BigInt multiple = least_common_multiple(2 * n + 3, limits);
    SumOfProducts sum;  // t^(2i+2) gives (1/2)^(2i+3) / (2i+3). The sum is times 2^(2n+3).
    BigInt scale = 1;
    for (ll i = n; i >= 0; i--, scale *= 4) sum.add(p[i], multiple / BigInt(2 * i + 3) * scale, limits);
    BigInt bottom = big_mul(multiple, product_range(1, 2 * n + 2, limits), limits);
    bottom = big_mul(bottom, big_pow(2, 2 * n + 2, limits), limits);
    return reduced(n % 2 ? -sum.value() : sum.value(), bottom, limits);
}

// One part of these integrals. The polynomials take most of the time, and each one comes from the one before.
static NativeSequence integral_sequence(int id, Ratio (*integral)(const vector<BigInt> &p, Limits &), BigInt Ratio::*part) {
    auto one = [=](const Num &n, Limits &limits) -> Num {
        vector<BigInt> p{1};
        for (ll k = 1; k <= n.small(); k++) next_square_factor(p, k, limits);
        return integral(p, limits).*part;
    };
    auto all = [=](ll n, Limits &limits) {
        vector<BigInt> p{1};
        vector<Num> terms{integral(p, limits).*part};
        for (ll k = 1; k <= n; k++) next_square_factor(p, k, limits), terms.push_back(integral(p, limits).*part);
        return terms;
    };
    return {.id = id, .offset = 0, .largest = 700, .compute = one,
            .method = "Multiplies the polynomial out and integrates it exactly, with big integers.", .list = all};
}

// ---- divisors of primorials ----

// A002038: https://oeis.org/A002038
// Let P(i) be the product of the primes up to 3^i. For i = 0, 1, 2, ..., these are the divisors of P(i) that are larger than
// P(i-1), as in the PARI program of M. F. Hasler. Up to i = 4, they fit in 128 bits, and there are 4,105,528 of them.
static constexpr ll PRIMORIAL_DIVISORS = 4105528;

static vector<Num> primorial_divisors(ll n, Limits &limits) {
    vector<Num> found;
    vector<i128> divisors{1};
    i128 last = 0;  // P(i-1)
    for (ll bound = 1, from = 2; (ll)found.size() < n; bound *= 3) {
        for (ll p : primes_between(from, bound, limits)) {
            const size_t before = divisors.size();
            for (size_t i = 0; i < before; i++) divisors.push_back(divisors[i] * p);
        }
        from = bound + 1;
        limits.tick(30 * (ll)divisors.size());
        sort(divisors.begin(), divisors.end());
        for (i128 d : divisors)
            if (d > last && (ll)found.size() < n) found.push_back(to_num(d));
        last = divisors.back();
    }
    return found;
}

vector<NativeSequence> transform_functions() {
    const string cuban = "Sieves the primes 1 mod 3, and writes one as x^2 + 3 y^2 with Cornacchia's algorithm.";
    vector<NativeSequence> all{
        from_list(413, 0, 99, points_in_record_balls,
                  "Counts the points on each sphere around the origin, and adds them up until the ball differs more from its "
                  "volume than all smaller ones."),
        {1177, 1, 4000000000000000000, fibonacci_entry_point,
         "Factors n with Pollard's rho, finds the first Fibonacci number that each prime power divides, and takes the least "
         "common multiple of their places."},
        from_list(1410, 0, 600, sums_of_triangle, "The recurrence of the triangle A001404, with the sums within its rows."),
        from_list(1467, 0, 18, signed_fractions_of_pi, "Takes the nearest 1/d or -1/d away from pi, again and again."),
        {.id = 1479, .offset = 1, .largest = 5000000, .compute = cuban_part<&pair<ll, ll>::first>, .method = cuban,
         .list = cuban_parts<&pair<ll, ll>::first>},
        {.id = 1480, .offset = 1, .largest = 5000000, .compute = cuban_part<&pair<ll, ll>::second>, .method = cuban,
         .list = cuban_parts<&pair<ll, ll>::second>},
        from_list(1898, 0, 200, bernoulli_polynomial_denominators,
                  "The recurrence of the polynomials, with exact fractions, from the Bernoulli numbers."),
        from_list(2038, 1, PRIMORIAL_DIVISORS, primorial_divisors,
                  "Lists the divisors of the product of the primes up to 1, 3, 9, 27 and 81, and sorts them."),
        integral_sequence(2195, integral_to_1, &Ratio::top),
        integral_sequence(2196, integral_to_1, &Ratio::bottom),
        integral_sequence(2197, integral_to_half, &Ratio::top),
        integral_sequence(2198, integral_to_half, &Ratio::bottom),
    };
    for (NativeSequence &sequence : all) {
        sequence.slow_alone = sequence.list && sequence.id != 1479 && sequence.id != 1480;
        if (sequence.id == 1898 || sequence.id == 2195 || sequence.id == 2196) sequence.from_oeis = true;
    }
    return all;
}
