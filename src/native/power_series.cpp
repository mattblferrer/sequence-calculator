// The family SR, coefficients of power series. Most are rows of one table, with their generating function as text: see
// generating_functions.hpp for the method. The rest have an algorithm of their own, because it is faster or gets further.
// See docs/families/04-series.md.

#include <cmath>

#include "native/generating_functions.hpp"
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
static BigInt bernoulli_from_tangent(const BigInt &tangent, ll k, Limits &limits) {  // the numerator of B(2k)
    BigInt power = big_pow(4, k, limits);
    BigInt top = tangent * (2 * k) * bernoulli_denominator(2 * k, limits).to_big();
    top = top / (power * (power - BigInt(1)));
    return k % 2 ? top : -top;
}

static Num bernoulli_numerator(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    if (n == Num(1)) return -1;
    if (n.is_odd()) return 0;
    ll k = n.small() / 2;
    return bernoulli_from_tangent(tangent_numbers(k, limits).back(), k, limits);
}

static vector<Num> bernoulli_numerators(ll n, Limits &limits) {
    vector<Num> result{1, -1};
    result.resize((size_t)(n + 1));  // 0 for the other odd n
    if (n < 2) return result;
    const vector<BigInt> tangents = tangent_numbers(n / 2, limits);
    for (ll k = 1; k <= n / 2; k++) result[2 * k] = bernoulli_from_tangent(tangents[k - 1], k, limits);
    return result;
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

// ---- generating functions that need a formula of their own ----

// A000275, 1 / J0(2 sqrt(x)): https://oeis.org/A000275
// The Bessel function J0(2 sqrt(x)) is the sum of (-x)^n / n!^2.
static Series inverse_bessel(const Field &f, ll size) {
    Series bessel(size), one(size);
    one[0] = f.one();
    for (ll n = 0; n < size; n++) {
        const Residue value = f.mul(f.inverse_factorial(n), f.inverse_factorial(n));
        bessel[n] = n % 2 ? f.negative(value) : value;
    }
    return divide(f, one, bessel);
}

// A001028, A'(x) = 1 + A(A(x)): https://oeis.org/A001028
// Let A_k be A applied k times, so A_0 = x. By the chain rule, A_k' = A'(A_(k-1)) A_(k-1)' = (1 + A_(k+1)) A_(k-1)'.
// This gives the coefficient of x^n in A_1, A_2, ... from lower ones: for x^n in A_1, x^(n-1) in A_2 is needed, and so on.
static Series twice_applied(const Field &f, ll size) {
    vector<Series> a(size + 1, Series(size));  // a[k][n] is the coefficient of x^n in A_k
    for (Series &series : a)
        if (size > 1) series[1] = f.one();
    for (ll n = 2; n < size; n++) {
        for (ll k = 1; k <= size - n; k++) {
            Residue sum = 0;
            for (ll j = 1; j < n; j++) sum = f.add(sum, f.mul(a[k + 1][j], f.mul(a[k - 1][n - j], f.from(n - j))));
            f.limits.tick(4 * n);
            a[k][n] = f.add(a[k - 1][n], f.mul(sum, f.inverse(n)));
        }
    }
    return a[1];
}

// A001063, A'(x) = A(x / (1 - x)): https://oeis.org/A001063
// The coefficient of x^n in (x / (1 - x))^k is binomial(n - 1, k - 1).
static Series shifted_by_substitution(const Field &f, ll size) {
    Series a(size);
    a[0] = f.one();
    if (size > 1) a[1] = f.one();
    for (ll n = 1; n + 1 < size; n++) {
        Residue sum = 0;
        for (ll k = 1; k <= n; k++) {
            const Residue below = f.mul(f.inverse_factorial(k - 1), f.inverse_factorial(n - k));
            sum = f.add(sum, f.mul(a[k], below));
        }
        f.limits.tick(4 * n);
        a[n + 1] = f.mul(f.mul(sum, f.factorial(n - 1)), f.inverse(n + 1));
    }
    return a;
}

// For A000965: the coefficients of x^m / m! in sinh(x) / sin(x) are sums of whole numbers times B / k, where B is a
// Bernoulli number and k <= m + 1. The denominator of B is a product of different primes up to m + 1.
static BigInt bernoulli_denominators(ll m, Limits &limits) {
    vector<ll> factors;
    for (ll p : primes_up_to(m + 1, limits)) {
        factors.push_back(p);
        for (ll q = p; q <= m + 1; q *= p) factors.push_back(p);  // the least common multiple of 1 to m + 1
    }
    return product_of(factors, limits);
}

static vector<NativeSequence> generating_functions() {
    // the A-number, offset, largest n, generating function, and 1 if it is exponential; then step and shift, for
    // sequences that only have some of the coefficients. Each function is the one in the entry, https://oeis.org/A...
    const vector<GeneratingFunction> rows{
        {25, 0, 50000, "(1+4*sum(n=1,(-1)^n*x^(n*(3*n+1)/2)/(1+x^n)))/eta(x)"},
        {39, 0, 25000, "(1+4*sum(n=1,(-1)^n*x^(n*(3*n+1)/2)/(1+x^n)))/eta(x)", 0, 2},
        {199, 1, 25000, "(1+4*sum(n=1,(-1)^n*x^(n*(3*n+1)/2)/(1+x^n)))/eta(x)", 0, 2, -1},
        {90, 0, 6000, "exp(-x^3/3)/(1-x)", 1},
        {137, 1, 3000, "x*(1+A000084)/(1-A000084)"},
        {138, 0, 6000, "exp(-x^4/4)/(1-x)", 1},
        {163, 2, 3000, "2*(1+A000084)/(1-A000084)^3", 0, 1, -2},
        {180, 0, 6000, "exp(-x)/(1-3*x)", 1},
        {248, 0, 3000, "exp(x*exp(x))", 1},
        {258, 0, 2000, "exp(exp(exp(x)-1)-1)", 1},
        {266, 0, 6000, "exp(-x^2/2)/(1-x)", 1},
        {268, 1, 3000, "-log(1+log(1+log(1-x)))", 1},
        {281, 0, 1500, "cos(x)/cos(2*x)", 1, 2},
        {294, 0, 20000, "euler(x/(1-x)^3)"},
        {335, 1, 10000, "euler(x/(1-x)^4)"},
        {354, 0, 6000, "exp(-x)/(1-2*x)", 1},
        {391, 1, 10000, "euler(x/(1-x)^5)"},
        {417, 1, 10000, "euler(x/(1-x)^6)"},
        {428, 1, 10000, "euler(x/(1-x)^7)"},
        {432, 3, 3000, "4*(2+A000084)*(1+A000084)/(1-A000084)^5", 0, 1, -3},
        {464, 0, 1500, "sin(x)/cos(2*x)", 1, 2, 1},
        {527, 4, 3000, "4*(13+14*A000084+3*A000084^2)*(1+A000084)/(1-A000084)^7", 0, 1, -4},
        {556, 0, 3000, "exp(-x)/(1-exp(x)+exp(-x))", 1},
        {557, 0, 3000, "1/(1-2*sinh(x))", 1},
        {587, 0, 3000, "exp(1-exp(x))", 1},
        {706, 0, 3000, "1/(1-504*A001160)"},
        {713, 0, 100000, "1/((1-x)*eta(x)^2)"},
        {727, 0, 1000000, "eta(x)^4"},
        {728, 0, 1000000, "eta(x)^5"},
        {729, 0, 1000000, "eta(x)^6"},
        {730, 0, 1000000, "eta(x)^7"},
        {731, 0, 1000000, "eta(x)^8"},
        {735, 0, 1000000, "eta(x)^12"},
        {739, 0, 1000000, "eta(x)^16"},
        {772, 0, 2000, "exp(tan(x)+1/cos(x)-1)", 1},
        {795, 0, 1500, "cosh(x)/cos(x)", 1, 2},
        {810, 0, 3000, "(sin(x)+cos(x))/cos(3*x)", 1},
        {813, 0, 3000, "(sin(x)+cos(x))/cos(4*x)", 1},
        {816, 0, 1500, "sin(x)^2/cos(2*x)", 1, 2},
        {819, 0, 1500, "cos(x)^2/cos(2*x)", 1, 2},
        {822, 0, 3000, "(sin(x)^2+sin(x))/cos(2*x)", 1},
        {825, 0, 3000, "cos(x)*(1+sin(x))/cos(2*x)", 1},
        {828, 0, 3000, "cos(x)/(cos(x)-sin(x))", 1},
        {831, 0, 2000, "(1+tan(x))/(1-tan(x))", 1},
        {834, 0, 2000, "exp(x)*(1+tan(x))/(1-tan(x))", 1},
        {902, 0, 6000, "(exp(2*x+x^2)+1)/2", 1},
        {1340, 0, 6000, "2*exp(x)/(1-x)^3", 1},
        {1341, 0, 6000, "6*exp(x)/(1-x)^4", 1},
        {1342, 0, 6000, "24*exp(x)/(1-x)^5", 1},
        {1365, 0, 1000000, "1/(1-x)^2/(1-x^2)/(1-x^6)/(1-x^12)/(1-x^24)/(1-x^48)/(1-x^60)"},
        {1464, 0, 6000, "exp(-x-x^2/2)", 1},
        {1469, 1, 1500, "2*x/(1+exp(x))", 1, 2},
        {1482, 4, 1000000, "(eta(-x)-1)^4"},
        {1483, 5, 1000000, "(eta(-x)-1)^5"},
        {1484, 6, 1000000, "(eta(-x)-1)^6"},
        {1485, 7, 1000000, "(eta(-x)-1)^7"},
        {1486, 8, 1000000, "(eta(-x)-1)^8"},
        {1487, 9, 1000000, "(eta(-x)-1)^9"},
        {1488, 10, 1000000, "(eta(-x)-1)^10"},
        {1490, 1, 1000000, "(eta(-x)-1)^12", 0, 1, 11},
        {1662, 0, 1500, "reverse(x/2+log(1+2*x)/4)", 1},  // the inverse of (W(exp(4x + 1)) - 1) / 2, for Lambert's W
        {1728, 0, 1500, "cos(x)/cos(4*x)", 1, 2},
        {1861, 0, 3000, "exp(2*(exp(x)-1))", 1},
        {.id = 2286, .offset = 1, .largest = 500000, .text = "x*eta(x^2)^22/(eta(x)^4*eta(x^4)^4)", .step = 2, .shift = -1},
        {1907, 0, 6000, "exp(-x)/(1-4*x)", 1},
        {.id = 275, .offset = 0, .largest = 2500, .text = "1 / J0(2 sqrt(x)), with the Bessel function J0",
         .factorials = 2, .maker = inverse_bessel},
        {.id = 965, .offset = 0, .largest = 1500, .text = "sinh(x)/sin(x)", .factorials = 1, .step = 2,
         .denominator = bernoulli_denominators},
        {.id = 1028, .offset = 1, .largest = 350, .text = "the function A(x) with A'(x) = 1 + A(A(x)) and A(0) = 0",
         .factorials = 1, .maker = twice_applied},
        {.id = 1063, .offset = 0, .largest = 2000, .text = "the function A(x) with A'(x) = A(x/(1-x)) and A(0) = 1",
         .factorials = 1, .maker = shifted_by_substitution},
    };
    vector<NativeSequence> result;
    for (const GeneratingFunction &row : rows) result.push_back(from_generating_function(row));
    return result;
}

// ---- coefficients with a formula ----

// A000122, Jacobi's theta function, the sum of x^(m^2) over all whole m: https://oeis.org/A000122
static Num theta_3(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    const BigInt root = big_root(n.to_big(), 2, limits);
    return root * root == n.to_big() ? 2 : 0;
}

// how many divisors of n leave the remainder "wanted" (1 or 2) when divided by 3
static Num divisors_mod_3(const Num &n, int wanted, Limits &limits) {
    ll one = 1, two = 0;  // the divisors made of the primes so far
    for (auto [p, e] : factorize(n.small(), limits)) {
        if (p == 3) continue;
        const ll even = p % 3 == 1 ? e + 1 : e / 2 + 1, odd = e + 1 - even;  // powers of p that leave 1, and that leave 2
        tie(one, two) = pair(one * even + two * odd, two * even + one * odd);
    }
    return wanted == 1 ? one : two;
}

// A001817, for the sum of x^(3k + 1) / (1 - x^(3k + 1)): https://oeis.org/A001817
static Num divisors_1_mod_3(const Num &n, Limits &limits) { return divisors_mod_3(n, 1, limits); }

// A001822, for the sum of x^(3k + 2) / (1 - x^(3k + 2)): https://oeis.org/A001822
static Num divisors_2_mod_3(const Num &n, Limits &limits) { return divisors_mod_3(n, 2, limits); }

// A000912, (sqrt(1 - 4x^2) - sqrt(1 - 4x)) / (2x): https://oeis.org/A000912
// With the generating function c(x) of the Catalan numbers, that is c(x) - x c(x^2).
static Num catalan_difference(const Num &n, Limits &limits) {
    return n.is_odd() ? catalan(n, limits) - catalan(n / 2, limits) : catalan(n, limits);
}

// A001002, dissections of a polygon into triangles and quadrilaterals: https://oeis.org/A001002
// x A(x) is the reverse of x - x^2 - x^3. By Lagrange's formula, a(n) is the sum of t(k) = (n + k)! / (n! (n - k)!
// (2k - n)!) over k, divided by n + 1. It starts at k = n, and goes down with small factors.
static Num dissections(const Num &index, Limits &limits) {
    const ll n = index.small();
    BigInt term = binomial(2 * n, n, limits), sum;
    for (ll k = n; 2 * k >= n; k--) {
        sum += term;
        term = term * (2 * k - n) * (2 * k - n - 1) / (n + k) / (n - k + 1);
        limits.tick(5 * (1 + (ll)term.a.size()));
    }
    return sum / (n + 1);
}

// A001659, the sum of d(k) y^k for y = x / (1 + x), where d(k) is the number of divisors: https://oeis.org/A001659
// The coefficient of x^n in y^k is (-1)^(n - k) binomial(n - 1, k - 1).
static Num bracket_function(const Num &index, Limits &limits) {
    const ll n = index.small();
    vector<int> divisors(n + 1);
    for (ll d = 1; d <= n; d++) {
        for (ll k = d; k <= n; k += d) divisors[k]++;
        limits.tick(1 + n / d);
    }
    BigInt choose = 1, sum;
    for (ll k = 1; k <= n; k++) {
        sum += choose * ((n - k) % 2 ? -divisors[k] : divisors[k]);
        choose = choose * (n - k) / k;
        limits.tick(4 * (1 + (ll)choose.a.size()));
    }
    return sum;
}

// 1 * 3 * 5 * ... * (2k - 1), the coefficient of x^k / k! in 1 / sqrt(1 - 2x)
static BigInt odd_product(ll k, Limits &limits) {
    if (k < 1) return 1;
    limits.check_digits((double)k * log10(2 * (double)k / exp(1.0)) - 1);
    vector<ll> numbers;
    for (ll i = 1; i <= k; i++) numbers.push_back(2 * i - 1);
    return product_of(numbers, limits);
}

// binomial(2n, n) without its factors 2, the numerator of the coefficient of x^n in 1 / sqrt(1 - x)
static BigInt odd_binomial(ll n, Limits &limits) {
    BigInt value = binomial(2 * n, n, limits);
    ll twos = 0;  // as many as n has ones in binary (Kummer)
    for (ll rest = n; rest; rest /= 2) twos += rest % 2;
    return value / big_pow(2, twos, limits);
}

// a(n) = factor(n) * the product of the odd numbers up to 2 (n - below) - 1, / divisor
struct OddProduct {
    int id;
    ll offset, below;
    BigInt (*factor)(const BigInt &n);
    ll divisor;
    string text;
};

static vector<NativeSequence> odd_products() {
    // From the generating functions in the entries, which are c(x) / (1 - 2x)^(k / 2) with a polynomial c, or the
    // formulas there. A001880 and A001881 are coefficients of Bessel polynomials, and A001194 and A001756 are
    // binomial(-1/2, k) binomial(-1/2, n - k) (-2)^n n! for k = 2 and 3.
    const vector<OddProduct> rows{
        {457, 0, -2, [](const BigInt &n) { return n + 1; }, 3, "(n + 1) (2n + 3)!! / 3"},
        {906, 0, -2, [](const BigInt &n) { return (n + 1) * 2; }, 3, "2 (n + 1) (2n + 3)!! / 3"},
        {1194, 2, 2, [](const BigInt &n) { return n * (n - 1) * 3; }, 2, "3 n (n - 1) (2n - 5)!! / 2"},
        {1756, 3, 3, [](const BigInt &n) { return n * (n - 1) * (n - 2) * 5; }, 2,
         "5 n (n - 1) (n - 2) (2n - 7)!! / 2"},
        {1880, 4, 2, [](const BigInt &n) { return (n - 2) * (n - 3); }, 6, "(n - 2) (n - 3) (2n - 5)!! / 6"},
        {1881, 5, 2, [](const BigInt &n) { return (n - 3) * (n - 4); }, 30, "(n - 3) (n - 4) (2n - 5)!! / 30"},
    };
    vector<NativeSequence> result;
    for (const OddProduct &row : rows) {
        auto compute = [row](const Num &n, Limits &limits) -> Num {
            if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
            return big_mul(odd_product(n.small() - row.below, limits), row.factor(n.to_big()), limits) / row.divisor;
        };
        result.push_back({row.id, row.offset, nullopt, compute,
                          "a(n) = " + row.text + ", where k!! = 1 * 3 * 5 * ... * k is multiplied in halves."});
    }
    return result;
}

// A001757, the middle of row n of the triangle A059366, binomial(n, k) (2k - 1)!! (2n - 2k - 1)!!:
// https://oeis.org/A001757
static Num middle_of_integral(const Num &n, Limits &limits) {
    const ll low = (n / 2).small(), high = (n - low).small();
    const BigInt odd = big_mul(odd_product(low, limits), odd_product(high, limits), limits);
    return big_mul(odd, binomial(n.to_big(), low, limits), limits);
}

// n! binomial(n, k) / k!, the coefficients of Laguerre polynomials, for the exponential generating function
// x^k / (k! (1 - x)^(k + 1))
static Num laguerre(const Num &n, ll k, Limits &limits) {
    return big_mul(factorial(n, limits).to_big(), binomial(n.to_big(), k, limits), limits) /
           factorial(k, limits).to_big();
}

// A001811: https://oeis.org/A001811
static Num laguerre_4(const Num &n, Limits &limits) { return laguerre(n, 4, limits); }

// A001812: https://oeis.org/A001812
static Num laguerre_5(const Num &n, Limits &limits) { return laguerre(n, 5, limits); }

// A001814, (2n)! / (2 (n - 1)!), for x / (1 - 4x)^(3/2): https://oeis.org/A001814
static Num hermite_2(const Num &n, Limits &limits) {
    if (!n.is_small()) throw EvalError(Failure::TooLarge, "a number got far too large");
    limits.check_digits(n.small() * log10(4 * (double)n.small() / exp(1.0)) - 1);
    return product_range(n.to_big(), n.small() + 1, limits) / 2;
}

// A001790, numerators for 1 / sqrt(1 - x): https://oeis.org/A001790
static Num root_numerator(const Num &n, Limits &limits) { return odd_binomial(n.small(), limits); }

// A001803, numerators for (1 - x)^(-3/2): https://oeis.org/A001803
// The coefficient is 2n + 1 times the one of 1 / sqrt(1 - x).
static Num root_cubed_numerator(const Num &n, Limits &limits) {
    return big_mul(odd_binomial(n.small(), limits), (n * 2 + 1).to_big(), limits);
}

// The coefficient of the Legendre polynomial P_k in x^m, for m = 2n or 2n + 1, times the odd part of binomial(2m, m),
// which makes it a whole number. From the integral of x^m P_k(x), that coefficient is
//     (2k + 1) m (m - 2) ... (m - k + 2) / ((m + 1) (m + 3) ... (m + k + 1))        for even k
//     (2k + 1) (m - 1) (m - 3) ... (m - k + 2) / ((m + 2) (m + 4) ... (m + k + 1))  for odd k
static Num legendre(ll n, int k, Limits &limits) {
    const ll m = 2 * n + k % 2;
    BigInt top = odd_binomial(m, limits) * (2 * k + 1), bottom = 1;
    for (ll factor = m - k + 2; factor <= m; factor += 2) top = top * factor;
    for (ll factor = m + 1 + k % 2; factor <= m + k + 1; factor += 2) bottom = bottom * factor;
    return top / bottom;
}

static vector<NativeSequence> legendre_coefficients() {  // A001795 to A001799, for P_0 to P_4
    vector<NativeSequence> result;
    for (int k = 0; k <= 4; k++) {
        auto compute = [k](const Num &n, Limits &limits) { return legendre(n.small(), k, limits); };
        result.push_back({1795 + k, k / 2, 800000, compute,
                          "The coefficient from the integral of x^m P_" + std::to_string(k) +
                              "(x), times the binomial coefficient binomial(2m, m) without its factors 2, for m = 2n" +
                              (k % 2 ? " + 1." : ".")});
    }
    return result;
}

vector<NativeSequence> power_series() {
    vector<NativeSequence> all{
        from_list(182, 1, 1500, tangents,
                 "The method of Brent and Harvey for tangent numbers, which only multiplies by small factors."),
        from_list(364, 0, 1500, secants,
                 "The method of Brent and Harvey for secant numbers, which only multiplies by small factors."),
        {.id = 111, .offset = 0, .largest = 3000, .compute = up_down,
         .method = "Tangent numbers for odd n and secant numbers for even n, by the method of Brent and Harvey.",
         .list = up_down_list, .slow_alone = true},
        {27642, 0, ANY_64_BIT, bernoulli_denominator,
         "Von Staudt and Clausen: multiplies the primes p for which p - 1 divides n."},
        {.id = 27641, .offset = 0, .largest = 3000, .compute = bernoulli_numerator,
         .method = "From the tangent number for n / 2, by the method of Brent and Harvey, and the denominator.",
         .list = bernoulli_numerators, .slow_alone = true},
        from_list(521, -1, 20000, j_function,
                 "E4^3 / Delta as power series, dividing by Jacobi's series for the cube of (1 - q)(1 - q^2)... eight "
                 "times."),
        from_list(35099, -1, 50000, mckay_thompson_2b,
                 "(eta(q) / eta(q^2))^24 + 64 as power series, with Jacobi's series for the cube of (1 - q)(1 - q^2)..."),
        {122, 0, nullopt, theta_3, "2 if n is a square, and 1 for n = 0."},
        {912, 0, 10000000, catalan_difference,
         "A Catalan number, minus the one for (n - 1) / 2 if n is odd. Those come from the prime factors of binomials."},
        {1002, 0, 100000, dissections,
         "Lagrange's formula for the reverse of x - x^2 - x^3: a sum where each term follows from the one before."},
        {1659, 1, 100000, bracket_function,
         "A sum of (-1)^(n - k) binomial(n - 1, k - 1) d(k), where d(k) is the number of divisors of k."},
        {1757, 0, 1000000, middle_of_integral,
         "binomial(n, k) (2k - 1)!! (2n - 2k - 1)!! for k = n / 2 rounded down, where k!! = 1 * 3 * 5 * ... * k."},
        {1790, 0, 1600000, root_numerator, "binomial(2n, n), from its prime factors, without its factors 2."},
        {1803, 0, 1600000, root_cubed_numerator,
         "2n + 1 times binomial(2n, n), from its prime factors, without its factors 2."},
        {1811, 4, nullopt, laguerre_4, "n! binomial(n, 4) / 4!, with the factorial multiplied in halves."},
        {1812, 5, nullopt, laguerre_5, "n! binomial(n, 5) / 5!, with the factorial multiplied in halves."},
        {1814, 1, nullopt, hermite_2, "(2n)! / (2 (n - 1)!), multiplied in halves."},
        {1817, 1, ANY_64_BIT, divisors_1_mod_3,
         "Factors n with Pollard's rho, then counts the divisors of the form 3k + 1."},
        {1822, 1, ANY_64_BIT, divisors_2_mod_3,
         "Factors n with Pollard's rho, then counts the divisors of the form 3k + 2."},
    };
    for (auto table : {generating_functions, odd_products, legendre_coefficients})
        for (NativeSequence &sequence : table()) all.push_back(std::move(sequence));
    return all;
}
