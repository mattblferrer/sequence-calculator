// The family PS, primes with a property: the sequences that need an algorithm of their own. Most others are a line of text
// for the search in prime_table.cpp. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <cmath>
#include <numbers>
#include <set>

#include "native/prime_sieve.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// from_list, for a list where each term alone takes as long as all up to it
NativeSequence listed(int id, ll offset, ll largest, ComputeAll list, const string &method) {
    NativeSequence sequence = from_list(id, offset, largest, std::move(list), method);
    sequence.slow_alone = true;
    return sequence;
}

double prime_guess(ll n) { return (double)n * log((double)n + 2); }

// ---- by counting primes ----

// The n-th number that is prime or a prime multiplied by 2 (A001751), or a prime or its square (A000430). There are
// pi(x) + pi(x/2) or pi(x) + pi(sqrt(x)) up to x.
Num prime_or_other(ll n, ll (*root)(ll x), ll (*other)(ll p), Limits &limits) {
    auto count = [&](ll x) { return count_primes(x, limits) + count_primes(root(x), limits); };
    auto between = [&](ll low, ll high) {
        vector<ll> found = primes_between(low, high, limits);
        for (ll p : primes_between(root(low - 1) + 1, root(high), limits)) found.push_back(other(p));
        sort(found.begin(), found.end());
        return found;
    };
    return nth_by_count(n, prime_guess(n), count, between);
}

// A000430, the primes and their squares: https://oeis.org/A000430
Num prime_or_square(const Num &n, Limits &limits) {
    return prime_or_other(n.small(), isqrt, [](ll p) { return p * p; }, limits);
}

// A001751, the primes and the primes multiplied by 2: https://oeis.org/A001751
Num prime_or_double(const Num &n, Limits &limits) {
    return prime_or_other(n.small(), [](ll x) { return x / 2; }, [](ll p) { return 2 * p; }, limits);
}

// A000879, the number of primes below prime(n)^2: https://oeis.org/A000879
Num primes_below_square(const Num &n, Limits &limits) {
    const ll p = nth_prime(n, limits).small();
    return count_primes(p * p, limits);
}

vector<Num> all_primes_below_squares(ll n, Limits &limits) {
    vector<ll> squares = first_primes(n, limits);
    for (ll &p : squares) p *= p;
    const vector<ll> counts = PrimeSieve(0, limits).counts(squares);
    return {counts.begin(), counts.end()};
}

// A002037, the product of the primes up to 3^n: https://oeis.org/A002037
Num primorial_up_to_power(const Num &n, Limits &limits) {
    return compute_native(*find_native(34386), big_pow(3, n.small(), limits), limits);
}

// A000747, the boustrophedon transform of the primes: https://oeis.org/A000747
// Row n of the triangle (Millar, Sloane and Young, J. Combin. Theory A 76, 1996) starts with prime(n + 1). Each other number
// is the one before it plus one of the row above, which is read backward. The term is the last number of the row.
vector<Num> boustrophedon_of_primes(ll n, Limits &limits) {
    vector<Num> terms;
    vector<BigInt> above;
    for (ll p : first_primes(n + 1, limits)) {
        vector<BigInt> row{BigInt(p)};
        for (size_t i = above.size(); i-- > 0;) {
            row.push_back(row.back() + above[i]);
            limits.tick(20 + 2 * (ll)row.back().a.size());
        }
        above = std::move(row);
        limits.check_digits((double)above.back().size());
        terms.push_back(above.back());
    }
    return terms;
}

// ---- cubic Gauss sums ----

// For a prime p = 3k + 1, the sum of cos(2 pi x^3 / p) over x = 1, ..., p is one of the three roots of
// z^3 - 3 p z - p L = 0 with 4p = L^2 + 27 M^2 and L = 1 mod 3. They are 2 sqrt(p) cos(t) for three angles t that are 120
// degrees apart, so one is above sqrt(p), one between -sqrt(p) and sqrt(p), and one below -sqrt(p) (Kummer). No simple rule
// is known for which one it is, so this adds up the cosines. x and -x give the same one. z = sqrt(p) or -sqrt(p) would need
// L^2 = 4p, so the sum is never that. This stops if it is closer than 10^-3, which is far more than the rounding errors.
int kummer_class(ll p, Limits &limits) {
    const double angle = 2 * numbers::pi / (double)p, root = sqrt((double)p);
    vector<double> cosines((size_t)p);
    for (ll i = 0; 2 * i <= p; i++) cosines[i] = cosines[(p - i) % p] = cos(angle * (double)i);
    limits.tick(20 * p);
    double sum = 1;  // for x = p
    ll cube = 0, step = 1, second = 6;  // x^3, its difference to the next one, and the difference of these, mod p
    for (ll x = 1; 2 * x < p; x++) {
        cube += step;
        if (cube >= p) cube -= p;
        step += second;
        if (step >= p) step -= p;
        second += 6;
        if (second >= p) second -= p;
        sum += 2 * cosines[cube];
    }
    if (fabs(fabs(sum) - root) < 1e-3) throw EvalError(Failure::TooLarge, "a sum is too close to the bound");
    return sum > root ? 1 : sum < -root ? -1 : 0;
}

// A000921, A000922 and A000923, the primes with each of the three: https://oeis.org/A000921
template <int WANTED>
vector<Num> kummer_primes(ll n, Limits &limits) {
    vector<Num> found;
    PrimeSieve(7, limits).visit([&](ll p) {
        if (p % 3 == 1 && kummer_class(p, limits) == WANTED) found.push_back(p);
        return (ll)found.size() < n;
    });
    return found;
}

// ---- class numbers ----

// Does Q(sqrt p) have class number 1, for a prime p = 3 mod 4? Its discriminant is 4p, so every ideal class has an ideal of
// norm at most sqrt(p) (Minkowski). It is 1 exactly when for each prime q < sqrt(p) that isn't inert, x^2 - p y^2 = q or -q
// has a solution. As q < sqrt(p), x/y is then a convergent of sqrt(p) (Lagrange), and q is one of the Q in its continued
// fraction (P + sqrt(p)) / Q, which are x^2 - p y^2 for the convergents up to the sign.
bool has_class_number_1(ll p, const vector<ll> &primes, Limits &limits) {
    const ll root = isqrt(p);
    vector<char> is_norm((size_t)(2 * root + 2));
    ll big_p = 0, q = 1;
    do {  // one period
        const ll next = (big_p + root) / q * q - big_p;
        q = (p - next * next) / q;
        big_p = next;
        is_norm[q] = 1;
        limits.tick(15);
    } while (q != 1);
    for (ll r : primes) {
        if (r > root) break;
        limits.tick(50);
        if (!is_norm[r] && (r == 2 || jacobi(p, r) == 1)) return false;
    }
    return true;
}

// A002052: https://oeis.org/A002052. Its comments say that these are the primes p > 2 where Z[sqrt p] has unique
// factorization, so p = 3 mod 4 and Q(sqrt p) has class number 1.
vector<Num> primes_with_class_number_1(ll n, Limits &limits) {
    vector<Num> found;
    const vector<ll> primes = primes_up_to(100000, limits);  // p stays far below 10^10
    PrimeSieve(3, limits).visit([&](ll p) {
        if (p % 4 == 3 && has_class_number_1(p, primes, limits)) found.push_back(p);
        return (ll)found.size() < n;
    });
    return found;
}

// The class number of Q(sqrt p) for a prime p = 1 mod 4. The fundamental unit has norm -1, so this is the number of cycles
// of reduced forms of discriminant p, see real_class_number in factor_sequences.cpp.
ll class_number_of_prime(ll p, Limits &limits) {
    const ll s = isqrt(p);
    set<pair<ll, ll>> forms;
    for (ll b = 1; b <= s; b += 2) {
        const ll product = (p - b * b) / 4;
        limits.tick(3 * b);
        for (ll a = (s - b) / 2 + 1; 2 * a <= s + b; a++)
            if (product % a == 0) forms.insert({a, b}), forms.insert({-a, b});
    }
    ll cycles = 0;
    for (; !forms.empty(); cycles++) {
        auto [a, b] = *forms.begin();
        while (forms.erase({a, b})) {
            const ll c = (b * b - p) / (4 * a), m = 2 * llabs(c);
            b = s - ((s + b) % m + m) % m;
            a = c;
            limits.tick(200);
        }
    }
    return cycles;
}

// A002142, the primes p = 1 mod 4 where the class number is larger than for all smaller ones: https://oeis.org/A002142
vector<Num> class_number_records(ll n, Limits &limits) {
    vector<Num> found;
    ll most = 0;
    PrimeSieve(5, limits).visit([&](ll p) {
        if (p % 4 != 1) return true;
        const ll h = class_number_of_prime(p, limits);
        if (h > most) most = h, found.push_back(p);
        return (ll)found.size() < n;
    });
    return found;
}

// ---- forms and roots ----

// A002346 and A002347, the x and y with 4p = x^2 + 11 y^2, for all primes p that have them: https://oeis.org/A002346
template <bool GIVE_X>
vector<Num> eleven_form(ll n, Limits &limits) {
    vector<Num> found;
    PrimeSieve(3, limits).visit([&](ll p) {
        limits.tick(1000);
        if (const auto [x, y] = cornacchia(11, p, 4); x || y) found.push_back(GIVE_X ? x : y);
        return (ll)found.size() < n;
    });
    return found;
}

// A003147, the primes p with a primitive root g with g^2 = g + 1 mod p: https://oeis.org/A003147
// 2g - 1 is a square root of 5. So p is 5, or 1 or 4 mod 5, and then the two solutions have the product -1.
vector<Num> primes_with_fibonacci_root(ll n, Limits &limits) {
    vector<Num> found{5};  // with 3
    PrimeSieve(11, limits).visit([&](ll p) {
        if (p % 5 != 1 && p % 5 != 4) return (ll)found.size() < n;
        limits.tick(3000);
        const OddModulus mod(p);
        const ll one = mod.to(1);
        // Solve g^2 - g - 1 = 0 with (z + r)^((p-1)/2) for a few r (Cantor and Zassenhaus): this is 1 for one of the two
        // solutions z and -1 for the other, for about half of all r. It is u z + v modulo z^2 - z - 1.
        ll root = -1;
        const auto plus = [p](ll a, ll b) { return a + b >= p ? a + b - p : a + b; };
        for (ll r = 1; root < 0; r++) {
            ll u = 0, v = one, a = one, b = mod.to(r % p);
            for (ll e = (p - 1) / 2; e; e >>= 1) {
                const auto times = [&](ll u1, ll v1, ll u2, ll v2) {  // z^2 = z + 1
                    const ll uu = mod.times(u1, u2), cross = plus(mod.times(u1, v2), mod.times(v1, u2));
                    return pair{plus(uu, cross), plus(uu, mod.times(v1, v2))};
                };
                if (e & 1) tie(u, v) = times(u, v, a, b);
                tie(a, b) = times(a, b, a, b);
            }
            if (u == 0) continue;
            const ll inverse = mod.power(u, p - 2);  // u z + v = 1, so z = (1 - v) / u
            const ll z = mod.times(plus(one, p - v), inverse);
            if (mod.times(z, z) == plus(z, one)) root = z;
        }
        const ll other = plus(one, p - root);
        const vector<Factor> factors = factorize(p - 1, limits);
        for (ll g : {root, other})
            if (none_of(factors.begin(), factors.end(), [&](const Factor &f) { return mod.power(g, (p - 1) / f.prime) == one; })) {
                found.push_back(p);
                break;
            }
        return (ll)found.size() < n;
    });
    found.resize((size_t)n);
    return found;
}

// A003424, the primes (p^x - 1) / (p^y - 1) for a prime p: https://oeis.org/A003424
// This is only whole if y divides x. With q = p^y and m = x / y it is 1 + q + ... + q^(m-1), which is only prime for a prime
// m. For a bound B and m > 2, q is below sqrt(B). For m = 2 it is q + 1, so q is a power of 2.
vector<Num> primes_from_powers(ll n, Limits &limits) {
    for (double bound = 1e6;; bound *= 100) {
        if (bound > 1e18) throw EvalError(Failure::TooLarge, "the primes got too large");
        const ll most = (ll)bound;
        vector<ll> found;
        for (ll q = 2; q < most; q *= 2)
            if (is_prime(q + 1)) found.push_back(q + 1);
        for (ll p : primes_up_to(isqrt(most), limits))
            for (i128 q = p; q * q < most; q *= p)
                for (ll m = 3;; m = next_prime(m)) {
                    limits.tick(300);
                    i128 sum = 0;
                    for (ll i = 0; i < m && sum <= most; i++) sum = sum * q + 1;
                    if (sum > most) break;
                    if (is_prime((ll)sum)) found.push_back((ll)sum);
                }
        sort(found.begin(), found.end());
        found.erase(unique(found.begin(), found.end()), found.end());
        if ((ll)found.size() >= n) return {found.begin(), found.begin() + n};
    }
}

// ---- large primes ----

// A002200, the primes 2^q 3^r 5^s + 1: https://oeis.org/A002200
// The primes that divide p - 1 are known, which gives a proof that p is prime.
vector<Num> primes_after_5_smooth(ll n, Limits &limits) {
    vector<Num> found;
    for (BigInt low = 0, high = 1000000;; low = high, high = high * high) {  // p - 1 in (low, high]
        vector<BigInt> smooth;
        for (BigInt a = 1; a <= high; a *= 5LL)
            for (BigInt b = a; b <= high; b *= 3LL)
                for (BigInt c = b; c <= high; c *= 2LL) {
                    limits.tick(20);
                    if (c > low) smooth.push_back(c);
                }
        limits.tick(200 * (ll)smooth.size());
        sort(smooth.begin(), smooth.end());
        for (const BigInt &number : smooth) {
            vector<ll> primes;
            for (ll q : {2, 3, 5})
                if (Num(number % q).is_zero()) primes.push_back(q);
            const Num p = number + BigInt(1);
            if (is_prime_with_factors(p, primes, limits)) found.push_back(p);
            if ((ll)found.size() == n) return found;
        }
    }
}

// A004051, the primes 2^a + 3^b: https://oeis.org/A004051
// Above 3.3 * 10^24, the test isn't a proof that they are prime, so the terms are unproven.
vector<Num> primes_2_and_3(ll n, Limits &limits) {
    vector<Num> found;
    for (BigInt low = 0, high = 1000000;; low = high, high = high * high) {
        vector<BigInt> sums;
        for (BigInt a = 1; a <= high; a *= 2LL)
            for (BigInt b = 1; a + b <= high; b *= 3LL) {
                limits.tick(20);
                if (a + b > low) sums.push_back(a + b);
            }
        sort(sums.begin(), sums.end());
        sums.erase(unique(sums.begin(), sums.end()), sums.end());
        for (const BigInt &sum : sums) {
            if (primality(sum, limits) != Primality::Composite) found.push_back(sum);
            if ((ll)found.size() == n) return found;
        }
    }
}

// The first numbers of a kind that are prime, where others have proven that these are: the test only has to rule out those
// between them, which is certain.
vector<Num> known_primes(ll n, ll first, BigInt (*number)(ll k, Limits &limits), Limits &limits) {
    vector<Num> found;
    for (ll k = first; (ll)found.size() < n; k = next_prime(k)) {  // k has to be prime, because the numbers for its divisors
        const Num value = number(k, limits);                        // divide this one
        if (primality(value, limits) != Primality::Composite) found.push_back(value);
    }
    return found;
}

// A000979, the primes (2^p + 1) / 3: https://oeis.org/A000979. A000978 has the exponents.
vector<Num> wagstaff_primes(ll n, Limits &limits) {
    return known_primes(n, 3, [](ll k, Limits &limits) { return (big_pow(2, k, limits) + BigInt(1)) / 3; }, limits);
}

// A004022, the primes (10^k - 1) / 9: https://oeis.org/A004022. For k = 1031, see Williams and Dubner, Math. Comp. 47, 1986.
vector<Num> repunit_primes(ll n, Limits &limits) {
    return known_primes(n, 2, [](ll k, Limits &limits) { return (big_pow(10, k, limits) - BigInt(1)) / 9; }, limits);
}

// ---- prime numbers of measurement ----

// A002049, the sums of the first n terms of A002048: https://oeis.org/A002049
// Each term of A002048 is the smallest number above the one before that isn't a sum of two or more consecutive earlier ones
// (MacMahon). It marks these sums up to a bound that is raised until it is enough.
vector<Num> numbers_of_measurement(ll n, Limits &limits) {
    for (ll bound = 10 * n + 100;; bound *= 2) {
        vector<char> is_sum((size_t)bound + 1);
        vector<ll> sums{0};  // of the first terms
        for (ll m = 1; m <= bound && (ll)sums.size() <= n; m++) {
            limits.tick(1);
            if (is_sum[m]) continue;
            sums.push_back(sums.back() + m);
            for (size_t i = sums.size() - 2; i-- > 0 && sums.back() - sums[i] <= bound;) {
                is_sum[sums.back() - sums[i]] = 1;
                limits.tick(1);
            }
        }
        if ((ll)sums.size() > n) return {sums.begin() + 1, sums.end()};
    }
}

}  // namespace

vector<NativeSequence> prime_sequences() {
    NativeSequence sums_of_powers = listed(4051, 1, 3000, primes_2_and_3,
        "Lists the sums 2^a + 3^b in order, and tests each. Those above 3.3 * 10^24 pass the Baillie-PSW test, which isn't a "
        "proof that they are prime.");
    sums_of_powers.proven = false;
    const string kummer = "Adds up the cosines for each prime p = 3k + 1, and compares the sum with sqrt(p).";
    return {
        {430, 1, 10000000000, prime_or_square, "Counts the primes up to x and sqrt(x), and moves x to the right place."},
        {1751, 1, 10000000000, prime_or_double, "Counts the primes up to x and x / 2, and moves x to the right place."},
        {.id = 879, .offset = 1, .largest = 200000, .compute = primes_below_square,
         .method = "Finds the n-th prime p, and counts the primes up to p^2 without listing them.",
         .list = all_primes_below_squares},
        {2037, 0, 15, primorial_up_to_power, "Sieves the primes up to 3^n and multiplies them in halves of similar size."},
        // A002035, numbers above 1 with only odd exponents: https://oeis.org/A002035
        {.id = 2035, .offset = 1, .largest = 100000000 - 1,
         .compute = [](const Num &n, Limits &limits) { return compute_native(*find_native(268335), n + 1, limits); },
         .method = "Finds the exponents in blocks of numbers with a sieve, and counts the numbers where all are odd."},
        from_list(747, 0, 1500, boustrophedon_of_primes,
                  "Builds the triangle of Millar, Sloane and Young, where each row adds up the one above it backward."),
        listed(921, 1, 3000, kummer_primes<1>, kummer),
        listed(922, 1, 3000, kummer_primes<0>, kummer),
        listed(923, 1, 3000, kummer_primes<-1>, kummer),
        listed(979, 1, 20, wagstaff_primes,
               "Tests (2^p + 1) / 3 for each prime p. The numbers that pass up to here are known to be prime."),
        listed(2049, 1, 1000000, numbers_of_measurement,
               "Marks the sums of consecutive terms of A002048, takes the next number without a mark, and adds up the terms."),
        listed(2052, 1, 100000, primes_with_class_number_1,
               "Looks for each prime q < sqrt(p) that isn't inert in the continued fraction of sqrt(p), as x^2 - p y^2."),
        listed(2142, 1, 14, class_number_records, "Counts the cycles of the reduced quadratic forms with discriminant p."),
        listed(2200, 1, 20000, primes_after_5_smooth,
               "Lists the numbers 2^q 3^r 5^s in order, and tests each number after one. Their primes give the proof (Lucas)."),
        listed(2346, 1, 300000, eleven_form<true>, "Solves 4p = x^2 + 11 y^2 for each prime p with Cornacchia's algorithm."),
        listed(2347, 1, 300000, eleven_form<false>, "Solves 4p = x^2 + 11 y^2 for each prime p with Cornacchia's algorithm."),
        listed(3147, 1, 300000, primes_with_fibonacci_root,
               "Solves g^2 = g + 1 modulo each prime, and finds out whether a solution has the order p - 1."),
        listed(3424, 1, 50000, primes_from_powers,
               "Lists 1 + q + ... + q^(m-1) for the prime powers q and primes m up to a bound, and tests each."),
        listed(4022, 1, 5, repunit_primes,
               "Tests (10^k - 1) / 9 for each prime k. The numbers that pass up to here are known to be prime."),
        sums_of_powers,
    };
}
