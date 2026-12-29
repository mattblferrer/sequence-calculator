// The continued fractions of a rational number for each n, such as the n-th harmonic number: how many terms they have, the
// sum of these, the largest one, and so on. For the family CF.
//
// A rational number has a finite continued fraction, which Euclid's algorithm gives. As in the OEIS, the last term is at
// least 2, because [..., a, 1] is the same number as [..., a + 1].

#include <cmath>
#include <numeric>
#include <set>

#include "native/constants.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

using Terms = vector<Num>;

namespace {
struct Ratio {
    BigInt top, bottom = 1;  // not always in lowest terms
};
}

static Terms terms_of(const Ratio &x, Limits &limits) { return continued_fraction(x.top, x.bottom, limits); }
static ll term_count(const Ratio &x, Limits &limits) { return continued_fraction_length(x.top, x.bottom, limits); }

// Calls use(a) for the terms of a / b, until it returns false
template <class Use>
static void each_term(ll a, ll b, const Use &use) {
    while (b != 0) {
        const ll quotient = a / b;
        if (!use(quotient)) return;
        a = exchange(b, a - quotient * b);
    }
}

static ll length_of(ll a, ll b) {
    ll length = 0;
    each_term(a, b, [&](ll) { return ++length; });
    return length;
}

// ---- which numbers ----

// Gives the fraction for each n. It is called with increasing n, so it can go on from the one before. "last" is the
// largest n that will come.
using Source = function<Ratio(ll n, Limits &limits)>;
using MakeSource = function<Source(ll last, Limits &limits)>;

static MakeSource direct(const function<Ratio(ll n, Limits &limits)> &fraction) {
    return [=](ll, Limits &) { return fraction; };
}

// sign(k) / denominator(k) for k = first to n, over the least common multiple of the denominators
static MakeSource sum_of(ll first, ll (*denominator)(ll k), ll (*sign)(ll k) = [](ll) { return 1LL; }) {
    return [=](ll, Limits &) {
        return [=, sum = Ratio{0}, next = first](ll n, Limits &limits) mutable {
            for (; next <= n; next++) {
                const ll d = denominator(next), common = gcd(sum.bottom.mod_small(d), d);
                limits.tick(3 * (ll)sum.bottom.a.size());
                sum.top = sum.top * (d / common) + sum.bottom / common * sign(next);
                sum.bottom = sum.bottom * (d / common);
            }
            return sum;
        };
    };
}

static ll itself(ll k) { return k; }
static const MakeSource HARMONIC = sum_of(1, itself);
static const MakeSource INVERSE_SQUARES = sum_of(1, [](ll k) { return k * k; });
static const MakeSource INVERSE_CUBES = sum_of(1, [](ll k) { return k * k * k; });
static const MakeSource INVERSE_FOURTH_POWERS = sum_of(1, [](ll k) { return k * k * k * k; });
static const MakeSource ALTERNATING = sum_of(1, itself, [](ll k) { return k % 2 ? 1LL : -1LL; });
static const MakeSource LEIBNIZ = sum_of(0, [](ll k) { return 2 * k + 1; }, [](ll k) { return k % 2 ? -1LL : 1LL; });

// 1/k! for k = first to n
static MakeSource inverse_factorials(ll first) {
    return [=](ll, Limits &) {
        return [=, sum = Ratio{1 - first}, next = 1LL](ll n, Limits &limits) mutable {
            for (; next <= n; next++) {
                limits.tick(2 * (ll)sum.bottom.a.size());
                sum = {sum.top * next + BigInt(1), sum.bottom * next};
            }
            return sum;
        };
    };
}

static Source inverse_primes(ll last, Limits &limits) {  // 1/2 + 1/3 + 1/5 + ... + 1/prime(n)
    return [primes = first_primes(last, limits), sum = Ratio{0}, next = 0LL](ll n, Limits &limits) mutable {
        for (; next < n; next++) {
            limits.tick(2 * (ll)sum.bottom.a.size());
            sum = {sum.top * primes[next] + sum.bottom, sum.bottom * primes[next]};
        }
        return sum;
    };
}

static Ratio compound_interest(ll n, Limits &limits) { return {big_pow(n + 1, n, limits), big_pow(n, n, limits)}; }  // (1 + 1/n)^n

static Ratio power_of_3_halves(ll n, Limits &limits) { return {big_pow(3, n, limits), big_pow(2, n, limits)}; }

static Ratio fifth_powers(ll n, Limits &limits) {  // F(n+1)^5 / F(n)^5
    return {big_pow(fibonacci(n + 1, limits).to_big(), 5, limits), big_pow(fibonacci(n, limits).to_big(), 5, limits)};
}

// n!! / (n-1)!! = 2 4 6 ... n / (1 3 5 ... (n-1)), or the other way around for an odd n
static Source double_factorials(ll, Limits &) {
    return [ratio = Ratio{1}, next = 1LL](ll n, Limits &limits) mutable {
        for (; next <= n; next++) {
            limits.tick(2 * (ll)ratio.top.a.size());
            ratio = {ratio.bottom * next, ratio.top};
        }
        return ratio;
    };
}

static Source sum_of_own_powers(ll, Limits &) {  // (1^1 + 2^2 + ... + n^n) / n^n
    return [sum = BigInt(0), next = 1LL](ll n, Limits &limits) mutable {
        for (; next <= n; next++) sum += big_pow(next, next, limits);
        return Ratio{sum, big_pow(n, n, limits)};
    };
}

static Ratio nested(ll n, Limits &limits) {  // 1/(1 + 2/(2 + 3/(3 + ... + n/n)))
    Ratio x{n};
    for (ll k = n - 1; k >= 1; k--) {
        limits.tick((ll)x.top.a.size());
        x = {x.top * k + x.bottom * (k + 1), x.top};
    }
    return {x.bottom, x.top};
}

// From two whole numbers for each prime(n) and n, and maybe prime(n+1)
static MakeSource with_primes(Ratio (*fraction)(ll n, ll p, ll next)) {
    return [=](ll last, Limits &limits) {
        return [=, primes = first_primes(last + 1, limits)](ll n, Limits &) { return fraction(n, primes[n - 1], primes[n]); };
    };
}
static const MakeSource PRIME_RATIO = with_primes([](ll, ll p, ll next) { return Ratio{next, p}; });
static const MakeSource PRIME_OVER_N = with_primes([](ll n, ll p, ll) { return Ratio{p, n}; });
static const MakeSource N_OVER_PRIME = with_primes([](ll n, ll p, ll) { return Ratio{n, p}; });
static const MakeSource MEAN_WITH_PRIME = with_primes([](ll n, ll p, ll) { return Ratio{BigInt(2) * BigInt(n) * BigInt(p), n + p}; });

static Ratio abundancy(ll n, Limits &limits) { return {divisor_sum(n, limits).to_big(), n}; }  // sum of 1/d for the divisors d
static Ratio phi_over_n(ll n, Limits &limits) { return {euler_phi(n, limits).to_big(), n}; }
static Ratio mean_of_divisors(ll n, Limits &limits) {  // n tau(n) / sigma(n)
    return {(divisor_count(n, limits) * n).to_big(), divisor_sum(n, limits).to_big()};
}

// The absolute values of the Bernoulli numbers B(0), B(step), B(2 step), ... from the tangent numbers T(k):
// |B(2k)| = 2k T(k) / (4^k (4^k - 1)). See Brent and Harvey, "Fast computation of Bernoulli, tangent and secant numbers", 2011.
static MakeSource bernoulli(ll step) {
    return [=](ll last, Limits &limits) {
        const ll count = last * step / 2;
        vector<BigInt> tangent(count + 1, 1);
        for (ll k = 2; k <= count; k++) tangent[k] = tangent[k - 1] * (k - 1);
        for (ll k = 2; k <= count; k++)
            for (ll j = k; j <= count; j++) {
                limits.tick(2 * (ll)tangent[j].a.size());
                tangent[j] = tangent[j - 1] * (j - k) + tangent[j] * (j - k + 2);
            }
        return [=](ll n, Limits &limits) -> Ratio {
            const ll index = n * step, k = index / 2;
            if (index < 2) return {1, index + 1};
            if (index % 2) return {0};
            const BigInt power = big_pow(4, k, limits);
            return {tangent[k] * index, big_mul(power, power - BigInt(1), limits)};
        };
    };
}

static MakeSource truncated(const string &constant) {  // to n decimal places
    return [=](ll last, Limits &limits) {
        ll spare = 20;
        optional<BigInt> digits;
        while (!digits) {
            digits = digits_up_to(evaluate(constant, Precision::at_least(last + spare, limits)), 10, last);
            spare *= 2;
        }
        const string text = digits->to_string();  // these constants have one digit before the point
        return [=](ll n, Limits &limits) { return Ratio{BigInt(text.substr(0, n + 1)), big_pow(10, n, limits)}; };
    };
}

// ---- what to say about the terms ----

using Statistic = Num (*)(const Terms &terms);

static Num length(const Terms &terms) { return (ll)terms.size(); }
static Num sum(const Terms &terms) { return accumulate(terms.begin(), terms.end(), Num(0)); }
static Num largest(const Terms &terms) { return ranges::max(terms); }
static Num last(const Terms &terms) { return terms.back(); }
static Num ones(const Terms &terms) { return (ll)count(terms.begin(), terms.end(), Num(1)); }
static Num ones_at_start(const Terms &terms) { return (ll)(ranges::find_if(terms, [](const Num &a) { return a != Num(1); }) - terms.begin()); }
static Num product(const Terms &terms) { return accumulate(terms.begin(), terms.end(), Num(1), multiplies<Num>()); }
static Num second(const Terms &terms) { return terms.at(1); }

// The same without the integer part
template <Statistic statistic>
static Num after_first(const Terms &terms) { return statistic(Terms(terms.begin() + 1, terms.end())); }

static const string FRACTION_METHOD = "Euclid's algorithm gives the continued fraction of a rational number.";

static NativeSequence about(int id, ll offset, ll largest_n, const MakeSource &make, Statistic statistic) {
    auto value = [=](const Ratio &x, Limits &limits) -> Num {
        if (statistic == length) return term_count(x, limits);
        if (statistic == after_first<length>) return term_count(x, limits) - 1;
        return statistic(terms_of(x, limits));
    };
    return {.id = id, .offset = offset, .largest = largest_n,
            .compute = [=](const Num &n, Limits &limits) {
                return value(make(n.small(), limits)(n.small(), limits), limits);
            },
            .method = FRACTION_METHOD,
            .list = [=](ll last, Limits &limits) {
                const Source source = make(last, limits);
                vector<Num> found;
                for (ll n = offset; n <= last; n++) found.push_back(value(source(n, limits), limits));
                return found;
            }};
}

// All terms of the fractions for n = first, first + 1, ..., one after the other. Each has at least one.
static NativeSequence table(int id, ll offset, ll largest_n, ll first, const MakeSource &make) {
    return from_list(id, offset, largest_n, [=](ll n, Limits &limits) {
        const size_t count = (size_t)(n - offset + 1);
        for (ll last = 20;; last *= 2) {
            const Source source = make(first + min(last, (ll)count) - 1, limits);
            vector<Num> all;
            for (ll row = first; row < first + last && all.size() < count; row++)
                for (Num &term : terms_of(source(row, limits), limits)) all.push_back(std::move(term));
            if (all.size() < count) continue;
            all.resize(count);
            return all;
        }
    }, FRACTION_METHOD);
}

static vector<NativeSequence> statistics() {
    const MakeSource compound = direct(compound_interest), halves = direct(power_of_3_halves);
    return {
        // The harmonic numbers, 1 + 1/2 + ... + 1/n: https://oeis.org/A055573
        about(55573, 1, 50000, HARMONIC, length),
        about(58027, 1, 50000, HARMONIC, sum),
        about(70266, 1, 50000, HARMONIC, largest),
        about(139036, 1, 50000, HARMONIC, ones),
        about(110020, 1, 50000, HARMONIC, last),
        about(111047, 1, 10000, HARMONIC, product),
        about(103187, 2, 50000, HARMONIC, second),
        about(112287, 1, 5000, HARMONIC, [](const Terms &terms) -> Num {  // the denominator of the sum of 1/a for the terms a
            Ratio total{0};
            for (const Num &a : terms) total = {total.top * a.to_big() + total.bottom, total.bottom * a.to_big()};
            Limits unlimited;
            return total.bottom / big_gcd(total.top, total.bottom, unlimited);
        }),
        table(100398, 1, 1000000, 1, HARMONIC),
        // Other sums
        about(373893, 1, 30000, ALTERNATING, after_first<length>),
        about(70154, 0, 30000, LEIBNIZ, length),
        about(70985, 1, 30000, INVERSE_SQUARES, length),
        about(61145, 1, 30000, INVERSE_SQUARES, sum),
        about(70986, 1, 20000, INVERSE_CUBES, length),
        about(70987, 1, 15000, INVERSE_FOURTH_POWERS, length),
        about(58299, 0, 20000, inverse_factorials(0), sum),
        about(71528, 1, 20000, inverse_factorials(1), ones),
        about(58028, 1, 15000, inverse_primes, sum),
        about(353299, 1, 15000, inverse_primes, length),
        // (1 + 1/n)^n, which goes to e: https://oeis.org/A071597
        about(71597, 1, 10000, compound, sum),
        about(71599, 1, 3000, compound, product),
        // (3/2)^n
        about(90397, 0, 200000, halves, length),
        about(71315, 1, 200000, halves, after_first<length>),
        about(71316, 1, 200000, halves, after_first<sum>),
        about(71337, 1, 20000, halves, after_first<product>),
        about(71915, 1, 200000, halves, after_first<ones>),
        about(71353, 1, 200000, halves, second),
        about(71291, 1, 200000, halves, [](const Terms &terms) { return terms.size() > 2 ? terms[2] : Num(0); }),
        // Primes
        about(71866, 1, 2000000, PRIME_RATIO, length),
        about(71867, 1, 2000000, PRIME_RATIO, largest),
        about(110021, 1, 2000000, PRIME_RATIO, last),
        about(112768, 1, 2000000, PRIME_RATIO, sum),
        table(109374, 1, 2000000, 1, PRIME_RATIO),
        about(107898, 1, 2000000, N_OVER_PRIME, length),
        about(107901, 1, 2000000, PRIME_OVER_N, length),
        about(107900, 1, 2000000, PRIME_OVER_N, sum),
        about(107918, 1, 2000000, MEAN_WITH_PRIME, length),
        about(107919, 1, 2000000, MEAN_WITH_PRIME, sum),
        about(335620, 2, 10000000000, direct([](ll n, Limits &limits) { return Ratio{n, count_primes(n, limits)}; }), length),
        // Divisors
        about(71862, 1, HUGE_ROWS, direct(abundancy), length),
        about(342866, 1, HUGE_ROWS, direct(phi_over_n), length),
        about(349474, 1, HUGE_ROWS, direct(mean_of_divisors), length),
        about(349497, 1, HUGE_ROWS, direct(mean_of_divisors), [](const Terms &terms) { return ranges::min(terms); }),
        // Bernoulli numbers
        about(138703, 0, 1600, bernoulli(1), sum),
        about(138706, 0, 800, bernoulli(2), sum),
        table(138701, 0, 15000, 0, bernoulli(1)),
        table(138704, 0, 10000, 0, bernoulli(2)),
        // Others
        about(58314, 1, 10000, double_factorials, sum),
        about(319515, 1, 10000, sum_of_own_powers, [](const Terms &terms) { return terms.size() > 1 ? terms[1] : Num(1); }),  // 1 = 0 + 1/1
        about(88458, 1, 4000, direct(nested), length),
        about(113500, 0, 10000, direct([](ll n, Limits &limits) { return fifth_powers(5 * n + 2, limits); }), largest),
        about(113506, 1, 50000, direct(fifth_powers), largest),
        about(213809, 1, 50000, direct(fifth_powers), [](const Terms &terms) -> Num { return (ll)(ranges::max_element(terms) - terms.begin()) + 1; }),
        about(110919, 1, HUGE_ROWS, direct([](ll n, Limits &limits) -> Ratio {  // floor(n phi) / n
            return {(BigInt(n) + big_root(BigInt(n) * BigInt(n) * 5, 2, limits)) / 2, n};
        }), ones_at_start),
        // Constants, cut off after n decimal places
        about(80229, 0, 50000, truncated("phi"), length),
        about(81836, 0, 50000, truncated("phi"), largest),
        about(65019, 0, 50000, truncated("phi"), ones_at_start),
        about(80235, 0, 50000, truncated("pi"), length),
        about(179852, 1, 50000, [](ll last, Limits &limits) -> Source {  // a(1) is for 2, without any decimal places
            return [source = truncated("e")(last - 1, limits)](ll n, Limits &limits) { return source(n - 1, limits); };
        }, length),
    };
}

// ---- the first n with a property ----

static NativeSequence listed(int id, ll offset, ll largest_n, const ComputeAll &list) {
    NativeSequence result = from_list(id, offset, largest_n, list, FRACTION_METHOD);
    result.slow_alone = true;
    return result;
}

// The first numbers n = 1, 2, ... where belongs(n) is true
static vector<Num> numbers_with(ll count, const function<bool(ll n)> &belongs) {
    vector<Num> found;
    for (ll n = 1; (ll)found.size() < count; n++)
        if (belongs(n)) found.push_back(n);
    return found;
}

static vector<NativeSequence> searches() {
    return {
        listed(139001, 1, 10000, [](ll n, Limits &limits) {  // partial sums of the lengths for harmonic numbers
            const Source source = HARMONIC(n, limits);
            vector<Num> sums;
            for (ll k = 1, total = 0; k <= n; k++) sums.push_back(total += term_count(source(k, limits), limits));
            return sums;
        }),
        listed(71112, 1, 5000, [](ll n, Limits &limits) {  // at least n terms
            vector<Num> found;
            for (ll k = 1; (ll)found.size() < n; k++) {
                const ll length = term_count(compound_interest(k, limits), limits);
                while ((ll)found.size() < min(n, length)) found.push_back(k);
            }
            return found;
        }),
        listed(81838, 1, 1000, [](ll n, Limits &limits) {  // the last term is 2
            const Source source = truncated("phi")(5 * n + 50, limits);
            return numbers_with(n, [&](ll k) { return terms_of(source(k, limits), limits).back() == Num(2); });
        }),
        listed(71864, 1, 100000, [](ll n, Limits &limits) {
            return numbers_with(n, [&](ll k) {
                return !is_prime(k) && length_of(divisor_sum(k, limits).small(), k) == divisor_count(k, limits).small();
            });
        }),
        listed(107426, 1, 100000, [](ll n, Limits &limits) {  // the primes p where prime(p) / p has terms with a prime sum
            vector<Num> found;
            for (ll most = 1000;; most *= 2) {
                const vector<ll> primes = first_primes(most, limits);
                found.clear();
                for (const ll p : primes) {
                    if (p > most) break;
                    ll total = 0;
                    each_term(primes[p - 1], p, [&](ll a) { return total += a; });
                    if (is_prime(total)) found.push_back(p);
                    if ((ll)found.size() == n) return found;
                }
            }
        }),
    };
}

// ---- all fractions with the same denominator or numerator ----

// The largest term of k / n, if it is below "most"; otherwise anything from there on
static ll largest_below(ll k, ll n, ll most) {
    ll largest = 0;
    each_term(k, n, [&](ll a) { largest = max(largest, a); return largest < most; });
    return largest;
}

// {f, k}: the k < n without a common factor where the largest term is as small as possible
static pair<ll, ll> least_largest_term(ll n, Limits &limits) {
    pair<ll, ll> best{LLONG_MAX, 0};
    for (ll k = 1; k < n; k++) {
        limits.tick(5);
        if (gcd(k, n) == 1)
            if (const ll largest = largest_below(k, n, best.first); largest < best.first) best = {largest, k};
    }
    return best;
}

namespace {
struct Longest {
    ll length, first, count;
};
}

static Longest longest_fraction(ll n, Limits &limits) {  // of n/1, n/2, ..., n/n
    Longest best{0, 0, 0};
    for (ll k = 1; k <= n; k++) {
        limits.tick(10);
        const ll length = length_of(n, k);
        if (length > best.length) best = {length, k, 0};
        best.count += length == best.length;
    }
    return best;
}

// How many of n/1, ..., n/n have a palindrome of odd or even length, with the last term as it is or as a - 1 and 1?
static ll palindromes(ll n, bool odd, Limits &limits) {
    ll count = 0;
    for (ll k = 1; k <= n; k++) {
        vector<ll> terms;
        each_term(n, k, [&](ll a) { terms.push_back(a); return true; });
        limits.tick(5 * (ll)terms.size());
        if (terms.size() % 2 != odd) {
            if (terms.back() == 1) continue;  // only for 1 itself
            terms.back()--;
            terms.push_back(1);
        }
        count += equal(terms.begin(), terms.end(), terms.rbegin());
    }
    return count;
}

// The largest number of terms of a/b + 1/m for m >= 1, and the first m. The sum is (a m + b) / (b m), and its terms from the
// second on only depend on how large m is and on m mod b^2: a/b + 1/m = a/b + something that is smaller than the distance to
// the next fractions, once m > b^2. Then the terms begin with those of a/b, in the version with the right parity, and end
// with those of a number m / b^2 + c. Its integer part changes with m, but not the number of its terms, unless that part is
// 0. So all lengths come up for m below 3 b^2.
static pair<ll, ll> longest_with_unit_fraction(ll a, ll b, Limits &limits) {
    const ll common = gcd(a, b);
    a /= common, b /= common;
    pair<ll, ll> best{0, 0};
    for (ll m = 1; m <= 3 * b * b + 3; m++) {
        limits.tick(10);
        if (const ll length = length_of(a * m + b, b * m); length > best.first) best = {length, m};
    }
    return best;
}

template <class Compute>
static NativeSequence each_alone(int id, ll offset, ll largest_n, const Compute &compute) {
    return {.id = id, .offset = offset, .largest = largest_n,
            .compute = [=](const Num &n, Limits &limits) -> Num { return compute(n.small(), limits); }, .method = FRACTION_METHOD};
}

static pair<ll, ll> triangle_place(ll n) {  // the n-th place of a triangle, from (1, 1) on
    const ll row = (isqrt(8 * n - 7) + 1) / 2;
    return {row, n - row * (row - 1) / 2};
}

static vector<NativeSequence> of_all_fractions() {
    auto triangle_sum = [](ll n, Limits &limits) {  // 1/row + 1/column + 1/m
        const auto [row, column] = triangle_place(n);
        return longest_with_unit_fraction(row + column, row * column, limits);
    };
    // How many k up to n have twice as many terms for n^2 / k^2 as for n / k
    auto doubled = [](ll n, bool only_coprime, Limits &limits) {
        ll count = 0;
        for (ll k = 1; k <= n; k++) {
            limits.tick(20);
            count += (!only_coprime || gcd(n, k) == 1) && length_of(n * n, k * k) == 2 * length_of(n, k);
        }
        return count;
    };
    return {
        // Zaremba, "La methode des bons treillis pour le calcul des integrales multiples", 1972: https://oeis.org/A141822
        each_alone(141822, 2, 5000000, [](ll n, Limits &limits) { return least_largest_term(n, limits).first; }),
        each_alone(141821, 2, 5000000, [](ll n, Limits &limits) { return least_largest_term(n, limits).second; }),
        // The same with the last term split into a - 1 and 1: https://oeis.org/A006839
        each_alone(6839, 1, 5000000, [](ll n, Limits &limits) {
            ll best = n == 1 ? 1 : LLONG_MAX;
            for (ll k = 1; k < n; k++) {
                limits.tick(5);
                if (gcd(k, n) != 1) continue;
                ll largest = 1, before = 0;  // "before" could be the last term
                each_term(k, n, [&](ll a) { largest = max(largest, exchange(before, a)); return largest < best; });
                best = min(best, max(largest, before - 1));
            }
            return best;
        }),
        each_alone(82408, 1, 10000000, [](ll n, Limits &limits) {  // the least k where n / k has no term above 2
            for (ll k = 1;; k++) {
                limits.tick(3);
                if (largest_below(n, k, 3) <= 2) return k;
            }
        }),
        each_alone(71647, 1, 5000000, [](ll n, Limits &limits) { return longest_fraction(n, limits).length; }),
        each_alone(84242, 1, 5000000, [](ll n, Limits &limits) { return longest_fraction(n, limits).first; }),
        each_alone(89641, 1, 5000000, [](ll n, Limits &limits) { return longest_fraction(n, limits).count; }),
        each_alone(92089, 1, 2000000, [](ll n, Limits &limits) { return palindromes(n, true, limits); }),
        each_alone(92147, 1, 2000000, [](ll n, Limits &limits) { return palindromes(n, false, limits); }),
        each_alone(336090, 1, 5000000, [=](ll n, Limits &limits) { return doubled(n, false, limits); }),
        each_alone(336344, 1, 5000000, [=](ll n, Limits &limits) { return doubled(n, true, limits); }),
        each_alone(91942, 1, 2000, [](ll n, Limits &limits) { return longest_with_unit_fraction(1, n, limits).first; }),
        each_alone(91941, 1, 2000, [](ll n, Limits &limits) { return longest_with_unit_fraction(1, n, limits).second; }),
        each_alone(91944, 1, 1000, [=](ll n, Limits &limits) { return triangle_sum(n, limits).first; }),
        each_alone(91943, 1, 1000, [=](ll n, Limits &limits) { return triangle_sum(n, limits).second; }),
        // The least 2 + c(k) + 2 (c(1) + ... + c(k-1)) for p / q = [0; c1, ..., ck] with p + q = n and no common factor
        each_alone(225179, 1, 5000000, [](ll n, Limits &limits) {
            ll best = n == 1 ? 1 : LLONG_MAX;
            for (ll p = 1; 2 * p <= n; p++) {
                limits.tick(10);
                if (gcd(p, n) != 1) continue;
                ll total = 0, last = 0;
                each_term(p, n - p, [&](ll a) { total += a; last = a; return true; });
                best = min(best, 2 + 2 * total - last);
            }
            return best;
        }),
        // The sum of the terms for the fractional part of n / k, by antidiagonals from (n, 1) to (1, n)
        each_alone(332342, 1, HUGE_ROWS, [](ll n, Limits &) {
            const auto [diagonal, k] = triangle_place(n);
            ll total = 0;
            each_term((diagonal + 1 - k) % k, k, [&](ll a) { total += a; return true; });
            return total;
        }),
    };
}

// ---- each term from the ones before ----

static Ratio value_of(const vector<Num> &terms, Limits &limits) {  // of [a1; a2, ..., an]
    Ratio x{1, 0};
    for (auto a = terms.rbegin(); a != terms.rend(); a++) {
        limits.tick(2 * (ll)x.top.a.size());
        x = {a->to_big() * x.top + x.bottom, x.top};
    }
    return x;
}

static Ratio added(const Ratio &x, const Ratio &y, Limits &limits) {
    return {big_mul(x.top, y.bottom, limits) + big_mul(y.top, x.bottom, limits), big_mul(x.bottom, y.bottom, limits)};
}

// a(1) = 1, and then each term is the sum of the terms for the number that "next" makes from those before
static NativeSequence from_sums(int id, ll largest_n, Ratio (*next)(const vector<Num> &before, Limits &limits)) {
    return listed(id, 1, largest_n, [=](ll n, Limits &limits) {
        vector<Num> found = {1};
        while ((ll)found.size() < n) found.push_back(sum(terms_of(next(found, limits), limits)));
        return found;
    });
}

// a(n) is the least number above the one before (or from there on, if "same" is true) for which the terms of
// S = 1/a(1) + ... + 1/a(n) have a certain statistic
static vector<Num> greedy(vector<Num> found, ll count, bool same, const function<bool(const Terms &terms, ll n)> &fits, Limits &limits) {
    Ratio total{0};
    for (const Num &a : found) total = added(total, {1, a.to_big()}, limits);
    for (ll a = found.back().small(); (ll)found.size() < count;) {
        for (a += !same;; a++) {
            const Ratio next{total.top * a + total.bottom, total.bottom * a};
            limits.tick(3 * (ll)next.top.a.size());
            if (!fits(terms_of(next, limits), (ll)found.size() + 1)) continue;
            const BigInt common = big_gcd(next.top, next.bottom, limits);
            total = {next.top / common, next.bottom / common};
            break;
        }
        found.push_back(a);
    }
    found.resize(count);
    return found;
}

static vector<NativeSequence> recursive() {
    // Here n counts the terms from 1 on, whatever the offset is
    auto unit_fractions = [](int id, ll offset, ll largest_n, vector<Num> first, bool (*fits)(const Terms &terms, ll n), bool same = false) {
        return listed(id, offset, largest_n, [=](ll n, Limits &limits) { return greedy(first, n - offset + 1, same, fits, limits); });
    };
    return {
        from_sums(57873, 300, [](const vector<Num> &a, Limits &limits) {  // a(n)/a(1) + a(n-1)/a(2) + ... + a(1)/a(n)
            Ratio total{0};
            for (size_t i = 0; i < a.size(); i++) total = added(total, {a[a.size() - 1 - i].to_big(), a[i].to_big()}, limits);
            return total;
        }),
        from_sums(58081, 1000, [](const vector<Num> &a, Limits &limits) {
            return added(value_of(a, limits), value_of({a.rbegin(), a.rend()}, limits), limits);
        }),
        from_sums(58082, 1400, [](const vector<Num> &a, Limits &limits) {
            const Ratio x = value_of(a, limits);
            return added(x, {x.bottom, x.top}, limits);
        }),
        from_sums(58083, 500, [](const vector<Num> &a, Limits &limits) {
            const Ratio x = value_of({a.rbegin(), a.rend()}, limits);
            return added(x, {x.bottom, x.top}, limits);
        }),
        from_sums(61143, 1000, [](const vector<Num> &a, Limits &limits) {
            const Ratio x = value_of(a, limits);
            return Ratio{big_mul(x.top, x.top, limits), big_mul(x.bottom, x.bottom, limits)};
        }),
        // Row 1 is 1, and each row has the terms for the sum of 1/a over the terms a of all rows before
        from_list(126336, 1, 20000, [](ll n, Limits &limits) {
            vector<Num> all, row = {1};
            Ratio total{0};
            while (all.insert(all.end(), row.begin(), row.end()), (ll)all.size() < n) {
                for (const Num &a : row) total = {total.top * a.to_big() + total.bottom, total.bottom * a.to_big()};
                row = terms_of(total, limits);
            }
            all.resize(n);
            return all;
        }, FRACTION_METHOD),
        unit_fractions(70898, 0, 60, {1}, [](const Terms &terms, ll n) { return largest(terms) == Num(2 * (n - 1)); }),
        unit_fractions(70899, 1, 60, {1}, [](const Terms &terms, ll n) { return largest(terms) == Num(3 * n); }),
        unit_fractions(70900, 0, 60, {1}, [](const Terms &terms, ll) { return largest(terms) == length(terms); }, true),
        unit_fractions(70902, 1, 40, {1}, [](const Terms &terms, ll n) { return largest(terms) == Num(n * n); }),
        unit_fractions(71013, 0, 90, {1}, [](const Terms &terms, ll n) { return (ll)terms.size() == 2 * (n - 1); }),
        unit_fractions(71183, 1, 40, {1}, [](const Terms &terms, ll n) { return sum(terms) == Num(n * n); }),
        unit_fractions(71184, 1, 45, {1}, [](const Terms &terms, ll n) { return sum(terms) == Num(n * (n + 1) / 2); }),
        unit_fractions(174604, 1, 42, {1}, [](const Terms &terms, ll n) { return largest(terms) == Num(n); }),
        // More terms than before
        listed(76514, 1, 205, [](ll n, Limits &limits) {
            size_t length = 1;
            return greedy({1}, n, false, [&](const Terms &terms, ll) {
                if (terms.size() <= length) return false;
                length = terms.size();
                return true;
            }, limits);
        }),
    };
}

// ---- n [n; k, ..., k, n] = [x; ..., x] ----

// The least number m of k's. With U(0) = 0, U(1) = 1 and U(j+1) = k U(j) + U(j-1), the number [n; k, ..., k, n] has the
// denominator n U(m+1) + U(m), and first and last term are the same exactly if n divides U(m+1). The formula in A213648
// proves this for k = 1, and the same matrices give it for any k.
static ll least_repeats(ll n, ll k, Limits &limits) {
    ll before = 1 % n, now = k % n, m = 1;
    for (; now != 0; m++) {
        limits.tick();
        before = exchange(now, (ll)(((i128)k * now + before) % n));
    }
    return m;
}

static vector<NativeSequence> repeated_terms() {
    vector<NativeSequence> all;
    const string method = "Goes through a generalized Fibonacci sequence modulo n until n divides a term.";
    for (const auto &[id, k] : vector<pair<int, ll>>{{213648, 1}, {262212, 2}, {262213, 3}, {262214, 4}, {262215, 5}, {262216, 6},
             {262217, 7}, {262218, 8}, {262219, 9}, {262220, 10}, {213900, 11}, {262211, 12}})
        all.push_back({.id = id, .offset = 2, .largest = 100000000,
                       .compute = [k = k](const Num &n, Limits &limits) -> Num { return least_repeats(n.small(), k, limits); },
                       .method = method});
    // The n where that is n itself. A213893 for k = 4 and A213899 for k = 10 lack a term, 2503 and 983.
    for (const auto &[id, k] : vector<pair<int, ll>>{{213891, 2}, {213892, 3}, {213894, 5}, {213895, 6}, {213896, 7},
             {213897, 8}, {213898, 9}, {261311, 12}}) {
        auto block = [k = k](Limits &limits) {
            return [k, &limits](ll low, ll high) {
                vector<char> marks;
                for (ll n = low; n < high; n++) marks.push_back(least_repeats(n, k, limits) == n);
                return marks;
            };
        };
        all.push_back({.id = id, .offset = 1, .largest = 1600,
                       .compute = [=](const Num &n, Limits &limits) -> Num { return nth_by_sweep(n.small(), 2, block(limits), limits); },
                       .method = method,
                       .list = [=](ll n, Limits &limits) { return list_by_sweep(n, 2, block(limits), limits); },
                       .slow_alone = true});
    }
    return all;
}

// ---- the first terms of constants that depend on n ----

// Term "index" (0 for the integer part) of the continued fraction of an expression, see constants.hpp
static Num term_of(const string &expression, ll index, Limits &limits) {
    for (ll places = 30 + 2 * index;; places *= 2) {
        limits.check_digits((double)places);
        const vector<Num> terms = continued_fraction(evaluate(expression, Precision::at_least(places, limits)), (size_t)index + 1);
        if ((ll)terms.size() > index) return terms[index];
    }
}

// The term after the 1 in the continued fraction of zeta(n), which is floor(1 / (1/2^n + 1/3^n + ...))
static Num zeta_term(ll n, Limits &limits) {
    auto divided = [&](const BigInt &a, const BigInt &b) {
        tick_division(a, b, limits);
        return a / b;
    };
    if (n < 40) return term_of("zeta(" + std::to_string(n) + ")", 1, limits);
    for (ll spare = 20, count = 8;; spare *= 2, count *= 2) {
        const ll places = (ll)(0.61 * (double)n) + spare;
        limits.check_digits((double)places);
        const BigInt one = big_pow(10, places, limits);
        BigInt sum;
        for (ll k = 2; k <= count; k++) sum += divided(one, big_pow(k, n, limits));
        // Each was rounded down by less than 1. The others are less than the integral of 1/x^n from "count", which is less
        // than 1/count^(n-1)
        const BigInt error = BigInt(count + 1) + divided(one, big_pow(count, n - 1, limits));
        BigInt term = divided(one, sum + error);
        if (term == divided(one, sum)) return term;
    }
}

static vector<NativeSequence> of_constants() {
    const string method = "Computes the constant with a bound for the error, with more places until the term is certain.";
    auto second_term = [=](int id, ll offset, ll largest_n, const string &before, const string &after) -> NativeSequence {
        return {.id = id, .offset = offset, .largest = largest_n,
                .compute = [=](const Num &n, Limits &limits) { return term_of(before + n.to_string() + after, 1, limits); }, .method = method};
    };
    auto root = [](ll n) { return "root(" + std::to_string(n) + "," + std::to_string(n) + ")"; };
    return {
        {.id = 13697, .offset = 2, .largest = 200000,
         .compute = [](const Num &n, Limits &limits) { return zeta_term(n.small(), limits); },
         .method = "Adds the first powers in zeta(n) = 1 + 1/2^n + 1/3^n + ..., until the term is certain."},
        second_term(57603, 2, 1000000000, "log(", ")"),
        {.id = 90663, .offset = 2, .largest = 250,
         .compute = [=](const Num &n, Limits &limits) { return term_of(root(n.small()), 1, limits); }, .method = method},
        {.id = 90664, .offset = 2, .largest = 250,
         .compute = [=](const Num &n, Limits &limits) { return term_of(root(n.small()), n.small() - 1, limits); }, .method = method},
        // Term m of pi^k, by antidiagonals from (m, k) = (1, d) to (d, 1)
        {.id = 137299, .offset = 1, .largest = 100000,
         .compute = [](const Num &n, Limits &limits) {
             const auto [diagonal, m] = triangle_place(n.small());
             return term_of("pi^" + std::to_string(diagonal + 1 - m), m - 1, limits);
         },
         .method = method},
    };
}

vector<NativeSequence> rational_fractions() {
    vector<NativeSequence> all;
    for (auto part : {statistics, searches, of_all_fractions, recursive, repeated_terms, of_constants})
        for (NativeSequence &sequence : part()) all.push_back(std::move(sequence));
    return all;
}
