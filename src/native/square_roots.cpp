// The continued fractions of sqrt(n) and similar numbers for many n: how long their periods are, what is in them, and
// which n have a period of some kind. For the family CF.
//
// For a nonsquare d, sqrt(d) = [a0; a1, ..., aL] where a1 to aL repeat (Lagrange). aL = 2 a0 is the largest of them, and
// the ones before it are a palindrome. The algorithm only needs whole numbers, see Perron, "Die Lehre von den
// Kettenbruechen", 1913, or Cohen, "A Course in Computational Algebraic Number Theory", section 5.7:
// the k-th complete quotient is (p + sqrt(d)) / q, and then a = floor((p + a0) / q), p' = a q - p, q' = (d - p'^2) / q.

#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "native/tools.hpp"
#include "num/big_math.hpp"

using Terms = vector<ll>;

// sqrt(n) has a period of at most about sqrt(n) log(n) terms, so this many take less than a second
static constexpr ll LARGEST_ROOT = 100000000000000;

static bool is_square(ll n) { return isqrt(n) * isqrt(n) == n; }

// Calls use(a) for a1, a2, ... of sqrt(n), until aL or until it returns false. A square has none.
template <class Use>
static void each_term(ll n, Limits &limits, const Use &use) {
    const ll first = isqrt(n);
    if (first * first == n) return;
    for (ll p = first, before = 1, q = n - p * p;;) {
        limits.tick();
        const ll a = (first + p) / q, next = a * q - p;
        if (!use(a) || q == 1) return;
        before = exchange(q, before + a * (p - next));
        p = next;
    }
}

// The period of sqrt(n): a1 to aL, or nothing for a square
static Terms period(ll n, Limits &limits) {
    Terms terms;
    each_term(n, limits, [&](ll a) { terms.push_back(a); return true; });
    return terms;
}

// The middle of the palindrome is where two values of p or of q in a row are the same, so half of the steps are enough.
template <class Int>
static ll length_from_half(Int n, Int first) {
    Int p = first, before = 1, q = n - p * p;
    ll k = 1;
    for (; q != before; k++) {
        const Int a = (first + p) / q, next = a * q - p;
        if (next == p) return 2 * k;
        before = exchange(q, before + a * (p - next));
        p = next;
    }
    return 2 * k - 1;
}

// The length of the period of sqrt(n), or 0 for a square
static ll period_length(ll n, Limits &limits) {
    const ll first = isqrt(n);
    if (first * first == n) return 0;
    // Division is a lot faster with 32 bits. These numbers can't be negative, but their differences can, which is fine here.
    const ll length = n < 1000000000 ? length_from_half((unsigned)n, (unsigned)first) : length_from_half(n, first);
    limits.tick(length);
    return length;
}

// The period of (p + sqrt(d)) / q, where q > 0 divides d - p^2. After a few terms, a complete quotient x is reduced:
// x > 1 and its conjugate is between -1 and 0. From there on, it repeats. Nothing if d is a square.
static Terms period_of(ll p, ll q, ll d, Limits &limits) {
    const ll root = isqrt(d);
    Terms terms;
    if (root * root == d) return terms;
    auto step = [&] {
        limits.tick();
        ll top = q > 0 ? p + root : -(p + root + 1), a = top / abs(q);  // floor((p + sqrt(d)) / q)
        if (top % abs(q) < 0) a--;
        p = a * q - p;
        q = (d - p * p) / q;
        return a;
    };
    while (!(p > 0 && p <= root && q > root - p && q <= root + p)) step();
    const ll first_p = p, first_q = q;
    do terms.push_back(step());
    while (p != first_p || q != first_q);
    return terms;
}

// That of (1 + sqrt(n)) / 2, or (2 + sqrt(4 n)) / 4 to have a q that divides d - p^2
static Terms half_period(ll n, Limits &limits) {
    return n % 4 == 1 ? period_of(1, 2, n, limits) : period_of(2, 4, 4 * n, limits);
}

// ---- which numbers ----

namespace {
struct Numbers {
    ll largest;  // of the n below
    function<ll(ll n, Limits &limits)> one;
    function<vector<ll>(ll first, ll last, Limits &limits)> list = {};  // if that is much faster
};
}

static Numbers from_formula(ll largest, ll (*formula)(ll n)) {
    return {largest, [formula](ll n, Limits &) { return formula(n); }};
}

static ll nonsquare(ll n) { return n + isqrt(n) + (n > isqrt(n) * (isqrt(n) + 1)); }  // A000037

static const Numbers ALL = from_formula(LARGEST_ROOT, [](ll n) { return n; });
static const Numbers NONSQUARES = from_formula(LARGEST_ROOT - 20000000, nonsquare);

// The terms of another sequence here, a(n + shift)
static Numbers terms_of(int id, ll shift, ll largest) {
    return {largest,
            [=](ll n, Limits &limits) { return compute_native(*find_native(id), n + shift, limits).small(); },
            [=](ll first, ll last, Limits &limits) {
                const NativeSequence &sequence = *find_native(id);
                vector<ll> found;
                if (!sequence.list) {
                    for (ll n = first; n <= last; n++) found.push_back(compute_native(sequence, n + shift, limits).small());
                    return found;
                }
                for (const Num &term : sequence.list(last + shift, limits)) found.push_back(term.small());
                found.erase(found.begin(), found.begin() + (first + shift - sequence.offset));
                return found;
            }};
}

static Numbers primes() {
    return {100000000000, [](ll n, Limits &limits) { return nth_prime(n, limits).small(); },
            [](ll first, ll last, Limits &limits) {
                vector<ll> found = first_primes(last, limits);
                found.erase(found.begin(), found.begin() + (first - 1));
                return found;
            }};
}

// ---- what to say about a period ----

using Statistic = Num (*)(const Terms &terms);
using PeriodOf = Terms (*)(ll n, Limits &limits);

static Num length(const Terms &terms) { return (ll)terms.size(); }
static Num sum(const Terms &terms) { return accumulate(terms.begin(), terms.end(), 0LL); }
static Num least(const Terms &terms) { return terms.empty() ? 0 : *min_element(terms.begin(), terms.end()); }
static Num ones(const Terms &terms) { return (ll)count(terms.begin(), terms.end(), 1); }
static Num different(const Terms &terms) { return (ll)set<ll>(terms.begin(), terms.end()).size(); }

static Num common_multiple(const Terms &terms) {
    Num result = 1;
    for (const ll term : set<ll>(terms.begin(), terms.end())) result = result / gcd((result % term).small(), term) * term;
    return result;
}

static Num different_primes(const Terms &terms) {
    const set<ll> values(terms.begin(), terms.end());
    return (ll)count_if(values.begin(), values.end(), is_prime);
}

// The middle of the palindrome, which can be two equal terms; 0 if there is none, and -1 for a square
static ll central(const Terms &terms) {
    return terms.empty() ? -1 : terms.size() == 1 ? 0 : terms[terms.size() / 2 - (terms.size() % 2 == 0)];
}

static const string PERIOD_METHOD = "Goes through the period of the continued fraction with whole numbers only.";

// statistic(the period for each of these numbers)
static NativeSequence about_periods(int id, ll offset, const Numbers &numbers, PeriodOf period_for, Statistic statistic) {
    NativeSequence result{.id = id, .offset = offset, .largest = numbers.largest,
                          .compute = [=](const Num &n, Limits &limits) {
                              return statistic(period_for(numbers.one(n.small(), limits), limits));
                          },
                          .method = PERIOD_METHOD};
    if (numbers.list) {
        result.list = [=](ll n, Limits &limits) {
            vector<Num> terms;
            for (const ll number : numbers.list(offset, n, limits)) terms.push_back(statistic(period_for(number, limits)));
            return terms;
        };
    }
    return result;
}

static vector<NativeSequence> statistics() {
    const Numbers prime = primes(), squarefree = terms_of(5117, 0, 50000000000000), squarefree_later = terms_of(5117, 1, 50000000000000);
    vector<NativeSequence> all = {
        // Length of the period of sqrt(n), or 0 for a square: https://oeis.org/A003285
        about_periods(3285, 1, ALL, period, length),
        about_periods(97853, 1, ALL, period, [](const Terms &terms) { return max(length(terms), Num(1)); }),
        about_periods(67280, 1, ALL, period, [](const Terms &terms) { return length(terms) + 1; }),
        about_periods(13943, 1, NONSQUARES, period, length),
        about_periods(35015, 2, squarefree, period, length),
        about_periods(54269, 1, prime, period, length),
        about_periods(59853, 2, from_formula(10000000, [](ll n) { return n * n + 3; }), period, length),
        about_periods(59854, 3, from_formula(10000000, [](ll n) { return n * n + 5; }), period, length),
        // The discriminants of indefinite quadratic forms, 5, 8, 12, 13, 17, ...: nonsquares that are 0 or 1 mod 4
        about_periods(267857, 1, {LARGEST_ROOT / 3, [](ll n, Limits &) {
                                      ll d = 2 * n + 2, before = 0;  // n + 1 of them up to 2 n + 2 with squares, from 1 on
                                      while (d != before) before = d, d = (n + isqrt(d)) / 2 * 4 + (n + isqrt(d)) % 2;
                                      return d;
                                  }}, period, length),
        // Other things about the period of sqrt(n)
        about_periods(10340, 1, ALL, period, sum),
        about_periods(10341, 1, ALL, period, [](const Terms &terms) { return terms.empty() ? 0 : sum(terms) - terms.back(); }),
        about_periods(13944, 1, NONSQUARES, period, sum),
        about_periods(28832, 1, ALL, period, different),
        about_periods(28833, 1, ALL, period, [](const Terms &terms) { return length(terms) - different(terms); }),
        about_periods(96492, 1, ALL, period, [](const Terms &terms) { return max(different(terms), Num(1)); }),
        about_periods(160520, 1, NONSQUARES, period, different),
        about_periods(96495, 1, prime, period, different),
        about_periods(96493, 1, ALL, period, different_primes),
        about_periods(96496, 1, prime, period, different_primes),
        about_periods(99725, 1, NONSQUARES, period, ones),
        about_periods(31424, 1, NONSQUARES, period, least),
        about_periods(276689, 0, ALL, period, least),
        about_periods(308778, 0, ALL, period, [](const Terms &terms) -> Num { return central(terms); }),
        about_periods(77633, 1, from_formula(45, [](ll n) { return (1LL << n) - 1; }), period, common_multiple),
        // (1 + sqrt(n)) / 2
        about_periods(146326, 1, from_formula(LARGEST_ROOT / 4, [](ll n) { return n; }), half_period, length),
        about_periods(146478, 1, {500000000000, prime.one, prime.list}, half_period, length),
        about_periods(107356, 1, {10000000000000, squarefree_later.one, squarefree_later.list}, half_period, length),
        about_periods(8783, 1, from_formula(LARGEST_ROOT / 16, [](ll n) { return 4 * n + 1; }), half_period, length),
        // The nonsquares that are 1 mod 4: 4 k + 1 where k isn't j (j + 1)
        about_periods(77427, 1, from_formula(LARGEST_ROOT / 16, [](ll n) { return 4 * (n + isqrt(n - 1)) + 1; }), half_period, length),
        // phi / n = (n + sqrt(5 n^2)) / (2 n^2)
        about_periods(290013, 1, from_formula(1000000, [](ll n) { return n; }),
                      [](ll n, Limits &limits) { return period_of(n, 2 * n * n, 5 * n * n, limits); }, length),
    };
    // sqrt(m) n = sqrt(m n^2)
    for (const auto &[id, m] : vector<pair<int, ll>>{{64848, 2}, {64849, 3}, {64850, 5}, {64851, 6}, {64860, 7},
             {64862, 10}, {64863, 11}, {64864, 13}, {64887, 14}, {64897, 15}, {64912, 17}, {64913, 19}, {64925, 21}, {64926, 22}, {64927, 23}}) {
        const Numbers numbers{2000000, [m = m](ll n, Limits &) { return m * n * n; }};
        all.push_back(about_periods(id, 1, numbers, period, length));
    }
    return all;
}

// ---- only the largest term, which is 2 floor(sqrt(n)) ----

static const string LARGEST_TERM = "The largest term of the period of the continued fraction is the last one, twice the integer "
                                   "part of the root.";

// Squares have 0, or their root
static NativeSequence largest_terms(int id, ll offset, optional<ll> largest, function<BigInt(ll n, Limits &limits)> number, bool root_of_squares) {
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) -> Num {
                const BigInt value = number(n.small(), limits), root = big_root(value, 2, limits);
                return value == root * root ? root_of_squares ? root : BigInt(0) : root * 2;
            },
            .method = LARGEST_TERM};
}

static vector<NativeSequence> largest() {
    const ll most = 1000000;
    auto lcm_of_prime_powers = [](ll n, Limits &limits) {  // lcm(1, ..., x) for the n-th prime power x
        const ll x = compute_native(*find_native(961), n, limits).small();
        vector<ll> factors;
        for (const ll p : primes_up_to(x, limits)) {
            ll power = p;
            while (power <= x / p) power *= p;
            factors.push_back(power);
        }
        return product_of(factors, limits);
    };
    auto plus = [](ll base, ll added) {
        return [=](ll n, Limits &limits) { return big_pow(base, n, limits) + BigInt(added); };
    };
    auto itself = [](ll n, Limits &) { return BigInt(n); };
    return {
        largest_terms(77624, 1, most, plus(2, 1), false),
        largest_terms(77626, 1, most, plus(3, 1), false),
        largest_terms(77627, 1, most, plus(3, -1), false),
        largest_terms(77637, 1, 50000, lcm_of_prime_powers, false),
        // The entry begins at n = 2 with the repunit 1, and calls the term 2 there, twice its root
        {.id = 96487, .offset = 2, .largest = most,
         .compute = [](const Num &n, Limits &limits) -> Num { return big_root(big_pow(10, n.small() - 1, limits) / 9, 2, limits) * 2; },
         .method = LARGEST_TERM},
        largest_terms(218088, 2, 50000, [](ll n, Limits &limits) { return product_range(1, n, limits); }, false),
        largest_terms(96491, 1, ANY_64_BIT, itself, true),
        largest_terms(308720, 0, ANY_64_BIT, itself, false),
        largest_terms(96494, 1, primes().largest, [](ll n, Limits &limits) { return nth_prime(n, limits).to_big(); }, false),
    };
}

// ---- numbers whose period has a property ----

// All numbers from "first" on that belong
static NativeSequence numbers_with(int id, ll offset, ll largest, ll first, const function<bool(ll n, Limits &limits)> &belongs) {
    auto block = [=](Limits &limits) {
        return [=, &limits](ll low, ll high) {
            vector<char> marks;
            for (ll n = low; n < high; n++) marks.push_back(belongs(n, limits));
            return marks;
        };
    };
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) -> Num {
                return nth_by_sweep(n.small() - offset + 1, first, block(limits), limits);
            },
            .method = "Goes through the numbers in order. " + PERIOD_METHOD,
            .list = [=](ll n, Limits &limits) { return list_by_sweep(n - offset + 1, first, block(limits), limits); },
            .slow_alone = true};
}

// The numbers n where the least term of the period of sqrt(n) is k. Since a1 = floor(2 a0 / (n - a0^2)), or one less, it
// only tries those up to a0^2 + 2 a0 / k. The least term is at most a1.
static vector<Num> with_least_term(ll k, ll count, Limits &limits) {
    vector<Num> found;
    for (ll root = 1;; root++) {
        for (ll n = root * root + 1; n <= root * root + 2 * root / k; n++) {
            ll least = LLONG_MAX;
            each_term(n, limits, [&](ll a) { least = min(least, a); return least >= k; });
            if (least != k) continue;
            found.push_back(n);
            if ((ll)found.size() == count) return found;
        }
    }
}

// Is the sum of 1 / a over the terms a whole number? Only then is it worth to calculate it exactly.
static bool has_whole_sum_of_inverses(const Terms &terms) {
    double sum = 0;
    for (const ll a : terms) sum += 1.0 / (double)a;
    if (terms.empty() || fabs(sum - round(sum)) > 1e-6) return false;
    const Num common = common_multiple(terms);
    Num total = 0;
    for (const ll a : terms) total = total + common / a;
    return total % common == Num(0);
}

static vector<NativeSequence> searches() {
    vector<NativeSequence> all = {
        numbers_with(10335, 1, 100000, 2, [](ll n, Limits &limits) {
            const Terms terms = period(n, limits);
            return terms.size() % 2 == 0 && central(terms) == isqrt(n);
        }),
        numbers_with(380787, 1, 200000, 1, [](ll n, Limits &limits) {
            if (n % 2 == 0) return false;
            const Terms terms = period(n, limits);
            return terms.size() % 2 == 0 && !terms.empty() && central(terms) >= isqrt(n) - 1 && central(terms) <= isqrt(n);
        }),
        numbers_with(13657, 1, 500000, 2, [](ll n, Limits &limits) {  // more than one 1, but not two in a row
            ll count = 0, before = 0;
            bool in_a_row = false;
            each_term(n, limits, [&](ll a) {
                in_a_row = a == 1 && before == 1;
                count += a == 1;
                before = a;
                return !in_a_row;
            });
            return !in_a_row && count > 1;
        }),
        numbers_with(65098, 1, 3, 2, [](ll n, Limits &limits) { return has_whole_sum_of_inverses(period(n, limits)); }),
        numbers_with(65114, 1, 20000, 2, [](ll n, Limits &limits) {
            const Terms terms = period(n, limits);
            return !terms.empty() && is_square(sum(terms).small());
        }),
        numbers_with(77426, 1, 60000, 2, [](ll n, Limits &limits) { return half_period(n, limits).size() % 2 == 1; }),
        // For a squarefree n, x^2 - n y^2 = -4 has a solution exactly if the period of sqrt(n) is odd: then x^2 - n y^2 = -1
        // has one, and the third power of (x + y sqrt(n)) / 2 is always of the form u + v sqrt(n).
        numbers_with(87642, 3, 1000000, 2, [](ll n, Limits &limits) {
            return moebius(n, limits) != Num(0) && period_length(n, limits) % 2 == 0;
        }),
        numbers_with(345475, 1, 300000, 2, [](ll n, Limits &limits) {
            ll before = 0;
            each_term(n, limits, [&](ll a) { return a >= exchange(before, max(before, a)); });
            return before == 2 * isqrt(n);  // it got to the last term, and no term is as large before that
        }),
    };
    for (const auto &[id, k, largest] : vector<tuple<int, ll, ll>>{{31425, 1, 3000000}, {31434, 10, 10000}}) {
        ComputeAll list = [k = k](ll n, Limits &limits) { return with_least_term(k, n, limits); };
        all.push_back(from_list(id, 1, largest, list, "Goes through those numbers where the first term is large enough. " + PERIOD_METHOD));
        all.back().slow_alone = true;
    }
    return all;
}

// ---- records, and the first number for each value ----

// The values of f that are larger than all before (or not smaller), or where they are. f(1), f(2), ...
static vector<Num> records(ll count, bool strictly, bool values, const function<ll(ll n)> &f) {
    vector<Num> found;
    for (ll n = 1, best = -1; (ll)found.size() < count; n++) {
        const ll value = f(n);
        if (value < best + strictly) continue;
        best = value;
        found.push_back(values ? value : n);
    }
    return found;
}

// For each index from 0 on, the first of the candidates next(0), next(that), ... where index_of gives it. -1 means none.
static vector<Num> first_for_each(ll count, ll start, const function<ll(ll n)> &next, const function<ll(ll n)> &index_of) {
    vector<Num> found(count, 0);
    ll missing = count;
    for (ll n = start; missing > 0; n = next(n)) {
        const ll index = index_of(n);
        if (index < 0 || index >= count || !found[index].is_zero()) continue;
        found[index] = n;
        missing--;
    }
    return found;
}

static ll after(ll n) { return n + 1; }

static vector<NativeSequence> firsts() {
    auto listed = [](int id, ll offset, ll largest, const ComputeAll &list) {
        NativeSequence result = from_list(id, offset, largest, list, "Goes through the numbers in order until it has all. " + PERIOD_METHOD);
        result.slow_alone = true;
        return result;
    };
    auto length_record = [](Limits &limits) { return [&](ll n) { return period_length(n, limits); }; };
    auto sum_record = [](Limits &limits) { return [&](ll n) { return sum(period(n, limits)).small(); }; };
    // The first number from "start" on, in steps, whose period has a length of (index + 1) * times + added
    auto with_length = [=](int id, ll offset, ll largest, ll start, ll (*next)(ll n), ll times, ll added) {
        return listed(id, offset, largest, [=](ll n, Limits &limits) {
            return first_for_each(n - offset + 1, start, next, [&](ll k) {
                const ll length = period_length(k, limits) - added;
                return length > 0 && length % times == 0 ? length / times - 1 : -1;
            });
        });
    };
    auto with_half_length = [=](int id, ll largest, ll start, ll (*next)(ll n)) {
        return listed(id, 1, largest, [=](ll n, Limits &limits) {
            return first_for_each(n, start, next, [&](ll k) { return (ll)half_period(k, limits).size() - 1; });
        });
    };
    return {
        listed(31402, 1, 270, [=](ll n, Limits &limits) {  // squares have a sum of 0
            vector<Num> found = records(n + 1, true, false, sum_record(limits));
            return vector<Num>(found.begin() + 1, found.end());
        }),
        listed(31403, 1, 270, [=](ll n, Limits &limits) {
            vector<Num> found = records(n + 1, true, true, sum_record(limits));
            return vector<Num>(found.begin() + 1, found.end());
        }),
        listed(233423, 1, 235, [=](ll n, Limits &limits) { return records(n, false, false, length_record(limits)); }),
        with_length(62769, 0, 2000, 2, after, 2, -1),
        with_length(240072, 1, 2000, 2, after, 2, 0),
        with_length(59800, 1, 4000, 2, next_prime, 1, 0),
        with_half_length(146343, 2000, 2, after),
        with_half_length(146363, 3000, 2, next_prime),
        listed(65115, 2, 3000, [](ll n, Limits &limits) {
            return first_for_each(n - 1, 2, after, [&](ll k) { return sum(period(k, limits)).small() - 2; });
        }),
        listed(350545, 1, 300, [](ll n, Limits &limits) {
            map<ll, ll> index;
            for (const ll p : first_primes(n, limits)) index.emplace(p, (ll)index.size());
            return first_for_each(n, 2, after, [&](ll k) {
                const auto place = index.find(period_length(k, limits));
                return place == index.end() ? -1 : place->second;
            });
        }),
        listed(338785, 1, 4000, [](ll n, Limits &limits) {  // the index of the prime
            vector<Num> found(n, 0);
            for (ll p = 2, index = 1, missing = n; missing > 0; p = next_prime(p), index++) {
                const ll length = period_length(p, limits);
                if (length > n || !found[length - 1].is_zero()) continue;
                found[length - 1] = index;
                missing--;
            }
            return found;
        }),
        listed(146364, 1, 3000, [](ll n, Limits &limits) {  // primes with a length that no smaller one has
            vector<Num> found;
            set<size_t> lengths;
            for (ll p = 2; (ll)found.size() < n; p = next_prime(p))
                if (lengths.insert(half_period(p, limits).size()).second) found.push_back(p);
            return found;
        }),
        listed(338284, 1, 2000, [](ll n, Limits &limits) {  // a2 is n. If the period has only one term, that is a2 too.
            return first_for_each(n, 2, after, [&](ll k) {
                ll second = 0, count = 0;
                each_term(k, limits, [&](ll a) { second = a; return ++count < 2; });
                return second - 1;
            });
        }),
        listed(206582, 0, 200, [](ll n, Limits &limits) {
            return first_for_each(n + 1, 2, after, [&](ll k) {
                const Terms terms = period(k, limits);
                return terms.empty() ? -1 : (ll)count(terms.begin(), terms.end(), 2);
            });
        }),
        listed(206583, 0, 150, [](ll n, Limits &limits) {
            return first_for_each(n + 1, 2, after, [&](ll k) {
                const Terms terms = period(k, limits);
                return terms.empty() ? -1 : (ll)count(terms.begin(), terms.end(), 3);
            });
        }),
        listed(206584, 0, 100, [](ll n, Limits &limits) {
            return first_for_each(n + 1, 2, after, [&](ll k) {
                const Terms terms = period(k, limits);
                return terms.empty() ? -1 : (ll)count(terms.begin(), terms.end(), 4);
            });
        }),
        listed(206580, 1, 120, [](ll n, Limits &limits) {
            return records(n, true, true, [&](ll k) { return is_square(k) ? -1 : ones(period(k, limits)).small(); });
        }),
        listed(338629, 1, 1000000, [](ll n, Limits &limits) {  // how many smaller numbers have a period of the same length
            vector<Num> found;
            map<ll, ll> seen;
            for (ll k = 1; k <= n; k++) found.push_back(seen[period_length(k, limits)]++);
            return found;
        }),
    };
}

// ---- periods with given terms ----

// The least n where the period of sqrt(n) is a palindrome and then 2 a0. If the matrices {{w, 1}, {1, 0}} for its terms w
// have the product {{A, B}, {B, D}}, then y = a0 + sqrt(n) = 2 a0 + 1 / [w1; ..., wk, y] gives n = a0^2 + (2 a0 B + D) / A.
// So A has to divide 2 a0 B + D, and the least such a0 is the answer. Nothing if that is impossible.
static optional<BigInt> least_with_period(const Terms &palindrome, Limits &limits) {
    BigInt a = 1, b = 0, c = 0, d = 1;
    for (const ll w : palindrome) {
        limits.tick((ll)a.a.size());
        tie(a, b, c, d) = make_tuple(a * w + b, BigInt(a), c * w + d, BigInt(c));
    }
    if (!a.is_odd() && d.is_odd()) return nullopt;
    // a0 is -d / (2 b) mod a, or -(d / 2) / b mod a / 2 if both are even. The determinant a d - b^2 is 1 or -1, so 1 / b is
    // -b or b.
    const BigInt modulus = a.is_odd() ? a : a / 2, half = a.is_odd() ? big_mul(d, (a + BigInt(1)) / 2, limits) : d / 2;
    BigInt root = big_mul(half % modulus, b, limits) % modulus;
    if (palindrome.size() % 2) root = modulus - root;
    root = root % modulus;
    if (root.is_zero()) root = modulus;
    // 2 a0 is larger than the other terms. If not, the period is shorter.
    while (!palindrome.empty() && root * 2 <= BigInt(ranges::max(palindrome))) root += modulus;
    return big_mul(root, root, limits) + (big_mul(root * 2, b, limits) + d) / a;
}

// The least n for which sqrt(n) has these ones at the start of its period, and belongs(n) is true. For x = floor(sqrt(n)),
// sqrt(n) - x has to be between two ratios of Fibonacci numbers.
static ll least_with_ones(ll ones, Limits &limits, const function<bool(ll n)> &belongs) {
    double first = 0, second = 1;  // [0; 1, ..., 1] with one more each time
    for (ll i = 0; i < ones; i++) first = exchange(second, 1 / (1 + second));
    const double low = min(first, second), high = max(first, second);
    for (ll x = 1;; x++) {
        const ll from = max((ll)(2 * (double)x * low + low * low) - 1, 1LL), to = min((ll)(2 * (double)x * high + high * high) + 1, 2 * x);
        for (ll n = x * x + from; n <= x * x + to; n++) {
            ll found = 0;
            each_term(n, limits, [&](ll a) { return a == 1 && ++found < ones; });
            if (found >= ones && belongs(n)) return n;
        }
    }
}

static Terms up_and_down(ll n) {  // 1, 2, ..., n, ..., 2, 1
    Terms terms;
    for (ll i = 1 - n; i < n; i++) terms.push_back(n - abs(i));
    return terms;
}

static vector<NativeSequence> with_given_terms() {
    const string method = "Finds the least root that gives a period with these terms, from a linear congruence.";
    return {
        // n ones and then another number, or 0 if there is none: https://oeis.org/A071296
        {.id = 71296, .offset = 1, .largest = 100000,
         .compute = [](const Num &n, Limits &limits) -> Num {
             const optional<BigInt> found = least_with_period(Terms(n.small(), 1), limits);
             return found ? *found : BigInt(0);
         },
         .method = method},
        {.id = 351139, .offset = 1, .largest = 5000,
         .compute = [](const Num &n, Limits &limits) -> Num { return least_with_period(up_and_down(n.small()), limits).value(); },
         .method = method},
        {.id = 309666, .offset = 1, .largest = 35,  // the denominators are Fibonacci numbers as long as the terms are ones
         .compute = [](const Num &n, Limits &limits) -> Num {
             return least_with_ones(n.small() - 1, limits, [](ll) { return true; });
         },
         .method = "Tries those numbers whose roots are close enough to a ratio of Fibonacci numbers."},
        {.id = 307453, .offset = 0, .largest = 32,
         .compute = [](const Num &n, Limits &limits) -> Num {
             return least_with_ones(n.small(), limits, [&](ll p) {
                 ll ones = 0;
                 each_term(p, limits, [&](ll a) { return a == 1 && ++ones; });
                 return ones == n.small() && is_prime(p);
             });
         },
         .method = "Tries those numbers whose roots are close enough to a ratio of Fibonacci numbers."},
    };
}

// ---- lists of terms, and other sequences ----

static vector<Num> cut(vector<Num> terms, ll count) {
    terms.resize(min((ll)terms.size(), count));
    return terms;
}

// The continued fractions of sqrt(1), sqrt(2), ... one after the other
static vector<Num> table(ll count, bool with_first, Limits &limits) {
    vector<Num> all;
    for (ll n = 1; (ll)all.size() < count; n++) {
        if (with_first) all.push_back(isqrt(n));
        each_term(n, limits, [&](ll a) { all.push_back(a); return true; });
    }
    return cut(std::move(all), count);
}

// Row n has the numbers with a period of length n in order, for n = 0, 1, 2, .... This reads it by antidiagonals.
static vector<Num> by_length(ll count, bool from_the_top, Limits &limits) {
    ll rows = 1;
    while (rows * (rows + 1) / 2 < count) rows++;
    vector<vector<ll>> found(rows);
    ll missing = rows * (rows + 1) / 2;
    for (ll n = 1; missing > 0; n++) {
        const ll row = period_length(n, limits);
        if (row >= rows || (ll)found[row].size() >= rows - row) continue;
        found[row].push_back(n);
        missing--;
    }
    vector<Num> all;
    for (ll diagonal = 0; diagonal < rows; diagonal++)
        for (ll i = 0; i <= diagonal; i++) {
            const ll row = from_the_top ? i : diagonal - i;
            all.push_back(found[row][diagonal - row]);
        }
    return cut(std::move(all), count);
}

// Each is the least number that isn't there yet and has no term in common with the period of the one before
static vector<Num> without_common_terms(ll count, bool with_squares, Limits &limits) {
    vector<Num> found;
    vector<set<ll>> terms = {{}};  // of 0, 1, 2, ...
    vector<char> used = {1};
    set<ll> before;
    for (ll first = 1; (ll)found.size() < count;) {
        for (ll n = first;; n++) {
            if (n == (ll)used.size()) {
                const Terms next = period(n, limits);
                terms.emplace_back(next.begin(), next.end());
                used.push_back(!with_squares && next.empty());
            }
            limits.tick();
            if (used[n] || ranges::any_of(terms[n], [&](ll a) { return before.contains(a); })) continue;
            found.push_back(n);
            used[n] = 1;
            before = terms[n];
            break;
        }
        while (first < (ll)used.size() && used[first]) first++;
    }
    return found;
}

// The least m where a convergent of sqrt(m) has the denominator n
static Num least_with_denominator(ll n, bool intermediate, Limits &limits) {
    if (n == 1) return 1;
    for (ll m = 2;; m++) {
        const Terms terms = period(m, limits);
        ll before = 0, now = 1;
        for (size_t i = 0; now < n && !terms.empty(); i++) {
            const ll a = terms[i % terms.size()];
            limits.tick();
            if (intermediate && before < n && (n - before) % now == 0 && (n - before) / now <= a) return m;
            before = exchange(now, a * now + before);
        }
        if (now == n && !terms.empty()) return m;
    }
}

static ll squarefree_part(ll n, Limits &limits) {
    ll part = 1;
    for (const auto &[p, e] : factorize(n, limits))
        if (e % 2) part *= p;
    return part;
}

static ll discriminant(ll n, Limits &limits) {  // of the field of sqrt(n)
    const ll part = squarefree_part(n, limits);
    return part % 4 == 1 ? part : 4 * part;
}

static vector<NativeSequence> others() {
    const string method = PERIOD_METHOD, field = "Such a number solves a quadratic equation, and the discriminant of that is factored.";
    // How many k between n^2 and (n+1)^2 have a period of odd length?
    auto odd_lengths = [](ll n, Limits &limits) {
        ll count = 0;
        for (ll k = n * n + 1; k < (n + 1) * (n + 1); k++) count += period_length(k, limits) % 2;
        return count;
    };
    return {
        from_list(240071, 1, 5000000, [](ll n, Limits &limits) { return table(n, true, limits); }, method),
        from_list(121339, 2, 5000000, [](ll n, Limits &limits) { return table(n - 1, false, limits); }, method),
        from_list(91449, 0, 20000, [](ll n, Limits &limits) { return by_length(n + 1, false, limits); }, method),
        from_list(91450, 1, 20000, [](ll n, Limits &limits) { return by_length(n, true, limits); }, method),
        from_list(349637, 1, 5000, [](ll n, Limits &limits) { return without_common_terms(n, false, limits); }, method),
        from_list(351652, 1, 5000, [](ll n, Limits &limits) { return without_common_terms(n, true, limits); }, method),
        // a1 for prime(n), from its definition as floor(1 / (sqrt(p) - a0)) = floor((sqrt(p) + a0) / (p - a0^2))
        {.id = 67614, .offset = 1, .largest = primes().largest,
         .compute = [](const Num &n, Limits &limits) -> Num {
             const ll p = nth_prime(n, limits).small(), first = isqrt(p);
             return 2 * first / (p - first * first);
         },
         .method = "floor((sqrt(p) + a0) / (p - a0^2)) for the n-th prime p and a0 = floor(sqrt(p))."},
        // The primes m^2 + 1 have a period of only one term, 2 m
        {.id = 59793, .offset = 0, .largest = 1000000,
         .compute = [](const Num &n, Limits &limits) -> Num {
             return 2 * nth_by_sweep(n.small() + 1, 1, [&](ll low, ll high) {
                 vector<char> marks;
                 for (ll m = low; m < high; m++) limits.tick(20), marks.push_back(is_prime(m * m + 1));
                 return marks;
             }, limits);
         },
         .method = "Twice the root of the n-th square that is one less than a prime.", .slow_alone = true},
        // The numbers with a period of two terms, a1 and 2 a0: a0^2 + 2 a0 / a1 for a1 > 1 or a1 = 1 that divides 2 a0
        from_list(308780, 1, 700000, [](ll n, Limits &limits) {
            vector<Num> found;
            for (ll root = 1; (ll)found.size() < n; root++)
                for (ll a = 2 * root - 1; a >= 1; a--) {
                    limits.tick();
                    if (2 * root % a == 0) found.push_back(a);
                }
            return cut(std::move(found), n);
        }, "These are a0^2 + 2 a0 / a for each a below 2 a0 that divides 2 a0."),
        // 2 x for the least solution of x^2 - n y^2 = 1 or -1, from the last convergent before the period ends
        {.id = 341862, .offset = 0, .largest = 1000000000000,
         .compute = [](const Num &n, Limits &limits) -> Num {
             if (is_square(n.small())) return 0;
             BigInt before = 1, now = isqrt(n.small());
             Terms terms = period(n.small(), limits);
             terms.pop_back();
             for (const ll a : terms) {
                 limits.tick((ll)now.a.size());
                 before = exchange(now, now * a + before);
             }
             return now * 2;
         },
         .method = "Twice the numerator of the convergent before the end of the period."},
        // The first convergent a / b with |a^2 - d b^2| = 1 or 4, for the squarefree d. That is q in the algorithm.
        about_periods(361381, 5, terms_of(5117, 0, 50000000000000), [](ll n, Limits &limits) {
            const ll first = isqrt(n);
            ll p = first, before = 1, q = n - p * p;
            Terms steps = {1};
            for (; q != 1 && q != 4; steps[0]++) {
                limits.tick();
                const ll a = (first + p) / q, next = a * q - p;
                before = exchange(q, before + a * (p - next));
                p = next;
            }
            return steps;
        }, [](const Terms &terms) -> Num { return terms[0]; }),
        // 2^a1 3^a2 5^a3 ...
        {.id = 59903, .offset = 1, .largest = 1000000,
         .compute = [](const Num &n, Limits &limits) -> Num {
             const Terms terms = period(n.small(), limits);
             const vector<ll> primes = first_primes((ll)terms.size(), limits);
             BigInt result = 1;
             for (size_t i = 0; i < terms.size(); i++) result = big_mul(result, big_pow(primes[i], terms[i], limits), limits);
             return result;
         },
         .method = method},
        // Bit i of the k-th term (from 0) becomes bit 2^k (2 i + 1) - 1: a1 has every second place, a2 every second of the rest
        {.id = 59904, .offset = 1, .largest = 100,
         .compute = [](const Num &n, Limits &limits) -> Num {
             const Terms terms = period(n.small(), limits);
             BigInt result = 0;
             for (size_t k = 0; k < terms.size(); k++)
                 for (int i = 0; terms[k] >> i; i++)
                     if (terms[k] >> i & 1) result += big_pow(2, (1LL << k) * (2 * i + 1) - 1, limits);
             return result;
         },
         .method = method},
        {.id = 401843, .offset = 1, .largest = 3000,
         .compute = [=](const Num &n, Limits &limits) -> Num { return odd_lengths(n.small(), limits); }, .method = method},
        {.id = 401844, .offset = 1, .largest = 3000,
         .compute = [=](const Num &n, Limits &limits) -> Num { return 2 * n.small() - odd_lengths(n.small(), limits); }, .method = method},
        {.id = 338307, .offset = 1, .largest = 5000,
         .compute = [](const Num &n, Limits &limits) { return least_with_denominator(n.small(), false, limits); }, .method = method},
        {.id = 338319, .offset = 1, .largest = 5000,
         .compute = [](const Num &n, Limits &limits) { return least_with_denominator(n.small(), true, limits); }, .method = method},
        // x = [n; n, n, ...] solves x^2 = n x + 1, so it has sqrt(n^2 + 4). x = [1; n, 1, n, ...] solves n x^2 = n x + 1, so it
        // has sqrt(n^2 + 4 n), and [j; k, j, k, ...] has sqrt(j k (j k + 4)).
        {.id = 13946, .offset = 1, .largest = 2000000000,
         .compute = [](const Num &n, Limits &limits) -> Num { return squarefree_part(n.small() * n.small() + 4, limits); }, .method = field},
        {.id = 49457, .offset = 1, .largest = 2000000000,
         .compute = [](const Num &n, Limits &limits) -> Num { return squarefree_part(n.small() * (n.small() + 4), limits); }, .method = field},
        {.id = 259912, .offset = 1, .largest = 1000000000,
         .compute = [](const Num &n, Limits &limits) -> Num { return discriminant(n.small() * n.small() + 4, limits); }, .method = field},
        {.id = 259913, .offset = 1, .largest = 1000000000,
         .compute = [](const Num &n, Limits &limits) -> Num { return discriminant(n.small() * (n.small() + 4), limits); }, .method = field},
        {.id = 259911, .offset = 1, .largest = 1000000000,  // T(k, j) with [j; k+1-j, ...]
         .compute = [](const Num &n, Limits &limits) -> Num {
             const ll row = (isqrt(8 * n.small() - 7) + 1) / 2, j = n.small() - row * (row - 1) / 2, product = j * (row + 1 - j);
             return discriminant(product * (product + 4), limits);
         },
         .method = field},
    };
}

vector<NativeSequence> square_roots() {
    vector<NativeSequence> all;
    for (auto part : {statistics, largest, searches, firsts, with_given_terms, others})
        for (NativeSequence &sequence : part()) all.push_back(std::move(sequence));
    return all;
}
