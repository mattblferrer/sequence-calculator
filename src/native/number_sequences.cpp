// The family NS, numbers with a property: the sequences that need an algorithm of their own. Most others are a line of text
// for the search in number_table.cpp. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <cmath>

#include "native/prime_sieve.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// ---- digits ----

// F(n) mod m, by doubling: F(2n) = F(n) (2 F(n+1) - F(n)) and F(2n+1) = F(n)^2 + F(n+1)^2
ll fibonacci_mod(ll n, ll m) {
    const auto product = [m](ll a, ll b) { return (ll)((i128)a * b % m); };
    ll a = 0, b = 1 % m;
    for (int i = n ? 63 - __builtin_clzll((ull)n) : -1; i >= 0; i--) {
        const ll twice = product(a, (ll)((2 * (i128)b - a + m) % m)), odd = (ll)(((i128)product(a, a) + product(b, b)) % m);
        a = twice, b = odd;
        if (n >> i & 1) {
            const ll next = (ll)(((i128)a + b) % m);
            a = b, b = next;
        }
    }
    return a;
}

// A000350, the m where F(m) ends with m: https://oeis.org/A000350
// For m with d digits, F(m) = m mod 10^d. F has the period 60, 300 or 15 * 10^(d-1) mod 10^d (Wall, 1960), so this only
// depends on m mod 60, 300 or 3 * 10^d. The residues for d digits are among those that go on from the ones for d - 1.
vector<Num> fibonacci_ends_with(ll n, Limits &limits) {
    vector<Num> found{0};
    vector<ll> residues{0};
    ll period = 1, ten = 1;
    while ((ll)found.size() < n) {
        const ll next_period = ten == 1 ? 60 : 30 * ten;
        const ll before = ten;
        ten *= 10;
        if (ten > 1000000000000000000 / 3) throw EvalError(Failure::TooLarge, "the numbers got too large");
        vector<ll> next;
        for (ll residue : residues)
            for (ll m = residue; m < next_period; m += period) {
                limits.tick(1500);
                if (fibonacci_mod(m, ten) == m % ten) next.push_back(m);
            }
        sort(next.begin(), next.end());
        for (ll m : next)
            if (m >= before && m < ten) found.push_back(m);
        residues = std::move(next), period = next_period;
    }
    found.resize((size_t)n);
    return found;
}

// A001102, the k where k divided by the sum of its digits is a square: https://oeis.org/A001102
// So k = s m^2, where s is the sum of the digits.
vector<Num> square_times_digit_sum(ll n, Limits &limits) {
    for (ll bound = 10000, digits = 4;; bound *= 10, digits++) {
        vector<ll> found;
        for (ll s = 1; s <= 9 * digits; s++) {
            const ll most = isqrt(bound / s);
            limits.tick(20 * most);
            for (ll m = 1; m <= most; m++) {
                ll sum = 0;
                for (ll rest = s * m * m; rest; rest /= 10) sum += rest % 10;
                if (sum == s) found.push_back(s * m * m);
            }
        }
        if ((ll)found.size() < n) continue;
        sort(found.begin(), found.end());
        return {found.begin(), found.begin() + (ptrdiff_t)n};
    }
}

// A001232, the k > 0 where 9k is k written backward: https://oeis.org/A001232
// These are 99 times the palindromes that only have the digits 1 and 0, in runs of at least two (Wilson, in the entry).
vector<Num> reversed_nine_times(ll n, Limits &limits) {
    vector<Num> found;
    for (int width = 2;; width++) {
        const int half = (width + 1) / 2;
        string digits((size_t)width, '1');
        // run: how long the last run of equal digits is so far
        const auto extend = [&](const auto &self, int at, int run) -> void {
            if ((ll)found.size() == n) return;
            if (at == half) {
                if (width % 2 && run == 1 && width > 1) return;  // the run in the middle has 2 * run - 1 digits
                limits.tick(100);
                for (int i = 0; i < half; i++) digits[(size_t)(width - 1 - i)] = digits[(size_t)i];
                found.push_back(Num(digits) * Num(99));
                return;
            }
            const char last = digits[(size_t)at - 1];
            for (char digit : {'0', '1'}) {
                if (digit != last && run == 1) continue;
                digits[(size_t)at] = digit;
                self(self, at + 1, digit == last ? run + 1 : 1);
            }
        };
        digits[0] = '1';
        extend(extend, 1, 1);
        if ((ll)found.size() == n) return found;
    }
}

// A000696, the k where every integer is s - 2k t for exactly one pair s, t of sums of different powers of 4, also 0:
// https://oeis.org/A000696, after de Bruijn, Some direct decompositions of the set of integers, Math. Comp. 18 (1964). The
// entry has s - k t instead, but then 0 has two pairs for k = 1, which is a term.
// Then the numbers 0, 1, -2k and 1 - 2k have all four residues mod 4, so k is odd. The last digits of s and t in base 4 give
// one of them, d, which leaves (x - d) / 4 in place of x. That has to end at 0. In the end, x is from -1/3 to 2k/3, so it is
// enough to follow these numbers.
bool is_good(ll k, vector<ll> &seen, Limits &limits) {
    const ll most = 2 * k / 3;
    seen.resize(max(seen.size(), (size_t)most + 1), 0);
    for (ll start = 1; start <= most; start++) {
        // "seen" has 2k + 1 for what leads to 0, with this k
        if (seen[(size_t)start] == 2 * k + 1) continue;
        vector<ll> path;
        ll x = start;
        while (x != 0 && seen[(size_t)x] < 2 * k) {
            seen[(size_t)x] = 2 * k;
            path.push_back(x);
            const ll digit = x % 4 < 2 ? x % 4 : (x + 2 * k) % 4 == 0 ? -2 * k : 1 - 2 * k;
            x = (x - digit) / 4;
        }
        limits.tick(5 + 10 * (ll)path.size());
        if (x != 0 && seen[(size_t)x] == 2 * k) return false;  // a cycle
        for (ll y : path) seen[(size_t)y] = 2 * k + 1;
    }
    return true;
}

vector<Num> good_pairs(ll n, Limits &limits) {
    vector<Num> found;
    vector<ll> seen;
    for (ll k = 1; (ll)found.size() < n; k += 2)
        if (is_good(k, seen, limits)) found.push_back(k);
    return found;
}

// ---- factorials ----

// The smallest m where p^e divides m!, which is a multiple of p. The exponent of p in m! is m/p + m/p^2 + ... (Legendre)
ll kempner_of_power(ll p, int e) {
    ll m = 0;
    for (int left = e; left > 0;) {
        m += p;
        for (ll rest = m; rest % p == 0; rest /= p) left--;
    }
    return m;
}

// A002034, the smallest m where n divides m!: https://oeis.org/A002034
Num kempner(const Num &n, Limits &limits) {
    ll most = 1;
    for (auto [p, e] : factorize(n.small(), limits)) most = max(most, kempner_of_power(p, e));
    return most;
}

// ---- primes and quadratic forms ----

// The first n primes that fit, and what "value" gives for each
template <class Fits, class Value>
vector<Num> for_primes(ll n, Limits &limits, Fits fits, Value value) {
    vector<Num> found;
    if (n > 0) PrimeSieve(0, limits).visit([&](ll p) {
        if (fits(p)) limits.tick(1000), found.push_back(value(p));
        return (ll)found.size() < n;
    });
    return found;
}

// p = x^2 + d y^2, with x and y above 0 or x = 0
template <ll d, bool wants_x, bool fits(ll p)>
vector<Num> in_form(ll n, Limits &limits) {
    return for_primes(n, limits, fits, [](ll p) -> Num {
        auto [x, y] = p == 2 ? pair(d == 2 ? 0LL : 1LL, 1LL) : p == 7 && d == 7 ? pair(0LL, 1LL) : cornacchia(d, p);
        if (d == 1 && x > y) swap(x, y);
        return wants_x ? x : y;
    });
}

bool is_sum_of_two_squares(ll p) { return p == 2 || p % 4 == 1; }
bool is_square_plus_2_squares(ll p) { return p == 2 || p % 8 == 1 || p % 8 == 3; }
bool is_square_plus_7_squares(ll p) { return p == 7 || (p > 2 && (p % 7 == 1 || p % 7 == 2 || p % 7 == 4)); }
bool is_square_minus_5_squares(ll p) { return p % 5 == 0 || p % 5 == 1 || p % 5 == 4; }

// The x and y > 0 with p = x^2 - 5 y^2, for the smallest y
template <bool wants_x>
vector<Num> minus_5_squares(ll n, Limits &limits) {
    return for_primes(n, limits, is_square_minus_5_squares, [&](ll p) -> Num {
        for (ll y = 1;; y++) {
            const ll square = p + 5 * y * y, x = isqrt(square);
            if (x * x == square) return limits.tick(2 * y), wants_x ? x : y;
        }
    });
}

// A002143, the class number h(-p) for the n-th prime p = 3 mod 4: https://oeis.org/A002143
// It counts all reduced forms a x^2 + b xy + c y^2 with p = 4ac - b^2 up to a bound, as in class_number. b is odd.
vector<Num> class_numbers_of_primes(ll n, Limits &limits) {
    vector<ll> primes;
    if (n > 0) PrimeSieve(0, limits).visit([&](ll p) {
        if (p % 4 == 3) primes.push_back(p);
        return (ll)primes.size() < n;
    });
    const ll bound = primes.empty() ? 0 : primes.back();
    vector<int> count((size_t)bound + 1);
    for (ll a = 1; 3 * a * a <= bound; a++)
        for (ll b = 1; b <= a; b += 2) {
            ll d = 4 * a * a - b * b;
            if (d <= bound) count[(size_t)d]++;  // a = c
            limits.tick(10 + max(0LL, bound - d) / a);
            for (d += 4 * a; d <= bound; d += 4 * a) count[(size_t)d] += a == b ? 1 : 2;
        }
    vector<Num> found;
    for (ll p : primes) found.push_back(count[(size_t)p]);
    return found;
}

Num class_number_of_prime(const Num &n, Limits &limits) {
    ll last = 0, count = 0;
    PrimeSieve(0, limits).visit([&](ll p) { return last = p, (count += p % 4 == 3) < n.small(); });
    return class_number(last, limits);
}

// A002263, the k where 25 * 4^k + 1 is prime: https://oeis.org/A002263
// It takes out multiples of small primes, and tests the others with the primes 2 and 5 of 25 * 4^k, which gives a proof.
vector<Num> proth_exponents(ll n, Limits &limits) {
    constexpr ll STEP = 500, LARGEST_PRIME = 200000;
    const vector<ll> primes = primes_between(3, LARGEST_PRIME, limits);
    vector<ll> value;  // 25 * 4^k mod each prime
    for (ll p : primes) value.push_back(25 % p);
    vector<Num> found;
    for (ll first = 1;; first += STEP) {
        vector<char> has_factor((size_t)STEP);
        limits.tick(3 * STEP * (ll)primes.size());
        for (size_t i = 0; i < primes.size(); i++)
            for (ll j = 0; j < STEP; j++) {
                value[i] = 4 * value[i] % primes[i];
                // 25 * 4^k + 1 itself can only be one of these primes for k < 7
                if (value[i] == primes[i] - 1 && first + j >= 7) has_factor[(size_t)j] = 1;
            }
        for (ll j = 0; j < STEP; j++) {
            if (has_factor[(size_t)j]) continue;
            const ll k = first + j;
            if (is_prime_with_factors(Num(BigInt(25) * big_pow(4, k, limits) + BigInt(1)), {2, 5}, limits)) found.push_back(k);
            if ((ll)found.size() == n) return found;
        }
    }
}

// ---- tetrahedral numbers ----

// A002311, the k where the k-th tetrahedral number k(k+1)(k+2)/6 is the sum of two others: https://oeis.org/A002311
// With x = k + 1, it is (x^3 - x) / 6. So x^3 - x = y^3 - y + z^3 - z with y >= z > 1. Then d = x - y divides z^3 - z, and
// (z^3 - z) / d = 3y^2 + 3yd + d^2 - 1. Because y >= z, d is at most z/3. This goes through all z and d.
vector<Num> sums_of_tetrahedral_numbers(ll n, Limits &limits) {
    for (ll bound = 1000;; bound *= 2) {  // for x
        vector<int> least_prime((size_t)bound + 2);
        for (ll p = 2; p <= bound + 1; p++)
            if (!least_prime[(size_t)p])
                for (ll m = p; m <= bound + 1; m += p)
                    if (!least_prime[(size_t)m]) least_prime[(size_t)m] = (int)p;
        limits.tick(5 * bound);
        vector<ll> found;
        for (ll z = 2; 2 * (i128)z * z * z <= (i128)bound * bound * bound; z++) {
            vector<ll> primes;
            for (ll rest : {z - 1, z, z + 1})
                for (; rest > 1; rest /= least_prime[(size_t)rest]) primes.push_back(least_prime[(size_t)rest]);
            sort(primes.begin(), primes.end());
            vector<ll> divisors{1};
            for (size_t i = 0, new_ones = 0; i < primes.size(); i++) {  // a prime that repeats only goes to the new ones
                const size_t from = i && primes[i] == primes[i - 1] ? new_ones : 0, size = divisors.size();
                for (size_t j = from; j < size; j++)
                    if (divisors[j] * primes[i] <= z / 3) divisors.push_back(divisors[j] * primes[i]);
                new_ones = size;
            }
            limits.tick(100 + 10 * (ll)divisors.size());
            const ll all = (z - 1) * z * (z + 1);
            for (ll d : divisors) {
                const ll quotient = all / d;
                if (quotient > 3 * bound * bound) continue;  // y would be too large
                const ll square = 12 * quotient - 3 * d * d + 12, root = isqrt(square);
                if (root * root != square || (root - 3 * d) % 6) continue;
                const ll y = (root - 3 * d) / 6, x = y + d;
                if (y >= z && x <= bound) found.push_back(x - 1);
            }
        }
        sort(found.begin(), found.end());
        found.erase(unique(found.begin(), found.end()), found.end());
        if ((ll)found.size() >= n) return {found.begin(), found.begin() + (ptrdiff_t)n};
    }
}

}  // namespace

vector<NativeSequence> number_sequences() {
    const auto by_form = [](const string &form) { return "Solves p = " + form + " for each prime p with Cornacchia's algorithm."; };
    const string tries_y = "Tries y = 1, 2, 3, ... for each prime p, until p + 5y^2 is a square.";
    return {
        listed(350, 1, 3000, fibonacci_ends_with, "Finds the m with F(m) = m mod 10^d from those mod 10^(d-1), for d = 1, 2, 3, ..."),
        listed(696, 1, 700, good_pairs, "Takes digits in base 4 from the end of each number up to 2k/3, until 0 is left or a number comes again."),
        listed(1102, 1, 300000, square_times_digit_sum, "Tests s m^2 for each m and each possible sum s of the digits."),
        listed(1232, 1, 1000000, reversed_nine_times,
               "Multiplies the palindromes that only have the digits 1 and 0, in runs of at least two, by 99."),
        {2034, 1, ANY_64_BIT, kempner, "Factors n, and takes the largest m where p^e divides m!, over its prime powers p^e."},
        {.id = 2143, .offset = 1, .largest = 300000, .compute = class_number_of_prime,
         .method = "Counts the reduced quadratic forms with the discriminant -p.", .list = class_numbers_of_primes},
        listed(2263, 1, 25, proth_exponents,
               "Takes out multiples of small primes, and tests the other 25 * 4^k + 1 with the primes that divide 25 * 4^k (Lucas)."),
        listed(2311, 1, 470, sums_of_tetrahedral_numbers, "Solves a quadratic equation for each number z and each divisor of z^3 - z."),
        // A002331, A002332, A002333 and A002344: https://oeis.org/A002331 and so on
        listed(2331, 1, 1000000, in_form<1, true, is_sum_of_two_squares>, by_form("x^2 + y^2")),
        listed(2332, 1, 1000000, in_form<2, true, is_square_plus_2_squares>, by_form("x^2 + 2y^2")),
        listed(2333, 1, 1000000, in_form<2, false, is_square_plus_2_squares>, by_form("x^2 + 2y^2")),
        // A002340 and A002341: https://oeis.org/A002340, https://oeis.org/A002341
        listed(2340, 1, 1000000, minus_5_squares<true>, tries_y),
        listed(2341, 1, 1000000, minus_5_squares<false>, tries_y),
        listed(2344, 1, 1000000, in_form<7, true, is_square_plus_7_squares>, by_form("x^2 + 7y^2")),
    };
}
