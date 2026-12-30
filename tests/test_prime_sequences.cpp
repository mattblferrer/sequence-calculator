// The sequences of prime_sequences.cpp, against direct calculations from their definitions, further than the OEIS entries
// go, or against a second method. The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_prime_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <cmath>
#include <numbers>
#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

vector<Num> list_of(int id, ll last) { return find_native(id)->list(last, no_limits); }

// the terms of a list with values in [low, high]
vector<Num> between(const vector<Num> &terms, const Num &low, const Num &high) {
    vector<Num> found;
    for (const Num &term : terms)
        if (term >= low && term <= high) found.push_back(term);
    return found;
}

void check_same(const vector<Num> &actual, const vector<Num> &expected) {
    CHECK(expected.size() > 1);
    CHECK_EQUAL(actual.size(), expected.size());
    for (size_t i = 0; i < min(actual.size(), expected.size()); i++) CHECK_EQUAL(actual[i].to_string(), expected[i].to_string());
}

// For a sequence without a list: all numbers up to the first bound that belong to it, and every 97th up to the second
void check_members(int id, ll bound, ll second_bound, const function<bool(ll n)> &belongs) {
    ll n = 0;
    for (ll x = 1; x <= second_bound; x++)
        if (belongs(x) && (++n, x <= bound || n % 97 == 0)) CHECK_EQUAL(term(id, n).to_string(), to_string(x));
}

// Is n > 1 a power of a prime?
bool is_prime_power(ll n) {
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) {
            while (n % d == 0) n /= d;
            return n == 1;
        }
    return true;
}

void test_primes_and_others() {
    check_members(430, 5000, 100000, [](ll n) { return prime(n) || (isqrt(n) * isqrt(n) == n && prime(isqrt(n))); });
    check_members(1751, 5000, 70000, [](ll n) { return prime(n) || (n % 2 == 0 && prime(n / 2)); });
    // from pi(10^9) = 50847534, pi(10^9 / 2) = 26355867 and pi(31622) = 3401
    check_count(430, 50847534 + 3401, 1000000000);
    check_count(1751, 50847534 + 26355867, 1000000000);
}

void test_primes_below_squares() {
    vector<Num> expected;
    ll count = 0, n = 0;
    for (ll p = 2; p <= 1500; p++)
        if (prime(p)) {
            for (; n < p * p; n++) count += prime(n);
            expected.push_back(count);
        }
    check_terms(879, expected);
    const vector<Num> listed = list_of(879, 10100);  // the list sieves, and one term alone counts without a list
    for (ll k = 10020; k <= 10100; k += 20) CHECK_EQUAL(listed[(size_t)k - 1].to_string(), term(879, k).to_string());
}

void test_products() {
    check_function(2037, 13, [](ll n) {
        ll most = 1;
        for (ll i = 0; i < n; i++) most *= 3;
        vector<BigInt> products;  // multiplied in pairs, because one after the other takes long
        for (ll p = 2; p <= most; p++)
            if (prime(p)) products.push_back(p);
        for (; products.size() > 1; products.resize((products.size() + 1) / 2))
            for (size_t i = 0; 2 * i < products.size(); i++)
                products[i] = 2 * i + 1 < products.size() ? products[2 * i] * products[2 * i + 1] : products[2 * i];
        return products.empty() ? Num(1) : Num(products[0]);
    });
}

void test_odd_exponents() {
    check_members(2035, 2000, 100000, [](ll n) {
        if (n == 1) return false;
        const vector<ll> factors = prime_factors_of(n);
        for (ll p : factors)
            if (count(factors.begin(), factors.end(), p) % 2 == 0) return false;
        return true;
    });
}

// The exponential generating function is that of the primes times sec x + tan x, which has the zigzag numbers E(n) with
// 2 E(n+1) = the sum of C(n,k) E(k) E(n-k) (Andre).
void test_boustrophedon() {
    constexpr int LAST = 420;
    vector<Num> primes, expected;
    for (ll n = 2; (int)primes.size() <= LAST; n++)
        if (prime(n)) primes.push_back(n);
    vector<BigInt> zigzag{1, 1};
    for (int n = 0; n <= LAST; n++) {
        const vector<BigInt> row = pascal_row(n);
        BigInt sum = 0, twice = 0;
        for (int k = 0; k <= n; k++) sum += row[(size_t)k] * zigzag[(size_t)(n - k)] * primes[(size_t)k].to_big();
        expected.push_back(sum);
        for (int k = 0; k <= n; k++) twice += row[(size_t)k] * zigzag[(size_t)k] * zigzag[(size_t)(n - k)];
        if (n) zigzag.push_back(twice / BigInt(2));
    }
    check_list(747, expected);
}

int class_of_cubic_sum(ll p) {
    long double sum = 0;
    for (ll x = 1; x <= p; x++) sum += cosl(2 * numbers::pi_v<long double> * (long double)((i128)x * x * x % p) / (long double)p);
    const long double root = sqrtl((long double)p);
    return sum > root ? 1 : sum < -root ? -1 : 0;
}

template <int ID, int CLASS>
void test_kummer() {
    const vector<Num> listed = list_of(ID, 1010);
    const ll low = listed[995].small(), high = listed[1009].small();
    for (const auto &[from, to] : vector<pair<ll, ll>>{{1, 4000}, {low, high}}) {
        vector<Num> expected;
        for (ll p = from; p <= to; p++)
            if (p % 3 == 1 && prime(p) && class_of_cubic_sum(p) == CLASS) expected.push_back(p);
        check_same(between(listed, from, to), expected);
    }
}

void test_numbers_of_measurement() {
    vector<ll> terms;  // A002048; for each number, looks for consecutive terms with this sum
    vector<Num> expected;
    ll sum = 0;
    for (ll m = 1; terms.size() < 10100; m++) {
        ll inside = 0;
        size_t first = 0;
        bool found = false;
        for (size_t last = 0; last < terms.size() && !found; last++) {
            inside += terms[last];
            while (inside > m) inside -= terms[first++];
            found = inside == m;
        }
        if (!found) terms.push_back(m), expected.push_back(sum += m);
    }
    check_list(2049, expected);
}

// The number of cycles of reduced forms a x^2 + b x y + c y^2 with the discriminant d, which isn't a square. If no unit has
// norm -1, such as for d = 4p with p = 3 mod 4, this is twice the class number.
ll cycles_of_forms(ll d) {
    set<array<ll, 3>> forms;
    const double root = sqrt((double)d);
    for (ll b = 1; (double)b < root; b++) {
        if ((d - b * b) % 4) continue;
        const ll product = (d - b * b) / 4;
        for (ll a = 1; a <= product; a++) {
            if (2 * (double)a >= root + (double)b) break;
            if (product % a || root - (double)b >= 2 * (double)a) continue;
            const ll c = product / a;
            if (gcd(gcd(a, b), c) == 1) forms.insert({a, b, -c}), forms.insert({-a, b, c});
        }
    }
    ll cycles = 0;
    for (; !forms.empty(); cycles++) {
        array<ll, 3> form = *forms.begin();
        while (forms.erase(form)) {
            const auto [a, b, c] = form;
            for (ll next = -b;; next += 2 * llabs(c))  // the neighbor (c, next, ...) that is reduced
                if (next > 0 && (double)next < root && (double)next + 2 * (double)llabs(c) > root) {
                    form = {c, next, (next * next - d) / (4 * c)};
                    break;
                }
        }
    }
    return cycles;
}

void test_class_number_1() {
    const vector<Num> listed = list_of(2052, 10060);
    for (const auto &[from, to] : vector<pair<ll, ll>>{{3, 3000}, {291500, listed.back().small()}}) {
        vector<Num> expected;
        for (ll p = from; p <= to; p++)
            if (p % 4 == 3 && prime(p) && cycles_of_forms(4 * p) == 2) expected.push_back(p);
        check_same(between(listed, from, to), expected);
    }
}

// The class number of Q(sqrt p) for p = 1 mod 4 by Dirichlet's formula: h log e = - the sum of (x/p) log sin(pi x / p) over
// x < p/2, where e is the fundamental unit. e is the product of all (P + sqrt p) / Q in a period of the continued fraction
// of (1 + sqrt p) / 2.
ll class_number_by_dirichlet(ll p) {
    vector<char> is_square((size_t)p);
    for (ll x = 1; 2 * x < p; x++) is_square[(size_t)(x * x % p)] = 1;
    const double root = sqrt((double)p);
    double sum = 0, log_of_unit = 0;
    for (ll x = 1; 2 * x < p; x++) sum -= (is_square[(size_t)x] ? 1 : -1) * log(sin(numbers::pi * (double)x / (double)p));
    ll big_p = 1, q = 2;
    do {
        const ll a = (big_p + isqrt(p)) / q;
        big_p = a * q - big_p;
        q = (p - big_p * big_p) / q;
        log_of_unit += log(((double)big_p + root) / (double)q);
    } while (q != 2);
    const double h = sum / log_of_unit;
    CHECK(fabs(h - round(h)) < 1e-3);
    return llround(h);
}

void test_class_number_records() {
    const vector<Num> records = list_of(2142, 14);  // the entry has 13
    vector<Num> expected;
    ll most = 0;
    for (ll p = 5; p <= 20000; p += 4)
        if (prime(p))
            if (const ll h = class_number_by_dirichlet(p); h > most) most = h, expected.push_back(p);
    check_same(between(records, 1, 20000), expected);
    // later, only some of the primes between the records
    ll seen = 0;
    size_t next = expected.size();
    for (ll p = 20001; next < records.size(); p += 4) {
        const bool record = records[next] == Num(p);
        if (!record && (!prime(p) || ++seen % 40)) continue;
        const ll h = class_number_by_dirichlet(p);
        CHECK_EQUAL(h > most, record);
        if (record) most = h, next++;
    }
}

void test_eleven_form() {
    vector<Num> all_x, all_y;
    for (ll p = 2; p <= 20000; p++)
        if (prime(p))
            for (ll y = 1; 11 * y * y <= 4 * p; y++)
                if (const ll rest = 4 * p - 11 * y * y, x = isqrt(rest); x * x == rest) all_x.push_back(x), all_y.push_back(y);
    check_list(2346, all_x);
    check_list(2347, all_y);
}

bool has_fibonacci_root(ll p) {
    for (ll g = 1; g < p; g++)
        if ((g * g - g - 1) % p == 0) {
            ll order = 1;
            for (ll power = g; power != 1; power = power * g % p) order++;
            if (order == p - 1) return true;
        }
    return false;
}

void test_fibonacci_roots() {
    const vector<Num> listed = list_of(3147, 10100);
    for (const auto &[from, to] : vector<pair<ll, ll>>{{3, 5000}, {444000, listed.back().small()}}) {
        vector<Num> expected;
        for (ll p = from; p <= to; p++)
            if (prime(p) && has_fibonacci_root(p)) expected.push_back(p);
        check_same(between(listed, from, to), expected);
    }
}

void test_primes_from_powers() {
    const vector<Num> listed = list_of(3424, 4800);
    CHECK(listed.back() > Num(1000000000000));  // the end of the b-file
    for (const auto &[from, to] : vector<pair<ll, ll>>{{2, 1000000}, {990000000000, listed.back().small()}}) {
        set<ll> found;
        for (ll q = 2; q <= to; q++) {
            if (q > 2000000 && (q & (q - 1))) q = (ll)1 << (64 - __builtin_clzll((unsigned long long)q));  // only 1 + q is left
            if (!is_prime_power(q)) continue;
            for (i128 sum = 1 + (i128)q; sum <= to; sum = sum * q + 1)
                if (sum >= from && prime((ll)sum)) found.insert((ll)sum);
        }
        check_same(between(listed, from, to), {found.begin(), found.end()});
    }
}

// Fermat's test to base 3, for what has no small factor. Few composite numbers pass, and none of those here.
bool passes_fermat(const BigInt &n) {
    for (ll p = 2; p < 1000; p++)
        if (prime(p) && Num(n % BigInt(p)).is_zero()) return n == BigInt(p);
    BigInt power = 1;
    const vector<ll> bits = to_base(n - BigInt(1), 2, no_limits);
    for (size_t i = bits.size(); i-- > 0;) {
        power = power * power % n;
        if (bits[i]) power = power * BigInt(3) % n;
    }
    return power == BigInt(1);
}

void test_primes_after_5_smooth() {
    const vector<Num> listed = list_of(2200, 10040);
    const Num low = listed[9980], high = listed.back();
    for (const auto &[from, to] : vector<pair<Num, Num>>{{2, 100000000}, {low, high}}) {
        set<Num> found;
        for (BigInt a = 1; Num(a) < to; a *= 5LL)
            for (BigInt b = a; Num(b) < to; b *= 3LL)
                for (BigInt c = b; Num(c) < to; c *= 2LL)
                    if (const Num p = c + BigInt(1); p >= from && passes_fermat(p.to_big())) found.insert(p);
        check_same(between(listed, from, to), {found.begin(), found.end()});
    }
}

void test_primes_2_and_3() {
    const vector<Num> listed = list_of(4051, 1040);
    for (const auto &[from, to] : vector<pair<Num, Num>>{{2, 100000000}, {listed[980], listed.back()}}) {
        set<Num> found;
        for (BigInt a = 1; Num(a) < to; a *= 2LL)
            for (BigInt b = 1; Num(a + b) <= to; b *= 3LL)
                if (Num(a + b) >= from && passes_fermat(a + b)) found.insert(a + b);
        check_same(between(listed, from, to), {found.begin(), found.end()});
    }
    CHECK(!find_native(4051)->proven);
}

void test_known_primes() {
    vector<Num> wagstaff, repunits;
    for (ll p : {3, 5, 7, 11, 13, 17, 19, 23, 31, 43, 61, 79, 101, 127, 167, 191, 199, 313, 347, 701})  // OEIS A000978
        wagstaff.push_back((big_pow(2, p, no_limits) + BigInt(1)) / BigInt(3));
    check_terms(979, wagstaff);
    for (int k : {2, 19, 23, 317, 1031}) repunits.push_back(Num(string((size_t)k, '1')));  // OEIS A004023
    check_terms(4022, repunits);
}

}  // namespace

int main(int argc, char **argv) {
    return run_part({test_primes_and_others, test_primes_below_squares, test_products, test_odd_exponents, test_boustrophedon,
                     test_kummer<921, 1>, test_kummer<922, 0>, test_kummer<923, -1>, test_numbers_of_measurement,
                     test_class_number_1, test_class_number_records, test_eleven_form, test_fibonacci_roots,
                     test_primes_from_powers, test_primes_after_5_smooth, test_primes_2_and_3, test_known_primes},
                    argc, argv);
}
