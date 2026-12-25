// The core sequences of phase 8 against direct calculations from their definitions, further than the OEIS entries go, and
// against known values or a second method for large n. The comparison with the published terms is in
// tools/check_native.cpp.
//
// usage: test_core [part] [parts]    runs every test, or only part 0, 1, ... of them, so that they can run at the same
// time

#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "check.hpp"
#include "native/native.hpp"
#include "num/a_number.hpp"
#include "num/big_math.hpp"

static Limits no_limits;

static Num term(int id, const Num &n) { return compute_native(*find_native(id), n, no_limits); }

// compares a(first), a(first + 1), ... with values from a direct calculation, and the list of all terms if there is one
static void check_terms(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    vector<Num> listed;
    if (sequence.list) listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    for (size_t i = 0; i < expected.size(); i++) {
        const Num value = term(id, sequence.offset + (ll)i);
        if (value != expected[i]) cerr << a_number(id) << " at n = " << sequence.offset + (ll)i << "\n";
        CHECK_EQUAL(value.to_string(), expected[i].to_string());
        if (sequence.list) CHECK_EQUAL(listed.at(i).to_string(), expected[i].to_string());
    }
}

// the first terms of a function
static void check_function(int id, ll last, const function<Num(ll n)> &definition) {
    vector<Num> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_terms(id, expected);
}

// the numbers up to a bound that have a property
static void check_search(int id, ll first, ll bound, const function<bool(ll n)> &belongs) {
    vector<Num> expected;
    for (ll n = first; n <= bound; n++)
        if (belongs(n)) expected.push_back(n);
    check_terms(id, expected);
}

static vector<ll> divisors_of(ll n) {
    vector<ll> divisors;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0) divisors.push_back(d);
    return divisors;
}

static ll divisor_total(ll n, const function<ll(ll d)> &f) {
    ll sum = 0;
    for (ll d : divisors_of(n)) sum += f(d);
    return sum;
}

static bool prime(ll n) {
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return n > 1;
}

static vector<ll> prime_factors_of(ll n) {  // with repeats, in increasing order
    vector<ll> factors;
    for (ll p = 2; n > 1; p++)
        for (; n % p == 0; n /= p) factors.push_back(p);
    return factors;
}

static ll prime_index(ll p) {
    ll count = 0;
    for (ll q = 2; q <= p; q++) count += prime(q);
    return count;
}

static vector<BigInt> pascal_row(int n) {
    vector<BigInt> row{1};
    for (int i = 0; i < n; i++) {
        row.push_back(0);
        for (size_t j = row.size() - 1; j > 0; j--) row[j] += row[j - 1];
    }
    return row;
}

static ll unordered_factorizations(ll n, ll least) {  // with factors of at least "least"
    ll count = 1;                                     // n itself
    for (ll d = least; d * d <= n; d++)
        if (n % d == 0) count += unordered_factorizations(n / d, d);
    return n == 1 ? 1 : count;
}

static void test_factor_functions() {
    const ll LAST = 400;
    check_function(593, LAST, [](ll n) { return divisor_total(n, [](ll d) { return d % 2 ? d : 0; }); });
    check_function(1227, LAST, [](ll n) { return divisor_total(n, [](ll d) { return d % 2; }); });
    check_function(1065, LAST, [](ll n) { return divisor_total(n, [&](ll d) { return d < n ? d : 0; }); });
    check_function(2654, LAST, [](ll n) {
        return divisor_total(n, [](ll d) { return d % 4 == 1 ? 1 : d % 4 == 3 ? -1 : 0; });
    });
    // pairs up to a common factor modulo n: the sum of d phi(gcd(d, n/d)) / gcd(d, n/d)
    check_function(1615, LAST, [](ll n) {
        return divisor_total(n, [&](ll d) {
            ll g = gcd(d, n / d), phi = 0;
            for (ll k = 1; k <= g; k++) phi += gcd(k, g) == 1;
            return d * phi / g;
        });
    });
    check_function(1511, LAST, [](ll n) {
        ll e = 1;
        for (; n % 2 == 0; n /= 2) e++;
        return e;
    });
    check_function(3484, 1100, [](ll n) {  // Hurwitz and Radon: 1, 2, 4, 8, then the same plus 8 for each factor of 16
        ll sum = 0;
        for (; n % 16 == 0; n /= 16) sum += 8;
        return sum + gcd(n, 8LL);
    });
    check_function(688, 1100, [](ll n) {  // ways to write each exponent as a sum
        map<ll, int> exponents;
        for (ll p : prime_factors_of(n)) exponents[p]++;
        auto ways = [](auto &self, int left, int largest) -> ll {
            ll sum = left == 0;
            for (int part = min(left, largest); part > 0; part--) sum += self(self, left - part, part);
            return sum;
        };
        ll product = 1;
        for (auto [p, e] : exponents) product *= ways(ways, e, e);
        return product;
    });
    vector<ll> derivative{0, 0};
    for (ll n = 2; n <= LAST; n++) {
        ll p = prime_factors_of(n)[0];
        derivative.push_back(p == n ? 1 : p * derivative[n / p] + n / p);
    }
    check_function(3415, LAST, [&](ll n) { return derivative[n]; });
    check_function(6530, LAST, [](ll n) { return n == 1 ? 1 : prime_factors_of(n).back(); });
    check_function(20639, LAST, [](ll n) { return n == 1 ? 1 : prime_factors_of(n)[0]; });
    vector<Num> table;
    for (ll n = 1; n <= LAST; n++)
        for (ll p : prime_factors_of(n)) table.push_back(prime_index(p));
    check_terms(112798, table);
    check_function(56239, LAST, [](ll n) {
        ll sum = 0;
        for (ll p : prime_factors_of(n)) sum += prime_index(p);
        return sum;
    });
    vector<ll> ordered{0, 1};  // the first factor, and then those of the rest
    for (ll n = 2; n <= 1100; n++) ordered.push_back(divisor_total(n, [&](ll d) { return d < n ? ordered[d] : 0; }));
    check_function(74206, 1100, [&](ll n) { return ordered[n]; });
    check_function(2033, 1099, [&](ll n) { return ordered[n + 1]; });
    check_function(1055, 1100, [](ll n) { return unordered_factorizations(n, 2); });
    check_function(226898, 1100, [](ll n) {
        const vector<ll> divisors = divisors_of(n);
        ll most = 0;
        for (ll u : divisors) {
            ll count = 0;
            for (ll d : divisors) count += d >= u && (double)d <= exp(1.0) * (double)u;
            most = max(most, count);
        }
        return most;
    });
}

// {A subset of 0..n-1 with 0 in it} such that every number is one sum of one element from each: tries every set
static ll complementing_systems(int n) {
    const int all = (1 << n) - 1;
    ll count = 0;
    auto extend = [&](auto &self, int made, int least) -> void {
        if (made == all) count++;
        for (int set = least; set <= all; set += 2) {  // sets with 0, in increasing order, so each collection comes once
            int next = 0;
            bool unique = true;
            for (int i = 0; i < n && unique; i++) {
                if (!(set >> i & 1)) continue;
                ll shifted = (ll)made << i;
                unique = shifted <= all && !(next & shifted);
                next |= (int)shifted;
            }
            if (unique) self(self, next, set + 2);
        }
    };
    extend(extend, 1, 3);
    return count;
}

static void test_factor_functions_2() {
    for (int n = 1; n <= 16; n++) CHECK_EQUAL(term(104725, n).to_string(), std::to_string(complementing_systems(n)));

    vector<ll> two(1201), four(1201);  // ways to write n as a sum of 2 and 4 squares, with order and signs
    vector<ll> unordered(1201);
    for (ll x = -35; x <= 35; x++)
        for (ll y = -35; y <= 35; y++)
            if (x * x + y * y <= 1200) two[x * x + y * y]++, unordered[x * x + y * y] += 0 <= x && x <= y;
    for (int i = 0; i <= 1200; i++)
        for (int j = 0; i + j <= 1200; j++) four[i + j] += two[i] * two[j];
    check_function(4018, 1200, [&](ll n) { return two[n]; });
    check_function(161, 1200, [&](ll n) { return unordered[n]; });
    check_function(4011, 600, [&](ll n) { return four[2 * n]; });  // D_4: four whole numbers with an even sum

    vector<Num> tau{1};  // the 24th power of (1 - x)(1 - x^2)...
    tau.resize(200);
    for (int m = 1; m < 200; m++)
        for (int round = 0; round < 24; round++)
            for (int i = 199; i >= m; i--) tau[i] = tau[i] - tau[i - m];
    check_terms(594, tau);
    for (ll n : {1000003, 6999997, 6999999}) {  // Ramanujan: tau(n) and sigma_11(n) have the same remainder modulo 691
        Num sigma = 0;
        for (ll d = 1; d * d <= n; d++)
            if (n % d == 0)
                for (ll e : set<ll>{d, n / d}) sigma = sigma + big_pow(e, 11, no_limits);
        CHECK(((term(594, n) - sigma) % 691).is_zero());
    }
    CHECK_EQUAL(term(688, 4611686018427387904).to_string(), "1300156");  // 2^62, the partitions of 62
    CHECK_EQUAL(term(6530, 9223372036854775807).to_string(), "649657");
    CHECK_EQUAL(term(20639, 9223371994482243049).to_string(), "3037000493");
    CHECK_EQUAL(term(1511, big_pow(2, 1000, no_limits) * 12345).to_string(), "1001");
    CHECK_EQUAL(term(3484, big_pow(2, 1003, no_limits) * 12345).to_string(), "2008");  // 1003 = 4 * 250 + 3
    CHECK_EQUAL(term(1055, 30030).to_string(), "203");                                  // six different primes: Bell(6)
    CHECK_EQUAL(term(74206, 30030).to_string(), "4683");                                // and the Fubini number
}

static void test_number_searches() {
    auto ones = [](ll n) { return __builtin_popcountll(n) % 2 == 1; };
    check_search(69, 0, 3000, ones);
    check_search(1969, 0, 3000, [&](ll n) { return !ones(n); });
    check_search(2113, 0, 1200000, [](ll n) {
        string text = std::to_string(n);
        return equal(text.begin(), text.end(), text.rbegin());
    });
    check_search(18252, 1, 3000, [](ll n) { return !prime(n); });
    check_search(2808, 2, 3000, [](ll n) { return !prime(n); });
    auto one_prime = [](ll n) {
        vector<ll> factors = prime_factors_of(n);
        return factors.empty() || factors.front() == factors.back();
    };
    check_search(961, 1, 3000, one_prime);
    check_search(246655, 2, 3000, one_prime);
    check_search(1358, 1, 3000, [](ll n) { return prime_factors_of(n).size() == 2; });
    check_search(5117, 1, 3000, [](ll n) {
        for (ll d = 2; d * d <= n; d++)
            if (n % (d * d) == 0) return false;
        return true;
    });
    check_search(1097, 1, 10000, [](ll n) { return prime(n) && (prime(n - 2) || prime(n + 2)); });
    check_search(5101, 1, 3000, [](ll n) { return divisor_total(n, [](ll d) { return d; }) > 2 * n; });
    check_search(5100, 1, 3000, [](ll n) { return divisor_total(n, [](ll d) { return d; }) < 2 * n; });
    for (int cross : {0, 1}) {
        set<ll> values;
        for (ll x = 0; x <= 60; x++)
            for (ll y = 0; y <= 60; y++) values.insert(x * x + cross * x * y + y * y);
        check_search(cross ? 3136 : 1481, 0, 3600, [&](ll n) { return values.count(n) > 0; });
    }
    set<vector<int>> signatures;
    check_search(25487, 1, 5000, [&](ll n) {  // is it the first number with these exponents?
        map<ll, int> exponents;
        for (ll p : prime_factors_of(n)) exponents[p]++;
        vector<int> signature;
        for (auto [p, e] : exponents) signature.push_back(e);
        sort(signature.begin(), signature.end());
        return signatures.insert(signature).second;
    });
}

// Is a(count) the last one up to the bound?
static void check_count(int id, ll count, ll bound) {
    CHECK(term(id, count) <= Num(bound));
    CHECK(term(id, count + 1) > Num(bound));
}

static void test_large_searches() {
    check_count(1358, 160788536, 1000000000);            // A066265
    check_count(5117, 607927102274, 1000000000000);      // A071172
    check_count(246655, 50851223, 1000000000);           // A025528
    check_count(961, 50851224, 1000000000);
    check_count(1097, 2 * 8169 - 1, 1000000);            // A007508: pairs of twin primes; 5 is in two pairs
    check_count(5101, 247545, 1000000);                  // A302991
    check_count(5100, 1000000 - 247545 - 4, 1000000);    // all others, except for 6, 28, 496 and 8128
    CHECK_EQUAL(term(2808, 100000000000 - 4118054813 - 1).to_string(), "100000000000");  // pi(10^11), and 1
    CHECK_EQUAL(term(18252, 100000000000 - 4118054813).to_string(), "100000000000");
    CHECK_EQUAL(term(2113, Num("2" + string(30, '0'))).to_string(), "1" + string(59, '0') + "1");  // the first with 61 digits
    CHECK_EQUAL(term(2113, Num("1" + string(29, '9') + "9")).to_string(), string(60, '9'));
    CHECK_EQUAL(term(69, Num("1" + string(30, '0'))).digits(), 31);
    // the 16th and 17th perfect numbers belong to the primes 2^2203 - 1 and 2^2281 - 1 (A000043)
    for (auto [n, p] : {pair<int, int>{8, 31}, {12, 127}, {16, 2203}, {17, 2281}}) {
        const BigInt perfect = big_pow(2, p - 1, no_limits) * (big_pow(2, p, no_limits) - BigInt(1));
        CHECK_EQUAL(term(396, n).to_string(), perfect.to_string());
    }
    vector<string> small;  // simple groups up to order 10,000
    for (int n = 1; n <= 16; n++) small.push_back(term(1034, n).to_string());
    CHECK(small == (vector<string>{"60", "168", "360", "504", "660", "1092", "2448", "2520", "3420", "4080", "5616", "6048",
                                   "6072", "7800", "7920", "9828"}));
}

static void test_self_describing() {
    vector<int> runs{1, 2, 2};
    for (size_t i = 2; runs.size() < 3000; i++) runs.insert(runs.end(), runs[i], 3 - runs.back());
    check_function(2, 3000, [&](ll n) { return runs[n - 1]; });
    vector<int> golomb{0, 1, 2, 2};
    for (int v = 3; golomb.size() < 3000; v++) golomb.insert(golomb.end(), golomb[v], v);
    check_function(1462, 2900, [&](ll n) { return golomb[n]; });
    vector<ll> lucky;
    for (ll n = 1; n <= 8000; n += 2) lucky.push_back(n);
    for (size_t i = 1; i < lucky.size() && lucky[i] <= (ll)lucky.size(); i++) {
        vector<ll> left;
        for (size_t k = 0; k < lucky.size(); k++)
            if ((ll)(k + 1) % lucky[i] != 0) left.push_back(lucky[k]);
        lucky = left;
    }
    lucky.resize(300);
    check_terms(959, {lucky.begin(), lucky.end()});
    // Golomb: a(1) + ... + a(k) is the last place where k stands
    Num k = term(1462, 1000000);
    ll sum = 0;
    for (ll i = 1; Num(i) <= k; i++) sum += term(1462, i).small();
    CHECK(sum >= 1000000 && Num(sum) - term(1462, k) < Num(1000000));
}

static void test_digits() {
    vector<string> binary{"0"};
    for (ll n = 1; n <= 600; n++) binary.push_back((n == 1 ? "" : binary[n / 2]) + char('0' + n % 2));
    auto parity = [&](ll n) -> ll { return count(binary[n].begin(), binary[n].end(), '1') % 2; };
    check_function(10060, 600, parity);
    check_function(1285, 600, [&](ll n) { return parity(n) + 1; });
    check_function(70939, 600, [&](ll n) { return (ll)binary[n].size(); });
    check_function(5811, 600, [&](ll n) {
        ll runs = n > 0;
        for (size_t i = 1; i < binary[n].size(); i++) runs += binary[n][i] != binary[n][i - 1];
        return runs;
    });
    const Num power = big_pow(2, 500, no_limits);  // 1000...0, and 111...1 before it
    CHECK_EQUAL(term(70939, power).to_string(), "501");
    CHECK_EQUAL(term(70939, power - 1).to_string(), "500");
    CHECK_EQUAL(term(5811, power).to_string(), "2");
    CHECK_EQUAL(term(5811, power - 1).to_string(), "1");
    CHECK_EQUAL(term(10060, power).to_string(), "1");
    CHECK_EQUAL(term(1285, power - 1).to_string(), "1");
}

static void test_products() {
    BigInt factorial = 1, odd = 1;
    for (int n = 0; n <= 150; n++) {
        if (n > 0) factorial = factorial * n, odd = odd * (2 * n - 1);
        BigInt power = 1;  // n^n, one factor after the other
        vector<Num> powers{1};
        for (int i = 0; i < n; i++) powers.push_back(power = power * n);
        CHECK(term(312, n) == powers[n]);
        if (n > 0) CHECK(term(169, n) == powers[n - 1]);
        CHECK(term(272, n) == (n < 2 ? Num(1) : powers[n - 2]));
        CHECK(term(1147, n) == Num(odd));
        CHECK(n == 0 || term(6882, 2 * n - 1) == Num(odd));
        CHECK(n == 0 || term(6882, 2 * n) * odd == term(142, 2 * n));
        CHECK(term(1405, n) == Num(pascal_row(n)[n / 2]));
        CHECK(term(1700, n) == Num(pascal_row(2 * n + 1)[n]));
    }
    vector<BigInt> ternary{1}, square{1};  // t = 1 + x t^3
    for (int n = 1; n <= 80; n++) {
        BigInt next, pairs;
        for (int i = 0; i < n; i++) next += ternary[i] * square[n - 1 - i];
        ternary.push_back(next);
        for (int i = 0; i <= n; i++) pairs += ternary[i] * ternary[n - i];
        square.push_back(pairs);
    }
    check_terms(1764, {ternary.begin(), ternary.end()});
    BigInt multiple = 1;
    check_function(3418, 300, [&](ll n) -> Num {
        if (n > 0) multiple = multiple * n / big_gcd(multiple, n, no_limits);
        return multiple;
    });
    check_function(5130, 40, [](ll n) -> Num {
        BigInt top = 1, bottom = 1;
        for (ll k = 0; k < n; k++) {
            top = top * product_range(1, 3 * k + 1, no_limits);
            bottom = bottom * product_range(1, n + k, no_limits);
        }
        return top / bottom;
    });
    vector<BigInt> inversions{1};  // permutations of n elements by inversions, all of them
    vector<Num> most;
    for (int n = 1; n <= 40; n++) {
        vector<BigInt> next(inversions.size() + n - 1);
        for (size_t i = 0; i < inversions.size(); i++)
            for (int j = 0; j < n; j++) next[i + j] += inversions[i];
        inversions = next;
        most.push_back(*max_element(next.begin(), next.end()));
    }
    check_terms(140, most);
}

static void test_two_term_recurrences() {
    vector<BigInt> motzkin{1}, schroeder{1};
    BigInt factorial = 1;
    for (int n = 0; n <= 120; n++) {
        if (n > 0) {
            factorial = factorial * n;
            BigInt next = motzkin[n - 1], paths = schroeder[n - 1];  // the first step, then a path up and down, and the rest
            for (int i = 0; i + 2 <= n; i++) next += motzkin[i] * motzkin[n - 2 - i];
            for (int i = 0; i < n; i++) paths += schroeder[i] * schroeder[n - 1 - i];
            motzkin.push_back(next);
            schroeder.push_back(paths);
        }
        const vector<BigInt> row = pascal_row(n);
        BigInt involutions, trinomial, derangements, lists = n == 0;
        for (int k = 0; 2 * k <= n; k++) {
            const BigInt same = product_range(1, k, no_limits) * big_pow(2, k, no_limits);
            involutions += row[2 * k] * product_range(1, 2 * k, no_limits) / same;
            trinomial += row[2 * k] * pascal_row(2 * k)[k];
        }
        for (int k = 0; k <= n; k++) {
            const BigInt part = factorial / product_range(1, k, no_limits);
            derangements += k % 2 ? -part : part;
            if (k > 0) lists += pascal_row(n - 1)[k - 1] * part;
        }
        CHECK(term(85, n) == Num(involutions));
        CHECK(term(166, n) == Num(derangements));
        CHECK(term(262, n) == Num(lists));
        CHECK(term(1006, n) == Num(motzkin[n]));
        CHECK(term(2426, n) == Num(trinomial));
        CHECK(term(6318, n) == Num(schroeder[n]));
        CHECK(term(1003, n) == Num(n == 0 ? schroeder[0] : schroeder[n] / 2));
    }
}

static void test_other_recurrences() {
    // binary trees by height: all with a height of at most n, minus those of at most n - 1
    BigInt planted = 1, planted_before = 0, ordered = 1, ordered_before = 0, sylvester = 2, product = 1;
    for (int n = 0; n <= 10; n++) {
        CHECK(term(58, n) == Num(sylvester));  // one more than the product of all terms before
        product = product * sylvester;
        sylvester = product + BigInt(1);
        CHECK(term(6894, n + 1) == Num(planted));
        CHECK(term(2658, n) == Num(planted - planted_before));
        CHECK(term(1699, n) == Num(ordered - ordered_before));
        planted_before = planted, ordered_before = ordered;
        planted = BigInt(1) + planted + planted * (planted - BigInt(1)) / 2;  // none, one, or two in either order
        ordered = BigInt(1) + ordered * ordered;
        if (n == 0) CHECK(planted == BigInt(2) && ordered == BigInt(2));
    }
    // A002083: a(n + 1) is the sum of the last ceiling(n / 2) terms
    vector<BigInt> zidek{0, 1}, stern{0, 1};
    for (int n = 1, m = 1; n < 300; n++) {
        BigInt sum, last;
        for (int i = 0; i < (n + 1) / 2; i++) sum += zidek[n - i];
        zidek.push_back(sum);
        while (m * (m + 1) / 2 < n) m++;
        for (int i = 0; i < m; i++) last += stern[n - i];
        stern.push_back(last);
    }
    check_function(2083, 300, [&](ll n) -> Num { return zidek[n]; });
    check_function(5230, 300, [&](ll n) -> Num { return stern[n]; });
    vector<ll> diatomic{0, 1};
    for (ll n = 2; n <= 1500; n++) diatomic.push_back(n % 2 ? diatomic[n / 2] + diatomic[n / 2 + 1] : diatomic[n / 2]);
    check_function(2487, 1500, [&](ll n) { return diatomic[n]; });
    // between 2^k and 2^(k + 1) the largest value is a Fibonacci number, at (2^(k + 2) +- 1) / 3: a((2^m - 1) / 3) = F(m)
    // for even m
    CHECK(term(2487, (Num(big_pow(2, 202, no_limits)) - 1) / 3) == term(45, 202));
}

static void test_partitions() {
    const int LAST = 150;
    vector<BigInt> distinct(LAST + 1), plane(LAST + 1);
    distinct[0] = plane[0] = 1;
    for (int part = 1; part <= LAST; part++) {
        for (int n = LAST; n >= part; n--) distinct[n] += distinct[n - part];
        for (int color = 0; color < part; color++)
            for (int n = part; n <= LAST; n++) plane[n] += plane[n - part];
    }
    check_terms(9, {distinct.begin(), distinct.end()});
    check_terms(219, {plane.begin(), plane.end()});
    CHECK_EQUAL(term(9, 1000).to_string(), "8635565795744155161506");
    vector<BigInt> binary{1};
    for (int n = 1; n <= 3000; n++) binary.push_back(binary[n - 1] + binary[n / 2]);
    check_terms(123, {binary.begin(), binary.end()});
    // a far term, from its own recurrence with 2^59 places in between
    for (ll n : {1LL << 60, (1LL << 60) + 1, 999999999999999999LL}) CHECK(term(123, n) - term(123, n - 1) == term(123, n / 2));

    vector<set<ll>> multiples(61);  // every lcm of a partition of n
    multiples[0] = {1};
    for (int n = 1; n <= 60; n++)
        for (int part = 1; part <= n; part++)
            for (ll m : multiples[n - part]) multiples[n].insert(lcm(m, (ll)part));
    check_function(793, 60, [&](ll n) { return *multiples[n].rbegin(); });

    // trees with n leaves, level by level: "nodes" on this level, of which some become leaves
    map<pair<int, int>, BigInt> known;
    auto levels = [&](auto &self, int nodes, int leaves) -> BigInt {
        if (nodes > leaves) return 0;
        if (nodes == 0) return leaves == 0;
        if (auto found = known.find({nodes, leaves}); found != known.end()) return found->second;
        BigInt sum;
        for (int done = 0; done <= nodes; done++) sum += self(self, 2 * (nodes - done), leaves - done);
        return known[{nodes, leaves}] = sum;
    };
    check_function(2572, 60, [&](ll n) -> Num { return levels(levels, 1, (int)n); });
}

static void test_series() {
    // Seidel's triangle for up/down numbers: each row adds up the one before, from the other side
    vector<BigInt> row{1};
    vector<Num> up_down{1}, tangent, secant{1};
    for (int n = 1; n <= 120; n++) {
        vector<BigInt> next{0};
        for (size_t i = row.size(); i-- > 0;) next.push_back(next.back() + row[i]);
        row = next;
        up_down.push_back(row.back());
        (n % 2 ? tangent : secant).push_back(row.back());
    }
    check_terms(111, up_down);
    check_terms(182, tangent);
    check_terms(364, secant);

    // Bernoulli numbers over a common denominator: the sum of binomial(n + 1, k) B(k) over k <= n is 0
    const BigInt common = [] {
        BigInt product = 1;
        for (ll p = 2; p <= 101; p++)
            if (prime(p)) product = product * p;  // each denominator has every prime at most once
        return product;
    }();
    vector<BigInt> bernoulli{common};
    for (int n = 0; n <= 100; n++) {
        if (n > 0) {
            BigInt sum;
            const vector<BigInt> binomials = pascal_row(n + 1);
            for (int k = 0; k < n; k++) sum += binomials[k] * bernoulli[k];
            bernoulli.push_back(-sum / (n + 1));
        }
        const BigInt shared = big_gcd(bernoulli[n], common, no_limits);
        CHECK(term(27641, n) == Num(bernoulli[n] / shared));
        CHECK(term(27642, n) == Num(common / shared));
    }

    const int SIZE = 60;
    auto multiply = [&](const vector<BigInt> &a, const vector<BigInt> &b) {
        vector<BigInt> product(SIZE);
        for (int i = 0; i < SIZE; i++)
            for (int k = 0; k <= i; k++) product[i] += a[k] * b[i - k];
        return product;
    };
    vector<BigInt> j, delta, e4{1}, b2(SIZE);  // j * Delta = E4^3
    for (int i = 0; i < SIZE; i++) {
        j.push_back(term(521, i - 1).to_big());
        delta.push_back(term(594, i + 1).to_big());
        if (i > 0) e4.push_back(term(1158, i).to_big() * 240);
    }
    CHECK(multiply(j, delta) == multiply(e4, multiply(e4, e4)));
    b2[0] = 1;  // the 24th power of (1 - x)(1 - x^3)(1 - x^5)...
    for (int m = 1; m < SIZE; m += 2)
        for (int round = 0; round < 24; round++)
            for (int i = SIZE - 1; i >= m; i--) b2[i] -= b2[i - m];
    b2[1] += BigInt(64);
    check_terms(35099, {b2.begin(), b2.end()});
}

static void test_triangles() {
    vector<vector<BigInt>> first{{1}}, second{{1}}, euler{{1}};
    vector<Num> pascal, falling, chebyshev, euclid, stirling_1, stirling_2, eulerian, fubini{1};
    vector<vector<ll>> s{{1}, {0, 1}};  // S(n) = x S(n - 1) - S(n - 2)
    for (int n = 0; n <= 40; n++) {
        const vector<BigInt> binomials = pascal_row(n);
        if (n > 1) {
            s.push_back(vector<ll>(n + 1));
            for (int k = 0; k <= n; k++) s[n][k] = (k ? s[n - 1][k - 1] : 0) - (k <= n - 2 ? s[n - 2][k] : 0);
        }
        for (int k = 0; k <= n; k++) {
            pascal.push_back(binomials[k]);
            falling.push_back(binomials[k] * product_range(1, k, no_limits));
            chebyshev.push_back(s[n][k]);
            euclid.push_back(gcd(n, k) == 1);
        }
        if (n == 0) continue;
        first.emplace_back(n + 1), second.emplace_back(n + 1), euler.emplace_back(n + 1);
        BigInt sum;
        for (int k = 1; k <= n; k++) {
            BigInt surjections, descents;  // by inclusion and exclusion
            for (int i = 0; i <= k; i++) {
                const BigInt power = big_pow(k - i, n, no_limits);
                const BigInt a = pascal_row(k)[i] * power, b = pascal_row(n + 1)[i] * power;
                surjections += i % 2 ? -a : a;
                descents += i % 2 ? -b : b;
            }
            sum += surjections;
            stirling_2.push_back(surjections / product_range(1, k, no_limits));
            eulerian.push_back(descents);
            // x (x - 1) ... (x - n + 1), multiplied out
            first[n][k] = first[n - 1][k - 1] - (k < n ? first[n - 1][k] * (n - 1) : BigInt(0));
            stirling_1.push_back(first[n][k]);
        }
        fubini.push_back(sum);
    }
    check_terms(7318, pascal);
    check_terms(8279, falling);
    check_terms(49310, chebyshev);
    check_terms(217831, euclid);
    check_terms(8275, stirling_1);
    check_terms(8277, stirling_2);
    check_terms(8292, eulerian);
    check_terms(670, fubini);
    // A000311: sets of at least two subtrees, a(n) from all ways to choose the subtree with leaf 1 in it. With b(n) sets
    // of any number of trees, b(n) = 2 a(n) for n > 1.
    vector<BigInt> trees{0, 1}, sets{1, 1};
    for (int n = 2; n <= 60; n++) {
        BigInt sum;
        const vector<BigInt> binomials = pascal_row(n - 1);
        for (int k = 1; k < n; k++) sum += binomials[k - 1] * trees[k] * sets[n - k];
        trees.push_back(sum);
        sets.push_back(sum * 2);
    }
    check_terms(311, {trees.begin(), trees.end()});
    // the first entries of a far row: 1, row, row (row - 1) / 2
    const ll far = 1000000000LL * 1000000001 / 2;
    CHECK_EQUAL(term(7318, far + 2).to_string(), "499999999500000000");
    CHECK_EQUAL(term(8279, far + 2).to_string(), "999999999000000000");
}

static void test_fractions() {
    vector<Num> top, bottom, all_top{1}, all_bottom{1}, diagonal_top, diagonal_bottom;
    for (ll d = 1; d <= 60; d++) {
        for (ll k = 1; k <= d; k++) {
            if (gcd(k, d) != 1) continue;
            top.push_back(k), bottom.push_back(d);
            if (d == 1) continue;
            all_top.push_back(k), all_bottom.push_back(d);
            all_top.push_back(d), all_bottom.push_back(k);
            diagonal_top.push_back(k), diagonal_bottom.push_back(d - k);
        }
    }
    check_terms(38566, top);
    check_terms(38567, bottom);
    check_terms(38568, all_top);
    check_terms(38569, all_bottom);
    check_terms(20652, diagonal_top);
    check_terms(20653, diagonal_bottom);
    CHECK_EQUAL(term(38567, 303963552392 - 1).to_string(), "1000000");  // phi(1) + ... + phi(10^6), A064018
    CHECK_EQUAL(term(38566, 303963552392).to_string(), "999999");
}

static void test_necklaces() {
    for (int n = 1; n <= 14; n++) {  // every coloring, and whether it is the smallest of those that count as the same
        ll necklaces = 0, bracelets = 0, primitive = 0, with_swap = 0;
        const int all = (1 << n) - 1;
        for (int beads = 0; beads <= all; beads++) {
            bool least = true, least_mirrored = true, least_swapped = true;
            int period = 0, turned = beads, mirrored = 0;
            for (int i = 0; i < n; i++) mirrored |= (beads >> i & 1) << (n - 1 - i);
            for (int i = 1; i <= n; i++) {
                turned = (turned >> 1) | (turned & 1) << (n - 1), mirrored = (mirrored >> 1) | (mirrored & 1) << (n - 1);
                if (turned == beads && !period) period = i;
                least = least && turned >= beads;
                least_mirrored = least_mirrored && mirrored >= beads;
                least_swapped = least_swapped && (all ^ turned) >= beads;
            }
            necklaces += least, bracelets += least && least_mirrored;
            primitive += least && period == n, with_swap += least && least_swapped && period == n;
        }
        CHECK_EQUAL(term(31, n).to_string(), std::to_string(necklaces));
        CHECK_EQUAL(term(29, n).to_string(), std::to_string(bracelets));
        CHECK_EQUAL(term(1037, n).to_string(), std::to_string(primitive));
        CHECK_EQUAL(term(48, n).to_string(), std::to_string(with_swap));
    }
    for (ll n : {60, 97, 128, 1000, 3000}) {  // each necklace repeats a primitive one
        Num sum = 0;
        for (ll d : divisors_of(n)) sum = sum + term(1037, d);
        CHECK(term(31, n) == sum);
    }
}

// the number of multisets, by multiplying 1 / (1 - x^k) once for each kind of thing with size k
static vector<BigInt> multisets(const vector<Num> &kinds, int size) {
    vector<BigInt> counts(size + 1);
    counts[0] = 1;
    for (int k = 1; k <= size && k < (int)kinds.size(); k++) {
        vector<BigInt> next(size + 1);
        for (int used = 0; used * k <= size; used++) {  // binomial(kinds + used - 1, used) ways to choose them
            BigInt ways = 1;
            if (used) ways = product_range(kinds[k].to_big(), used, no_limits) / product_range(1, used, no_limits);
            if (!kinds[k].is_zero() || used == 0)
                for (int n = used * k; n <= size; n++) next[n] += counts[n - used * k] * ways;
        }
        counts = next;
    }
    return counts;
}

static void test_trees() {
    const int LAST = 60;
    vector<Num> rooted = find_native(81)->list(LAST, no_limits);
    const vector<BigInt> below = multisets(rooted, LAST);
    for (int n = 1; n <= LAST; n++) CHECK(rooted[n] == Num(below[n - 1]));
    check_terms(81, rooted);

    // Unrooted trees by their center (Jordan, Cayley): by_height[h][n] planted trees with n nodes and height at most h. A
    // center is a node with at least two of the highest subtrees, or an edge between two trees of the same height.
    // "degrees" says how many subtrees a node may have below it, and the center.
    auto by_center = [](int last, const function<bool(int)> &below_ok, const function<bool(int)> &center_ok, int most) {
        using Poly = vector<BigInt>;
        // multisets of exactly 0, 1, ..., most trees out of the given numbers of kinds
        auto choose = [&](const Poly &kinds) {
            vector<Poly> sets(most + 1, Poly(last + 1));
            sets[0][0] = 1;
            for (int k = 1; k <= last; k++) {
                if (kinds[k].is_zero()) continue;
                vector<Poly> next = sets;
                BigInt ways = 1;
                for (int used = 1; used <= most && used * k <= last; used++) {
                    ways = ways * (kinds[k] + BigInt(used - 1)) / used;
                    for (int count = used; count <= most; count++)
                        for (int n = used * k; n <= last; n++) next[count][n] += sets[count - used][n - used * k] * ways;
                }
                sets = next;
            }
            return sets;
        };
        vector<Num> total(last + 1);
        Poly lower(last + 1), up_to(last + 1);  // height at most h - 2 and h - 1
        for (int height = 0; 2 * height <= last + 1; height++) {
            Poly exact(last + 1);
            for (int n = 0; n <= last; n++) exact[n] = up_to[n] - lower[n];
            const vector<Poly> highest = choose(exact), others = choose(lower), any = choose(up_to);
            for (int a = height ? 2 : 0; a <= most; a++)
                for (int b = 0; a + b <= most; b++)
                    if (center_ok(a + b))
                        for (int n = 1; n <= last; n++)
                            for (int i = 0; i < n; i++) total[n] = total[n] + highest[a][i] * others[b][n - 1 - i];
            if (height)
                for (int n = 1; n <= last; n++) total[n] = total[n] + highest[2][n];  // an edge as the center
            Poly next(last + 1);
            for (int count = 0; count <= most; count++)
                if (below_ok(count))
                    for (int n = 1; n <= last; n++) next[n] += any[count][n - 1];
            lower = up_to;
            up_to = next;
        }
        return total;
    };
    vector<Num> all = by_center(18, [](int) { return true; }, [](int) { return true; }, 18);
    all[0] = 1;
    check_terms(55, all);
    check_terms(14, by_center(18, [](int below) { return below != 1; }, [](int near) { return near != 2; }, 18));
    vector<Num> quartic = by_center(40, [](int below) { return below <= 3; }, [](int) { return true; }, 4);
    quartic[0] = 1;
    check_terms(602, quartic);

    vector<BigInt> binary{0, 1};  // pairs without order, one by one
    for (int n = 2; n <= 100; n++) {
        BigInt sum;
        for (int i = 1; 2 * i < n; i++) sum += binary[i] * binary[n - i];
        if (n % 2 == 0) sum += binary[n / 2] * (binary[n / 2] + BigInt(1)) / 2;
        binary.push_back(sum);
    }
    check_terms(1190, {binary.begin(), binary.end()});
}

// Every tree with degrees up to 3 and at most 8 nodes, made by adding one node after the other, and a check of the
// heights at which it can hang. That includes all trees for heights 1 and 2: the largest one for height 2 has 7 nodes.
static string shape(const vector<vector<int>> &near, int node, int from) {
    vector<string> parts;
    for (int next : near[node])
        if (next != from) parts.push_back(shape(near, next, node));
    sort(parts.begin(), parts.end());
    return "(" + accumulate(parts.begin(), parts.end(), string()) + ")";
}

static int height(const vector<vector<int>> &near, int node, int from) {
    int most = 0;
    for (int next : near[node])
        if (next != from) most = max(most, 1 + height(near, next, node));
    return most;
}

static void test_hanging_trees() {
    map<string, vector<vector<int>>> trees{{"()", {{}}}};
    map<int, ll> counts;
    for (int size = 1; size <= 15; size++) {
        map<string, vector<vector<int>>> larger;
        for (auto &[name, near] : trees) {
            set<int> heights;
            for (int node = 0; node < size; node++)
                if (near[node].size() <= 2) heights.insert(height(near, node, -1));
            for (int h : heights) counts[h]++;
            for (int node = 0; node < size; node++) {
                if (near[node].size() == 3) continue;
                vector<vector<int>> next = near;
                next[node].push_back(size);
                next.push_back({node});
                if (*heights.begin() > 3 && height(next, node, -1) > 6) continue;  // can't matter for heights up to 3
                string least = shape(next, 0, -1);
                for (int root = 1; root <= size; root++) least = min(least, shape(next, root, -1));
                larger.try_emplace(least, next);
            }
        }
        trees = std::move(larger);
    }
    for (int n = 1; n <= 3; n++) CHECK_EQUAL(term(5588, n).to_string(), std::to_string(counts[n]));  // at most 2^(n + 1) - 1 nodes
}

static void test_graphs() {
    // every graph with up to 5 nodes (4 with directions), and whether it is the smallest of all its relabelings
    for (bool directed : {false, true}) {
        for (int n = 0; n <= (directed ? 4 : 5); n++) {
            vector<pair<int, int>> pairs;
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    if (directed ? i != j : i < j) pairs.push_back({i, j});
            map<pair<int, int>, int> place;
            for (size_t i = 0; i < pairs.size(); i++) place[pairs[i]] = (int)i;
            vector<char> least(1 << pairs.size(), 1);
            vector<int> order(n);
            iota(order.begin(), order.end(), 0);
            do {
                for (int graph = 0; graph < 1 << pairs.size(); graph++) {
                    int moved = 0;
                    for (size_t i = 0; i < pairs.size(); i++) {
                        int a = order[pairs[i].first], b = order[pairs[i].second];
                        if (!directed && a > b) swap(a, b);
                        moved |= (graph >> i & 1) << place[{a, b}];
                    }
                    if (moved < graph) least[graph] = 0;
                }
            } while (next_permutation(order.begin(), order.end()));
            CHECK_EQUAL(term(directed ? 273 : 88, n).to_string(), std::to_string(count(least.begin(), least.end(), 1)));
        }
    }
    const vector<Num> connected = find_native(1349)->list(40, no_limits), all = find_native(88)->list(40, no_limits);
    const vector<BigInt> together = multisets(connected, 40);
    for (int n = 0; n <= 40; n++) CHECK(Num(together[n]) == all[n]);

    for (int n = 0; n <= 3; n++) {  // every function of n switches
        const int settings = 1 << n;
        ll classes = 0;
        for (int f = 0; f < 1 << settings; f++) {
            bool least = true;
            vector<int> order(n);
            iota(order.begin(), order.end(), 0);
            do {
                int moved = 0;
                for (int s = 0; s < settings; s++) {
                    int t = 0;
                    for (int i = 0; i < n; i++) t |= (s >> i & 1) << order[i];
                    moved |= (f >> s & 1) << t;
                }
                least = least && moved >= f;
            } while (next_permutation(order.begin(), order.end()));
            classes += least;
        }
        CHECK_EQUAL((term(612, n) * 2).to_string(), std::to_string(classes));
    }
}

static void test_constants() {
    const int DIGITS = 1500;
    const BigInt one = big_pow(10, DIGITS + 20, no_limits);
    auto inverse_tangent = [&](ll x) {  // of 1 / x
        BigInt sum, power = one / x;
        for (ll k = 1; !power.is_zero(); k += 2, power /= x * x) sum += k % 4 == 1 ? power / k : -(power / k);
        return sum;
    };
    BigInt e, part = one;
    for (ll k = 1; !part.is_zero(); k++) e += part, part /= k;
    auto check_digits = [&](int id, const BigInt &value) {
        vector<Num> digits;
        for (char c : value.to_string().substr(0, DIGITS)) digits.push_back(c - '0');
        const vector<Num> listed = find_native(id)->list(DIGITS, no_limits);
        for (int i = 0; i < DIGITS; i++) CHECK(listed[i] == digits[i]);
        for (int n = 1; n <= DIGITS; n += n < 200 ? 1 : 100) CHECK(term(id, n) == digits[n - 1]);
    };
    check_digits(796, inverse_tangent(5) * 16 - inverse_tangent(239) * 4);  // Machin
    check_digits(1113, e);
    check_digits(1622, one * term(45, 8001).to_big() / term(45, 8000).to_big());  // two Fibonacci numbers in a row
    for (int n = 763; n <= 768; n++) CHECK(term(796, n) == Num(9));  // six in a row, the "Feynman point"
}

static void test_limits() {
    auto fails = [](int id, const string &n) {
        Limits limits;
        try {
            compute_native(*find_native(id), Num(n), limits);
            return false;
        }
        catch (const EvalError &error) {
            return error.kind == Failure::TooLarge;
        }
    };
    for (const NativeSequence &sequence : native_sequences())  // refused with a message, instead of a wrong value
        if (sequence.largest) CHECK(fails(sequence.id, (Num(*sequence.largest) + 1).to_string()));
    for (int id : {31, 29, 1037, 48, 5588, 612, 58, 6894, 2658, 1699, 312, 169, 272})
        for (const string &n : vector<string>{"100000000", "1000000000000000000", "1" + string(30, '0')}) {
            CHECK(fails(id, n));
        }
    for (int id : {1147, 6882, 1405, 1700, 1764, 5036, 3418}) CHECK(fails(id, "6000000"));
    CHECK(fails(5130, "5000"));
    for (int id : {7318, 8279, 49310}) CHECK(fails(id, "500000000900000000"));
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_factor_functions, test_factor_functions_2, test_number_searches, test_large_searches,
                                   test_self_describing, test_digits, test_products, test_two_term_recurrences, test_other_recurrences,
                                   test_partitions, test_series, test_triangles, test_fractions, test_necklaces, test_trees,
                                   test_hanging_trees, test_graphs, test_constants, test_limits};
    const size_t part = argc == 3 ? stoul(argv[1]) : 0, parts = argc == 3 ? stoul(argv[2]) : 1;
    for (size_t i = part; i < tests.size(); i += parts) tests[i]();
    return test_result();
}
