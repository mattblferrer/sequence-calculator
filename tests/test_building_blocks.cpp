// The sequences of step P8.2, which many others build on, against direct calculations from their definitions, further than
// the OEIS entries go, and against known values or a second method for large n. The comparison with the published terms is
// in tools/check_native.cpp.

#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

static const ll LARGEST = 9223372036854775807;  // 7^2 73 127 337 92737 649657
static const ll LARGEST_PRIME = 9223372036854775783;  // below 2^63

static string text(int id, const Num &n) { return term(id, n).to_string(); }

static map<ll, int> exponents_of(ll n) {
    map<ll, int> exponents;
    for (ll p : prime_factors_of(n)) exponents[p]++;
    return exponents;
}

static bool any_square_divides(ll n, int power) {  // or cube, ...
    for (ll d = 2; d * d <= n; d++) {
        ll rest = n;
        int times = 0;
        for (; rest % d == 0; rest /= d) times++;
        if (times >= power) return true;
    }
    return false;
}

static ll next_prime_after(ll n) {
    do n++; while (!prime(n));
    return n;
}

static ll prime_before(ll n) {  // 1 for n = 2
    do n--; while (n > 1 && !prime(n));
    return n;
}

static vector<ll> primes_below(ll n) {
    vector<ll> primes;
    for (ll p = 2; p < n; p++)
        if (prime(p)) primes.push_back(p);
    return primes;
}

static void test_prime_factors() {
    const ll LAST = 1500;
    check_function(10051, LAST, [](ll n) { return prime(n); });
    check_function(32742, LAST, [](ll n) { return n == 1 ? 1 : divisors_of(n).rbegin()[1]; });
    check_function(1414, LAST, [](ll n) {
        const vector<ll> factors = prime_factors_of(n);
        return accumulate(factors.begin(), factors.end(), 0LL);
    });
    check_function(8472, LAST, [](ll n) { return divisor_total(n, [](ll d) { return prime(d) ? d : 0; }); });
    check_function(51903, LAST, [](ll n) {
        int most = 0;
        for (auto [p, e] : exponents_of(n)) most = max(most, e);
        return most;
    });
    map<vector<int>, ll> first;  // the first number with these exponents
    check_function(46523, LAST, [&](ll n) {
        vector<int> signature;
        for (auto [p, e] : exponents_of(n)) signature.push_back(e);
        sort(signature.begin(), signature.end());
        return first.try_emplace(signature, n).first->second;
    });
    check_function(51953, LAST, [](ll n) {
        ll shared = 0;
        for (ll k = 1; k <= n; k++) shared += gcd(k, n) > 1;
        return shared;
    });
    check_function(33879, LAST, [](ll n) { return 2 * n - divisor_total(n, [](ll d) { return d; }); });
    check_function(7955, LAST, [](ll n) -> Num {
        Num product = 1;
        for (ll d : divisors_of(n)) product = product * d;
        return product;
    });
    check_function(48673, LAST, [](ll n) -> Num {
        Num product = 1;
        for (ll p : prime_factors_of(n)) product = product * next_prime_after(p);
        return (product + 1) / 2;
    });
    ll pairs = 0;
    check_function(6218, 3000, [&](ll n) { return pairs += n ? (ll)divisors_of(n).size() : 0; });
    check_function(7814, LAST, [](ll n) { return exponents_of(n)[2]; });
    check_function(7949, 3000, [](ll n) { return exponents_of(n)[3]; });
    check_function(53669, 2400, [](ll n) {
        ll p = 2;
        while (n % p == 0) p = next_prime_after(p);
        return p;
    });

    CHECK_EQUAL(text(10051, LARGEST_PRIME), "1");
    CHECK_EQUAL(text(10051, LARGEST), "0");
    CHECK_EQUAL(text(32742, LARGEST), "1317624576693539401");
    CHECK_EQUAL(text(32742, LARGEST_PRIME), "1");
    CHECK_EQUAL(text(1414, LARGEST), std::to_string(7 + 7 + 73 + 127 + 337 + 92737 + 649657));
    CHECK_EQUAL(text(8472, LARGEST), std::to_string(7 + 73 + 127 + 337 + 92737 + 649657));
    CHECK_EQUAL(text(51903, 1LL << 62), "62");
    CHECK_EQUAL(text(46523, LARGEST), std::to_string(4 * 3 * 5 * 7 * 11 * 13));
    CHECK_EQUAL(text(51953, LARGEST_PRIME), "1");
    CHECK_EQUAL(text(33879, LARGEST_PRIME), std::to_string(LARGEST_PRIME - 1));
    CHECK_EQUAL(text(7955, 1LL << 62), big_pow(2, 62 * 63 / 2, no_limits).to_string());
    CHECK_EQUAL(text(48673, 1000000007), "500000005");
    // A057494
    CHECK_EQUAL(text(6218, 1000000), "13970034");
    CHECK_EQUAL(text(6218, 1000000000000000), "34693207724724246");
    const BigInt big = big_pow(3, 700, no_limits) * big_pow(2, 1500, no_limits);
    CHECK_EQUAL(text(7814, big), "1500");
    CHECK_EQUAL(text(7949, big), "700");
    CHECK_EQUAL(text(53669, big), "5");
    CHECK_EQUAL(text(53669, term(2110, 200)), std::to_string(term(40, 201).small()));
}

static void test_prime_indices() {
    const ll LAST = 600;
    auto indices = [](ll n) {
        vector<ll> found;
        for (ll p : prime_factors_of(n)) found.push_back(prime_index(p));
        return found;
    };
    check_function(61395, LAST, [&](ll n) { return n == 1 ? 0 : indices(n).back(); });
    check_function(55396, LAST, [&](ll n) { return n == 1 ? 0 : indices(n)[0]; });
    check_function(49084, LAST, [&](ll n) { return prime(n) ? prime_index(n) : 0; });
    vector<Num> logs{0, 0}, primorial_logs{0, 0}, unary{0, 0};  // from smaller numbers, for n = 0, 1, ...
    vector<BigInt> conjugate{0, 1};
    const vector<ll> primes = primes_below(LAST + 100);
    for (ll n = 2; n <= LAST; n++) {
        const vector<ll> k = indices(n);
        const ll p = prime_factors_of(n)[0];
        Num primorial = 1;
        for (ll q : primes)
            if (q < p) primorial = primorial * q;
        logs.push_back(logs[n / p] + big_pow(2, k[0] - 1, no_limits));
        primorial_logs.push_back(primorial_logs[n / p] + primorial);
        // A156552, "Formula": a(2n) = 1 + 2 a(n), a(2n + 1) = 2 a(m), where m has the prime before each prime of 2n + 1
        ll smaller = 1;
        for (ll q : prime_factors_of(n)) smaller *= n % 2 ? prime_before(q) : 1;
        unary.push_back(n % 2 ? unary[smaller] * 2 : unary[n / 2] * 2 + 1);
        BigInt product = 1;  // draws the partition as rows of dots, and counts the dots in each column
        for (ll column = 1; column <= k.back(); column++) {
            ll dots = 0;
            for (ll row : k) dots += row >= column;
            product *= primes[dots - 1];
        }
        conjugate.push_back(product);
    }
    check_function(48675, LAST, [&](ll n) { return logs[n]; });
    check_function(276085, LAST, [&](ll n) { return primorial_logs[n]; });
    check_function(156552, LAST, [&](ll n) { return unary[n]; });
    check_function(122111, LAST, [&](ll n) -> Num { return conjugate[n]; });

    CHECK_EQUAL(text(61395, 2 * 1000000007LL), "50847535");  // pi(10^9) = 50847534, and this is the next prime
    CHECK_EQUAL(text(55396, 3 * 1000000007LL), "2");
    CHECK_EQUAL(text(49084, 1000000007), "50847535");
    CHECK_EQUAL(text(49084, 1000000006), "0");
    for (ll n : {1234567, 7654320, 9999991}) {
        CHECK(term(5940, term(156552, n) + 1) == Num(n));  // these two are inverses
        CHECK(term(276086, term(276085, 30030 * n % 9973 + 1)) == Num(30030 * n % 9973 + 1));  // and these
    }
    for (ll n : {720720, 5040, 9699690}) CHECK(term(122111, term(122111, n)) == Num(n));  // and this is its own
}

static void test_multiplicative() {
    const ll LAST = 1500;
    auto unitary = [](ll n, const function<ll(ll)> &f) {
        return divisor_total(n, [&](ll d) { return gcd(d, n / d) == 1 ? f(d) : 0; });
    };
    auto from_factors = [](const function<Num(ll p)> &f) {  // completely multiplicative
        return [f](ll n) {
            Num product = 1;
            for (ll p : prime_factors_of(n)) product = product * f(p);
            return product;
        };
    };
    check_function(7913, LAST, [](ll n) {
        ll m = 1;
        for (ll r = 1; r * r <= n; r++)
            if (n % (r * r) == 0) m = n / (r * r);
        return m;
    });
    check_function(8836, LAST, [](ll n) { return prime_factors_of(n).size() % 2 ? -1 : 1; });
    check_function(8966, LAST, [](ll n) { return !any_square_divides(n, 2); });
    check_function(34444, LAST, [&](ll n) { return unitary(n, [](ll) { return 1; }); });
    check_function(34448, LAST, [&](ll n) { return unitary(n, [](ll d) { return d; }); });
    check_function(47994, LAST, [&](ll n) {  // the k whose largest divisor that is a unitary divisor of n is 1
        const vector<ll> divisors = divisors_of(n);
        ll count = 0;
        for (ll k = 1; k <= n; k++) {
            bool only_1 = true;
            for (ll d : divisors) only_1 = only_1 && (d == 1 || k % d != 0 || gcd(d, n / d) != 1);
            count += only_1;
        }
        return count;
    });
    check_function(48250, LAST, [](ll n) {
        return divisor_total(n, [](ll d) { return any_square_divides(d, 2) ? 0 : d; });
    });
    vector<ll> inverse{0};  // the sum of phi(d) a(n / d) is 1 for n = 1 and 0 for other n
    for (ll n = 1; n <= LAST; n++) {
        ll sum = n == 1;
        for (ll d : divisors_of(n)) {
            ll phi = 0;
            for (ll k = 1; k <= d; k++) phi += gcd(k, d) == 1;
            if (d > 1) sum -= phi * inverse[n / d];
        }
        inverse.push_back(sum);
    }
    check_function(23900, LAST, [&](ll n) { return inverse[n]; });
    check_function(64989, LAST, from_factors([](ll p) -> Num { return prime_before(p); }));
    check_function(108951, 700, from_factors([](ll p) -> Num {
        Num product = 1;
        for (ll q = 2; q <= p; q++)
            if (prime(q)) product = product * q;
        return product;
    }));

    CHECK_EQUAL(text(7913, LARGEST), std::to_string(LARGEST / 49));
    CHECK_EQUAL(text(8836, LARGEST), "-1");
    CHECK_EQUAL(text(8966, LARGEST), "0");
    CHECK_EQUAL(text(34444, LARGEST), "64");
    CHECK_EQUAL(text(34448, LARGEST_PRIME), std::to_string(LARGEST_PRIME + 1));
    CHECK_EQUAL(text(47994, 1LL << 62), std::to_string((1LL << 62) - 1));
    CHECK_EQUAL(text(48250, LARGEST), (BigInt(8 * 74 * 128 * 338LL) * BigInt(92738LL * 649658)).to_string());
    CHECK_EQUAL(text(23900, LARGEST_PRIME), std::to_string(1 - LARGEST_PRIME));
    CHECK_EQUAL(text(64989, 1000000009), "1000000007");
    CHECK(term(108951, 7919) == term(2110, 1000));  // the 1000th prime
}

static void test_digits() {
    const ll LAST = 3000;
    vector<string> binary{"0"};
    for (ll n = 1; n <= 40000; n++) binary.push_back((n == 1 ? "" : binary[n / 2]) + char('0' + n % 2));
    auto ones = [&](ll n) -> ll { return count(binary[n].begin(), binary[n].end(), '1'); };
    check_function(523, LAST, [&](ll n) { return (ll)binary[n].size() - 1; });
    check_function(23416, LAST, [&](ll n) { return (ll)binary[n].size() - ones(n); });
    check_function(5187, LAST, [](ll n) {
        ll sum = 0;
        for (; n > 0; n /= 2) sum += n;
        return sum;
    });
    vector<ll> gray{0};  // the first half, then the same backward with one more digit
    for (ll half = 1; half <= LAST; half *= 2)
        for (ll i = half; i-- > 0;) gray.push_back(gray[i] + half);
    check_function(3188, LAST, [&](ll n) { return gray[n]; });
    vector<Num> reversed;
    for (ll low = 1; low <= LAST; low *= 2)
        for (ll n = 2 * low - 1; n >= low; n--) reversed.push_back(n);
    check_terms(54429, reversed);
    check_function(7953, LAST, [](ll n) {
        ll sum = 0;
        for (; n > 0; n /= 10) sum += n % 10;
        return sum;
    });
    check_function(55642, LAST, [](ll n) { return n < 10 ? 1 : n < 100 ? 2 : n < 1000 ? 3 : 4; });
    check_function(4086, LAST, [](ll n) {
        ll result = 0;
        for (; n > 0; n /= 10) result = result * 10 + n % 10;
        return result;
    });
    check_function(7088, LAST, [&](ll n) { return Num(binary[n]); });

    const vector<ll> primes = primes_below(200);
    vector<Num> squarefree{1}, doudna{0, 1}, mirrored{1, 2};
    for (size_t k = 0; squarefree.size() <= LAST; k++)  // each prime doubles the list
        for (size_t i = 0, size = squarefree.size(); i < size; i++) squarefree.push_back(squarefree[i] * primes[k]);
    check_function(19565, LAST, [&](ll n) { return squarefree[n]; });
    auto shifted = [](const Num &value) {  // the next prime in place of each prime
        Num product = 1;
        for (ll p : prime_factors_of(value.small())) product = product * next_prime_after(p);
        return product;
    };
    // "Formula" in the entries: a(2n) = 2 a(n) and a(2n - 1) = shifted a(n), and for the other one a(2n) = 2 a(n) and a(2n +
    // 1) = shifted a(n)
    for (ll n = 2; n <= 1024; n++) {
        doudna.push_back(n % 2 ? shifted(doudna[(n + 1) / 2]) : doudna[n / 2] * 2);
        mirrored.push_back(n % 2 ? shifted(mirrored[n / 2]) : mirrored[n / 2] * 2);
    }
    check_function(5940, 1024, [&](ll n) { return doudna[n]; });
    check_function(163511, 1024, [&](ll n) { return mirrored[n]; });
    vector<ll> counter(10);  // counts up in primorial base
    check_function(276086, LAST, [&](ll n) {
        if (n > 0) {
            size_t k = 0;
            for (; counter[k] == primes[k] - 1; k++) counter[k] = 0;
            counter[k]++;
        }
        Num product = 1;
        for (size_t k = 0; k < counter.size(); k++) product = product * big_pow(primes[k], counter[k], no_limits);
        return product;
    });
    check_search(14486, 0, 40000, [&](ll n) {
        ll open = 0;
        for (char c : n == 0 ? "" : binary[n]) {
            open += c == '1' ? 1 : -1;
            if (open < 0) return false;
        }
        return open == 0;
    });

    const Num power = big_pow(2, 500, no_limits), ten = big_pow(10, 50, no_limits);
    CHECK_EQUAL(text(523, power), "500");
    CHECK_EQUAL(text(523, power - 1), "499");
    CHECK_EQUAL(text(23416, power + 1), "499");
    CHECK_EQUAL(text(5187, power), (power * 2 - 1).to_string());
    CHECK_EQUAL(text(3188, power), (power + power / 2).to_string());
    CHECK_EQUAL(text(54429, power), (power * 2 - 1).to_string());
    CHECK_EQUAL(text(7953, ten - 1), "450");
    CHECK_EQUAL(text(55642, ten), "51");
    CHECK_EQUAL(text(55642, ten - 1), "50");
    CHECK_EQUAL(text(4086, ten * 12), "21");
    CHECK_EQUAL(text(7088, power + 1), "1" + string(499, '0') + "1");
    CHECK_EQUAL(text(19565, power * 2 - 1), text(2110, 501));  // all of the first 501 primes
    CHECK_EQUAL(text(276086, term(2110, 300)), text(40, 301));
    CHECK_EQUAL(text(276086, term(2110, 30) - 1).substr(0, 1), "1");
    // the last one with 2k digits is 1...10...0, and the next one 1010...10
    const Num half = big_pow(2, 35, no_limits);
    Num words = 0;
    for (int k = 0; k <= 35; k++) words = words + term(108, k);
    CHECK_EQUAL(text(14486, words - 1), (half * (half - 1)).to_string());
    CHECK_EQUAL(text(14486, words), ((half * half * 4 - 1) / 3 * 2).to_string());
}

static void test_primes() {
    const vector<ll> primes = primes_below(20000);  // 2262 of them
    const ll LAST = 2000;
    check_function(1223, LAST, [&](ll n) { return primes[n] - primes[n - 1]; });
    check_function(1248, LAST, [&](ll n) { return primes[n - 1] * primes[n - 1]; });
    check_function(6093, LAST, [&](ll n) { return primes[n - 1] - 1; });
    check_function(8578, LAST, [&](ll n) { return n == 1 ? 1 : primes[n - 2]; });
    ll sum = 0;
    check_function(7504, LAST, [&](ll n) { return n ? sum += primes[n - 1] : 0; });
    check_function(151800, LAST, next_prime_after);
    Num product = 1;
    check_function(34386, LAST, [&](ll n) { return product = prime(n) ? product * n : product; });
    check_search(2144, 1, 20000, [](ll n) { return n % 4 == 1 && prime(n); });
    check_search(1359, 1, 20000, [](ll n) { return prime(n) && prime(n + 2); });

    // the largest known gap below 4 * 10^9 is 336, after 3842610773 (A002386 and A005250)
    const Num before_gap = term(720, 3842610773);
    CHECK_EQUAL(text(1223, before_gap), "336");
    CHECK_EQUAL(text(1248, before_gap), (BigInt(3842610773LL) * BigInt(3842610773LL)).to_string());
    CHECK_EQUAL(text(6093, before_gap), "3842610772");
    CHECK_EQUAL(text(8578, before_gap + 1), "3842610773");
    CHECK_EQUAL(text(151800, 3842610773), std::to_string(3842610773 + 336));
    // the primes below 10^k: A006880 of them, and their sum is A046731
    CHECK_EQUAL(text(7504, 78498), "37550402023");
    CHECK_EQUAL(text(7504, 455052511), "2220822432581729238");
    CHECK_EQUAL(text(7504, 4118054813), "201467077743744681014");  // more than 64 bits
    CHECK(term(34386, 7920) == term(2110, 1000));
    check_count(2144, 332180, 10000000);  // A091098
    check_count(2144, 25423491, 1000000000);
    check_count(1359, 58980, 10000000);  // A007508
}

static void test_searches() {
    const ll BOUND = 5000;
    check_search(13929, 1, BOUND, [](ll n) { return any_square_divides(n, 2); });
    check_search(4709, 1, BOUND, [](ll n) { return !any_square_divides(n, 3); });
    auto all_exponents = [](ll n, const function<bool(int)> &fits) {
        for (auto [p, e] : exponents_of(n))
            if (!fits(e)) return false;
        return true;
    };
    check_search(268335, 1, BOUND, [&](ll n) { return all_exponents(n, [](int e) { return e % 2 == 1; }); });
    check_search(1694, 1, 20000, [&](ll n) { return all_exponents(n, [](int e) { return e >= 2; }); });
    check_search(1597, 1, 20000, [&](ll n) {
        int common = 0;
        for (auto [p, e] : exponents_of(n)) common = gcd(common, e);
        return common != 1;
    });
    check_search(50376, 1, BOUND, [](ll n) {
        const map<ll, int> exponents = exponents_of(n);
        return exponents.size() == 1 && __builtin_popcount(exponents.begin()->second) == 1;
    });

    check_count(13929, 1000000000000 - 607927102274, 1000000000000);  // A071172
    check_count(4709, 831907372522, 1000000000000);                   // A160112
    check_count(1694, 2158391, 1000000000000);                        // A118896
    check_count(1694, 217004842, 10000000000000000);
    check_count(1597, 1010196, 1000000000000);                        // A070428
    check_count(1597, 100216745, 10000000000000000);
    ll fermi_dirac = 0;
    for (ll x : {1000000000, 31622, 177, 13, 3}) fermi_dirac += term(720, x).small();  // 10^9 and its square roots
    check_count(50376, fermi_dirac, 1000000000);
    const ll LARGE = 3000000;  // a second sieve: takes out the numbers where p^2, p^4, ... is the exact power of p
    vector<char> odd(LARGE + 1, 1);
    for (ll p = 2; p * p <= LARGE; p++) {
        if (!prime(p)) continue;
        bool even = true;
        for (ll q = p * p; q <= LARGE; q *= p, even = !even)
            for (ll m = q; m <= LARGE; m += q)
                if (m / q % p != 0 && even) odd[m] = 0;
    }
    check_count(268335, accumulate(odd.begin() + 1, odd.end(), 0LL), LARGE);

    vector<BigInt> smooth;  // 2^i 3^j up to 2^300, in order
    const BigInt bound = big_pow(2, 300, no_limits);
    for (BigInt three = 1; three <= bound; three *= 3)
        for (BigInt value = three; value <= bound; value *= 2) smooth.push_back(value);
    sort(smooth.begin(), smooth.end());
    check_terms(3586, {smooth.begin(), smooth.end()});
    for (ll n : {1000000, 30000000}) {  // counts those up to a(n), with exact logarithms
        const BigInt value = term(3586, n).to_big();
        ll counted = 0;
        for (BigInt rest = value; !rest.is_zero(); rest /= 3) counted += big_log(rest, 2, no_limits) + 1;
        CHECK_EQUAL(counted, n);
    }
}

static void test_highly_composite() {
    // all products of powers of 2, 3, 5, ... with exponents that never rise, which is where the records are
    const Num bound = big_pow(10, 32, no_limits);
    const vector<ll> primes = primes_below(120);
    vector<pair<Num, ll>> products;
    auto add = [&](auto &self, const Num &product, ll divisors, size_t k, int most) -> void {
        products.push_back({product, divisors});
        Num next = product * primes[k];
        for (int e = 1; e <= most && next <= bound; e++, next = next * primes[k]) {
            self(self, next, divisors * (e + 1), k + 1, e);
        }
    };
    add(add, 1, 1, 0, 200);
    sort(products.begin(), products.end());
    vector<Num> records;
    ll most = 0;
    for (auto &[number, divisors] : products)
        if (divisors > most) most = divisors, records.push_back(number);
    CHECK(records.size() > 200);
    const vector<Num> listed = find_native(2182)->list((ll)records.size(), no_limits);
    for (size_t i = 0; i < records.size(); i++) CHECK_EQUAL(listed[i].to_string(), records[i].to_string());
    for (size_t i = 0; i < records.size(); i += 20) CHECK(term(2182, (ll)i + 1) == records[i]);
}

static void test_formulas() {
    const ll LAST = 2000;
    check_function(196, LAST, [](ll n) {
        ll squares = 0;
        for (ll k = 1; k <= n; k++) squares += k * k <= n;
        return squares;
    });
    set<ll> squares, triangular;
    for (ll k = 0; k <= 100; k++) squares.insert(k * k), triangular.insert(k * (k + 1) / 2);
    check_function(10052, LAST, [&](ll n) { return (ll)squares.count(n); });
    check_function(10054, LAST, [&](ll n) { return (ll)triangular.count(n); });
    vector<Num> repeated, from_0;
    for (ll k = 0; k <= 60; k++) from_0.insert(from_0.end(), k + 1, k), repeated.insert(repeated.end(), k, k);
    check_terms(3056, from_0);
    check_terms(2024, repeated);
    vector<Num> lower, upper;  // Wythoff's game: the smallest number not used yet, and that plus n
    set<ll> used;
    for (ll n = 1, least = 1; n <= LAST; n++) {
        while (used.count(least)) least++;
        lower.push_back(least), upper.push_back(least + n);
        used.insert({least, least + n});
    }
    check_terms(201, lower);
    check_terms(1950, upper);
    const Num big = big_pow(10, 40, no_limits) + BigInt(123456789), square = big * big;
    CHECK(term(196, square) == big && term(196, square - 1) == big - 1);
    CHECK(term(10052, square) == Num(1) && term(10052, square + 1) == Num(0));
    const Num triangle = big * (big + 1) / 2;
    CHECK(term(10054, triangle) == Num(1) && term(10054, triangle - 1) == Num(0));
    CHECK(term(3056, triangle) == big && term(3056, triangle - 1) == big - 1);
    CHECK(term(2024, triangle) == big && term(2024, triangle + 1) == big + 1);
    const Num a = term(201, big), x = a * 2 - big;  // a <= big phi < a + 1, without square roots
    CHECK(x * x <= square * 5 && square * 5 < (x + 2) * (x + 2));
    CHECK(term(1950, big) == a + big);

    BigInt factorial = 1, superfactorial = 1, arrangements = 1, catalans = 0, power = 1;
    vector<BigInt> trees{1}, pairs{1};  // t = 1 + x t^4, and t^2
    for (int n = 0; n <= 120; n++) {
        if (n > 0) {
            factorial *= n;
            superfactorial = superfactorial * factorial;
            power = power * big_pow(2, n - 1, no_limits);
            BigInt tree, pair;
            for (int i = 0; i < n; i++) tree += pairs[i] * pairs[n - 1 - i];
            trees.push_back(tree);
            for (int i = 0; i <= n; i++) pair += trees[i] * trees[n - i];
            pairs.push_back(pair);
        }
        BigInt chosen, top;  // n! / k! summed up; the sum of n! / k
        for (int k = 0; k <= n; k++) {
            chosen += factorial / product_range(1, k, no_limits);
            if (k > 0) top += factorial / k;
        }
        catalans += pascal_row(2 * n)[n] / (n + 1);
        CHECK(term(178, n) == Num(superfactorial));
        CHECK(term(6125, n) == Num(power));
        CHECK(term(2293, n) == Num(trees[n]));
        CHECK(term(522, n) == Num(chosen));
        CHECK(term(14137, n) == Num(catalans));
        CHECK(term(14138, n) == Num(catalans - BigInt(1)));
        const BigInt half = product_range(1, n / 2, no_limits);
        CHECK(term(56040, n) == Num(factorial / half / half));
        if (n == 0) continue;
        const BigInt common = big_gcd(top, factorial, no_limits);
        CHECK(term(1008, n) == Num(top / common));
        CHECK(term(2805, n) == Num(factorial / common));
    }
    // H(2n) - H(n) is the sum of 1 / (n + k), and also that of (-1)^(k + 1) / k up to 2n
    const BigInt a1 = term(1008, 5000).to_big(), b1 = term(2805, 5000).to_big(), b2 = term(2805, 10000).to_big();
    CHECK(big_gcd(a1, b1, no_limits) == BigInt(1));
    const BigInt a2 = term(1008, 10000).to_big(), lcm = term(3418, 10000).to_big();
    BigInt sum;
    for (ll k = 1; k <= 10000; k++) sum += k % 2 ? lcm / k : -(lcm / k);
    CHECK((a2 * b1 - a1 * b2) * lcm == sum * b1 * b2);
}

static void test_step_by_step() {
    vector<ll> recaman{0}, ekg{1, 2}, conway{0, 1, 1};
    set<ll> used{0};
    for (ll n = 1; n <= 3000; n++) {
        const ll down = recaman.back() - n;
        recaman.push_back(down > 0 && !used.count(down) ? down : recaman.back() + n);
        used.insert(recaman.back());
    }
    check_terms(5132, {recaman.begin(), recaman.end()});
    used = {1, 2};
    while (ekg.size() < 1500) {
        ll next = 2;
        while (used.count(next) || gcd(next, ekg.back()) == 1) next++;
        used.insert(next);
        ekg.push_back(next);
    }
    check_terms(64413, {ekg.begin(), ekg.end()});
    for (ll n = 3; n <= 5000; n++) conway.push_back(conway[conway[n - 1]] + conway[n - conway[n - 1]]);
    check_function(4001, 5000, [&](ll n) { return conway[n]; });
    CHECK_EQUAL(text(4001, 1 << 20), std::to_string(1 << 19));  // Conway: a(2^k) = 2^(k - 1)
    // Lagarias, Rains and Sloane: before and after an odd prime p in the EKG sequence come 2p and 3p
    const vector<Num> terms = find_native(64413)->list(200000, no_limits);
    for (size_t i = 10; i + 1 < terms.size(); i++)
        if (terms[i].is_odd() && prime(terms[i].small())) CHECK(terms[i - 1] == terms[i] * 2 && terms[i + 1] == terms[i] * 3);
}

// compares all terms from one calculation, and only some that are computed alone, as each takes about as long
static void check_list(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK(listed.size() == expected.size());
    for (size_t i = 0; i < expected.size(); i++) CHECK_EQUAL(listed.at(i).to_string(), expected[i].to_string());
    for (size_t i = expected.size(); i > 0; i /= 2)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i - 1).to_string(), expected[i - 1].to_string());
}

// RC-1: recurrences straight from their definitions
static void test_recurrences() {
    // A002987 by trying every number, as long as they are small, and later the congruences with all earlier terms
    vector<Num> congruent{1, 2};
    for (ll n = 3; n <= 17; n++) {
        for (ll m = 1;; m++) {
            bool fits = true;
            for (ll k = 1; k < n && fits; k++) fits = (congruent[(size_t)k - 1] - Num(m)) % Num(n - k) == Num(0);
            if (!fits) continue;
            congruent.push_back(m);
            break;
        }
    }
    check_terms(2987, congruent);
    const vector<Num> longer = find_native(2987)->list(400, no_limits);
    Num multiple = 1;  // the lcm of 1, ..., n - 1. Up to there is only one such number, so it is the smallest
    for (ll n = 3; n <= 400; n++) {
        multiple = multiple * Num((n - 1) / gcd((multiple % Num(n - 1)).small(), n - 1));
        const Num &value = longer[(size_t)n - 1];
        for (ll k = 1; k < n; k++) CHECK((value - longer[(size_t)k - 1]) % Num(n - k) == Num(0));
        CHECK(value > Num(0) && value <= multiple);
    }

    vector<BigInt> sums{0, 1}, matchings{0}, odd{1};
    for (ll n = 1; n < 2500; n++) {
        BigInt next = 1;
        for (ll k = 1; k <= n; k++) next += sums[(size_t)(n / k)];
        sums.push_back(next);
    }
    check_list(3318, {sums.begin() + 1, sums.end()});

    for (ll n = 1; n <= 350; n++) {
        odd.push_back(odd.back() * (2 * n - 1));
        BigInt next = odd.back() * n;
        for (ll k = 1; k < n; k++) next -= matchings[(size_t)k] * odd[(size_t)(n - k)];
        matchings.push_back(next);
    }
    check_list(4208, {matchings.begin() + 1, matchings.end()});

    vector<BigInt> goldbach{1, 0, -1};
    for (ll n = 3; n <= 1300; n++) {
        BigInt next = -goldbach[(size_t)n - 2];
        for (ll p = 3; p <= n; p++)
            if (prime(p)) next += goldbach[(size_t)(n - p)];
        goldbach.push_back(next);
    }
    check_list(2121, {goldbach.begin(), goldbach.end()});

    // A003687: a(n + 1) = a(n) - a(1) a(2) ... a(n - 1)
    vector<BigInt> coprime{1, 2};
    BigInt product = 1;
    for (size_t n = 1; n < 30; n++) {
        coprime.push_back(coprime[n] - product);
        product *= coprime[n];
    }
    check_function(3687, 30, [&](ll n) { return Num(coprime[(size_t)n]); });

    for (int power : {5, 6}) {
        vector<BigInt> a{0, 1, 1};
        for (size_t n = 3; n <= 9; n++) a.push_back((big_pow(a[n - 1], power, no_limits) + BigInt(1)) / a[n - 2]);
        check_function(power == 5 ? 3820 : 3821, 9, [&](ll n) { return Num(a[(size_t)n]); });
    }

    // every pair of earlier terms, for every number
    for (int ways : {2, 3}) {
        vector<ll> a;
        for (ll m = 1; m <= 2 * ways; m++) a.push_back(m);
        for (ll m = a.back() + 1; a.size() < 400; m++) {
            int found = 0;
            for (size_t i = 0; i < a.size(); i++)
                for (size_t j = i + 1; j < a.size(); j++) found += a[i] + a[j] == m;
            if (found == ways) a.push_back(m);
        }
        check_list(ways == 2 ? 3044 : 3045, {a.begin(), a.end()});
    }
    vector<ll> steps{1, 2};
    set<ll> differences{1};
    while (steps.size() < 1500) {
        ll step = 1;
        while (differences.count(step)) step++;
        for (ll earlier : steps) differences.insert(steps.back() + step - earlier);
        steps.push_back(steps.back() + step);
    }
    check_list(4978, {steps.begin(), steps.end()});
}

static void test_triangles() {
    const int ROWS = 60;
    vector<Num> narayana, chebyshev, up, down, divides, products, trinomial, parts, first, second, convolution;
    vector<vector<BigInt>> t(ROWS + 1), p(ROWS + 1), s1(ROWS + 1), s2(ROWS + 1), c(ROWS + 1), tri(ROWS + 1);
    // Dyck paths by peaks: [n][k] of length 2n, from the first return: a hill or a raised path, then the rest
    vector<vector<BigInt>> paths(ROWS + 1, vector<BigInt>(ROWS + 2));
    paths[0][0] = 1;
    for (int n = 1; n <= ROWS / 2; n++)
        for (int inside = 0; inside < n; inside++)
            for (int k = 0; k <= inside; k++)
                for (int rest = 0; rest <= n - 1 - inside; rest++)
                    paths[n][max(k, 1) + rest] += paths[inside][k] * paths[n - 1 - inside][rest];
    for (int n = 0; n <= ROWS; n++) {
        auto at = [](const vector<vector<BigInt>> &table, int row, int column) {
            return row < 0 || column < 0 || column >= (int)table[row].size() ? BigInt() : table[row][column];
        };
        for (int k = 0; k <= n; k++) {
            const bool top = n == 0;
            // T(n) = 2x T(n - 1) - T(n - 2), with T(1) = x
            t[n].push_back(top ? BigInt(1) : n == 1 ? BigInt(k) : at(t, n - 1, k - 1) * 2 - at(t, n - 2, k));
            p[n].push_back(top ? BigInt(1) : at(p, n - 1, k - 1) + (n >= k && k > 0 ? at(p, n - k, k) : BigInt()));
            s1[n].push_back(top ? BigInt(1) : at(s1, n - 1, k - 1) - at(s1, n - 1, k) * (n - 1));
            s2[n].push_back(top ? BigInt(1) : at(s2, n - 1, k - 1) + at(s2, n - 1, k) * k);
            BigInt sum = top;
            for (int j = 0; j < n; j++) sum += product_range(1, j, no_limits) * at(c, n - j - 1, k - 1);
            c[n].push_back(sum);
            ll product = 0;
            for (int i = 0; i < 6; i++)
                for (int j = 0; j < 6; j++) product ^= (ll)((k >> i & 1) * ((n - k) >> j & 1)) << (i + j);
            products.push_back(product);
            chebyshev.push_back(t[n][k]), first.push_back(s1[n][k]), second.push_back(s2[n][k]);
            convolution.push_back(c[n][k]);
            if (k == 0) continue;
            up.push_back(k), down.push_back(n - k + 1), divides.push_back(n % k == 0), parts.push_back(p[n][k]);
            if (n <= ROWS / 2) narayana.push_back(paths[n][k]);
        }
        for (int k = 0; k <= 2 * n; k++) {
            tri[n].push_back(n == 0 ? BigInt(1) : at(tri, n - 1, k) + at(tri, n - 1, k - 1) + at(tri, n - 1, k - 2));
            trinomial.push_back(tri[n][k]);
        }
    }
    check_terms(1263, narayana);
    check_terms(53120, chebyshev);
    check_terms(2260, up);
    check_terms(4736, down);
    check_terms(51731, divides);
    check_terms(48720, products);
    check_terms(27907, trinomial);
    check_terms(8284, parts);
    check_terms(48994, first);
    check_terms(48993, second);
    check_terms(84938, convolution);

    vector<Num> digits{0}, compositions;
    for (ll n = 1; n <= 600; n++)
        for (ll rest = n; rest > 0; rest /= 2) digits.push_back(rest % 2);
    check_terms(30308, digits);
    auto compose = [&](auto &self, int left, vector<ll> &before) -> void {  // the first part from large to small
        if (left == 0) compositions.insert(compositions.end(), before.begin(), before.end());
        for (int part = left; part > 0; part--) {
            before.push_back(part);
            self(self, left - part, before);
            before.pop_back();
        }
    };
    for (int n = 1; n <= 9; n++) {
        vector<ll> before;
        compose(compose, n, before);
    }
    check_terms(66099, compositions);

    const ll row = 1000000000, start = row * (row + 1) / 2;  // for triangles from 0 on, this row starts there
    CHECK_EQUAL(text(2260, start + 5), "5");
    CHECK_EQUAL(text(4736, start + 5), std::to_string(row - 3));
    CHECK_EQUAL(text(51731, start - row + 5), "1");   // 5 divides 10^9
    CHECK_EQUAL(text(51731, start - row + 7), "0");
    CHECK_EQUAL(text(1263, start - row + 2), std::to_string(row / 2 * (row - 1)));  // binomial(n, 2)
    CHECK_EQUAL(text(53120, start + 2), "-" + (BigInt(row) * BigInt(row / 2)).to_string());  // n^2 / 2 for even n
    CHECK_EQUAL(text(48720, start + 1), std::to_string(row - 1));
    CHECK_EQUAL(text(48720, start + 2), std::to_string(2 * (row - 2)));
    CHECK_EQUAL(text(27907, 50000LL * 50000 + 2), "1250025000");  // binomial(n + 1, 2)
    CHECK_EQUAL(text(8284, 5000LL * 4999 / 2 + 2500), text(41, 2500));  // more than half of n: all partitions of n - k
    CHECK_EQUAL(text(84938, 300 * 301 / 2 + 1), text(142, 299));
    // the numbers below 2^40 have 1 + the sum of k 2^(k - 1) digits, and 40 * 2^39 of them are ones
    const ll places = 1 + 39 * (1LL << 40) + 1;
    CHECK_EQUAL(text(30308, places), "0");  // the first digit of 2^40, from the right
    CHECK_EQUAL(text(30308, places + 40), "1");
    CHECK_EQUAL(text(30308, places + 41), "1");
    CHECK_EQUAL(text(66099, 40 * (1LL << 39) + 1), "41");
    CHECK_EQUAL(text(66099, 40 * (1LL << 39) + 2), "40");
    CHECK_EQUAL(text(66099, 40 * (1LL << 39) + 3), "1");
}

static void test_constants() {
    const int DIGITS = 1200;
    const BigInt one = big_pow(10, DIGITS + 20, no_limits);
    auto check_digits = [&](int id, const BigInt &value) {
        const ll offset = find_native(id)->offset;
        vector<Num> digits;
        for (char c : value.to_string().substr(0, DIGITS)) digits.push_back(c - '0');
        const vector<Num> listed = find_native(id)->list(DIGITS + offset - 1, no_limits);
        for (int i = 0; i < DIGITS; i++) CHECK(listed[i] == digits[i]);
        for (int i = 0; i < DIGITS; i += i < 100 ? 1 : 100) CHECK(term(id, i + offset) == digits[i]);
    };
    // x_(k + 1) = (a x_k + n y_k) / (x_k + a y_k) gets closer to sqrt(n) in each step, with exact fractions
    auto square_root = [&](ll n, ll a) {
        BigInt x = a, y = 1;
        while (y.size() < DIGITS / 2 + 40) {
            BigInt next = x * a + y * n;
            y = x + y * a;
            x = next;
        }
        return one * x / y;
    };
    check_digits(2194, square_root(3, 2));
    check_digits(2163, square_root(5, 2));
    BigInt log_2, zeta_2, zeta_3, catalan;
    BigInt power = one / 2;
    for (ll k = 1; !power.is_zero(); k++, power /= 2) log_2 += power / k;  // the sum of 1 / (k 2^k)
    check_digits(2162, log_2);
    BigInt central = 1;  // binomial(2k, k)
    for (ll k = 1; central < one; k++) {
        central = central * (4 * k - 2) / k;
        zeta_2 += one * 3 / (central * (k * k));                                   // Euler
        zeta_3 += one * (k % 2 ? 5 : -5) / (central * (k * k * k) * 2);            // Apery
    }
    check_digits(13661, zeta_2);
    check_digits(2117, zeta_3);
    central = 1, power = one / 2;  // A006752, "Formula", from Lima: another series than the one in constant_digits.cpp
    for (ll k = 0; !power.is_zero(); k++, power *= -8) {
        if (k > 0) central = central * (4 * k - 2) / k;
        const BigInt part = power * (3 * k + 2) / (BigInt((2 * k + 1) * (2 * k + 1)) * (2 * k + 1) * central * central * central);
        catalan += part;
        if (part.is_zero()) break;
    }
    check_digits(6752, catalan);
    // Euler's constant from the exponential integral: with m = 4096, it is the sum of (-1)^(k + 1) m^k / (k k!) minus
    // log(m), off by less than e^-m. The terms grow to about e^m first, but they are all rounded to the same place.
    const ll m = 4096;
    BigInt gamma, term_k = one;
    for (ll k = 1; !term_k.is_zero(); k++) {
        term_k = term_k * m / k;
        gamma += k % 2 ? term_k / k : -(term_k / k);
    }
    check_digits(1620, gamma - log_2 * 12);
}

// The Glaisher-Kinkelin constant from its definition: 1^1 2^2 ... n^n is about A n^(n^2 / 2 + n / 2 + 1/12) e^(-n^2 / 4). The
// logarithm of the rest is the sum of B(2k + 2) / (2k (2k + 1) (2k + 2) n^(2k)) over k >= 1, with signs, from the formula of
// Euler and Maclaurin.
static void test_glaisher() {
    const int DIGITS = 150, N = 500, TERMS = 45;
    const BigInt one = big_pow(10, DIGITS + 30, no_limits);
    vector<BigInt> logs{0, 0};
    for (ll k = 2; k <= N; k++) {  // log(k) = log(k - 1) + 2 artanh(1 / (2k - 1))
        BigInt sum = logs.back(), power = one * 2 / (2 * k - 1);
        for (ll i = 1; !power.is_zero(); i += 2, power /= (2 * k - 1) * (2 * k - 1)) sum += power / i;
        logs.push_back(sum);
    }
    BigInt log_a;
    for (ll k = 2; k <= N; k++) log_a += logs[k] * k;
    log_a = log_a - logs[N] * (6LL * N * N + 6 * N + 1) / 12 + one * ((ll)N * N / 4);
    // Bernoulli numbers as fractions with the same denominator (2k + 1)!, from the sum of binomial(m + 1, j) B(j) = 0
    vector<BigInt> top, bottom;
    for (int m = 0; m <= 2 * TERMS + 2; m++) {
        BigInt a = m == 0, b = 1;
        for (int j = 0; j < m; j++) {
            a = a * bottom[j] - b * pascal_row(m + 1)[j] * top[j];
            b = b * bottom[j];
            const BigInt common = big_gcd(a, b, no_limits);
            a = a / common, b = b / common;
        }
        if (m > 0) b = b * (m + 1);
        const BigInt common = big_gcd(a, b, no_limits);
        top.push_back(a / common), bottom.push_back(b / common);
    }
    BigInt power = 1;  // N^(2k), divided by last: the Bernoulli numbers get so large that rounding any earlier would show
    for (ll k = 1; k <= TERMS; k++) {
        power *= (ll)N * N;
        log_a += one * top[2 * k + 2] / (bottom[2 * k + 2] * (2 * k * (2 * k + 1) * (2 * k + 2)) * power);
    }
    BigInt value, part = one;
    for (ll k = 1; !part.is_zero(); k++) value += part, part = part * log_a / one / k;
    const vector<Num> digits = find_native(74962)->list(DIGITS, no_limits);
    for (int i = 0; i < DIGITS; i++) CHECK_EQUAL(digits[i].to_string(), string(1, value.to_string()[i]));
    CHECK(term(74962, DIGITS) == digits.back());
}

static void test_limits() {
    auto fails = [](int id, const Num &n) {
        Limits limits;
        try {
            compute_native(*find_native(id), n, limits);
            return false;
        }
        catch (const EvalError &error) {
            return error.kind == Failure::TooLarge;
        }
    };
    // results with too many digits, refused before the work is done
    for (int id : {276085, 108951}) CHECK(fails(id, LARGEST_PRIME));
    for (int id : {48675, 156552, 122111}) CHECK(fails(id, 1000000007));
    CHECK(fails(522, 5000000));
    CHECK(fails(6125, 100000));
    CHECK(fails(6125, big_pow(10, 30, no_limits)));
    CHECK(fails(178, 2000));
    CHECK(fails(2293, 5000000));
    CHECK(fails(56040, 20000000));
    CHECK(fails(34386, 20000000));
    CHECK(fails(19565, big_pow(2, 400000, no_limits) - BigInt(1)));
}

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_prime_factors, test_prime_indices, test_multiplicative, test_digits,
                                   test_primes, test_searches, test_highly_composite, test_formulas,
                                   test_step_by_step, test_recurrences, test_triangles, test_constants, test_glaisher,
                                   test_limits};
    return run_part(tests, argc, argv);
}
