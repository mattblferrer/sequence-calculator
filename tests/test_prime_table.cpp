// Tests for the searches of src/native/prime_table.cpp, against direct calculations from the definitions at its top.
//
// usage: test_prime_table [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <map>
#include <numeric>
#include <set>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

NativeSequence search(const string &text, const string &status = "", int offset = 1) {
    return read_table_row("A000040," + to_string(offset) + ",prime," + status + ",,,\"" + text + "\"");
}

// the list, and a few terms alone
void check(const string &text, const vector<Num> &expected, const string &status = "") {
    const NativeSequence sequence = search(text, status);
    const vector<Num> listed = sequence.list((ll)expected.size(), no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
        if (listed[i] != expected[i]) {
            cerr << text << " at n = " << i + 1 << "\n";
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
            break;
        }
    for (size_t i = expected.size(); i > 0; i /= 3)
        CHECK_EQUAL(compute_native(sequence, (ll)i, no_limits).to_string(), expected[i - 1].to_string());
}

// the primes up to a bound that fit
void check_primes(const string &text, ll bound, const function<bool(ll p)> &fits) {
    vector<Num> expected;
    for (ll p = 2; p <= bound; p++)
        if (prime(p) && fits(p)) expected.push_back(p);
    CHECK(expected.size() > 10);
    check(text, expected);
}

// ---- sources ----

void test_sources() {
    check_primes("primes", 20000, [](ll) { return true; });
    CHECK_EQUAL(compute_native(search("primes"), 1000000000, no_limits).to_string(), "22801763489");
    vector<Num> rests;
    for (ll n = 1; n <= 3000; n++)
        if (n % 4 != 1 && !prime(n * n + 1) && n * n > 0) rests.push_back(n);
    check("numbers; mod 4 0 2 3; composite p^2+1", rests);

    vector<Num> made;
    for (ll n = 1; n <= 5000; n++) {
        const vector<ll> factors = prime_factors_of(n);
        if (all_of(factors.begin(), factors.end(), [](ll p) { return p % 5 == 1 || p % 5 == 4 || p == 2; })) made.push_back(n);
    }
    // 2 = 2 mod 5, but so are 7 and 17: mod 10, it is alone
    check("made 10 1 9 2", made);

    vector<Num> values, places;
    for (ll k = 1; k <= 3000; k++)
        if (prime(k * k + 1)) values.push_back(k * k + 1), places.push_back(k);
    check("values 1 k^2+1", values);
    check("values 1 k^2+1; give k", places);
    check("values 0 (k^2+k)/2+k/3", [] {  // only whole for some k
        vector<Num> found;
        for (ll k = 0; k <= 3000; k += 3)
            if (const ll value = (k * k + k) / 2 + k / 3; prime(value)) found.push_back(value);
        return found;
    }());

    check("different 1 floor(k/3)", [] {  // each value comes three times
        vector<Num> found;
        for (ll p = 2; p <= 1000; p++)
            if (prime(p)) found.push_back(p);
        return found;
    }());
    check("numbers 7; prime 2*k+1; give 2*k+1", {17, 19, 23, 29, 31, 37, 41, 43, 47, 53});

    check("terms A000045", {2, 3, 5, 13, 89, 233, 1597, 28657, 514229, 433494437, 2971215073});
    check("terms A000045; give k", {3, 4, 5, 7, 11, 13, 17, 23, 29, 43, 47, 83});
    // a sequence that is only in a table, which may be read after this row
    map<int, NativeSequence> in_tables;
    const auto find = [&](int id) -> const NativeSequence * {
        const auto found = in_tables.find(id);
        return found == in_tables.end() ? find_native(id) : &found->second;
    };
    const NativeSequence primes_in_table = read_table_row("A999998,1,prime,,,,terms A999999", find);
    CHECK_EQUAL(primes_in_table.sources.size(), 1u);
    CHECK_EQUAL(primes_in_table.sources.at(0), 999999);
    check_error([&] { primes_in_table.list(3, no_limits); }, "needs A999999");
    in_tables[999999] = read_table_row("A999999,0,formula,,,,n^2+1", find);
    const vector<Num> listed = primes_in_table.list(5, no_limits), expected{2, 5, 17, 37, 101};
    CHECK(listed == expected);

    vector<Num> squares_beside;
    for (ll n = 1; n <= 40000; n++)
        if (const vector<ll> factors = prime_factors_of(n); prime(n) && prime_factors_of(n + 1).size() % 2) squares_beside.push_back(n);
    check("primes; if A001222(p+1)%2=1", squares_beside);
}

ll digits_in(ll n, ll base, const function<bool(ll digit)> &fits) {  // how many fit
    ll count = 0;
    for (; n; n /= base) count += fits(n % base);
    return count;
}

void test_digits() {
    const vector<pair<ll, vector<ll>>> cases{{10, {1, 4, 7}}, {10, {0, 1}}, {10, {9, 2, 2, 0}}, {3, {1, 2}}, {16, {0, 1, 15}}, {10, {3}}};
    for (const auto &[base, digits] : cases) {
        string text = "digits " + to_string(base);
        for (ll digit : digits) text += " " + to_string(digit);
        vector<Num> expected;
        for (ll n = 1; n <= 300000; n++)
            if (!digits_in(n, base, [&](ll d) { return find(digits.begin(), digits.end(), d) == digits.end(); }) && prime(n))
                expected.push_back(n);
        check(text, expected);
    }
    // the repunits with 2, 19, 23 and 317 digits are prime
    const NativeSequence repunits = search("digits 10 1");
    CHECK_EQUAL(compute_native(repunits, 4, no_limits).to_string(), string(317, '1'));
    CHECK_EQUAL(compute_native(search("digits 10 1", "unproven"), 4, no_limits).to_string(), string(317, '1'));
    CHECK(!search("digits 10 1", "unproven").proven);
    CHECK(repunits.proven);
}

void test_forms() {
    constexpr ll BOUND = 100000;
    const vector<tuple<ll, vector<ll>>> forms{{1, {1, 0, 1}}, {1, {1, 1, 1}}, {1, {2, 1, 3}}, {2, {1, 0, 0, 0, 1}}, {1, {1, -1, 1, -1, 1}}};
    for (const auto &[d, c] : forms)
        for (const string &where : {"all", "nonneg", "pos"}) {
            string text = "form " + where + " " + to_string(d);
            for (ll coefficient : c) text += " " + to_string(coefficient);
            set<ll> found;
            const ll most = c.size() == 3 ? 400 : 40, least = where == "all" ? -most : where == "pos" ? 1 : 0;
            for (ll x = least; x <= most; x++)
                for (ll y = least; y <= most; y++) {
                    ll value = 0;
                    for (size_t i = 0; i < c.size(); i++) {
                        ll product = c[i];
                        for (size_t j = 0; j + 1 < c.size(); j++) product *= j < c.size() - 1 - i ? x : y;
                        value += product;
                    }
                    if (value % d == 0 && value / d <= BOUND && prime(value / d)) found.insert(value / d);
                }
            check(text, {found.begin(), found.end()});
        }
    set<ll> cubes;  // x^3 + 2 y^3 with an odd degree, only for x, y >= 0
    for (ll x = 0; x <= 60; x++)
        for (ll y = 0; y <= 60; y++)
            if (const ll value = x * x * x + 2 * y * y * y; value <= 200000 && prime(value)) cubes.insert(value);
    check("form nonneg 1 1 0 0 2", {cubes.begin(), cubes.end()});

    set<ll> large_coefficient;
    for (ll x = 0; x * x <= 200000; x++)
        for (ll y = 0; x * x + 18480 * y * y <= 200000; y++)
            if (const ll value = x * x + 18480 * y * y; prime(value)) large_coefficient.insert(value);
    CHECK(large_coefficient.size() > 10);
    check("form all 1 1 0 18480", {large_coefficient.begin(), large_coefficient.end()});

    // x^8 + y^8 passes 2^63 soon. All x and y up to 300, which is right up to 300^8, or 6.6 * 10^19
    set<BigInt> large;
    const BigInt most = big_pow(300, 8, no_limits);
    for (ll x = 1; x <= 300; x++)
        for (ll y = 1; y <= x; y++) {
            const BigInt value = big_pow(x, 8, no_limits) + big_pow(y, 8, no_limits);
            if (value <= most && primality(value, no_limits) == Primality::Prime) large.insert(value);
        }
    CHECK(*large.rbegin() > big_pow(2, 63, no_limits));
    check("form pos 1 1 0 0 0 0 0 0 0 1", {large.begin(), large.end()});
    check_error([] { search("form all 1 1 0 -1"); }, "isn't positive");
    check_error([] { search("form all 1 1 0 0 1"); }, "odd degree");
}

// all values up to the bound of a formula in up to 4 variables, each from a list of numbers
set<Num> values_up_to(const Num &bound, const vector<vector<ll>> &numbers, const function<optional<Num>(const vector<ll> &)> &formula) {
    set<Num> found;
    vector<ll> chosen(numbers.size());
    const function<void(size_t)> choose = [&](size_t i) {
        if (i == numbers.size()) {
            if (const optional<Num> value = formula(chosen); value && value->sign() > 0 && *value <= bound) found.insert(*value);
            return;
        }
        for (ll number : numbers[i]) chosen[i] = number, choose(i + 1);
    };
    choose(0);
    return found;
}

vector<Num> primes_of(const set<Num> &values) {
    vector<Num> found;
    for (const Num &value : values)
        if (primality(value, no_limits) == Primality::Prime) found.push_back(value);
    CHECK(found.size() > 10);
    return found;
}

vector<ll> numbers_up_to(ll first, ll last) {
    vector<ll> numbers((size_t)(last - first + 1));
    iota(numbers.begin(), numbers.end(), first);
    return numbers;
}

void test_grids() {
    using Chosen = const vector<ll> &;
    const auto small = numbers_up_to(0, 320);
    const vector<ll> primes = [] {
        vector<ll> found;
        for (ll p = 2; p <= 32000; p++)
            if (prime(p)) found.push_back(p);
        return found;
    }();
    const auto first_of = [&](size_t count) { return vector<ll>(primes.begin(), primes.begin() + (ptrdiff_t)min(count, primes.size())); };

    check("grid a:0 b:0 a^2+b^4", primes_of(values_up_to(100000, {small, numbers_up_to(0, 18)}, [](Chosen x) {
        return Num(x[0] * x[0] + x[1] * x[1] * x[1] * x[1]); })));
    check("grid x:1 y:1>=x z:1>y x^3+y^3+2*z^3", primes_of(values_up_to(50000, vector<vector<ll>>(3, numbers_up_to(1, 37)), [](Chosen x) {
        return x[0] <= x[1] && x[1] < x[2] ? optional<Num>(x[0] * x[0] * x[0] + x[1] * x[1] * x[1] + 2 * x[2] * x[2] * x[2]) : nullopt; })));
    // three primes in every order, where no prime has to be 2
    check("grid p:prime q:prime>=p r:prime>=q p*q*r-2", primes_of(values_up_to(2000, {first_of(6), first_of(20), first_of(168)}, [](Chosen x) {
        return Num(x[0] * x[1] * x[2] - 2); })));
    // the last variable is a prime, and the sum is only odd if one of them is 2
    check("grid q:prime p:prime p^2+q^3", primes_of(values_up_to(1000000000, {primes, first_of(168)}, [](Chosen x) {
        return Num(x[0] * x[0] + x[1] * x[1] * x[1]); })));
    check("grid p:oddprime k:1 p*2^k+1", primes_of(values_up_to(20000, {vector<ll>(primes.begin() + 1, primes.end()), numbers_up_to(1, 13)}, [](Chosen x) {
        return Num(x[0] * (1LL << x[1]) + 1); })));
    check("grid i:A000045@1 x:1 (2*i+x*(x+1))/2", primes_of(values_up_to(3000, {{1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233, 377, 610, 987, 1597, 2584}, numbers_up_to(1, 80)}, [](Chosen x) {
        return Num(x[0] + x[1] * (x[1] + 1) / 2); })));
    check("grid x:0 y:1 (x+4*y-3)/7", primes_of(values_up_to(500, {numbers_up_to(0, 3600), numbers_up_to(1, 900)}, [](Chosen x) {
        return (x[0] + 4 * x[1] - 3) % 7 ? nullopt : optional<Num>((x[0] + 4 * x[1] - 3) / 7); })));
    // larger than 64 bits
    check("grid a:0 b:0 2^a*3^b+1", primes_of(values_up_to(Num("1000000000000000000000000"), {numbers_up_to(0, 80), numbers_up_to(0, 51)}, [](Chosen x) {
        return optional<Num>(Num(big_pow(2, x[0], no_limits) * big_pow(3, x[1], no_limits)) + 1); })));

    const set<Num> sums = values_up_to(30000, {first_of(3245), numbers_up_to(0, 14)}, [](Chosen x) { return Num(x[0] + (1LL << x[1])); });
    check_primes("primes; grid p:prime k:0 p+2^k", 30000, [&](ll p) { return sums.count(p) > 0; });
    check_primes("primes; nogrid p:prime k:0 p+2^k", 30000, [&](ll p) { return sums.count(p) == 0; });
    vector<Num> others;  // also even ones
    const set<Num> two_primes = values_up_to(3000, {first_of(430), first_of(430)}, [](Chosen x) { return Num(x[0] + x[1]); });
    for (ll n = 0; n <= 3000; n++)
        if (!two_primes.count(n)) others.push_back(n);
    check("numbers 0; nogrid p:prime q:prime p+q", others);

    const NativeSequence with_source = search("grid i:A000142 j:A000045@1 i+j");
    CHECK(with_source.sources == vector<int>({142, 45}));
    const auto fails = [](const string &text, const string &message) {
        check_error([&] { compute_native(search("grid " + text), 1, no_limits); }, message);
    };
    fails("x:0 y:0 x*y+2", "larger with each variable");
    fails("x:0 y:0 x^y+2", "power of 0");
    fails("x:1 y:0 x^y+2", "larger with each variable");
    fails("x:0 y:0 (x-3)*y+x", "can be negative");
    fails("x:0 y:0 x^2-y^2", "needs a number");
    fails("x:0 y:0 x/2+y", "can't be read");
    fails("x:0 x:0 x+1", "twice");
    fails("x:0>y y:0 x+y", "has to come before");
    fails("x:-1 x+1", "start at 0");
    fails("x:0 x+y", "unknown variable");
    fails("x+1", "1 to 12 variables");
}

void test_represented() {
    for (const auto &c : vector<array<ll, 3>>{{1, 0, -2}, {-1, 0, 2}, {1, 0, -3}, {-1, 0, 3}, {1, 1, -1}, {1, 6, -1}, {2, 3, -4}, {3, 1, -3}, {2, 0, -5}, {-1, 3, 3}, {3, 4, 1}}) {
        if (c == array<ll, 3>{3, 4, 1}) {  // (3x + y)(x + y)
            check_error([&] { search("primes; represented 3 4 1"); }, "not a square");
            continue;
        }
        // Units of the field move x and y closer to 0. Here they are small enough for 2500
        set<ll> values;
        for (ll x = 0; x <= 2500; x++)
            for (ll y = -2500; y <= 2500; y++)
                if (const ll value = c[0] * x * x + c[1] * x * y + c[2] * y * y; value > 1 && value <= 1000) values.insert(value);
        check_primes("primes; represented " + to_string(c[0]) + " " + to_string(c[1]) + " " + to_string(c[2]), 1000,
                     [&](ll p) { return values.count(p) > 0; });
    }
    check_error([] { search("primes; represented 1 0 1"); }, "above 0");
}

// ---- conditions ----

vector<ll> powers_of(ll b, ll p) {  // b^0, b^1, ... mod p, up to the first that repeats
    vector<ll> powers;
    b = (b % p + p) % p;
    for (ll power = 1 % p; find(powers.begin(), powers.end(), power) == powers.end(); power = power * b % p) powers.push_back(power);
    return powers;
}

void test_orders() {
    for (auto [b, k] : vector<pair<ll, ll>>{{2, 1}, {10, 1}, {-3, 1}, {2, 3}, {10, 2}, {5, 6}})
        check_primes("primes; order " + to_string(b) + " " + to_string(k), 2000,
                     [&](ll p) { return b % p && (p - 1) % k == 0 && (ll)powers_of(b, p).size() == (p - 1) / k; });
    for (ll g : {2, 3, 5, 6})
        check_primes("primes; root " + to_string(g), 2000, [&](ll p) {
            for (ll smaller = 1; smaller <= g; smaller++)
                if (smaller % p && (ll)powers_of(smaller, p).size() == p - 1) return smaller == g;
            return false;
        });
    for (auto [b, c] : vector<pair<ll, ll>>{{2, 3}, {3, 2}, {4, 7}, {5, -1}, {10, 1}})
        check_primes("primes; reaches " + to_string(b) + " " + to_string(c), 2000, [&](ll p) {
            for (ll power : powers_of(b, p))
                if ((power - c) % p == 0) return true;
            return false;
        });
}

void test_residues() {
    check_primes("primes; mod 40 7 19 23; prime (p-1)/2", 30000,
                 [](ll p) { return (p % 40 == 7 || p % 40 == 19 || p % 40 == 23) && prime((p - 1) / 2); });
    check_primes("primes; mod 12 -1 1", 20000, [](ll p) { return p % 12 == 1 || p % 12 == 11; });
    const auto is_power = [](ll m, ll a, ll p) {
        for (ll x = 0; x < p; x++) {
            ll power = 1;
            for (ll i = 0; i < m; i++) power = power * x % p;
            if ((power - a) % p == 0) return true;
        }
        return false;
    };
    for (auto [m, a] : vector<pair<ll, ll>>{{2, 7}, {3, 2}, {4, -1}, {5, 2}, {6, 3}, {2, -5}}) {
        const string numbers = to_string(m) + " " + to_string(a);
        check_primes("primes; power " + numbers, 1500, [&](ll p) { return is_power(m, a, p); });
        check_primes("primes; nopower " + numbers, 1500, [&](ll p) { return !is_power(m, a, p); });
    }
    // the Kronecker symbol (a/p): for p = 2 it depends on a mod 8, otherwise it says whether a is a square mod p
    for (ll a : {5LL, -4LL, 8LL, -7LL, 17LL, -8LL})
        for (ll wanted : {1, -1})
            check_primes("primes; symbol " + to_string(a) + " " + to_string(wanted), 1500, [&](ll p) {
                if (a % p == 0) return false;
                if (p == 2) return ((a % 8 + 8) % 8 == 1 || (a % 8 + 8) % 8 == 7) == (wanted == 1);
                return is_power(2, a, p) == (wanted == 1);
            });
}

void test_ranks() {
    for (auto [big_p, q, k] : vector<array<ll, 3>>{{1, -1, 1}, {1, -1, 2}, {2, -1, 1}, {4, 1, 2}, {3, 2, 1}, {5, -3, 1}})
        check_primes("primes; rank " + to_string(big_p) + " " + to_string(q) + " " + to_string(k), 1000, [&](ll p) {
            if (q % p == 0) return false;
            const ll d = big_p * big_p - 4 * q;
            ll first = 1, u = 1, before = 0;
            for (; u % p; first++) before = exchange(u, (big_p * u - q * before) % p);
            for (ll sign : {-1, 0, 1})
                if (kronecker(d, p) == sign) return first * k == p - sign;
            return false;
        });
}

void test_gaps() {
    const auto gap = [](ll p) {
        ll next = p + 1;
        while (!prime(next)) next++;
        return next - p;
    };
    check_primes("primes; gaps 6", 20000, [&](ll p) { return gap(p) == 6; });
    check_primes("primes; gaps 4 2 4", 60000, [&](ll p) { return gap(p) == 4 && gap(p + 4) == 2 && gap(p + 6) == 4; });
}

void test_formulas() {
    check_primes("primes; prime 2*p+1; composite 4*p+3", 40000, [](ll p) { return prime(2 * p + 1) && !prime(4 * p + 3); });
    check_primes("primes; composite p-2", 5000, [](ll p) { return p - 2 > 1 && !prime(p - 2); });  // 0 and 1 are neither
    check_primes("primes; prime (p+1)/6", 20000, [](ll p) { return (p + 1) % 6 == 0 && prime((p + 1) / 6); });
    check_primes("primes; if digitsum(p,10)=7", 200000, [](ll p) {
        ll sum = 0;
        for (ll rest = p; rest; rest /= 10) sum += rest % 10;
        return sum == 7;
    });
    check_primes("primes; if k%3=1", 5000, [](ll p) { return prime_index(p) % 3 == 1; });
    vector<Num> binary, sums;
    ll k = 0;
    for (ll p = 2; p <= 3000; p++)
        if (prime(p)) {
            string text;
            for (ll rest = p; rest; rest /= 2) text = char('0' + rest % 2) + text;
            binary.push_back(Num(text));
            sums.push_back(p * p + ++k);
        }
    check("primes; give rebase(p,2,10)", binary);
    check("primes; give p^2+k", sums);
}

// ---- the text ----

void test_largest() {
    CHECK_EQUAL(*search("primes").largest, 100000000000LL);
    CHECK_EQUAL(*search("primes; mod 4 1").largest, 10000000LL);
    CHECK_EQUAL(*search("primes; prime p+2").largest, 300000LL);
    CHECK_EQUAL(*search("primes; prime p+2; last 70").largest, 70LL);
    CHECK_EQUAL(*search("primes; prime p+2", "", 0).largest, 299999LL);
    CHECK_EQUAL(compute_native(search("primes; prime p+2", "", 0), 2, no_limits).to_string(), "11");
    // The Fibonacci primes get too large for proofs, so a limit has to stop the search. It is on the work, not the time
    const Limits *self = nullptr;
    Limits limits([&self] { return self ? (double)self->work() : 0; }, 1e8, 1000000);
    self = &limits;
    check_error([&] { compute_native(search("terms A000045"), 1000, limits); }, "");
    CHECK(limits.work_of_proofs > 0 && limits.work() < 200000000);
}

void test_errors() {
    for (const auto &[text, message] : vector<pair<string, string>>{
             {"", "search is missing"}, {"cubes", "unknown source"}, {"primes; odd 3 5", "unknown condition"},
             {"primes; mod 0 1", "modulus"}, {"primes; mod x 1", ""}, {"primes; mod 4x 1", "isn't a number"},
             {"primes; order 2", "wrong number of values"}, {"primes; order 2 0", "above 0"}, {"primes; gaps 2 0", "at least 1"},
             {"values k^2", ""}, {"digits 10 0", "only the digit 0"}, {"digits 10 12", "too large"}, {"digits 10", "wrong number"},
             {"form some 1 1 0 1", "form needs"}, {"form all 1 1 1", "degree"}, {"terms A999999999", "A-number"},
             {"primes; last 5; mod 4 1", "after give or last"}, {"primes; prime 2*q", ""}})
        check_error([&] { search(text); }, message);
    check_error([] { search("primes", "conjectured"); }, "status");
}

}  // namespace

int main(int argc, char **argv) {
    return run_part({test_sources, test_digits, test_forms, test_grids, test_represented, test_orders, test_residues, test_ranks, test_gaps, test_formulas,
                     test_largest, test_errors},
                    argc, argv);
}
