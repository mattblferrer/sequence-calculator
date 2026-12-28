// The sequences of DF-2, in digit_searches.cpp and digit_sequences.cpp, against direct calculations from their
// definitions, further than the OEIS entries go, or against a second method. The comparison with the published terms is
// in tools/check_native.cpp.
//
// usage: test_digit_searches [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

#include "native_checks.hpp"

using i128 = __int128;

namespace {

// ---- plain helpers ----

string backward(string s) {
    reverse(s.begin(), s.end());
    const size_t first = s.find_first_not_of('0');
    return first == string::npos ? "0" : s.substr(first);
}

ll digit_total(const string &s) {
    ll total = 0;
    for (char c : s) total += c - '0';
    return total;
}

// the digits of x in a base, the highest first, by repeated division
vector<ll> digits_in(BigInt x, ll base) {
    vector<ll> digits;
    for (; !x.is_zero(); x /= base) digits.push_back(x.mod_small(base));
    reverse(digits.begin(), digits.end());
    return digits;
}

string written(const vector<ll> &digits) {
    string text;
    for (ll digit : digits) text += to_string(digit);
    return text.empty() ? "0" : text;
}

// For a long list, where each term alone computes the list again: the list, and a few terms alone
void check_list(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const vector<Num> listed = sequence.list(sequence.offset + (ll)expected.size() - 1, no_limits);
    CHECK_EQUAL(listed.size(), expected.size());
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
        if (listed[i] != expected[i]) {
            cerr << a_number(id) << " at n = " << sequence.offset + (ll)i << "\n";
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
            break;
        }
    for (size_t i = 0; i < expected.size(); i += expected.size() / 5 + 1)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i).to_string(), expected[i].to_string());
}

// all numbers up to the bound that belong to the sequence
void check_all_up_to(int id, ll bound, const function<bool(ll n)> &belongs) {
    vector<Num> expected;
    for (ll n = 1; n <= bound; n++)
        if (belongs(n)) expected.push_back(n);
    check_list(id, expected);
}

const vector<ll> LARGE{1234567890123456789, 999999999999999999, 1000000000000000001, 4611686018427387904, LLONG_MAX};

// ---- the digits of n ----

void test_leaving_out_a_digit() {
    for (int digit = 1; digit <= 9; digit++) {
        vector<Num> omitted, deleted;
        for (ll n = 0; n <= 25000; n++) {
            string rest;
            for (char c : to_string(n))
                if (c != '0' + digit) rest += c;
            omitted.push_back(rest.empty() ? 0 : stoll(rest));
            if (!rest.empty()) deleted.push_back(stoll(rest));
        }
        check_terms(4175 + digit, omitted);
        check_terms(4719 + digit, deleted);
    }
    check_function(4719, 25000, [](ll n) {
        ll rest = 0, place = 1;
        for (; n > 0; n /= 10)
            if (n % 10) rest += n % 10 * place, place *= 10;
        return Num(rest);
    });
    CHECK_EQUAL(term(4176, Num("1" + string(50, '2') + "1")).to_string(), string(50, '2'));
    // of 0 to 10^18 - 1, the 18 numbers 7, 77, ... are missing, and 10^18 is the next one
    CHECK_EQUAL(term(4726, 1000000000000000000 - 18).to_string(), "1000000000000000000");
    CHECK_EQUAL(term(4726, 1000000000000000000 - 19).to_string(), string(18, '9'));
}

void test_sorted_digits() {
    auto by_counting = [](ll n, bool increasing) {
        map<ll, int> count;
        for (ll rest = n; rest > 0; rest /= 10) count[rest % 10]++;
        ll result = 0;
        for (ll i = 0; i < 10; i++)
            for (int j = 0; j < count[increasing ? i : 9 - i]; j++) result = result * 10 + (increasing ? i : 9 - i);
        return Num(result);
    };
    check_function(4185, 25000, [&](ll n) { return by_counting(n, true); });
    check_function(4186, 25000, [&](ll n) { return by_counting(n, false); });
    CHECK_EQUAL(term(4185, 1234567890123456789).to_string(), "112233445566778899");
    CHECK_EQUAL(term(4186, 1234567890123456789).to_string(), "9988776655443322110");
}

void test_means() {
    auto digits = [](ll n) { return to_string(n); };
    check_function(4426, 30000, [&](ll n) { return Num((ll)floorl((long double)digit_total(digits(n)) / digits(n).size())); });
    check_function(4427, 30000, [&](ll n) { return Num((ll)ceill((long double)digit_total(digits(n)) / digits(n).size())); });
    auto geometric = [&](ll n) {
        long double product = 1;
        for (char c : digits(n)) product *= c - '0';
        return powl(product, 1.0L / digits(n).size());
    };
    check_function(4428, 30000, [&](ll n) { return Num((ll)floorl(geometric(n) + 1e-12L)); });
    check_function(4429, 30000, [&](ll n) { return Num((ll)floorl(geometric(n) + 0.5L)); });
    check_function(4430, 30000, [&](ll n) { return Num((ll)ceill(geometric(n) - 1e-12L)); });
    for (ll n : {9999999999999999, 8888888888888888, 1234567891234567891, 9876543219876543}) {
        CHECK_EQUAL(term(4428, n).to_string(), to_string((ll)floorl(geometric(n) + 1e-12L)));
        CHECK_EQUAL(term(4429, n).to_string(), to_string((ll)floorl(geometric(n) + 0.5L)));
        CHECK_EQUAL(term(4430, n).to_string(), to_string((ll)ceill(geometric(n) - 1e-12L)));
    }
}

void test_display_and_roman() {
    // the segments: a on top, then clockwise b, c, d, e, f, and g in the middle
    const vector<string> lit{"abcdef", "bc", "abdeg", "abcdg", "bcfg", "acdfg", "acdefg", "abc", "abcdefg", "abcdfg"};
    check_function(6942, 25000, [&](ll n) {
        string all;
        for (char c : to_string(n)) all += lit[c - '0'];
        return Num((ll)all.size());
    });
    const vector<pair<ll, string>> symbols{{1000, "M"}, {900, "CM"}, {500, "D"}, {400, "CD"}, {100, "C"}, {90, "XC"}, {50, "L"},
                                           {40, "XL"},  {10, "X"},   {9, "IX"},  {5, "V"},    {4, "IV"},  {1, "I"}};
    check_function(6968, 3999, [&](ll n) {
        string numeral;
        for (auto &[value, letters] : symbols)
            for (; n >= value; n -= value) numeral += letters;
        return Num((ll)numeral.size());
    });
}

// ---- other bases ----

void test_sums_without_carries() {
    function<ll(ll, ll, ll)> add = [&](ll x, ll y, ll base) -> ll {
        return x + y == 0 ? 0 : add(x / base, y / base, base) * base + (x % base + y % base) % base;
    };
    const vector<pair<int, ll>> doubles{{4488, 3}, {4514, 4}, {4515, 5},  {4516, 6},  {4517, 7},
                                        {4518, 8}, {4519, 9}, {4520, 10}, {4521, 11}, {4522, 12}};
    for (auto [id, base] : doubles) {
        check_function(id, id == 4488 ? 60000 : 16000, [&, b = base](ll n) { return Num(add(n, n, b)); });
        for (ll n : LARGE) CHECK_EQUAL(term(id, n / 20).to_string(), to_string(add(n / 20, n / 20, base)));
    }
    for (int added = 9; added <= 24; added++) {
        if (added == 11 || added == 12) continue;
        check_function(4489 + added, 11000, [&](ll n) { return Num(add(n, added, 3)); });
        CHECK_EQUAL(term(4489 + added, LARGE[0]).to_string(), to_string(add(LARGE[0], added, 3)));
    }
}

void test_powers_in_bases() {
    const vector<array<ll, 3>> powers{{4642, 2, 3},  {4645, 2, 6},  {4646, 2, 7}, {4651, 2, 12}, {4653, 2, 14}, {4654, 2, 15},
                                      {4656, 3, 2},  {4658, 3, 4},  {4659, 3, 5}, {4660, 3, 6},  {4661, 3, 7},  {4662, 3, 8},
                                      {4665, 3, 11}, {4666, 3, 12}, {4667, 3, 13}, {4668, 3, 26}};
    for (auto [id, of, base] : powers) {
        const NativeSequence &sequence = *find_native((int)id);
        vector<ll> digits{1};  // the lowest first, multiplied by hand
        for (ll n = 0;; n++) {
            const bool decimal = *max_element(digits.begin(), digits.end()) < 10;
            CHECK_EQUAL(decimal, n <= *sequence.largest);  // a finite list ends where a digit isn't decimal
            if (!decimal) break;
            CHECK_EQUAL(term((int)id, n).to_string(), written(vector<ll>(digits.rbegin(), digits.rend())));
            if (n == 1100) break;
            ll carry = 0;
            for (ll &digit : digits) carry += digit * of, digit = carry % base, carry /= base;
            for (; carry > 0; carry /= base) digits.push_back(carry % base);
        }
    }
}

void test_powers_of_3() {
    BigInt power = 1;
    vector<Num> sums, reversals;
    for (int n = 0; n <= 10100; n++, power *= 3) {
        const string text = power.to_string();
        sums.push_back(digit_total(text));
        if (n <= 1200) reversals.push_back(Num(backward(text)));
    }
    check_terms(4166, sums);
    check_terms(4167, reversals);
}

void test_base_minus_2() {
    auto value_of = [](const Num &digits) {  // the binary digits of a term, in base -2
        i128 value = 0;
        for (ll digit : digits_in(digits.to_big(), 2)) value = value * -2 + digit;
        return value;
    };
    vector<ll> tests(LARGE);
    for (ll n = 1; n <= 20000; n++) tests.push_back(n);
    for (ll n : tests) {
        CHECK(value_of(term(5351, n)) == n);
        CHECK(value_of(term(5352, n)) == -(i128)n);
    }
    CHECK_EQUAL(term(5351, 0).to_string(), "0");
}

void test_beginnings_in_binary() {
    check_search(4760, 0, 30000, [](ll n) { return written(digits_in(n, 2)).substr(0, 2) != "10"; });
    // the last number of 60 digits is 2^60 - 1, and 2^0 + ... + 2^58 numbers with 2 to 60 digits come after 0 and 1
    CHECK_EQUAL(term(4760, (1LL << 59) + 1).to_string(), to_string((1LL << 60) - 1));
    CHECK_EQUAL(term(4760, (1LL << 59) + 2).to_string(), to_string(3LL << 59));
}

void test_by_halving() {
    check_function(6287, 20000, [](ll n) {
        ll sum = 0;
        for (; n > 0; n /= 3) sum += (n % 3) * (n % 3);
        return Num(sum);
    });
    ll total = 0;
    check_function(5536, 25000, [&](ll n) {
        for (int i = 0; i < 20; i++) total += (n >> i & 1) * (i % 2 ? -1 : 1);
        return Num(total);
    });
    check_function(6583, 9000, [](ll n) {
        ll sum = 0;
        for (ll k = 1; k < n; k++) sum += k | (n - k);
        return Num(sum);
    });
    for (ll n : LARGE) {
        // for each place, count the ones in 0 to n: they come in blocks
        i128 sum = 0;
        for (int i = 0; i < 63; i++) {
            const i128 block = (i128)1 << i, numbers = (i128)n + 1;
            const i128 ones = numbers / (2 * block) * block + max((i128)0, numbers % (2 * block) - block);
            sum += i % 2 ? -ones : ones;
        }
        CHECK(sum == (i128)(ll)sum);
        CHECK_EQUAL(term(5536, n).to_string(), to_string((ll)sum));
        // Ralf Stephan's recurrence in the entry of A006583
        const ll half = n / 4;
        const Num a = term(6583, half), before = term(6583, half - 1);
        CHECK_EQUAL(term(6583, 2 * half).to_string(), (a * 2 + before * 2 + Num(half) * 5 - 4).to_string());
        CHECK_EQUAL(term(6583, 2 * half + 1).to_string(), (a * 4 + Num(half) * 6).to_string());
    }
}

// ---- sorted, and iterations ----

void test_sorted_reversals() {
    auto check_first = [](int id, size_t count, vector<Num> values) {  // of three times as many values
        sort(values.begin(), values.end());
        values.resize(count);
        check_list(id, values);
    };
    vector<Num> numbers, factorials;
    BigInt a = 0, b = 1, product = 1;
    for (int k = 0; k < 3600; k++) {
        numbers.push_back(Num(backward(a.to_string())));
        swap(a, b), b += a;
    }
    for (int k = 0; k < 900; k++) {
        if (k > 0) product *= k;
        factorials.push_back(Num(backward(product.to_string())));
    }
    check_first(4170, 1200, numbers);
    check_first(4192, 300, factorials);
}

string describe(const string &text) {
    string result;
    int length = 0;
    for (size_t i = 0; i < text.size(); i++) {
        length++;
        if (i + 1 < text.size() && text[i + 1] == text[i]) continue;
        result += to_string(length) + text[i];
        length = 0;
    }
    return result;
}

void test_look_and_say() {
    for (auto [id, start] : vector<pair<int, string>>{{5150, "1"}, {6751, "2"}, {6715, "3"}, {6711, "1"}}) {
        vector<Num> expected;
        string text = start;
        for (int n = 1; n <= 32; n++) {
            expected.push_back(Num(text));
            if (id == 6711) reverse(text.begin(), text.end());
            text = describe(text);
        }
        check_list(id, expected);
    }
    vector<Num> lengths, sums;
    string text = "1";
    for (int n = 1; n <= 55; n++, text = describe(text)) {
        lengths.push_back((ll)text.size());
        sums.push_back(digit_total(text));
    }
    check_list(5341, lengths);
    check_list(4977, sums);
}

// The shortest linear recurrence mod p of the first terms, with the Berlekamp-Massey algorithm: a(n) = sum of c(i) a(n - i)
vector<ll> shortest_recurrence(const vector<ll> &a, ll p) {
    auto inverse = [p](ll x) {
        i128 result = 1, square = x;
        for (ll e = p - 2; e > 0; e /= 2, square = square * square % p)
            if (e % 2) result = result * square % p;
        return (ll)result;
    };
    vector<ll> now, old;
    ll old_error = 0;
    size_t old_at = 0;
    for (size_t n = 0; n < a.size(); n++) {
        i128 sum = 0;
        for (size_t i = 0; i < now.size(); i++) sum += (i128)now[i] * a[n - 1 - i] % p;
        const ll error = (ll)(((a[n] - sum) % p + p) % p);
        if (error == 0) continue;
        if (now.empty()) {
            now.assign(n + 1, 0), old_error = error, old_at = n;
            continue;
        }
        const ll factor = (ll)((i128)error * inverse(old_error) % p);
        vector<ll> correction(n - old_at - 1, 0);
        correction.push_back(factor);
        for (ll c : old) correction.push_back((ll)((p - (i128)c * factor % p) % p));
        if (correction.size() < now.size()) correction.resize(now.size(), 0);
        vector<ll> before = now;
        for (size_t i = 0; i < now.size(); i++) correction[i] = (correction[i] + now[i]) % p;
        if (n - before.size() > old_at - old.size()) old = before, old_error = error, old_at = n;
        now = correction;
    }
    return now;
}

// The lengths satisfy a recurrence of order 72, says the entry. The one that the first 250 terms give has to hold for
// all later ones. This checks them mod a prime, much further than the terms can be written out.
void test_look_and_say_recurrence() {
    const ll p = 1000000007;
    for (int id : {5341, 4977}) {
        vector<ll> a;
        for (const Num &value : find_native(id)->list(5000, no_limits)) a.push_back(value.to_big().mod_small(p));
        const size_t skipped = 8;  // the first terms don't belong to it
        const vector<ll> later(a.begin() + skipped, a.end());
        const vector<ll> recurrence = shortest_recurrence(vector<ll>(later.begin(), later.begin() + 250), p);
        CHECK(recurrence.size() >= 70 && recurrence.size() <= 80);
        bool holds = true;
        for (size_t n = recurrence.size(); n < later.size(); n++) {
            i128 sum = 0;
            for (size_t i = 0; i < recurrence.size(); i++) sum += (i128)recurrence[i] * later[n - 1 - i] % p;
            holds = holds && (ll)(sum % p) == later[n];
        }
        CHECK(holds);
    }
}

void test_iterations() {
    for (auto [id, start] : vector<pair<int, string>>{{6937, "10"}, {6938, "3"}}) {
        vector<Num> expected{Num(start)};
        while (expected.size() < 9) expected.push_back(Num(written(digits_in(expected.back().to_big(), 2))));
        check_list(id, expected);
    }
    vector<Num> trajectory{196};
    while (trajectory.size() < 2600) trajectory.push_back(trajectory.back() + Num(backward(trajectory.back().to_string())));
    check_list(6960, trajectory);

    vector<Num> additions{1};
    for (ll sum = 0; additions.size() < 30000;) {  // the sum of the digits of all terms so far
        sum += digit_total(additions.back().to_string());
        additions.push_back(sum);
    }
    check_list(4207, additions);

    vector<Num> factors{8};
    while (factors.size() < 20) {
        string text;
        for (auto [q, e] : factorize(factors.back().small(), no_limits))
            for (int i = 0; i < e; i++) text += to_string(q);
        factors.push_back(Num(text));
    }
    check_terms(6919, factors);

    vector<Num> counts{1};
    vector<ll> seen{1};
    while (counts.size() < 60) {  // counts everything again for each term
        string text;
        const vector<ll> before = seen;
        for (ll x = 1; x <= *max_element(before.begin(), before.end()); x++) {
            seen.push_back(count(before.begin(), before.end(), x));
            text += to_string(seen.back());
        }
        counts.push_back(Num(text));
    }
    check_list(6920, counts);
}

void test_rabbit_words() {
    // each step changes 0 to 1 and 1 to 10
    auto check_words = [](int id, string word, ll base, int terms) {
        vector<Num> expected;
        for (int n = 0; n < terms; n++) {
            BigInt value = 0;
            for (char c : word) value = value * base + BigInt(c - '0');
            expected.push_back(value);
            string next;
            for (char c : word) next += c == '0' ? "1" : "10";
            word = next;
        }
        check_list(id, expected);
    };
    check_words(5203, "0", 2, 22);
    check_words(5205, "1", 3, 20);
}

// ---- searches ----

void test_harshad() {
    check_all_up_to(5349, 200000, [](ll n) { return n % digit_total(to_string(n)) == 0; });
}

void test_smith() {
    check_all_up_to(6753, 400000, [](ll n) {
        ll sum = 0, rest = n, count = 0;
        for (ll p = 2; p * p <= rest; p++)
            for (; rest % p == 0; rest /= p) sum += digit_total(to_string(p)), count++;
        if (rest > 1) sum += digit_total(to_string(rest)), count++;
        return count > 1 && sum == digit_total(to_string(n));
    });
}

// The least number of powers of 2 with a sum divisible by n, from the remainders of 1, 2, 3, ... of them
void test_flimsy() {
    check_all_up_to(5360, 2100, [](ll n) {
        ll ones = 0;
        for (ll rest = n; rest > 0; rest /= 2) ones += rest % 2;
        set<ll> powers;
        for (ll r = 1 % n; powers.insert(r).second;) r = 2 * r % n;
        vector<char> known(n);
        vector<ll> found(powers.begin(), powers.end());
        for (ll r : found) known[r] = true;
        for (ll count = 1; count < ones; count++) {
            if (known[0]) return true;
            vector<ll> next;
            for (ll r : found)
                for (ll q : powers)
                    if (ll s = (r + q) % n; !known[s]) known[s] = true, next.push_back(s);
            found = next;
        }
        return false;
    });
}

void test_kaprekar_triples() {
    auto belongs = [](ll q) {
        const string cube = (BigInt(q) * q * q).to_string();
        const size_t k = to_string(q).size();
        const string padded = string(3 * k - min(3 * k, cube.size()), '0') + cube;
        const size_t end = padded.size();
        const Num x(padded.substr(0, end - 2 * k)), y(padded.substr(end - 2 * k, k)), z(padded.substr(end - k));
        const bool power_of_10 = to_string(q) == "1" + string(k - 1, '0');
        return x + y + z == Num(q) && (q == 1 || !power_of_10);
    };
    check_all_up_to(6887, 1000000, belongs);
    const NativeSequence &sequence = *find_native(6887);  // all up to 18 digits
    const vector<Num> listed = sequence.list(*sequence.largest, no_limits);
    for (size_t i = 0; i < listed.size(); i++) {
        CHECK(i == 0 || listed[i - 1] < listed[i]);
        CHECK(belongs(listed[i].small()));
    }
    CHECK(listed.back() < Num(1000000000000000000));
}

void test_repfigits() {
    vector<ll> all;
    check_all_up_to(6576, 1200000, [&](ll x) {
        if (x < 10) return false;
        const int k = (int)to_string(x).size();
        vector<ll> last;
        for (char c : to_string(x)) last.push_back(c - '0');
        while (last.back() < x) {
            last.push_back(accumulate(last.begin(), last.end(), 0LL));
            if ((int)last.size() > k) last.erase(last.begin());
        }
        if (last.back() != x) return false;
        ll common = 0;  // another way to say "primitive", with the same terms so far
        for (char c : to_string(x)) common = gcd(common, (ll)(c - '0'));
        return common == 1;
    });
}

void test_palindromes() {
    vector<Num> expected;
    for (ll p = 2; p < 1 << 24; p++) {
        ll reversed = 0;
        for (ll rest = p; rest > 0; rest /= 8) reversed = reversed * 8 + rest % 8;
        if (reversed == p && prime(p)) expected.push_back(Num(written(digits_in(p, 8))));
    }
    check_list(6341, expected);
    vector<Num> tetrahedral;
    for (ll k = 1, sum = 0; k <= 10000; k++) {
        sum += k * (k + 1) / 2;
        if (to_string(sum) == backward(to_string(sum))) tetrahedral.push_back(sum);
    }
    check_terms(6030, tetrahedral);
}

void test_cycles_of_digits() {
    vector<ll> primes{3};
    for (ll p = 7; primes.size() < 1300; p++)
        if (prime(p)) primes.push_back(p);
    check_function(6556, 1302, [&](ll n) {
        const ll p = primes.at(n - 3);
        vector<char> seen(p);
        ll cycles = 0;
        for (ll first = 1; first < p; first++) {
            cycles += !seen[first];
            for (ll r = first; !seen[r]; r = 10 * r % p) seen[r] = true;
        }
        return Num(cycles);
    });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_leaving_out_a_digit, test_sorted_digits, test_means, test_display_and_roman,
                                   test_sums_without_carries, test_powers_in_bases, test_powers_of_3, test_base_minus_2,
                                   test_beginnings_in_binary, test_by_halving, test_sorted_reversals, test_look_and_say,
                                   test_look_and_say_recurrence, test_iterations, test_rabbit_words, test_harshad,
                                   test_smith, test_flimsy, test_kaprekar_triples, test_repfigits,
                                   test_palindromes, test_cycles_of_digits};
    return run_part(tests, argc, argv);
}
