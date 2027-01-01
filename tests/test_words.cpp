// The words, partitions and states of strings of PW-1 against direct calculations from their definitions: words one by one, or a
// second method, where possible further than their b-files go. The comparison with the published terms is in
// tools/check_native.cpp. The permutations are in test_permutations.cpp.
//
// usage: test_words [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <functional>
#include <map>
#include <set>

#include "modulo.hpp"
#include "native_checks.hpp"

namespace {

// The periods of a word with n letters 0 and 1, the bits of a number: p is one if the letters p places apart are equal
uint32_t periods(uint32_t word, int n) {
    uint32_t result = 0;
    for (int p = 1; p < n; p++)
        if ((word >> p) == (word & ((1u << (n - p)) - 1))) result |= 1u << p;
    return result;
}

void test_periods() {
    vector<Num> sets, without;
    for (int n = 1; n <= 21; n++) {
        vector<bool> seen((size_t)1 << n);
        ll different = 0, none = 0;
        for (uint32_t word = 0; word < 1u << (n - 1); word++) {  // exchanging 0 and 1 changes nothing
            const uint32_t found = periods(word, n);
            if (!seen[found]) different++, seen[found] = true;
            none += 2 * (found == 0);
        }
        sets.push_back(different);
        without.push_back(none);
    }
    check_list(5434, sets);
    without.insert(without.begin(), 1);
    check_terms(3000, without);
}

// Sequences of 0 and 1 with the period n, up to i -> k i + t
void test_sequences_up_to_maps() {
    vector<Num> classes{1}, primitive;
    for (int n = 1; n <= 13; n++) {
        ll all = 0, without_shorter = 0;
        for (uint32_t word = 0; word < 1u << n; word++) {
            bool least = true, shorter = false;
            for (int k = 1; k <= n && least; k++) {
                if (gcd(k, n) != 1) continue;
                for (int t = 0; t < n && least; t++) {
                    uint32_t image = 0;
                    for (int i = 0; i < n; i++) image |= (word >> ((k * i + t) % n) & 1) << i;
                    least = image >= word;
                    shorter |= k == 1 && t && image == word;
                }
            }
            all += least;
            without_shorter += least && !shorter;
        }
        classes.push_back(all);
        primitive.push_back(without_shorter);
    }
    check_terms(2729, classes);
    check_terms(2730, primitive);
    // further: the average of 2^cycles over every map, without the shortcut for t
    for (int n : {51, 54, 56, 59, 60}) {
        __int128 sum = 0;
        ll maps = 0;
        for (int k = 1; k <= n; k++) {
            if (gcd(k, n) != 1) continue;
            for (int t = 0; t < n; t++) {
                ull seen = 0;
                int cycles = 0;
                for (int start = 0; start < n; start++) {
                    if (seen >> start & 1) continue;
                    cycles++;
                    for (int i = start; !(seen >> i & 1); i = (i * k + t) % n) seen |= 1ull << i;
                }
                sum += (__int128)1 << cycles;
                maps++;
            }
        }
        CHECK(sum % maps == 0);
        CHECK_EQUAL(term(2729, n).to_string(), Num((ll)(sum / maps)).to_string());
    }
    for (ll n : {51, 60, 72}) {  // every sequence has one shortest period
        Num sum = 0;
        for (ll d : divisors_of(n)) sum = sum + term(2730, d);
        CHECK_EQUAL(sum.to_string(), term(2729, n).to_string());
    }
}

void test_regular_sequences() {
    // one after the other, with the last number and the sum
    map<pair<ll, ll>, ll> ways{{{1, 1}, 1}};
    vector<Num> counts;
    for (int n = 2; n <= 9; n++) {
        map<pair<ll, ll>, ll> next;
        ll total = 0;
        for (const auto &[state, count] : ways)
            for (ll x = state.first; x <= state.second; x++) next[{x, state.second + x}] += count, total += count;
        counts.push_back(total);
        ways = next;
    }
    check_list(3513, counts);
    // A126796: n numbers 1 = x(1) <= x(2) <= ... with the sum s, for each s. The last one is at most half of it. With 9 numbers,
    // the sum is at most 2^8
    map<array<ll, 3>, ll> known;  // by how many numbers, their sum, and the last one
    const function<ll(ll, ll, ll)> with_sum = [&](ll count, ll sum, ll last) -> ll {
        if (count == 1) return sum == 1 && last == 1;
        if (last < 1 || 2 * last > sum) return 0;
        const auto found = known.find({count, sum, last});
        if (found != known.end()) return found->second;
        ll total = 0;
        for (ll before = 1; before <= last; before++) total += with_sum(count - 1, sum - last, before);
        return known[{count, sum, last}] = total;
    };
    ll total = 0;
    for (ll sum = 1; sum <= 256; sum++)
        for (ll last = 1; last <= sum; last++) total += with_sum(9, sum, last);
    CHECK_EQUAL(term(3513, 9).to_string(), Num(total).to_string());
}

void test_fibonacci_word() {
    string word = "0";
    while (word.size() < 30000) {
        string next;
        for (char c : word) next += c == '0' ? "01" : "0";
        word = next;
    }
    ll wrong = 0;
    for (size_t n = 0; n < 30000; n++) wrong += term(3849, (ll)n) != Num(word[n] - '0') || term(3842, (ll)n) != Num(word[n] - '0' + 1);
    CHECK_EQUAL(wrong, 0);
    // n is a sum of Fibonacci numbers that don't follow each other, and the letter is 1 if 1 is one of them
    vector<ll> fibonacci{1, 2};
    while (fibonacci.back() < 2000000000000000000) fibonacci.push_back(fibonacci.back() + fibonacci[fibonacci.size() - 2]);
    for (ll n : {1000000000000000000, 1000000000000000001, 999999999999999999, 123456789012345678, 2880067194370816119}) {
        ll rest = n;
        bool has_one = false;
        for (size_t i = fibonacci.size(); i-- > 0;)
            if (fibonacci[i] <= rest) rest -= fibonacci[i], has_one = i == 0;
        CHECK_EQUAL(term(3849, n).to_string(), Num((ll)has_one).to_string());
    }
}

void test_sturmian_words() {
    // words where two blocks of the same length never have numbers of 1 that differ by more than 1: all but 2 of them
    vector<Num> counts{1};  // the entry starts with 1, although there are 2 words with one letter
    for (int n = 2; n <= 16; n++) {
        ll balanced = 0;
        for (uint32_t word = 0; word < 1u << n; word++) {
            bool good = true;
            for (int size = 2; size < n && good; size++) {
                int least = size, most = 0;
                for (int i = 0; i + size <= n; i++) {
                    const int ones = __builtin_popcount(word >> i & ((1u << size) - 1));
                    least = min(least, ones), most = max(most, ones);
                }
                good = most - least <= 1;
            }
            balanced += good;
        }
        counts.push_back(balanced - 2);
    }
    check_terms(5819, counts);
    ll sum = 0, phi_sum = 0;
    for (ll n = 1; n <= 400; n++) {
        for (ll k = 1; k <= n; k++) phi_sum += gcd(k, n) == 1;
        sum += phi_sum;
        if (n > 1) CHECK_EQUAL(term(5819, n).to_string(), Num(sum - 1).to_string());
    }
    CHECK(!find_native(5819)->proven);
}

void test_rotations() {
    vector<Num> numbers;
    for (int k = 1; k <= 45; k++) {
        vector<BigInt> rotations;
        for (int first = 1; first <= k; first++) {
            string digits;
            for (int i = 0; i < k; i++) digits += std::to_string((first - 1 + i) % k + 1);
            rotations.push_back(BigInt(digits));
        }
        sort(rotations.begin(), rotations.end());
        numbers.insert(numbers.end(), rotations.begin(), rotations.end());
    }
    for (size_t i = 0; i < numbers.size(); i++) CHECK_EQUAL(term(1292, (ll)i + 1).to_string(), numbers[i].to_string());
    // the first and the last of 1, 2, ..., 1234: those that start with 1000 and with 999
    string from_999, from_1000;
    for (int i = 0; i < 1234; i++) {
        from_1000 += std::to_string((999 + i) % 1234 + 1);
        from_999 += std::to_string((998 + i) % 1234 + 1);
    }
    CHECK_EQUAL(term(1292, 1234 * 1233 / 2 + 1).to_string(), from_1000);
    CHECK_EQUAL(term(1292, 1234 * 1235 / 2).to_string(), from_999);
}

void test_stirling_numbers() {
    vector<Num> counts{1};
    const auto count = [](ll n) {
        vector<ll> row((size_t)n + 1);
        row[0] = 1 % n;
        for (ll m = 1; m <= n; m++) {
            for (ll k = m; k > 0; k--) row[k] = (row[k - 1] + k * row[k]) % n;
            row[0] = 0;
        }
        return n + 1 - std::count(row.begin(), row.end(), 0);
    };
    for (ll n = 1; n <= 420; n++) counts.push_back(count(n));
    check_all_terms(5128, counts);
    for (ll n : {4096, 10007, 10010}) CHECK_EQUAL(term(5128, n).to_string(), Num(count(n)).to_string());
}

void test_landau_values() {
    // all least common multiples of parts that add up to at most m
    set<Num> values;
    vector<set<ll>> multiples{{1}};
    for (ll m = 1; m <= 60; m++) {
        multiples.emplace_back();
        for (ll part = 1; part <= m; part++)
            for (ll x : multiples[m - part]) multiples[m].insert(lcm(x, part));
        values.insert(*multiples[m].rbegin());
    }
    check_list(2809, {values.begin(), values.end()});
}

// ---- strings ----

using Powers = vector<Mod>;  // the coefficients of 1, y, y^2, ...

// times 1 + sign y^k, or divided by 1 - y^k if the sign is 0
void times(Powers &series, size_t k, int sign) {
    if (sign) for (size_t i = series.size(); i-- > k;) series[i] += series[i - k] * sign;
    else for (size_t i = k; i < series.size(); i++) series[i] += series[i - k];
}

// States in 4 dimensions by their angle z^j, as products of all vibrations one after the other
void test_spins() {
    constexpr int SIZE = 190, MOST = 100;  // y = x^(1/2), and the angles from -MOST to MOST
    using Angles = vector<Powers>;
    const auto boson = [](Angles &states, int k) {  // divided by 1 - z y^k, and by 1 - y^k / z
        for (int a = 1; a <= 2 * MOST; a++)
            for (int i = k; i < SIZE; i++) states[a][i] += states[a - 1][i - k];
        for (int a = 2 * MOST; a-- > 0;)
            for (int i = k; i < SIZE; i++) states[a][i] += states[a + 1][i - k];
    };
    const auto fermion = [](Angles &states, int k) {  // times 1 + z y^k, and 1 + y^k / z
        for (int a = 2 * MOST; a > 0; a--)
            for (int i = SIZE; i-- > k;) states[a][i] += states[a - 1][i - k];
        for (int a = 0; a < 2 * MOST; a++)
            for (int i = SIZE; i-- > k;) states[a][i] += states[a + 1][i - k];
    };
    Angles bosonic(2 * MOST + 1, Powers(SIZE));
    bosonic[MOST][0] = 1;
    for (int k = 2; k < SIZE; k += 2) boson(bosonic, k);
    Angles first = bosonic, second = bosonic;
    for (int k = 1; k < SIZE; k += 2) fermion(first, k);
    for (int k = 2; k < SIZE; k += 2) fermion(second, k);
    const auto compare = [](int id, const Angles &states, int spin, int apart, int shift, bool twice = false) {
        vector<Mod> expected;
        for (ll n = find_native(id)->offset; 2 * n + shift < SIZE; n++) {
            const size_t i = (size_t)(2 * n + shift);
            expected.push_back(states[MOST + spin][i] - states[MOST + spin + apart][i]);
        }
        if (twice) expected[0] = 1;  // the entry has 1 in place of -1
        check_modulo(id, expected);
    };
    for (int spin = 0; spin <= 4; spin++) compare(5290 + spin, bosonic, spin, 1, 0);
    compare(5295, first, 0, 1, 0);
    compare(5296, first, 1, 1, 2);
    compare(5297, first, 2, 1, 2);
    compare(5298, first, 3, 1, 2);
    compare(5299, first, 0, 1, 1, true);
    compare(5300, first, 1, 1, 1);
    compare(5301, first, 2, 1, 1);
    compare(5302, first, 3, 1, 1);
    // with z^(1/2) + z^(-1/2), the angle 1/2 comes from 0 and 1, and 3/2 from 1 and 2
    compare(5303, second, 0, 2, 0);
}

void test_many_dimensions() {
    constexpr size_t SIZE = 500;
    Powers scalars(SIZE);
    scalars[0] = 1;
    for (size_t j = 1; j < SIZE; j++)
        for (size_t k = j; j + k < SIZE; k++) times(scalars, j + k, 0);  // v(j) . v(k)
    for (size_t k = 1; k < SIZE; k++) times(scalars, k, -1);
    check_modulo(5307, scalars);
    Powers vectors(SIZE);  // v(k) times a scalar
    for (size_t k = 1; k < SIZE; k++)
        for (size_t i = k; i < SIZE; i++) vectors[i] += scalars[i - k];
    check_modulo(5308, {vectors.begin() + 1, vectors.end()});
    Powers fermionic(SIZE);
    fermionic[0] = 1;
    for (size_t k = 2; k < SIZE; k++)
        for (size_t i = 1; i < k; i++) times(fermionic, k, 1), times(fermionic, k, 0);
    check_modulo(5309, fermionic);
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_periods,        test_sequences_up_to_maps, test_regular_sequences, test_fibonacci_word,
                                   test_sturmian_words, test_rotations,            test_stirling_numbers,  test_landau_values,
                                   test_spins,          test_many_dimensions};
    return run_part(tests, argc, argv);
}
