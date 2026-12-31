// The sequences of number_sequences.cpp, square_sums.cpp and the formulas of NS-1, against direct calculations from their
// definitions, further than the OEIS entries go, or against a second method. The comparison with the published terms is in
// tools/check_native.cpp.
//
// usage: test_number_sequences [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <map>
#include <set>

#include "native/tools.hpp"
#include "num/big_math.hpp"
#include "native_checks.hpp"

namespace {

ll digit_sum(ll n) { return n ? digit_sum(n / 10) + n % 10 : 0; }

void test_fibonacci() {
    vector<Num> expected;
    ll a = 0, b = 1;  // F(m) and F(m + 1) mod 10^7
    for (ll m = 0; m < 2000000; m++) {
        ll ten = 10;
        while (ten <= m) ten *= 10;
        if (a % ten == m) expected.push_back(m);
        const ll next = (a + b) % 10000000;
        a = b, b = next;
    }
    check_list(350, expected);
}

void test_digit_sums() {
    vector<Num> expected;
    for (ll k = 1; k < 5000000; k++)
        if (const ll sum = digit_sum(k); k % sum == 0 && isqrt(k / sum) * isqrt(k / sum) == k / sum) expected.push_back(k);
    check_list(1102, expected);
}

void test_reversed() {
    vector<Num> expected;
    for (ll first = 10; first <= 1000000000; first *= 10)
        for (ll k = first; 9 * k < 10 * first; k++) {  // otherwise 9k has more digits
            ll reversed = 0;
            for (ll rest = k; rest; rest /= 10) reversed = 10 * reversed + rest % 10;
            if (reversed == 9 * k) expected.push_back(k);
        }
    CHECK_EQUAL(expected.size(), size_t{11});
    check_list(1232, expected);
}

// The numbers that are s - 2k t come from 0 by the steps x -> 4x + d, where d is 0, 1, -2k or 1 - 2k. If two of these d are
// the same mod 4, some numbers have two pairs s, t. The numbers up to 2k/3 come from others up to there.
void test_good_pairs() {
    vector<Num> expected;
    for (ll k = 1; expected.size() < 50; k++) {  // 44 are in the entry
        const set<ll> rests{0, 1, 2 * k % 4, (2 * k + 1) % 4};
        if (rests.size() < 4) continue;
        const ll most = 2 * k / 3;
        vector<char> reached((size_t)most + 1);
        vector<ll> waiting{0};
        reached[0] = 1;
        for (size_t i = 0; i < waiting.size(); i++)
            for (ll digit : {0LL, 1LL, -2 * k, 1 - 2 * k})
                if (const ll x = 4 * waiting[i] + digit; x >= 0 && x <= most && !reached[(size_t)x]) reached[(size_t)x] = 1, waiting.push_back(x);
        if ((ll)waiting.size() == most + 1) expected.push_back(k);
    }
    check_list(696, expected);
}

void test_kempner() {
    vector<Num> expected;
    for (ll n = 1; n <= 3000; n++) {
        ll m = 1;
        for (ll factorial = 1 % n; factorial != 0; factorial = factorial * m % n) m++;
        expected.push_back(m);
    }
    check_terms(2034, expected);
    CHECK_EQUAL(term(2034, power(2, 62)).to_string(), "64");  // 64! has 63 factors 2, and 63! has 57
    CHECK_EQUAL(term(2034, power(3, 39)).to_string(), "81");  // 81! has 40 factors 3, and 78! has 36
    CHECK_EQUAL(term(2034, 1000000007LL * 6).to_string(), "1000000007");
}

// Dirichlet: h(-p) is the sum of (a/p) for 0 < a < p/2, divided by 2 - (2/p), for p = 3 mod 4 and p > 3
void test_class_numbers() {
    vector<Num> expected{1};
    for (ll p = 7; p < 20000; p += 4) {
        if (!is_prime(p)) continue;
        ll sum = 0;
        for (ll a = 1; 2 * a < p; a++) sum += jacobi(a, p);
        expected.push_back(sum / (2 - jacobi(2, p)));
    }
    check_list(2143, expected);
}

void test_proth() {
    vector<Num> expected;
    BigInt power = 25;
    for (ll k = 1; k <= 400; k++) {
        power = power * BigInt(4);
        if (primality(Num(power + BigInt(1)), no_limits) != Primality::Composite) expected.push_back(k);
    }
    check_list(2263, expected);
}

void test_tetrahedral() {
    constexpr ll MOST = 6000;
    const auto tetrahedral = [](ll k) { return k * (k + 1) * (k + 2) / 6; };
    vector<Num> expected;
    for (ll k = 1; k <= MOST; k++)
        for (ll a = 1, b = k; a <= b;) {
            const ll sum = tetrahedral(a) + tetrahedral(b);
            if (sum == tetrahedral(k)) {
                expected.push_back(k);
                break;
            }
            if (sum < tetrahedral(k)) a++;
            else b--;
        }
    check_list(2311, expected);
}

// {x, y} for each prime x^2 + d y^2, by trying all of them
void check_form(ll d, int id_of_x, int id_of_y, const function<bool(ll x, ll y)> &wanted) {
    constexpr ll BOUND = 200000;
    map<ll, pair<ll, ll>> found;
    for (ll x = 0; x * x <= BOUND; x++)
        for (ll y = 0; x * x + d * y * y <= BOUND; y++)
            if (is_prime(x * x + d * y * y) && wanted(x, y)) found[x * x + d * y * y] = {x, y};
    vector<Num> all_x, all_y;
    for (const auto &[p, solution] : found) all_x.push_back(solution.first), all_y.push_back(solution.second);
    if (id_of_x) check_list(id_of_x, all_x);
    if (id_of_y) check_list(id_of_y, all_y);
}

void test_forms() {
    const auto any = [](ll, ll) { return true; };
    check_form(1, 2331, 0, [](ll x, ll y) { return x <= y; });
    check_form(2, 2332, 2333, any);
    check_form(7, 2344, 0, any);
}

void test_form_with_minus() {
    map<ll, pair<ll, ll>> found;
    for (ll y = 1; y <= 400; y++)
        for (ll x = 1; x * x - 5 * y * y <= 100000; x++)
            if (const ll p = x * x - 5 * y * y; p > 1 && is_prime(p)) found.try_emplace(p, x, y);
    vector<Num> all_x, all_y;
    for (const auto &[p, solution] : found) all_x.push_back(solution.first), all_y.push_back(solution.second);
    check_list(2340, all_x);
    check_list(2341, all_y);
}

// All runs with a square as their sum that start early enough have to be found. The smallest one for some k is very long, so
// this can't show that the other k have none. The b-files can, up to k = 250,000.
void test_runs_of_squares(int id, ll step) {
    constexpr ll MOST = 2000;
    const vector<Num> listed = find_native(id)->list(3000, no_limits);
    for (ll k = 1; k <= MOST; k++) {
        ll sum = 0;
        for (ll i = 0; i < k; i++) sum += (1 + step * i) * (1 + step * i);
        bool found = false;
        for (ll x = 1; x <= 300000 && !found; x += step) {
            const ll root = isqrt(sum), last = x + step * k;
            found = root * root == sum;
            sum += last * last - x * x;
        }
        if (found) CHECK(binary_search(listed.begin(), listed.end(), Num(k)));
    }
}
void test_consecutive_squares() { test_runs_of_squares(1032, 1); }
void test_odd_squares() { test_runs_of_squares(1033, 2); }

// ---- formulas ----

void test_formulas_for_numbers() {
    check_search(37, 1, 20000, [](ll n) { return isqrt(n) * isqrt(n) != n; });
    vector<Num> sums, mersenne;
    for (ll p = 2, next; p < 1000; p = next) {
        next = next_prime(p);
        sums.push_back(p + next);
        BigInt power = 1;
        for (ll i = 0; i < p; i++) power = power * BigInt(2);
        mersenne.push_back(Num(power - BigInt(1)));
    }
    check_terms(1043, sums);
    check_terms(1348, mersenne);
    for (const auto &[id, base] : vector<pair<int, ll>>{{1737, 2}, {1739, 4}, {1740, 5}, {1741, 6}})
        check_function(id, 2000, [base = base](ll n) {
            string digits;
            for (ll rest = n * n; rest; rest /= base) digits += (char)('0' + rest % base);
            reverse(digits.begin(), digits.end());
            return Num(digits.empty() ? "0" : digits);
        });
    check_function(462, 500, [](ll n) {  // the largest triangular numbers first
        Num value = 0;
        for (ll t = 40; t > 0; t--)
            while (t * (t + 1) / 2 <= n) {
                n -= t * (t + 1) / 2;
                value = value + Num("1" + string((size_t)t - 1, '0'));
            }
        CHECK_EQUAL(n, 0LL);
        return value;
    });
}

// In Connell's 3-Wythoff game, the v-piles with i = 1 and the u-piles with i = 2 have each number from 0 on once
void test_piles() {
    vector<ll> all;
    for (ll n = 0; n < 3000; n++) all.push_back(term(1958, n).small());
    for (ll n = 0; term(1959, n) < Num(all[2999]); n++) all.push_back(term(1959, n).small());
    sort(all.begin(), all.end());
    for (size_t i = 0; i < all.size(); i++) CHECK_EQUAL(all[i], (ll)i);
}

void test_permutations() {
    // how many permutations of n things leave this many where they are, and the menage numbers
    vector<vector<ll>> fixed(9, vector<ll>(10));
    vector<ll> menage{1, -1};
    for (size_t n = 0; n <= 8; n++) {
        vector<size_t> order(n);
        iota(order.begin(), order.end(), size_t{0});
        ll apart = 0;
        do {
            size_t same = 0, next = 0;
            for (size_t i = 0; i < n; i++) same += order[i] == i, next += order[i] == (i + 1) % n;
            fixed[n][same]++;
            apart += same + next == 0;
        } while (next_permutation(order.begin(), order.end()));
        if (n > 1) menage.push_back(apart);
    }
    for (const auto &[id, count] : vector<pair<int, size_t>>{{240, 1}, {387, 2}, {449, 3}, {475, 4}})
        check_function(id, 8, [&, count = count](ll n) { return fixed[(size_t)n][count]; });
    check_function(179, 8, [&](ll n) { return menage[(size_t)n]; });
    // Touchard's sum, for larger n
    for (ll n : {50, 451, 500}) {
        Num sum = 0;
        for (ll k = 0; k <= n; k++) {
            const Num product = Num(2 * n) * Num(binomial(BigInt(2 * n - k), k, no_limits)) * factorial(n - k, no_limits) / Num(2 * n - k);
            sum = k % 2 ? sum - product : sum + product;
        }
        CHECK_EQUAL(term(179, n).to_string(), sum.to_string());
    }
}

// A000206: circles of 2n zeros and ones with an even number of ones. Turning, reflecting, and swapping 0 and 1 give the same
// one. Burnside: the average number of circles that each of these 8n symmetries leaves as they are.
void test_even_circles() {
    check_function(206, 60, [](ll n) {
        if (n == 0) return Num(1);
        const ll size = 2 * n;
        BigInt sum = 0;
        for (ll turn = 0; turn < size; turn++)
            for (bool reflected : {false, true}) {
                ll cycles = 0;
                bool odd_length = false, odd_half = false, all_even = true;
                vector<char> seen((size_t)size);
                for (ll start = 0; start < size; start++) {
                    if (seen[(size_t)start]) continue;
                    ll length = 0;
                    for (ll i = start; !seen[(size_t)i]; i = ((reflected ? -i : i) + turn + size) % size) seen[(size_t)i] = 1, length++;
                    cycles++;
                    if (length % 2) odd_length = true, all_even = false;
                    else if (length / 2 % 2) odd_half = !odd_half;
                }
                // Each cycle is all 0 or all 1. If one of them has an odd length, half of these have an even number of ones.
                sum = sum + big_pow(2, odd_length ? cycles - 1 : cycles, no_limits);
                // With the swap, 0 and 1 alternate in each cycle, so that half of it is 1
                if (all_even && !odd_half) sum = sum + big_pow(2, cycles, no_limits);
            }
        return Num(sum / BigInt(4 * size));
    });
}

// A002216: trees of n hexagons, where each two neighbors share a side and no three share a corner. Counted with one hexagon
// marked, plus with one shared side marked, minus with both marked, one next to the other. Each tree is counted once then,
// because it has one hexagon more than shared sides.
void test_trees_of_hexagons() {
    constexpr size_t SIZE = 61;
    using Series = vector<BigInt>;
    const auto times = [](const Series &a, const Series &b) {
        Series product(SIZE);
        for (size_t i = 0; i < SIZE; i++)
            for (size_t j = 0; i + j < SIZE; j++) product[i + j] = product[i + j] + a[i] * b[j];
        return product;
    };
    const auto spread = [](const Series &a, size_t step) {  // a(x^step)
        Series result(SIZE);
        for (size_t i = 0; i * step < SIZE; i++) result[i * step] = a[i];
        return result;
    };
    // The trees on one side of a side: the next hexagon has others on 1 of 3 sides, or on 2. The same for those that are their
    // own mirror image.
    Series all(SIZE), mirrored(SIZE);
    for (size_t round = 1; round < SIZE; round++) {  // each round gives one more term
        const Series square = times(all, all), pairs = spread(all, 2);
        Series next_all(SIZE), next_mirrored(SIZE);
        next_all[1] = next_mirrored[1] = 1;
        for (size_t i = 1; i < SIZE; i++) {
            next_all[i] = next_all[i] + BigInt(3) * all[i - 1] + square[i - 1];
            next_mirrored[i] = next_mirrored[i] + mirrored[i - 1] + pairs[i - 1];
        }
        all = next_all, mirrored = next_mirrored;
    }
    const Series square = times(all, all), cube = times(square, all), pairs = spread(all, 2), triples = spread(all, 3);
    const Series mirrored_square = times(mirrored, mirrored), mirrored_and_pair = times(mirrored, pairs);
    check_function(2216, SIZE - 1, [&](ll n) {
        if (n == 0) return Num(0);
        const size_t i = (size_t)n, rest = i - 1;
        // the 12 symmetries of the marked hexagon: none, 2 turns by 120 degrees, 1 by 180, and 3 reflections of each kind. The
        // turns by 60 degrees only leave a single hexagon as it is.
        BigInt hexagon = BigInt(6) * all[rest] + BigInt(9) * square[rest] + BigInt(2) * cube[rest] + BigInt(4) * triples[rest] +
                         BigInt(3) * pairs[rest] + BigInt(3) * pairs[rest] +
                         BigInt(3) * (BigInt(2) * mirrored[rest] + mirrored_square[rest] + BigInt(2) * pairs[rest] + BigInt(2) * mirrored_and_pair[rest]);
        if (rest == 0) hexagon = hexagon + BigInt(12);
        const BigInt side = (square[i] + mirrored_square[i] + BigInt(2) * pairs[i]) / BigInt(4);
        const BigInt both = (square[i] + mirrored_square[i]) / BigInt(2);
        return Num(hexagon / BigInt(12) + side - both);
    });
}

}  // namespace

int main(int argc, char **argv) {
    return run_part({test_fibonacci, test_digit_sums, test_reversed, test_good_pairs, test_kempner, test_class_numbers, test_proth,
                     test_tetrahedral, test_forms, test_form_with_minus, test_consecutive_squares, test_odd_squares,
                     test_formulas_for_numbers, [] { test_piles(), test_permutations(); }, test_even_circles,
                     test_trees_of_hexagons},
                    argc, argv);
}
