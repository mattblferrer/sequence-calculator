// The permutations of PW-1 against direct calculations from their definitions: all permutations one by one, or a second method
// modulo a prime further than their b-files go. The comparison with the published terms is in tools/check_native.cpp. The rules for
// words and permutations are in test_word_rules.cpp, and the other sequences of PW-1 in test_words.cpp.
//
// usage: test_permutations [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <deque>
#include <functional>
#include <map>
#include <set>

#include "modulo.hpp"
#include "native_checks.hpp"

namespace {

using Permutation = vector<int>;  // of 0, 1, ..., n - 1

Mod factorial(ll n) {
    static vector<Mod> all{1};
    while ((ll)all.size() <= n) all.push_back(all.back() * (ll)all.size());
    return all[n];
}

vector<Mod> derangements(ll n) {
    vector<Mod> d{1, 0};
    for (ll i = 2; i <= n; i++) d.push_back((d[i - 1] + d[i - 2]) * (i - 1));
    return d;
}

void check_term_modulo(int id, ll n, const Mod &expected) {
    const Mod value = (term(id, n) % Num(P)).small();
    if (!(value == expected)) cerr << a_number(id) << " at n = " << n << "\n";
    CHECK_EQUAL(value.v, expected.v);
}

// ---- all permutations, one by one ----

// The sum of value(p) over all permutations of n, for the terms of a sequence up to n = last
struct Counted {
    int id;
    ll first;  // the n from which the definition holds
    function<ll(const Permutation &)> value;
    ll divisor = 1;
};

void check_counted(const vector<Counted> &sequences, int last) {
    vector<vector<ll>> sums(sequences.size(), vector<ll>((size_t)last + 1));
    for (int n = 0; n <= last; n++) {
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do
            for (size_t i = 0; i < sequences.size(); i++)
                if (n >= sequences[i].first) sums[i][n] += sequences[i].value(p);
        while (next_permutation(p.begin(), p.end()));
    }
    for (size_t i = 0; i < sequences.size(); i++) {
        const Counted &s = sequences[i];
        for (ll n = max(s.first, find_native(s.id)->offset); n <= last; n++) {
            CHECK_EQUAL(sums[i][n] % s.divisor, 0);
            if (term(s.id, n) != Num(sums[i][n] / s.divisor)) cerr << a_number(s.id) << " at n = " << n << "\n";
            CHECK_EQUAL(term(s.id, n).to_string(), Num(sums[i][n] / s.divisor).to_string());
        }
    }
}

int neighbors(const Permutation &p, bool also_falling) {  // a, a + 1, and also a, a - 1
    int count = 0;
    for (size_t i = 1; i < p.size(); i++) count += p[i] == p[i - 1] + 1 || (also_falling && p[i] == p[i - 1] - 1);
    return count;
}

int three_in_a_row(const Permutation &p) {
    int count = 0;
    for (size_t i = 2; i < p.size(); i++) count += p[i] == p[i - 1] + 1 && p[i] == p[i - 2] + 2;
    return count;
}

int longest_blocks(const Permutation &p) {  // a, a + 1, ..., with at least 2 numbers
    int count = 0;
    for (size_t i = 1; i < p.size(); i++) count += p[i] == p[i - 1] + 1 && (i == 1 || p[i - 1] != p[i - 2] + 1);
    return count;
}

void test_neighbors_one_by_one() {
    vector<Counted> all{{2464, 0, [](const Permutation &p) { return neighbors(p, true) == 0; }},
                        {1266, 2, [](const Permutation &p) { return neighbors(p, true) == 0; }, 2}};
    const int with_neighbors[] = {130, 349, 1267, 1268};
    for (int k = 1; k <= 4; k++) all.push_back({with_neighbors[k - 1], 2, [k](const Permutation &p) { return neighbors(p, true) == k; }, 2});
    const int ascending[] = {274, 313, 1260, 1261};
    for (int k = 2; k <= 5; k++) all.push_back({ascending[k - 2], 1, [k](const Permutation &p) { return neighbors(p, false) == k; }});
    for (int k = 0; k <= 2; k++) all.push_back({2628 + k, 0, [k](const Permutation &p) { return three_in_a_row(p) == k; }});
    for (int k = 1; k <= 4; k++) all.push_back({1276 + k, 0, [k](const Permutation &p) { return longest_blocks(p) == k; }});
    check_counted(all, 8);
}

void test_places_one_by_one() {
    vector<Counted> all{{23, 0, [](const Permutation &p) {
                             int fixed = 0;
                             for (size_t i = 0; i < p.size(); i++) fixed += p[i] == (int)i;
                             return fixed % 2 ? -1 : 1;
                         }}};
    const int hits[] = {183, 476, 388, 380, 440, 470, 492, 500};
    for (int h = 0; h < 8; h++)
        all.push_back({hits[h], 3, [h](const Permutation &p) {
                           const int n = (int)p.size();
                           int count = 0;
                           for (int i = 0; i < n; i++) count += (p[i] - i + n) % n <= 2;
                           return count == h;
                       }});
    for (const auto &[id, spread] : {pair{4206, 2}, pair{4246, 3}})
        all.push_back({id, 1, [spread = spread](const Permutation &p) {
                           int sum = 0;
                           for (size_t i = 0; i < p.size(); i++) sum += (int)i * p[i];
                           return sum % (int)p.size() == spread;
                       }});
    // Mousetrap: counts 1, 2, 3, ... while turning over the cards. A card that is the count is a hit: it goes away, and the count
    // starts again. The game ends at a count of n without a hit
    const auto played = [](const Permutation &p) {
        deque<int> cards;
        for (int card : p) cards.push_back(card + 1);
        vector<int> taken;
        for (size_t count = 1; count <= p.size() && !cards.empty(); count++) {
            const int card = cards.front();
            cards.pop_front();
            if (card == (int)count) taken.push_back(card), count = 0;
            else cards.push_back(card);
        }
        return taken;
    };
    all.push_back({2469, 2, [played](const Permutation &p) { return played(p) == vector{2}; }});
    all.push_back({2468, 1, [played](const Permutation &p) {
                       const vector<int> taken = played(p);
                       return taken.size() > 1 && taken[0] == 2;
                   }});
    check_counted(all, 8);
}

vector<int> cycle_lengths(const Permutation &p) {
    vector<int> lengths;
    vector<char> seen(p.size());
    for (size_t i = 0; i < p.size(); i++) {
        int length = 0;
        for (size_t j = i; !seen[j]; j = (size_t)p[j]) seen[j] = 1, length++;
        if (length) lengths.push_back(length);
    }
    return lengths;
}

void test_cycles_one_by_one() {
    const auto of_cycles = [](const function<bool(const vector<int> &)> &holds) { return [holds](const Permutation &p) { return holds(cycle_lengths(p)); }; };
    const auto order = [](const vector<int> &lengths) {
        int result = 1;
        for (int length : lengths) result = lcm(result, length);
        return result;
    };
    const auto odd = [](const vector<int> &lengths) { return count_if(lengths.begin(), lengths.end(), [](int l) { return l % 2 == 0; }) % 2 == 1; };
    const auto least = [](const vector<int> &lengths) { return lengths.empty() ? 99 : *min_element(lengths.begin(), lengths.end()); };
    check_counted({{704, 0, of_cycles([=](const vector<int> &c) { return 2 % order(c) == 0 && !odd(c); })},
                   {1465, 0, of_cycles([=](const vector<int> &c) { return order(c) == 2 && odd(c); })},
                   {1189, 0, of_cycles([=](const vector<int> &c) { return order(c) == 2; })},
                   {1470, 0, of_cycles([=](const vector<int> &c) { return 3 % order(c) == 0; })},
                   {1471, 0, of_cycles([=](const vector<int> &c) { return order(c) == 3; })},
                   {1472, 0, of_cycles([=](const vector<int> &c) { return 4 % order(c) == 0; })},
                   {1473, 0, of_cycles([=](const vector<int> &c) { return order(c) == 4; })},
                   {5388, 0, of_cycles([=](const vector<int> &c) { return 1024 % order(c) == 0; })},
                   {5225, 0, of_cycles([](const vector<int> &c) { return set<int>(c.begin(), c.end()).size() == 1; })},
                   {5772, 0, of_cycles([](const vector<int> &c) { return set<int>(c.begin(), c.end()).size() == 2; })},
                   {3221, 0, of_cycles([=](const vector<int> &c) { return least(c) > 1 && !odd(c); })},
                   {483, 0, of_cycles([=](const vector<int> &c) { return least(c) > 1 && c.size() == 3; })}},
                  8);
    // squares: all products p p
    for (int n = 0; n <= 8; n++) {
        set<Permutation> squares;
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do {
            Permutation square;
            for (int x : p) square.push_back(p[x]);
            squares.insert(square);
        } while (next_permutation(p.begin(), p.end()));
        CHECK_EQUAL(term(3483, n).to_string(), Num((ll)squares.size()).to_string());
    }
}

int longest_increasing(const Permutation &p) {
    vector<int> ends;
    for (int x : p) {
        const auto at = lower_bound(ends.begin(), ends.end(), x);
        if (at == ends.end()) ends.push_back(x);
        else *at = x;
    }
    return (int)ends.size();
}

int longest_run(const Permutation &p) {  // that goes up or down
    int longest = min(1, (int)p.size()), now = 1;
    for (size_t i = 1; i < p.size(); i++) {
        now = i > 1 && (p[i] > p[i - 1]) == (p[i - 1] > p[i - 2]) ? now + 1 : 2;
        longest = max(longest, now);
    }
    return longest;
}

// No a < b < c < d in the order b, d, a, c or c, a, d, b, where d and a are neighbors
bool is_baxter(const Permutation &p) {
    for (size_t i = 1; i < p.size(); i++)
        for (size_t left = 0; left + 1 < i; left++)
            for (size_t right = i + 1; right < p.size(); right++) {
                const int x = p[left], y = p[i - 1], z = p[i], w = p[right];
                if ((z < x && x < w && w < y) || (y < w && w < x && x < z)) return false;
            }
    return true;
}

void test_shapes_one_by_one() {
    vector<Counted> all{{1181, 0, is_baxter},
                        {5802, 0, [](const Permutation &p) { return longest_increasing(p) <= 3; }},
                        {3316, 0, longest_increasing},
                        {1250, 3, [](const Permutation &p) { return longest_run(p) == 2; }},
                        {1758, 2, [](const Permutation &p) {  // n - 2 runs, so n - 3 turns
                             int turns = 0;
                             for (size_t i = 2; i < p.size(); i++) turns += (p[i] > p[i - 1]) != (p[i - 1] > p[i - 2]);
                             return turns == (int)p.size() - 3;
                         }}};
    for (int k = 3; k <= 7; k++) all.push_back({1451 + k, 0, [k](const Permutation &p) { return longest_increasing(p) == k; }});
    for (int k = 3; k <= 5; k++) all.push_back({1248 + k, 0, [k](const Permutation &p) { return longest_run(p) == k; }});
    check_counted(all, 8);
}

// ---- further than the b-files ----

// By the positions of the chosen hits: k pairs of neighbors in j blocks, each of which can go up or down
void test_neighbors() {
    const ll last = 600;
    vector<vector<Mod>> by_hits(5, vector<Mod>((size_t)last + 1));
    for (ll n = 0; n <= last; n++)
        for (ll k = 0; k < max(n, 1LL); k++) {
            Mod blocks = k == 0 ? 1 : 0;
            for (ll j = 1, two = 2; j <= min(k, n - k); j++, two = two * 2 % P) blocks += Mod(two) * choose(k - 1, j - 1) * choose(n - k, j);
            blocks = blocks * factorial(n - k);
            for (ll h = 0; h <= min(k, 4LL); h++) by_hits[h][n] += blocks * choose(k, h) * ((k - h) % 2 ? -1 : 1);
        }
    const Mod half = inverse(2);
    check_modulo(2464, by_hits[0]);
    check_modulo(1266, last, [&](ll n) { return by_hits[0][n] * half; });
    const int ids[] = {130, 349, 1267, 1268};
    for (int h = 1; h <= 4; h++) check_modulo(ids[h - 1], 260, [&](ll n) { return by_hits[h][n] * half; });
}

// By the longest blocks a, a + 1, ...: m of them can be in any order where no two belong together, which are D(m) + D(m - 1)
void test_blocks() {
    const vector<Mod> d = derangements(600);
    const auto orders = [&](ll m) { return m == 0 ? Mod(1) : d[m] + d[m - 1]; };
    // those with at most 2 numbers, of which n - m have 2
    check_modulo(2628, 600, [&](ll n) {
        Mod sum = 0;
        for (ll m = (n + 1) / 2; m <= n; m++) sum += orders(m) * choose(m, n - m);
        return sum;
    });
    // The numbers above 2 in each block add up to h, in j of the blocks. The others have 1 or 2
    for (ll h = 1; h <= 2; h++)
        check_modulo(2628 + (int)h, 300, [&](ll n) {
            Mod sum = 0;
            for (ll m = 1; m <= n; m++)
                for (ll j = 1; j <= h; j++) {
                    const ll twos = n - h - 2 * j - (m - j);  // of the other m - j
                    if (twos >= 0 && twos <= m - j) sum += orders(m) * choose(m, j) * choose(h - 1, j - 1) * choose(m - j, twos);
                }
            return sum;
        });
    for (int h = 1; h <= 4; h++)
        check_modulo(1276 + h, 300, [&](ll n) {
            Mod sum = 0;
            for (ll m = h; m < n; m++) sum += orders(m) * choose(m, h) * choose(n - m - 1, h - 1);
            return sum;
        });
    const int ids[] = {274, 313, 1260, 1261};
    for (int k = 2; k <= 5; k++) check_modulo(ids[k - 2], 600, [&](ll n) { return n > k ? choose(n - 1, k) * orders(n - k) : Mod(0); });
}

// Ways to place k rooks on the squares i, i + 1 and i + 2 modulo n of each row i, one row after the other
vector<Mod> circular_rooks(int n) {
    vector<Mod> total((size_t)n + 1);
    for (int first = 0; first < 4; first++) {  // which of the columns 0 and 1 the last two rows take
        map<int, vector<Mod>> ways;            // by which of the columns i, i + 1 and i + 2 are taken before row i
        ways[first] = {1};
        for (int i = 0; i < n; i++) {
            map<int, vector<Mod>> after;
            for (const auto &[taken, numbers] : ways)
                for (int column = -1; column < 3; column++) {
                    if (column >= 0 && (taken >> column & 1)) continue;
                    const int now = column < 0 ? taken : taken | 1 << column;
                    vector<Mod> &to = after[now >> 1];
                    to.resize((size_t)i + 2);
                    for (size_t k = 0; k < numbers.size(); k++) to[k + (column >= 0)] += numbers[k];
                }
            ways = after;
        }
        for (const auto &[taken, numbers] : ways)
            if (taken == first)
                for (size_t k = 0; k < numbers.size(); k++) total[k] += numbers[k];
    }
    return total;
}

void test_discordant() {
    const auto hits = [](ll n, ll h) {
        const vector<Mod> rooks = circular_rooks((int)n);
        Mod sum = 0;
        for (ll k = h; k <= n; k++) sum += rooks[k] * factorial(n - k) * choose(k, h) * ((k - h) % 2 ? -1 : 1);
        return sum;
    };
    check_modulo(183, 60, [&](ll n) { return n < 3 ? Mod(0) : hits(n, 0); });
    for (ll n : {201, 300}) check_term_modulo(183, n, hits(n, 0));
    const int ids[] = {476, 388, 380, 440, 470, 492, 500};
    for (int h = 1; h <= 7; h++) check_modulo(ids[h - 1], 45, [&](ll n) { return hits(n, h); });
    // Mousetrap after card 2: n - 1 cards, where one of 4 numbers in a row of two cards and three places, or one of n - 4 single
    // places, would be another hit
    const auto alone = [](ll n) {
        const Mod pairs[] = {1, 4, 3};  // ways to choose 0, 1 or 2 of the edges of a path with 4 edges
        Mod sum = 0;
        for (ll j = 0; j < 3; j++)
            for (ll k = 0; k <= n - 4 && j + k < n; k++) sum += pairs[j] * choose(n - 4, k) * factorial(n - 1 - j - k) * ((j + k) % 2 ? -1 : 1);
        return sum;
    };
    for (ll n = 5; n <= 250; n++) check_term_modulo(2469, n, alone(n));
    for (ll n = 5; n <= 250; n++) check_term_modulo(2468, n, factorial(n - 2) * (n - 2) - alone(n));
}

// Permutations by the length of the cycle with the last number, where weight(length) says how much such a cycle counts
vector<Mod> by_cycles(ll last, const function<ll(ll length)> &weight) {
    vector<Mod> counts{1};
    for (ll n = 1; n <= last; n++) {
        Mod sum = 0, orders = 1;  // (n - 1)! / (n - length)!
        for (ll length = 1; length <= n; length++) {
            if (const ll w = weight(length)) sum += counts[n - length] * orders * w;
            orders = orders * (n - length);
        }
        counts.push_back(sum);
    }
    return counts;
}

void test_cycles() {
    const auto dividing = [](ll last, ll order) { return by_cycles(last, [order](ll length) { return order % length == 0; }); };
    const auto from_one = [](vector<Mod> all) { return vector<Mod>(all.begin() + 1, all.end()); };
    const auto combined = [](const vector<Mod> &a, const vector<Mod> &b, ll factor, const Mod &scale) {
        vector<Mod> result;
        for (size_t i = 0; i < a.size(); i++) result.push_back((a[i] + b[i] * factor) * scale);
        return result;
    };
    const auto signs = [](ll last, ll least, ll most) {
        return by_cycles(last, [=](ll length) { return length < least || length > most ? 0 : length % 2 ? 1 : -1; });
    };
    const ll last = 900;
    const vector<Mod> one = dividing(last, 1), two = dividing(last, 2), three = dividing(last, 3), four = dividing(last, 4);
    check_modulo(704, combined(two, signs(last, 1, 2), 1, inverse(2)));
    check_modulo(1465, combined(two, signs(last, 1, 2), -1, inverse(2)));
    check_modulo(1189, from_one(combined(two, one, -1, 1)));
    check_modulo(1470, three);
    vector<Mod> exactly_three = combined(three, one, -1, 1), exactly_four = combined(four, two, -1, 1);
    const ll offset = find_native(1471)->offset;
    check_modulo(1471, vector<Mod>(exactly_three.begin() + offset, exactly_three.end()));
    check_modulo(1472, four);
    check_modulo(1473, from_one(exactly_four));
    check_modulo(5388, dividing(500, 1LL << 40));
    check_modulo(3221, combined(by_cycles(400, [](ll length) { return length > 1; }), signs(400, 2, 400), 1, inverse(2)));
    // the weight -1 for each fixed point
    check_modulo(23, by_cycles(500, [](ll length) { return length == 1 ? -1 : 1; }));
}

void test_cycle_lengths() {
    // j cycles of the length r: 1 / (j! r^j)
    const ll last = 500;
    const auto part = [](ll r, ll j) { return inverse(factorial(j)) * inverse(power(r, j)); };
    check_modulo(5225, last, [&](ll n) {
        Mod sum = 0;
        for (ll r : divisors_of(n)) sum += part(r, n / r);
        return sum * factorial(n);
    });
    vector<vector<Mod>> parts((size_t)last + 1);
    for (ll r = 1; r <= last; r++)
        for (ll j = 0; r * j <= last; j++) parts[r].push_back(part(r, j));
    vector<Mod> two((size_t)last + 1);
    for (ll r = 1; r <= last; r++)
        for (ll s = r + 1; r + s <= last; s++)
            for (ll i = 1; r * i + s <= last; i++)
                for (ll j = 1; r * i + s * j <= last; j++) two[r * i + s * j] += parts[r][i] * parts[s][j];
    check_modulo(5772, last, [&](ll n) { return two[n] * factorial(n); });
    // squares: an even number of cycles of each even length, and any number of the odd ones
    const ll most = 300;
    vector<Mod> squares((size_t)most + 1);
    squares[0] = 1;
    for (ll r = 1; r <= most; r++) {
        vector<Mod> next((size_t)most + 1);
        for (ll n = 0; n <= most; n++)
            for (ll j = 0; r * j <= n; j += r % 2 ? 1 : 2) next[n] += squares[n - r * j] * parts[r][j];
        squares = next;
    }
    check_modulo(3483, most, [&](ll n) { return squares[n] * factorial(n); });
}

// Permutations of n with k cycles of at least 2: n either joins one of the others, or a number that had none yet
void test_associated_stirling_numbers() {
    const ll last = 260;
    vector<vector<Mod>> d((size_t)last + 1, vector<Mod>((size_t)last + 1));
    d[0][0] = 1;
    for (ll n = 2; n <= last; n++)
        for (ll k = 1; k <= n; k++) d[n][k] = (d[n - 1][k] + d[n - 2][k - 1]) * (n - 1);
    check_modulo(483, last, [&](ll n) { return d[n][3]; });
    check_modulo(907, 125, [&](ll n) { return d[2 * n + 2][n]; });
    check_modulo(1784, 125, [&](ll n) { return n ? d[2 * n + 3][n] : Mod(1); });
    check_modulo(1785, 125, [&](ll n) { return n ? d[2 * n + 4][n] : Mod(1); });
}

void test_runs() {
    // By the number of runs that go up or down: P(n, k) = k P(n - 1, k) + 2 P(n - 1, k - 1) + (n - k) P(n - 1, k - 2) (Andre)
    vector<Mod> runs{0, 2}, alternating{1, 1, 2}, almost{0};  // for n = 2
    for (ll n = 3; n <= 600; n++) {
        vector<Mod> next((size_t)n);
        for (ll k = 1; k < n; k++)
            next[k] = (k < n - 1 ? runs[k] * k : Mod(0)) + runs[k - 1] * 2 + (k > 1 ? runs[k - 2] * (n - k) : Mod(0));
        runs = next;
        alternating.push_back(runs[n - 1]);
        almost.push_back(runs[n - 2]);
    }
    check_modulo(1250, alternating);
    check_modulo(1758, almost);
    // By the rank of the last number and the length of the last run, for runs of at most "most" numbers. Turning the
    // permutation upside down exchanges the directions, so this only has those that go up in the end
    const ll last = 480;
    const auto at_most = [&](int most) {
        vector<Mod> totals{1, 1};
        vector<vector<Mod>> up((size_t)most + 1, vector<Mod>{0});  // up[length][rank]
        up[1] = {1};                                              // a single number, which is the end of both kinds
        for (ll n = 2; n <= last; n++) {
            vector<vector<Mod>> next((size_t)most + 1, vector<Mod>((size_t)n));
            Mod total = 0;
            for (int length = 2; length <= most; length++) {
                Mod below = 0;
                for (ll rank = 1; rank < n; rank++) {
                    below += up[length - 1][rank - 1];
                    next[length][rank] += below;
                }
            }
            // after a run that goes down, where the rank r is n - 2 - r upside down
            for (int length = 2; length <= most; length++) {
                Mod below = 0;
                for (ll rank = 1; rank < n; rank++) {
                    below += up[length][n - 1 - rank];
                    next[2][rank] += below;
                }
            }
            for (const auto &numbers : next)
                for (const Mod &x : numbers) total += x;
            totals.push_back(total * 2);
            up = next;
        }
        return totals;
    };
    vector<Mod> shorter = at_most(2);
    for (int k = 3; k <= 5; k++) {
        const vector<Mod> longer = at_most(k);
        check_modulo(1248 + k, last, [&](ll n) { return longer[n] - shorter[n]; });
        shorter = longer;
    }
}

// Permutations whose longest increasing subsequence has at most "rows" numbers, as pairs of standard Young tableaux with the
// same shape and at most so many rows (Schensted): the sum of the squares of n! (the product of l(i) - l(j)) / (l(1)! l(2)! ...)
// with l(i) = part i + rows - i, where the parts add up to n
Mod pairs_of_tableaux(ll n, int rows) {
    vector<Mod> inverted;
    for (ll i = 0; i <= n + rows; i++) inverted.push_back(inverse(factorial(i)));
    vector<ll> l;
    Mod sum = 0;
    const function<void(ll, ll, Mod)> add = [&](ll left, ll most, Mod product) {
        const int row = (int)l.size();
        const ll rest = rows - row - 1;
        for (ll part = rest ? (left + rest) / (rest + 1) : left; part <= min(left, most); part++) {
            const ll next = part + rest;
            Mod with = product * inverted[next];
            for (ll other : l) with = with * (other - next);
            if (!rest) {
                sum += with * with;
                continue;
            }
            l.push_back(next);
            add(left - part, part, with);
            l.pop_back();
        }
    };
    add(n, n, factorial(n));
    return sum;
}

void test_increasing_subsequences() {
    for (ll n : {1, 2, 3, 4, 7, 20, 500, 1061}) check_term_modulo(5802, n, pairs_of_tableaux(n, 3));
    const auto check_exactly = [](int k, ll n) { check_term_modulo(1451 + k, n, pairs_of_tableaux(n, k) - pairs_of_tableaux(n, k - 1)); };
    for (int k = 3; k <= 7; k++)
        for (ll n : {k, k + 1, k + 2, 30}) check_exactly(k, n);
    check_exactly(3, 1001);
    check_exactly(4, 301);
    check_exactly(5, 260);
    check_exactly(6, 176);
}

void test_seven_numbers() {
    check_term_modulo(1458, 151, pairs_of_tableaux(151, 7) - pairs_of_tableaux(151, 6));
}

void test_lengths_of_subsequences() {
    for (ll n : {1, 2, 10, 25, 36}) {
        Mod sum = 0;
        for (int k = 0; k < n; k++) sum += factorial(n) - (k ? pairs_of_tableaux(n, k) : Mod(0));
        check_term_modulo(3316, n, sum);
    }
}

void test_spread() {
    // all sets of numbers for the first places, by the sum modulo n
    for (int n = 3; n <= 15; n++) {
        vector<vector<ll>> ways((size_t)1 << n, vector<ll>((size_t)n));
        ways[0][0] = 1;
        for (size_t set = 1; set < ways.size(); set++)
            for (int number = 0; number < n; number++)
                if (set >> number & 1)
                    for (int sum = 0; sum < n; sum++)
                        ways[set][(size_t)((sum + (__builtin_popcountll(set) - 1) * number) % n)] += ways[set ^ (size_t)1 << number][sum];
        CHECK_EQUAL(term(4206, n).to_string(), Num(ways.back()[2]).to_string());
        if (n > 3) CHECK_EQUAL(term(4246, n).to_string(), Num(ways.back()[3]).to_string());
    }
    // For a prime n, multiplying all p(i) by 2, 3, ... shows that every spread except 0 comes as often, such as 2 and 3
    for (ll n : {17, 19, 23}) CHECK_EQUAL(term(4206, n).to_string(), term(4246, n).to_string());
}

void test_other_formulas() {
    check_modulo(1181, 1300, [](ll n) {  // the sum of Chung, Graham, Hoggatt and Kleiman
        Mod sum = 0;
        for (ll k = 1; k <= n; k++) sum += choose(n + 1, k - 1) * choose(n + 1, k) * choose(n + 1, k + 1);
        return n ? sum * inverse(choose(n + 1, 1) * choose(n + 1, 2)) : Mod(1);
    });
    check_modulo(1540, 600, [](ll n) {  // the entry: -1 + n! (1 + 1/2! + 1/4! + ...)
        Mod sum = -1;
        for (ll k = 0; 2 * k <= n; k++) sum += factorial(n) * inverse(factorial(2 * k));
        return sum;
    });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_neighbors_one_by_one,
                                   test_places_one_by_one,
                                   test_cycles_one_by_one,
                                   test_shapes_one_by_one,
                                   test_neighbors,
                                   test_blocks,
                                   test_discordant,
                                   test_cycles,
                                   test_cycle_lengths,
                                   test_associated_stirling_numbers,
                                   test_runs,
                                   test_increasing_subsequences,
                                   test_seven_numbers,
                                   test_lengths_of_subsequences,
                                   test_spread,
                                   test_other_formulas};
    return run_part(tests, argc, argv);
}
