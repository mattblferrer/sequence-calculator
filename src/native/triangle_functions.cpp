// The sequences of the family TR that need more than a layout and a formula. The others are in triangle_table.cpp.

#include <bit>
#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

// ---- Fibonacci numbers and fractions ----

// A003603, the row of the Wythoff array that has n: https://oeis.org/A003603
// The next number in a row of the array has the same sum of Fibonacci numbers that aren't neighbors (Zeckendorf), but with each
// index one higher. The first one of row r has F(2) = 1 in it, and the rest of it is that sum for r - 1, two indices higher.
static Num wythoff_row(const Num &n, Limits &) {
    vector<ll> fibonacci{0, 1, 1};
    while (fibonacci.back() <= n.small() - fibonacci[fibonacci.size() - 2]) {
        const ll next = fibonacci.back() + fibonacci[fibonacci.size() - 2];
        fibonacci.push_back(next);
    }
    vector<size_t> indices;  // the largest first
    ll rest = n.small();
    for (size_t i = fibonacci.size() - 1; i >= 2; i--)
        if (fibonacci[i] <= rest) rest -= fibonacci[i], indices.push_back(i);
    ll row = 1;
    for (size_t i = 0; i + 1 < indices.size(); i++) row += fibonacci[indices[i] - indices.back()];
    return row;
}

// Stern's diatomic sequence A002487
static ll stern(ll n) {
    ll now = 0, next = 1;
    for (; n > 0; n /= 2) (n % 2 ? now : next) += n % 2 ? next : now;
    return now;
}

// A007305, numerators in the Stern-Brocot tree: https://oeis.org/A007305, "Comments", Yurramendi
// After 0 and 1, the rows have 2^m numbers, and all of them start with the same ones: Stern's sequence at 1, 3, 5, ...
static Num tree_numerator(const Num &n, Limits &) {
    if (n < Num(2)) return n;
    const ll place = n.small() - 1;
    return stern(2 * (place - (ll)bit_floor((uint64_t)place)) + 1);
}

// The Farey series of order m has 1 + phi(1) + ... + phi(m) fractions. This finds the order and the place for the n-th term
// (from 0 on) of all series, one after the other.
static pair<ll, ll> farey_place(ll n, Limits &limits) {
    for (ll size = 100 + (ll)cbrt(12.0 * (double)n);; size *= 2) {
        vector<ll> phi((size_t)size + 1);
        for (ll m = 0; m <= size; m++) phi[(size_t)m] = m;
        for (ll p = 2; p <= size; p++) {
            if (phi[(size_t)p] != p) continue;
            limits.tick(size / p);
            for (ll m = p; m <= size; m += p) phi[(size_t)m] -= phi[(size_t)m] / p;
        }
        ll left = n, length = 1;
        for (ll order = 1; order <= size; order++) {
            length += phi[(size_t)order];
            if (left < length) return {order, left};
            left -= length;
        }
    }
}

// goes through a Farey series: after a/b and c/d comes (q c - a) / (q d - b) with q = floor((order + b) / d)
struct Farey {
    ll order, a = 0, b = 1, c = 1, d;
    explicit Farey(ll order): order(order), d(order) {}
    void step() {
        const ll q = (order + b) / d, next_top = q * c - a, next_bottom = q * d - b;
        a = c, b = d, c = next_top, d = next_bottom;
    }
};

// A006842 and A006843: https://oeis.org/A006842
static pair<ll, ll> farey_fraction(ll n, Limits &limits) {
    const auto [order, place] = farey_place(n, limits);
    Farey series(order);
    for (ll i = 0; i < place; i++) {
        if (i % 1024 == 0) limits.tick(4096);
        series.step();
    }
    return {series.a, series.b};
}
static Num farey_numerator(const Num &n, Limits &limits) { return farey_fraction(n.small() - 1, limits).first; }
static Num farey_denominator(const Num &n, Limits &limits) { return farey_fraction(n.small() - 1, limits).second; }

static vector<Num> farey_list(ll n, bool numerators, Limits &limits) {
    vector<Num> terms;
    for (ll order = 1; (ll)terms.size() < n; order++) {
        Farey series(order);
        for (bool last = false; !last && (ll)terms.size() < n; series.step()) {
            terms.push_back(numerators ? series.a : series.b);
            last = series.a == series.b;  // 1/1
            limits.tick(10);
        }
    }
    return terms;
}

// ---- digits ----

// A007376, the digits of 0, 1, 2, 3, ...: https://oeis.org/A007376
static Num digit_of_all_numbers(const Num &n, Limits &) {
    ll place = n.small() - 1, smallest = 1, length = 1;
    if (place < 0) return 0;
    for (; place >= 9 * smallest * length; smallest *= 10, length++) place -= 9 * smallest * length;
    ll number = smallest + place / length;
    for (ll i = place % length; i < length - 1; i++) number /= 10;
    return number % 10;
}

// ---- searches ----

// A005239: https://oeis.org/A005239
// C(k) says how often phi has to be applied to k > 2 to get 2. Shapiro: C(ab) is C(a) + C(b), or 1 more if both are even. So for an
// odd prime p, with p - 1 = 2^e m for an odd m, C(p) = 1 + C(p - 1) = C(m) + e, because C(2^e) = e - 1. These are the k with
// 2^C(k) < k < 2^(C(k) + 1), and all of them are odd, because an even k is at least 2^(C(k) + 1).
static vector<Num> first_section(ll n, Limits &limits) {
    for (ll size = 1 << 12;; size *= 2) {
        vector<unsigned char> steps((size_t)size / 2);  // C(2i + 1)
        vector<ll> primes;
        vector<char> composite((size_t)size / 2);
        vector<Num> terms;
        for (ll k = 3; k < size; k += 2) {
            const size_t i = (size_t)k / 2;
            if (!composite[i]) {
                const int e = countr_zero((uint64_t)k - 1);
                steps[i] = (unsigned char)(steps[(size_t)((k - 1) >> e) / 2] + e);
                primes.push_back(k);
            }
            for (ll p : primes) {  // k p, where p is its smallest prime
                if (k * p >= size) break;
                composite[(size_t)(k * p / 2)] = 1;
                steps[(size_t)(k * p / 2)] = (unsigned char)(steps[i] + steps[(size_t)p / 2]);
                if (k % p == 0) break;
            }
            limits.tick(10);
            if (steps[i] != bit_width((uint64_t)k) - 1) continue;
            terms.push_back(k);
            if ((ll)terms.size() == n) return terms;
        }
    }
}

// ---- games ----

// A004481, the queen that the players only move toward the corner: https://oeis.org/A004481
// T(a, b) is the least number that isn't one of T(a, y), T(x, b) and T(a - i, b - i) for smaller y and x, and i > 0. T(a, b) =
// T(b, a), so the numbers in column b are those in row b. It is at most the number of these, below 3 (a + b) / 2.
static vector<Num> queen_table(ll n, Limits &limits) {
    const ll last = (isqrt(8 * (n - 1) + 1) - 1) / 2;  // the last antidiagonal
    const size_t words = (size_t)(3 * last / 2 / 64 + 2);
    using Set = vector<uint64_t>;
    vector<Set> in_row((size_t)last + 1, Set(words)), in_diagonal((size_t)last + 1, Set(words));
    vector<Num> terms;
    const auto add = [](Set &set, ll value) { set[(size_t)value / 64] |= 1ULL << (value % 64); };
    for (ll sum = 0; sum <= last; sum++) {
        vector<ll> values((size_t)sum + 1);
        for (ll a = 0; 2 * a <= sum; a++) {
            const ll b = sum - a;
            const Set &row = in_row[(size_t)a], &column = in_row[(size_t)b];
            Set &diagonal = in_diagonal[(size_t)(b - a)];
            size_t word = 0;
            while ((row[word] | column[word] | diagonal[word]) == ~0ULL) word++;
            const ll value = (ll)word * 64 + countr_one(row[word] | column[word] | diagonal[word]);
            limits.tick(20 + (ll)word);
            values[(size_t)a] = values[(size_t)b] = value;
            add(diagonal, value);
        }
        for (ll a = 0; a <= sum; a++) {
            add(in_row[(size_t)a], values[(size_t)a]);
            if ((ll)terms.size() < n) terms.push_back(values[(size_t)a]);
        }
    }
    return terms;
}
static vector<Num> queen_list(ll n, Limits &limits) { return queen_table(n + 1, limits); }

// ---- counting ----

// A007723, the number of M-sequences: https://oeis.org/A007723, "Formula", Ter
// L(p, m, k) is the sum of L(p - 1, m, i) L(p, i - 1, k - 1) for i from k to m, but 1 for k = -1 and k = m. L(0, m, k) is 0 for the
// others. The entry is the sum over all k from -1 to m, in the antidiagonals of p >= 0 and m >= -1.
static vector<Num> m_sequences(ll n, Limits &limits) {
    const ll last = (isqrt(8 * n + 1) - 1) / 2;
    using Table = vector<vector<BigInt>>;  // [m][k + 1]
    Table before;
    vector<Num> terms((size_t)((last + 1) * (last + 2) / 2));
    for (ll p = 0; p <= last; p++) {
        Table now((size_t)(last - p));  // for m up to last - p - 1
        const auto store = [&](ll m, const BigInt &sum) {
            const ll row = p + m + 1;
            terms[(size_t)(row * (row + 1) / 2 + m + 1)] = sum;
        };
        store(-1, 1);
        for (ll m = 0; m < last - p; m++) {
            vector<BigInt> &entries = now[(size_t)m];
            entries.assign((size_t)m + 2, 0);
            entries[0] = entries[(size_t)m + 1] = 1;
            if (p > 0)
                for (ll k = 0; k < m; k++) {
                    SumOfProducts sum;
                    for (ll i = k; i <= m; i++) {
                        // L(p, i - 1, k - 1), where m = -1 only has k = -1
                        const BigInt &other = i == 0 ? entries[0] : now[(size_t)i - 1][(size_t)k];
                        sum.add(before[(size_t)m][(size_t)i + 1], other, limits);
                    }
                    entries[(size_t)k + 1] = sum.value();
                }
            BigInt total;
            for (const BigInt &entry : entries) total += entry;
            store(m, total);
        }
        before = std::move(now);
    }
    terms.resize((size_t)n + 1);
    return terms;
}

// The permutations p of 0, ..., n - 1 where p(i) - i is one of 0, ..., k - 1 modulo n. ways[S] says in how many ways the first |S|
// numbers can go to the places in S. The last ones are the same turned around the circle, so half of them are enough.
static Num cyclic_permanent(int n, int k, Limits &limits) {
    const uint32_t all = (1U << n) - 1;
    const int first = n / 2, second = n - first;
    const auto turned = [&](uint32_t set, int by) { return ((set << by) | (set >> (n - by))) & all; };
    vector<uint64_t> ways((size_t)all + 1);  // below n! / first! < 2^63 for n up to 26
    ways[0] = 1;
    __int128 total = 0;
    for (uint32_t set = 1; set <= all; set++) {  // each set after its subsets
        const int size = popcount(set);
        if (set % 1024 == 0) limits.tick(4096);
        if (size > second) continue;
        uint64_t sum = 0;
        for (uint32_t places = set & turned((1U << k) - 1, size - 1); places; places &= places - 1)
            sum += ways[set ^ (places & -places)];
        ways[set] = sum;
    }
    for (uint32_t set = 0; set <= all; set++)
        if (popcount(set) == first && ways[set])
            total += (__int128)ways[set] * ways[turned(all ^ set, n - first)];
    return to_num(total);
}

// A008305: https://oeis.org/A008305
static Num restricted_permutations(const Num &n, Limits &limits) {
    const ll index = n.small() - 1, row = (isqrt(8 * index + 1) - 1) / 2;
    return cyclic_permanent((int)row + 1, (int)(index - row * (row + 1) / 2) + 1, limits);
}

vector<NativeSequence> triangle_functions() {
    static const string FAREY =
        "Adds up Euler's phi to find the series, then goes through it: each fraction follows from the two before it.";
    const auto farey = [](int id, bool numerators) {
        return NativeSequence{
            .id = id, .offset = 1, .largest = 1000000000000, .compute = numerators ? farey_numerator : farey_denominator,
            .method = FAREY, .list = [numerators](ll n, Limits &limits) { return farey_list(n, numerators, limits); },
            .list_up_to = 10000000};
    };
    return {
        {3603, 1, ANY_64_BIT, wythoff_row,
         "Writes n as a sum of Fibonacci numbers that aren't neighbors, and moves their indices down as far as possible."},
        {7305, 0, ANY_64_BIT, tree_numerator, "Finds the place in the row of the tree. That is a term of Stern's sequence."},
        farey(6842, true),
        farey(6843, false),
        {7376, 0, HUGE_ROWS, digit_of_all_numbers, "Counts the digits of all numbers of each length to find the right number."},
        from_list(5239, 1, 10000, first_section,
                  "Finds how often Euler's phi leads from k to 2 for all odd k, from their primes with a sieve."),
        from_list(4481, 0, 2000000, queen_list,
                  "Finds the least number that no move leads to, one antidiagonal after the other."),
        from_list(7723, 0, 5150, m_sequences, "Linusson's recurrence for the M-sequences by their number of variables."),
        {8305, 1, 300, restricted_permutations,
         "Counts the ways to place half of the numbers on each set of places, and then puts two halves together."},
    };
}
