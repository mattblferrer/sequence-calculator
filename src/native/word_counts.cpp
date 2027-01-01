// The words, subsets and partitions of PW-1, https://oeis.org/A... tests/test_words.cpp compares all of them with words that are
// counted one by one, or with a second method.

#include <map>
#include <numeric>
#include <unordered_map>

#include "native/modular_series.hpp"
#include "native/tools.hpp"
#include "native/words.hpp"

namespace {

// ---- autocorrelations ----

// A005434, the sets of periods that words with n letters can have: https://oeis.org/A005434
// p is a period of a word if the letters p places apart are equal. Guibas and Odlyzko, "Periods in strings", J. Combin. Theory
// A 30 (1981), 19, describe these sets by their least period b (b = n if there is none below n):
//   - if 2b > n, the other periods minus b are any set for n - b,
//   - otherwise, with n = b m + q and 0 <= q < b, they are the multiples of b up to b (m - 1), and b (m - 1) + any set for b + q
//     that has b itself if q > 0, and whose least period is either b, or doesn't divide b and is above q.
// So the sets that have some given periods follow from smaller ones of the same kind. Those that were counted are kept.
class PeriodSets {
public:
    static constexpr int LARGEST = 1000;  // so that a number fits into 10 bits
    explicit PeriodSets(Limits &limits): limits(limits) {}

    ll all(int n) { return with(n, {}); }

private:
    using Periods = vector<int>;  // in increasing order
    using Key = unsigned __int128;
    struct Hash {
        size_t operator()(Key key) const {
            const ull mixed = ((ull)key ^ (ull)(key >> 64) * 0x9e3779b97f4a7c15ULL) * 0xbf58476d1ce4e5b9ULL;
            return mixed ^ mixed >> 31;
        }
    };
    static constexpr int FEW = 25;       // not worth keeping if there are only so many least periods to go through
    static constexpr size_t MOST = 10;  // given periods in a key

    Limits &limits;
    unordered_map<Key, ll, Hash> known;

    static Key key_of(int first, int second, const Periods &given) {
        Key key = ((Key)first << 10 | (Key)second) + 1;
        for (int p : given) key = key << 10 | (Key)p;
        return key;
    }

    // the sets for n that have all given periods
    ll with(int n, const Periods &given) {
        if (n == 0) return 1;
        const int most = given.empty() ? n : given[0];
        const bool keep = most > FEW && given.size() <= MOST;
        const Key key = keep ? key_of(n, 0, given) : 0;
        if (keep)
            if (const auto found = known.find(key); found != known.end()) return found->second;
        limits.tick(4 * most);
        ll sum = 0;
        for (int b = 1; b <= most; b++) sum += with_least(n, b, given);
        if (keep) known.emplace(key, sum);
        return sum;
    }

    // those whose least period is b
    ll with_least(int n, int b, const Periods &given) {
        if (b == n) return given.empty();
        Periods rest;
        if (2 * b > n) {
            for (int p : given)
                if (p > b) rest.push_back(p - b);
            return with(n - b, rest);
        }
        const int q = n % b, before = b * (n / b - 1);
        bool needs_b = q > 0;
        for (int p : given) {
            if (p <= before) {
                if (p % b) return 0;
                continue;
            }
            if (p - before == b) continue;
            if (needs_b && p - before > b) rest.push_back(b), needs_b = false;
            rest.push_back(p - before);
        }
        if (needs_b) rest.push_back(b);
        return last_part(b, q, rest);
    }

    // the sets for b + q from above
    ll last_part(int b, int q, const Periods &given) {
        const int most = given.empty() ? b : given[0];
        if (most <= q) return 0;
        const bool keep = most - q > FEW && given.size() <= MOST;
        const Key key = keep ? key_of(b, q + 1, given) : 0;  // q + 1 > 0, unlike above
        if (keep)
            if (const auto found = known.find(key); found != known.end()) return found->second;
        limits.tick(4 * (most - q));
        ll sum = 0;
        for (int least = q + 1; least <= most; least++)
            if (least == b || b % least) sum += with_least(b + q, least, given);
        if (keep) known.emplace(key, sum);
        return sum;
    }
};

vector<Num> autocorrelations(ll n, Limits &limits) {
    PeriodSets sets(limits);
    vector<Num> counts;
    for (int i = 1; i <= n; i++) counts.push_back(sets.all(i));
    return counts;
}

// ---- periodic sequences up to shifts and multiplication ----

// A002729, sequences of 0 and 1 with the period n, where x(i) and x(k i + t) are the same for each t and each k without a common
// factor with n: https://oeis.org/A002729
// Burnside's lemma (Titsworth, Illinois J. Math. 8, 1964, 266): the average of 2^(cycles of i -> k i + t). Renaming i as u i + s
// changes t to u t + (k - 1) s, so only the gcd of t with g = gcd(k - 1, n) matters.
Num sequences_up_to_maps(ll n, Limits &limits) {
    if (n == 0) return 1;
    vector<ll> maps((size_t)n + 1);  // by the number of cycles
    ll units = 0;
    vector<char> seen((size_t)n);
    for (ll k = 1; k <= n; k++) {
        if (gcd(k, n) != 1) continue;
        units++;
        const ll g = gcd(k - 1, n);
        for (ll d = 1; d <= g; d++) {
            if (g % d) continue;
            ll with_gcd = 0;  // how many t from 1 to g have the gcd d with g
            for (ll t = d; t <= g; t += d) with_gcd += gcd(t, g) == d;
            limits.tick(4 * n);
            fill(seen.begin(), seen.end(), 0);
            ll cycles = 0;
            for (ll start = 0; start < n; start++) {
                if (seen[start]) continue;
                cycles++;
                for (ll i = start; !seen[i]; i = (i * k + d) % n) seen[i] = 1;
            }
            maps[cycles] += with_gcd * (n / g);
        }
    }
    BigInt sum;
    for (ll cycles = n; cycles >= 0; cycles--) sum = sum * 2 + BigInt(maps[cycles]);
    limits.tick(n * n / 64);
    return Num(sum / BigInt(n * units));
}

// A002730, those without a shorter period, by Moebius inversion: https://oeis.org/A002730
Num primitive_sequences_up_to_maps(ll n, Limits &limits) {
    Num sum = 0;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0)
            if (const Num mu = moebius(n / d, limits); !(mu == Num(0))) sum = sum + mu * sequences_up_to_maps(d, limits);
    return sum;
}

// ---- regular sequences ----

// A003513, 1 = x(1) <= x(2) <= ... <= x(n), where each one is at most the sum of all before it: https://oeis.org/A003513
// With f_k(z, t) for the ways to add k more after a last number z and a sum t, f_(k+1)(z, t) is the sum of f_k(x, t + x) for x from z
// to t (Fuller, in the entry), and a(n) = f_(n-2)(1, 2) after 1, 1. f_k is a polynomial in z and t of degree k.
vector<Num> regular_sequences(ll n, Limits &limits) {
    const size_t count = (size_t)n - 1;  // a(2), ..., a(n)
    const vector<BigInt> numbers = whole_numbers(count, n + 4, [&](const Field &f) {
        const auto binomial = [&](ll a, ll b) { return f.mul(f.factorial(a), f.mul(f.inverse_factorial(b), f.inverse_factorial(a - b))); };
        // upper[j] is 0^j + 1^j + ... + t^j as a polynomial in t, and lower[j] is 0^j + ... + (z - 1)^j in z. Both follow from
        // the sum of binomial(j + 1, i) x^i over i <= j, which is (x + 1)^(j + 1) - x^(j + 1)
        vector<Series> upper, lower;
        for (ll j = 0; j < (ll)count; j++) {
            Series up((size_t)j + 2), low((size_t)j + 2);
            for (ll i = 0; i <= j + 1; i++) up[i] = binomial(j + 1, i);
            low[j + 1] = f.one();
            for (ll i = 0; i < j; i++) {
                const Residue factor = f.negative(binomial(j + 1, i));
                f.add_multiple(up.data(), upper[i].data(), (size_t)i + 2, factor);
                f.add_multiple(low.data(), lower[i].data(), (size_t)i + 2, factor);
            }
            upper.push_back(scale(f, up, f.inverse(j + 1)));
            lower.push_back(scale(f, low, f.inverse(j + 1)));
        }
        Series result{f.one()};
        vector<Series> now{{f.one()}};  // now[a][i] is the coefficient of z^i t^a
        for (ll k = 1; k < (ll)count; k++) {
            vector<Series> next;
            for (ll a = 0; a <= k; a++) next.emplace_back((size_t)(k - a) + 1);
            for (ll b = 0; b < k; b++) {
                Series in_x((size_t)(k - b));  // the coefficient of t^b in f(x, t + x)
                for (ll a = b; a < k; a++) f.add_multiple(in_x.data() + (a - b), now[a].data(), now[a].size(), binomial(a, b));
                Series of_t((size_t)(k - b) + 1);
                for (size_t j = 0; j < in_x.size(); j++) {
                    f.add_multiple(of_t.data(), upper[j].data(), j + 2, in_x[j]);
                    f.add_multiple(next[b].data(), lower[j].data(), j + 2, f.negative(in_x[j]));
                }
                for (size_t i = 0; i < of_t.size(); i++) next[b + (ll)i][0] = f.add(next[b + (ll)i][0], of_t[i]);
            }
            limits.tick(k * k * k / 8 + 1);
            now = std::move(next);
            Residue value = 0, power = f.one();  // at z = 1, t = 2
            for (const Series &in_z : now) {
                Residue sum = 0;
                for (Residue c : in_z) sum = f.add(sum, c);
                value = f.add(value, f.mul(sum, power));
                power = f.add(power, power);
            }
            result.push_back(value);
        }
        return result;
    }, limits);
    return vector<Num>(numbers.begin(), numbers.end());
}

// ---- rotations of 123... ----

// A001292, the rotations of 1, 2, ..., k written one after the other, for k = 1, 2, ..., as numbers in increasing order:
// https://oeis.org/A001292
// All rotations for one k have the same number of digits, and those for the next k have more.
Num rotations_in_order(const Num &index, Limits &limits) {
    const ll n = index.small(), k = (isqrt(8 * n - 7) + 1) / 2, place = n - k * (k - 1) / 2;  // the place-th for 1, ..., k
    string twice;
    vector<size_t> starts;
    for (ll i = 1; i <= k; i++) starts.push_back(twice.size()), twice += std::to_string(i);
    const size_t length = twice.size();
    limits.check_digits((double)length);
    twice += twice;
    limits.tick(20 * k);
    nth_element(starts.begin(), starts.begin() + (place - 1), starts.end(),
                [&](size_t a, size_t b) { return twice.compare(a, length, twice, b, length) < 0; });
    return Num(BigInt(twice.substr(starts[(size_t)place - 1], length)));
}

// ---- Stirling numbers ----

// A005128, how many of the Stirling numbers S(n, 0), ..., S(n, n) n doesn't divide: https://oeis.org/A005128
// That is the case if the power p^e of a prime that exactly divides n doesn't divide it, for some p. For small p, they come from
// S(m, k) = S(m - 1, k - 1) + k S(m - 1, k) modulo powers of p. For n = p q with a prime p > q, x^p = (x)_p + x modulo p for the falling
// factorial (x)_p = x (x - 1) ... (x - p + 1). So x^n is the sum of binomial(q, j) (x)_p^j x^(q - j), and (x)_p^j = (x)_(p j) modulo p,
// because p numbers in a row are the same as the first p of them. Therefore S(n, p j + i) = binomial(q, j) S(q - j, i) modulo p,
// and that binomial coefficient isn't divisible by p.
class StirlingRemainders {
public:
    StirlingRemainders(ll first, ll last, Limits &limits): first(first) {
        for (ll n = first; n <= last; n++) marked.emplace_back((size_t)n + 1);
        vector<char> needed((size_t)last + 1);  // the primes of these n
        for (ll p : primes_up_to(last, limits)) needed[p] = last / p * p >= first;
        for (ll p = 2; p <= last; p++) {
            if (!needed[p]) continue;
            if (p * p <= last) small_prime((uint32_t)p, last, limits);
            else large_prime((uint32_t)p, last, limits);
        }
    }
    vector<Num> counts() const {
        vector<Num> result;
        for (size_t i = 0; i < marked.size(); i++) {
            if (first + (ll)i == 0) result.push_back(1);  // 0 doesn't divide S(0, 0) = 1
            else result.push_back((ll)count(marked[i].begin(), marked[i].end(), true));
        }
        return result;
    }

private:
    const ll first;
    vector<vector<bool>> marked;  // for each n and k: does n not divide S(n, k)?

    // calls visit(n, S(n, 0), ..., S(n, n) modulo m) for n = 1, ..., last
    template <class Visit>
    static void rows(uint32_t m, ll last, Limits &limits, Visit visit) {
        vector<uint32_t> row((size_t)last + 2), next((size_t)last + 2);
        row[0] = 1 % m;
        const double inverse = 1.0 / m;
        for (ll n = 1; n <= last; n++) {
            limits.tick(n);
            next[0] = 0;
            for (int k = 1; k <= (int)n; k++) {
                const uint32_t value = row[k - 1] + (uint32_t)k * row[k];  // below 2^31, because last <= 30,000
                const uint32_t rest = value - (uint32_t)(int)((double)(int)value * inverse) * m;
                next[k] = rest >= m ? rest - m : rest;
            }
            swap(row, next);
            visit(n, row);
        }
    }

    void small_prime(uint32_t p, ll last, Limits &limits) {
        ll highest = p;
        while (highest * p <= last) highest *= p;
        rows((uint32_t)highest, last, limits, [&](ll n, const vector<uint32_t> &row) {
            if (n < first || n % p) return;
            uint32_t power = p;
            while (n % ((ll)power * p) == 0) power *= p;
            for (ll k = 0; k <= n; k++)
                if (row[k] % power) marked[n - first][k] = true;
        });
    }

    void large_prime(uint32_t p, ll last, Limits &limits) {
        const ll lowest = max(1LL, (first + p - 1) / p), most = last / p;  // q
        const auto add = [&](ll m, const vector<uint32_t> &row) {  // m = q - j
            for (ll q = max(lowest, m); q <= most; q++)
                for (ll i = 0; i <= m; i++)
                    if (row[i]) marked[q * p - first][p * (q - m) + i] = true;
        };
        add(0, {1});
        rows(p, most, limits, add);
    }
};

}  // namespace

vector<NativeSequence> word_counts() {
    vector<NativeSequence> all;
    const auto formula = [&](int id, ll offset, const string &text, const vector<Num> &first = {}) -> NativeSequence & {
        all.push_back(formula_sequence(text, offset, first));
        all.back().id = id;
        return all.back();
    };
    // The infinite Fibonacci word, 0 -> 01 and 1 -> 0, or 1 -> 12 and 2 -> 1: where floor(n phi) grows by 1 and not by 2
    const string growth = "floor((n+2+sqrt(5*(n+2)^2))/2)-floor((n+1+sqrt(5*(n+1)^2))/2)";
    formula(3849, 0, "2-(" + growth + ")");
    formula(3842, 0, "3-(" + growth + ")");
    // Words that don't start and end in the same way: every other one starts and ends with a unique shortest such word, which has
    // at most n / 2 letters
    formula(3000, 0, "2*a(n-1)-if(n%2=0,a(n/2),0)", {1, 2}).largest = 10000;
    // The entry calls this formula a conjecture. It has the factors of Sturmian words, A005598, without 2 of them
    formula(5819, 1, "A005598(n)-2", {1}).proven = false;

    all.push_back({.id = 5434, .offset = 1, .largest = 654,
                   .compute = [](const Num &n, Limits &limits) { return Num(PeriodSets(limits).all((int)n.small())); },
                   .method = "Counts the sets of periods by their least one, with the rules of Guibas and Odlyzko. The rest is such a set for a shorter word.",
                   .list = autocorrelations});
    all.push_back({.id = 2729, .offset = 0, .largest = 5000,
                   .compute = [](const Num &n, Limits &limits) { return sequences_up_to_maps(n.small(), limits); },
                   .method = "Burnside's lemma: the average of 2^(cycles of i -> k i + t) for all k without a common factor with n, and all t."});
    all.push_back({.id = 2730, .offset = 1, .largest = 5000,
                   .compute = [](const Num &n, Limits &limits) { return primitive_sequences_up_to_maps(n.small(), limits); },
                   .method = "Moebius inversion of A002729, which comes from Burnside's lemma."});
    all.push_back(from_list(3513, 2, 120, regular_sequences,
                            "The ways to go on after the last number z and the sum t are a polynomial in z and t, calculated modulo many primes."));
    all.push_back({.id = 1292, .offset = 1, .largest = 1000000000, .compute = rotations_in_order,
                   .method = "Finds how many numbers are written one after the other, and then the rotation at this place in the order."});
    all.push_back(from_list(5128, 0, 20000, [](ll n, Limits &limits) { return StirlingRemainders(0, n, limits).counts(); },
                            "Stirling numbers modulo the prime powers that divide n, with a formula for large primes."));
    all.back().compute = [](const Num &n, Limits &limits) { return StirlingRemainders(n.small(), n.small(), limits).counts()[0]; };
    all.back().slow_alone = false;
    return all;
}
