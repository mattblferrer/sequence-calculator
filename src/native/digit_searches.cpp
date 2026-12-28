// The family DF, digit functions, part 2: numbers that are found by a search, such as the Smith numbers, and the lengths
// of the look-and-say terms. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <bit>
#include <map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// ---- look and say without the terms ----

struct Run {
    char digit;
    size_t length;
};

vector<Run> runs_of(const string &text) {
    vector<Run> runs;
    for (char c : text) {
        if (runs.empty() || runs.back().digit != c) runs.push_back({c, 0});
        runs.back().length++;
    }
    return runs;
}

string look_and_say(const string &text) {
    string result;
    for (Run run : runs_of(text)) result += to_string(run.length) + run.digit;
    return result;
}

// J. H. Conway's splitting theorem ("The weird and wonderful chemistry of audioactive decay", 1986): what comes from LR
// is what comes from L, then what comes from R, forever, if L ends in 2 and R starts with 1 X, where X is a digit other
// than 1 that isn't repeated, with 111, or with a single 3 and then not 333, or if L ends in another digit and R is 22
// or starts with 22 and then one of these.
bool starts_a_piece(const vector<Run> &runs, size_t i) {
    const bool more = i + 1 < runs.size();
    if (runs[i].digit == '1') return runs[i].length == 3 || (runs[i].length == 1 && more && runs[i + 1].length == 1);
    return runs[i].digit == '3' && runs[i].length == 1 && more && runs[i + 1].length != 3;
}

vector<string> split_apart(const string &text) {
    const vector<Run> runs = runs_of(text);
    vector<string> pieces{""};
    for (size_t i = 0; i < runs.size(); i++) {
        if (i > 0) {
            const bool two = runs[i].digit == '2' && runs[i].length == 2;
            if (runs[i - 1].digit == '2' ? starts_a_piece(runs, i)
                                         : two && (i + 1 == runs.size() || starts_a_piece(runs, i + 1)))
                pieces.push_back("");
        }
        pieces.back() += string(runs[i].length, runs[i].digit);
    }
    return pieces;
}

// The terms of A005150, and those from another start, split into only 91 different pieces, so it is enough to know how often each one is there. This
// adds up a weight of the pieces, for the terms 1 to last.
vector<Num> look_and_say_totals(ll last, const string &start_term, ll (*weight)(const string &piece), Limits &limits) {
    vector<Num> totals;
    string term = start_term;
    for (; totals.size() < 7; term = look_and_say(term)) totals.push_back(weight(term));

    vector<string> pieces;
    map<string, size_t> index;
    auto number_of = [&](const string &piece) {
        auto [place, is_new] = index.try_emplace(piece, pieces.size());
        if (is_new) pieces.push_back(piece);
        return place->second;
    };
    vector<size_t> start;  // the pieces of term 8
    for (const string &piece : split_apart(term)) start.push_back(number_of(piece));
    vector<vector<size_t>> next;
    for (size_t i = 0; i < pieces.size(); i++) {  // "pieces" grows in the loop
        next.push_back({});
        for (const string &piece : split_apart(look_and_say(pieces[i]))) next[i].push_back(number_of(piece));
    }

    vector<Num> count(pieces.size(), 0);
    for (size_t i : start) count[i] = count[i] + 1;
    while ((ll)totals.size() < last) {
        Num total = 0;
        vector<Num> after(pieces.size(), 0);
        for (size_t i = 0; i < pieces.size(); i++) {
            total = total + count[i] * weight(pieces[i]);
            for (size_t j : next[i]) after[j] = after[j] + count[i];
        }
        limits.tick(4 * (ll)pieces.size() * total.limbs());
        totals.push_back(total);
        count = std::move(after);
    }
    totals.resize(last);
    return totals;
}

ll length_of(const string &piece) { return (ll)piece.size(); }
ll digits_of(const string &piece) {
    ll sum = 0;
    for (char c : piece) sum += c - '0';
    return sum;
}

// ---- by going through all numbers ----

int digit_sum_of(ll x) {
    static const vector<int> SMALL = [] {
        vector<int> sums(1000);
        for (int i = 1; i < 1000; i++) sums[i] = sums[i / 10] + i % 10;
        return sums;
    }();
    int sum = 0;
    for (; x > 0; x /= 1000) sum += SMALL[x % 1000];
    return sum;
}

using Blocks = function<vector<char>(ll low, ll high)>;

// a sequence of the numbers that "blocks" marks, one at a time or all at once
NativeSequence by_sweep(int id, ll largest, Blocks (*blocks)(Limits &limits), const string &method) {
    auto one = [=](const Num &n, Limits &limits) -> Num { return nth_by_sweep(n.small(), 1, blocks(limits), limits); };
    auto all = [=](ll n, Limits &limits) { return list_by_sweep(n, 1, blocks(limits), limits); };
    return {.id = id, .offset = 1, .largest = largest, .compute = one, .method = method, .list = all};
}

// A005349, Harshad numbers, divisible by the sum of their digits: https://oeis.org/A005349
Blocks harshad(Limits &) {
    return [](ll low, ll high) {
        vector<char> marks(high - low);
        for (ll x = low; x < high; x++) marks[x - low] = x % digit_sum_of(x) == 0;
        return marks;
    };
}

// A006753, Smith numbers: composite numbers with the same digit sum as their prime factors: https://oeis.org/A006753
Blocks smith(Limits &limits) {
    return [&limits](ll low, ll high) {
        vector<int> sums(high - low), factors(high - low);
        factor_block(low, high, [&](ll i, ll p, int e) {
            sums[i] += e * digit_sum_of(p);
            factors[i] += e;
        }, limits);
        vector<char> marks(high - low);
        for (ll x = low; x < high; x++) marks[x - low] = factors[x - low] > 1 && sums[x - low] == digit_sum_of(x);
        return marks;
    };
}

// Does an odd n > 1 have a multiple with fewer ones in binary than n? Every multiple comes from 1 by doubling, which
// doesn't change the ones, and by adding 1, which adds a one at most, and fewer after a carry. So this follows the
// remainders mod n that 1, 2, 3, ... ones reach, until it finds 0.
bool has_lighter_multiple(ll n, Limits &limits) {
    vector<char> reached(n);
    vector<ll> found, before;
    auto add_with_doubles = [&](ll r) {
        for (; !reached[r]; r = 2 * r % n) reached[r] = true, found.push_back(r);
    };
    add_with_doubles(1);
    for (int ones = 2; ones < popcount((unsigned long long)n); ones++) {
        before.swap(found);
        found.clear();
        for (ll r : before) add_with_doubles((r + 1) % n);
        limits.tick(2 * (ll)before.size());
        if (reached[0]) return true;
    }
    return false;
}

// A005360, flimsy numbers, with a multiple that has fewer ones in binary: https://oeis.org/A005360
// 2n is flimsy if and only if n is, so only odd numbers need the search.
Blocks flimsy(Limits &limits) {
    return [&limits, known = vector<char>{0, 0}](ll low, ll high) mutable {
        for (ll x = (ll)known.size(); x < high; x++) known.push_back(x % 2 ? has_lighter_multiple(x, limits) : known[x / 2]);
        return vector<char>(known.begin() + low, known.begin() + high);
    };
}

// ---- lists ----

bool is_palindrome(const string &text) { return equal(text.begin(), text.begin() + (ll)text.size() / 2, text.rbegin()); }

// A006030, palindromic tetrahedral numbers k (k + 1) (k + 2) / 6: https://oeis.org/A006030
Num palindromic_tetrahedral(const Num &n, Limits &limits) {
    ll found = 0;
    for (ll k = 1;; k++) {
        const ll value = k * (k + 1) * (k + 2) / 6;
        limits.tick(20);
        if (is_palindrome(to_string(value)) && ++found == n.small()) return value;
    }
}

// A006341, primes that are palindromes in octal, written in octal: https://oeis.org/A006341
// A palindrome with an even number of octal digits is divisible by 9 and isn't 9 itself, so only odd numbers matter. It
// also has to start with an odd digit, because it ends in that.
vector<Num> octal_palindromic_primes(ll last, Limits &limits) {
    vector<Num> found;
    for (ll low = 1;; low *= 8)
        for (ll half = low; half < 8 * low; half++) {  // the first half with the digit in the middle
            ll value = half, text = 0, place = 1;
            if (low > 1 && (half / low) % 2 == 0) {
                half += low - 1;
                continue;
            }
            for (ll rest = half / 8, size = low; size > 1; rest /= 8, size /= 8) value = value * 8 + rest % 8;
            limits.tick(50);
            if (!is_prime(value)) continue;
            for (ll rest = value; rest > 0; rest /= 8, place *= 10) text += rest % 8 * place;
            found.push_back(text);
            if ((ll)found.size() == last) return found;
        }
}

// Is x with its k digits a term of the sequence that starts with them, where each term is the sum of the k before it?
bool is_repfigit(ll x) {
    const string text = to_string(x);
    vector<ll> terms;
    ll sum = 0;
    for (char c : text) terms.push_back(c - '0'), sum += c - '0';
    while (sum < x) {
        terms.push_back(sum);
        sum = 2 * sum - terms[terms.size() - 1 - text.size()];
    }
    return sum == x;
}

// A006576, repfigit or Keith numbers that aren't a multiple of a smaller one with as many digits:
// https://oeis.org/A006576
vector<Num> primitive_repfigits(ll last, Limits &limits) {
    vector<Num> found;
    vector<ll> same_size;  // all repfigit numbers with as many digits as x
    for (ll x = 10, end = 100;; x++) {
        if (x == end) end *= 10, same_size.clear();
        limits.tick(20);
        if (!is_repfigit(x)) continue;
        if (none_of(same_size.begin(), same_size.end(), [&](ll y) { return x % y == 0; })) found.push_back(x);
        same_size.push_back(x);
        if ((ll)found.size() == last) return found;
    }
}

// A006887, Kaprekar triples: q with k digits that is the sum of the last k digits of q^3, the k before those, and the
// rest, except 10, 100, 1000, ...: https://oeis.org/A006887
// 10^k = 1 mod m = 10^k - 1, so q^3 = q mod m. For each prime power P that exactly divides m, q is then 0, 1 or -1 mod P,
// because P is odd and divides only one of q - 1, q and q + 1. Multiples of m aren't solutions: m^3 gives 2m.
vector<Num> kaprekar_triples(ll last, Limits &limits) {
    vector<Num> found;
    for (int k = 1; k <= 18; k++) {  // 10^19 doesn't fit in 64 bits
        const ll ten = power(10, k), m = ten - 1;
        vector<ll> solutions{0};
        for (auto [p, e] : factorize(m, limits)) {
            const ll prime_power = power(p, e), rest = m / prime_power;
            ll unit = rest % prime_power;  // rest^-1 mod P, as rest^(phi(P) - 1)
            i128 inverse = 1, square = unit;
            for (ll exponent = prime_power / p * (p - 1) - 1; exponent > 0; exponent /= 2) {
                if (exponent % 2) inverse = inverse * square % prime_power;
                square = square * square % prime_power;
            }
            unit = (ll)((i128)rest * inverse % m);  // 1 mod P, and 0 mod the other prime powers
            vector<ll> next;
            for (ll solution : solutions)
                for (ll change : {0LL, unit, m - unit}) next.push_back((ll)(((i128)solution + change) % m));
            solutions = std::move(next);
        }
        sort(solutions.begin(), solutions.end());
        limits.tick(20 * (ll)solutions.size());
        for (ll q : solutions) {
            if (q < ten / 10 || (q == ten / 10 && q > 1)) continue;
            const i128 square = (i128)q * q;
            // q^3 = (a 10^k + b) q for the square a 10^k + b
            const i128 low = square % ten * q, middle = square / ten * q + low / ten;
            const i128 z = low % ten, y = middle % ten, x = middle / ten;
            if (x + y + z == q) found.push_back(q);
            if ((ll)found.size() == last) return found;
        }
    }
    throw EvalError(Failure::Internal, "there are only " + to_string(found.size()) + " Kaprekar triples up to 18 digits");
}

}  // namespace

vector<NativeSequence> digit_searches() {
    const string PIECES = "Splits the terms into Conway's pieces, which develop independently, and counts how often each one is "
                          "there.";
    return {
        from_list(5341, 1, 20000, [](ll n, Limits &limits) { return look_and_say_totals(n, "1", length_of, limits); }, PIECES),
        from_list(4977, 1, 20000, [](ll n, Limits &limits) { return look_and_say_totals(n, "1", digits_of, limits); }, PIECES),
        // A022470 describes with the digit first, which gives the terms of A006751 backward: https://oeis.org/A022475
        from_list(22475, 1, 20000, [](ll n, Limits &limits) { return look_and_say_totals(n, "2", digits_of, limits); }, PIECES),
        by_sweep(5349, 20000000, harshad, "Goes through all numbers and divides each by the sum of its digits."),
        by_sweep(6753, 1000000, smith, "Factors the numbers block by block with a sieve, and compares the digit sums."),
        by_sweep(5360, 30000, flimsy,
                 "For each odd number m, finds the remainders mod m of the numbers with 1, 2, 3, ... ones in binary."),
        {6030, 1, 5, palindromic_tetrahedral, "Goes through the tetrahedral numbers and compares their digits."},
        from_list(6341, 1, 1000000, octal_palindromic_primes,
                  "Goes through the octal palindromes with an odd number of digits, and tests each one with Miller-Rabin."),
        from_list(6576, 1, 32, primitive_repfigits, "Goes through all numbers and follows the sequence of each one."),
        from_list(6887, 1, 3060, kaprekar_triples,
                  "Solves q^3 = q mod 10^k - 1 for each prime power in that, combines the solutions, and tests each one."),
    };
}
