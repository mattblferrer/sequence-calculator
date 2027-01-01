// Strings of numbers with a condition on a sum, and strings that grow in a given way. The rules, which are rows of
// web/data/tables with the kind "word":
//
//     numbers=0..2;length=n;sum=i^2*x^1;total=2*n^2        x(1), ..., x(n) in 0..2 where i^2 x(i) adds up to 2 n^2
//     numbers=-3..3;length=n;sum=x^3;total=0;sorted=yes    the same sum without i, and the numbers never go down
//     numbers=-1..1;length=n;neighbors=zero                the sums of x(i) and of x(i) x(i+1) are both 0
//     numbers=-1..1;length=n+2;neighbors=equal             the sum of x(i) is 0, and x(i) x(i+1) and x(i) x(i+2) have equal sums
//     numbers=any;length=5;absolute=2n;sorted=yes          whole numbers that never go down, with the sum 0, and 2n without signs
//     numbers=any;length=n+1;absolute=32                   whole numbers in any order, with the sum 0, and 32 without signs
//
//     ring=Z5;length=n;trace=0;subtrace=3;count=lyndon     words over the numbers modulo 5 with this sum, and with this sum of the
//                                                          products of all pairs. ring=GF4 is the field with 4 elements, where
//                                                          2 and 3 stand for x and x + 1. count=all doesn't need Lyndon words
//
//     growth=3;first=1;length=n                            s(1) <= 1 and s(k) <= 3 + the largest one before it, from 1 on
//     inversions=012,101;length=n                          e(i) from 0 to i - 1, without these patterns in three neighbors
//     bounded=ascents;extra=1;length=n                     s(1) = 0 and s(k) <= extra + the ascents before it: ascent sequences
//     bounded=flats;extra=1;length=n;ascents=3             the same with equal neighbors, and with exactly 3 ascents in all
//     bounded=descents;extra=1;length=n;flats=0
//
// Each part says how it calculates below. Large numbers are found modulo many primes.

#include <cmath>
#include <set>
#include <sstream>

#include "native/modular_series.hpp"
#include "native/words.hpp"
#include "num/big_math.hpp"

namespace {

[[noreturn]] void unreadable(const string &what) { throw runtime_error("can't read this part of a rule: " + what); }

int small_number(const string &text, int least, int most) {
    if (text.empty() || text.size() > 7 || text.find_first_not_of("0123456789") != string::npos) unreadable(text);
    const int value = stoi(text);
    if (value < least || value > most) unreadable(text);
    return value;
}

struct Exact {  // modulo 2^64, where the results are known to be smaller
    using Value = ull;
    static ull add(ull a, ull b) { return a + b; }
    static ull multiply(ull a, ull b) { return a * b; }
    static ull one() { return 1; }
};

struct Modular {
    using Value = Residue;
    const Field &f;
    Residue add(Residue a, Residue b) const { return f.add(a, b); }
    Residue multiply(Residue a, Residue b) const { return f.mul(a, b); }
    Residue one() const { return f.one(); }
};

// The numbers that calculate() gives, with 64 bits if they are below 2^bits for bits < 63, or else modulo many primes
template <class Calculate>
vector<Num> exact_or_modular(size_t count, double bits, ll size, Calculate calculate, Limits &limits) {
    vector<Num> result;
    if (bits < 63) {
        for (ull value : calculate(Exact{})) result.push_back(Num((ll)value));
        return result;
    }
    for (BigInt &value : whole_numbers(count, size, [&](const Field &f) { return Series(calculate(Modular{f})); }, limits))
        result.push_back(Num(std::move(value)));
    return result;
}

// ---- a sum of i^a x(i)^b ----

struct Sum {
    Linear low, high, length;
    int place = 0, power = 1;      // the exponents a of i and b of x
    ll factor = 0;                 // the total is factor * n^exponent
    int exponent = 0;
    bool sorted = false;

    ll total(ll n) const { return factor * (ll)llround(pow((double)n, exponent)); }
};

ll to_the(ll base, int exponent) {
    ll result = 1;
    while (exponent--) result *= base;
    return result;
}

// Adds x(i) in low..high with this weight: to[s] = the sum of from[s - weight x^b]
template <class Numbers, class Value = typename Numbers::Value>
vector<Value> with_one_more(const Numbers &numbers, const vector<Value> &from, ll weight, int power, ll high, Limits &limits) {
    const ll size = (ll)from.size();
    if (power == 1 && high > 2) {  // a window that moves along
        vector<Value> to(from);
        limits.tick(2 * size);
        for (ll s = weight; s < size; s++) to[(size_t)s] = numbers.add(to[(size_t)s], to[(size_t)(s - weight)]);
        const ll leaves = weight * (high + 1);
        if constexpr (is_same_v<Value, ull>)
            for (ll s = size - 1; s >= leaves; s--) to[(size_t)s] -= to[(size_t)(s - leaves)];
        else
            for (ll s = size - 1; s >= leaves; s--) to[(size_t)s] = numbers.f.sub(to[(size_t)s], to[(size_t)(s - leaves)]);
        return to;
    }
    vector<Value> to(from.size());
    ll most = size - 1;
    while (most >= 0 && !from[(size_t)most]) most--;  // after the first few numbers, there are only small sums
    for (ll x = 0; x <= high; x++) {
        const ll step = weight * to_the(x, power);
        if (step >= size) break;
        const ll end = min(size - step, most + 1);
        limits.tick(end);
        for (ll s = 0; s < end; s++) to[(size_t)(s + step)] = numbers.add(to[(size_t)(s + step)], from[(size_t)s]);
    }
    return to;
}

// Strings where the range of x doesn't depend on n, but the length is n: a(n) for n = first..last, one place after the other
vector<Num> sums_of_growing_strings(const Sum &sum, ll first, ll last, Limits &limits) {
    const double bits = (double)last * log2((double)(sum.high.shift + 1));
    return exact_or_modular((size_t)(last - first + 1), bits, 16, [&](const auto &numbers) {
        using Value = typename decay_t<decltype(numbers)>::Value;
        vector<Value> ways((size_t)sum.total(last) + 1), result;
        ways[0] = numbers.one();
        if (first == 0) result.push_back(ways[0]);
        for (ll i = 1; i <= last; i++) {
            ways = with_one_more(numbers, ways, to_the(i, sum.place), sum.power, sum.high.shift, limits);
            if (i >= first) result.push_back(ways[(size_t)sum.total(i)]);
        }
        return result;
    }, limits);
}

// The sums that these places can have, up to the total, with how many strings give each, in order
vector<pair<ll, ull>> few_sums(const Sum &sum, ll from, ll to, ll high, ll total, Limits &limits) {
    vector<ll> sums{0};
    for (ll i = from; i <= to; i++) {
        vector<ll> longer;
        const ll weight = to_the(i, sum.place);
        for (ll x = 0; x <= high; x++) {
            const ll step = weight * to_the(x, sum.power);
            if (step > total) break;
            limits.tick((ll)sums.size());
            for (ll before : sums)
                if (before + step <= total) longer.push_back(before + step);
        }
        sums = std::move(longer);
    }
    limits.tick((ll)sums.size() * 10);
    sort(sums.begin(), sums.end());
    vector<pair<ll, ull>> result;
    for (ll value : sums) {
        if (result.empty() || result.back().first != value) result.push_back({value, 0});
        result.back().second++;
    }
    return result;
}

// Up to 7 places: for the sums of up to two or one places, looks where two sorted lists for the others add up to the rest.
Num sum_of_short_string(const Sum &sum, ll n, Limits &limits) {
    const ll length = sum.length(n), high = sum.high(n), total = sum.total(n);
    const ll part = length == 7 ? 3 : length == 1 ? 0 : max(1LL, min(2LL, length / 2));
    const auto first = few_sums(sum, 1, part, high, total, limits), second = few_sums(sum, part + 1, 2 * part, high, total, limits);
    ull result = 0;
    for (const auto &[outer, ways] : few_sums(sum, 2 * part + 1, length, high, total, limits)) {
        ull pairs = 0;
        size_t down = second.size();
        limits.tick((ll)(first.size() + second.size()) / 4);
        for (const auto &[value, count] : first) {
            while (down && second[down - 1].first + value + outer > total) down--;
            if (!down) break;
            if (second[down - 1].first + value + outer == total) pairs += count * second[down - 1].second;
        }
        result += ways * pairs;
    }
    return Num((ll)result);
}

// For one n: the sums of the places with the largest weights, and those of the others, which have to add up to the total. Half
// of the places have few different sums.
Num sum_of_string(const Sum &sum, ll n, Limits &limits) {
    const ll length = sum.length(n), high = sum.high(n), total = sum.total(n);
    return exact_or_modular(1, (double)length * log2((double)(high + 1)), 16, [&](const auto &numbers) {
        using Value = typename decay_t<decltype(numbers)>::Value;
        vector<Value> halves[2];
        for (int half : {0, 1}) {
            vector<Value> &ways = halves[half];
            ways.assign((size_t)total + 1, 0);
            ways[0] = numbers.one();
            for (ll i = half ? length / 2 : length; i > (half ? 0 : length / 2); i--)
                ways = with_one_more(numbers, ways, to_the(i, sum.place), sum.power, high, limits);
        }
        Value result = 0;
        for (ll s = 0; s <= total; s++)
            if (halves[0][(size_t)s]) result = numbers.add(result, numbers.multiply(halves[0][(size_t)s], halves[1][(size_t)(total - s)]));
        return vector<Value>{result};
    }, limits)[0];
}

// Numbers from -k to k that never go down, where the odd powers add up to 0: p positive and q negative numbers with the same sum
// without signs, and zeros. ways[p][s] is how many sets of p positive ones have the sum s. Only sums are needed that p numbers can
// have, and that the others up to the length can have too.
template <class Numbers, class Value = typename Numbers::Value>
class PositiveNumbers {
public:
    PositiveNumbers(const Numbers &numbers, ll longest, ll largest): numbers(numbers) {  // largest: of the numbers
        for (ll p = 0; p <= longest; p++) ways.emplace_back((size_t)(largest * min(p, longest - p)) + 1);
        ways[0][0] = numbers.one();
    }
    void allow(ll value, Limits &limits) {  // any number of times
        for (size_t p = 1; p < ways.size(); p++) {
            vector<Value> &to = ways[p];
            const vector<Value> &from = ways[p - 1];
            const size_t step = (size_t)value, end = min(to.size(), from.size() + step);
            limits.tick((ll)end / 4);
            for (size_t s = step; s < end; s++) to[s] = numbers.add(to[s], from[s - step]);
        }
    }
    Value pairs(size_t p, size_t q, ll largest_sum, Limits &limits) const {  // p positive and q negative ones
        Value result = 0;
        const size_t end = min({ways[p].size(), ways[q].size(), (size_t)largest_sum + 1});
        limits.tick((ll)end / 2);
        for (size_t s = 0; s < end; s++) result = numbers.add(result, numbers.multiply(ways[p][s], ways[q][s]));
        return result;
    }

private:
    const Numbers &numbers;
    vector<vector<Value>> ways;
};

double bits_of_choices(ll n, ll k) { return (lgamma((double)n + 1) - lgamma((double)k + 1) - lgamma((double)(n - k) + 1)) / log(2.0); }

vector<Num> sorted_sums(const Sum &sum, ll first, ll last, Limits &limits) {
    const bool growing_range = sum.high.slope > 0;
    const ll longest = sum.length(last), high = sum.high(last);
    const double bits = bits_of_choices(longest + 2 * high, longest) + 1;
    return exact_or_modular((size_t)(last - first + 1), bits, 16, [&](const auto &numbers) {
        using Value = typename decay_t<decltype(numbers)>::Value;
        PositiveNumbers<decay_t<decltype(numbers)>> positive(numbers, longest, to_the(high, sum.power));
        vector<Value> result;
        // all p + q up to the length, where p and q stand for q and p too
        const auto total = [&](ll length, ll least, ll largest) {
            Value all = 0;
            for (ll p = 0; 2 * p <= length; p++)
                for (ll q = max(p, least - p); p + q <= length; q++) {
                    const Value one = positive.pairs((size_t)p, (size_t)q, to_the(largest, sum.power) * p, limits);
                    all = numbers.add(all, p == q ? one : numbers.add(one, one));
                }
            return all;
        };
        if (growing_range) {
            for (ll n = 1; n <= last; n++) {
                positive.allow(to_the(sum.high(n), sum.power), limits);
                if (n >= first) result.push_back(total(longest, 0, sum.high(n)));
            }
            return result;
        }
        for (ll x = 1; x <= high; x++) positive.allow(to_the(x, sum.power), limits);
        Value so_far = total(sum.length(first), 0, high);
        result.push_back(so_far);
        for (ll n = first + 1; n <= last; n++) {  // one more number, so p + q can be as long as that
            so_far = numbers.add(so_far, total(sum.length(n), sum.length(n), high));
            result.push_back(so_far);
        }
        return result;
    }, limits);
}

// Whole numbers that never go down with the sum 0 and the sum 2n without signs: partitions of n into p parts, and into q, with
// p + q up to the length. parts[p][m] is the number of partitions of m into p parts.
vector<Num> sorted_with_absolute_sum(ll length, ll first, ll last, Limits &limits) {
    return exact_or_modular((size_t)(last - first + 1), 64, 16, [&](const auto &numbers) {
        using Value = typename decay_t<decltype(numbers)>::Value;
        vector<vector<Value>> parts((size_t)length + 1, vector<Value>((size_t)last + 1));
        parts[0][0] = numbers.one();
        for (size_t p = 1; p < parts.size(); p++) {
            limits.tick(last);
            for (size_t m = p; m <= (size_t)last; m++)  // one part is 1, or all can lose 1
                parts[p][m] = numbers.add(parts[p - 1][m - 1], parts[p][m - p]);
        }
        vector<Value> result;
        for (ll n = first; n <= last; n++) {
            Value total = 0, up_to = 0;
            limits.tick(2 * length);
            for (ll p = length, q = 0; p >= 0; p--, q++) {  // up_to: into at most q parts
                up_to = numbers.add(up_to, parts[(size_t)q][(size_t)n]);
                total = numbers.add(total, numbers.multiply(parts[(size_t)p][(size_t)n], up_to));
            }
            result.push_back(total);
        }
        return result;
    }, limits);
}

// Whole numbers with the sum 0 and the sum 2 half without signs. If p of them are positive, there are binomial(length, p) places for
// them, binomial(half - 1, p - 1) ways to write half as their sum, and binomial(length - p + half - 1, half) for the others, which
// can be 0.
Num strings_with_absolute_sum(ll length, ll half, Limits &limits) {
    BigInt total = 0;
    for (ll p = 1; p <= min(length - 1, half); p++)
        total += binomial(length, p, limits) * binomial(half - 1, p - 1, limits) * binomial(length - p + half - 1, half, limits);
    return Num(total);
}

// x(i) from -k to k with the sum 0, and the sum D = 0 of x(i) x(i+1), or of x(i) x(i+1) - x(i) x(i+2) if "equal". A state has the
// last number, or the last two, the sum and D. Both sums have to get back to 0, so they can't be too large halfway.
vector<Num> neighbor_sums(ll k, bool equal, const Linear &length, ll first, ll last, Limits &limits) {
    const ll longest = length(last), values = 2 * k + 1;
    const ll most_sum = k * (longest / 2 + 1), most_product = (equal ? 2 : 1) * k * k * (longest / 2 + 2);
    const ll sums = 2 * most_sum + 1, products = 2 * most_product + 1, ends = equal ? values * values : values;
    if ((double)ends * (double)sums * (double)products > 4e8) throw EvalError(Failure::TooLarge, "there are too many states");
    return exact_or_modular((size_t)(last - first + 1), (double)longest * log2((double)values), 16, [&](const auto &numbers) {
        using Value = typename decay_t<decltype(numbers)>::Value;
        const auto place = [&](ll end, ll sum) { return (size_t)((end * sums + sum + most_sum) * products); };
        vector<Value> ways((size_t)(ends * sums * products)), after(ways.size()), result;
        // as if there were zeros before the first number
        ways[place(equal ? k * values + k : k, 0) + (size_t)most_product] = numbers.one();
        for (ll done = 0;; done++) {
            for (ll n = first; n <= last; n++)
                if (length(n) == done) {
                    Value total = 0;
                    for (ll end = 0; end < ends; end++) total = numbers.add(total, ways[place(end, 0) + (size_t)most_product]);
                    result.push_back(total);
                }
            if (done == longest) return result;
            fill(after.begin(), after.end(), 0);
            const ll reach = min(most_sum, k * min(done, longest - done));
            const ll wide = min(most_product, (equal ? 2 : 1) * k * k * min(done, longest - done + 2));
            for (ll end = 0; end < ends; end++) {
                const ll one_before = end % values - k, two_before = equal ? end / values - k : 0;
                for (ll x = -k; x <= k; x++) {
                    const ll change = x * (one_before - two_before), to_end = equal ? (one_before + k) * values + x + k : x + k;
                    for (ll sum = max(-reach, -most_sum - x); sum <= min(reach, most_sum - x); sum++) {
                        const Value *from = &ways[place(end, sum) + (size_t)most_product];
                        Value *to = &after[place(to_end, sum + x) + (size_t)most_product];
                        const ll low = max(-wide, -most_product - change), high = min(wide, most_product - change);
                        for (ll product = low; product <= high; product++)
                            to[product + change] = numbers.add(to[product + change], from[product]);
                    }
                    limits.tick(reach * wide / 2);
                }
            }
            swap(ways, after);
        }
    }, limits);
}

// "0..2", "-n..n" or "0..n"
pair<Linear, Linear> read_range(const string &text) {
    const size_t dots = text.find("..");
    if (dots == string::npos) unreadable(text);
    return {read_linear(text.substr(0, dots)), read_linear(text.substr(dots + 2))};
}

NativeSequence sums(ll offset, ll largest, RuleParts &parts) {
    const string range = parts.take("numbers"), sorted = parts.take("sorted"), neighbors = parts.take("neighbors");
    const Linear length = read_linear(parts.take("length"));
    if (!sorted.empty() && sorted != "yes") unreadable(sorted);
    if (length(offset) < 0 || length.slope < 0) unreadable("the length");

    if (range == "any") {
        const string absolute = parts.take("absolute");
        if (sorted.empty()) {
            const int half = small_number(absolute, 2, 1000) / 2;
            if (absolute != std::to_string(2 * half)) unreadable("absolute");
            NativeSequence sequence;
            sequence.offset = offset;
            sequence.largest = largest;
            sequence.compute = [=](const Num &n, Limits &limits) { return strings_with_absolute_sum(length(n.small()), half, limits); };
            sequence.method = "Chooses the places of the positive numbers, then those numbers, and then the other ones, and adds that up over how "
                              "many positive numbers there are.";
            return sequence;
        }
        if (absolute != "2n" || length.slope || offset < 1) unreadable("absolute");
        return from_list(0, offset, largest, [=](ll n, Limits &limits) { return sorted_with_absolute_sum(length.shift, offset, n, limits); },
                         "The positive numbers are a partition of n, and so are the negative ones without their signs. It counts the partitions "
                         "by their number of parts.");
    }
    Sum sum;
    tie(sum.low, sum.high) = read_range(range);
    sum.length = length;
    sum.sorted = !sorted.empty();
    if (!neighbors.empty()) {
        if ((neighbors != "zero" && neighbors != "equal") || sum.low.slope || sum.high.slope || sum.low.shift != -sum.high.shift || !length.slope)
            unreadable(neighbors);
        const bool equal = neighbors == "equal";
        const ll k = sum.high.shift;
        if (k < 1 || k > 9) unreadable(range);
        return from_list(0, offset, largest, [=](ll n, Limits &limits) { return neighbor_sums(k, equal, length, offset, n, limits); },
                         "Adds one number after the other, and counts the strings by their last numbers and both sums.");
    }

    istringstream formula(parts.take("sum"));  // i^2*x^3, i*x, x^3
    for (string item; getline(formula, item, '*');) {
        const int exponent = item.size() == 1 ? 1 : item[1] == '^' ? small_number(item.substr(2), 1, 9) : 0;
        if (!exponent || (item[0] != 'i' && item[0] != 'x')) unreadable(item);
        (item[0] == 'i' ? sum.place : sum.power) = exponent;
    }
    const string total = parts.take("total");  // 0, 9*n or 27*n^2
    const size_t star = total.find("*n");
    sum.factor = small_number(total.substr(0, star), 0, 1000000);
    if (star != string::npos) {
        const string rest = total.substr(star + 2);
        sum.exponent = rest.empty() ? 1 : rest[0] == '^' ? small_number(rest.substr(1), 1, 9) : 0;
        if (!sum.exponent) unreadable(total);
    }
    if (sum.sorted) {
        const bool symmetric = sum.low.slope == -sum.high.slope && sum.low.shift == -sum.high.shift;
        const bool growing = sum.high.slope == 1 && !sum.high.shift && !length.slope, fixed = !sum.high.slope && length.slope == 1;
        if (!symmetric || sum.power % 2 == 0 || sum.place || sum.factor || (!growing && !fixed) || offset < 1) unreadable("sorted");
        return from_list(0, offset, largest, [=](ll n, Limits &limits) { return sorted_sums(sum, offset, n, limits); },
                         "Counts the sets of positive numbers by how many there are and by their sum. The negative ones need the same sum.");
    }
    if (sum.low.slope || sum.low.shift) unreadable(range);
    if (!sum.high.slope && length.slope == 1 && !length.shift && !sum.sorted) {
        if (sum.place == 0) unreadable("sum");
        return from_list(0, offset, largest, [=](ll n, Limits &limits) { return sums_of_growing_strings(sum, offset, n, limits); },
                         "Adds one number after the other, and counts the strings by their sum so far.");
    }
    NativeSequence sequence;
    sequence.offset = offset;
    sequence.largest = largest;
    const bool is_short = !length.slope && length.shift >= 1 && length.shift <= 7 && sum.high(largest) < 400;  // below 2^63 strings
    sequence.compute = [=](const Num &n, Limits &limits) { return is_short ? sum_of_short_string(sum, n.small(), limits) : sum_of_string(sum, n.small(), limits); };
    sequence.method = "Counts the strings for the first half of the places by their sum, and those for the other half, and looks where both "
                      "add up to the total.";
    return sequence;
}

// ---- trace and subtrace ----

// The numbers modulo q, or the field with 4 elements, where the bits of a number are the coefficients of x + 0 and x^2 = x + 1
struct Ring {
    int q = 0;
    bool field = false;

    int add(int a, int b) const { return field ? a ^ b : (a + b) % q; }
    int multiply(int a, int b) const {
        if (!field) return a * b % q;
        return a && b ? (a + b - 2) % 3 + 1 : 0;  // 1, 2, 3 are the powers x^0, x^1 and x^2
    }
    int times(ll count, int a) const { return field ? (count % 2 ? a : 0) : (int)(count % q * a % q); }
};

// ways[length][trace * q + subtrace]. Another letter x changes the trace t to t + x, and the subtrace s to s + t x.
vector<vector<BigInt>> words_by_trace(const Ring &ring, ll longest, Limits &limits) {
    const int q = ring.q;
    vector<vector<BigInt>> ways((size_t)longest + 1, vector<BigInt>((size_t)(q * q)));
    ways[0][0] = BigInt(1);
    for (size_t length = 1; length < ways.size(); length++)
        for (int t = 0; t < q; t++)
            for (int s = 0; s < q; s++) {
                limits.tick(q * (10 + (ll)length / 8));
                for (int x = 0; x < q; x++)
                    ways[length][(size_t)(ring.add(t, x) * q + ring.add(s, ring.multiply(t, x)))] += ways[length - 1][(size_t)(t * q + s)];
            }
    return ways;
}

// From all words to the primitive ones: a word is a primitive one m times, which has the trace m t, and the subtrace
// m s + (m (m - 1) / 2) t^2.
void only_primitive(const Ring &ring, vector<vector<BigInt>> &ways, Limits &limits) {
    const int q = ring.q;
    for (size_t length = 1; length < ways.size(); length++)
        for (size_t longer = 2 * length, m = 2; longer < ways.size(); longer += length, m++) {
            limits.tick(q * q * (10 + (ll)length / 8));
            for (int t = 0; t < q; t++)
                for (int s = 0; s < q; s++) {
                    const int pairs = ring.times((ll)(m * (m - 1) / 2), ring.multiply(t, t));
                    ways[longer][(size_t)(ring.times((ll)m, t) * q + ring.add(ring.times((ll)m, s), pairs))] -= ways[length][(size_t)(t * q + s)];
                }
        }
}

NativeSequence traces(ll offset, ll largest, RuleParts &parts) {
    const string name = parts.take("ring"), count = parts.take("count"), subtrace = parts.take("subtrace");
    Ring ring;
    ring.field = name == "GF4";
    if (!ring.field && (name.size() != 2 || name[0] != 'Z')) unreadable(name);
    ring.q = ring.field ? 4 : small_number(name.substr(1), 2, 9);
    const int trace = small_number(parts.take("trace"), 0, ring.q - 1), second = subtrace.empty() ? -1 : small_number(subtrace, 0, ring.q - 1);
    const bool lyndon = count == "lyndon";
    if ((!lyndon && count != "all") || parts.take("length") != "n" || offset < 0) unreadable("count or length");
    return from_list(0, offset, largest, [=](ll n, Limits &limits) {
        vector<vector<BigInt>> ways = words_by_trace(ring, n, limits);
        if (lyndon) only_primitive(ring, ways, limits);
        vector<Num> result;
        for (ll length = offset; length <= n; length++) {
            BigInt total = 0;
            for (int s = 0; s < ring.q; s++)
                if (second < 0 || s == second) total += ways[(size_t)length][(size_t)(trace * ring.q + s)];
            result.push_back(Num(lyndon && length ? total / BigInt(length) : total));
        }
        return result;
    }, "Counts the words by their trace and subtrace, one letter after the other." +
           string(lyndon ? " Without those that are a shorter one several times, each Lyndon word stands for n words." : ""));
}

// ---- restricted growth ----

// With s(1) <= k, where k is the growth, the exponential generating function is exp((e^x - 1)/1 + ... + (e^(k x) - 1)/k), and
// with s(1) = 1, that of a(n+1) has one more factor e^x. This is the sum over the places of the records: between two of them, each
// number can be anything up to the last record.
Num growing_strings(ll growth, bool fixed, ll length, Limits &limits) {
    if (length == 0) return 1;
    const ll n = fixed ? length - 1 : length;
    return Num(whole_numbers(1, n + 1, [&](const Field &f) {
        Series exponent((size_t)n + 1);
        vector<Residue> bases, powers;  // j and j^(m-1) for j = 1..k
        for (ll j = 1; j <= growth; j++) bases.push_back(f.from(j)), powers.push_back(f.one());
        limits.tick(n * growth);
        for (ll m = 1; m <= n; m++) {
            Residue sum = 0;
            for (size_t j = 0; j < powers.size(); j++) {
                sum = f.add(sum, powers[j]);
                powers[j] = f.mul(powers[j], bases[j]);
            }
            exponent[(size_t)m] = f.mul(sum, f.inverse_factorial(m));
        }
        if (fixed && n) exponent[1] = f.add(exponent[1], f.one());
        return Series{f.mul(exp(f, exponent)[(size_t)n], f.factorial(n))};
    }, limits)[0]);
}

NativeSequence growth(ll offset, ll largest, RuleParts &parts) {
    const Linear growth = read_linear(parts.take("growth"));
    const string first = parts.take("first");
    const Linear length = read_linear(parts.take("length"));
    if (first != "1" && first != "growth") unreadable("first=" + first);
    if (growth(offset) < 0 || length(offset) < 0 || growth(largest) > 100000) unreadable("growth");
    const bool fixed = first == "1";
    NativeSequence sequence;
    sequence.offset = offset;
    sequence.largest = largest;
    sequence.compute = [=](const Num &n, Limits &limits) { return growing_strings(growth(n.small()), fixed, length(n.small()), limits); };
    sequence.method = "From the exponential generating function, the exponential of a sum of (e^(j x) - 1)/j, which comes from the places where "
                      "a string has a new largest number. Calculates modulo many primes.";
    return sequence;
}

// ---- inversion sequences ----

// Which of the three neighbors a, b, c can't be there, by their order. The index is 9 (a ? b) + 3 (a ? c) + (b ? c), with 0 for
// <, 1 for = and 2 for >.
int order(int a, int b) { return a < b ? 0 : a == b ? 1 : 2; }

vector<char> read_patterns(const string &text) {
    vector<char> avoided(27);
    istringstream items(text);
    for (string item; getline(items, item, ',');) {
        if (item.size() != 3 || item.find_first_not_of("012") != string::npos) unreadable(text);
        avoided[(size_t)(9 * order(item[0], item[1]) + 3 * order(item[0], item[2]) + order(item[1], item[2]))] = 1;
    }
    return avoided;
}

// If it doesn't matter how a and c compare, the last number b and how it compares with a are enough. Then link[a ? b][b ? c] says
// whether these two steps can follow each other.
bool only_steps_matter(const vector<char> &avoided, bool (&link)[3][3]) {
    for (size_t ab = 0; ab < 3; ab++)
        for (size_t bc = 0; bc < 3; bc++) {
            const auto cell = [&](size_t ac) { return avoided[9 * ab + 3 * ac + bc]; };
            if (ab + bc == 2 && ab != 1) {  // up and down, or down and up: a and c can be in any order
                if (cell(0) != cell(1) || cell(1) != cell(2)) return false;
                link[ab][bc] = !cell(0);
            }
            else link[ab][bc] = !cell(ab == 1 ? bc : ab);
        }
    return true;
}

Series inversion_sequences_by_steps(const Field &f, const bool (&link)[3][3], size_t longest, Limits &limits) {
    Series totals{f.one(), f.one()};
    vector<Residue> ways[3], after[3];  // by the last step, and by the last number
    for (size_t step = 0; step < 3; step++) ways[step].resize(longest + 1), after[step].resize(longest + 1);
    ways[1][0] = f.one();
    for (size_t length = 2; length <= longest; length++) {
        limits.tick((ll)length * 4);
        Residue total = 0;
        for (size_t step = 0; step < 3; step++) {
            const auto from = [&](size_t b) {
                Residue sum = 0;
                for (size_t before = 0; before < 3; before++)
                    if (link[before][step] || length == 2) sum = f.add(sum, ways[before][b]);
                return sum;
            };
            // the old numbers are below length - 1, and the new ones below length
            Residue sum = 0;
            vector<Residue> &to = after[step];
            if (step == 0) {
                to[0] = 0;
                for (size_t c = 1; c < length; c++) to[c] = sum = f.add(sum, from(c - 1));
            }
            else if (step == 1)
                for (size_t c = 0; c < length; c++) to[c] = from(c);
            else {
                to[length - 1] = 0;
                for (size_t c = length - 1; c-- > 0;) to[c] = sum = f.add(sum, from(c + 1));
            }
            for (size_t c = 0; c < length; c++) total = f.add(total, to[c]);
        }
        totals.push_back(total);
        swap(ways, after);
    }
    totals.resize(longest + 1);
    return totals;
}

// How many there are of each length up to "longest". ways[a][b] is the number of them that end with a, b. For the next number c, the
// allowed a are everything below the smaller one of b and c, this number, everything between, and so on, so sums over the first
// a's are enough.
Series inversion_sequences(const Field &f, const vector<char> &avoided, size_t longest, Limits &limits) {
    Series totals{f.one(), f.one()};
    const size_t size = longest;
    // ways[b * size + a], and up_to[b * size + a] for all numbers below a
    vector<Residue> ways(size * size), after(size * size), row(size);
    if (longest >= 1) ways[0] = f.one();
    const auto allowed = [&](int a, int b, int c) { return !avoided[(size_t)(9 * order(a, b) + 3 * order(a, c) + order(b, c))]; };
    for (size_t length = 2; length <= longest; length++) {
        // from length - 1 numbers, where b < length - 1 and a < length - 2, or a = 0 if there is only one number
        limits.tick((ll)(length * length));
        Residue total = 0;
        if (length == 2) {
            // the first number is 0, and the second one 0 or 1
            fill(after.begin(), after.end(), 0);
            after[0] = f.one();
            after[size] = f.one();
            total = f.add(f.one(), f.one());
        }
        else {
            const size_t old = length - 2;  // a < old, b < old + 1, c < old + 2
            vector<Residue> below(old + 1);
            static constexpr size_t BLOCK = 32;  // after[] is filled in columns, so several rows at once
            vector<vector<Residue>> rows(BLOCK, vector<Residue>(length));
            for (size_t start = 0; start <= old; start += BLOCK) {
                const size_t end = min(start + BLOCK, old + 1);
                for (size_t b = start; b < end; b++) {
                    const Residue *from = &ways[b * size];
                    for (size_t a = 0; a < old; a++) below[a + 1] = f.add(below[a], from[a]);
                    const Residue all = below[old], up_to_b = below[min(b, old)], equal_b = b < old ? from[b] : 0;
                    const Residue above_b = f.sub(f.sub(all, up_to_b), equal_b);
                    vector<Residue> &to = rows[b - start];
                    // c < b: a < c, a = c, c < a < b, a = b, a > b
                    const bool lower[5] = {allowed(0, 4, 2), allowed(2, 4, 2), allowed(3, 4, 2), allowed(4, 4, 2), allowed(5, 4, 2)};
                    Residue fixed = 0;
                    if (lower[3]) fixed = f.add(fixed, equal_b);
                    if (lower[4]) fixed = f.add(fixed, above_b);
                    for (size_t c = 0; c < b; c++) {
                        Residue sum = fixed;
                        const Residue less = below[c], same = from[c];
                        if (lower[0]) sum = f.add(sum, less);
                        if (lower[1]) sum = f.add(sum, same);
                        if (lower[2]) sum = f.add(sum, f.sub(f.sub(up_to_b, less), same));
                        to[c] = sum;
                    }
                    Residue sum = 0;  // c = b
                    if (allowed(0, 1, 1)) sum = f.add(sum, up_to_b);
                    if (allowed(1, 1, 1)) sum = f.add(sum, equal_b);
                    if (allowed(2, 1, 1)) sum = f.add(sum, above_b);
                    to[b] = sum;
                    // c > b: a < b, a = b, b < a < c, a = c, a > c
                    const bool upper[5] = {allowed(0, 2, 4), allowed(2, 2, 4), allowed(3, 2, 4), allowed(4, 2, 4), allowed(5, 2, 4)};
                    fixed = 0;
                    if (upper[0]) fixed = f.add(fixed, up_to_b);
                    if (upper[1]) fixed = f.add(fixed, equal_b);
                    for (size_t c = b + 1; c < length; c++) {
                        Residue value = fixed;
                        const Residue less = below[min(c, old)], same = c < old ? from[c] : 0;
                        if (upper[2]) value = f.add(value, f.sub(f.sub(less, up_to_b), equal_b));
                        if (upper[3]) value = f.add(value, same);
                        if (upper[4]) value = f.add(value, f.sub(f.sub(all, less), same));
                        to[c] = value;
                    }
                    for (size_t c = 0; c < length; c++) total = f.add(total, to[c]);
                }
                for (size_t c = 0; c < length; c++)
                    for (size_t b = start; b < end; b++) after[c * size + b] = rows[b - start][c];
            }
        }
        totals.push_back(total);
        swap(ways, after);
    }
    totals.resize(longest + 1);
    return totals;
}

NativeSequence inversions(ll offset, ll largest, RuleParts &parts) {
    const vector<char> avoided = read_patterns(parts.take("inversions"));
    if (parts.take("length") != "n" || offset < 0) unreadable("length");
    return from_list(0, offset, largest, [=](ll n, Limits &limits) {
        vector<Num> result;
        bool link[3][3];
        const bool steps = only_steps_matter(avoided, link);
        const vector<BigInt> all = whole_numbers((size_t)n + 1, 16, [&](const Field &f) {
            return steps ? inversion_sequences_by_steps(f, link, (size_t)n, limits) : inversion_sequences(f, avoided, (size_t)n, limits);
        }, limits);
        for (size_t length = (size_t)offset; length < all.size(); length++) result.push_back(Num(all[length]));
        return result;
    }, "Adds one number after the other, and counts the sequences by their last numbers. Calculates modulo many primes.");
}

// ---- ascent sequences and others ----

struct Bounded {
    enum Step { ASCENT, FLAT, DESCENT, NONE };
    Step bound = ASCENT, counted = NONE;
    int extra = 1;
    Linear length, count;  // exactly count(n) of the steps that are counted
};

// ways[c][t][last]: with c of the counted steps, and t of those that the bound is about. The next number can be 0 to t + extra.
Series bounded_sequences(const Field &f, const Bounded &rule, ll first, ll last, Limits &limits) {
    const size_t longest = (size_t)rule.length(last), most = rule.counted == Bounded::NONE ? 0 : (size_t)rule.count(last);
    const size_t width = longest + (size_t)rule.extra;
    const auto place = [&](size_t c, size_t t, size_t x) { return (c * (longest + 1) + t) * width + x; };
    vector<Residue> ways((most + 1) * (longest + 1) * width), after(ways.size());
    Series result((size_t)(last - first + 1));
    const auto count = [&](size_t length) {
        for (ll n = first; n <= last; n++) {
            if (rule.length(n) != (ll)length) continue;
            const ll wanted = rule.counted == Bounded::NONE ? 0 : rule.count(n);
            Residue total = 0;
            if (length == 0) total = wanted == 0 ? f.one() : 0;
            else if (wanted <= (ll)most)
                for (size_t t = 0; t < length; t++)
                    for (size_t x = 0; x < min(width, t + (size_t)rule.extra + 1); x++) total = f.add(total, ways[place((size_t)wanted, t, x)]);
            result[(size_t)(n - first)] = total;
        }
    };
    count(0);
    ways[place(0, 0, 0)] = f.one();
    for (size_t length = 1;; length++) {
        count(length);
        if (length >= longest) return result;
        fill(after.begin(), after.end(), 0);
        for (size_t c = 0; c <= most; c++)
            for (size_t t = 0; t < length; t++) {
                const Residue *from = &ways[place(c, t, 0)];
                const size_t next = min(width, t + (size_t)rule.extra + 1);  // the last number isn't larger either
                limits.tick((ll)next);
                const auto to = [&](Bounded::Step step) -> Residue * {
                    const size_t c2 = c + (rule.counted == step), t2 = t + (rule.bound == step);
                    return c2 <= most ? &after[place(c2, t2, 0)] : nullptr;
                };
                if (Residue *flat = to(Bounded::FLAT))
                    for (size_t x = 0; x < next; x++) flat[x] = f.add(flat[x], from[x]);
                if (Residue *up = to(Bounded::ASCENT)) {
                    Residue below = 0;
                    for (size_t x = 1; x < next; x++) {
                        below = f.add(below, from[x - 1]);
                        up[x] = f.add(up[x], below);
                    }
                }
                if (Residue *down = to(Bounded::DESCENT)) {
                    Residue above = 0;
                    for (size_t x = next; x-- > 1;) {
                        above = f.add(above, from[x]);
                        down[x - 1] = f.add(down[x - 1], above);
                    }
                }
            }
        swap(ways, after);
    }
}

NativeSequence bounded(ll offset, ll largest, RuleParts &parts) {
    Bounded rule;
    const map<string, Bounded::Step> names{{"ascents", Bounded::ASCENT}, {"flats", Bounded::FLAT}, {"descents", Bounded::DESCENT}};
    const auto bound = names.find(parts.take("bounded"));
    if (bound == names.end()) unreadable("bounded");
    rule.bound = bound->second;
    rule.extra = small_number(parts.take("extra"), 1, 99);
    rule.length = read_linear(parts.take("length"));
    for (const auto &[name, step] : names) {
        if (!parts.has(name)) continue;
        if (rule.counted != Bounded::NONE) unreadable(name);
        rule.counted = step;
        rule.count = read_linear(parts.take(name));
        if (rule.count(offset) < 0 || rule.count.slope < 0) unreadable(name);
    }
    if (rule.length(offset) < 0 || rule.length.slope < 1) unreadable("length");
    return from_list(0, offset, largest, [=](ll n, Limits &limits) {
        vector<Num> result;
        for (BigInt &value : whole_numbers((size_t)(n - offset + 1), 16, [&](const Field &f) { return bounded_sequences(f, rule, offset, n, limits); }, limits))
            result.push_back(Num(std::move(value)));
        return result;
    }, "Adds one number after the other, and counts the sequences by the last number and by the steps that matter. Calculates modulo many "
       "primes.");
}

}  // namespace

NativeSequence number_strings(ll offset, ll largest, const string &rule) {
    RuleParts parts(rule);
    NativeSequence sequence = parts.has("numbers")      ? sums(offset, largest, parts)
                              : parts.has("ring")       ? traces(offset, largest, parts)
                              : parts.has("growth")     ? growth(offset, largest, parts)
                              : parts.has("inversions") ? inversions(offset, largest, parts)
                                                        : bounded(offset, largest, parts);
    parts.finish();
    sequence.method += " The rule is " + rule + ".";
    return sequence;
}
