// Counts factorizations and sets of divisors. See divisor_sets.hpp.

#include "native/divisor_sets.hpp"

#include <algorithm>
#include <numeric>
#include <unordered_map>

namespace {

constexpr ll MOST_DIVISORS = 2000000;
constexpr ll LARGEST_TABLE = 20000000;  // of sums

// The divisors of x. Each has a place with one digit for each prime, its exponent, so the place of a product is the sum of the
// places, and a divisor comes after all of its own divisors.
struct Divisors {
    vector<Factor> factors;
    vector<ll> steps;  // what one more of each prime adds to the place
    vector<ll> values;

    Divisors(ll x, Limits &limits): factors(factorize(x, limits)), values{1} {
        for (const Factor &factor : factors) {
            const size_t before = values.size();
            steps.push_back((ll)before);
            if ((ll)before * (factor.exponent + 1) > MOST_DIVISORS) throw EvalError(Failure::TooLarge, "a number has too many divisors");
            for (size_t i = 0; i < before * factor.exponent; i++) values.push_back(values[i] * factor.prime);
        }
        limits.tick(10 * (ll)values.size());
    }

    // Calls visit(t) for the place t of each divisor of x / d, where d is at the place "of". They increase, or they decrease.
    template <class Visit>
    void for_cofactors(ll of, bool increasing, Limits &limits, const Visit &visit) const {
        vector<int> room;
        for (size_t i = 0; i < factors.size(); i++) room.push_back(factors[i].exponent - (int)(of / steps[i] % (factors[i].exponent + 1)));
        const auto go = [&](const auto &self, int prime, ll t) -> void {
            if (prime < 0) return visit(t);
            limits.tick(room[prime] + 1);
            for (int i = 0; i <= room[prime]; i++) self(self, prime - 1, t + (increasing ? i : room[prime] - i) * steps[prime]);
        };
        go(go, (int)factors.size() - 1, 0);
    }
};

// The number of sets with each sum up to the total, in a table. Count is large enough for all of them.
template <class Count>
Count with_table(const vector<ll> &numbers, ll total, Limits &limits) {
    vector<Count> ways((size_t)total + 1);
    ways[0] = 1;
    ll reached = 0;
    for (ll number : numbers) {
        reached = min(total, reached + number);
        limits.tick(max(1LL, reached - number));
        for (ll sum = reached; sum >= number; sum--) ways[(size_t)sum] += ways[(size_t)(sum - number)];
    }
    return ways[(size_t)total];
}

// The same if there are few sums: it only keeps those from which the total can still be reached.
ll with_few_sums(const vector<ll> &decreasing, ll total, i128 rest, Limits &limits) {
    unordered_map<ll, ll> ways{{0, 1}};
    for (ll number : decreasing) {
        rest -= number;
        unordered_map<ll, ll> next;
        limits.tick(20 * (ll)ways.size());
        for (const auto &[sum, count] : ways) {
            if (sum + rest >= total) next[sum] += count;
            if (number <= total - sum) next[sum + number] += count;
        }
        ways = std::move(next);
    }
    const auto found = ways.find(total);
    return found == ways.end() ? 0 : found->second;
}

}  // namespace

// Like counting change, with the divisors as coins. If the order matters, ways[t] for a divisor t is the sum over the last factor.
// Otherwise ways[t d^m] grows by the ways to take m factors d, from large to small t, so that they aren't taken twice.
Num count_factorizations(ll x, Factorizations type, const function<Num(ll factor)> &kinds_of, Limits &limits) {
    const Divisors divisors(x, limits);
    const vector<ll> &values = divisors.values;
    const size_t count = values.size();
    vector<Num> ways(count, 0);
    ways[0] = 1;
    if (type == Factorizations::ORDERED) {
        vector<Num> kinds(count, 0);
        for (size_t i = 1; i < count; i++) kinds[i] = kinds_of(values[i]);
        for (size_t first = 0; first < count; first++) {  // it has all of its ways by now, because its divisors come before it
            if (ways[first].is_zero()) continue;
            divisors.for_cofactors((ll)first, true, limits, [&](ll last) {
                if (last && !kinds[(size_t)last].is_zero())
                    ways[first + (size_t)last] = ways[first + (size_t)last] + ways[first] * kinds[(size_t)last];
            });
        }
        return ways[count - 1];
    }
    for (size_t coin = 1; coin < count; coin++) {
        const Num kinds = kinds_of(values[coin]);
        if (kinds.is_zero()) continue;
        const Num size = kinds.abs();
        vector<Num> choices{1};  // the ways to take m of them, with a sign
        for (ll rest = x; rest % values[coin] == 0; rest /= values[coin]) {
            const ll m = (ll)choices.size();
            Num next = choices.back() * (type == Factorizations::ANY ? size + (m - 1) : size - (m - 1)) / m;
            choices.push_back(kinds.sign() < 0 ? -next : next);
        }
        divisors.for_cofactors((ll)coin, false, limits, [&](ll t) {
            if (ways[(size_t)t].is_zero()) return;
            ll rest = x / values[(size_t)t];
            for (size_t m = 1; rest % values[coin] == 0 && !choices[m].is_zero(); m++, rest /= values[coin]) {
                limits.tick(2);
                ways[(size_t)t + m * coin] = ways[(size_t)t + m * coin] + ways[(size_t)t] * choices[m];
            }
        });
    }
    return ways[count - 1];
}

Num fitting_factorizations(ll x, const function<bool(ll a, ll b)> &fits, Limits &limits) {
    vector<ll> divisors = Divisors(x, limits).values;
    sort(divisors.begin(), divisors.end());
    const size_t count = divisors.size();
    vector<char> known(count <= 3000 ? count * count : 0);  // 1 if two divisors fit, 2 if not, 0 if that isn't known yet
    const auto fit = [&](size_t a, size_t b) {
        limits.tick(2);
        if (known.empty()) return fits(divisors[a], divisors[b]);
        char &result = known[a * count + b];
        if (!result) result = fits(divisors[a], divisors[b]) ? 1 : 2;
        return result == 1;
    };
    vector<size_t> chosen;
    ll found = 0;
    const auto choose = [&](const auto &self, size_t from, ll left) -> void {  // factors from this divisor on with the product "left"
        if (left == 1) {
            found++;
            return;
        }
        for (size_t i = from; i < count && divisors[i] <= left; i++) {
            const ll d = divisors[i];
            if (d > left / d) i = (size_t)(lower_bound(divisors.begin(), divisors.end(), left) - divisors.begin());  // only itself is left
            limits.tick(3);
            if (left % divisors[i]) continue;
            chosen.push_back(i);
            // a factor only has to fit with itself if it is there twice
            if (all_of(chosen.begin(), chosen.end() - 1, [&](size_t other) { return fit(other, i); })) self(self, i, left / divisors[i]);
            chosen.pop_back();
        }
    };
    choose(choose, 1, x);
    return found;
}

Num sets_with_sum(vector<ll> numbers, ll total, Limits &limits) {
    if (total < 0) return 0;
    i128 sum = 0;
    for (ll number : numbers) {
        if (number <= 0) throw EvalError(Failure::Internal, "the numbers of a set have to be above 0");
        sum += number;
    }
    if (total > sum) return 0;
    if (total > sum - total) total = (ll)(sum - total);  // the others add up to this
    erase_if(numbers, [&](ll number) { return number > total; });
    if (accumulate(numbers.begin(), numbers.end(), (i128)0) < total) return 0;
    sort(numbers.rbegin(), numbers.rend());
    if (numbers.size() <= 62 && (numbers.size() <= 16 || total > LARGEST_TABLE))
        return with_few_sums(numbers, total, accumulate(numbers.begin(), numbers.end(), (i128)0), limits);
    if (total > (numbers.size() <= 62 ? LARGEST_TABLE : LARGEST_TABLE / 4))
        throw EvalError(Failure::TooLarge, "a sum of a set got too large");
    reverse(numbers.begin(), numbers.end());
    if (numbers.size() <= 62) return with_table<ll>(numbers, total, limits);
    return with_table<BigInt>(numbers, total, limits);
}

ll different_sums(const vector<ll> &numbers, Limits &limits) {
    i128 sum = 0;
    for (ll number : numbers) {
        if (number <= 0) throw EvalError(Failure::Internal, "the numbers of a set have to be above 0");
        sum += number;
    }
    if (sum > 40 * (i128)LARGEST_TABLE) throw EvalError(Failure::TooLarge, "a sum of a set got too large");
    vector<ull> reached((size_t)(sum / 64) + 1);  // bit s for the sum s
    reached[0] = 1;
    for (ll number : numbers) {
        const size_t words = (size_t)number / 64, bits = (size_t)number % 64;
        limits.tick((ll)reached.size());
        for (size_t i = reached.size(); i-- > words;) {
            ull moved = reached[i - words] << bits;
            if (bits && i > words) moved |= reached[i - words - 1] >> (64 - bits);
            reached[i] |= moved;
        }
    }
    ll count = 0;
    for (ull word : reached) count += __builtin_popcountll(word);
    return count;
}
