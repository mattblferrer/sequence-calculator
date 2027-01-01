// Sets and multisets of words, and words where the counts of the letters have to stay in order. The rules, which are rows of
// web/data/tables with the kind "word":
//
//     words=any;letters=3;collection=sets;total=n          sets of words over 3 letters with n letters together
//     words=sorted;letters=5;total=n                       words where the first letter is at least as frequent as the second, and so on
//     words=prefix;letters=n;collection=multisets;total=n  the same for each beginning of a word, too: ballot sequences
//     words=majority;collection=multisets;total=n          words over 0 and 1 without more 0s than 1s
//     words=seen;letters=4;total=n                         as prefix, but a letter that wasn't there yet can come after the ones
//                                                          that follow it: #(z,a_i) = 0 or #(z,a_i) >= #(z,a_j) for j > i
//     words=chain;letters=4;total=n                        letter i comes only if letter i-1 was there at least as often as i, and
//                                                          at least once
//
// More parts:
//     exactly=3      the collection has this many words
//     use=all        each letter is there at least once, in a word or in the collection
//     use=first      if a letter is there, all before it are too (letters=n)
//     use=last       the last letter is there. This only differs from "all" for words=any
//     each=n         every letter is there this often, instead of "total"
//
// The numbers of words of each length are the coefficients of a power series W(x). Multisets have the series
// exp(W(x) + W(x^2)/2 + W(x^3)/3 + ...), and sets the same with the signs + - + -. Everything is calculated modulo many primes.

#include <map>

#include "native/modular_series.hpp"
#include "native/words.hpp"

namespace {

struct Collection {
    enum Words { ANY, SORTED, PREFIX, MAJORITY, SEEN, CHAIN } words = ANY;
    enum Use { SOME, ALL, FIRST, LAST } use = SOME;
    enum Kind { ONE, SETS, MULTISETS } kind = ONE;
    Linear letters, total, each;
    bool rectangle = false;  // "each" instead of "total"
    int exactly = 0;         // 0 if any number is fine
};

// The words of each length up to "longest" where the counts of the letters never go up, from the first letter to the last of k.
// That is m! times the sum of 1 / (c1! c2! ...) over the partitions of m into the counts. This gives these sums by how many letters
// are there.
vector<Series> sums_over_partitions(const Field &f, ll k, ll longest) {
    const size_t size = (size_t)longest + 1;
    vector<Series> ways((size_t)k + 1, Series(size));  // by the number of letters that are there
    ways[0][0] = f.one();
    for (ll count = longest; count >= 1; count--) {  // the largest counts first, so there are few letters as long as they are large
        const Residue factor = f.inverse_factorial(count);
        const ll most = min(k, longest / count);
        f.limits.tick(most * (longest - count + 1) / 2);
        for (ll used = 1; used <= most; used++) {
            const Series &from = ways[(size_t)used - 1];
            Series &to = ways[(size_t)used];
            // "from" has this count already where it is there several times
            for (size_t m = (size_t)(used * count); m < size; m++)
                if (from[m - (size_t)count]) to[m] = f.add(to[m], f.mul(from[m - (size_t)count], factor));
        }
    }
    return ways;
}

Series sorted_words(const Field &f, ll k, ll longest) {
    const size_t size = (size_t)longest + 1;
    Series result(size);
    for (const Series &used : sums_over_partitions(f, min(k, max(longest, 1LL)), longest)) result = add(f, result, used);
    for (size_t m = 0; m < size; m++) result[m] = f.mul(result[m], f.factorial((ll)m));
    return result;
}

// Ballot sequences with up to k letters, which are the standard Young tableaux with up to k rows. With enough letters, they are
// the involutions. Otherwise, their exponential generating function is a determinant of Bessel functions I_d = I_d(2x), from
// Gordon, Notes on plane partitions V (1971), and Gessel, Symmetric functions and P-recursiveness (1990), section 6:
//     for k = 2h:     det(I_(i-j) + I_(i+j-1))        for i, j = 1..h
//     for k = 2h + 1: e^x det(I_(i-j) - I_(i+j))
Series ballot_words(const Field &f, ll k, ll longest) {
    const size_t size = (size_t)longest + 1;
    Series result(size);
    if (k >= longest) {
        for (size_t m = 0; m < size; m++)
            result[m] = m < 2 ? f.one() : f.add(result[m - 1], f.mul(f.from((ll)m - 1), result[m - 2]));
        return result;
    }
    const ll h = k / 2;
    if (h > 16 || ((ll)size << h) > 1000000) throw EvalError(Failure::TooLarge, "too many letters for the determinant");
    const auto bessel = [&](ll d) {  // the sum of x^(2m + d) / (m! (m + d)!)
        d = abs(d);
        Series values(size);
        for (ll m = 0; 2 * m + d < (ll)size; m++) values[(size_t)(2 * m + d)] = f.mul(f.inverse_factorial(m), f.inverse_factorial(m + d));
        return values;
    };
    // the determinant of the first rows with each set of as many columns
    vector<Series> minors((size_t)1 << h);
    Series one(size);
    one[0] = f.one();
    minors[0] = one;
    for (size_t columns = 1; columns < minors.size(); columns++) {
        const ll row = __builtin_popcountll(columns);
        Series sum(size);
        ll later = row;
        for (ll column = 1; column <= h; column++) {
            if (!(columns >> (column - 1) & 1)) continue;
            later--;  // the columns after this one in the set
            const Series entry = k % 2 ? subtract(f, bessel(row - column), bessel(row + column)) : add(f, bessel(row - column), bessel(row + column - 1));
            const Series part = multiply(f, minors[columns ^ ((size_t)1 << (column - 1))], entry);
            sum = later % 2 ? subtract(f, sum, part) : add(f, sum, part);
        }
        minors[columns] = sum;
        f.limits.tick((ll)size * 50);
    }
    result = minors.back();
    if (k % 2) {
        Series exponential(size);
        for (size_t m = 0; m < size; m++) exponential[m] = f.inverse_factorial((ll)m);
        result = multiply(f, result, exponential);
    }
    for (size_t m = 0; m < size; m++) result[m] = f.mul(result[m], f.factorial((ll)m));
    return result;
}

// Words that are added letter by letter, where a state has how often each letter is there. For "seen", the letters that aren't there
// yet don't matter until they come: the letters that are there have counts that never go up. A new one can come in all places
// after those with a count of 2 or more. In the end, there are binomial(k, m) ways to choose the m letters.
class LetterCounts {
public:
    LetterCounts(const Collection &rule, ll letters, ll each): chain(rule.words == Collection::CHAIN), letters((size_t)letters), each(each) {
        states.push_back({{}, {}});
        levels.push_back({0, 1});
    }

    struct Step {
        size_t to;
        ll ways;
    };
    struct State {
        vector<int> counts;
        vector<Step> next;
    };

    void extend(ll longest, Limits &limits) {
        while ((ll)levels.size() <= longest) {
            map<vector<int>, size_t> numbers;  // of the next length
            const auto [start, end] = levels.back();
            for (size_t i = start; i < end; i++) {
                vector<Step> next;
                vector<int> counts = states[i].counts;
                limits.tick(40 * (ll)(counts.size() + 1));
                const auto go = [&](ll ways) {
                    const auto [found, added] = numbers.insert({counts, states.size()});
                    if (added) states.push_back({counts, {}});
                    next.push_back({found->second, ways});
                };
                for (size_t place = 0; place < counts.size(); place++) {
                    if (each && counts[place] == each) continue;
                    if (place && (chain ? counts[place - 1] < counts[place] : counts[place - 1] <= counts[place])) continue;
                    counts[place]++;
                    go(1);
                    counts[place]--;
                }
                if (counts.size() < letters) {
                    ll ways = 1;
                    if (!chain) ways += count(counts.begin(), counts.end(), 1);
                    counts.push_back(1);
                    go(ways);
                }
                states[i].next = std::move(next);
            }
            levels.push_back({end, states.size()});
            if (states.size() > 3000000) throw EvalError(Failure::TooLarge, "there are too many states");
        }
    }

    // by length, and by how many letters are there
    vector<Series> count_words(const Field &f, ll longest) const {
        vector<Series> result;
        vector<Residue> ways(levels[(size_t)longest].second);
        ways[0] = f.one();
        for (ll length = 0; length <= longest; length++) {
            result.emplace_back(letters + 1);
            for (size_t i = levels[(size_t)length].first; i < levels[(size_t)length].second; i++) {
                Residue &total = result.back()[states[i].counts.size()];
                total = f.add(total, ways[i]);
                if (length == longest) continue;
                f.limits.tick((ll)states[i].next.size());
                for (const Step &step : states[i].next) ways[step.to] = f.add(ways[step.to], step.ways == 1 ? ways[i] : f.mul(ways[i], f.from(step.ways)));
            }
        }
        return result;
    }

private:
    const bool chain;
    const size_t letters;
    const ll each;
    vector<State> states;
    vector<pair<size_t, size_t>> levels;  // the states of each length
};

Series words_by_length(const Field &f, const Collection &rule, ll letters, ll longest) {
    if (rule.words == Collection::SORTED) return sorted_words(f, letters, longest);
    if (rule.words == Collection::PREFIX) return ballot_words(f, letters, longest);
    Series result((size_t)longest + 1);
    Residue power = f.one();
    for (ll m = 0; m <= longest; m++) {
        result[(size_t)m] = power;
        if (rule.words == Collection::MAJORITY && m) {  // half of all words, and half of those with as many 0s as 1s
            const Residue equal = m % 2 ? 0 : f.mul(f.factorial(m), f.mul(f.inverse_factorial(m / 2), f.inverse_factorial(m / 2)));
            result[(size_t)m] = f.mul(f.add(power, equal), f.inverse(2));
        }
        power = f.mul(power, f.from(rule.words == Collection::MAJORITY ? 2 : letters));
    }
    return result;
}

// The collections of these words by how many letters they have together
Series collections(const Field &f, const Collection &rule, Series words) {
    if (rule.kind == Collection::ONE) return words;
    words[0] = 0;  // not the empty word
    const bool sets = rule.kind == Collection::SETS;
    const size_t size = words.size();
    const auto powers = [&](size_t k) {  // W(x^k), with the sign
        Series result(size);
        for (size_t m = 0; m * k < size; m++) result[m * k] = sets && k % 2 == 0 ? f.negative(words[m]) : words[m];
        return result;
    };
    if (!rule.exactly) {
        Series sum(size);
        for (size_t k = 1; k < size; k++)
            for (size_t m = 1; m * k < size; m++) {
                const Residue part = f.mul(words[m], f.inverse((ll)k));
                sum[m * k] = sets && k % 2 == 0 ? f.sub(sum[m * k], part) : f.add(sum[m * k], part);
            }
        return exp(f, sum);
    }
    // Newton's identities for the symmetric functions: m h(m) = p(1) h(m-1) + p(2) h(m-2) + ... + p(m) h(0)
    vector<Series> with(1, Series(size));
    with[0][0] = f.one();
    for (size_t m = 1; m <= (size_t)rule.exactly; m++) {
        Series sum(size);
        for (size_t k = 1; k <= m; k++) sum = add(f, sum, multiply(f, powers(k), with[m - k]));
        with.push_back(scale(f, sum, f.inverse((ll)m)));
    }
    return with.back();
}

// a(n) for n = first..last
Series all_terms(const Field &f, const Collection &rule, ll first, ll last) {
    const ll longest = rule.total(last);
    Series result;
    if (rule.words == Collection::SORTED && rule.use == Collection::ALL) {
        const vector<Series> ways = sums_over_partitions(f, min(rule.letters(last), max(longest, 1LL)), longest);
        for (ll n = first; n <= last; n++) {
            const ll letters = rule.letters(n), total = rule.total(n);
            result.push_back(letters <= total ? f.mul(ways[(size_t)letters][(size_t)total], f.factorial(total)) : 0);
        }
        return result;
    }
    map<ll, Series> known;  // by the number of letters
    const bool in_order = rule.words == Collection::PREFIX || rule.words == Collection::SORTED;
    const auto series = [&](ll letters, size_t total) -> const Series & {
        if (in_order && letters >= (ll)total) letters = longest;  // more letters than can be used, so their number doesn't matter
        const auto found = known.find(letters);
        if (found != known.end()) return found->second;
        if (letters == 0) {
            Series nothing((size_t)longest + 1);
            nothing[0] = rule.exactly ? 0 : f.one();
            return known[letters] = nothing;
        }
        f.limits.tick(longest * 20);
        return known[letters] = collections(f, rule, words_by_length(f, rule, letters, longest));
    };
    Series choices_so_far;  // for "first": the sum of (-1)^(c - j) binomial(c, j) over c from j to the number of letters
    for (ll n = first; n <= last; n++) {
        const ll letters = rule.letters(n);
        const size_t total = (size_t)rule.total(n);
        const auto use_all = [&](ll count) {  // the same letters, without those where one of them is missing
            Residue sum = 0;
            for (ll missing = 0; missing <= count; missing++) {
                const Residue choices = f.mul(f.factorial(count), f.mul(f.inverse_factorial(missing), f.inverse_factorial(count - missing)));
                const Residue part = f.mul(choices, series(count - missing, total)[total]);
                sum = missing % 2 ? f.sub(sum, part) : f.add(sum, part);
            }
            return sum;
        };
        if (rule.use == Collection::FIRST) {
            // the sum of use_all(c), in another order
            for (ll count = (ll)choices_so_far.size(); count <= letters; count++) {
                choices_so_far.push_back(0);
                for (ll j = 0; j <= count; j++) {
                    const Residue choices = f.mul(f.factorial(count), f.mul(f.inverse_factorial(j), f.inverse_factorial(count - j)));
                    Residue &so_far = choices_so_far[(size_t)j];
                    so_far = (count - j) % 2 ? f.sub(so_far, choices) : f.add(so_far, choices);
                }
            }
            Residue sum = 0;
            for (ll j = 0; j <= letters; j++) sum = f.add(sum, f.mul(choices_so_far[(size_t)j], series(j, total)[total]));
            result.push_back(sum);
        }
        else if (rule.use == Collection::ALL && rule.words == Collection::ANY) result.push_back(use_all(letters));
        else if (rule.use == Collection::LAST && letters) result.push_back(f.sub(series(letters, total)[total], series(letters - 1, total)[total]));
        else result.push_back(series(letters, total)[total]);
    }
    return result;
}

vector<Num> whole_terms(size_t count, ll size, const function<Series(const Field &)> &remainders, Limits &limits) {
    vector<Num> result;
    for (BigInt &value : whole_numbers(count, size, remainders, limits)) result.push_back(Num(std::move(value)));
    return result;
}

vector<Num> by_letter_counts(const Collection &rule, ll first, ll last, Limits &limits) {
    const auto length = [&](ll n) { return rule.rectangle ? rule.letters(n) * rule.each(n) : rule.total(n); };
    if (rule.rectangle) {  // each n has its own states
        vector<Num> result;
        for (ll n = first; n <= last; n++) {
            LetterCounts counts(rule, rule.letters(n), max(1LL, rule.each(n)));
            counts.extend(length(n), limits);
            result.push_back(whole_terms(1, 16, [&](const Field &f) {
                return Series{counts.count_words(f, length(n)).back()[length(n) ? (size_t)rule.letters(n) : 0]};
            }, limits)[0]);
        }
        return result;
    }
    LetterCounts counts(rule, min(rule.letters(last), length(last)), 0);
    counts.extend(length(last), limits);
    return whole_terms((size_t)(last - first + 1), max(16LL, rule.letters(last) + 1), [&](const Field &f) {
        const vector<Series> by_length = counts.count_words(f, length(last));
        Series result;
        for (ll n = first; n <= last; n++) {
            const ll letters = rule.letters(n);
            const Series &row = by_length[(size_t)length(n)];
            Residue total = 0;
            for (ll used = rule.use == Collection::ALL ? letters : 0; used <= letters && used < (ll)row.size(); used++) {
                const Residue choices = f.mul(f.factorial(letters), f.mul(f.inverse_factorial(used), f.inverse_factorial(letters - used)));
                total = f.add(total, rule.words == Collection::CHAIN ? row[(size_t)used] : f.mul(row[(size_t)used], choices));
            }
            result.push_back(total);
        }
        return result;
    }, limits);
}

template <class Value>
Value named(const map<string, Value> &names, const string &name) {
    const auto found = names.find(name);
    if (found == names.end()) throw runtime_error("unknown name in a rule: " + name);
    return found->second;
}

}  // namespace

NativeSequence word_collections(ll offset, ll largest, const string &text) {
    RuleParts parts(text);
    Collection rule;
    rule.words = named<Collection::Words>({{"any", Collection::ANY}, {"sorted", Collection::SORTED}, {"prefix", Collection::PREFIX},
        {"majority", Collection::MAJORITY}, {"seen", Collection::SEEN}, {"chain", Collection::CHAIN}}, parts.take("words"));
    rule.use = named<Collection::Use>({{"", Collection::SOME}, {"all", Collection::ALL}, {"first", Collection::FIRST},
        {"last", Collection::LAST}}, parts.take("use"));
    rule.kind = named<Collection::Kind>({{"", Collection::ONE}, {"sets", Collection::SETS}, {"multisets", Collection::MULTISETS}},
        parts.take("collection"));
    rule.letters = rule.words == Collection::MAJORITY ? Linear{0, 2} : read_linear(parts.take("letters"));
    rule.rectangle = parts.has("each");
    (rule.rectangle ? rule.each : rule.total) = read_linear(parts.take(rule.rectangle ? "each" : "total"));
    if (const string exactly = parts.take("exactly"); !exactly.empty()) {
        const Linear count = read_linear(exactly);
        if (count.slope || count.shift < 1 || count.shift > 50 || rule.kind == Collection::ONE) throw runtime_error("can't have exactly=" + exactly);
        rule.exactly = (int)count.shift;
    }
    parts.finish();
    const bool one_by_one = rule.words == Collection::SEEN || rule.words == Collection::CHAIN;
    if (rule.letters(offset) < 0 || rule.letters.slope < 0 || rule.total(offset) < 0 || rule.each(offset) < 0 || rule.total.slope < 0 ||
        rule.each.slope < 0 || (one_by_one ? rule.kind != Collection::ONE : rule.rectangle) ||
        (rule.use == Collection::FIRST && rule.words != Collection::ANY) ||
        (rule.use == Collection::ALL && rule.words != Collection::ANY && rule.words != Collection::SORTED && !one_by_one) ||
        (rule.use == Collection::ALL && rule.words == Collection::SORTED && rule.kind != Collection::ONE) ||
        (rule.use == Collection::LAST && one_by_one))
        throw runtime_error("this rule isn't possible: " + text);
    if (one_by_one)
        return from_list(0, offset, largest, [=](ll n, Limits &limits) { return by_letter_counts(rule, offset, n, limits); },
                         "Adds one letter after the other, and counts the words by how often each letter is there. Calculates modulo many primes. "
                         "The rule is " + text + ".");
    const string what = rule.kind == Collection::ONE ? "" : " The collections come from an exponential of their power series.";
    return from_list(0, offset, largest, [=](ll n, Limits &limits) {
        return whole_terms((size_t)(n - offset + 1), max(rule.total(n), rule.letters(n)) + 2, [&](const Field &f) { return all_terms(f, rule, offset, n); }, limits);
    }, "Counts the words of each length." + what + " Calculates modulo many primes. The rule is " + text + ".");
}
