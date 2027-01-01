// The rules in number_strings.cpp, word_collections.cpp and substitutions.cpp, against all strings, words or collections, one by
// one, and longer ones against a second calculation.
//
// usage: test_word_strings [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <functional>
#include <numeric>

#include "native/words.hpp"
#include "native_checks.hpp"

namespace {

using String = vector<int>;

NativeSequence sequence_for(const string &rule, ll offset) {
    if (rule.starts_with("words=")) return word_collections(offset, 100000, rule);
    if (rule.starts_with("word=")) return substitution_word(offset, 100000, rule, find_native);
    return number_strings(offset, 10000, rule);
}

// The numbers for "offset", offset + 1, ...
void check_rule(const string &rule, ll offset, const vector<Num> &expected) {
    const NativeSequence sequence = sequence_for(rule, offset);
    for (size_t i = 0; i < expected.size(); i++) {
        const string found = sequence.compute(offset + (ll)i, no_limits).to_string();
        if (found != expected[i].to_string()) cerr << rule << " at n = " << offset + (ll)i << "\n";
        CHECK_EQUAL(found, expected[i].to_string());
    }
    if (!sequence.list) return;
    const vector<Num> list = sequence.list(offset + (ll)expected.size() - 1, no_limits);
    for (size_t i = 0; i < expected.size(); i++) CHECK_EQUAL(list[i].to_string(), expected[i].to_string());
}

// Calls visit for all strings of this length with numbers from low to high
void all_strings(size_t length, int low, int high, const function<void(const String &)> &visit) {
    String s;
    const function<void()> extend = [&] {
        if (s.size() == length) return visit(s);
        for (int x = low; x <= high; x++) {
            s.push_back(x);
            extend();
            s.pop_back();
        }
    };
    extend();
}

Num count_strings(size_t length, int low, int high, const function<bool(const String &)> &belongs) {
    ll count = 0;
    all_strings(length, low, high, [&](const String &s) { count += belongs(s); });
    return count;
}

ll power(ll base, int exponent) { return exponent ? base * power(base, exponent - 1) : 1; }

// The sum of i^place x(i)^exponent
ll sum_of(const String &s, int place, int exponent) {
    ll sum = 0;
    for (size_t i = 0; i < s.size(); i++) sum += power((ll)i + 1, place) * power(s[i], exponent);
    return sum;
}

vector<Num> for_each(ll first, ll last, const function<Num(ll)> &term) {
    vector<Num> terms;
    for (ll n = first; n <= last; n++) terms.push_back(term(n));
    return terms;
}

// ---- number_strings.cpp ----

void test_sums() {
    check_rule("numbers=0..2;length=n;sum=i*x;total=2*n", 1,
               for_each(1, 9, [](ll n) { return count_strings((size_t)n, 0, 2, [&](const String &s) { return sum_of(s, 1, 1) == 2 * n; }); }));
    check_rule("numbers=0..4;length=n;sum=i*x;total=1*n^2", 1,  // more than 2 uses a moving window
               for_each(1, 7, [](ll n) { return count_strings((size_t)n, 0, 4, [&](const String &s) { return sum_of(s, 1, 1) == n * n; }); }));
    check_rule("numbers=0..3;length=n;sum=i^2*x^3;total=2*n^3", 1,
               for_each(1, 8, [](ll n) { return count_strings((size_t)n, 0, 3, [&](const String &s) { return sum_of(s, 2, 3) == 2 * n * n * n; }); }));
    for (ll length = 1; length <= 7; length++)  // short strings have their own way
        check_rule("numbers=0..n;length=" + std::to_string(length) + ";sum=i*x^2;total=" + std::to_string(length) + "*n^2", 1,
                   for_each(1, length < 5 ? 9 : length < 7 ? 5 : 3, [&](ll n) {
                       return count_strings((size_t)length, 0, (int)n, [&](const String &s) { return sum_of(s, 1, 2) == length * n * n; });
                   }));
    check_rule("numbers=0..n;length=8;sum=i*x;total=8*n", 1,
               for_each(1, 3, [](ll n) { return count_strings(8, 0, (int)n, [&](const String &s) { return sum_of(s, 1, 1) == 8 * n; }); }));
    check_rule("numbers=0..n;length=n;sum=i*x;total=1*n^2", 1,
               for_each(1, 6, [](ll n) { return count_strings((size_t)n, 0, (int)n, [&](const String &s) { return sum_of(s, 1, 1) == n * n; }); }));
}

// Two ways for the same numbers: the one for short strings, and the coefficients of a product, without limits on its size
void test_longer_sums() {
    for (ll n : {20, 47}) {
        vector<ll> ways((size_t)(5 * n * n) + 1);
        ways[0] = 1;
        for (ll i = 1; i <= 5; i++) {
            vector<ll> after(ways.size());
            for (ll x = 0; x <= n; x++)
                for (size_t s = (size_t)(i * x * x); s < ways.size(); s++) after[s] += ways[s - (size_t)(i * x * x)];
            ways = after;
        }
        CHECK_EQUAL(number_strings(1, 100, "numbers=0..n;length=5;sum=i*x^2;total=5*n^2").compute(n, no_limits).to_string(), Num(ways.back()).to_string());
    }
}

void test_sorted_sums() {
    const auto count = [](ll length, ll high, int exponent) {
        return count_strings((size_t)length, (int)-high, (int)high, [&](const String &s) { return is_sorted(s.begin(), s.end()) && !sum_of(s, 0, exponent); });
    };
    check_rule("numbers=-n..n;length=4;sum=x^3;total=0;sorted=yes", 1, for_each(1, 9, [&](ll n) { return count(4, n, 3); }));
    check_rule("numbers=-n..n;length=5;sum=x;total=0;sorted=yes", 1, for_each(1, 5, [&](ll n) { return count(5, n, 1); }));
    check_rule("numbers=-3..3;length=n;sum=x^3;total=0;sorted=yes", 1, for_each(1, 7, [&](ll n) { return count(n, 3, 3); }));
    const auto without_signs = [](const String &s) { return accumulate(s.begin(), s.end(), 0, [](int sum, int x) { return sum + abs(x); }); };
    for (ll length : {2, 3, 5})
        check_rule("numbers=any;length=" + std::to_string(length) + ";absolute=2n;sorted=yes", 1, for_each(1, 5, [&](ll n) {
            return count_strings((size_t)length, (int)-n, (int)n,
                                 [&](const String &s) { return is_sorted(s.begin(), s.end()) && !sum_of(s, 0, 1) && without_signs(s) == 2 * n; });
        }));
    for (int absolute : {2, 6})
        check_rule("numbers=any;length=n+1;absolute=" + std::to_string(absolute), 1, for_each(1, 6, [&](ll n) {
            return count_strings((size_t)n + 1, -absolute / 2, absolute / 2, [&](const String &s) { return !sum_of(s, 0, 1) && without_signs(s) == absolute; });
        }));
}

void test_neighbors() {
    const auto products = [](const String &s, size_t apart) {
        int sum = 0;
        for (size_t i = 0; i + apart < s.size(); i++) sum += s[i] * s[i + apart];
        return sum;
    };
    check_rule("numbers=-1..1;length=n;neighbors=zero", 1, for_each(1, 10, [&](ll n) {
        return count_strings((size_t)n, -1, 1, [&](const String &s) { return !sum_of(s, 0, 1) && !products(s, 1); });
    }));
    check_rule("numbers=-3..3;length=n;neighbors=zero", 1, for_each(1, 6, [&](ll n) {
        return count_strings((size_t)n, -3, 3, [&](const String &s) { return !sum_of(s, 0, 1) && !products(s, 1); });
    }));
    check_rule("numbers=-2..2;length=n+2;neighbors=equal", 1, for_each(1, 6, [&](ll n) {
        return count_strings((size_t)n + 2, -2, 2, [&](const String &s) { return !sum_of(s, 0, 1) && products(s, 1) == products(s, 2); });
    }));
}

// 0, 1, x and x + 1 as 0, 1, 2, 3
int field_product(int a, int b) {
    const int product = (b & 1 ? a : 0) ^ (b & 2 ? a << 1 : 0);
    return product & 4 ? product ^ 7 : product;
}

bool is_lyndon(const String &s) {  // smaller than all its rotations
    for (size_t i = 1; i < s.size(); i++) {
        String rotated(s.begin() + (ll)i, s.end());
        rotated.insert(rotated.end(), s.begin(), s.begin() + (ll)i);
        if (rotated <= s) return false;
    }
    return true;
}

void test_traces() {
    for (const auto &[name, q, longest] : vector<tuple<string, int, ll>>{{"Z2", 2, 12}, {"Z3", 3, 8}, {"Z4", 4, 6}, {"GF4", 4, 6}, {"Z5", 5, 5}}) {
        const bool field = name == "GF4";
        vector<vector<ll>> all((size_t)(q * q), vector<ll>((size_t)longest + 1)), lyndon = all;
        for (size_t length = 1; length <= (size_t)longest; length++)
            all_strings(length, 0, q - 1, [&](const String &s) {
                int trace = 0, subtrace = 0;
                for (size_t i = 0; i < s.size(); i++) {
                    for (size_t j = 0; j < i; j++) subtrace = field ? subtrace ^ field_product(s[i], s[j]) : (subtrace + s[i] * s[j]) % q;
                    trace = field ? trace ^ s[i] : (trace + s[i]) % q;
                }
                all[(size_t)(trace * q + subtrace)][length]++;
                lyndon[(size_t)(trace * q + subtrace)][length] += is_lyndon(s);
            });
        for (int trace = 0; trace < q; trace++) {
            vector<Num> any_subtrace((size_t)longest);
            for (int subtrace = 0; subtrace < q; subtrace++) {
                const string rule = "ring=" + name + ";length=n;trace=" + std::to_string(trace) + ";subtrace=" + std::to_string(subtrace) + ";count=";
                const size_t place = (size_t)(trace * q + subtrace);
                check_rule(rule + "all", 1, {all[place].begin() + 1, all[place].end()});
                check_rule(rule + "lyndon", 1, {lyndon[place].begin() + 1, lyndon[place].end()});
                for (size_t n = 1; n <= any_subtrace.size(); n++) any_subtrace[n - 1] = any_subtrace[n - 1] + Num(lyndon[place][n]);
            }
            check_rule("ring=" + name + ";length=n;trace=" + std::to_string(trace) + ";count=lyndon", 1, any_subtrace);
        }
    }
}

// Strings where the largest next number depends on the ones before
vector<Num> count_growing(size_t longest, const function<int(const String &)> &most, const function<bool(const String &)> &belongs, int least = 0) {
    vector<ll> counts(longest + 1);
    String s;
    const function<void()> extend = [&] {
        counts[s.size()] += belongs(s);
        if (s.size() == longest) return;
        const int last = most(s);
        for (int x = least; x <= last; x++) {
            s.push_back(x);
            extend();
            s.pop_back();
        }
    };
    extend();
    return {counts.begin(), counts.end()};
}

bool always(const String &) { return true; }

void test_growth() {
    for (int growth : {1, 2, 3})
        for (bool fixed : {false, true})
            check_rule("growth=" + std::to_string(growth) + ";first=" + (fixed ? "1" : "growth") + ";length=n", 0,
                       count_growing(7, [&](const String &s) { return s.empty() ? (fixed ? 1 : growth) : growth + *max_element(s.begin(), s.end()); }, always, 1));
    check_rule("growth=n;first=growth;length=n", 1, for_each(1, 5, [](ll n) {
        return count_growing((size_t)n, [&](const String &s) { return (int)n + (s.empty() ? 0 : *max_element(s.begin(), s.end())); }, always, 1).back();
    }));
}

bool same_order(const int *a, const string &pattern) {
    for (size_t i = 0; i < 3; i++)
        for (size_t j = 0; j < i; j++)
            if ((a[j] < a[i]) != (pattern[j] < pattern[i]) || (a[j] == a[i]) != (pattern[j] == pattern[i])) return false;
    return true;
}

void test_inversions() {
    // those where only the steps matter, and others
    for (const vector<string> &avoided : vector<vector<string>>{{"012"}, {"000"}, {"012", "210"}, {"010", "021", "120"}, {"101", "102", "201"}, {"001", "110", "210"},
                                                                {"010"}, {"102"}, {"201"}, {"120"}, {"021"}, {"101"}, {"010", "101"}, {"000", "001", "011", "012"}}) {
        string rule;
        for (const string &pattern : avoided) rule += (rule.empty() ? "inversions=" : ",") + pattern;
        check_rule(rule + ";length=n", 0, count_growing(8, [](const String &s) { return (int)s.size(); }, [&](const String &s) {
            for (size_t i = 0; i + 3 <= s.size(); i++)
                for (const string &pattern : avoided)
                    if (same_order(&s[i], pattern)) return false;
            return true;
        }));
    }
}

int steps(const String &s, const string &kind) {
    int count = 0;
    for (size_t i = 1; i < s.size(); i++) count += kind == "ascents" ? s[i - 1] < s[i] : kind == "flats" ? s[i - 1] == s[i] : s[i - 1] > s[i];
    return count;
}

void test_bounded() {
    for (const string kind : {"ascents", "flats", "descents"})
        for (int extra : {1, 2}) {
            const auto most = [&](const String &s) { return s.empty() ? 0 : extra + steps(s, kind); };
            const string rule = "bounded=" + kind + ";extra=" + std::to_string(extra) + ";length=";
            check_rule(rule + "n", 0, count_growing(7, most, always));
            for (const string counted : {"ascents", "flats", "descents"})
                for (int count : {0, 2})
                    check_rule(rule + "n;" + counted + "=" + std::to_string(count), 0,
                               count_growing(7, most, [&](const String &s) { return steps(s, counted) == count; }));
            check_rule(rule + "2n;ascents=n", 0, for_each(0, 4, [&](ll n) {
                return count_growing((size_t)(2 * n), most, [&](const String &s) { return steps(s, "ascents") == n; }).back();
            }));
        }
}

// ---- word_collections.cpp ----

vector<int> letter_counts(const String &word, int letters) {
    vector<int> counts((size_t)letters);
    for (int letter : word) counts[(size_t)letter]++;
    return counts;
}

bool in_order(const String &word, int letters) {
    const vector<int> counts = letter_counts(word, letters);
    return is_sorted(counts.rbegin(), counts.rend());
}

bool for_beginnings(const String &word, const function<bool(const String &)> &right) {
    for (size_t length = 1; length <= word.size(); length++)
        if (!right({word.begin(), word.begin() + (ll)length})) return false;
    return true;
}

bool fits(const string &words, const String &word, int letters) {
    if (words == "any") return true;
    if (words == "sorted") return in_order(word, letters);
    if (words == "prefix") return for_beginnings(word, [&](const String &begin) { return in_order(begin, letters); });
    if (words == "majority") return 2 * accumulate(word.begin(), word.end(), 0) >= (int)word.size();
    return for_beginnings(word, [&](const String &begin) {
        const vector<int> counts = letter_counts(begin, letters);
        if (words == "chain") {
            const int last = begin.back();  // it is counted here, but not in the condition
            return last == 0 || (counts[(size_t)last - 1] > 0 && counts[(size_t)last - 1] >= counts[(size_t)last] - 1);
        }
        for (size_t i = 0; i < counts.size(); i++)
            for (size_t j = i + 1; j < counts.size(); j++)
                if (counts[i] && counts[i] < counts[j]) return false;
        return true;
    });
}

// Goes through the words one by one, and remembers how many collections there are with each number of letters and words, and each set of
// letters
ll count_collections(const string &words, int letters, const string &kind, int total, int exactly, const string &use) {
    map<tuple<int, int, int>, ll> ways{{{0, 0, 0}, 1}};
    for (int length = 1; length <= total; length++)
        all_strings((size_t)length, 0, letters - 1, [&](const String &word) {
            if (!fits(words, word, letters)) return;
            int present = 0;
            for (int letter : word) present |= 1 << letter;
            map<tuple<int, int, int>, ll> after = ways;
            for (const auto &[state, count] : ways)
                for (int times = 1; get<0>(state) + times * length <= total && (kind == "multisets" || times == 1); times++)
                    after[{get<0>(state) + times * length, get<1>(state) + times, get<2>(state) | present}] += count;
            ways = after;
        });
    ll result = 0;
    for (const auto &[state, count] : ways) {
        const auto [size, number, present] = state;
        if (size != total || (exactly && number != exactly)) continue;
        if (use == "all" && present != (1 << letters) - 1) continue;
        if (use == "first" && (present & (present + 1))) continue;
        if (use == "last" && letters && !(present >> (letters - 1) & 1)) continue;
        result += count;
    }
    return result;
}

void test_collections() {
    for (const string kind : {"sets", "multisets"}) {
        for (const string words : {"any", "sorted", "prefix"})
            for (const string use : {"", "last"}) {
                const string last = use.empty() ? "" : ";use=last", begin = "words=" + words + ";letters=";
                check_rule(begin + "3;collection=" + kind + ";total=n" + last, 0, for_each(0, 5, [&](ll n) { return count_collections(words, 3, kind, (int)n, 0, use); }));
                check_rule(begin + "n;collection=" + kind + ";total=n" + last, 0,
                           for_each(0, 4, [&](ll n) { return count_collections(words, (int)n, kind, (int)n, 0, use); }));
                check_rule(begin + "2;collection=" + kind + ";total=n;exactly=3" + last, 3,
                           for_each(3, 7, [&](ll n) { return count_collections(words, 2, kind, (int)n, 3, use); }));
            }
        for (const string use : {"all", "first"})
            check_rule("words=any;letters=n;collection=" + kind + ";total=n;use=" + use, 0,
                       for_each(0, 4, [&](ll n) { return count_collections("any", (int)n, kind, (int)n, 0, use); }));
        check_rule("words=any;letters=2;collection=" + kind + ";total=2n;use=all", 0,
                   for_each(0, 3, [&](ll n) { return count_collections("any", 2, kind, (int)(2 * n), 0, "all"); }));
        check_rule("words=majority;collection=" + kind + ";total=n", 0, for_each(0, 7, [&](ll n) { return count_collections("majority", 2, kind, (int)n, 0, ""); }));
    }
}

void test_ordered_words() {
    for (const string words : {"sorted", "prefix", "seen", "chain"})
        for (int letters : {1, 2, 3, 4})
            for (bool all : {false, true}) {
                if (all && words == "prefix") continue;
                check_rule("words=" + words + ";letters=" + std::to_string(letters) + ";total=n" + (all ? ";use=all" : ""), 0, for_each(0, 7, [&](ll n) {
                    return count_strings((size_t)n, 0, letters - 1, [&](const String &word) {
                        const vector<int> counts = letter_counts(word, letters);
                        return fits(words, word, letters) && (!all || count(counts.begin(), counts.end(), 0) == 0);
                    });
                }));
            }
    check_rule("words=sorted;letters=n;total=2n;use=all", 0, for_each(0, 3, [](ll n) {
        return count_strings((size_t)(2 * n), 0, max(0, (int)n - 1), [&](const String &word) {
            const vector<int> counts = letter_counts(word, (int)n);
            return in_order(word, (int)n) && count(counts.begin(), counts.end(), 0) == 0;
        });
    }));
    const auto equal_counts = [](ll letters, ll each) {
        return count_strings((size_t)(letters * each), 0, max(0, (int)letters - 1), [&](const String &word) {
            const vector<int> counts = letter_counts(word, max(1, (int)letters));
            return fits("seen", word, (int)letters) && count(counts.begin(), counts.end(), each) == (ll)counts.size();
        });
    };
    check_rule("words=seen;letters=3;each=n", 1, for_each(1, 3, [&](ll n) { return equal_counts(3, n); }));
    check_rule("words=seen;letters=n;each=2", 1, for_each(1, 4, [&](ll n) { return equal_counts(n, 2); }));
}

// Ballot sequences are standard Young tableaux, whose number for each shape comes from the hook lengths
void test_long_ballot_words() {
    for (ll letters : {2, 3, 4, 5, 8}) {
        vector<Num> expected(31);
        vector<ll> rows;
        const function<void(ll, ll)> add_rows = [&](ll left, ll most) {
            ll size = accumulate(rows.begin(), rows.end(), 0LL);
            BigInt ways = 1;  // size! / the product of the hook lengths
            for (ll i = 1; i <= size; i++) ways *= BigInt(i);
            for (size_t i = 0; i < rows.size(); i++)
                for (ll column = 0; column < rows[i]; column++) {
                    ll below = 0;
                    for (size_t j = i + 1; j < rows.size(); j++) below += rows[j] > column;
                    ways = ways / BigInt(rows[i] - column + below);
                }
            expected[(size_t)size] = expected[(size_t)size] + Num(ways);
            if ((ll)rows.size() == letters) return;
            for (ll row = 1; row <= min(left, most); row++) {
                rows.push_back(row);
                add_rows(left - row, row);
                rows.pop_back();
            }
        };
        add_rows(30, 30);
        check_rule("words=prefix;letters=" + std::to_string(letters) + ";total=n", 0, expected);
    }
}

// ---- substitutions.cpp ----

vector<Num> letters_of(const string &word) {
    vector<Num> letters;
    for (char letter : word) letters.push_back((ll)(letter - '0'));
    return letters;
}

void test_substitutions() {
    const auto apply = [](const string &word, const map<char, string> &images) {
        string result;
        for (char letter : word) result += images.at(letter);
        return result;
    };
    const map<char, string> images{{'0', "01"}, {'1', "20"}, {'2', "1"}};
    string word = "0";
    while (word.size() < 3000) word = apply(word, images);
    check_rule("word=0->0 1, 1->2 0, 2->1;start=0;limit=0", 1, letters_of(word.substr(0, 1000)));
    check_rule("word=0->0 1, 1->2 0, 2->1;start=0;limit=0;replace=0->1, 1->0 0, 2->3", 1,
               letters_of(apply(word, {{'0', "1"}, {'1', "00"}, {'2', "3"}}).substr(0, 1000)));
    // A003849, the Fibonacci word, as letters for another one: 1 - floor((n + 2) r) + floor((n + 1) r) with r = (sqrt(5) - 1) / 2
    string fibonacci = "0";
    while (fibonacci.size() < 3000) fibonacci = apply(fibonacci, {{'0', "01"}, {'1', "0"}});
    check_rule("word=A003849;replace=0->2, 1->1 0", 0, letters_of(apply(fibonacci, {{'0', "2"}, {'1', "10"}}).substr(0, 800)));
    // blocks, from the left
    string blocks = "00";
    for (int step = 0; step < 40 && blocks.size() < 3000; step++) {
        string next;
        for (size_t i = 0; i < blocks.size();) {
            const bool zeros = blocks.compare(i, 2, "00") == 0, mixed = blocks.compare(i, 2, "10") == 0;
            next += zeros ? "0010" : mixed ? "011" : blocks.substr(i, 1);
            i += zeros || mixed ? 2 : 1;
        }
        blocks = next;
    }
    CHECK(blocks.size() >= 500);
    check_rule("word=0 0->0 0 1 0, 1 0->0 1 1;start=0 0;limit=0", 1, letters_of(blocks.substr(0, 200)));
    check_rule("word=1->1 2, 2->1;start=1;digits=yes", 0, {1, 12, 121, 12112, 12112121});

    string mirror = "10";  // w(k+1) = w(k) a(k) and w(k) backward
    for (size_t k = 0; mirror.size() < 1000; k++) mirror += mirror[k] + string(mirror.rbegin(), mirror.rend());
    check_rule("word=1 0;mirror=yes", 1, letters_of(mirror.substr(0, 1000)));

    // up (1) if that stays on or below the line from (0,0) to (7,4), or else right (0)
    vector<Num> slope;
    for (ll x = 0, y = 0; slope.size() < 33;) {
        const bool up = 7 * (y + 1) <= 4 * x;
        slope.push_back((ll)up);
        (up ? y : x)++;
    }
    check_rule("word=slope 4/7", 1, slope);
}

void test_errors() {
    for (const string &rule : vector<string>
         {"numbers=0..2;length=n", "numbers=1..2;length=n;sum=i*x;total=0", "numbers=0..2;length=n;sum=i*y;total=0", "numbers=0..2;length=n;sum=i*x;total=n",
          "numbers=any;length=3;absolute=2n", "numbers=any;length=n+1;absolute=7", "numbers=-1..2;length=n;neighbors=zero", "numbers=-1..1;length=n;neighbors=one",
          "numbers=0..2;length=n;sum=i*x;total=0;sorted=yes", "ring=Z1;length=n;trace=0;count=all", "ring=Z3;length=n;trace=3;count=all",
          "ring=GF5;length=n;trace=0;count=all", "ring=Z3;length=n;trace=0;count=some", "growth=2;first=2;length=n", "inversions=013;length=n", "inversions=01;length=n",
          "bounded=steps;extra=1;length=n", "bounded=ascents;extra=0;length=n", "bounded=ascents;extra=1;length=n;ascents=1;flats=1",
          "words=some;letters=2;total=n", "words=any;letters=2;total=n;more=1", "words=any;letters=2;total=n;exactly=2", "words=seen;letters=2;collection=sets;total=n",
          "words=sorted;letters=2;total=n;use=first", "words=any;letters=2;each=n", "words=seen;letters=2;total=n;each=n", "word=0;start=0;limit=0",
          "word=0->1;limit=0", "word=->1;start=0;limit=0", "word=0->a;start=0;limit=0", "word=A003849", "word=A003849;replace=0->1;start=0", "word=slope 4",
          "word=slope 0/3", "word=1 0;mirror=no", "word=1->12;start=1;digits=yes", "word=0->1;start=0;digits=yes;limit=1"}) {
        bool refused = false;
        try {
            sequence_for(rule, 1);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_sums, test_longer_sums, test_sorted_sums, test_neighbors, test_traces, test_growth, test_inversions, test_bounded,
                                   test_collections, test_ordered_words, test_long_ballot_words, test_substitutions, test_errors};
    return run_part(tests, argc, argv);
}
