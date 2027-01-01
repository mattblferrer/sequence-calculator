// Words and permutations with a condition on their letters. One engine reads a rule such as
//
//     letters=0..1;length=n;where=count(001)=count(010)        as many 001 as 010, where they can overlap
//     letters=0..2;length=n;where=count(11)=0 & count(0)<=3
//     letters=1..3;length=2n;each=count(1)>=count(2) & count(2)>=count(3)        ballot sequences
//     letters=0..3 in order;length=n;where=count(00)+count(11)+count(22)+count(33)=0
//     steps=n;where=count(uuu)+count(ddd)=0        permutations of 1..n without 4 numbers in a row that go up or down
//     moves=-2..1;length=n        permutations of 1..n with i-2 <= p(i) <= i+1
//     moves=-4,-2,0,1,3;length=n
//
// The same rules can be rows of web/data/tables, with the kind "word": see read_word, which also knows those in number_strings.cpp,
// word_collections.cpp and substitutions.cpp. What each part means:
//
//     letters=   the letters, from 0 to 9. With "in order", only words where new letters come in order: so one of all those
//                that only differ in the names of the letters
//     steps=     permutations of 1 to this many numbers, by the word of their steps: u where the next number is larger, and d
//                where it is smaller
//     moves=     permutations p where p(i) - i is always one of these numbers
//     length=    how long the word or the permutation is, such as 2n+1
//     where=     what has to hold for the whole word. count(001) is how often it has this block
//     each=      what has to hold for each beginning of the word too, from the first letter on
//
// A condition compares sums of counts, such as 2*count(0)-count(1)<=length-3, where "length" is the number of letters (or
// steps), with = != < <= > >=. Several can be joined with & and |, where & is stronger.
//
// How it calculates: it adds one letter after the other, and counts the words for each state. A state has the end of the word,
// as far as it can be the beginning of a block, and the difference of both sides of each comparison. If that can only grow,
// everything above 0 is the same, so there are only a few of them. States from which the condition can't hold anymore are left
// out. For the steps of permutations, there is a number for each state and each rank of the last number among all so far: the
// next one can have any rank above it, or any other one below. For "moves", a state says which numbers near i are taken.
//
// Numbers that fit into 64 bits are exact. If they could be larger, this is done modulo many primes.

#include <cmath>
#include <map>
#include <set>
#include <sstream>

#include "native/modular_series.hpp"
#include "native/words.hpp"

namespace {

// ---- conditions ----

// A sum of counts compared with 0: value = constant + per_letter * length + the sum of factor * count(block)
struct Comparison {
    enum Kind { EQUAL, DIFFERENT, LESS, AT_MOST } kind = EQUAL;
    int constant = 0, per_letter = 0;
    map<string, int> factors;  // by block

    bool holds(int value) const {
        switch (kind) {
            case EQUAL: return value == 0;
            case DIFFERENT: return value != 0;
            case LESS: return value < 0;
            default: return value <= 0;
        }
    }
    // Once a value that can only grow is above 0, nothing changes anymore. The same for one that can only fall.
    bool only_grows() const {
        return per_letter >= 0 && all_of(factors.begin(), factors.end(), [](const auto &f) { return f.second >= 0; });
    }
    bool only_falls() const {
        return per_letter <= 0 && all_of(factors.begin(), factors.end(), [](const auto &f) { return f.second <= 0; });
    }
};

// Any of these groups of comparisons, where all in the group have to hold. The numbers are indices of comparisons.
using Condition = vector<vector<int>>;

class ConditionReader {
public:
    ConditionReader(const string &text, const string &letters, vector<Comparison> &comparisons)
        : text(text), letters(letters), comparisons(comparisons) {}

    Condition read() {
        Condition any;
        do {
            any.emplace_back();
            do any.back().push_back(comparison());
            while (take("&"));
        } while (take("|"));
        if (at != text.size()) fail();
        return any;
    }

private:
    const string text, letters;
    vector<Comparison> &comparisons;
    size_t at = 0;

    [[noreturn]] void fail() const { throw runtime_error("can't read the condition " + text + " from position " + std::to_string(at) + " on"); }

    bool take(const string &token) {
        while (at < text.size() && text[at] == ' ') at++;
        if (text.compare(at, token.size(), token) != 0) return false;
        at += token.size();
        while (at < text.size() && text[at] == ' ') at++;
        return true;
    }

    int number() {
        const size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at == start || at - start > 6) fail();
        return stoi(text.substr(start, at - start));
    }

    // adds sign * (the sum that starts here)
    void sum(Comparison &to, int sign) {
        int factor = take("-") ? -sign : sign;
        while (true) {
            bool has_number = false;
            if (at < text.size() && isdigit((unsigned char)text[at])) {
                factor *= number();
                has_number = true;
            }
            if (has_number && !take("*")) to.constant += factor;
            else if (take("length")) to.per_letter += factor;
            else if (take("count(")) {
                const size_t end = text.find(')', at);
                if (end == string::npos || end == at) fail();
                const string block = text.substr(at, end - at);
                if (block.find_first_not_of(letters) != string::npos) fail();
                at = end;
                take(")");
                to.factors[block] += factor;
            }
            else fail();
            if (take("+")) factor = sign;
            else if (take("-")) factor = -sign;
            else return;
        }
    }

    int comparison() {
        Comparison result;
        sum(result, 1);
        int sign = 1;  // for a > b, it is b < a
        if (take("!=")) result.kind = Comparison::DIFFERENT;
        else if (take("<=")) result.kind = Comparison::AT_MOST;
        else if (take(">=")) result.kind = Comparison::AT_MOST, sign = -1;
        else if (take("=")) result.kind = Comparison::EQUAL;
        else if (take("<")) result.kind = Comparison::LESS;
        else if (take(">")) result.kind = Comparison::LESS, sign = -1;
        else fail();
        sum(result, -1);
        if (sign < 0) {
            result.constant = -result.constant;
            result.per_letter = -result.per_letter;
            for (auto &[block, factor] : result.factors) factor = -factor;
        }
        comparisons.push_back(result);
        return (int)comparisons.size() - 1;
    }
};

// ---- rules ----

struct Rule {
    enum Kind { LETTERS, STEPS, MOVES } kind = LETTERS;
    string letters;
    bool in_order = false;
    vector<int> moves;             // in increasing order
    ll per_n = 1, shift = 0;       // the length for a(n) is per_n n + shift
    vector<Comparison> comparisons;
    Condition where, each;         // empty if there is none

    ll length(ll n) const { return per_n * n + shift; }
};

void read_length(const string &text, Rule &rule) {
    const Linear length = read_linear(text);
    rule.per_n = length.slope;
    rule.shift = length.shift;
    if (rule.per_n < 0) throw runtime_error("can't read the length " + text);
}

vector<int> read_moves(const string &text) {
    const auto number = [&](const string &part) {
        size_t used = 0;
        int value = 99;
        try {
            value = stoi(part, &used);
        }
        catch (const exception &) {
        }
        if (used == 0 || used != part.size() || abs(value) > 30) throw runtime_error("can't read the moves " + text);
        return value;
    };
    set<int> moves;
    if (const size_t dots = text.find(".."); dots != string::npos) {
        const int last = number(text.substr(dots + 2));
        for (int move = number(text.substr(0, dots)); move <= last; move++) moves.insert(move);
    }
    else {
        istringstream items(text);
        for (string item; getline(items, item, ',');) moves.insert(number(item));
    }
    if (moves.empty() || *moves.begin() > 0 || *moves.rbegin() < 0) throw runtime_error("the moves need one up to 0 and one from 0 on");
    if (*moves.rbegin() - *moves.begin() > 29) throw runtime_error("the moves are too far apart");
    return {moves.begin(), moves.end()};
}

Rule read_rule(const string &text) {
    RuleParts parts(text);
    const auto take = [&](const string &name) { return parts.take(name); };
    Rule rule;
    string letters = take("letters"), length = take("length");
    const string steps = take("steps"), moves = take("moves");
    if (letters.empty() + steps.empty() + moves.empty() != 2) throw runtime_error("a rule needs letters, steps or moves");
    if (!steps.empty()) {
        if (!length.empty()) throw runtime_error("the steps say the length already");
        rule.kind = Rule::STEPS;
        rule.letters = "ud";
        length = steps;
    }
    else if (!moves.empty()) {
        rule.kind = Rule::MOVES;
        rule.moves = read_moves(moves);
    }
    else {
        if (const size_t at = letters.find(" in order"); at != string::npos && at + 9 == letters.size()) {
            rule.in_order = true;
            letters.resize(at);
        }
        if (letters.size() != 4 || !isdigit((unsigned char)letters[0]) || letters.substr(1, 2) != ".." || !isdigit((unsigned char)letters[3]) ||
            letters[3] < letters[0])
            throw runtime_error("can't read the letters " + letters);
        for (char c = letters[0]; c <= letters[3]; c++) rule.letters += c;
    }
    read_length(length, rule);
    for (auto &[name, condition] : {pair{"where", &rule.where}, pair{"each", &rule.each}}) {
        const string value = take(name);
        if (value.empty()) continue;
        if (rule.kind == Rule::MOVES) throw runtime_error("moves can't have a condition");
        *condition = ConditionReader(value, rule.letters, rule.comparisons).read();
    }
    parts.finish();
    return rule;
}

// ---- states ----

// The states that can be reached, each with the state after each letter. More are added when the words get longer.
class States {
public:
    static constexpr int NOWHERE = -1;
    using Key = vector<int>;

    virtual ~States() = default;

    // makes sure that the moves of all states are there that words with fewer letters than this can have
    void extend(ll length, Limits &limits) {
        for (; layers < length; layers++) {
            const size_t end = keys.size();
            for (size_t state = first_after.back(); state < end; state++) {
                const Key from = keys[state];
                for (int letter = 0; letter < letters; letter++) next.push_back(after(from, letter));
                limits.tick(20 * letters);
            }
            first_after.push_back(end);
            if (keys.size() > MOST) throw EvalError(Failure::TooLarge, "there are too many states");
        }
    }
    // how many of them words with this many letters can have: the first ones
    size_t count(ll length) const { return length < (ll)first_after.size() - 1 ? first_after[(size_t)length + 1] : keys.size(); }
    int move(size_t state, int letter) const { return next[state * (size_t)letters + (size_t)letter]; }
    bool accepted(size_t state) const { return ends[state]; }

    int letters = 0;  // how many

protected:
    static constexpr size_t MOST = 20000000;

    virtual int after(const Key &key, int letter) = 0;
    int add(const Key &key, bool end) {
        const auto [found, added] = numbers.insert({key, (int)keys.size()});
        if (added) {
            keys.push_back(key);
            ends.push_back(end);
        }
        return found->second;
    }

private:
    map<Key, int> numbers;
    vector<Key> keys;
    vector<char> ends;
    vector<int> next;
    vector<size_t> first_after{0};  // the states that are new after so many letters start here
    ll layers = 0;
};

// For words: the end of the word, the value of each comparison, and how many letters there were if they come in order
class WordStates : public States {
public:
    explicit WordStates(const Rule &rule): rule(rule) {
        letters = (int)rule.letters.size();
        set<string> beginnings{""};
        set<string> blocks;
        for (const Comparison &c : rule.comparisons)
            for (const auto &[block, factor] : c.factors) {
                if (factor) blocks.insert(block);
                for (size_t size = 1; factor && size <= block.size(); size++) beginnings.insert(block.substr(0, size));
            }
        const vector<string> nodes(beginnings.begin(), beginnings.end());  // the first one is empty
        for (const string &node : nodes)
            for (char letter : rule.letters) {
                const string word = node + letter;
                size_t skip = 0;
                while (!beginnings.count(word.substr(skip))) skip++;
                node_after.push_back((int)(lower_bound(nodes.begin(), nodes.end(), word.substr(skip)) - nodes.begin()));
                for (const Comparison &c : rule.comparisons) {
                    int change = c.per_letter;
                    for (const auto &[block, factor] : c.factors) change += word.ends_with(block) ? factor : 0;
                    changes.push_back(change);
                }
            }
        Key start{0, 0};
        for (const Comparison &c : rule.comparisons) start.push_back(c.constant);
        settle(start);
        add(start, possible(rule.where, start) && holds(rule.where, start));
    }

private:
    const Rule rule;
    vector<int> node_after, changes;  // for each node and letter, and the changes for each comparison too

    void settle(Key &key) const {
        for (size_t i = 0; i < rule.comparisons.size(); i++) {
            int &value = key[i + 2];
            if (value > 0 && rule.comparisons[i].only_grows()) value = 1;
            if (value < 0 && rule.comparisons[i].only_falls()) value = -1;
        }
    }
    bool holds(const Condition &condition, const Key &key) const {
        if (condition.empty()) return true;
        return any_of(condition.begin(), condition.end(), [&](const vector<int> &group) {
            return all_of(group.begin(), group.end(), [&](int i) { return rule.comparisons[i].holds(key[i + 2]); });
        });
    }
    bool possible(const Condition &condition, const Key &key) const {  // can it still hold in the end?
        if (condition.empty()) return true;
        return any_of(condition.begin(), condition.end(), [&](const vector<int> &group) {
            return all_of(group.begin(), group.end(), [&](int i) {
                const Comparison &c = rule.comparisons[i];
                const int value = key[i + 2];
                const bool settled = (value > 0 && c.only_grows()) || (value < 0 && c.only_falls());
                return !settled || c.holds(value);
            });
        });
    }

    int after(const Key &key, int letter) override {
        if (rule.in_order && letter > key[1]) return NOWHERE;
        Key to = key;
        const size_t move = (size_t)key[0] * rule.letters.size() + (size_t)letter;
        to[0] = node_after[move];
        if (rule.in_order) to[1] = max(key[1], min(letter + 1, (int)rule.letters.size() - 1));
        for (size_t i = 0; i < rule.comparisons.size(); i++) to[i + 2] += changes[move * rule.comparisons.size() + i];
        settle(to);
        if (!holds(rule.each, to) || !possible(rule.where, to)) return NOWHERE;
        return add(to, holds(rule.where, to));
    }
};

// For permutations where p(i) - i is between the first and the last move: which of the numbers from i + first to i + last are
// taken, as bits. Those below 1 are taken from the start. The number i + first has to be taken now, because it is too small
// later. In the end, none above the length is taken, which is the state at the start again.
class MoveStates : public States {
public:
    explicit MoveStates(const Rule &rule): moves(rule.moves) {
        letters = (int)moves.size();
        add({(1 << -moves.front()) - 1}, true);
    }

private:
    const vector<int> moves;

    int after(const Key &key, int letter) override {
        const int bit = 1 << (moves[letter] - moves.front());
        if ((key[0] & bit) || !((key[0] | bit) & 1)) return NOWHERE;
        const int to = (key[0] | bit) >> 1;
        return add({to}, to == (1 << -moves.front()) - 1);
    }
};

// ---- counting ----

struct Exact {  // whole numbers modulo 2^64, where the results are known to be smaller
    using Value = ull;
    static ull add(ull a, ull b) { return a + b; }
    static ull one() { return 1; }
};

struct Modular {
    using Value = Residue;
    const Field &f;
    Residue add(Residue a, Residue b) const { return f.add(a, b); }
    Residue one() const { return f.one(); }
};

// How many words with 0, 1, ..., "longest" letters are accepted
template <class Numbers>
vector<typename Numbers::Value> count_words(const Numbers &numbers, const States &states, ll longest, Limits &limits) {
    using Value = typename Numbers::Value;
    vector<Value> ways{numbers.one()}, after, totals;
    for (ll length = 0; length <= longest; length++) {
        Value total = 0;
        for (size_t state = 0; state < ways.size(); state++)
            if (states.accepted(state)) total = numbers.add(total, ways[state]);
        totals.push_back(total);
        if (length == longest) break;
        after.assign(states.count(length + 1), 0);
        for (size_t state = 0; state < ways.size(); state++) {
            if (!ways[state]) continue;
            for (int letter = 0; letter < states.letters; letter++)
                if (const int to = states.move(state, letter); to != States::NOWHERE) after[(size_t)to] = numbers.add(after[(size_t)to], ways[state]);
        }
        limits.tick((ll)ways.size() * states.letters);
        swap(ways, after);
    }
    return totals;
}

// The same for permutations by their steps, with 1, 2, ..., "longest" + 1 numbers. ways[state] has the number of them for each
// rank of the last number, from 0 on.
template <class Numbers>
vector<typename Numbers::Value> count_steps(const Numbers &numbers, const States &states, ll longest, Limits &limits) {
    using Value = typename Numbers::Value;
    vector<vector<Value>> ways{{numbers.one()}}, after;
    vector<Value> totals;
    for (ll length = 0; length <= longest; length++) {
        Value total = 0;
        for (size_t state = 0; state < ways.size(); state++)
            if (states.accepted(state))
                for (const Value &w : ways[state]) total = numbers.add(total, w);
        totals.push_back(total);
        if (length == longest) break;
        const size_t ranks = (size_t)length + 1;
        after.assign(states.count(length + 1), {});
        for (size_t state = 0; state < ways.size(); state++) {
            if (ways[state].empty()) continue;
            limits.tick(2 * (ll)ranks);
            if (const int up = states.move(state, 0); up != States::NOWHERE) {  // the new rank is above the last one
                vector<Value> &to = after[(size_t)up];
                to.resize(ranks + 1);
                Value below = 0;
                for (size_t rank = 1; rank <= ranks; rank++) {
                    below = numbers.add(below, ways[state][rank - 1]);
                    to[rank] = numbers.add(to[rank], below);
                }
            }
            if (const int down = states.move(state, 1); down != States::NOWHERE) {  // or takes its place, or one below
                vector<Value> &to = after[(size_t)down];
                to.resize(ranks + 1);
                Value above = 0;
                for (size_t rank = ranks; rank-- > 0;) {
                    above = numbers.add(above, ways[state][rank]);
                    to[rank] = numbers.add(to[rank], above);
                }
            }
        }
        swap(ways, after);
    }
    return totals;
}

// a(n) for each of these n
vector<Num> count_all(const Rule &rule, const vector<ll> &places, Limits &limits) {
    // permutations of 0 numbers have no steps, like those of 1 number
    const auto letters = [&](ll n) { return rule.kind == Rule::STEPS ? max(0LL, rule.length(n) - 1) : rule.length(n); };
    ll longest = 0;
    for (ll n : places) {
        if (rule.length(n) < 0) throw EvalError(Failure::Internal, "the word has a length below 0");
        longest = max(longest, letters(n));
    }
    unique_ptr<States> states;
    if (rule.kind == Rule::MOVES) states = make_unique<MoveStates>(rule);
    else states = make_unique<WordStates>(rule);
    states->extend(longest, limits);

    const auto pick = [&](const auto &totals) {
        vector<typename decay_t<decltype(totals)>::value_type> picked;
        for (ll n : places) picked.push_back(totals[(size_t)letters(n)]);
        return picked;
    };
    const auto count = [&](const auto &numbers) {
        return pick(rule.kind == Rule::STEPS ? count_steps(numbers, *states, longest, limits) : count_words(numbers, *states, longest, limits));
    };
    const bool small = rule.kind == Rule::STEPS ? longest < 20 : (double)longest * log2((double)states->letters) < 63;
    vector<Num> result;
    if (small) {
        for (ull value : count(Exact{})) result.push_back(Num((ll)value));
        return result;
    }
    for (BigInt &value : whole_numbers(places.size(), 16, [&](const Field &f) { return Series(count(Modular{f})); }, limits))
        result.push_back(Num(std::move(value)));
    return result;
}

}  // namespace

RuleParts::RuleParts(const string &text) {
    istringstream items(text);
    for (string item; getline(items, item, ';');) {
        const size_t equals = item.find('=');
        if (equals == string::npos || !parts.insert({item.substr(0, equals), item.substr(equals + 1)}).second)
            throw runtime_error("can't read this part of the rule: " + item);
    }
}

string RuleParts::take(const string &name) {
    const auto found = parts.find(name);
    if (found == parts.end()) return "";
    const string value = found->second;
    parts.erase(found);
    return value;
}

void RuleParts::finish() const {
    if (!parts.empty()) throw runtime_error("unknown part of a rule: " + parts.begin()->first);
}

Linear read_linear(const string &text) {
    Linear result;
    size_t at = 0;
    for (int part = 0; at < text.size(); part++) {
        int sign = 1;
        if (text[at] == '-' || text[at] == '+') sign = text[at++] == '-' ? -1 : 1;
        else if (part) break;
        const size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at - start > 6) break;
        const ll value = at > start ? stoll(text.substr(start, at - start)) : 1;
        if (at < text.size() && text[at] == 'n') result.slope += sign * value, at++;
        else if (at > start) result.shift += sign * value;
        else break;
    }
    if (text.empty() || at != text.size()) throw runtime_error("can't read " + text + ", which has to be like 2n+1");
    return result;
}

NativeSequence word_sequence(int id, ll offset, ll largest, const string &text) {
    const auto rule = make_shared<const Rule>(read_rule(text));
    if (rule->length(offset) < 0) throw runtime_error("the first word has a length below 0");
    NativeSequence sequence = from_list(id, offset, largest, [rule, offset](ll n, Limits &limits) {
        vector<ll> places;
        for (ll i = offset; i <= n; i++) places.push_back(i);
        return count_all(*rule, places, limits);
    }, "");
    sequence.compute = [rule](const Num &n, Limits &limits) { return count_all(*rule, {n.small()}, limits)[0]; };
    sequence.method = "Counts the words or permutations with the rule " + text + ", one letter after the other. A state has what the letters so "
                      "far mean for the condition. Large numbers are calculated modulo many primes, and put back together.";
    return sequence;
}

// A row such as A164137,0,word,,500,,"letters=0..1;length=n;where=count(000)=count(001)": the largest n, and the rule
// Rules that start with something else are for the other files, see words.hpp.
NativeSequence read_word(const TableRow &row, const FindSequence &find) {
    if (!row.status.empty() || !row.first_terms.empty()) throw runtime_error("words have no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 1 || !numbers[0].is_small() || numbers[0] < Num(row.offset)) throw runtime_error("words need their largest n");
    const ll largest = numbers[0].small();
    const string first = row.formula.substr(0, row.formula.find('='));
    if (first == "numbers" || first == "ring" || first == "growth" || first == "inversions" || first == "bounded")
        return number_strings(row.offset, largest, row.formula);
    if (first == "words") return word_collections(row.offset, largest, row.formula);
    if (first == "word") return substitution_word(row.offset, largest, row.formula, find);
    return word_sequence(0, row.offset, largest, row.formula);
}
