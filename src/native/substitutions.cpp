// Infinite words that come from replacing letters. The rules, which are rows of web/data/tables with the kind "word":
//
//     word=0->1, 1->0 1 0 0;start=0;limit=0          replaces all letters again and again, and takes the limit of those words that
//                                                    begin with 0. Letters are numbers, with spaces between them
//     word=0 0->1 0 0 0, 1 0->0 0 0;start=0 0;limit=0     the same with blocks: from the left, the first rule that fits is used,
//                                                    and a letter where none fits stays
//     word=A003849;replace=0->0 1, 1->1 0            replaces letters or blocks once, in the terms of another sequence
//     word=0->1, 1->1 1 0;start=1;limit=1;replace=1 1->0      the same in the limit of a word
//     word=1->1 2, 2->1;start=1;digits=yes           a(n) has the word after n times as its decimal digits
//     word=1 0 1;mirror=yes                          w(1) = 101, and w(k+1) is w(k), a(k) and w(k) backward
//     word=slope 4/7                                 the steps 0 (right) and 1 (up) from (0,0) that stay as close as possible below
//                                                    the line y = 4x/7
//
// Only the beginning of a word is kept. The end of it isn't known after a block could start there, so that is cut off.

#include <sstream>

#include "native/words.hpp"

namespace {

using Word = vector<int>;
struct Replacement {
    Word from, to;
};

Word read_letters(const string &text) {
    istringstream items(text);
    Word word;
    for (string item; items >> item;) {
        if (item.size() > 4 || item.find_first_not_of("0123456789") != string::npos) throw runtime_error("can't read the letters " + text);
        word.push_back(stoi(item));
    }
    return word;
}

vector<Replacement> read_replacements(const string &text) {
    vector<Replacement> result;
    istringstream items(text);
    for (string item; getline(items, item, ',');) {
        const size_t arrow = item.find("->");
        if (arrow == string::npos) throw runtime_error("can't read the replacement " + item);
        result.push_back({read_letters(item.substr(0, arrow)), read_letters(item.substr(arrow + 2))});
        if (result.back().from.empty()) throw runtime_error("a replacement needs letters to replace");
    }
    if (result.empty()) throw runtime_error("there is nothing to replace");
    return result;
}

// The word after replacing everything once, up to "most" letters. If the word goes on after its last letter ("open"), only what
// doesn't depend on that is replaced.
Word replace_all(const vector<Replacement> &rules, const Word &word, bool open, size_t most, bool &cut, Limits &limits) {
    size_t longest = 1;
    for (const Replacement &rule : rules) longest = max(longest, rule.from.size());
    const size_t end = !open ? word.size() : word.size() >= longest ? word.size() - longest + 1 : 0;
    Word result;
    limits.tick((ll)min(word.size(), most) * (ll)rules.size());
    cut = open;
    for (size_t at = 0; at < end;) {
        if (result.size() >= most) {
            cut = true;
            result.resize(most);
            break;
        }
        const Replacement *found = nullptr;
        for (const Replacement &rule : rules)
            if (rule.from.size() <= word.size() - at && equal(rule.from.begin(), rule.from.end(), word.begin() + (ll)at)) {
                found = &rule;
                break;
            }
        if (found) {
            result.insert(result.end(), found->to.begin(), found->to.end());
            at += found->from.size();
        }
        else result.push_back(word[at++]);
    }
    return result;
}

Word limit_word(const vector<Replacement> &rules, const Word &start, const Word &limit, size_t count, Limits &limits) {
    const size_t kept = 2 * count + 1000;
    constexpr int MOST_STEPS = 2000;
    Word word = start, last;
    bool cut = false;
    for (int step = 0; step < MOST_STEPS; step++) {
        if (word.size() >= count && word.size() >= limit.size() && equal(limit.begin(), limit.end(), word.begin())) {
            // All later ones begin in the same way, because what a word begins with only depends on the beginning of earlier ones
            if (last.size() >= count && equal(word.begin(), word.begin() + (ll)count, last.begin())) {
                word.resize(count);
                return word;
            }
            last = word;
        }
        word = replace_all(rules, word, cut, kept, cut, limits);
    }
    throw EvalError(Failure::TooLarge, "the words don't get to a limit of this length");
}

vector<Num> to_numbers(const Word &word, size_t count) {
    return {word.begin(), word.begin() + (ll)count};
}

NativeSequence of_sequence(ll offset, ll largest, int id, const vector<Replacement> &rules, const FindSequence &find) {
    NativeSequence sequence = from_list(0, offset, largest, [=](ll n, Limits &limits) {
        const NativeSequence *source = find(id);
        if (!source) throw EvalError(Failure::Internal, "the sequence with the letters isn't there");
        const size_t count = (size_t)(n - offset + 1);
        for (size_t letters = count + 100;; letters *= 2) {
            const ll last = source->offset + (ll)letters - 1;
            if (source->largest && last > *source->largest) throw EvalError(Failure::TooLarge, "the sequence with the letters isn't known that far");
            Word word;
            const auto take = [&](const Num &letter) {
                if (!letter.is_small() || letter < Num(0) || letter > Num(9999)) throw EvalError(Failure::Internal, "a term isn't a letter");
                word.push_back((int)letter.small());
            };
            if (source->list)
                for (const Num &letter : source->list(last, limits)) take(letter);
            else {
                const ComputeOne term = compute_several(*source);
                for (ll i = source->offset; i <= last; i++) take(term(i, limits));
            }
            bool cut = false;
            const Word result = replace_all(rules, word, true, count, cut, limits);
            if (result.size() >= count) return to_numbers(result, count);
        }
    }, "Replaces the letters in the terms of A" + string(6 - min<size_t>(6, std::to_string(id).size()), '0') + std::to_string(id) + ", from the left.");
    sequence.sources = {id};
    return sequence;
}

}  // namespace

NativeSequence substitution_word(ll offset, ll largest, const string &text, const FindSequence &find) {
    RuleParts parts(text);
    const string word = parts.take("word"), replace = parts.take("replace"), digits = parts.take("digits"), mirror = parts.take("mirror");
    const Word start = read_letters(parts.take("start")), limit = read_letters(parts.take("limit"));
    parts.finish();
    const auto only = [&](bool right) {
        if (!right) throw runtime_error("this rule for a word isn't possible: " + text);
    };
    if (word.size() == 7 && word[0] == 'A') {
        only(!replace.empty() && digits.empty() && mirror.empty() && start.empty() && limit.empty());
        return of_sequence(offset, largest, stoi(word.substr(1)), read_replacements(replace), find);
    }
    only(replace.empty() || (!limit.empty() && word.find("->") != string::npos));
    if (word.starts_with("slope ")) {
        only(digits.empty() && mirror.empty() && start.empty() && limit.empty());
        const size_t slash = word.find('/');
        const Word up = read_letters(word.substr(6, slash - 6)), right = slash == string::npos ? Word{} : read_letters(word.substr(slash + 1));
        only(up.size() == 1 && right.size() == 1 && up[0] > 0 && right[0] > 0);
        NativeSequence sequence;
        sequence.offset = offset;
        sequence.largest = largest;
        const ll rise = up[0], run = right[0];
        // After k steps, the height y is the largest one where the k-th step was still allowed: y run <= x rise with x + y = k
        sequence.compute = [=](const Num &n, Limits &) {
            const ll period = rise + run, step = (n.small() - offset) % period;
            return Num((step + 1) * rise / period - step * rise / period);
        };
        sequence.method = "The height after k steps is floor(" + std::to_string(rise) + " k / " + std::to_string(rise + run) + ").";
        return sequence;
    }
    if (!mirror.empty()) {
        const Word first = read_letters(word);
        only(mirror == "yes" && digits.empty() && start.empty() && limit.empty() && !first.empty());
        return from_list(0, offset, largest, [=](ll n, Limits &limits) {
            const size_t count = (size_t)(n - offset + 1);
            Word all = first;
            for (size_t k = 0; all.size() < count; k++) {
                const size_t size = all.size();
                limits.tick((ll)size);
                all.push_back(Word::value_type(all[k]));
                for (size_t i = size; i-- > 0;) all.push_back(Word::value_type(all[i]));
            }
            return to_numbers(all, count);
        }, "Puts a letter and the same word backward after the word so far, again and again.");
    }
    const vector<Replacement> rules = read_replacements(word);
    only(!start.empty());
    if (!digits.empty()) {
        only(digits == "yes" && limit.empty() && offset >= 0);
        for (const Replacement &rule : rules)
            for (int letter : rule.to) only(letter <= 9);
        NativeSequence sequence;
        sequence.offset = offset;
        sequence.largest = largest;
        sequence.compute = [=](const Num &n, Limits &limits) {
            Word letters = start;
            bool cut = false;
            for (ll step = offset; step < n.small(); step++) {
                letters = replace_all(rules, letters, false, 1000001, cut, limits);
                limits.check_digits((double)letters.size());
            }
            string number;
            for (int letter : letters) number += (char)('0' + letter);
            return Num(number);
        };
        sequence.method = "Replaces the letters as often as the offset says, and reads the word as a decimal number.";
        return sequence;
    }
    if (!replace.empty()) {
        const vector<Replacement> once = read_replacements(replace);
        return from_list(0, offset, largest, [=](ll n, Limits &limits) {
            const size_t count = (size_t)(n - offset + 1);
            for (size_t letters = count + 100;; letters *= 2) {
                bool cut = false;
                const Word result = replace_all(once, limit_word(rules, start, limit, letters, limits), true, count, cut, limits);
                if (result.size() >= count) return to_numbers(result, count);
            }
        }, "Replaces the letters again and again, until the beginning of the word stays the same: " + word + ". Then it replaces " + replace + " once.");
    }
    return from_list(0, offset, largest, [=](ll n, Limits &limits) {
        const size_t count = (size_t)(n - offset + 1);
        return to_numbers(limit_word(rules, start, limit, count, limits), count);
    }, "Replaces the letters again and again, until the beginning of the word stays the same: " + word + ".");
}
