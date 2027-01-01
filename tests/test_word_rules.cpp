// The rules for words and permutations in src/native/words.cpp, against all words or permutations, one by one, with the condition
// written in C++.
//
// usage: test_word_rules [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <functional>
#include <sstream>

#include "modulo.hpp"
#include "native/words.hpp"
#include "native_checks.hpp"

namespace {

int blocks(const string &word, const string &block) {
    int count = 0;
    for (size_t i = 0; i + block.size() <= word.size(); i++) count += word.compare(i, block.size(), block) == 0;
    return count;
}

// The numbers for 0, 1, ..., both as a list and each alone
void check_rule(const string &rule, const vector<ll> &expected) {
    const NativeSequence sequence = word_sequence(0, 0, 100000, rule);
    const vector<Num> list = sequence.list((ll)expected.size() - 1, no_limits);
    for (size_t n = 0; n < expected.size(); n++) {
        if (list[n] != Num(expected[n])) cerr << rule << " at n = " << n << "\n";
        CHECK_EQUAL(list[n].to_string(), Num(expected[n]).to_string());
        CHECK_EQUAL(sequence.compute((ll)n, no_limits).to_string(), Num(expected[n]).to_string());
    }
}

// How many words with 0, 1, ..., "longest" of these letters belong to it
vector<ll> count_words(const string &letters, size_t longest, const function<bool(const string &)> &belongs) {
    vector<ll> counts(longest + 1);
    string word;
    const function<void()> extend = [&] {
        counts[word.size()] += belongs(word);
        if (word.size() == longest) return;
        for (char letter : letters) {
            word += letter;
            extend();
            word.pop_back();
        }
    };
    extend();
    return counts;
}

void test_words() {
    check_rule("letters=0..1;length=n", count_words("01", 10, [](const string &) { return true; }));
    check_rule("letters=0..1;length=n;where=count(001)=count(010)",
               count_words("01", 14, [](const string &w) { return blocks(w, "001") == blocks(w, "010"); }));
    check_rule("letters=0..1;length=n;where=count(00000)=count(01010)",
               count_words("01", 14, [](const string &w) { return blocks(w, "00000") == blocks(w, "01010"); }));
    check_rule("letters=1..3;length=n;where=count(111) = count(213)",
               count_words("123", 9, [](const string &w) { return blocks(w, "111") == blocks(w, "213"); }));
    check_rule("letters=0..2;length=n;where=count(11)=0 & count(0)<=3",
               count_words("012", 9, [](const string &w) { return !blocks(w, "11") && blocks(w, "0") <= 3; }));
    check_rule("letters=0..2;length=n;where=count(01)>1 & count(2)!=2 | count(12)>=3",
               count_words("012", 9, [](const string &w) {
                   return (blocks(w, "01") > 1 && blocks(w, "2") != 2) || blocks(w, "12") >= 3;
               }));
    check_rule("letters=0..1;length=n;where=2*count(0)-count(11)<length-1",
               count_words("01", 12, [](const string &w) { return 2 * blocks(w, "0") - blocks(w, "11") < (int)w.size() - 1; }));
    check_rule("letters=0..1;length=n;where=count(0)+2<3*count(101)+1",
               count_words("01", 12, [](const string &w) { return blocks(w, "0") + 2 < 3 * blocks(w, "101") + 1; }));
}

bool each_beginning(const string &word, const function<bool(const string &)> &holds) {
    for (size_t size = 1; size <= word.size(); size++)
        if (!holds(word.substr(0, size))) return false;
    return true;
}

void test_beginnings_and_order() {
    check_rule("letters=1..3;length=n;each=count(1)>=count(2) & count(2)>=count(3)", count_words("123", 9, [](const string &word) {
        return each_beginning(word, [](const string &w) { return blocks(w, "1") >= blocks(w, "2") && blocks(w, "2") >= blocks(w, "3"); });
    }));
    check_rule("letters=0..1;length=n;each=count(0)>count(1);where=count(00)=count(01)", count_words("01", 12, [](const string &word) {
        return blocks(word, "00") == blocks(word, "01") &&
               each_beginning(word, [](const string &w) { return blocks(w, "0") > blocks(w, "1"); });
    }));
    const auto ordered = [](const string &word) {  // is each letter at most one above those before it?
        char next = '0';
        for (char letter : word) {
            if (letter > next) return false;
            if (letter == next) next++;
        }
        return true;
    };
    check_rule("letters=0..3 in order;length=n;where=count(00)+count(11)+count(22)+count(33)=0", count_words("0123", 8, [&](const string &w) {
        return ordered(w) && blocks(w, "00") + blocks(w, "11") + blocks(w, "22") + blocks(w, "33") == 0;
    }));
    check_rule("letters=0..2 in order;length=n", count_words("012", 9, ordered));
    // other lengths
    const vector<ll> balanced = count_words("01", 13, [](const string &w) { return 2 * blocks(w, "0") <= (int)w.size(); });
    check_rule("letters=0..1;length=2n+1;where=2*count(0)<=length", {balanced[1], balanced[3], balanced[5], balanced[7], balanced[9], balanced[11], balanced[13]});
    // a word can have no letters, but not fewer
    CHECK_EQUAL(word_sequence(0, 1, 10, "letters=0..1;length=n-1").compute(1, no_limits).to_string(), "1");
}

// The same for all permutations of 1 to n, up to n = longest
vector<ll> count_permutations(int longest, const function<bool(const vector<int> &)> &belongs) {
    vector<ll> counts;
    for (int n = 0; n <= longest; n++) {
        vector<int> p((size_t)n);
        iota(p.begin(), p.end(), 1);
        ll count = 0;
        do count += belongs(p);
        while (next_permutation(p.begin(), p.end()));
        counts.push_back(count);
    }
    return counts;
}

string steps(const vector<int> &p) {
    string word;
    for (size_t i = 1; i < p.size(); i++) word += p[i] > p[i - 1] ? 'u' : 'd';
    return word;
}

void test_steps() {
    check_rule("steps=n", count_permutations(7, [](const vector<int> &) { return true; }));
    check_rule("steps=n;where=count(uud)=0", count_permutations(8, [](const vector<int> &p) { return blocks(steps(p), "uud") == 0; }));
    check_rule("steps=n;where=count(ud)=2", count_permutations(8, [](const vector<int> &p) { return blocks(steps(p), "ud") == 2; }));
    check_rule("steps=n;where=count(u)=count(dd);each=count(d)<=count(u)+1", count_permutations(8, [](const vector<int> &p) {
        const string word = steps(p);
        return blocks(word, "u") == blocks(word, "dd") &&
               each_beginning(word, [](const string &w) { return blocks(w, "d") <= blocks(w, "u") + 1; });
    }));
    // Eulerian numbers, far enough for many primes: by their recurrence
    vector<Mod> eulerian{1};
    for (ll n = 2; n <= 300; n++) {
        vector<Mod> next((size_t)n);
        for (ll k = 0; k < n; k++) next[k] = (k < n - 1 ? eulerian[k] * (k + 1) : Mod(0)) + (k ? eulerian[k - 1] * (n - k) : Mod(0));
        eulerian = next;
    }
    const Num value = word_sequence(0, 1, 1000, "steps=n;where=count(u)=3").compute(300, no_limits);
    CHECK_EQUAL((value % Num(P)).small(), eulerian[3].v);
}

void test_moves() {
    const auto within = [](const vector<int> &moves) {
        return [moves](const vector<int> &p) {
            for (size_t i = 0; i < p.size(); i++)
                if (!count(moves.begin(), moves.end(), p[i] - (int)i - 1)) return false;
            return true;
        };
    };
    check_rule("moves=-2..1;length=n", count_permutations(8, within({-2, -1, 0, 1})));
    check_rule("moves=-4,-2,0,1,3;length=n", count_permutations(9, within({-4, -2, 0, 1, 3})));
    check_rule("moves=-1,2;length=n", count_permutations(9, within({-1, 2})));
    check_rule("moves=0..3;length=n", count_permutations(7, within({0, 1, 2, 3})));
    check_rule("moves=-5..4;length=n", count_permutations(9, within({-5, -4, -3, -2, -1, 0, 1, 2, 3, 4})));
    // at most one place away: Fibonacci numbers
    Num a = 1, b = 1;
    for (int n = 2; n <= 1000; n++) {
        const Num next = a + b;
        a = b;
        b = next;
    }
    CHECK_EQUAL(word_sequence(0, 0, 1000, "moves=-1..1;length=n").compute(1000, no_limits).to_string(), b.to_string());
    // and it doesn't matter which way the moves go
    CHECK_EQUAL(word_sequence(0, 0, 1000, "moves=-6..3;length=n").compute(120, no_limits).to_string(),
                word_sequence(0, 0, 1000, "moves=-3..6;length=n").compute(120, no_limits).to_string());
}

void test_long_words() {
    // binary words without 11, and those with as many 0 as 1
    const NativeSequence without = word_sequence(0, 0, 5000, "letters=0..1;length=n;where=count(11)=0");
    const vector<Num> list = without.list(600, no_limits);
    for (size_t n = 2; n < list.size(); n++) CHECK_EQUAL(list[n].to_string(), (list[n - 1] + list[n - 2]).to_string());
    const Num middle = word_sequence(0, 0, 5000, "letters=0..1;length=2n;where=count(0)=count(1)").compute(300, no_limits);
    CHECK_EQUAL((middle % Num(P)).small(), choose(600, 300).v);
    // sizes at the edge of 64 bits, where it starts to use primes
    for (const char *rule : {"letters=0..1;length=n", "letters=0..7;length=n"}) {
        const vector<Num> powers = word_sequence(0, 0, 5000, rule).list(70, no_limits);
        for (size_t n = 1; n < powers.size(); n++) CHECK_EQUAL(powers[n].to_string(), (powers[n - 1] * powers[1]).to_string());
    }
    const vector<Num> factorials = word_sequence(0, 0, 5000, "steps=n").list(25, no_limits);
    for (size_t n = 1; n < factorials.size(); n++) CHECK_EQUAL(factorials[n].to_string(), (factorials[n - 1] * Num((ll)n)).to_string());
}

// Rows of the kind "word" for sequences from several parts of the family
void test_published_rows() {
    struct Row {
        string rule, terms;
    };
    for (const auto &[rule, terms] : vector<Row>{
             {"A164137,0,word,,500,,\"letters=0..1;length=n;where=count(000)=count(001)\"", "1 2 4 6 11 19 35 61 111 200 369 676 1256 2337 4392 8273 15686 29837"},
             {"A072856,0,word,,500,,\"moves=-4..4;length=n\"", "1 1 2 6 24 120 504 1902 6902 25231 95401 365116 1396948 5316192"},
             {"A177477,0,word,,300,,\"steps=n;where=count(udu)=0\"", "1 1 2 6 19 70 331 1863 11637 81110 635550 5495339 51590494 524043395"}}) {
        const NativeSequence sequence = read_table_row(rule);
        CHECK(!sequence.from_oeis);
        istringstream items(terms);
        ll n = sequence.offset;
        for (string item; items >> item; n++) CHECK_EQUAL(sequence.compute(n, no_limits).to_string(), item);
    }
}

void test_errors() {
    for (const string &rule : vector<string>
         {"", "letters=0..1", "length=n", "letters=0..1;length=", "letters=0..1;length=-n", "letters=0..1;length=n-5", "letters=1..0;length=n",
          "letters=0..12;length=n", "letters=0..1 in turn;length=n", "letters=0..1;length=n;length=n", "letters=0..1;length=n;when=count(0)=1",
          "letters=0..1;length=n;where=count(2)=1", "letters=0..1;length=n;where=count()=1", "letters=0..1;length=n;where=count(0)",
          "letters=0..1;length=n;where=count(0)=1 &", "letters=0..1;length=n;where=count(0=1", "letters=0..1;length=n;where=x=1",
          "letters=0..1;length=n;where=count(0)=1)", "steps=n;length=n", "steps=n;letters=0..1", "steps=n;where=count(0)=1", "moves=1..2;length=n",
          "moves=-1,x;length=n", "moves=-40..3;length=n", "moves=-20..20;length=n", "moves=-1..1;length=n;where=length=1"}) {
        bool refused = false;
        try {
            word_sequence(0, 1, 100, rule);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
    for (const string line : {"A164137,0,word,,,,letters=0..1;length=n", "A164137,0,word,,1 2,,letters=0..1;length=n",
                              "A164137,0,word,Unproven,9,,letters=0..1;length=n", "A164137,0,word,,9,1 2,letters=0..1;length=n",
                              "A164137,5,word,,3,,letters=0..1;length=n"}) {
        bool refused = false;
        try {
            read_table_row(line);
        }
        catch (const exception &) {
            refused = true;
        }
        CHECK(refused);
    }
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_words, test_beginnings_and_order, test_steps, test_moves, test_long_words, test_published_rows, test_errors};
    return run_part(tests, argc, argv);
}
