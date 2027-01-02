// Tests for the expressions with lists of src/native/digit_lists.cpp: each function against values worked out by hand, and whole
// sequences against direct calculations on strings of digits.

#include <algorithm>
#include <functional>
#include <set>
#include <stdexcept>

#include "check.hpp"
#include "engine/engine.hpp"
#include "native/native.hpp"

namespace {

Limits no_limits(nullptr, 0, 1000000);

NativeSequence make_row(const string &expression, ll offset = 0, const string &first_terms = "") {
    return read_table_row("A102677," + to_string(offset) + ",list,,1000000000000000000," + first_terms + ",\"" + expression + "\"");
}

// a(offset), a(offset + 1), ... with spaces between them, as a list and one by one
void check_terms(const string &expression, const string &expected, ll offset = 0, const string &first_terms = "") {
    const NativeSequence sequence = make_row(expression, offset, first_terms);
    const ll size = count(expected.begin(), expected.end(), ' ') + 1;
    string listed, computed;
    for (const Num &term : sequence.list(offset + size - 1, no_limits)) listed += (listed.empty() ? "" : " ") + term.to_string();
    report_equal(listed, expected, expression, __FILE__, __LINE__);
    for (ll n = offset; n < offset + size; n++) {
        computed += (computed.empty() ? "" : " ") + compute_native(sequence, n, no_limits).to_string();
    }
    report_equal(computed, expected, expression + " one by one", __FILE__, __LINE__);
}

// The value of an expression without n
void check_value(const string &expression, const string &expected) try {
    const bool is_list = expected.find(' ') != string::npos;
    report_equal(compute_native(make_row("0*n+" + (is_list ? "sum(" + expression + ")" : expression)), 5, no_limits).to_string(),
                 is_list ? to_string([&] {
                     ll sum = 0;
                     for (size_t at = 0; at != string::npos; at = expected.find(' ', at + 1)) sum += stoll(expected.substr(at));
                     return sum;
                 }()) : expected, expression, __FILE__, __LINE__);
    if (is_list) check_terms(expression, expected);
} catch (const exception &error) {
    report(false, expression + ": " + error.what(), __FILE__, __LINE__);
}

string in_base(ll n, int base) {  // the digits as characters, from the first one on
    string digits;
    for (; n > 0; n /= base) digits += char(n % base);
    reverse(digits.begin(), digits.end());
    return digits.empty() ? string(1, '\0') : digits;
}

void check_counts(const string &expression, int last, const function<ll(ll)> &direct) {
    const NativeSequence sequence = make_row(expression);
    const vector<Num> listed = sequence.list(last, no_limits);
    CHECK_EQUAL(listed.size(), (size_t)last + 1);
    for (ll n = 0; n < (ll)listed.size(); n++) {
        if (listed[n].to_string() != to_string(direct(n))) {
            report_equal(listed[n].to_string(), to_string(direct(n)), expression + " at " + to_string(n), __FILE__, __LINE__);
            return;
        }
    }
}

void check_numbers(const string &expression, ll start, int last, const function<bool(ll)> &direct) {
    string expected;
    int found = 0;
    for (ll k = start; k <= last; k++) {
        if (direct(k)) expected += (found++ ? " " : "") + to_string(k);
    }
    CHECK(found > 5);
    check_terms(expression, expected);
}

void test_arithmetic() {
    check_value("2+3*4-5", "9");
    check_value("2^3^2", "512");
    check_value("-7%3", "-1");      // the minus is in front of 7%3
    check_value("(-7)%3", "2");
    check_value("quo(-7,3)", "-3");
    check_value("12/4", "3");
    check_value("5!", "120");
    check_value("(3<4)+(4<=4)+(5>6)+(5>=6)+(2=2)+(2<>2)", "3");
    check_value("if(and(1,0),5,if(or(1,0),6,7))", "6");
    check_value("not(0)", "1");
    check_value("log(10,999)+10*log(10,1000)", "32");
    check_value("abs(-4)+sign(-4)", "3");
    check_value("sqrt(49)+isqrt(50)+issquare(49)-issquare(50)", "15");
    check_value("isprime(97)+isprime(91)", "1");
    check_value("gcd(12,18)+lcm(4,6)", "18");
    check_value("xor(6,3)+10*bitor(6,3)+100*bitand(6,3)", "275");
    check_value("binomial(7,3)", "35");
    check_value("powmod(3,100,7)", "4");
    check_value("valuation(48,2)", "4");
}

void test_digits() {
    check_value("digits(1205,10)", "1 2 0 5");
    check_value("len(digits(0,10))+10*len(bits(0,10))", "1");
    check_value("fixeddigits(5,2,5)", "0 0 1 0 1");
    check_value("negadigits(6,2)", "1 1 0 1 0");           // 16 - 8 - 2
    check_value("balanced(5,3)", "1 -1 -1");               // 9 - 3 - 1
    check_value("zeckendorf(11)", "1 0 1 0 0");            // 8 + 3
    check_value("mixeddigits(463,k->k+1)", "3 4 1 0 1");   // 3*5! + 4*4! + 1*3! + 0*2! + 1
    check_value("value([1,2,-3],10)", "117");
    check_value("value([],10)", "0");
}

void test_lists() {
    check_value("range(2,5)", "2 3 4 5");
    check_value("take(from(3,4),4)", "3 7 11 15");
    check_value("map((x,y)->x*y,[1,2,3],[4,5,6])", "4 10 18");
    check_value("[5,1,4]-[1,1,1]", "4 0 3");
    check_value("take([1,2,3,4],-2)", "3 4");
    check_value("drop([1,2,3,4],-1)", "1 2 3");
    check_value("join([1,2],[3],[4,5])", "1 2 3 4 5");
    check_value("flat([[1,2],[],[3]])", "1 2 3");
    check_value("diff([1,4,2])", "3 -2");
    check_value("totals([1,4,2])", "1 5 7");
    check_value("distinct([3,1,3,2,1])", "3 1 2");
    check_value("unique([3,1,3,2,1])", "1 2 3");
    check_value("sort([3,1,3,2,1])", "1 1 2 3 3");
    check_value("take(iterate(x->2*x,3),4)", "3 6 12 24");
    check_value("nest(x->x^2,2,3)", "256");
    check_value("while(x->x<100,x->3*x,1)", "243");
    check_value("fold((x,y)->10*x+y,0,[4,2,7])", "427");
    check_value("folds((x,y)->x+y,0,[4,2,7])", "0 4 6 13");
    check_value("least(k->k^2>50,0)", "8");
    check_value("at([5,6,7],1)+10*at([5,6,7],-1)", "75");
    check_value("first([5,6,7])+10*last([5,6,7])", "75");
    check_value("count(x->x>1,[1,2,3])+10*count(1,[1,2,1])", "22");
    check_value("all(x->x>1,[2,3])+2*any(x->x>4,[2,3])+4*has([2,3],3)", "5");
    check_value("places(7,[7,1,7])", "1 3");
    check_value("reverse([1,2,3])", "3 2 1");
    check_value("flat(runs([1,1,0]))", "1 1 0");
    check_value("len(runs([1,1,0]))", "2");
    check_value("runlengths([1,1,0,1])", "2 1 1");
    check_value("count([1,2],tally([1,0,1]))+2*count([0,1],tally([1,0,1]))", "3");
    check_value("map(x->value(x,10),parts([1,2,3,4,5],2,2))", "12 34");
    check_value("map(x->value(x,10),sort(blocks([1,2,3])))", "1 2 3 12 23 123");
    check_value("matches([1,1,1],[1,1])+10*apart([1,1,1],[1,1])", "12");
    check_value("without([3,1,2,3],[1])", "2 3");
    check_value("common([3,1,2,3],[3,1,5])", "1 3");
    check_value("rotate([1,2,3,4],1)", "2 3 4 1");
    check_value("map(x->value(x,10),transpose([[1,2],[3,4]]))", "13 24");
    check_value("sort(map(x->value(x,10),permutations([1,2,2])))", "122 212 221");
    check_value("len(subsets([1,2,3]))", "8");
    check_value("len(tuples([0,1],3))", "8");
    check_value("repeat(4,3)", "4 4 4");
    check_value("put([1,2,3],2,9)", "1 9 3");
    check_value("divisors(12)", "1 2 3 4 6 12");
    check_value("flat(factors(12))", "2 2 3 1");
    check_value("[1,2]=[1,2]", "1");
    check_value("max(3,5)+min([4,2])", "7");
}

void test_sequences() {
    check_terms("let(x,digits(n,10),sum(x)+len(x))", "6 7 8", 5);
    check_terms("a(n-1)+a(n-2)", "2 1 3 4 7 11 18", 0, "2 1");
    check_terms("a(n-1)+sum(digits(a(n-1),10))", "1 2 4 8 16 23 28 38 49", 1, "1");

    for (int base : {2, 3, 7, 10}) {
        const string digits = "digits(n," + to_string(base) + ")", of_k = "digits(k," + to_string(base) + ")";
        check_counts("count(x->x>=1," + digits + ")", 3000, [&](ll n) {
            const string s = in_base(n, base);
            return (ll)count_if(s.begin(), s.end(), [](char c) { return c >= 1; });
        });
        check_counts("sum(map(x->abs(x),diff(" + digits + ")))", 3000, [&](ll n) {
            const string s = in_base(n, base);
            ll sum = 0;
            for (size_t i = 1; i < s.size(); i++) sum += abs(s[i] - s[i - 1]);
            return sum;
        });
        check_counts("max(map(x->len(x),filter(x->x=reverse(x),blocks(" + digits + "))))", 400, [&](ll n) {
            const string s = in_base(n, base);
            size_t longest = 0;
            for (size_t i = 0; i < s.size(); i++) {
                for (size_t size = 1; i + size <= s.size(); size++) {
                    const string part = s.substr(i, size);
                    if (equal(part.begin(), part.end(), part.rbegin())) longest = max(longest, size);
                }
            }
            return (ll)longest;
        });
        check_numbers("filter(k->len(unique(" + of_k + "))=2,from(0))", 0, 1500, [&](ll k) {
            const string s = in_base(k, base);
            return set<char>(s.begin(), s.end()).size() == 2;
        });
        check_numbers("filter(k->let(x,runlengths(" + of_k + "),x=reverse(x)),from(1))", 1, 400, [&](ll k) {
            const string s = in_base(k, base);
            vector<int> lengths;
            for (size_t i = 0; i < s.size(); i++) {
                if (i == 0 || s[i] != s[i - 1]) lengths.push_back(0);
                lengths.back()++;
            }
            return equal(lengths.begin(), lengths.end(), lengths.rbegin());
        });
    }
}

void test_limits() {
    // Something without an end is stopped by the limit for the work
    for (const string expression : {"least(k->k<0,n)", "while(x->x>0,x->x+1,1+n)", "filter(k->k<0,from(0))"}) {
        bool stopped = false;
        try {
            Limits limits;
            const WorkLimit most(limits, 100000);
            compute_native(make_row(expression), 3, limits);
        } catch (const OutOfWork &) {
            stopped = true;
        }
        report(stopped, expression + " is stopped", __FILE__, __LINE__);
    }
    // and lists that would take too much memory
    bool too_large = false;
    try {
        compute_native(make_row("len(tuples([0,1,2],n))"), 18, no_limits);
    } catch (const EvalError &error) {
        too_large = error.kind == Failure::TooLarge;
    }
    CHECK(too_large);
    // or that would be too deep, or never end
    for (const string expression : {"len(nest(x->[x],n,100000))", "value(flat(map(x->map(y->x,range(1,10^9)),[1,n])),2)", "sum(map(x->from(x),[1,n]))"}) {
        bool failed = false;
        try {
            compute_native(make_row(expression), 3, no_limits);
        } catch (const EvalError &) {
            failed = true;
        }
        report(failed, expression + " fails", __FILE__, __LINE__);
    }
    // What can't be read, or has no value
    for (const string expression : {"count(n", "nothing(n)", "x+n", "n+", "sum(n,", "[n"}) {
        bool refused = false;
        try {
            make_row(expression);
        } catch (const exception &) {
            refused = true;
        }
        report(refused, expression + " is refused", __FILE__, __LINE__);
    }
    CHECK_EQUAL(compute_native(make_row("count(1,digits(10^n-1,2))"), 30, no_limits).to_string(), string("66"));
}

void test_padic() {
    auto check_root = [](ll b, ll k, ll p, ll q, ll d0, int count) {
        const string expr = "padicroot(" + to_string(b) + "," + to_string(k) + "," + to_string(p) + "," + to_string(q) + "," + to_string(d0) + ")";
        const vector<Num> digits = make_row(expr, 0).list(count - 1, no_limits);
        CHECK_EQUAL((int)digits.size(), count);
        BigInt x(0), w(1);
        for (int i = 0; i < count; i++) {
            const ll d = digits[i].small();
            CHECK(d >= 0 && d < b);
            x += BigInt(d) * w;
            w *= BigInt(b);
        }
        BigInt xk(1);
        for (ll i = 0; i < k; i++) xk = (xk * x) % w;
        BigInt rem = (BigInt(q) * xk - BigInt(p)) % w;
        report(rem.is_zero(), expr + " satisfies q*x^k == p (mod b^N)", __FILE__, __LINE__);
    };
    auto check_power = [](ll b, ll k, ll d0, int count) {
        const string expr = "padicpower(" + to_string(b) + "," + to_string(k) + "," + to_string(d0) + ")";
        const vector<Num> digits = make_row(expr, 0).list(count - 1, no_limits);
        CHECK_EQUAL((int)digits.size(), count);
        BigInt x(0), w(1);
        for (int i = 0; i < count; i++) {
            const ll d = digits[i].small();
            CHECK(d >= 0 && d < b);
            x += BigInt(d) * w;
            w *= BigInt(b);
        }
        BigInt xk(1);
        for (ll i = 0; i < k; i++) xk = (xk * x) % w;
        BigInt rem = (xk - x) % w;
        report(rem.is_zero(), expr + " satisfies x^k == x (mod b^N)", __FILE__, __LINE__);
    };

    check_root(4, 3, 3, 1, 3, 100);
    check_root(10, 3, 11, 3, 3, 100);
    check_root(10, 3, -31, 9, 1, 100);
    check_root(5, 2, -1, 1, 2, 100);
    check_root(2, 2, -7, 1, 1, 100);
    check_root(2, 2, -7, 1, 3, 100);
    check_power(6, 2, 3, 100);
    check_power(10, 5, 7, 100);
    check_terms("lex(s->not(has(digits(at(s,4)*at(s,1),10),1)),1,[])", "2 1 3 5 4", 1);
}

}  // namespace

int main() {
    test_arithmetic();
    test_digits();
    test_lists();
    test_sequences();
    test_limits();
    test_padic();
    return test_result();
}
