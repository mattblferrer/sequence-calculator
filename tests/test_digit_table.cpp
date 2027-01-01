// Direct-calculation tests for the table-driven digit functions of src/native/digit_table.cpp.

#include <algorithm>
#include <functional>
#include <set>
#include <stdexcept>

#include "check.hpp"
#include "engine/engine.hpp"
#include "native/native.hpp"
#include "num/big_math.hpp"

namespace {

Limits no_limits(nullptr, 0, 1000000);

NativeSequence make_row(const string &spec, ll offset = 0) {
    return read_table_row("A124714," + std::to_string(offset) + ",digit,," + spec + ",,");
}

void check_sequence(const NativeSequence &seq, const vector<Num> &expected) {
    const ll last = seq.offset + (ll)expected.size() - 1;
    if (seq.list) {
        const vector<Num> listed = seq.list(last, no_limits);
        CHECK_EQUAL(listed.size(), expected.size());
        for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
    }
    for (size_t i = 0; i < expected.size(); i++)
        CHECK_EQUAL(compute_native(seq, seq.offset + (ll)i, no_limits).to_string(), expected[i].to_string());
}

void test_circular() {
    // Brute-force count of circular base-b n-digit strings with |d_i - d_{i+1}| <= diff.
    for (auto [base, diff] : vector<pair<int, int>>{{3, 1}, {4, 1}, {4, 2}, {5, 1}}) {
        vector<Num> expected = {1, base};
        for (int n = 2; n <= 6; n++) {
            ll count = 0;
            ll total = 1;
            for (int i = 0; i < n; i++) total *= base;
            for (ll mask = 0; mask < total; mask++) {
                vector<int> d(n);
                ll v = mask;
                for (int i = 0; i < n; i++) {
                    d[i] = (int)(v % base);
                    v /= base;
                }
                bool ok = true;
                for (int i = 0; i < n; i++)
                    if (abs(d[i] - d[(i + 1) % n]) > diff) ok = false;
                if (ok) count++;
            }
            expected.push_back(count);
        }
        const NativeSequence seq = make_row("circular " + to_string(base) + " " + to_string(diff), 0);
        check_sequence(seq, expected);
    }
    // Larger n beyond brute force: base 2, diff 0 has only constant strings -> a(n) = 2 for n >= 1.
    const NativeSequence c20 = make_row("circular 2 0", 0);
    CHECK_EQUAL(compute_native(c20, 0, no_limits).to_string(), "1");
    CHECK_EQUAL(compute_native(c20, 100, no_limits).to_string(), "2");
}

void test_map() {
    // Sum of digits of 2^n (A001370).
    check_sequence(make_row("map exp 2 sum 10 1", 0), {1, 2, 4, 8, 7, 5, 10, 11, 13, 8, 7});
    // Sum of squares of digits of n (A003132).
    check_sequence(make_row("map n sum 10 2", 0), {0, 1, 4, 9, 16, 25, 36, 49, 64, 81, 1, 2});
    // Product of digits of n.
    check_sequence(make_row("map n prod 10", 0), {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 0, 1, 2});
    // Product of nonzero digits of n.
    check_sequence(make_row("map n prod_nz 10", 1), {1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 1, 2});
    // Binary representation of squares.
    check_sequence(make_row("map pow 2 repr 2", 0), {0, 1, 100, 1001, 10000, 11001});
    // Number of 1s in binary expansion of Fibonacci(n).
    check_sequence(make_row("map fib count 2 1", 0), {0, 1, 1, 1, 2, 2, 1, 3, 3, 2});
    // Number of digits in base 3 of n-th prime.
    check_sequence(make_row("map prime len 3", 1), {1, 2, 2, 2, 3, 3, 3, 3, 3, 4});
    // Distinct digits, runs, druns, first, last, last_nz, max, min, droot.
    CHECK_EQUAL(compute_native(make_row("map n distinct 10", 0), 112233, no_limits).to_string(), "3");
    CHECK_EQUAL(compute_native(make_row("map n runs 2", 0), 0b1101100, no_limits).to_string(), "4");
    CHECK_EQUAL(compute_native(make_row("map n druns 2", 0), 0b1101100, no_limits).to_string(), "3");
    CHECK_EQUAL(compute_native(make_row("map fact first 10", 0), 6, no_limits).to_string(), "7");
    CHECK_EQUAL(compute_native(make_row("map prime last 10", 1), 5, no_limits).to_string(), "1");
    CHECK_EQUAL(compute_native(make_row("map fact last_nz 10", 0), 5, no_limits).to_string(), "2");
    CHECK_EQUAL(compute_native(make_row("map n max 10", 0), 4921, no_limits).to_string(), "9");
    CHECK_EQUAL(compute_native(make_row("map n min 10", 0), 4921, no_limits).to_string(), "1");
    CHECK_EQUAL(compute_native(make_row("map n droot 10", 0), 987, no_limits).to_string(), "6");
    // Reverse, sort_asc, sort_desc, swap, replace, omit, omit_mask, from_base.
    CHECK_EQUAL(compute_native(make_row("map n rev 10", 0), 12340, no_limits).to_string(), "4321");
    CHECK_EQUAL(compute_native(make_row("map n sort_asc 10", 0), 3012, no_limits).to_string(), "123");
    CHECK_EQUAL(compute_native(make_row("map n sort_desc 10", 0), 3012, no_limits).to_string(), "3210");
    CHECK_EQUAL(compute_native(make_row("map n swap 10 1 2", 0), 1231, no_limits).to_string(), "2132");
    CHECK_EQUAL(compute_native(make_row("map n replace 10 1 9", 0), 1231, no_limits).to_string(), "9239");
    CHECK_EQUAL(compute_native(make_row("map n omit 10 1", 0), 1231, no_limits).to_string(), "23");
    CHECK_EQUAL(compute_native(make_row("map n omit_mask 10 682", 0), 123456, no_limits).to_string(), "246");
    CHECK_EQUAL(compute_native(make_row("map n from_base 16", 0), 123, no_limits).to_string(), "291");
    // Source seq: sum of decimal digits of A000045 (Fibonacci).
    check_sequence(make_row("map seq 45 0 sum 10 1", 0), {0, 1, 1, 2, 3, 5, 8, 4, 3, 7});
}

// The digits by dividing again and again, the most significant first
vector<ll> plain_digits(BigInt x, ll base) {
    vector<ll> d;
    do {
        d.insert(d.begin(), x.mod_small(base));
        x /= base;
    } while (!x.is_zero());
    return d;
}

Num plain_number(const vector<ll> &digits, ll base) {
    BigInt x = 0;
    for (ll digit : digits) x = x * BigInt(base) + BigInt(digit);
    return Num(x);
}

// Every operation, on numbers on both sides of 64 bits and on long ones, compared with its definition
void test_operations() {
    vector<BigInt> numbers;
    for (ll x = 0; x < 130; x++) numbers.push_back(x);
    for (ll x : {1000000007LL, 999999999999999999LL, 1000000000000000000LL, LLONG_MAX - 1, LLONG_MAX}) numbers.push_back(x);
    for (int k : {62, 63, 64, 65, 200, 1000, 3000})
        for (ll add : {-1, 0, 1}) numbers.push_back(big_pow(2, k, no_limits) + BigInt(add));
    for (int k : {19, 27, 28, 90}) numbers.push_back(big_pow(10, k, no_limits) * BigInt(7));
    numbers.push_back(BigInt("100200300400500600700800900000000000012"));

    for (ll base : {2LL, 3LL, 7LL, 10LL, 16LL, 1000LL}) {
        const string b = " " + to_string(base);
        auto check = [&](const string &op, const function<Num(vector<ll>)> &direct) {
            const string source = "map n " + op;
            const NativeSequence sequence = make_row(source);  // its "compute" also takes longer n than the engine would
            for (const BigInt &x : numbers) {
                if (x.is_zero()) continue;
                const string found = sequence.compute(Num(x), no_limits).to_string(), right = direct(plain_digits(x, base)).to_string();
                if (found != right) cerr << op << " of " << x.to_string() << "\n";
                CHECK_EQUAL(found, right);
            }
        };
        auto number = [&](const vector<ll> &d) { return plain_number(d, base); };
        for (ll v : {0LL, 1LL, base - 1}) {
            const string with = b + " " + to_string(v);
            check("count" + with, [&](vector<ll> d) { return Num((ll)count(d.begin(), d.end(), v)); });
            check("omit" + with, [&](vector<ll> d) { erase(d, v); return number(d); });
            check("replace" + with + " 1", [&](vector<ll> d) { replace(d.begin(), d.end(), v, 1LL); return number(d); });
            check("swap" + with + " 1", [&](vector<ll> d) { for (ll &x : d) x = x == v ? 1 : x == 1 ? v : x; return number(d); });
        }
        for (int power : {0, 1, 2, 9, 10, 25})
            check("sum" + b + " " + to_string(power), [&](vector<ll> d) {
                BigInt sum = 0;
                for (ll x : d) sum += big_pow(x, power, no_limits);
                return Num(sum);
            });
        auto product = [](const vector<ll> &d, bool skip_zeros) {
            BigInt all = 1;
            for (ll x : d) if (x || !skip_zeros) all = all * BigInt(x);
            return Num(all);
        };
        check("prod" + b, [&](vector<ll> d) { return product(d, false); });
        check("prod_nz" + b, [&](vector<ll> d) { return product(d, true); });
        check("omit_mask" + b + " 5", [&](vector<ll> d) { erase_if(d, [](ll x) { return x == 0 || x == 2; }); return number(d); });
        check("len" + b, [](vector<ll> d) { return Num((ll)d.size()); });
        check("first" + b, [](vector<ll> d) { return Num(d[0]); });
        check("last" + b, [](vector<ll> d) { return Num(d.back()); });
        check("last_nz" + b, [](vector<ll> d) { while (d.back() == 0) d.pop_back(); return Num(d.back()); });
        check("max" + b, [](vector<ll> d) { return Num(*max_element(d.begin(), d.end())); });
        check("min" + b, [](vector<ll> d) { return Num(*min_element(d.begin(), d.end())); });
        check("distinct" + b, [](vector<ll> d) { return Num((ll)set<ll>(d.begin(), d.end()).size()); });
        auto runs = [](const vector<ll> &d) {
            vector<pair<ll, ll>> all;
            for (ll x : d) {
                if (all.empty() || all.back().first != x) all.push_back({x, 0});
                all.back().second++;
            }
            return all;
        };
        check("runs" + b, [&](vector<ll> d) { return Num((ll)runs(d).size()); });
        check("druns" + b, [&](vector<ll> d) { auto all = runs(d); return Num((ll)set(all.begin(), all.end()).size()); });
        check("rev" + b, [&](vector<ll> d) { reverse(d.begin(), d.end()); return number(d); });
        check("sort_asc" + b, [&](vector<ll> d) { sort(d.begin(), d.end()); return number(d); });
        check("sort_desc" + b, [&](vector<ll> d) { sort(d.rbegin(), d.rend()); return number(d); });
        check("from_base" + b, [&](vector<ll> d) { return number(plain_digits(plain_number(d, base).to_big(), 10)); });
        if (base <= 10) check("repr" + b, [](vector<ll> d) { return plain_number(d, 10); });
    }
}

// The last digit of n! that isn't 0, from n! itself
void test_last_digit_of_factorials() {
    for (ll base : {2, 3, 4, 6, 7, 8, 10, 12, 15, 60, 64, 360, 997, 1000}) {
        vector<Num> expected;
        BigInt factorial = 1;
        for (ll n = 0; n <= 150; n++) {
            if (n > 0) factorial = factorial * BigInt(n);
            BigInt rest = factorial;
            while (rest.mod_small(base) == 0) rest /= base;
            expected.push_back(rest.mod_small(base));
        }
        check_sequence(make_row("map fact last_nz " + to_string(base)), expected);
    }
}

// Long numbers in other bases and back, in blocks of digits
void test_bases() {
    for (ll base : {2LL, 3LL, 10LL, 31623LL, 999999999LL, 1000000001LL, 4294967296LL})
        for (int digits : {1, 9, 18, 19, 271, 300, 3000}) {
            const BigInt x = big_pow(10, digits, no_limits) - BigInt(7 * digits);
            vector<ll> found = to_base(x, base, no_limits);
            CHECK(all_of(found.begin(), found.end(), [&](ll d) { return d >= 0 && d < base; }));
            CHECK(from_base(found, base, no_limits) == x);
            found.push_back(0);
            CHECK(from_base(found, base, no_limits) == x);
            while (!found.empty() && found.back() == 0) found.pop_back();
            if (digits <= 300) CHECK(vector<ll>(found.rbegin(), found.rend()) == plain_digits(x, base));
        }
    CHECK(from_base({}, 7, no_limits).is_zero());
    CHECK(from_base({0, 0}, 7, no_limits).is_zero());
}

void test_iter() {
    // Reverse and Add! starting with 196 (A006960).
    check_sequence(make_row("iter 196 rev_add 10 0", 0), {196, 887, 1675, 7436, 13783, 52514});
    // RATS starting with 1 (A004000).
    check_sequence(make_row("iter 1 rats 10 0", 1), {1, 2, 4, 8, 16, 77, 145, 668, 1345, 6677});
    // Sort then Add starting with 3 (A033893).
    check_sequence(make_row("iter 3 sort_add 10 0", 1), {3, 6, 12, 24, 48, 96, 165, 321, 444, 888});
    // rev_add with k > 0: R(a(n-1)) + 1.
    check_sequence(make_row("iter 1 rev_add 10 1", 1), {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 2});
    // add_rev: R(a(n-1) + 1).
    check_sequence(make_row("iter 1 add_rev 10 1", 1), {1, 2, 3, 4, 5, 6, 7, 8, 9, 1});
    // inc_digits: increase each digit by 1 starting from 1.
    check_sequence(make_row("iter 1 inc_digits 10 1", 0), {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 21});
}

void test_pal() {
    // Compare O(log n) palindrome generator against brute-force scan in bases 2, 3, 10.
    auto is_pal = [](ll x, ll base) {
        vector<ll> d;
        if (x == 0) return true;
        while (x > 0) {
            d.push_back(x % base);
            x /= base;
        }
        for (size_t i = 0; i < d.size() / 2; i++)
            if (d[i] != d[d.size() - 1 - i]) return false;
        return true;
    };
    for (ll base : {2LL, 3LL, 10LL}) {
        vector<Num> expected;
        for (ll x = 0; expected.size() < 40; x++)
            if (is_pal(x, base)) expected.push_back(x);
        check_sequence(make_row("pal " + to_string(base) + " 0 0 1", 1), expected);
    }
    // Base-10 palindromes starting with 3.
    vector<Num> p3;
    for (ll x = 1; p3.size() < 30; x++) {
        string s = to_string(x);
        if (s[0] == '3' && equal(s.begin(), s.end(), s.rbegin())) p3.push_back(x);
    }
    check_sequence(make_row("pal 10 3 0 1", 1), p3);
    // Large n direct check: 1000000-th positive decimal palindrome.
    const NativeSequence big_pal = make_row("pal 10 -1 0 1", 1);
    const string s = compute_native(big_pal, 1000000, no_limits).to_string();
    CHECK(equal(s.begin(), s.end(), s.rbegin()));
}

void test_pow_first() {
    // Powers of 2 with initial digit 2 (A067480): 2^1=2, 2^8=256, 2^11=2048, 2^18=262144, ...
    vector<Num> expected;
    for (ll k = 0; expected.size() < 15; k++) {
        BigInt p = big_pow(2, k, no_limits);
        if (p.to_string()[0] == '2') expected.push_back(Num(p));
    }
    check_sequence(make_row("pow_first 2 2 0", 1), expected);
}

void test_concat() {
    check_sequence(make_row("concat 1_to_n 10 10", 1), {1, 12, 123, 1234, 12345});
    check_sequence(make_row("concat n_to_1 10 10", 1), {1, 21, 321, 4321, 54321});
    check_sequence(make_row("concat 1_to_n_to_1 10 10", 1), {1, 121, 12321, 1234321});
    check_sequence(make_row("concat n_nk 10 10 1", 0), {1, 12, 23, 34, 45, 56, 67, 78, 89, 910, 1011});
    // Binary 1..n read in base 2 (A047778): 1, 110=6, 11011=27, 11011100=220.
    check_sequence(make_row("concat 1_to_n 2 2", 1), {1, 6, 27, 220});
}

void test_filter() {
    // Direct O(log n) only_mask with 0 allowed: digits {0, 1, 2} in base 10.
    vector<Num> d012;
    for (ll x = 0; d012.size() < 30; x++) {
        string s = to_string(x);
        if (all_of(s.begin(), s.end(), [](char c) { return c == '0' || c == '1' || c == '2'; })) d012.push_back(x);
    }
    check_sequence(make_row("filter n only_mask 10 7", 1), d012);

    // Direct O(log n) only_mask without 0: odd digits {1, 3, 5, 7, 9} (mask = 682).
    vector<Num> odd_d;
    for (ll x = 1; odd_d.size() < 30; x++) {
        string s = to_string(x);
        if (all_of(s.begin(), s.end(), [](char c) { return (c - '0') % 2 == 1; })) odd_d.push_back(x);
    }
    check_sequence(make_row("filter n only_mask 10 682", 1), odd_d);
    // Large n direct check for only_mask.
    const string big = compute_native(make_row("filter n only_mask 10 682", 1), 1000000, no_limits).to_string();
    CHECK(all_of(big.begin(), big.end(), [](char c) { return (c - '0') % 2 == 1; }));

    // Multiples of 3 with all odd digits (A061810).
    check_sequence(make_row("filter lin 3 0 only_mask 10 682", 1), {3, 9, 15, 33, 39, 51, 57, 75, 93, 99});
    // Positive integers without digit 0.
    check_sequence(make_row("filter pos no_digit 10 0", 1), {1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12});
    // Numbers with even number of binary runs.
    check_sequence(make_row("filter n runs_mod 2 2 0", 1), {2, 4, 6, 8, 10, 12, 14, 16, 18, 20});
}

void test_comp() {
    // A000040(A000045(n)) = prime(Fibonacci(n)) for n >= 1.
    check_sequence(make_row("comp 40 45", 1), {2, 2, 3, 5, 11, 19, 41, 73, 139});
}

void test_frac_base_and_digitwise() {
    // n written in fractional base 3/2 (A024629): 0, 1, 2, 20, 21, 22, 210, 211, 212, 2100.
    check_sequence(make_row("frac_base 3 2 repr", 0), {0, 1, 2, 20, 21, 22, 210, 211, 212, 2100});
    // Sum of digits of n in fractional base 3/2: 0, 1, 2, 2, 3, 4, 3, 4, 5, 3.
    check_sequence(make_row("frac_base 3 2 sum", 0), {0, 1, 2, 2, 3, 4, 3, 4, 5, 3});
    // Tersum n + 1 (base-3 digitwise addition without carry): 1, 2, 0, 4, 5, 3, 7, 8, 6.
    check_sequence(make_row("digitwise add 3 1", 0), {1, 2, 0, 4, 5, 3, 7, 8, 6});
    // Nim-sum n + 5 (base-2 XOR): 5, 4, 7, 6, 1, 0, 3, 2.
    check_sequence(make_row("digitwise add 2 5", 0), {5, 4, 7, 6, 1, 0, 3, 2});
}

void test_errors() {
    for (const char *bad : {"", "unknown 1 2", "map n unknown 10", "circular 1 0", "pal 10 0 0 0", "pow_first 1 2 0", "frac_base 2 3 repr"}) {
        bool threw = false;
        try {
            make_row(bad);
        }
        catch (const exception &) {
            threw = true;
        }
        CHECK(threw);
    }
    bool threw_eval = false;
    try {
        compute_native(make_row("filter sq only_mask 10 82", 1), 100, no_limits);
    }
    catch (const EvalError &e) {
        threw_eval = (e.kind == Failure::TooLarge);
    }
    CHECK(threw_eval);
}

}  // namespace

int main() {
    test_circular();
    test_map();
    test_operations();
    test_last_digit_of_factorials();
    test_bases();
    test_iter();
    test_pal();
    test_pow_first();
    test_concat();
    test_filter();
    test_comp();
    test_frac_base_and_digitwise();
    test_errors();
    return test_result();
}
