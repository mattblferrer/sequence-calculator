// The sequences of PT-1 against direct calculations from their definitions: partitions and compositions counted one by
// one or with a plain table, exactly up to a few hundred and modulo a prime further than their b-files go. The engine
// works with power series modulo many primes, or with linear recurrences. The comparison with the published terms is in
// tools/check_native.cpp.
//
// usage: test_partitions [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <cmath>
#include <functional>

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {
bool is_prime(ll n) {
    if (n < 2) return false;
    for (ll d = 2; d * d <= n; d++)
        if (n % d == 0) return false;
    return true;
}

// ---- the engine, with rules that aren't rows of PT-1 ----

vector<Num> first_terms(const NativeSequence &sequence, ll last) {
    if (sequence.list) return sequence.list(last, no_limits);
    vector<Num> terms;
    for (ll n = sequence.offset; n <= last; n++) terms.push_back(sequence.compute(n, no_limits));
    return terms;
}

// The partitions or compositions of n, one by one: parts[i] with its kind, each kind at most "each" times (0 for any),
// with the number of parts in "counts" (empty for any)
ll count_directly(ll n, const vector<ll> &parts, ll each, const vector<ll> &counts, bool composition) {
    ll found = 0;
    vector<ll> used(parts.size());
    function<void(ll, size_t, ll)> choose = [&](ll left, size_t from, ll number) {
        if (left == 0 && (counts.empty() || find(counts.begin(), counts.end(), number) != counts.end())) {
            if (!composition) found++;
            else {  // as many orders as the multinomial coefficient
                ll orders = 1, placed = 0;
                for (size_t i = 0; i < parts.size(); i++)
                    for (ll j = 1; j <= used[i]; j++) orders = orders * ++placed / j;
                found += orders;
            }
        }
        for (size_t i = from; i < parts.size(); i++)
            if (parts[i] <= left && (!each || used[i] < each)) {
                used[i]++;
                choose(left - parts[i], i, number + 1);
                used[i]--;
            }
    };
    choose(n, 0, 0);
    return found;
}

void check_rule(const string &rule, const vector<ll> &parts, ll each, const vector<ll> &counts, bool composition) {
    const NativeSequence sequence = partition_sequence(0, 0, 1000, rule);
    const vector<Num> terms = first_terms(sequence, 30);
    for (ll n = 0; n <= 30; n++)
        CHECK_EQUAL(rule + ": " + terms[n].to_string(),
                    rule + ": " + std::to_string(count_directly(n, parts, each, counts, composition)));
}

vector<ll> parts_up_to(ll last, const function<int(ll k)> &kinds) {
    vector<ll> parts;
    for (ll k = 1; k <= last; k++)
        for (int i = 0; i < kinds(k); i++) parts.push_back(k);
    return parts;
}

void test_rules() {
    const vector<ll> all = parts_up_to(30, [](ll) { return 1; });
    check_rule("parts=all", all, 0, {}, false);
    check_rule("each=1", all, 1, {}, false);
    check_rule("each=2;kinds=1,2", parts_up_to(30, [](ll k) { return k == 1 ? 1 : 2; }), 2, {}, false);
    check_rule("count=3;each=1", all, 1, {3}, false);
    check_rule("count<=4;parts=1,2 mod 5", parts_up_to(30, [](ll k) { return k % 5 == 1 || k % 5 == 2; }), 0,
               {0, 1, 2, 3, 4}, false);
    check_rule("parts=2^k;each=3", parts_up_to(30, [](ll k) { return (k & (k - 1)) == 0; }), 3, {}, false);
    check_rule("parts=k^3", parts_up_to(30, [](ll k) { return k == 1 || k == 8 || k == 27; }), 0, {}, false);
    check_rule("parts=1,3,3,7", {1, 3, 3, 7}, 0, {}, false);
    check_rule("parts=1,3,3,7;each=2", {1, 3, 3, 7}, 2, {}, false);
    check_rule("parts=1,3,3,7;count=4", {1, 3, 3, 7}, 0, {4}, false);
    check_rule("order=composition", all, 0, {}, true);
    check_rule("order=composition;parts=1,2", {1, 2}, 0, {}, true);
    check_rule("order=composition;count<=3;kinds=2,1", parts_up_to(30, [](ll k) { return k == 1 ? 2 : 1; }), 0,
               {0, 1, 2, 3}, true);
    check_rule("order=composition;parts=primes;count=2", parts_up_to(30, [](ll k) { return is_prime(k); }), 0, {2},
               true);
    // a list of parts is a linear recurrence, also for n far away: compositions of 1 and 2 are Fibonacci numbers
    const NativeSequence fibonacci = partition_sequence(0, 0, 0, "order=composition;parts=1,2");
    CHECK(!fibonacci.largest);
    CHECK_EQUAL(fibonacci.compute(Num(299), no_limits).to_string(), term(45, 300).to_string());
}

void test_errors() {
    for (const string rule :
         {"parts", "parts=0,1", "parts=1,2;kinds=2", "kinds=2;gcd=1", "parts=primes;gcd=1", "each=1;gcd=1", "gcd=2",
          "count<=0", "each=1;order=composition", "order=sideways", "each<=2", "size=3", "parts=k^0", "parts=1^k",
          "parts=3 mod 3", "parts=1 mod 0", "parts=squares", "count=x", "kinds=-1"}) {
        bool refused = false;
        try {
            const NativeSequence sequence = partition_sequence(0, 0, 100, rule);
            first_terms(sequence, 10);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
}

// The kind "partition" in web/data/tables: the largest n in the coefficients, and the rule in the formula
void test_table_rows() {
    const NativeSequence change = read_table_row("A001300,0,partition,,1000000,,\"parts=1,5,10,25,50\"");
    CHECK_EQUAL(change.compute(Num(100), no_limits).to_string(), "292");  // ways to change a dollar
    const NativeSequence binary = read_table_row("A018819,0,partition,,5000,,parts=2^k");
    CHECK_EQUAL(*binary.largest, 5000);
    CHECK_EQUAL(first_terms(binary, 10).back().to_string(), "14");
    for (const string line : {"A018819,0,partition,,,,parts=2^k", "A018819,0,partition,,1 2,,parts=2^k",
                              "A018819,0,partition,Unproven,100,,parts=2^k", "A018819,0,partition,,100,1 1,parts=2^k",
                              "A018819,5,partition,,3,,parts=2^k"}) {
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
    const vector<void (*)()> tests{test_rules,
                                   test_errors,
                                   test_table_rows};
    return run_part(tests, argc, argv);
}
