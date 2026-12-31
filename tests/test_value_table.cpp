// Tests for the searches of src/native/value_table.cpp, against direct calculations from the definitions at its top.

#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

NativeSequence search(const string &text, int offset = 1) {
    return read_table_row("A000015," + to_string(offset) + ",value,,,,\"" + text + "\"");
}

// a(offset), ..., a(last), from the list if there is one, and from each term alone
void check(const string &text, ll last, const function<ll(ll n)> &definition, int offset = 1) {
    const NativeSequence sequence = search(text, offset);
    vector<Num> listed;
    if (sequence.list) listed = sequence.list(last, no_limits);
    for (ll n = offset; n <= last; n++) {
        const string expected = to_string(definition(n));
        if (compute_native(sequence, n, no_limits).to_string() != expected) cerr << text << " at n = " << n << "\n";
        CHECK_EQUAL(compute_native(sequence, n, no_limits).to_string(), expected);
        if (sequence.list) CHECK_EQUAL(listed.at((size_t)(n - offset)).to_string(), expected);
    }
}

void check_error(const function<void()> &action, const string &part_of_message) {
    try {
        action();
        CHECK(false);
    }
    catch (const exception &error) {
        if (string(error.what()).find(part_of_message) == string::npos) cerr << "    got " << error.what() << "\n";
        CHECK(string(error.what()).find(part_of_message) != string::npos);
    }
}

ll prime_count_of(ll k) {  // the number of different primes of k
    ll count = 0;
    for (ll p = 2; p <= k; p++) count += prime(p) && k % p == 0;
    return count;
}

void test_least() {
    check("least k >= n; if A001221(k)<=1", 500, [](ll n) {  // A000015, the least prime power >= n
        ll k = n;
        while (prime_count_of(k) > 1) k++;
        return k;
    });
    check("least k >= 2*n+1 step 2; prime k", 500, [](ll n) {  // the least prime of the form 2n + 1 + 2j
        ll k = 2 * n + 1;
        while (!prime(k)) k += 2;
        return k;
    });
    check("least prime k >= 3; prime 2*n-k", 500, [](ll n) {  // A002373 for n >= 3
        ll k = 3;
        while (!prime(k) || !prime(2 * n - k)) k++;
        return k;
    }, 3);
    check("least k >= 1; composite k*n+1", 500, [](ll n) {
        ll k = 1;
        while (k * n + 1 < 4 || prime(k * n + 1)) k++;
        return k;
    });
    check("least k >= 0; mod 7 3 5; if k>n", 500, [](ll n) {
        ll k = n + 1;
        while (k % 7 != 3 && k % 7 != 5) k++;
        return k;
    });
    check("least k >= 1; prime k^2+n; give k^2+n", 300, [](ll n) {
        ll k = 1;
        while (!prime(k * k + n)) k++;
        return k * k + n;
    });
    // the least primitive root of the n-th prime
    check("least k >= 1; if order(k,A000040(n))=A000040(n)-1", 300, [](ll n) {
        ll p = 1;
        for (ll count = 0; count < n; count += prime(p)) p++;
        for (ll k = 1;; k++) {
            ll x = k % p, order = 1;
            if (p == 2) return 1LL;
            while (x != 1) x = x * k % p, order++;
            if (order == p - 1) return k;
        }
    });
}

void test_greatest() {
    check("greatest prime k <= n; prime 2*n-k", 500, [](ll n) {
        ll k = n;
        while (!prime(k) || !prime(2 * n - k)) k--;
        return k;
    }, 2);
    check("greatest k <= n^2; if issquare(k)=0", 300, [](ll n) { return n * n - 1; }, 2);
    check("greatest k <= 2*n down 1; if n%k=0", 300, [](ll n) {  // the largest divisor of n up to 2n
        return n;
    });
    check("greatest k <= n; mod 4 1", 300, [](ll n) {
        ll k = n;
        while (k % 4 != 1) k--;
        return k;
    });
}

void test_first() {
    // the least k with exactly n divisors among k = 1 to 2^n
    check("first A000005(k) from 1", 12, [](ll n) {
        for (ll k = 1;; k++) {
            ll count = 0;
            for (ll d = 1; d <= k; d++) count += k % d == 0;
            if (count == n) return k;
        }
    });
    check("first A000005(k) from 1 atleast", 40, [](ll n) {
        for (ll k = 1;; k++) {
            ll count = 0;
            for (ll d = 1; d <= k; d++) count += k % d == 0;
            if (count >= n) return k;
        }
    });
    check("first k^2-k from 0", 0, [](ll) { return 0LL; }, 0);  // only k = 0 and 1 give 0, the first is 0
    CHECK(search("first A000005(k) from 1").slow_alone);
}

void test_last_and_method() {
    const NativeSequence sequence = search("least k >= n; prime k; last 1000");
    CHECK_EQUAL(*sequence.largest, 1000);
    CHECK_EQUAL(*search("least k >= n; prime k").largest, 100000);
    CHECK(!sequence.method.empty());
    CHECK(!sequence.from_oeis);
    check_error([&] { compute_native(sequence, 1001, no_limits); }, "goes up to n = 1000");
}

void test_errors() {
    check_error([] { search("smallest k >= n"); }, "starts with least, greatest or first");
    check_error([] { search("least j >= n"); }, "needs k >= a start");
    check_error([] { search("least prime k >= n step 2"); }, "has no step");
    check_error([] { search("least k >= n; maybe k"); }, "unknown condition");
    check_error([] { search("least k >= n; give k+1; prime k"); }, "after give or last");
    check_error([] { search("first A000005(k)"); }, "needs \"from\"");
    check_error([] { search("least k >= n; mod 0 1"); }, "mod needs");
    check_error([] { read_table_row("A000015,1,value,Unproven,,,\"least k >= n\""); }, "no status");
    check_error([] { search("least k >= n; last 0", 1); }, "too small");
    // a search that never ends stops at the time limit, and one below 0 says so
    check_error([] { compute_native(search("greatest k <= n; if k>n"), 5, no_limits); }, "no such number");
}

}  // namespace

int main() {
    test_least();
    test_greatest();
    test_first();
    test_last_and_method();
    test_errors();
    return test_result();
}
