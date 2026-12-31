// The sequences of TR-1, against direct calculations from their definitions, further than the OEIS entries go or against a
// second method, and the layouts and formulas of triangle_formulas.cpp. The comparison with the published terms is in
// tools/check_native.cpp.
//
// usage: test_triangles [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <map>
#include <set>

#include "native/triangle_formulas.hpp"
#include "native_checks.hpp"

namespace {

using Table = function<Num(ll n, ll k)>;
using Row = vector<Num>;
using Permutation = vector<int>;  // of 0, 1, 2, ...

void check_rows(int id, const vector<Row> &rows) {
    vector<Num> expected;
    for (const Row &row : rows) expected.insert(expected.end(), row.begin(), row.end());
    check_terms(id, expected);
}

// rows n = first to last with the columns from(n) to to(n)
void check_triangle(int id, ll first, ll last, const function<ll(ll)> &from, const function<ll(ll)> &to, const Table &entry) {
    vector<Row> rows;
    for (ll n = first; n <= last; n++) {
        rows.emplace_back();
        for (ll k = from(n); k <= to(n); k++) rows.back().push_back(entry(n, k));
    }
    check_rows(id, rows);
}

// an array with n, k >= first, by antidiagonals. "down": from the first row down
void check_array(int id, bool down, ll first, const Table &entry, ll count = 60) {
    vector<Num> expected;
    for (ll sum = 0; sum < count; sum++)
        for (ll i = 0; i <= sum; i++) expected.push_back(down ? entry(first + i, first + sum - i) : entry(first + sum - i, first + i));
    check_terms(id, expected);
}

ll same(ll n) { return n; }
ll zero(ll) { return 0; }
ll one(ll) { return 1; }

ll greatest_common(ll a, ll b) {
    ll d = min(a, b);
    while (a % d || b % d) d--;
    return d;
}

vector<int> digits_in(ll n, int base) {  // the lowest first
    vector<int> digits;
    for (; n > 0; n /= base) digits.push_back((int)(n % base));
    return digits;
}

ll join(const vector<int> &digits, ll base) {
    ll value = 0;
    for (size_t i = digits.size(); i-- > 0;) value = value * base + digits[i];
    return value;
}

ll digit_by_digit(ll a, ll b, int base, const function<int(int, int)> &f) {
    vector<int> x = digits_in(a, base), y = digits_in(b, base);
    x.resize(max(x.size(), y.size())), y.resize(x.size());
    for (size_t i = 0; i < x.size(); i++) x[i] = f(x[i], y[i]);
    return join(x, base);
}

void test_simple_arrays() {
    const auto bits = [](const function<int(int, int)> &f) {
        return [f](ll n, ll k) { return Num(digit_by_digit(n, k, 2, f)); };
    };
    const auto both = [](int a, int b) { return a * b; };
    check_array(3982, true, 0, [](ll n, ll k) { return n == k; });
    check_array(3983, true, 1, [](ll n, ll k) { return n < k ? n : k; });
    check_array(3984, true, 0, [](ll n, ll k) { return n < k ? k : n; });
    check_array(3985, true, 1, bits(both));
    check_array(3986, true, 0, bits([](int a, int b) { return a + b > 0; }));
    check_array(3987, true, 0, bits([](int a, int b) { return a != b; }));
    check_array(4198, true, 0, bits(both));
    check_array(3988, false, 1, [](ll n, ll k) { return n / k; });
    check_array(4199, true, 1, [](ll n, ll k) { return n / k; });
    check_array(3989, true, 1, [](ll n, ll k) { return greatest_common(n, k); });
    check_array(3990, true, 1, [](ll n, ll k) {
        ll m = n;
        while (m % k) m += n;
        return m;
    });
    check_array(3991, true, 1, [](ll n, ll k) { return n * k; });
    check_array(4247, true, 0, [](ll n, ll k) { return n * k; });
    check_array(4489, true, 0, [](ll n, ll k) { return digit_by_digit(n, k, 3, [](int a, int b) { return (a + b) % 3; }); }, 100);
    const auto power = [](ll base, ll exponent) {
        Num value = 1;
        for (ll i = 0; i < exponent; i++) value = value * base;
        return value;
    };
    check_array(3992, false, 0, [&](ll n, ll k) { return power(n, k); });
    check_array(4248, false, 0, [&](ll n, ll k) { return power(k, n); });
    // far out, where a table is out of reach: antidiagonal 10^9 starts at 10^9 (10^9 + 1) / 2
    const ll start = 500000000500000000, i = 123456789, rest = 1000000000 - i;
    CHECK_EQUAL(term(3987, start + i).to_string(), to_string(i ^ rest));
    CHECK_EQUAL(term(4489, start + i).to_string(),
                to_string(digit_by_digit(i, rest, 3, [](int a, int b) { return (a + b) % 3; })));
    CHECK_EQUAL(term(4247, start + i).to_string(), to_string(i * rest));
}

void test_simple_rows() {
    check_triangle(1283, 2, 50, one, [](ll n) { return n - 1; }, [](ll n, ll m) { return n * (n + m); });
    check_triangle(2262, 0, 50, zero, same, [](ll, ll k) { return k; });
    check_triangle(4197, 0, 50, zero, same, [](ll n, ll k) { return n - k < k ? n - k : k; });
    check_triangle(4053, 2, 40, [](ll) { return 2; }, same, [](ll m, ll base) { return join(digits_in(m, (int)base), 10); });
    check_triangle(4209, 2, 40, one, [](ll n) { return n - 1; },
                   [](ll m, ll place) { return join(digits_in(m, (int)(m + 1 - place)), 10); });
    vector<Num> mountains, primes;
    for (ll n = 1, p = 1; n <= 40; n++) {
        for (ll k = 1; k < n; k++) mountains.push_back(k);
        for (ll k = n; k > 0; k--) mountains.push_back(k);
        for (p++; !prime(p);) p++;
        for (ll k = 0; k < n; k++) primes.push_back(p);
    }
    check_terms(4737, mountains);
    check_terms(5145, primes);

    // taking and skipping: the lengths take turns, and "taken" says if the first is taken
    const auto check_turns = [](int id, const vector<ll> &lengths, bool taken) {
        vector<Num> expected;
        ll number = 0;
        for (ll length : lengths) {
            for (ll i = 0; i < length; i++)
                if (number++; taken) expected.push_back(number);
            taken = !taken;
        }
        check_terms(id, expected);
    };
    vector<ll> twice, once;
    for (ll n = 1; n <= 80; n++) twice.push_back(n), twice.push_back(n), once.push_back(n);
    check_turns(4202, twice, false);
    check_turns(7606, once, true);
    check_turns(7607, once, false);
    vector<Num> connell;  // 1 odd number, then the next 2 even ones, then the next 3 odd ones, ...
    ll last = 0;
    for (ll n = 1; n <= 60; n++)
        for (ll i = 0; i < n; i++) connell.push_back(last += i > 0 ? 2 : 1);
    check_terms(1614, connell);

    check_function(267, 5000, [](ll n) {
        ll root = 0;
        while ((root + 1) * (root + 1) <= 4 * n + 1) root++;
        return root;
    });
    vector<Num> without_2;
    for (ll n = 0; n < 60000; n++) {
        const vector<int> digits = digits_in(n, 3);
        if (count(digits.begin(), digits.end(), 2) == 0) without_2.push_back(n);
    }
    check_terms(5836, without_2);
    vector<Num> digits;
    for (int n = 0; n < 2500; n++)
        for (char c : to_string(n)) digits.push_back(c - '0');
    check_terms(7376, digits);
    CHECK_EQUAL(term(7376, 38889).to_string(), "9");  // the last digit of 9999
    CHECK_EQUAL(term(7376, 38890).to_string(), "1");
}

// ---- binomials and polynomials ----

using Polynomial = vector<BigInt>;  // the coefficients of 1, x, x^2, ...

Polynomial plus_scaled(Polynomial p, const Polynomial &q, const BigInt &factor, size_t shift = 0) {  // p + factor x^shift q
    p.resize(max(p.size(), q.size() + shift));
    for (size_t i = 0; i < q.size(); i++) p[i + shift] += q[i] * factor;
    return p;
}

Polynomial derivative(const Polynomial &p) {
    Polynomial result;
    for (size_t i = 1; i < p.size(); i++) result.push_back(p[i] * (ll)i);
    return result;
}

Row row_of(const Polynomial &p) { return {p.begin(), p.end()}; }
Row reversed(Row row) {
    reverse(row.begin(), row.end());
    return row;
}
Row without_zeros(const Polynomial &p) {  // every second one, up to the last
    Row row;
    for (size_t i = (p.size() + 1) % 2; i < p.size(); i += 2) row.push_back(p[i]);
    return row;
}

void test_binomial_tables() {
    vector<Row> quadrinomials;
    Polynomial power{1};
    for (int n = 0; n <= 40; n++) {
        quadrinomials.push_back(row_of(power));
        const Polynomial before = power;
        for (size_t shift = 1; shift <= 3; shift++) power = plus_scaled(power, before, 1, shift);
    }
    check_rows(8287, quadrinomials);

    map<pair<ll, ll>, Num> cuts, paths;
    for (ll sum = 0; sum < 60; sum++)
        for (ll n = 0; n <= sum; n++) {
            const ll k = sum - n;
            // a new hyperplane cuts as many pieces in two as the others cut it into
            cuts[{n, k}] = n == 0 || k == 0 ? Num(1) : cuts[{n, k - 1}] + cuts[{n - 1, k - 1}];
            paths[{n, k}] = n == 0 || k == 0 ? Num(1) : paths[{n - 1, k}] + paths[{n, k - 1}] + paths[{n - 1, k - 1}];
        }
    check_array(4070, false, 0, [&](ll n, ll k) { return cuts[{n, k}]; });
    check_array(8288, true, 0, [&](ll n, ll k) { return paths[{n, k}]; });

    // Leibniz's triangle: 1/a(n,1) = 1/n, and each number is the sum of the two below it
    for (ll n = 1; n <= 60; n++)
        for (ll k = 1; k <= n; k++) {
            const ll here = n * (n - 1) / 2 + k, below = here + n;
            const Num a = term(3506, here), b = term(3506, below), c = term(3506, below + 1);
            if (k == 1) CHECK(a == Num(n));
            CHECK(a * (b + c) == b * c);
        }
    // the frieze pattern, by its rule
    map<pair<ll, ll>, BigInt> frieze;
    for (ll k = 0; k < 60; k++) frieze[{0, k}] = 1, frieze[{1, k}] = k + 1;
    for (ll n = 2; n < 60; n++)
        for (ll k = 0; n + k < 60; k++) frieze[{n, k}] = (frieze[{n - 1, k}] * frieze[{n - 1, k + 1}] - 1) / frieze[{n - 2, k + 1}];
    check_array(7754, true, 0, [&](ll n, ll k) { return frieze[{n, k}]; });
}

void test_polynomials() {
    vector<Row> bessel, bessel_reversed, euler, euler_reversed, euler_even, euler_even_reversed, first_kind, second_kind;
    Polynomial before{1}, now{1, 1};  // y_n = (2n - 1) x y_(n-1) + y_(n-2)
    for (ll n = 0; n <= 40; n++) {
        bessel.push_back(row_of(before));
        bessel_reversed.push_back(reversed(bessel.back()));
        const Polynomial next = plus_scaled(before, now, 2 * n + 3, 1);
        before = now, now = next;
    }
    check_rows(1498, bessel);
    check_rows(1497, bessel_reversed);

    // E_n(x + 1) + E_n(x) = 2 x^n, so 2 E_n(x) + (the sum of binomial(n, k) E_k(x) for k < n) = 2 x^n. With 2^n:
    vector<Polynomial> scaled;
    for (int n = 0; n <= 60; n++) {
        Polynomial p((size_t)n + 1);
        p[(size_t)n] = big_pow(2, n, no_limits);
        const vector<BigInt> choices = pascal_row(n);
        for (int k = 0; k < n; k++) p = plus_scaled(p, scaled[(size_t)k], -choices[(size_t)k] * big_pow(2, n - k - 1, no_limits));
        scaled.push_back(p);
        if (n <= 40) euler.push_back(row_of(p)), euler_reversed.push_back(reversed(euler.back()));
        if (n % 2) continue;
        for (BigInt &coefficient : p) {
            CHECK((coefficient % big_pow(2, n, no_limits)).is_zero());
            coefficient /= big_pow(2, n, no_limits);
        }
        euler_even.push_back(row_of(p)), euler_even_reversed.push_back(reversed(euler_even.back()));
    }
    check_rows(4174, euler);
    check_rows(4175, euler_reversed);
    check_rows(4172, euler_even);
    check_rows(4173, euler_even_reversed);

    Polynomial t{1}, next_t{0, 1}, u{1}, next_u{0, 2};  // p_(n+1) = 2 x p_n - p_(n-1)
    for (int n = 0; n <= 60; n++) {
        first_kind.push_back(without_zeros(t)), second_kind.push_back(without_zeros(u));
        const Polynomial after_t = plus_scaled(plus_scaled({}, t, -1), next_t, 2, 1), after_u = plus_scaled(plus_scaled({}, u, -1), next_u, 2, 1);
        t = next_t, next_t = after_t, u = next_u, next_u = after_u;
    }
    check_rows(8310, first_kind);
    check_rows(8312, second_kind);

    // (2x)^n by these polynomials: 2x T_k = T_(k+1) + T_(k-1) and 2x T_0 = 2 T_1. For U_k, 2x U_0 = U_1.
    vector<Row> in_first{{1}}, in_second{{1}};
    Polynomial by_t{1}, by_u{1};
    for (int n = 1; n <= 60; n++) {
        Polynomial a((size_t)n + 1), b((size_t)n + 1);
        for (size_t k = 0; k < by_t.size(); k++) {
            a[k + 1] += by_t[k] * (k ? 1 : 2), b[k + 1] += by_u[k];
            if (k) a[k - 1] += by_t[k], b[k - 1] += by_u[k];
        }
        by_t = a, by_u = b;
        for (BigInt &coefficient : a) coefficient /= 2;  // 2^(n-1) x^n
        in_first.push_back(without_zeros(a)), in_second.push_back(without_zeros(b));
    }
    check_rows(8311, in_first);
    check_rows(8313, in_second);
}

void test_derivatives() {
    // of tan x and sec x, with t = tan x: t' = 1 + t^2, and (p(t) sec x)' = (p'(t) (1 + t^2) + t p(t)) sec x
    vector<Row> tangent, secant;
    Polynomial p{0, 1}, q{1};
    for (int n = 0; n <= 45; n++) {
        tangent.push_back(without_zeros(p)), secant.push_back(without_zeros(q));
        const Polynomial dp = derivative(p), dq = derivative(q);
        p = plus_scaled(dp, dp, 1, 2);
        q = plus_scaled(plus_scaled(dq, dq, 1, 2), q, 1, 1);
    }
    check_rows(8293, tangent);
    check_rows(8294, secant);
}

// ---- powers of an exponential generating function ----

// f(x)^k / k! for f(x) = b(1) x + b(2) x^2 / 2! + ...: the block with n has j elements, and there are binomial(n - 1, j - 1)
// ways to choose the others.
vector<Row> bell_transform(const function<BigInt(int)> &b, int last) {
    vector<vector<BigInt>> table{{1}};
    vector<Row> rows;
    for (int n = 1; n <= last; n++) {
        table.emplace_back((size_t)n + 1);
        const vector<BigInt> choices = pascal_row(n - 1);
        for (int j = 1; j <= n; j++)
            for (int k = 1; k <= n - j + 1; k++)
                table[(size_t)n][(size_t)k] += choices[(size_t)j - 1] * b(j) * table[(size_t)(n - j)][(size_t)k - 1];
        rows.emplace_back(table[(size_t)n].begin() + 1, table[(size_t)n].end());
    }
    return rows;
}

BigInt factorial_of(int n) {
    BigInt result = 1;
    for (int i = 2; i <= n; i++) result *= i;
    return result;
}

vector<Row> every_second(const vector<Row> &rows) {  // only those with k = n, n - 2, ...
    vector<Row> result;
    for (const Row &row : rows) {
        result.emplace_back();
        for (size_t i = (row.size() + 1) % 2; i < row.size(); i += 2) result.back().push_back(row[i]);
    }
    return result;
}

void test_bell_transforms() {
    const auto steps = [](int first, int step) {  // first (first + step) (first + 2 step) ..., j - 1 factors
        return [=](int j) {
            BigInt product = 1;
            for (int i = 0; i < j - 1; i++) product *= first + i * step;
            return product;
        };
    };
    check_rows(369, bell_transform(steps(3, 4), 30));   // 1 - (1 - 4x)^(1/4)
    check_rows(4747, bell_transform(steps(2, 3), 30));  // 1 - (1 - 3x)^(1/3)
    check_rows(8296, bell_transform([](int j) { return j == 1 ? BigInt(1) : factorial_of(j - 2) * (j % 2 ? -1 : 1); }, 30));
    check_rows(8297, bell_transform([](int j) { return factorial_of(j) * (j % 2 ? -1 : 1); }, 30));
    check_rows(8298, bell_transform([](int j) { return factorial_of(j - 1) * divisor_total(j, [](ll d) { return d; }); }, 30));
    vector<BigInt> tangents{0};  // the derivatives of tan x at 0
    Polynomial p{0, 1};
    for (int n = 1; n <= 30; n++) {
        const Polynomial dp = derivative(p);
        p = plus_scaled(dp, dp, 1, 2);
        tangents.push_back(p[0]);
    }
    check_rows(8308, every_second(bell_transform([&](int j) { return tangents[(size_t)j]; }, 30)));
    check_rows(8309, every_second(bell_transform(
                         [](int j) { return j % 2 ? factorial_of(j - 1) * (j % 4 == 1 ? 1 : -1) : BigInt(0); }, 30)));
}

// ---- permutations and other things to count one by one ----

// Counts all permutations of 0, ..., n - 1 for n = first to last by the column that f says, or none if it is negative
void check_permutations(int id, int first, int last, const function<int(const Permutation &)> &column) {
    vector<Row> rows;
    for (int n = first; n <= last; n++) {
        map<int, ll> found;
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do found[column(p)]++;
        while (next_permutation(p.begin(), p.end()));
        found.erase(-1);
        rows.emplace_back();
        for (int k = found.begin()->first; k <= found.rbegin()->first; k++) rows.back().push_back(found[k]);
    }
    check_rows(id, rows);
}

vector<int> cycle_lengths(const Permutation &p) {
    vector<int> lengths;
    vector<char> seen(p.size());
    for (size_t i = 0; i < p.size(); i++) {
        if (seen[i]) continue;
        lengths.push_back(0);
        for (size_t j = i; !seen[j]; j = (size_t)p[j]) seen[j] = 1, lengths.back()++;
    }
    return lengths;
}

int fixed_points(const Permutation &p) {
    int fixed = 0;
    for (size_t i = 0; i < p.size(); i++) fixed += p[i] == (int)i;
    return fixed;
}

void test_permutations() {
    check_permutations(8303, 1, 9, [](const Permutation &p) {
        int peaks = 0;
        for (size_t i = 1; i + 1 < p.size(); i++) peaks += p[i] > p[i - 1] && p[i] > p[i + 1];
        return peaks;
    });
    check_permutations(8304, 1, 9, [](const Permutation &p) {
        int longest = 1, run = 1;
        for (size_t i = 1; i < p.size(); i++) longest = max(longest, run = p[i] > p[i - 1] ? run + 1 : 1);
        return longest;
    });
    check_permutations(8302, 1, 9, [](const Permutation &p) {
        int inversions = 0;
        for (size_t i = 0; i < p.size(); i++)
            for (size_t j = 0; j < i; j++) inversions += p[j] > p[i];
        return inversions;
    });
    check_permutations(8306, 2, 9, [](const Permutation &p) { return fixed_points(p) ? -1 : (int)cycle_lengths(p).size(); });
    // down-up permutations of n + 1 numbers, by the first one
    check_permutations(8282, 2, 9, [](const Permutation &p) {
        for (size_t i = 1; i < p.size(); i++)
            if ((p[i] < p[i - 1]) != (i % 2 == 1)) return -1;
        return p[0];
    });
}

void test_permutations_with_gaps() {  // where some columns are 0
    const auto counts = [](int n, const function<int(const Permutation &)> &column, int size) {
        Row row((size_t)size);
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do row[(size_t)column(p)] = row[(size_t)column(p)] + 1;
        while (next_permutation(p.begin(), p.end()));
        return row;
    };
    vector<Row> successions, fixed, fixed_without_last;
    for (int n = 0; n <= 9; n++) {
        fixed.push_back(counts(n, fixed_points, n + 1));
        if (n >= 2) fixed_without_last.emplace_back(fixed.back().begin(), fixed.back().end() - 2);
        if (n == 0) continue;
        successions.push_back(counts(n, [](const Permutation &p) {
            int found = 0;
            for (size_t i = 1; i < p.size(); i++) found += abs(p[i] - p[i - 1]) == 1;
            return found;
        }, n));
    }
    check_rows(1100, successions);
    check_rows(8290, fixed);
    check_rows(8291, fixed_without_last);

    // Stirling numbers of both kinds, reflected: by cycles, with signs, and by blocks
    vector<Row> cycles;
    for (int n = 1; n <= 9; n++) {
        cycles.push_back(counts(n, [&](const Permutation &p) { return n - (int)cycle_lengths(p).size(); }, n));
        for (size_t i = 1; i < cycles.back().size(); i += 2) cycles.back()[i] = -cycles.back()[i];
    }
    check_rows(8276, cycles);
}

void test_orders_and_places() {
    // permutations of n with an order that divides k
    vector<vector<ll>> by_order;  // [n][order]
    for (int n = 1; n <= 9; n++) {
        by_order.emplace_back(100);
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do {
            int order = 1;
            for (int length : cycle_lengths(p)) order = lcm(order, length);
            by_order.back()[(size_t)order]++;
        } while (next_permutation(p.begin(), p.end()));
    }
    check_array(8307, false, 1, [&](ll n, ll k) {
        return divisor_total(k, [&](ll d) { return by_order[(size_t)n - 1][(size_t)d]; });
    }, 9);
    // those that move each number by 0 to k - 1 around the circle
    vector<Row> rows;
    for (int n = 1; n <= 9; n++) {
        rows.emplace_back((size_t)n);
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        do {
            int most = 0;
            for (int i = 0; i < n; i++) most = max(most, (p[(size_t)i] - i + n) % n);
            for (int k = most; k < n; k++) rows.back()[(size_t)k] = rows.back()[(size_t)k] + 1;
        } while (next_permutation(p.begin(), p.end()));
    }
    check_rows(8305, rows);
    // For k = n - 1, no number moves by n - 1: these are as many as derangements. For k = n, there are n!.
    Num factorial = 1;
    for (int n = 1; n <= 24; n++) factorial = factorial * n;
    CHECK_EQUAL(term(8305, 300).to_string(), factorial.to_string());
    CHECK_EQUAL(term(8305, 299).to_string(), term(166, 24).to_string());

    // Swapping the first number with another one: the permutations by how many swaps they need
    vector<Row> stars;
    for (int n = 1; n <= 8; n++) {
        Permutation start((size_t)n);
        iota(start.begin(), start.end(), 0);
        set<Permutation> seen{start};
        vector<Permutation> now{start};
        stars.emplace_back();
        while (!now.empty()) {
            stars.back().push_back((ll)now.size());
            vector<Permutation> next;
            for (Permutation p : now)
                for (size_t i = 1; i < p.size(); i++) {
                    swap(p[0], p[i]);
                    if (seen.insert(p).second) next.push_back(p);
                    swap(p[0], p[i]);
                }
            now = next;
        }
    }
    check_rows(7799, stars);
}

void test_zigzag_numbers() {
    // Each row has the sums of the row before it, and they are written in the other direction every time
    vector<Row> written{{1}}, sums{{1}}, inner;
    for (size_t n = 1; n <= 45; n++) {
        Row next{0};
        for (size_t k = 1; k <= n; k++) next.push_back(next.back() + sums.back()[n - k]);
        sums.push_back(next);
        written.push_back(n % 2 ? next : reversed(next));
    }
    check_rows(8281, sums);
    check_rows(8280, written);
    vector<Row> positive;
    for (size_t n = 1; n <= 45; n++) {
        positive.emplace_back(sums[n].begin() + 1, sums[n].end());
        if (n >= 3) inner.emplace_back(positive.back().begin(), positive.back().end() - 2);
    }
    check_rows(8282, positive);
    check_rows(8283, inner);
}

void test_blocks_and_parts() {
    // partitions of a set into blocks, each as the numbers of the blocks of 1, 2, 3, ...
    vector<Row> blocks, large_blocks;
    for (int n = 1; n <= 11; n++) {
        Row all((size_t)n), large((size_t)n / 2);
        vector<int> sizes;
        const function<void(int)> place = [&](int i) {
            if (i == n) {
                Num &count = all[(size_t)n - sizes.size()];  // the most blocks first
                count = count + 1;
                if (*min_element(sizes.begin(), sizes.end()) > 1) large[sizes.size() - 1] = large[sizes.size() - 1] + 1;
                return;
            }
            for (size_t b = 0; b < sizes.size(); b++) sizes[b]++, place(i + 1), sizes[b]--;
            sizes.push_back(1), place(i + 1), sizes.pop_back();
        };
        place(0);
        blocks.push_back(all);
        if (n >= 2) large_blocks.push_back(large);
    }
    check_rows(8278, blocks);
    check_rows(8299, large_blocks);

    vector<Row> parts;  // partitions into different parts
    for (int n = 1; n <= 45; n++) {
        vector<ll> found(20);
        const function<void(int, int, size_t)> add = [&](int rest, int least, size_t count) {
            if (rest == 0) found[count]++;
            for (int part = least; part <= rest; part++) add(rest - part, part + 1, count + 1);
        };
        add(n, 1, 0);
        parts.emplace_back();
        for (size_t m = 1; found[m]; m++) parts.back().push_back(found[m]);
    }
    check_rows(8289, parts);
}

void test_trees() {
    // Increasing trees with the numbers 0 to 2n, where each one has no children or two: by the parent of 2n
    vector<Row> poupard;
    for (int n = 1; n <= 5; n++) {
        Row row((size_t)(2 * n - 1));
        vector<int> children((size_t)(2 * n + 1));
        const function<void(int, int)> grow = [&](int next, int open) {  // open: how many have one child
            if (open > 2 * n + 1 - next) return;
            if (next == 2 * n) {
                for (int parent = 0; parent < next; parent++)
                    if (children[(size_t)parent] == 1) row[(size_t)parent] = row[(size_t)parent] + 1;
                return;
            }
            for (int parent = 0; parent < next; parent++) {
                int &count = children[(size_t)parent];
                if (count == 2) continue;
                count++;
                grow(next + 1, open + (count == 1 ? 1 : -1));
                count--;
            }
        };
        grow(1, 0);
        poupard.push_back(row);
    }
    check_rows(8301, poupard);

    // Rooted trees with labels on k of the n vertices. Burnside: the labelings of all trees up to symmetry are the average,
    // over all permutations of the vertices, of the trees that stay the same times the ways to label k fixed vertices.
    vector<Row> labeled{{1}};
    for (int n = 1; n <= 6; n++) {
        set<vector<int>> trees;  // the parent of each vertex, and that of the root is itself
        vector<int> parents((size_t)n);
        const function<void(int)> choose = [&](int i) {
            if (i < n) {
                for (int parent = 0; parent < n; parent++) parents[(size_t)i] = parent, choose(i + 1);
                return;
            }
            int roots = 0;
            for (int v = 0; v < n; v++) {
                roots += parents[(size_t)v] == v;
                int end = v;
                for (int step = 0; step < n; step++) end = parents[(size_t)end];
                if (parents[(size_t)end] != end) return;
            }
            if (roots == 1) trees.insert(parents);
        };
        choose(0);
        Permutation p((size_t)n);
        iota(p.begin(), p.end(), 0);
        vector<ll> total((size_t)n + 1);
        ll permutations = 0;
        do {
            permutations++;
            ll same_trees = 0;
            for (const vector<int> &tree : trees) {
                bool same = true;
                for (int v = 0; v < n && same; v++) same = tree[(size_t)p[(size_t)v]] == p[(size_t)tree[(size_t)v]];
                same_trees += same;
            }
            ll ways = 1;
            for (int k = 0; k <= n; k++) total[(size_t)k] += same_trees * ways, ways *= max(fixed_points(p) - k, 0);
        } while (next_permutation(p.begin(), p.end()));
        labeled.emplace_back();
        for (ll sum : total) labeled.back().push_back(sum / permutations);
    }
    check_rows(8295, labeled);
}

// ---- fractions, Fibonacci numbers, games and others ----

void test_fractions() {
    vector<Num> tops, bottoms;
    for (int order = 1; order <= 40; order++) {
        vector<pair<int, int>> fractions;
        for (int d = 1; d <= order; d++)
            for (int t = 0; t <= d; t++)
                if (gcd(t, d) == 1) fractions.push_back({t, d});
        sort(fractions.begin(), fractions.end(), [](auto x, auto y) { return x.first * y.second < y.first * x.second; });
        for (auto [t, d] : fractions) tops.push_back(t), bottoms.push_back(d);
    }
    check_terms(6842, tops);
    check_terms(6843, bottoms);
    // Series 3000 has 1 + phi(1) + ... + phi(3000) fractions. The last three are 2998/2999, 2999/3000 and 1/1.
    ll before = 0, length = 1;
    for (ll order = 1; order <= 3000; order++) {
        for (ll t = 1; t <= order; t++) length += gcd(t, order) == 1;
        before += length;
    }
    CHECK_EQUAL(term(6842, before - 2).to_string(), "2998");
    CHECK_EQUAL(term(6843, before - 1).to_string(), "3000");
    CHECK_EQUAL(term(6843, before + 2).to_string(), "3001");

    // The Stern-Brocot tree: between two neighbors comes (a + c) / (b + d). The whole tree is between 0/1 and 1/0, and the part
    // from 0 to 1 is between 0/1 and 1/1.
    vector<Num> numerators{0, 1}, denominators{1, 1};
    vector<pair<ll, ll>> whole{{0, 1}, {1, 0}}, part{{0, 1}, {1, 1}};
    for (int row = 0; row < 12; row++)
        for (auto *line : {&whole, &part}) {
            vector<pair<ll, ll>> next{line->front()};
            for (size_t i = 1; i < line->size(); i++) {
                const auto [a, b] = (*line)[i - 1];
                const auto [c, d] = (*line)[i];
                next.push_back({a + c, b + d}), next.push_back({c, d});
                if (line == &whole) numerators.push_back(a + c);
                else denominators.push_back(b + d);
            }
            *line = next;
        }
    check_terms(7305, numerators);
    check_terms(7306, denominators);
}

void test_wythoff_and_queens() {
    // The Wythoff array: row r starts with the least number that isn't in the rows above it, and floor(r phi) more. After that,
    // each number is the sum of the two before it.
    vector<ll> row_with(20001);
    for (ll row = 1, start = 1, golden = 0;; row++) {
        while (start <= 20000 && row_with[(size_t)start]) start++;
        if (start > 20000) break;
        while ((golden + 1) * (golden + 1) < row * (golden + 1) + row * row) golden++;  // x < r phi if x^2 < r x + r^2
        for (ll a = start, b = start + golden; a <= 20000; b += a, a = b - a) row_with[(size_t)a] = row;
    }
    check_function(3603, 20000, [&](ll n) { return row_with[(size_t)n]; });

    const int size = 100;
    vector<vector<int>> queens(size, vector<int>(size));
    for (int a = 0; a < size; a++)
        for (int b = 0; b < size; b++) {
            set<int> moves;
            for (int y = 0; y < b; y++) moves.insert(queens[(size_t)a][(size_t)y]);
            for (int x = 0; x < a; x++) moves.insert(queens[(size_t)x][(size_t)b]);
            for (int i = 1; i <= min(a, b); i++) moves.insert(queens[(size_t)(a - i)][(size_t)(b - i)]);
            while (moves.count(queens[(size_t)a][(size_t)b])) queens[(size_t)a][(size_t)b]++;
        }
    vector<Num> expected;
    for (int sum = 0; sum < size; sum++)
        for (int a = 0; a <= sum; a++) expected.push_back(queens[(size_t)a][(size_t)(sum - a)]);
    check_list(4481, expected);
}

void test_searches_and_counts() {
    // how often phi has to be applied to get 2
    vector<int> phi(1 << 17), steps(1 << 17);
    iota(phi.begin(), phi.end(), 0);
    for (size_t p = 2; p < phi.size(); p++)
        if (phi[p] == (int)p)
            for (size_t m = p; m < phi.size(); m += p) phi[m] -= phi[m] / (int)p;
    vector<Num> expected;
    for (size_t k = 3; k < phi.size(); k++) {
        steps[k] = steps[(size_t)phi[k]] + 1;
        if (k > 1ULL << steps[k] && k < 2ULL << steps[k]) expected.push_back((ll)k);
    }
    check_list(5239, expected);

    // M-sequences f_0 = 1, f_1 <= p, f_2, ..., f_(m), where each one is limited by the one before it (Macaulay): if f_i is
    // binomial(a, i) + binomial(b, i - 1) + ..., as large as possible each, then f_(i+1) <= binomial(a + 1, i + 1) + ...
    const auto bound = [](ll f, ll i) {
        const auto choose = [](ll n, ll k) {
            ll result = n >= k;
            for (ll j = 1; j <= k && result; j++) result = result * (n - k + j) / j;
            return result;
        };
        ll most = 0;
        for (; f > 0; i--) {
            ll a = i;
            while (choose(a + 1, i) <= f) a++;
            f -= choose(a, i);
            most += choose(a + 1, i + 1);
        }
        return most;
    };
    // the ways to go on after f_i = f, with at most "left" more numbers above 0
    const function<Num(ll, ll, ll)> ways = [&](ll f, ll i, ll left) -> Num {
        if (left == 0) return 1;
        Num total = 1;
        for (ll next = 1; next <= bound(f, i); next++) total = total + ways(next, i + 1, left - 1);
        return total;
    };
    vector<Num> counts;
    for (ll sum = 0; sum <= 7; sum++)
        for (ll m = -1; m < sum; m++) {  // p = sum - m - 1
            Num total = m < 0 ? 1 : 2;   // nothing at all, and only f_0
            for (ll f = 1; m > 0 && f <= sum - m - 1; f++) total = total + ways(f, 1, m - 1);
            counts.push_back(total);
        }
    check_terms(7723, counts);

    // A001404, as its program says
    map<pair<ll, ll>, Num> a;
    vector<Row> rows;
    for (ll i = 0; i <= 45; i++) {
        rows.emplace_back();
        for (ll j = 0; j <= i; j++) {
            Num sum = i == 0 ? 1 : 0;
            if (i > 0 && j == 0) sum = a[{i - 1, 0}] + a[{i - 1, 1}];
            for (ll t = 0; j > 0 && t <= j + 1; t++) sum = sum + a[{i - j, t}];
            a[{i, j}] = sum;
            rows.back().push_back(sum);
        }
    }
    check_rows(1404, rows);
}

// ---- layouts and formulas ----

void compare(const NativeSequence &sequence, const vector<Num> &expected) {
    const ComputeOne several = compute_several(sequence);
    vector<Num> listed;
    const ll last = sequence.offset + (ll)expected.size() - 1;
    if (sequence.list) listed = sequence.list(last, no_limits);
    for (size_t i = 0; i < expected.size(); i++) {
        const Num n = sequence.offset + (ll)i;
        CHECK_EQUAL(compute_native(sequence, n, no_limits).to_string(), expected[i].to_string());
        CHECK_EQUAL(several(last - (ll)i, no_limits).to_string(), expected[expected.size() - 1 - i].to_string());
        if (sequence.list) CHECK_EQUAL(listed.at(i).to_string(), expected[i].to_string());
    }
}

void test_layouts() {
    struct Shape {
        string from, to;
        function<ll(ll)> first, last;
    };
    const vector<Shape> shapes{
        {"0", "n", zero, same},
        {"1", "2*n-1", one, [](ll n) { return 2 * n - 1; }},
        {"0", "floor(n/2)", zero, [](ll n) { return n / 2; }},
        {"0", "ceiling(n/3)-1+n%2", zero, [](ll n) { return (n + 2) / 3 - 1 + n % 2; }},
        {"floor((2*n+1)/5)", "n+4-n%4", [](ll n) { return (2 * n + 1) / 5; }, [](ll n) { return n + 4 - n % 4; }},
        {"n", "n+6", same, [](ll n) { return n + 6; }},
        {"0", "n*(n-1)/2", zero, [](ll n) { return n * (n - 1) / 2; }},
        {"-n", "2^(n%5)", [](ll n) { return -n; }, [](ll n) { return 1LL << (n % 5); }},
    };
    for (const Shape &shape : shapes) {
        vector<Num> rows, columns;
        for (ll n = 1; n <= 40; n++)
            for (ll k = shape.first(n); k <= shape.last(n); k++) rows.push_back(n), columns.push_back(k);
        const string layout = "rows 1 " + shape.from + " " + shape.to;
        compare(triangle_sequence(layout, "n", 5), rows);
        compare(triangle_sequence(layout, "k", 0), columns);
        // the same from other entries: how far it is from the start of the row
        vector<Num> places;
        for (ll n = 1; n <= 12; n++)
            for (ll k = shape.first(n); k <= shape.last(n); k++) places.push_back(k - shape.first(n));
        compare(triangle_sequence(layout + " 9999", "if(k=" + shape.from + ",0,T(n,k-1)+1)", 0), places);
    }
    // far out, with rows that aren't all calculated: rows 1 to 2m of floor(n/2) + 1 entries have m^2 + 2m of them
    const NativeSequence far = triangle_sequence("rows 1 0 floor(n/2)", "10^10*n+k", 0);
    const ll m = 900000000;
    CHECK_EQUAL(compute_native(far, m * m + 2 * m - 1, no_limits).to_string(), "18000000000900000000");
    CHECK_EQUAL(compute_native(far, m * m + 2 * m, no_limits).to_string(), "18000000010000000000");
}

void test_kinds_of_formulas() {
    const auto first_of = [](const string &layout, const string &formula, const vector<Num> &first, const vector<Num> &expected) {
        compare(triangle_sequence(layout, formula, 0, first), expected);
    };
    const vector<Num> pascal{1, 1, 1, 1, 2, 1, 1, 3, 3, 1, 1, 4, 6, 4, 1};
    first_of("rows 0 0 n 100", "T(n-1,k)+T(n-1,k-1)", {1}, pascal);
    first_of("up 0 0 100", "T(n-1,k)+T(n,k-1)", {1}, pascal);
    first_of("down 0 0 100", "if(n*k=0,1,T(n-1,k)+T(n,k-1))", {}, pascal);
    first_of("rows 0 0 n 100", "[x^k](1+x)^N", {}, pascal);
    first_of("rows 0 0 n 100", "[x^n]x^N/(1-x)^(N+1)", {}, pascal);
    first_of("up 0 0 100", "[x^n]1/(1-x)^(N+1)", {}, pascal);
    first_of("rows 0 0 n 100", "n![x^n]exp(x)*x^N/N!", {}, pascal);
    // other exponents and lines
    first_of("rows 0 0 n 100", "[x^(n-k),N=n](1+x)^N", {}, pascal);
    first_of("rows 0 0 n 100", "[x^(2*k),N=n+1](1+x^2)^(N-1)", {}, pascal);
    first_of("rows 0 0 n 100", "(n-k)![x^(n-k),N=k]exp((N+1)*x)/(1+0*x)", {}, {1, 1, 1, 1, 2, 1, 1, 4, 3, 1, 1, 8, 9, 4, 1});
    // dividing by x^N loses N coefficients
    first_of("rows 20 0 2 100", "[x^k]x^N*exp(x)/(x^N*(1-x))-(exp(x)-1)/(1-x)", {}, {1, 1, 1, 1, 1, 1});
    // more than one series: Pascal's triangle with 0, 1, 3, 9, ... or 0^n in front of each row
    first_of("rows 0 0 n 100", "if(k=0,[x^n,N=0]x/(1-3*x),[x^(n-1),N=k-1]x^N/(1-x)^(N+1))", {},
             {0, 1, 1, 3, 1, 1, 9, 1, 2, 1, 27, 1, 3, 3, 1});
    first_of("rows 0 0 n 100", "if(k=0,if(n=0,1,0),[x^n]x^N/(1-x)^(N+1))", {}, {1, 0, 1, 0, 2, 1, 0, 3, 3, 1, 0, 4, 6, 4, 1});
    // the entry to the right first, or a row that is far back
    first_of("rows 1 1 n 100", "if(k=n,1,2*T(n,k+1))", {}, {1, 2, 1, 4, 2, 1, 8, 4, 2, 1});
    first_of("rows 0 0 1 100", "T(floor(n/2),k)+1", {5, 7}, {5, 7, 6, 8, 7, 9, 7, 9, 8, 10});
    // fractions in lowest terms
    first_of("rows 1 1 n", "numerator((k-2)/n)", {}, {-1, -1, 0, -1, 0, 1, -1, 0, 1, 1});
    first_of("rows 1 1 n", "denominator((k-2)/n)", {}, {1, 2, 1, 3, 1, 3, 4, 1, 4, 2});
    // together with a function that isn't about entries: column 0 adds 2, the denominator of 1/2, and column 1 adds 1
    first_of("rows 0 0 1 100", "T(n-1,k)+denominator((k+1)/2)", {0, 0}, {0, 0, 2, 1, 4, 2, 6, 3});
    // the entries of large numbers, across the size of 64 bits
    const NativeSequence towers = triangle_sequence("rows 0 0 0 200", "3*T(n-1,k)", 0, {1});
    CHECK_EQUAL(compute_native(towers, 100, no_limits).to_string(), big_pow(3, 100, no_limits).to_string());

    const auto fails = [](const function<void()> &action) {
        try {
            action();
        }
        catch (const exception &) {
            return true;
        }
        return false;
    };
    for (const char *layout : {"", "rows", "rows 1 0", "rows 1 0 n 5 6", "up 0", "sideways 0 0", "rows x 0 n", "rows 1 0 3-n",
                               "rows 1 0 n+", "rows 1 1 0"})
        CHECK(fails([&] { triangle_sequence(layout, "n", 0); }));
    for (const char *formula : {"", "T(n)", "n+", "[x^n]", "[x^m]x", "q", "[x^(2*k)]x", "[x^(n-k),N=]x", "[x^(n-k,N=n]x",
                                "if(k=0,1,[x^n]x", "if(k=0,1)[x^n]x", "[x^n]x+[x^k]x"})
        CHECK(fails([&] { triangle_sequence("rows 0 0 n", formula, 0); }));
    const auto term_fails = [&](const string &layout, const string &formula) {
        return fails([&] { compute_native(triangle_sequence(layout, formula, 0), 7, no_limits); });
    };
    CHECK(term_fails("rows 0 0 n", "T(n,k)"));                     // it needs itself
    CHECK(term_fails("rows 0 0 n", "T(n+1,k)"));                   // a later row
    CHECK(term_fails("rows 0 0 n", "if(k%2=0,T(n,k+1),T(n,k-1))"));  // two that need each other
    CHECK(term_fails("rows 0 0 n", "n/2"));                        // not whole

    const auto row = [](const string &line) { return read_table_row(line); };
    const NativeSequence stirling = row("A008277,1,triangle,,rows 1 1 n 2001000,1,\"k*T(n-1,k)+T(n-1,k-1)\"");
    CHECK_EQUAL(stirling.id, 8277);
    CHECK_EQUAL(*stirling.largest, 2001000);
    for (ll n = 1; n <= 300; n++) CHECK(compute_native(stirling, n, no_limits) == term(8277, n));
    CHECK(fails([&] { compute_native(stirling, 2001001, no_limits); }));
    CHECK(fails([&] { row("A008277,1,triangle,,rows 1 1 n,1,\"k*T(n-1,k)+T(n-1,k-1)\""); }));  // without a largest n
    CHECK(fails([&] { row("A008277,1,triangle,proven,rows 1 1 n 9,,n"); }));
    CHECK(fails([&] { row("A008277,1,triangle,,rows 1 1 n 0,,n"); }));
    CHECK(!row("A002262,0,triangle,,rows 0 0 n,,k").list);
}

// Coefficients of power series in two variables, against recurrences and counts
void test_two_variables() {
    // The first terms also one by one, and all of them at once
    const auto terms_are = [](const string &layout, const string &formula, const vector<Num> &expected) {
        static constexpr size_t ALONE = 60;
        const NativeSequence sequence = triangle_sequence(layout, formula, 0);
        compare(sequence, {expected.begin(), expected.begin() + min(ALONE, expected.size())});
        const vector<Num> listed = sequence.list((ll)expected.size() - 1, no_limits);
        CHECK_EQUAL(listed.size(), expected.size());
        for (size_t i = 0; i < expected.size(); i++) CHECK_EQUAL(listed.at(i).to_string(), expected[i].to_string());
    };
    // rows n = 0, 1, 2, ... with k = 0 to n
    const auto rows_are = [&](const string &formula, const Table &entry, ll count) {
        vector<Num> expected;
        for (ll n = 0; n < count; n++)
            for (ll k = 0; k <= n; k++) expected.push_back(entry(n, k));
        terms_are("rows 0 0 n 5000", formula, expected);
    };
    // T(n,k) = a(n,k) T(n-1,k-1) + b(n,k) T(n-1,k), with T(0,0) = 1
    using Factor = function<ll(ll n, ll k)>;
    const auto from_recurrence = [](ll count, const Factor &a, const Factor &b) {
        vector<Row> rows{{1}};
        for (ll n = 1; n < count; n++) {
            rows.emplace_back((size_t)n + 1, 0);
            for (ll k = 0; k <= n; k++) {
                if (k > 0) rows.back()[k] = rows.back()[k] + Num(a(n, k)) * rows[n - 1][k - 1];
                if (k < n) rows.back()[k] = rows.back()[k] + Num(b(n, k)) * rows[n - 1][k];
            }
        }
        return [rows](ll n, ll k) { return rows[n][k]; };
    };
    const auto always = [](ll value) { return [value](ll, ll) { return value; }; };
    const Table pascal = from_recurrence(60, always(1), always(1));
    const Table subsets = from_recurrence(60, always(1), [](ll, ll k) { return k; });        // Stirling numbers of the second kind
    const Table cycles = from_recurrence(60, always(1), [](ll n, ll) { return 1 - n; });     // of the first kind, with signs
    rows_are("[x^n*y^k]1/(1-x-x*y)", pascal, 60);
    rows_are("n!/(n-k)!/k![x^0*y^0]1+x*y", pascal, 30);
    rows_are("n![x^n*y^k]exp(y*(exp(x)-1))", subsets, 60);
    rows_are("n![x^n*y^k](1+x)^y", cycles, 60);
    rows_are("n![x^n*y^(n-k)]exp((exp(x*y)-1)/y)", subsets, 20);

    // roots and equations: Narayana numbers, which are binomial(n,k) binomial(n,k-1) / n
    const auto narayana = [&](ll n, ll k) { return k == 0 ? Num(n == 0) : pascal(n, k) * pascal(n, k - 1) / Num(n); };
    rows_are("[x^n*y^k](1+x-x*y-sqrt((1-x-x*y)^2-4*x^2*y))/(2*x)", narayana, 40);
    rows_are("[x^n*y^k]solve(A=1+x*A*(A-1+y),1)", narayana, 40);

    // partitions of n into k parts, by the size of the largest
    const ll most = 30;
    vector<Row> partitions(most, Row(most, 0));
    partitions[0][0] = 1;
    for (ll part = 1; part < most; part++)
        for (ll n = part; n < most; n++)
            for (ll k = 1; k <= n; k++) partitions[n][k] = partitions[n][k] + partitions[n - part][k - 1];
    rows_are("[x^n*y^k]product(n=1,1/(1-y*x^n))", [&](ll n, ll k) { return partitions[n][k]; }, most);

    // longer rows than n: the ways to get k with n dice that have 0 to 3
    vector<Num> dice;
    for (Row row{1}; dice.size() < 500;) {
        dice.insert(dice.end(), row.begin(), row.end());
        Row next(row.size() + 3, 0);
        for (size_t i = 0; i < row.size(); i++)
            for (size_t j = 0; j < 4; j++) next[i + j] = next[i + j] + row[i];
        row = next;
    }
    terms_are("rows 0 0 3*n 5000", "[x^n*y^k]1/(1-x*(1+y+y^2+y^3))", dice);

    // arrays, with x y for y
    vector<Num> choices, powers;
    for (ll sum = 0; sum < 25; sum++)
        for (ll k = 0; k <= sum; k++) {
            choices.push_back(pascal(sum, k));
            powers.push_back(Num(big_pow(sum - k, k, no_limits)));
        }
    terms_are("up 0 0 5000", "[x^(n+k)*y^k]1/(1-x-x*y)", choices);
    terms_are("up 0 0 5000", "k![x^(n+k)*y^k]1/(1-x*exp(x*y))", powers);

    // together with other values, and with exponents below 0, for which it is 0
    rows_are("if(k=n,7,[x^(n-2)*y^k]1/(1-x-x*y))", [&](ll n, ll k) { return k == n ? Num(7) : k <= n - 2 ? pascal(n - 2, k) : Num(0); }, 20);
    // one term that is far out: 2^k binomial(n,k) in row 90
    const NativeSequence far = triangle_sequence("rows 0 0 n 5000", "[x^n*y^k]1/(1-x-2*x*y)", 0);
    Num expected = big_pow(2, 30, no_limits);
    for (ll i = 1; i <= 30; i++) expected = expected * Num(91 - i) / Num(i);
    CHECK_EQUAL(compute_native(far, 90 * 91 / 2 + 30, no_limits).to_string(), expected.to_string());
    CHECK(far.slow_alone);  // so that check_native doesn't calculate all rows for each of its samples
    CHECK(!triangle_sequence("rows 0 0 n 5000", "[x^k](1+x)^N", 0).slow_alone);

    const auto fails = [](const string &formula) {
        Limits few_digits(nullptr, 0, 1000);  // it gives up on a fraction only when that has too many
        try {
            compute_native(triangle_sequence("rows 0 0 n 5000", formula, 0), 7, few_digits);
        }
        catch (const exception &) {
            return true;
        }
        return false;
    };
    CHECK(!fails("[x^n*y^k]1/(1-x-x*y)"));
    CHECK(fails("[x^n*y^k]1/(1-x-y)"));             // the coefficients of x^n aren't polynomials
    CHECK(fails("[x^n*y^k]1/(x-x*y)"));             // no power series
    CHECK(fails("[x^n*y^k]1/2/(1-x-x*y)"));         // not whole
    CHECK(fails("(k-n-1)![x^n*y^k]1/(1-x-x*y)"));   // the factorial of a negative number
    CHECK(fails("[x^n]1/(1-x-x*y)"));               // y without an exponent
    for (const char *formula : {"[x^n*y^k]", "[x^n*z^k]x", "[y^n*x^k]x", "[x^n*y^]x", "[x^n*y^k]1/(1-x-x*", "[x^n*y^k]x+z",
                                "n[x^n*y^k]x", "n!*[x^n*y^k]x", "(n![x^n*y^k]x", "[x^n*y^k]numerator(1+x*y)", "[x^n*y^k]at(2*N,1/(1-x-x*y))"})
        CHECK(fails(formula));
}

// Entries of other triangles and arrays, and what is made from them, against matrices that are multiplied one row after the other
void test_other_triangles() {
    // some that are in no table: the entry n*n+k with different layouts, and a sequence that isn't a triangle
    map<int, NativeSequence> others;
    const FindSequence find = [&](int id) { return others.count(id) ? &others[id] : find_native(id); };
    const vector<string> shapes{"rows 0 0 n", "rows 2 1 n-1", "rows 0 1 n", "rows 1 0 floor(n/2)", "rows 1 floor((2*n+1)/5) n+4-n%4",
                                "rows 0 0 n*(n+1)/2", "rows 1 -n 2^(n%5)", "up 0 0", "down 1 0", "up 2 1"};
    for (size_t i = 0; i < shapes.size(); i++) others[900000 + (int)i] = triangle_sequence(shapes[i], "n*n+k+1000", (ll)i % 3);
    for (size_t i = 0; i < shapes.size(); i++) {
        const string name = "A" + std::to_string(900000 + i);
        Layout layout(shapes[i]);
        const EntryFormula entry(name + "(n,k)", find);
        vector<vector<char>> inside(40, vector<char>(80));
        for (ll index = 0; index < 150; index++) {
            const auto [n, k] = layout.entry(layout.locate(index, no_limits), no_limits);
            CHECK_EQUAL(*layout.index_of(n, k, no_limits), index);
            CHECK_EQUAL(entry.at(n, k, no_limits).to_string(), std::to_string(n * n + k + 1000));
            if (n < 40 && k >= -40 && k < 40) inside[(size_t)n][(size_t)k + 40] = 1;
        }
        for (ll n = 0; n < 5; n++)  // these rows are complete, but arrays go on to the right
            for (ll k = -40; k < (layout.by_antidiagonals() ? 5 : 40); k++)
                if (!inside[(size_t)n][(size_t)k + 40]) CHECK_EQUAL(entry.at(n, k, no_limits).to_string(), "0");
    }
    // far out, without the rows before it
    CHECK_EQUAL(EntryFormula("A007318(n,k)").at(1000000, 2, no_limits).to_string(), "499999500000");

    // the same as products of matrices: Pascal's triangle P and the Stirling numbers of the second kind S, which start with 1, 1
    static constexpr ll SIZE = 14;
    using Square = vector<vector<Num>>;
    Square p(SIZE, vector<Num>(SIZE)), s = p, one = p;
    for (ll n = 0; n < SIZE; n++) {
        one[n][n] = 1;
        for (ll k = 0; k <= n; k++) {
            p[n][k] = n == 0 || k == 0 ? Num(1) : p[n - 1][k] + p[n - 1][k - 1];
            s[n][k] = n == 0 ? Num(1) : Num(k + 1) * s[n - 1][k] + (k ? s[n - 1][k - 1] : Num(0));
        }
    }
    const auto times = [](const Square &a, const Square &b) {
        Square c(SIZE, vector<Num>(SIZE));
        for (ll n = 0; n < SIZE; n++)
            for (ll m = 0; m < SIZE; m++)
                for (ll k = 0; k < SIZE; k++) c[n][k] = c[n][k] + a[n][m] * b[m][k];
        return c;
    };
    const auto entries = [](const Square &a) {
        vector<Num> flat;
        for (ll n = 0; n < SIZE; n++) flat.insert(flat.end(), a[n].begin(), a[n].begin() + n + 1);
        return flat;
    };
    const auto made = [&](const string &formula) { return triangle_sequence("rows 0 0 n 500", formula, 0, {}, find); };
    compare(made("sum(m=k,n,A007318(n,m)*A008277(m+1,k+1))"), entries(times(p, s)));
    compare(made("sum(m=k,n,sum(j=m,n,A007318(n,j)*A008277(j+1,m+1))*A007318(m,k))"), entries(times(times(p, s), p)));
    const auto listed = [&](const string &formula) {  // for a recurrence
        const vector<Num> terms = made(formula).list(SIZE * (SIZE + 1) / 2 - 1, no_limits);
        Square a(SIZE, vector<Num>(SIZE));
        size_t index = 0;
        for (ll n = 0; n < SIZE; n++)
            for (ll k = 0; k <= n; k++) a[n][k] = terms[index++];
        return a;
    };
    // T from S T = 1, S T = P and T S = P
    CHECK(times(s, listed("(if(n=k,1,0)-sum(m=k,n-1,A008277(n+1,m+1)*T(m,k)))/A008277(n+1,n+1)")) == one);
    CHECK(times(s, listed("(A007318(n,k)-sum(m=k,n-1,A008277(n+1,m+1)*T(m,k)))/A008277(n+1,n+1)")) == p);
    CHECK(times(listed("(A007318(n,k)-sum(m=k+1,n,T(n,m)*A008277(m+1,k+1)))/A008277(k+1,k+1)"), s) == p);

    // what others need to know about it
    const NativeSequence mirror = read_table_row("A999999,0,triangle,,rows 0 0 n 99,,\"A007318(n,n-k)*A000045(k)\"", find);
    CHECK(mirror.sources == (vector<int>{45, 7318}));
    CHECK_EQUAL(mirror.layout, "rows 0 0 n 99");
    const auto fails = [&](const string &formula) {
        try {
            compute_native(made(formula), 7, no_limits);
        }
        catch (const exception &) {
            return true;
        }
        return false;
    };
    CHECK(!fails("A000045(k)"));
    CHECK(fails("A000045(n,k)"));       // not a triangle
    CHECK(fails("A999998(n,k)"));       // not native
    CHECK(fails("A007318(n,k,1)"));
    CHECK(fails("A007318(n,)"));
}

// Each entry from the known ones before it, so a wrong one only counts for those that need it
void test_known_entries() {
    const vector<Num> known{1, 1, 1, 1, 5, 1, 1, 6, 6, 1};  // Pascal's triangle with a 5 for the 2
    FromKnownEntries entries(Layout("rows 0 0 n"), EntryFormula("T(n-1,k)+T(n-1,k-1)"), known);
    CHECK(entries.has_entries());
    vector<string> found;
    for (ll i = 0; i < (ll)known.size(); i++) found.push_back(entries.at(i, no_limits).to_string());
    CHECK((found == vector<string>{"0", "1", "1", "1", "2", "1", "1", "6", "6", "1"}));
    CHECK_EQUAL(entries.entry(8, no_limits).n, 3);
    CHECK_EQUAL(entries.entry(8, no_limits).k, 2);
    const auto fails = [&](const string &formula) {
        FromKnownEntries wrong(Layout("rows 0 0 n"), EntryFormula(formula), known);
        try {
            wrong.at(4, no_limits);
        }
        catch (const EvalError &) {
            return true;
        }
        return false;
    };
    CHECK(fails("T(n,k)"));      // itself
    CHECK(fails("T(n+1,k)"));    // a later row
    CHECK(!fails("T(n,k+1)"));   // the entry to the right
    CHECK(!fails("binomial(n,k)"));
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{
        test_simple_arrays,  test_simple_rows, test_binomial_tables, test_polynomials,       test_derivatives,
        test_bell_transforms, test_permutations, test_permutations_with_gaps, test_orders_and_places, test_zigzag_numbers,
        test_blocks_and_parts, test_trees,      test_fractions,       test_wythoff_and_queens, test_searches_and_counts,
        test_layouts,        test_kinds_of_formulas, test_two_variables, test_other_triangles, test_known_entries};
    return run_part(tests, argc, argv);
}
