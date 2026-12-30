// More about one-dimensional cellular automata (automaton_steps.cpp, automaton_rows.cpp and the rings of automaton_cycles.cpp),
// against direct calculations from their definitions: every cell of every row, by itself.
// The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_automaton_rows [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <array>
#include <map>
#include <set>

#include "rows_cell_by_cell.hpp"

namespace {

// a(offset), ..., a(last)
void check(int id, ll last, const function<Num(ll n)> &definition) {
    vector<Num> expected;
    for (ll n = find_native(id)->offset; n <= last; n++) expected.push_back(definition(n));
    check_all_terms(id, expected);
}

// ---- one step on the digits of a number ----

int digit(ll x, int place) { return place >= 0 && place < 63 ? (int)(x >> place & 1) : 0; }

// One step of a rule. The cells of the result start "below" places to the right of the digits of x.
ll step(int rule, ll x, int below) {
    ll result = 0;
    for (int place = -below; place < 60; place++) {
        const int cell = rule >> (4 * digit(x, place + 1) + 2 * digit(x, place) + digit(x, place - 1)) & 1;
        result |= (ll)cell << (place + below);
    }
    return result;
}

// small numbers, and some large ones
void check_step(int id, const function<ll(ll n)> &definition) {
    check(id, 40000, definition);
    for (ll n = 1000003; n < (1LL << 58); n = n * 7 + 12345) CHECK_EQUAL(term(id, n).to_string(), std::to_string(definition(n)));
}

void test_steps() {
    for (auto [id, rule, below] : vector<array<int, 3>>{{161903, 110, 0}, {269160, 30, 1}, {269161, 86, 1}, {269173, 126, 1},
                                                        {269174, 124, 1}, {292680, 6, 1}, {292681, 6, 0}, {292682, 230, 0},
                                                        {387312, 30, 0}, {396059, 90, 0}})
        check_step(id, [rule = rule, below = below](ll n) { return step(rule, n, below); });
}

void test_rules_from_n() {
    check_step(352528, [](ll n) {  // the new cell is where the right one of the three is
        ll result = 0;
        for (int place = 0; place < 60; place++)
            result |= (ll)(2 * n % 256 >> (4 * digit(n, place + 2) + 2 * digit(n, place + 1) + digit(n, place)) & 1) << place;
        return result;
    });
    check_step(356215, [](ll n) {
        ll result = 0;
        for (int place = 0; place < 60; place++) result |= (ll)(2 * n % 16 >> (2 * digit(n, place + 1) + digit(n, place)) & 1) << place;
        return result;
    });
    check_step(356195, [](ll n) {  // is 2^w in 2n, for the w ones from this place on?
        ll result = 0;
        for (int place = 0; place < 60; place++) {
            int ones = 0;
            for (int i = place; i < 60; i++) ones += digit(n, i);
            result |= (ll)digit(2 * n, ones) << place;
        }
        return result;
    });
    check_function(202857, 20000, [](ll n) {
        ll result = 0;
        for (int place = -2; place < 40; place++) {
            int ones = 0;
            for (int i = place - 2; i <= place + 2; i++) ones += digit(n, i);
            result |= (ll)(ones == 2 || ones == 4) << (place + 2);
        }
        while (result && result % 2 == 0) result /= 2;
        return result;
    });
    check_function(268669, 80000, [](ll n) {
        while (true) {  // long division by x + 1
            ll rest = n, quotient = 0;
            for (int place = 20; place > 0; place--)
                if (rest >> place & 1) rest ^= 3LL << (place - 1), quotient |= 1LL << (place - 1);
            if (rest) return n;
            n = quotient;
        }
    });
    check(332464, 10000, [](ll n) { return step(124, divisor_total(n, [](ll d) { return d; }), 1); });
    check(208148, 60, [](ll n) {
        BigInt product = 1;
        for (ll i = 0; i < 3 * n - 2; i++) product = product * n;
        return Num(product);
    });
}

// Rule 30 makes a number at least twice as large, so all predecessors of small numbers are small too.
void test_before_rule_30() {
    const ll bound = 80000;
    vector<ll> before(bound + 1, -1);
    for (ll x = 0; x <= bound; x++) {
        const ll y = step(30, x, 1);
        if (y > bound) continue;
        CHECK(before[y] < 0);
        before[y] = x;
    }
    check(269162, bound, [&](ll n) { return max(before[n], 0LL); });
    auto oldest = [&](ll n) {
        ll steps = 0;
        for (; n && before[n] >= 0; steps++) n = before[n];
        return pair{n, steps};
    };
    check(269165, bound, [&](ll n) { return oldest(n).first; });
    check(269166, bound, [&](ll n) { return oldest(n).second; });
    check_all_up_to(269163, bound, [&](ll n) { return before[n] >= 0; }, 0);
    check_all_up_to(269164, bound, [&](ll n) { return before[n] < 0; });
}

void test_other_predecessors() {
    const ll bound = 60000;
    vector<ll> of_124(bound + 1), of_110(bound + 1);
    for (ll x = 0; x <= bound; x++) {
        const ll y = step(124, x, 1), z = step(110, x, 0);
        if (y <= bound) of_124[y]++;
        if (z <= bound) of_110[z]++;
    }
    check(269175, bound, [&](ll n) { return of_124[n]; });
    check_all_up_to(269176, bound, [&](ll n) { return of_124[n] == 0; });
    check_all_up_to(269177, bound, [&](ll n) { return of_124[n] > 0; }, 0);
    check_all_up_to(269178, bound, [&](ll n) { return of_124[n] == 1; }, 0);
    check_all_up_to(186083, bound, [&](ll n) { return of_110[n] > 0; }, 0);
}

// A335061: the triangle of exclusive ors has the same digits along its three sides, around it
void test_turning_triangles() {
    vector<Num> expected;
    for (int size = 1; size <= 17; size++)
        for (ll n = 0; n < 1LL << size; n++) {
            Row row, right, left;
            for (int place = size - 1; place >= 0; place--) row.push_back((char)digit(n, place));
            const Row first = row;
            while (!row.empty()) {
                left.push_back(row.front()), right.push_back(row.back());
                Row next;
                for (size_t i = 1; i < row.size(); i++) next.push_back(row[i - 1] ^ row[i]);
                row = next;
            }
            reverse(left.begin(), left.end());  // from the bottom to the top
            if (first == right && first == left) expected.push_back(n);
        }
    check_all_terms(335061, expected);
}

// ---- Rule 30 ----

constexpr int LAST = 1100;  // the b-files of many go to row 1000 or 1024

char cell(const Row &row, ll place) { return place >= 0 && place < (ll)row.size() ? row[place] : 0; }

vector<ll> runs_of(const Row &row) {
    vector<ll> runs;
    for (size_t i = 0; i < row.size(); i++)
        if (i && row[i] == row[i - 1]) runs.back()++;
        else runs.push_back(1);
    return runs;
}

void test_columns() {
    const int last = 3000;
    const vector<Row> rows = rows_of(30, last);  // the middle of row n is in place n
    check(226474, last, [&](ll n) { return !cell(rows[n], n); });
    check(328101, last, [&](ll n) { return cell(rows[n], n + 1); });
    check(328100, last, [&](ll n) { return cell(rows[n], n + 2); });
    check(328102, last, [&](ll n) { return cell(rows[n], n - 1); });
    check(327974, last, [&](ll n) { return cell(rows[n], n) != cell(rows[n - 1], n - 1); });
    Row middle;
    vector<Num> on, off, on_distances, off_distances;
    for (int n = 0; n <= last; n++) {
        middle.push_back(rows[n][n]);
        vector<Num> &places = rows[n][n] ? on : off, &distances = rows[n][n] ? on_distances : off_distances;
        if (!places.empty()) distances.push_back(Num(n) - places.back());
        places.push_back(n);
    }
    check_all_terms(327984, on), check_all_terms(327985, off);
    check_all_terms(327981, on_distances), check_all_terms(327980, off_distances);
    vector<Num> runs;
    for (ll run : runs_of(middle)) runs.push_back(run);
    runs.pop_back();  // it goes on
    check_all_terms(327983, runs);
    // A365254: 0.110111... in binary, by doubling decimal digits from the last binary one
    vector<int> digits(1200);
    for (int n = last; n >= 0; n--) {  // (value + cell) / 2
        int rest = middle[n];
        for (int &d : digits) d += 10 * rest, rest = d % 2, d /= 2;
    }
    check(365254, 880, [&](ll n) { return digits[n]; });
}

void test_runs() {
    const vector<Row> rows = rows_of(30, LAST);
    vector<Num> all;
    vector<vector<ll>> runs;
    for (const Row &row : rows) runs.push_back(runs_of(row));
    for (int n = 0; n <= 200; n++) all.insert(all.end(), runs[n].begin(), runs[n].end());
    check_all_terms(226481, all);
    check(226482, LAST, [&](ll n) { return (ll)runs[n].size(); });
    check(110266, LAST, [&](ll n) { return ((ll)runs[n - 1].size() + 1) / 2; });
    check(319611, LAST, [&](ll n) { return ((ll)runs[n].size() - 1) / 2; });
    check(100053, LAST, [&](ll n) {
        ll longest = 0;
        for (size_t i = 1; i < runs[n].size(); i += 2) longest = max(longest, runs[n][i]);
        return longest;
    });
    vector<Num> spaces;
    for (const Row &row : rows_of(18, 1100)) {
        const vector<ll> all_runs = runs_of(row);
        for (size_t i = 1; i < all_runs.size(); i += 2) spaces.push_back(all_runs[i]);
    }
    check_all_terms(185587, spaces);
}

string text_of(const Row &row, size_t from = 0) {
    string text;
    for (size_t i = from; i < row.size(); i++) text += row[i] ? '1' : '0';
    const size_t first = text.find('1');
    return first == string::npos ? "0" : text.substr(first);
}

Row compared(const Row &a, const Row &b) {  // b may be shorter, with the same middle
    Row result = a;
    const size_t start = (a.size() - b.size()) / 2;
    for (size_t i = 0; i < b.size(); i++) result[start + i] ^= b[i];
    return result;
}

void test_comparisons() {
    const vector<Row> rows = rows_of(30, LAST), of_86 = rows_of(86, LAST), of_150 = rows_of(150, LAST), of_124 = rows_of(124, LAST);
    check(327971, LAST, [&](ll n) { return in_binary(compared(rows[n], of_86[n])); });
    check(327972, LAST, [&](ll n) { return in_binary(compared(rows[n], of_150[n])); });
    check(328103, LAST, [&](ll n) { return in_binary(compared(rows[n], of_124[n])); });
    check(327973, LAST, [&](ll n) { return in_binary(compared(rows[n], rows[n - 1])); });
    check(327976, LAST, [&](ll n) { return in_binary(compared(rows[n], of_86[n - 1])); });
    check(328106, LAST, [&](ll n) { return count_on(compared(rows[n], of_86[n])); });
    check(328109, LAST, [&](ll n) { return count_on(compared(rows[n], of_124[n])); });
    check(328107, LAST, [&](ll n) { return count_on(compared(rows[n], rows[n - 1])); });
    check(328108, LAST, [&](ll n) { return count_on(compared(rows[n], of_86[n - 1])); });
    auto with_left = [&](ll n) {
        Row row(rows[n].size() + 1);
        for (size_t i = 0; i < row.size(); i++) row[i] = cell(rows[n], (ll)i) || cell(rows[n], (ll)i - 1);
        return row;
    };
    check(328104, LAST, [&](ll n) { return in_binary(with_left(n)); });
    check(328105, LAST, [&](ll n) { return count_on(with_left(n)); });
    check(245549, LAST, [&](ll n) { return Num(text_of(rows[n])); });
}

// Diagonal p from the left has the cells in place p of every row that has one, and from the right those in place 2n - p.
void test_diagonal_tables() {
    const vector<Row> rows = rows_of(30, 300);
    vector<Num> from_right, from_left;
    for (int sum = 0; sum < 180; sum++)
        for (int k = 0; k <= sum; k++) {
            const int p = sum - k, row = (p + 1) / 2 + k;
            from_right.push_back(rows[row][2 * row - p]), from_left.push_back(rows[row][p]);
        }
    check_all_terms(363343, from_right), check_all_terms(363344, from_left);
}

void test_left_diagonals() {
    const int last = 3500;
    const vector<Row> rows = rows_of(30, last);
    vector<Num> periods, transients, periodic, before;
    for (int p = 0; p < 1050; p++) {
        Row cells;
        for (int row = (p + 1) / 2; row <= last; row++) cells.push_back(rows[row][p]);
        const ll size = (ll)cells.size();
        auto start_of = [&](ll period) {  // from where on it repeats, up to the last row here
            ll start = size - period;
            while (start > 0 && cells[start - 1] == cells[start - 1 + period]) start--;
            return start;
        };
        ll period = 1;
        while (start_of(period) > size / 2) period++;
        const ll start = start_of(period);
        periods.push_back(period), transients.push_back(start);
        periodic.push_back(in_binary({cells.begin() + start, cells.begin() + start + period}));
        before.push_back(start ? in_binary({cells.begin(), cells.begin() + start}) : Num(-1));
    }
    check_all_terms(363345, periods), check_all_terms(363346, transients);
    check_all_terms(364240, periodic), check_all_terms(364241, before);
}

void test_right_diagonals() {
    const int last = 4500;
    const vector<Row> rows = rows_of(30, last);
    vector<Num> as_digits, as_numbers;
    for (int p = 0; p < 20; p++) {
        Row cells;
        for (int row = (p + 1) / 2; row <= last; row++) cells.push_back(rows[row][2 * row - p]);
        size_t period = 1;
        while (!equal(cells.begin() + (ll)period, cells.end(), cells.begin())) period++;
        CHECK(2 * period < cells.size());
        const Row one{cells.begin(), cells.begin() + (ll)period};
        as_digits.push_back(Num(text_of(one))), as_numbers.push_back(in_binary(one));
    }
    check_all_terms(364773, as_digits), check_all_terms(364774, as_numbers);
}

// ---- other automata ----

void test_additive_rules() {
    // Rule 90 with cells only on one side, and one that is always OFF at the edge
    Row row(1300);
    row[1] = 1;  // place 0 is the edge
    vector<Num> one_sided;
    for (int n = 0; n <= 600; n++) {
        one_sided.push_back(in_binary({row.rend() - n - 2, row.rend() - 1}));  // the cell at the edge is the last digit
        Row next(row.size());
        for (size_t i = 1; i + 1 < row.size(); i++) next[i] = row[i - 1] ^ row[i + 1];
        row = next;
    }
    check_all_terms(245191, one_sided);
    const vector<Row> of_150 = rows_of(150, 600);
    check(118110, 600, [&](ll n) { return Num(text_of(of_150[n])); });
    // A101692: the sum of 2^k binomial(2n + 2, k) mod 2, for k up to n
    vector<vector<char>> pascal{{1}};
    while (pascal.size() < 1300) {
        const vector<char> &above = pascal.back();
        vector<char> next(above.size() + 1, 1);
        for (size_t i = 1; i < above.size(); i++) next[i] = above[i - 1] ^ above[i];
        pascal.push_back(next);
    }
    check(101692, 600, [&](ll n) {
        const vector<char> &binomials = pascal[2 * n + 2];
        Row highest_first(binomials.begin(), binomials.begin() + n + 1);
        reverse(highest_first.begin(), highest_first.end());
        return in_binary(highest_first);
    });
    // A253091: (1 + 2x)^n modulo 3
    vector<int> power{1};
    vector<Num> forward, backward;
    for (int n = 0; n <= 300; n++) {
        string text;
        for (int c : power) text += (char)('0' + c);
        forward.push_back(Num(text));
        backward.push_back(Num(string(text.rbegin(), text.rend())));
        vector<int> next(power.size() + 1);
        for (size_t i = 0; i < power.size(); i++) next[i] = (next[i] + power[i]) % 3, next[i + 1] = (next[i + 1] + 2 * power[i]) % 3;
        power = next;
    }
    check_all_terms(253091, forward), check_all_terms(255285, backward);
}

// Row n of an automaton where the pattern grows by "side" cells on both sides, from the two rows before it. The function gets
// the place of a cell from the middle.
vector<Row> any_rows(int last, int side, const function<bool(const function<int(int)> &above, const function<int(int)> &two_above, int place)> &rule) {
    vector<Row> rows{{1}};
    for (int n = 1; n <= last; n++) {
        auto above = [&](int place) { return (int)cell(rows[n - 1], place + side * (n - 1)); };
        auto two_above = [&](int place) { return n > 1 ? (int)cell(rows[n - 2], place + side * (n - 2)) : 0; };
        Row row;
        for (int place = -side * n; place <= side * n; place++) row.push_back(rule(above, two_above, place));
        rows.push_back(row);
    }
    return rows;
}

void test_reversible() {
    const vector<Row> three = any_rows(LAST, 1, [](auto &a, auto &b, int x) { return (a(x - 1) + a(x) + a(x + 1) + b(x)) % 2; });
    check(284209, LAST, [&](ll n) { return in_binary(three[n]); });
    check(284208, LAST, [&](ll n) { return Num(text_of(three[n])); });
    const vector<Row> two = any_rows(LAST, 1, [](auto &a, auto &b, int x) { return (a(x - 1) + a(x) + b(x)) % 2; });
    check(283324, LAST, [&](ll n) { return count_on(two[n]); });
    check(284234, LAST, [&](ll n) { return in_binary(two[n]); });
    check(284232, LAST, [&](ll n) { return Num(text_of(two[n])); });
    // RCA(1), which is A101625 in binary: the digit in place 2k is binomial(n - k, k) modulo 2, by Pascal's rule
    vector<Row> pascal{{1}};
    for (int n = 1; n <= LAST; n++) {
        Row next(n + 1);
        for (int k = 0; k <= n; k++) next[k] = cell(pascal[n - 1], k) ^ cell(pascal[n - 1], k - 1);
        pascal.push_back(next);
    }
    check(284247, LAST, [&](ll n) {
        Row digits;
        for (ll k = n / 2; k >= 0; k--) digits.push_back(cell(pascal[n - k], k)), digits.push_back(0);
        digits.pop_back();
        return Num(text_of(digits));
    });
}

void test_code_10() {
    const vector<Row> rows = any_rows(LAST, 2, [](auto &a, auto &, int x) {
        const int sum = a(x - 2) + a(x - 1) + a(x) + a(x + 1) + a(x + 2);
        return sum == 1 || sum == 3;
    });
    check(393632, LAST, [&](ll n) {
        ll off = 0;
        while (!cell(rows[n], 2 * n + off)) off++;
        return max(2 * off - 1, 0LL);
    });
    vector<Num> cells;
    for (int n = 0; n <= 90; n++) cells.insert(cells.end(), rows[n].begin(), rows[n].end());
    check_all_terms(393631, cells);
}

void test_other_rules() {
    // A309441: rule 4124 for the four cells A, B, C and D above a new one, which is between B and C. Places count halves.
    vector<set<int>> honeycomb{{0}};
    for (int n = 1; n <= LAST; n++) {
        const set<int> &above = honeycomb.back();
        set<int> next;
        for (int place = -3 * n; place <= 3 * n; place++)
            if ((place + n) % 2 == 0) {
                const int code = 8 * (int)above.count(place - 3) + 4 * (int)above.count(place - 1) + 2 * (int)above.count(place + 1) +
                                 (int)above.count(place + 3);
                if (4124 >> code & 1) next.insert(place);
            }
        honeycomb.push_back(next);
    }
    check(309441, LAST, [&](ll n) { return (ll)honeycomb[n].size(); });
    // A263175: an ON cell stays in an even place with 0 or 2 neighbors, and in an odd one with exactly one
    const vector<Row> rows = any_rows(LAST, 1, [](auto &a, auto &, int x) {
        const int neighbors = a(x - 1) + a(x + 1);
        if (!a(x)) return neighbors == 1;
        return x % 2 ? neighbors == 1 : neighbors != 1;
    });
    check(263175, LAST, [&](ll n) { return count_on(rows[n]); });
    // A323179: the sum of the three cells above, where Rule 30 turns a cell ON
    vector<Num> numbers;
    vector<ll> above{1};
    for (const Row &row : rows_of(30, 45)) {
        if (row.size() > 1) {
            vector<ll> next(row.size());
            for (ll i = 0; i < (ll)row.size(); i++)
                for (ll j = i - 2; j <= i; j++)
                    if (row[i] && j >= 0 && j < (ll)above.size()) next[i] += above[j];
            above = next;
        }
        for (ll value : above) numbers.push_back(value);
    }
    check_all_terms(323179, numbers);
}

// A300997: each cell gives half of its mass, rounded down, to the one on its right, all at the same time
void test_mass() {
    check(300997, 250, [](ll n) {
        map<int, ll> mass{{0, n}};
        for (ll steps = 0;; steps++) {
            map<int, ll> next;
            for (auto [place, m] : mass) next[place] += m - m / 2, next[place + 1] += m / 2;
            for (auto i = next.begin(); i != next.end();) i = i->second ? std::next(i) : next.erase(i);
            if (next == mass) return steps;
            mass = next;
        }
    });
}

// A359303: 01 and 10 are swapped inside of 110 and 011, unless two want to go to the same cell
void test_diffusion() {
    const int last = 1100, middle = last + 10;
    Row cells(2 * middle);
    fill(cells.begin(), cells.begin() + middle, 1);
    vector<Num> all, right, left;
    for (int n = 0; n <= last; n++) {
        auto number = [](auto first, auto end) { return in_binary(Row(first, end)); };  // from the highest digit on
        right.push_back(number(cells.rbegin(), cells.rbegin() + middle));
        Row off(cells.begin(), cells.begin() + middle);
        for (char &c : off) c = !c;
        left.push_back(in_binary(off));
        const ll first_off = find(cells.begin(), cells.end(), 0) - cells.begin();
        if (n) all.push_back(number(cells.rbegin(), cells.rend() - first_off - 1));
        vector<int> arriving(cells.size()), goes_to(cells.size());
        for (int i = 1; i + 1 < (int)cells.size(); i++) {
            goes_to[i] = i;
            if (cells[i] && cells[i - 1] && !cells[i + 1]) goes_to[i] = i + 1;
            if (cells[i] && !cells[i - 1] && cells[i + 1]) goes_to[i] = i - 1;
            if (goes_to[i] != i) arriving[goes_to[i]]++;
        }
        Row next = cells;
        for (int i = 1; i + 1 < (int)cells.size(); i++)
            if (goes_to[i] != i && arriving[goes_to[i]] == 1) next[i] = 0, next[goes_to[i]] = 1;
        cells = next;
    }
    check_all_terms(359303, all), check_all_terms(360141, right), check_all_terms(360142, left);
}

void test_even_becomes_zero() {
    map<pair<int, int>, Num> cells{{{0, 0}, 1}};
    vector<Num> sums;
    for (int stage = 0; stage <= 45; stage++) {
        Num sum = 0;
        map<pair<int, int>, Num> next;
        for (const auto &[place, value] : cells) {
            sum = sum + value;
            for (auto [down, right] : vector<pair<int, int>>{{0, 0}, {1, 0}, {-1, 0}, {0, 1}, {0, -1}}) {
                Num &other = next[{place.first + down, place.second + right}];
                other = other + value;
            }
        }
        sums.push_back(sum);
        cells.clear();
        for (const auto &[place, value] : next)
            if (value.is_odd()) cells[place] = value;
    }
    check_all_terms(323110, sums);
}

// A138276 and A138277: Rule 150 on a tree where every node has 3 or 4 neighbors, node by node
void check_tree(int id, size_t degree, int last) {
    vector<int> parent{-1};
    vector<vector<int>> neighbors(1);
    size_t start = 0;
    for (int depth = 0; depth < last; depth++) {
        const size_t end = parent.size();
        for (size_t node = start; node < end; node++)
            while (neighbors[node].size() < degree) {
                neighbors[node].push_back((int)parent.size());
                neighbors.push_back({(int)node});
                parent.push_back((int)node);
            }
        start = end;
    }
    vector<char> on(parent.size());
    on[0] = 1;
    vector<Num> counts;
    for (int stage = 0; stage <= last; stage++) {
        counts.push_back(count(on.begin(), on.end(), 1));
        vector<char> next = on;
        for (size_t node = 0; node < on.size(); node++)
            for (int other : neighbors[node]) next[node] ^= on[other];
        on = next;
    }
    check_all_terms(id, counts);
}

void test_tree() {
    check_tree(138276, 3, 17);
    check_tree(138277, 4, 13);
}

// ---- rings ----

// how many steps there are before the states repeat, and how long the period is
pair<ll, ll> cycle_from_one_cell(int rule, int size) {
    Row row(size);
    row[size / 2] = 1;
    map<Row, ll> seen;
    for (ll steps = 0;; steps++) {
        const auto [found, is_new] = seen.insert({row, steps});
        if (!is_new) return {found->second, steps - found->second};
        Row next(size);
        for (int i = 0; i < size; i++) next[i] = rule >> (4 * row[(i + size - 1) % size] + 2 * row[i] + row[(i + 1) % size]) & 1;
        row = next;
    }
}

void test_rings() {
    for (auto [id, rule, last] : vector<array<int, 3>>{{180001, 110, 140}, {174444, 22, 45}, {334501, 190, 130}, {334504, 26, 40},
                                                       {334506, 161, 40}, {334507, 122, 40}, {334509, 41, 40}, {334510, 73, 40},
                                                       {334511, 9, 60}, {334512, 105, 30}, {334513, 25, 40}, {334514, 107, 40}})
        check(id, last, [rule = rule](ll n) { return cycle_from_one_cell(rule, (int)n).second; });
    check(367054, 40, [](ll n) { return cycle_from_one_cell(161, (int)n).first; });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_steps,          test_rules_from_n, test_before_rule_30,  test_other_predecessors,
                                   test_turning_triangles, test_columns,   test_runs,            test_comparisons,
                                   test_diagonal_tables, test_left_diagonals, test_right_diagonals, test_additive_rules,
                                   test_reversible,     test_code_10,      test_other_rules,     test_mass,
                                   test_diffusion,      test_even_becomes_zero, test_tree,       test_rings};
    return run_part(tests, argc, argv);
}
