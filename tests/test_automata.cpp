// The cellular automata of CA-1, against direct calculations from their definitions: every cell of every row, by itself.
// The comparison with the published terms is in tools/check_native.cpp.
//
// usage: test_automata [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <array>
#include <bitset>
#include <map>
#include <set>

#include "native_checks.hpp"

namespace {

using Row = vector<char>;  // from left to right

// For a sequence where a term alone takes about as long as the list of all: the list, and a few terms alone
void check_list(int id, const vector<Num> &expected) {
    const NativeSequence &sequence = *find_native(id);
    const ll last = sequence.offset + (ll)expected.size() - 1;
    vector<Num> listed;
    if (sequence.list) listed = sequence.list(last, no_limits);
    else
        for (ll n = sequence.offset; n <= last; n++) listed.push_back(term(id, n));
    CHECK_EQUAL(listed.size(), expected.size());
    ll wrong = 0;
    for (size_t i = 0; i < min(listed.size(), expected.size()); i++) wrong += listed[i] != expected[i];
    if (wrong) cerr << a_number(id) << ": " << wrong << " wrong\n";
    CHECK_EQUAL(wrong, 0);
    for (size_t i = 0; i < expected.size(); i += expected.size() / 7 + 1)
        CHECK_EQUAL(term(id, sequence.offset + (ll)i).to_string(), expected[i].to_string());
}

// ---- elementary automata, cell by cell ----

// rows 0 to last of a rule, from one ON cell. Row n has the 2n + 1 cells around the middle.
vector<Row> rows_of(int rule, int last) {
    vector<Row> rows{{1}};
    char outside = 0;
    for (int n = 1; n <= last; n++) {
        const Row &above = rows.back();
        auto cell = [&](int i) { return i < 0 || i >= (int)above.size() ? outside : above[i]; };
        Row row(2 * n + 1);
        for (int i = 0; i < (int)row.size(); i++)  // place i is below place i - 1 of the shorter row above
            row[i] = rule >> (4 * cell(i - 2) + 2 * cell(i - 1) + cell(i)) & 1;
        outside = rule >> (7 * outside) & 1;
        rows.push_back(row);
    }
    return rows;
}

Row left_half(const Row &row) { return {row.begin(), row.begin() + (ll)row.size() / 2 + 1}; }
Row right_half(const Row &row) { return {row.begin() + (ll)row.size() / 2, row.end()}; }
ll count_on(const Row &row) { return count(row.begin(), row.end(), 1); }
ll count_off(const Row &row) { return count(row.begin(), row.end(), 0); }

Num in_binary(const Row &row) {
    BigInt value = 0;
    for (size_t i = 0; i < row.size(); i += 30) {
        ll chunk = 0, scale = 1;
        for (size_t j = i; j < min(i + 30, row.size()); j++) chunk = 2 * chunk + row[j], scale *= 2;
        value = value * scale + BigInt(chunk);
    }
    return Num(value);
}

void check_cells(int id, const vector<Row> &rows) {
    vector<Num> cells;
    for (const Row &row : rows) cells.insert(cells.end(), row.begin(), row.end());
    check_list(id, cells);
}

vector<Row> halves(const vector<Row> &rows, Row (*half)(const Row &)) {
    vector<Row> result;
    for (const Row &row : rows) result.push_back(half(row));
    return result;
}

void test_triangles() {
    constexpr int LAST = 140;  // the b-files go to row 120 at most
    for (auto [id, rule] : vector<pair<int, int>>{
             {70886, 90},  {70950, 30},  {71028, 50},  {71029, 22},  {71030, 54},  {71031, 62},  {71032, 86},
             {71034, 118}, {71035, 126}, {71036, 150}, {71037, 158}, {71038, 182}, {71040, 214}, {71041, 246},
             {75437, 110}, {75438, 60},  {75439, 102}})
        check_cells(id, rows_of(rule, LAST));
    for (auto [id, rule] : vector<pair<int, int>>{{70887, 110}, {71022, 70}, {71022, 198}, {71023, 78}, {71027, 230}})
        check_cells(id, halves(rows_of(rule, LAST), left_half));
    for (auto [id, rule] :
         vector<pair<int, int>>{{47999, 60}, {70909, 28}, {70909, 156}, {71024, 92}, {71025, 124}, {71026, 188}})
        check_cells(id, halves(rows_of(rule, LAST), right_half));
    // the other rules that are said to give the same triangle
    for (int rule : {18, 26, 82, 146, 154, 210, 218}) check_cells(70886, rows_of(rule, 40));
    for (int rule : {58, 114, 122, 178, 179, 186, 242, 250}) check_cells(71028, rows_of(rule, 40));
}

// far down, where a row has many words of 64 cells: some cells, each calculated alone
void test_far_cells() {
    constexpr int LAST = 1500;
    for (auto [id, rule] : vector<pair<int, int>>{{70950, 30}, {71031, 62}, {71036, 150}, {75437, 110}, {75439, 102}}) {
        const Row row = rows_of(rule, LAST).back();
        for (size_t i = 0; i < row.size(); i += 37)
            CHECK_EQUAL(term(id, (ll)LAST * LAST + (ll)i).to_string(), std::to_string(row[i]));
    }
    const vector<Row> rows = rows_of(124, LAST);
    for (ll i = 0; i <= LAST; i += 37)
        CHECK_EQUAL(term(71025, (ll)LAST * (LAST + 1) / 2 + i).to_string(), std::to_string(rows.back()[LAST + i]));
}

void test_numbers() {
    constexpr int LAST = 2100;  // all of the first 520 rows, then every 79th
    struct Reading {
        int id, rule;
        Num (*read)(const Row &row);
    };
    auto whole = [](const Row &row) { return in_binary(row); };
    auto left = [](const Row &row) { return in_binary(left_half(row)); };
    for (const Reading &r : vector<Reading>{
             {1317, 60, whole}, {38183, 90, whole}, {38184, 150, whole}, {38185, 150, left}, {6977, 230, left},
             {6978, 110, left},
             {6943, 60, [](const Row &row) {
                  string text;
                  for (char cell : right_half(row)) text += char('0' + cell);
                  return Num(text);
              }},
             {78176, 225, [](const Row &row) {
                  Row other = row;
                  for (char &cell : other) cell = !cell;
                  return in_binary(other);
              }}}) {
        const vector<Row> rows = rows_of(r.rule, LAST);
        const ll shift = r.id == 6978 ? 1 : 0;  // a(1) is row 0
        for (ll n = r.id == 78176 ? 1 : 0; n <= LAST; n += n < 520 ? 1 : 79)
            CHECK_EQUAL(term(r.id, n + shift).to_string(), r.read(rows[n]).to_string());
    }
}

// the counts in the rows of a rule, further than the b-files
void test_counts(int rule, int last, const vector<pair<int, Num (*)(const Row &row)>> &sequences) {
    vector<vector<Num>> expected(sequences.size());
    Row row(2 * last + 3), next(2 * last + 3);  // one more OFF cell on each side
    row[last + 1] = 1;
    for (int n = 0; n <= last; n++) {
        const Row cells(row.begin() + last + 1 - n, row.begin() + last + 2 + n);
        for (size_t i = 0; i < sequences.size(); i++) expected[i].push_back(sequences[i].second(cells));
        for (int i = max(last - n, 1); i <= min(last + 2 + n, 2 * last + 1); i++)
            next[i] = rule >> (4 * row[i - 1] + 2 * row[i] + row[i + 1]) & 1;
        row.swap(next);
    }
    for (size_t i = 0; i < sequences.size(); i++) check_list(sequences[i].first, expected[i]);
}

Num on(const Row &row) { return count_on(row); }
Num off(const Row &row) { return count_off(row); }
Num off_on_left(const Row &row) { return count_off(left_half(row)); }

void test_counts_of_30() {
    test_counts(30, 10100, {{70952, on}, {51023, [](const Row &row) -> Num { return row[row.size() / 2]; }}});
}
void test_counts_of_110() { test_counts(110, 10100, {{71049, on}, {71048, off_on_left}}); }
void test_counts_of_182() { test_counts(182, 10100, {{71055, off}}); }
void test_counts_of_150() { test_counts(150, 16500, {{71053, on}, {71052, off}}); }
void test_other_counts() {
    test_counts(22, 1100, {{71044, on}, {71043, off}});
    test_counts(90, 1100, {{71042, off}, {1316, on}});
    test_counts(126, 1100, {{71051, on}, {71050, off}});
    auto weight = [](ll n) { return (int)bitset<64>(n).count(); };
    check_function(1316, 51000, [&](ll n) -> Num { return 1LL << weight(n); });
    check_function(38573, 9000, [&](ll n) -> Num { return (1LL << weight(n)) - 1; });
    check_function(48883, 11000, [&](ll n) -> Num {
        ll power = 1;
        for (int i = 0; i < weight(n); i++) power *= 3;
        return power;
    });
}

// Far out, the recurrences in the entries (Peter J. Taylor for A071053, Benoit Cloitre for A071051)
void test_far_counts() {
    for (ll n = 123456789012345; n < 123456789012345 + 40; n++) {
        CHECK(term(71053, 2 * n) == term(71053, n));
        CHECK(term(71053, 2 * n + 1) == term(71053, n) + term(71053, n / 2) * 2);
        CHECK(term(71051, 2 * n + 1) == term(71051, n) + term(1316, n) * 2);
    }
    // and for A071049, a recurrence for Rule 110 from n = 2854 on (N. J. A. Sloane)
    const vector<Num> a = find_native(71049)->list(20000, no_limits);
    for (size_t n = 2854; n + 469 < a.size(); n++)
        CHECK(a[n + 469] == a[n + 256] + a[n + 240] + a[n + 229] + a[n + 213] - a[n + 453] - a[n + 16] - a[n]);
    // cells of a far row of Rule 150, from its number in binary
    const vector<ll> bits = to_base(term(38184, 50000).to_big(), 2, no_limits);
    for (ll i = 0; i <= 100000; i += 101) CHECK(term(71036, 50000LL * 50000 + i) == Num(i < (ll)bits.size() ? bits[i] : 0));
}

// ---- two rules at once ----

Row step(const Row &row, int rule) {  // with OFF cells around it, so two cells longer
    Row next(row.size() + 2);
    auto cell = [&](size_t i) { return i >= 2 && i - 2 < row.size() ? row[i - 2] : 0; };
    for (size_t i = 0; i < next.size(); i++) next[i] = rule >> (4 * cell(i) + 2 * cell(i + 1) + cell(i + 2)) & 1;
    return next;
}

Num both(int nineties, int others) {
    Row row{1};
    for (int i = 0; i < nineties; i++) row = step(row, 90);
    for (int i = 0; i < others; i++) row = step(row, 150);
    return in_binary(row);
}

void test_two_rules() {
    check_function(48709, 150, [](ll n) { return both((int)n, (int)n); });
    vector<Num> array;
    for (int sum = 0; sum < 40; sum++)
        for (int others = 0; others <= sum; others++) array.push_back(both(sum - others, others));
    check_terms(48710, array);
    // The rule numbers: runs the steps on every state of the cells, and reads the middle
    vector<pair<int, int>> steps{{0, 1}, {1, 0}};  // of Rule 150 and Rule 90
    for (int sum = 2; sum <= 6; sum++)
        for (int p = 1; p < sum; p++)
            if (gcd(p, sum) == 1) steps.push_back({p, sum - p});
    vector<Num> rules, conjugates;
    for (auto [p, q] : steps) {
        const int radius = p + q, cells = 2 * radius + 1;
        Row rule, conjugate;  // the state with all cells ON first
        for (int state = (1 << cells) - 1; state >= 0; state--) {
            Row row(cells);
            for (int i = 0; i < cells; i++) row[i] = state >> (cells - 1 - i) & 1;
            const char old = row[radius];
            for (int i = 0; i < p; i++) row = step(row, 150);
            for (int i = 0; i < q; i++) row = step(row, 90);
            rule.push_back(row[row.size() / 2]);
            conjugate.push_back(rule.back() != old);
        }
        rules.push_back(in_binary(rule)), conjugates.push_back(in_binary(conjugate));
    }
    check_terms(48705, rules);
    check_terms(48706, conjugates);
}

// ---- other automata on a line ----

void test_leftward() {
    BigInt x = 1;
    vector<Num> expected;
    for (int n = 0; n <= 1900; n++) {
        expected.push_back(Num(x));
        x = bitwise(bitwise(x, x * 2, BitOp::Or, no_limits), x / 2, BitOp::Xor, no_limits);
    }
    check_list(74890, expected);
}

void test_rhombus() {  // Pascal's rhombus itself, with last digits: T(n, k) is the sum of four terms above it
    constexpr int LAST = 600;
    vector<vector<int>> rows(LAST + 1);
    vector<Num> cells, counts;
    for (int n = 0; n <= LAST; n++) {
        auto entry = [&](int row, int column) {
            return row < 0 || column < 0 || column > 2 * row ? 0 : rows[row][column];
        };
        ll odd = 0;
        for (int k = 0; k <= 2 * n; k++) {
            rows[n].push_back(n == 0 ? 1 : (entry(n - 1, k) + entry(n - 1, k - 1) + entry(n - 1, k - 2) + entry(n - 2, k - 2)) % 10);
            odd += rows[n][k] % 2;
            if (n <= 100) cells.push_back(rows[n][k] % 2);
        }
        counts.push_back(odd);
    }
    check_list(59318, cells);
    check_list(59319, counts);
}

void test_right_edge() {
    vector<Num> runs;
    for (const Row &row : rows_of(30, 2000)) {
        ll run = 0;
        while (run < (ll)row.size() && row[row.size() - 1 - run]) run++;
        runs.push_back(run);
    }
    check_list(94603, runs);
    // the last n cells of the rows come back after the longest of the periods of the last n diagonals
    __int128 cells = 1, mask = 0;
    vector<ll> periods(55);  // of the last n cells
    for (ll row = 1; row <= 1 << 23; row++) {
        cells ^= cells << 1 | cells << 2;
        if (row & (row - 1)) continue;
        mask = 0;
        for (size_t n = 1; n < periods.size(); n++) {
            mask = 2 * mask + 1;
            if (periods[n] == 0 && ((cells ^ 1) & mask) == 0) periods[n] = row;
        }
    }
    ll longest = 0;
    for (ll n = 1; n < (ll)periods.size(); n++) {
        longest = max(longest, term(94605, n).small());
        CHECK_EQUAL(longest, periods[n]);
    }
    // the diagonals themselves, from the rows
    const vector<Row> rows = rows_of(30, 2300);
    for (int n = 1; n <= 24; n++) {
        const ll period = term(94605, n).small();
        auto cell = [&](ll row) { return rows[row][rows[row].size() - n]; };
        auto repeats = [&](ll p) {
            for (ll row = n; row + p <= 2300; row++)
                if (cell(row) != cell(row + p)) return false;
            return true;
        };
        CHECK(repeats(period));
        CHECK(period == 1 || !repeats(period / 2));
    }
}

void test_primes() {
    for (auto [id, rule] : vector<pair<int, int>>{
             {93510, 30}, {93511, 45}, {93512, 73}, {93513, 89}, {93514, 90}, {93516, 137}, {93517, 225}})
        check_search(id, 1, 6000, [rule = rule](ll k) {
            return (rule >> (4 * prime(k - 2) + 2 * prime(k - 1) + prime(k)) & 1) != 0;
        });
}

// every state of the 2n - 1 cells that the first n states of a cell depend on
set<vector<char>> blocks(int rule, int n) {
    set<vector<char>> found;
    vector<char> seen(size_t(1) << n);
    for (int state = 0; state < 1 << (2 * n - 1); state++) {
        int cells = state, code = 0;
        vector<char> block;
        for (int width = 2 * n - 1;; width -= 2) {
            block.push_back(cells >> (width / 2) & 1);
            code = 2 * code + block.back();
            if (width == 1) break;
            int next = 0;
            for (int i = 0; i + 2 < width; i++) next |= (rule >> (cells >> i & 7) & 1) << i;
            cells = next;
        }
        if (!seen[code]) seen[code] = 1, found.insert(block);
    }
    return found;
}
void test_blocks() {
    for (auto [id, rule] : vector<pair<int, int>>{{95950, 110}, {95951, 41}}) {
        set<vector<char>> shorter = blocks(rule, (int)find_native(id)->offset - 1);
        for (int n = (int)find_native(id)->offset; n <= 10; n++) {
            const set<vector<char>> possible = blocks(rule, n);
            ll excluded = 0;
            for (const vector<char> &start : shorter)
                for (char last : {0, 1}) {
                    vector<char> block = start;
                    block.push_back(last);
                    excluded += !possible.count(block) && shorter.count({block.begin() + 1, block.end()});
                }
            CHECK_EQUAL(term(id, n).to_string(), std::to_string(excluded));
            shorter = possible;
        }
    }
}

// ---- sequences that are also part of an automaton ----

void test_others() {
    set<ll> oblong;
    for (ll m = 0; m < 200; m++) oblong.insert(m * (m + 1));
    check_function(5369, 12000, [&](ll n) -> Num { return oblong.count(n) ? 1 : 0; });
    CHECK(term(5369, 2999999999LL * 3000000000) == Num(1));
    CHECK(term(5369, 2999999999LL * 3000000000 - 1) == Num(0));
    check_search(48645, 1, 1 << 17, [](ll n) { return bitset<64>(n).count() <= 2; });
    check_function(52551, 2100, [](ll n) { return Num(big_pow(2, n / 2 + 1, no_limits) - BigInt(1)); });
    check_function(65803, 3000, [](ll n) -> Num {
        const ll sigma = divisor_total(n, [](ll d) { return d * d; });
        return sigma % 2 * (sigma % 5);
    });
}

void test_sand_piles() {
    // the model itself: a grain falls from a column to the next one if that is at least two lower
    vector<Num> reached;
    for (int n = 1; n <= 45; n++) {
        set<vector<int>> seen{{n}};
        vector<vector<int>> left{{n}};
        while (!left.empty()) {
            const vector<int> pile = left.back();
            left.pop_back();
            for (size_t i = 0; i < pile.size(); i++) {
                vector<int> next = pile;
                if (i + 1 == pile.size()) next.push_back(0);
                if (next[i] - next[i + 1] < 2) continue;
                next[i]--, next[i + 1]++;
                if (seen.insert(next).second) left.push_back(next);
            }
        }
        reached.push_back((ll)seen.size());
    }
    check_terms(56219, reached);
    // the generating function from the outside in, one product after the other
    constexpr int LAST = 2100;
    vector<BigInt> sum(LAST + 1, 0), product(LAST + 1, 0);
    product[0] = 1;
    for (int k = 1; k * (k + 1) / 2 <= LAST; k++) {
        const int first = k * (k + 1) / 2;  // the sum only needs the product up to here
        vector<BigInt> next = product;
        for (int i = k; i <= LAST - first; i++) next[i] += next[i - k];
        for (int i = 1; i <= LAST - first; i++) next[i] += product[i - 1];
        product = next;
        for (int i = 0; i <= LAST - first; i++) sum[first + i] += product[i];
    }
    check_list(56219, {sum.begin() + 1, sum.end()});
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_triangles, test_far_cells, test_numbers, test_counts_of_30, test_counts_of_110,
                                   test_counts_of_182, test_counts_of_150, test_other_counts, test_far_counts,
                                   test_two_rules, test_leftward, test_rhombus, test_right_edge, test_primes,
                                   test_blocks, test_others, test_sand_piles};
    return run_part(tests, argc, argv);
}
