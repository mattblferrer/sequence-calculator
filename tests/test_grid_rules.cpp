// The rules for arrays of numbers in src/native/grids.cpp, against all arrays, one by one, with the condition written in C++.
//
// usage: test_grid_rules [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <functional>
#include <set>
#include <sstream>

#include "native/grids.hpp"
#include "native_checks.hpp"

namespace {

struct Array {
    int rows, columns;
    vector<int> cells;
    int at(int r, int c) const { return cells[(size_t)(r * columns + c)]; }
    bool inside(int r, int c) const { return r >= 0 && r < rows && c >= 0 && c < columns; }
};

// How many conditions of the array don't hold?
using Failures = function<int(const Array &)>;
// Does it hold for the element x with these neighbors?
using Around = function<bool(int x, const vector<int> &neighbors)>;
using Offsets = vector<pair<int, int>>;

const Offsets H{{0, -1}, {0, 1}}, V{{-1, 0}, {1, 0}}, D{{-1, -1}, {1, 1}}, A{{-1, 1}, {1, -1}};
const Offsets KNIGHT{{-2, -1}, {-2, 1}, {-1, -2}, {-1, 2}, {1, -2}, {1, 2}, {2, -1}, {2, 1}};
Offsets operator+(Offsets a, const Offsets &b) {
    a.insert(a.end(), b.begin(), b.end());
    return a;
}

Failures each(const Offsets &offsets, const Around &holds) {
    return [=](const Array &a) {
        int failures = 0;
        for (int r = 0; r < a.rows; r++)
            for (int c = 0; c < a.columns; c++) {
                vector<int> neighbors;
                for (const auto &[dr, dc] : offsets)
                    if (a.inside(r + dr, c + dc)) neighbors.push_back(a.at(r + dr, c + dc));
                failures += !holds(a.at(r, c), neighbors);
            }
        return failures;
    };
}

Failures block(int rows, int columns, const function<bool(const vector<int> &)> &holds) {
    return [=](const Array &a) {
        int failures = 0;
        for (int r = 0; r + rows <= a.rows; r++)
            for (int c = 0; c + columns <= a.columns; c++) {
                vector<int> cells;
                for (int i = 0; i < rows * columns; i++) cells.push_back(a.at(r + i / columns, c + i % columns));
                failures += !holds(cells);
            }
        return failures;
    };
}

ll count_equal(int x, const vector<int> &neighbors) { return count(neighbors.begin(), neighbors.end(), x); }

struct Values {
    int least, most;
    bool in_order = false, first_is_least = false;
};

// All arrays of this size, with the number of failures that is allowed
ll count_arrays(int rows, int columns, const Values &values, const Failures &failures, int least_failures = 0, int most_failures = 0) {
    Array a{rows, columns, vector<int>((size_t)(rows * columns), values.least)};
    ll found = 0;
    while (true) {
        bool possible = !values.first_is_least || a.cells[0] == values.least;
        if (values.in_order) {
            int next = values.least;
            for (int x : a.cells) {
                possible &= x <= next;
                if (x == next) next++;
            }
        }
        if (possible) {
            const int failed = failures(a);
            found += failed >= least_failures && failed <= most_failures;
        }
        size_t i = 0;
        while (i < a.cells.size() && a.cells[i] == values.most) a.cells[i++] = values.least;
        if (i == a.cells.size()) return found;
        a.cells[i]++;
    }
}

struct Example {
    string rule;  // without the size
    Values values;
    Failures failures;
    int most_cells, least_failures = 0, most_failures = 0;
};

// With 1, 2, ... columns, each for as many rows as the direct calculation can do, and the same for T(n,k)
void check_example(const Example &example) {
    ll cells = 0;
    vector<Num> table;
    auto expected = [&](int rows, int columns) {
        return count_arrays(rows, columns, example.values, example.failures, example.least_failures, example.most_failures);
    };
    for (int columns = 1; columns <= example.most_cells; columns++) {
        const string size = "columns=" + to_string(columns) + ";rows=n;";
        const NativeSequence sequence = grid_sequence(0, 1, 100, size + example.rule);
        const NativeSequence turned = grid_sequence(0, 1, 100, "rows=" + to_string(columns) + ";columns=n;" + example.rule);
        const int last = example.most_cells / columns;
        const vector<Num> list = sequence.list(last, no_limits), turned_list = turned.list(last, no_limits);
        for (int n = 1; n <= last; n++) {
            const string right = Num(expected(n, columns)).to_string();
            if (list[(size_t)n - 1].to_string() != right) cerr << size << example.rule << " at n = " << n << "\n";
            CHECK_EQUAL(list[(size_t)n - 1].to_string(), right);
            CHECK_EQUAL(sequence.compute(n, no_limits).to_string(), right);
            CHECK_EQUAL(turned_list[(size_t)n - 1].to_string(), Num(expected(columns, n)).to_string());
            cells++;
        }
    }
    CHECK(cells > 0);
    for (int diagonal = 1; diagonal * diagonal <= 4 * example.most_cells && (diagonal + 1) * (diagonal + 1) / 4 <= example.most_cells; diagonal++)
        for (int n = 1; n <= diagonal; n++) table.push_back(expected(n, diagonal + 1 - n));
    const NativeSequence all = grid_sequence(0, 1, 100, "rows=n;columns=k;" + example.rule);
    const vector<Num> list = all.list((ll)table.size(), no_limits);
    for (size_t i = 0; i < table.size(); i++) CHECK_EQUAL(list[i].to_string(), table[i].to_string());
    CHECK_EQUAL(all.compute((ll)table.size(), no_limits).to_string(), table.back().to_string());
}

const auto IN = [](ll x, const set<ll> &list) { return list.count(x) > 0; };

const vector<Example> EXAMPLES{
    {"values=0..1;first=least;each=count(king:y=x) in 0,1,3", {0, 1, false, true},
     each(H + V + D + A, [](int x, const auto &near) { return IN(count_equal(x, near), {0, 1, 3}); }), 16},
    {"values=0..1;first=least;each=count(h+d+a:y!=x) in 1,2,4", {0, 1, false, true},
     each(H + D + A, [](int x, const auto &near) { return IN((ll)near.size() - count_equal(x, near), {1, 2, 4}); }), 16},
    {"values=0..4;each=count(h+v:y=pick(x,2,0,1,3,4))=x", {0, 4},
     each(H + V, [](int x, const auto &near) { return count_equal(vector<int>{2, 0, 1, 3, 4}[(size_t)x], near) == x; }), 8},
    {"values=0..2 in order;each=2*count(h+a:y=x)<=count(h+a)", {0, 2, true},
     each(H + A, [](int x, const auto &near) { return 2 * count_equal(x, near) <= (ll)near.size(); }), 12},
    {"values=0..2 in order;each=count(h+v:y=x)<2;failures=1", {0, 2, true},
     each(H + V, [](int x, const auto &near) { return count_equal(x, near) < 2; }), 10, 1, 1},
    {"values=0..1;each=count(h+v:y=x)<2;failures=1..3", {0, 1},
     each(H + V, [](int x, const auto &near) { return count_equal(x, near) < 2; }), 15, 1, 3},
    {"values=-1..1;each=x*count(h+v)!=sum(h+v:y)", {-1, 1},
     each(H + V, [](int x, const auto &near) { return x * (int)near.size() != accumulate(near.begin(), near.end(), 0); }), 10},
    {"values=0..2;each=x=0 | count(nw+e+s:y>=x)>0", {0, 2},
     each({{-1, -1}, {0, 1}, {1, 0}}, [](int x, const auto &near) { return x == 0 || any_of(near.begin(), near.end(), [x](int y) { return y >= x; }); }), 10},
    {"values=0..1;each=count(knight:y=x) in 0,2,4", {0, 1},
     each(KNIGHT, [](int x, const auto &near) { return count_equal(x, near) % 2 == 0 && near.size() <= 5; }), 16},
    {"values=0..2;each=count(h+v:y=(x+1)%3)>0;each=count(d:y=x)=0", {0, 2},
     [](const Array &a) {
         return each(H + V, [](int x, const auto &near) { return count_equal((x + 1) % 3, near) > 0; })(a) +
                each(D, [](int x, const auto &near) { return count_equal(x, near) == 0; })(a);
     }, 10},
    {"values=0..2;each=count(e+sw:x+y=2)=0;failures=0..2", {0, 2},
     each({{0, 1}, {1, -1}}, [](int x, const auto &near) { return count_equal(2 - x, near) == 0; }), 10, 0, 2},
    {"values=0..2;block=2x2:abs(a+d-b-c)=1", {0, 2}, block(2, 2, [](const auto &b) { return abs(b[0] + b[3] - b[1] - b[2]) == 1; }), 10},
    {"values=0..2;block=2x2:abs(a-b)+abs(b-d)+abs(d-c)+abs(c-a) in 2,4;failures=1", {0, 2},
     block(2, 2, [](const auto &b) { return IN(abs(b[0] - b[1]) + abs(b[1] - b[3]) + abs(b[3] - b[2]) + abs(b[2] - b[0]), {2, 4}); }), 10, 1, 1},
    {"values=0..1;block=1x3:!(a=0 & b=0 & c=1);block=3x1:!(a=1 & b=0 & c=1)", {0, 1},
     [](const Array &a) {
         return block(1, 3, [](const auto &b) { return b != vector<int>{0, 0, 1}; })(a) + block(3, 1, [](const auto &b) { return b != vector<int>{1, 0, 1}; })(a);
     }, 16},
    {"values=0..1;block=3x3:(a+b+c+d+e+f+g+h+i)%2=0;block=2x3:a+c!=2*e", {0, 1},
     [](const Array &a) {
         return block(3, 3, [](const auto &b) { return accumulate(b.begin(), b.end(), 0) % 2 == 0; })(a) +
                block(2, 3, [](const auto &b) { return b[0] + b[2] != 2 * b[4]; })(a);
     }, 16},
    {"values=0..2;each=(x+sum(h:y))/2>=sum(v:y*y)-3 & !(x=2 & count(a)=0)", {0, 2},
     [](const Array &a) {
         int failures = 0;
         for (int r = 0; r < a.rows; r++)
             for (int c = 0; c < a.columns; c++) {
                 int across = a.at(r, c), squares = 0, diagonal = 0;
                 for (int s : {-1, 1}) {
                     if (a.inside(r, c + s)) across += a.at(r, c + s);
                     if (a.inside(r + s, c)) squares += a.at(r + s, c) * a.at(r + s, c);
                     diagonal += a.inside(r + s, c - s);
                 }
                 failures += !(across / 2 >= squares - 3 && !(a.at(r, c) == 2 && diagonal == 0));
             }
         return failures;
     }, 10},
    {"values=0..3", {0, 3}, [](const Array &) { return 0; }, 8},
    {"values=0..3 in order", {0, 3, true}, [](const Array &) { return 0; }, 8},
};

template <size_t First> void test_examples() {
    for (size_t i = First; i < EXAMPLES.size(); i += 6) check_example(EXAMPLES[i]);
}

void test_large_arrays() {
    // Without a condition, and with equal rows. These need many primes.
    const NativeSequence all = grid_sequence(0, 0, 1000, "rows=2n+1;columns=3;values=0..4");
    Num power = 125;
    for (int n = 0; n <= 60; n++, power = power * Num(125 * 125)) {
        if (n % 15) continue;
        CHECK_EQUAL(all.compute(n, no_limits).to_string(), power.to_string());
    }
    // No two 1's next to each other in 2 columns: a(n) = 2 a(n - 1) + a(n - 2)
    const NativeSequence apart = grid_sequence(0, 0, 1000, "rows=n;columns=2;values=0..1;each=x=0 | count(h+v:y=1)=0");
    const vector<Num> list = apart.list(400, no_limits);
    CHECK_EQUAL(list[0].to_string(), "1");
    CHECK_EQUAL(list[1].to_string(), "3");
    for (size_t n = 2; n < list.size(); n++) CHECK_EQUAL(list[n].to_string(), (list[n - 1] * Num(2) + list[n - 2]).to_string());
    CHECK_EQUAL(apart.compute(400, no_limits).to_string(), list[400].to_string());
    // the number of failures can grow with n: n rows of 1 column, where n of them are 1
    const NativeSequence middle = grid_sequence(0, 0, 1000, "rows=2n;columns=1;values=0..1;each=x=0;failures=n");
    Num binomial = 1;
    for (ll n = 0; n <= 40; n++) {
        CHECK_EQUAL(middle.compute(n, no_limits).to_string(), binomial.to_string());
        binomial = binomial * Num(2 * (2 * n + 1)) / Num(n + 1);
    }
}

// Rows of the kind "grid" for sequences from all parts of the family
void test_published_rows() {
    struct Row {
        string rule, terms;
    };
    for (const auto &[rule, terms] : vector<Row>{
             {"A006506,0,grid,,14,,\"rows=n;columns=n;values=0..1;each=x=0 | count(h+v:y=1)=0\"", "1 2 7 63 1234 55447 5598861 1280128950"},
             {"A067966,1,grid,,100,,\"rows=n;columns=n;values=0..1;each=x=0 | count(h:y=1)=0\"", "2 9 125 4096 371293"},
             {"A063443,1,grid,,14,,\"rows=n-1;columns=n-1;values=0..1;each=x=0 | count(king:y=1)=0\"", "1 2 5 35 314 6427 202841"}}) {
        const NativeSequence sequence = read_table_row(rule);
        CHECK(!sequence.from_oeis);
        istringstream items(terms);
        ll n = sequence.offset;
        for (string item; items >> item; n++) CHECK_EQUAL(sequence.compute(n, no_limits).to_string(), item);
    }
}

void test_errors() {
    const string size = "rows=n;columns=3;";
    for (const string &rule : vector<string>
         {"", "rows=n", "rows=n;columns=3", "rows=2;columns=3;values=0..1", size + "values=1..0", size + "values=0",
          size + "values=0..1;speed=3", size + "each=x=0;values=0..1", size + "values=0..1;each=", size + "values=0..1;each=x=",
          size + "values=0..1;each=y=1", size + "values=0..1;each=count(z:y=1)", size + "values=0..1;each=count(h:y=1", size + "values=0..1;each=sum(h)",
          size + "values=0..1;each=x/0=1", size + "values=0..1;each=x=1)", size + "values=0..1;each=a=1", size + "values=0..1;block=2x2:x=1",
          size + "values=0..1;block=2x2:e=1", size + "values=0..1;block=2:a=1", size + "values=0..1;block=9x9:a=1",
          size + "values=0..1;each=count(h:count(v)=1)=1", size + "values=0..1;first=1", "rows=k;columns=3;values=0..1",
          "rows=n;columns=n+k;values=0..1", "rows=n-2;columns=3;values=0..1", "rows=-n;columns=3;values=0..1"}) {
        bool refused = false;
        try {
            grid_sequence(0, 1, 100, rule);
        }
        catch (const exception &) {
            refused = true;
        }
        if (!refused) cerr << "not refused: " << rule << "\n";
        CHECK(refused);
    }
    // the names of the values matter
    const NativeSequence ordered = grid_sequence(0, 1, 100, size + "values=0..2 in order;each=count(h:y<x)<2");
    check_error([&] { ordered.compute(3, no_limits); }, "names don't matter");
    const NativeSequence short_list = grid_sequence(0, 1, 100, size + "values=0..2;each=count(h:y=pick(x,1,2))<2");
    check_error([&] { short_list.compute(3, no_limits); }, "pick() needs more numbers");
    const NativeSequence wide = grid_sequence(0, 1, 1000, "rows=n;columns=n;values=0..1;each=count(h+v:y=x)<2");
    check_error([&] { wide.compute(201, no_limits); }, "too wide");
    for (const string line : {"A006506,0,grid,,,,rows=n;columns=2;values=0..1", "A006506,0,grid,,1 2,,rows=n;columns=2;values=0..1",
                              "A006506,0,grid,Unproven,9,,rows=n;columns=2;values=0..1", "A006506,0,grid,,9,1 2,rows=n;columns=2;values=0..1",
                              "A006506,5,grid,,3,,rows=n;columns=2;values=0..1"}) {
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
    const vector<void (*)()> tests{test_examples<0>, test_examples<1>, test_examples<2>, test_examples<3>, test_examples<4>,
                                   test_examples<5>, test_large_arrays, test_published_rows, test_errors};
    return run_part(tests, argc, argv);
}
