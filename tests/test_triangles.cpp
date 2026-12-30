// The layouts and formulas of triangle_formulas.cpp, against plain lists.
//
// usage: test_triangles [part] [parts]    runs every test, or only part 0, 1, ... of them

#include "native_checks.hpp"

namespace {

ll same(ll n) { return n; }
ll zero(ll) { return 0; }
ll one(ll) { return 1; }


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
    // the entry to the right first, or a row that is far back
    first_of("rows 1 1 n 100", "if(k=n,1,2*T(n,k+1))", {}, {1, 2, 1, 4, 2, 1, 8, 4, 2, 1});
    first_of("rows 0 0 1 100", "T(floor(n/2),k)+1", {5, 7}, {5, 7, 6, 8, 7, 9, 7, 9, 8, 10});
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
    for (const char *formula : {"", "T(n)", "n+", "[x^n]", "[x^m]x", "q"})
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

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_layouts, test_kinds_of_formulas};
    return run_part(tests, argc, argv);
}
