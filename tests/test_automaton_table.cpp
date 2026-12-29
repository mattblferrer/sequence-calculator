// Direct cell-by-cell tests for the table-driven cellular automata of src/native/automaton_table.cpp.

#include <algorithm>
#include <set>

#include "check.hpp"
#include "engine/engine.hpp"
#include "native/native.hpp"

namespace {

Limits no_limits(nullptr, 0, 1000000);

NativeSequence make_row(const string &spec, ll offset = 0) {
    return read_table_row("A248860," + std::to_string(offset) + ",automaton,," + spec + ",,");
}

Num bits_val(const vector<char> &bits, int base) {
    if (base == 10) {
        size_t first = 0;
        while (first < bits.size() && bits[first] == 0) first++;
        if (first == bits.size()) return 0;
        string text;
        for (size_t i = first; i < bits.size(); i++) text += char('0' + bits[i]);
        return Num(text);
    }
    BigInt value = 0;
    for (size_t i = 0; i < bits.size(); i += 30) {
        ll chunk = 0, scale = 1;
        for (size_t j = i; j < min(i + 30, bits.size()); j++) chunk = 2 * chunk + bits[j], scale *= 2;
        value = value * scale + BigInt(chunk);
    }
    return Num(value);
}

void check_sequence(const NativeSequence &seq, const vector<Num> &expected) {
    const ll last = seq.offset + (ll)expected.size() - 1;
    if (seq.list) {
        const vector<Num> listed = seq.list(last, no_limits);
        CHECK_EQUAL(listed.size(), expected.size());
        for (size_t i = 0; i < min(listed.size(), expected.size()); i++)
            CHECK_EQUAL(listed[i].to_string(), expected[i].to_string());
    }
    for (size_t i = 0; i < expected.size(); i += expected.size() / 6 + 1)
        CHECK_EQUAL(compute_native(seq, seq.offset + (ll)i, no_limits).to_string(), expected[i].to_string());
    if (!expected.empty())
        CHECK_EQUAL(compute_native(seq, last, no_limits).to_string(), expected.back().to_string());
}

// ---- naive 1D simulator, cell by cell ----

vector<vector<char>> naive_1d(int rule, int last_row, bool inverted = false) {
    vector<vector<char>> rows{{char(inverted ? 0 : 1)}};
    char outside = inverted ? 1 : 0;
    for (int r = 1; r <= last_row; r++) {
        const vector<char> &prev = rows.back();
        auto at = [&](int i) -> int { return i < 0 || i >= (int)prev.size() ? outside : prev[i]; };
        vector<char> row(2 * r + 1);
        for (int i = 0; i < (int)row.size(); i++)
            row[i] = (char)(rule >> (4 * at(i - 2) + 2 * at(i - 1) + at(i)) & 1);
        outside = (char)(rule >> (7 * outside) & 1);
        rows.push_back(std::move(row));
    }
    return rows;
}

void test_1d() {
    // Rules spanning even, odd (flipping background), and constant-background cases, across 64-bit word boundaries.
    constexpr int LAST = 140;  // width 281 cells = 5 words
    for (int rule : {0, 30, 73, 94, 110, 135, 145, 153, 175, 255}) {
        const vector<vector<char>> rows = naive_1d(rule, LAST + 1);
        vector<Num> tri, row_bin, row_dec, on, off, sum_on, sum_off, diff_on, mid, mid_bin, mid_dec, sum_mid;
        vector<char> middle_col;
        ll tot_on = 0, tot_off = 0, tot_mid = 0;
        for (int r = 0; r <= LAST; r++) {
            const ll c_on = count(rows[r].begin(), rows[r].end(), 1);
            const ll c_off = (ll)rows[r].size() - c_on;
            const ll next_on = count(rows[r + 1].begin(), rows[r + 1].end(), 1);
            tot_on += c_on;
            tot_off += c_off;
            tot_mid += rows[r][r];
            middle_col.push_back(rows[r][r]);
            if (r <= 40)
                for (char cell : rows[r]) tri.push_back(cell);
            row_bin.push_back(bits_val(rows[r], 10));
            row_dec.push_back(bits_val(rows[r], 2));
            on.push_back(c_on);
            off.push_back(c_off);
            sum_on.push_back(tot_on);
            sum_off.push_back(tot_off);
            diff_on.push_back(next_on - c_on);
            mid.push_back(rows[r][r]);
            mid_bin.push_back(bits_val(middle_col, 10));
            mid_dec.push_back(bits_val(middle_col, 2));
            sum_mid.push_back(tot_mid);
        }
        const string r = std::to_string(rule);
        check_sequence(make_row("1d " + r + " triangle"), tri);
        check_sequence(make_row("1d " + r + " row_bin"), row_bin);
        check_sequence(make_row("1d " + r + " row_dec"), row_dec);
        check_sequence(make_row("1d " + r + " on"), on);
        check_sequence(make_row("1d " + r + " off"), off);
        check_sequence(make_row("1d " + r + " sum_on"), sum_on);
        check_sequence(make_row("1d " + r + " sum_off"), sum_off);
        check_sequence(make_row("1d " + r + " diff_on"), diff_on);
        check_sequence(make_row("1d " + r + " mid"), mid);
        check_sequence(make_row("1d " + r + " mid_bin"), mid_bin);
        check_sequence(make_row("1d " + r + " mid_dec"), mid_dec);
        check_sequence(make_row("1d " + r + " sum_mid"), sum_mid);
    }

    // Inverted start (single OFF cell in an ON background), as in A226463 and A226464.
    for (int rule : {135, 149}) {
        const vector<vector<char>> rows = naive_1d(rule, 45, true);
        vector<Num> tri;
        for (const auto &row : rows)
            for (char cell : row) tri.push_back(cell);
        check_sequence(make_row("1d " + std::to_string(rule) + " triangle_inv"), tri);
    }
}

// ---- naive full-grid 2D simulator, cell by cell (no symmetry, no bit packing) ----

struct Naive2DResult {
    vector<ll> on;
    vector<vector<char>> x_out, d_out;
};

Naive2DResult naive_2d(int rule, int last_stage) {
    const int size = 2 * last_stage + 3;
    const int mid = last_stage + 1;
    vector<char> grid(size * size, 0), next(size * size, 0);
    grid[mid * size + mid] = 1;
    char outside = 0;

    Naive2DResult result;
    for (int s = 0; s <= last_stage; s++) {
        ll on = 0;
        for (int y = mid - s; y <= mid + s; y++)
            for (int x = mid - s; x <= mid + s; x++) on += grid[y * size + x];
        result.on.push_back(on);
        vector<char> xa, dg;
        for (int i = 0; i <= s; i++) {
            xa.push_back(grid[mid * size + (mid + i)]);
            dg.push_back(grid[(mid + i) * size + (mid + i)]);
        }
        result.x_out.push_back(std::move(xa));
        result.d_out.push_back(std::move(dg));
        if (s == last_stage) break;

        const char next_outside = (char)(rule >> (outside ? 9 : 0) & 1);
        fill(next.begin(), next.end(), next_outside);
        auto at = [&](int y, int x) -> int {
            if (y < mid - s || y > mid + s || x < mid - s || x > mid + s) return outside;
            return grid[y * size + x];
        };
        for (int y = mid - s - 1; y <= mid + s + 1; y++)
            for (int x = mid - s - 1; x <= mid + s + 1; x++) {
                const int sum = at(y - 1, x) + at(y + 1, x) + at(y, x - 1) + at(y, x + 1);
                next[y * size + x] = (char)(rule >> (2 * sum + at(y, x)) & 1);
            }
        grid.swap(next);
        outside = next_outside;
    }
    return result;
}

void test_2d() {
    // Stage 72 crosses the 64-bit word boundary (stage 63 -> 64 -> 65), testing multi-word shifts and tail masking.
    constexpr int LAST = 72;
    // Include even rules (20, 126, 614, 750, 942), odd oscillating-background rules (33, 363, 483, 499),
    // and an odd staying-ON-background rule (513: bit 0 = 1, bit 9 = 1).
    for (int rule : {0, 20, 33, 126, 363, 483, 499, 513, 614, 750, 942, 1023}) {
        const Naive2DResult ref = naive_2d(rule, LAST + 1);
        vector<Num> on, on_2n, alt, sum, diff, x_in_b, x_out_b, x_in_d, x_out_d, d_in_b, d_out_b, d_in_d, d_out_d;
        ll running = 0;
        for (int s = 0; s <= LAST; s++) {
            running += ref.on[s];
            on.push_back(ref.on[s]);
            if (2 * s <= LAST) on_2n.push_back(ref.on[2 * s]);
            alt.push_back(s % 2 == 0 ? ref.on[s] : (ll)(2 * s + 1) * (2 * s + 1) - ref.on[s]);
            sum.push_back(running);
            diff.push_back(ref.on[s + 1] - ref.on[s]);
            vector<char> x_rev(ref.x_out[s].rbegin(), ref.x_out[s].rend());
            vector<char> d_rev(ref.d_out[s].rbegin(), ref.d_out[s].rend());
            x_out_b.push_back(bits_val(ref.x_out[s], 10));
            x_in_b.push_back(bits_val(x_rev, 10));
            x_out_d.push_back(bits_val(ref.x_out[s], 2));
            x_in_d.push_back(bits_val(x_rev, 2));
            d_out_b.push_back(bits_val(ref.d_out[s], 10));
            d_in_b.push_back(bits_val(d_rev, 10));
            d_out_d.push_back(bits_val(ref.d_out[s], 2));
            d_in_d.push_back(bits_val(d_rev, 2));
        }
        const string r = std::to_string(rule);
        check_sequence(make_row("2d " + r + " on"), on);
        check_sequence(make_row("2d " + r + " on_2n"), on_2n);
        check_sequence(make_row("2d " + r + " alt_on_off"), alt);
        check_sequence(make_row("2d " + r + " sum"), sum);
        check_sequence(make_row("2d " + r + " diff"), diff);
        check_sequence(make_row("2d " + r + " x_in_bin"), x_in_b);
        check_sequence(make_row("2d " + r + " x_out_bin"), x_out_b);
        check_sequence(make_row("2d " + r + " x_in_dec"), x_in_d);
        check_sequence(make_row("2d " + r + " x_out_dec"), x_out_d);
        check_sequence(make_row("2d " + r + " d_in_bin"), d_in_b);
        check_sequence(make_row("2d " + r + " d_out_bin"), d_out_b);
        check_sequence(make_row("2d " + r + " d_in_dec"), d_in_d);
        check_sequence(make_row("2d " + r + " d_out_dec"), d_out_d);
    }

    // Offset and shift edge cases (A169648, A169649, A169707, A169708).
    const Naive2DResult r942 = naive_2d(942, 40);
    vector<Num> on942{0}, diff942{0, 1};
    for (int s = 0; s <= 35; s++) on942.push_back(r942.on[s]);
    for (int s = 0; s < 35; s++) diff942.push_back(r942.on[s + 1] - r942.on[s]);
    check_sequence(make_row("2d 942 on", -1), on942);
    check_sequence(make_row("2d 942 diff 1", -1), diff942);

    const Naive2DResult r750 = naive_2d(750, 40);
    vector<Num> on750, diff750{1};
    for (int s = 0; s <= 35; s++) on750.push_back(r750.on[s]);
    for (int s = 0; s < 35; s++) diff750.push_back(r750.on[s + 1] - r750.on[s]);
    check_sequence(make_row("2d 750 on 1", 1), on750);
    check_sequence(make_row("2d 750 diff 1", 0), diff750);
}

// ---- naive sparse 2D OddRule simulator ----

vector<Num> naive_odd(int mask, int last_stage) {
    vector<pair<int, int>> offsets;
    for (int y = 0; y < 3; y++) {
        const int row_bits = mask >> (6 - 3 * y) & 7;
        for (int x = 0; x < 3; x++)
            if (row_bits >> (2 - x) & 1) offsets.push_back({y - 1, x - 1});
    }
    set<pair<int, int>> cells{{0, 0}};
    vector<Num> counts{1};
    for (int s = 1; s <= last_stage; s++) {
        set<pair<int, int>> next;
        for (auto [y, x] : cells)
            for (auto [dy, dx] : offsets) {
                const pair<int, int> p{y - dy, x - dx};
                if (!next.erase(p)) next.insert(p);
            }
        cells.swap(next);
        counts.push_back((ll)cells.size());
    }
    return counts;
}

void test_odd() {
    // Octal 527 (343), 035 (29), 143 (99), 146 (102), 117 (79), 365 (245), 777 (511).
    for (int mask : {0, 29, 79, 99, 102, 245, 343, 511}) {
        const vector<Num> expected = naive_odd(mask, 45);
        const NativeSequence seq = make_row("odd " + std::to_string(mask));
        for (size_t n = 0; n < expected.size(); n++)
            CHECK_EQUAL(compute_native(seq, (ll)n, no_limits).to_string(), expected[n].to_string());
        // Scaling invariant: a(2n) = a(n) for every OddRule, even for huge n.
        const ll huge = 123456789012345LL;
        CHECK_EQUAL(compute_native(seq, huge, no_limits).to_string(),
                    compute_native(seq, 2 * huge, no_limits).to_string());
    }
}

void test_errors_and_metadata() {
    const NativeSequence seq = make_row("2d 483 on");
    CHECK_EQUAL(seq.id, 248860);
    CHECK_EQUAL(seq.offset, 0);
    CHECK(!seq.from_oeis);
    CHECK(seq.proven);

    for (const char *bad : {"", "3d 1 on", "1d 256 on", "1d -1 on", "1d 30 nope", "2d 1024 on", "2d 10 nope",
                            "odd 512", "odd -1", "1d 30", "2d 483", "odd"}) {
        bool threw = false;
        try {
            make_row(bad);
        }
        catch (const runtime_error &) {
            threw = true;
        }
        CHECK(threw);
    }

    // Digit limit check
    Limits tiny(nullptr, 0, 50);
    bool limited = false;
    try {
        compute_native(make_row("1d 30 row_bin"), 100, tiny);
    }
    catch (const EvalError &error) {
        limited = error.kind == Failure::TooLarge;
    }
    CHECK(limited);

    // End-to-end Engine check: automaton rows get Native trust with our own-algorithm explanation.
    Engine engine;
    engine.add_file("tables/248.csv", TABLE_COLUMNS + "\nA248860,0,automaton,,2d 483 on,,\n");
    engine.add_file("terms/248.txt", "A248860 0 1,5,13 Rule 483\n");
    Calculation calc(engine, 248860, Limits());
    const Answer published = get<Answer>(calc.term(2));
    CHECK_EQUAL(published.value.to_string(), "13");
    CHECK(published.trust == Trust::Published && !published.disagrees);
    const Answer computed = get<Answer>(calc.term(5));
    CHECK_EQUAL(computed.value.to_string(), "85");
    CHECK(computed.trust == Trust::Native);
    CHECK(computed.explanation.find("written and tested in this project") != string::npos);
}

}  // namespace

int main() {
    test_1d();
    test_2d();
    test_odd();
    test_errors_and_metadata();
    return test_result();
}
