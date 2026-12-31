// The sequences of GT-1 against direct calculations from their definitions: matrices, boards and paths counted one by one, or
// with a second method modulo a prime further than their b-files go. The comparison with the published terms is in
// tools/check_native.cpp. The rules for arrays are in test_grid_rules.cpp.
//
// usage: test_grids [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <array>
#include <functional>
#include <map>
#include <set>

#include "modulo.hpp"
#include "native/grids.hpp"
#include "native/tools.hpp"
#include "native_checks.hpp"

namespace {

using Matrix = vector<vector<int>>;

Mod factorial(ll n) {
    static vector<Mod> all{1};
    while ((ll)all.size() <= n) all.push_back(all.back() * (ll)all.size());
    return all[n];
}

void check_term_modulo(int id, ll n, const Mod &expected) {
    const Mod value = (term(id, n) % Num(P)).small();
    if (!(value == expected)) cerr << a_number(id) << " at n = " << n << "\n";
    CHECK_EQUAL(value.v, expected.v);
}

// Calls visit(matrix) for all rows x columns matrices with entries from 0 to most
template <class Visit> void for_each_matrix(int rows, int columns, int most, Visit visit) {
    Matrix m((size_t)rows, vector<int>((size_t)columns));
    while (true) {
        visit(m);
        int cell = 0;
        while (cell < rows * columns && m[cell / columns][cell % columns] == most) m[cell / columns][cell % columns] = 0, cell++;
        if (cell == rows * columns) return;
        m[cell / columns][cell % columns]++;
    }
}

ll determinant(const Matrix &m) {
    if (m.empty()) return 1;
    ll sum = 0;
    for (size_t column = 0; column < m.size(); column++) {
        if (!m[0][column]) continue;
        Matrix rest;
        for (size_t r = 1; r < m.size(); r++) {
            rest.push_back(m[r]);
            rest.back().erase(rest.back().begin() + (ptrdiff_t)column);
        }
        sum += (column % 2 ? -1 : 1) * m[0][column] * determinant(rest);
    }
    return sum;
}

// ---- matrices modulo n ----

void test_two_by_two_matrices() {
    // From how many products of two numbers have each remainder
    auto count = [](ll n) {
        vector<ll> products((size_t)n);
        for (ll a = 0; a < n; a++)
            for (ll d = 0, x = 0; d < n; d++, x = x + a >= n ? x + a - n : x + a) products[x]++;
        vector<bool> unit((size_t)n);
        for (ll u = 0; u < n; u++) unit[u] = gcd(u, n) == 1;
        i128 singular = 0, invertible = 0;
        for (ll x = 0; x < n; x++) {
            singular += (i128)products[x] * products[x];
            for (ll y = 0; y < n; y++)
                if (unit[x >= y ? x - y : x - y + n]) invertible += (i128)products[x] * products[y];
        }
        return pair{singular, invertible};
    };
    vector<Num> singular, regular, invertible, others;
    for (ll n = 1; n <= 160; n++) {
        const auto [zero, units] = count(n);
        const i128 all = (i128)n * n * n * n;
        singular.push_back(to_num(zero));
        regular.push_back(to_num(all - zero));
        invertible.push_back(to_num(units));
        if (n > 1) others.push_back(to_num(all - units));
    }
    check_terms(252, invertible);
    check_terms(20478, singular);
    check_terms(5353, regular);
    check_terms(20479, others);
    for (ll n : {10080, 10201}) {
        const auto [zero, units] = count(n);
        CHECK_EQUAL(term(20478, n).to_string(), to_num(zero).to_string());
        CHECK_EQUAL(term(252, n).to_string(), to_num(units).to_string());
    }
}

// The first row of a matrix with the determinant 1 modulo n is any whose entries have no common factor with n. For each of
// these, the others are like the first row 1, 0, ..., 0, which leaves a smaller matrix and any first column.
Num special_linear(int size, ll n) {
    Num result = 1;
    for (int k = size; k >= 2; k--) {
        Num rows = 0;  // with k entries that have no common factor with n
        for (ll d : divisors_of(n)) {
            const vector<ll> factors = prime_factors_of(d);
            if (set<ll>(factors.begin(), factors.end()).size() != factors.size()) continue;
            rows = rows + Num(factors.size() % 2 ? -1 : 1) * Num(big_pow(n / d, k, no_limits));
        }
        result = result * rows * Num(big_pow(n, k - 1, no_limits));
    }
    return result;
}

void test_determinant_one() {
    auto count = [](int size, int n) {
        ll found = 0;
        for_each_matrix(size, size, n - 1, [&](const Matrix &m) { found += (determinant(m) - 1) % n == 0; });
        return found;
    };
    for (int n = 1; n <= 5; n++) CHECK_EQUAL(term(11785, n).to_string(), Num(count(3, n)).to_string());
    for (int n = 1; n <= 2; n++) CHECK_EQUAL(term(11786, n).to_string(), Num(count(4, n)).to_string());
    for (int n = 1; n <= 3; n++) CHECK_EQUAL(term(11787, n).to_string(), Num(count(n, 4)).to_string());
    for (int n = 2; n <= 3; n++) CHECK_EQUAL(term(11788, n).to_string(), Num(count(n, n)).to_string());
    CHECK_EQUAL(term(11788, 1).to_string(), "0");  // the convention of the entry
    for (ll n = 1; n <= 150; n++) {
        CHECK_EQUAL(term(11785, n).to_string(), special_linear(3, n).to_string());
        CHECK_EQUAL(term(11786, n).to_string(), special_linear(4, n).to_string());
    }
    for (ll n : {1001, 2520, 65536, 999983}) {
        CHECK_EQUAL(term(11785, n).to_string(), special_linear(3, n).to_string());
        CHECK_EQUAL(term(11786, n).to_string(), special_linear(4, n).to_string());
    }
    for (int n = 2; n <= 40; n++) {
        CHECK_EQUAL(term(11787, n).to_string(), special_linear(n, 4).to_string());
        CHECK_EQUAL(term(11788, n).to_string(), special_linear(n, n).to_string());
    }
}

// ---- matrices modulo 2, with a row as the bits of a number ----

int rank_of(vector<unsigned> rows) {
    int rank = 0;
    for (size_t i = 0; i < rows.size(); i++) {
        if (!rows[i]) continue;
        rank++;
        const unsigned lowest = rows[i] & -rows[i];
        for (size_t j = i + 1; j < rows.size(); j++)
            if (rows[j] & lowest) rows[j] ^= rows[i];
    }
    return rank;
}

void test_binary_matrices() {
    vector<Num> invertible{1}, both{1};
    for (int n = 1; n <= 5; n++) {
        ll first = 0, second = 0;
        for (unsigned bits = 0; bits < 1u << (n * n); bits++) {
            vector<unsigned> rows;
            for (int r = 0; r < n; r++) rows.push_back(bits >> (n * r) & ((1u << n) - 1));
            if (rank_of(rows) < n) continue;
            first++;
            for (int r = 0; r < n; r++) rows[r] ^= 1u << r;
            second += rank_of(rows) == n;
        }
        invertible.push_back(first);
        both.push_back(second);
    }
    check_terms(2884, invertible);
    check_terms(2820, both);
    auto order = [](ll n) {  // the rows of an invertible matrix, one after the other
        Mod result = 1;
        for (ll i = 0; i < n; i++) result = result * (power(2, n) - power(2, i));
        return result;
    };
    check_modulo(2884, 400, order);
    check_modulo(2820, 300, [&](ll n) {  // the sum in the comment
        Mod sum = 1, product = 1;
        for (ll k = 1; k <= n; k++) {
            product = product * (Mod(1) - power(2, k));
            sum += inverse(product);
        }
        return sum * order(n);
    });
}

void test_unitriangular_involutions() {
    vector<Num> expected;
    for (int n = 1; n <= 6; n++) {
        const int above = n * (n - 1) / 2;
        ll found = 0;
        for (unsigned bits = 0; bits < 1u << above; bits++) {
            vector<unsigned> rows;
            for (int r = 0, at = 0; r < n; at += n - 1 - r, r++) rows.push_back((bits >> at & ((1u << (n - 1 - r)) - 1)) << (r + 1));
            bool zero = true;  // is the square of the part above the diagonal 0?
            for (int r = 0; r < n; r++) {
                unsigned square = 0;
                for (int k = 0; k < n; k++)
                    if (rows[r] >> k & 1) square ^= rows[k];
                zero &= square == 0;
            }
            found += zero;
        }
        expected.push_back(found);
    }
    check_terms(8964, expected);
    // By rank. A new last column has to be in the kernel, with 2^(n - rank) columns. 2^rank of them are in the image.
    vector<Mod> by_rank{1}, sums;
    for (ll n = 1; n <= 1200; n++) {
        sums.push_back(accumulate(by_rank.begin(), by_rank.end(), Mod(0)));
        vector<Mod> next((size_t)n / 2 + 2);
        for (ll r = 0; r < (ll)by_rank.size(); r++) {
            next[r] += by_rank[r] * power(2, r);
            if (2 * r + 1 <= n) next[r + 1] += by_rank[r] * (power(2, n - r) - power(2, r));
        }
        by_rank = next;
    }
    for (ll n : {600, 1200}) check_term_modulo(8964, n, sums[(size_t)n - 1]);
    sums.resize(250);
    check_modulo(8964, sums);
}

// ---- matrices of 0 and 1 ----

void test_zero_one_matrices() {
    vector<Num> partial{1}, full_column, no_corner{1};
    for (int n = 1; n <= 4; n++) {
        ll rooks = 0, columns = 0, blocks = 0;
        for_each_matrix(n, n, 1, [&](const Matrix &m) {
            bool at_most_one = true, no_three = true, full = false;
            for (int i = 0; i < n; i++) {
                int row = 0, column = 0;
                for (int j = 0; j < n; j++) row += m[i][j], column += m[j][i];
                at_most_one &= row <= 1 && column <= 1;
                full |= column == n;
                for (int k = 0; k < i; k++)
                    for (int j = 0; j < n; j++)
                        for (int l = 0; l < j; l++) no_three &= m[i][j] + m[k][j] + m[i][l] + m[k][l] != 3;
            }
            rooks += at_most_one;
            columns += full;
            blocks += no_three;
        });
        partial.push_back(rooks);
        full_column.push_back(columns);
        no_corner.push_back(blocks);
    }
    check_terms(2720, partial);
    check_terms(5019, full_column);
    check_terms(14235, no_corner);
    check_modulo(2720, 1000, [](ll n) {
        Mod sum = 0;
        for (ll k = 0; k <= n; k++) sum += factorial(k) * choose(n, k) * choose(n, k);
        return sum;
    });
    check_modulo(5019, 200, [](ll n) {  // by how many columns are full
        Mod sum = 0;
        for (ll k = 1; k <= n; k++) sum += choose(n, k) * power(power(2, n) - 1, n - k);
        return sum;
    });
    // The first row is 0, or it is in a block with i rows and j columns where everything is 1.
    constexpr int LAST = 60;
    vector<vector<Mod>> ways(LAST + 1, vector<Mod>(LAST + 1, 1));
    vector<Mod> squares{1};
    for (int m = 1; m <= LAST; m++) {
        for (int n = 1; n <= LAST; n++) {
            Mod sum = ways[m - 1][n];
            for (int i = 1; i <= m; i++)
                for (int j = 1; j <= n; j++) sum += choose(m - 1, i - 1) * choose(n, j) * ways[m - i][n - j];
            ways[m][n] = sum;
        }
        squares.push_back(ways[m][m]);
    }
    check_modulo(14235, squares);
}

void test_singular_matrices_with_different_rows() {
    vector<Num> expected;
    for (int n = 2; n <= 5; n++) {
        ll found = 0;
        vector<unsigned> rows;
        const function<void(unsigned)> choose_rows = [&](unsigned next) {
            if ((int)rows.size() == n) {
                set<unsigned> columns;
                for (int c = 0; c < n; c++) {
                    unsigned column = 0;
                    for (int r = 0; r < n; r++) column |= (rows[r] >> c & 1) << r;
                    columns.insert(column);
                }
                found += (int)columns.size() < n || columns.count(0);
                return;
            }
            for (unsigned row = next; row < 1u << n; row++) {
                rows.push_back(row);
                choose_rows(row + 1);
                rows.pop_back();
            }
        };
        choose_rows(1);
        expected.push_back(found);
    }
    check_terms(409, expected);
    // n different rows with t columns, by how many different columns except 0 there are
    vector<vector<Mod>> split{{1}};  // Stirling numbers of the second kind
    for (int t = 1; t <= 202; t++) {
        split.emplace_back((size_t)t + 1);
        for (int k = 1; k <= t; k++) split[t][k] = split[t - 1][k - 1] + (k < t ? split[t - 1][k] * k : Mod(0));
    }
    for (ll n : {20, 57, 120, 200}) {
        auto sets = [n](ll t) {
            Mod product = 1;
            for (ll i = 0; i < n; i++) product = product * (power(2, t) - 1 - i) * inverse(i + 1);
            // the product has a factor 0 if there are too few rows, but not always modulo P
            return t < 30 && (1LL << t) - 1 < n ? Mod(0) : product;
        };
        vector<Mod> different;
        for (ll t = 0; t <= n; t++) {
            Mod rest = sets(t);
            for (ll k = 0; k < t; k++) rest = rest - split[t + 1][k + 1] * different[k];
            different.push_back(rest);
        }
        check_term_modulo(409, n, sets(n) - different[n]);
    }
}

// ---- boards with rotations and reflections ----

using Square = pair<int, int>;
Square moved(const Square &s, int symmetry, int n) {  // 0 to 7, and 0 is the identity
    auto [x, y] = s;
    if (symmetry & 1) x = n - 1 - x;
    if (symmetry & 2) y = n - 1 - y;
    if (symmetry & 4) swap(x, y);
    return {x, y};
}

void test_squares_of_a_board() {
    vector<Num> expected;
    for (int n = 1; n <= 5; n++) {
        ll orbits = 0;
        for (unsigned set = 0; set < 1u << (n * n); set++) {
            if (__builtin_popcount(set) != n) continue;
            bool least = true;
            for (int symmetry = 1; symmetry < 8 && least; symmetry++) {
                unsigned image = 0;
                for (int i = 0; i < n * n; i++)
                    if (set >> i & 1) {
                        const auto [x, y] = moved({i / n, i % n}, symmetry, n);
                        image |= 1u << (x * n + y);
                    }
                least = set <= image;
            }
            orbits += least;
        }
        expected.push_back(orbits);
    }
    check_terms(19318, expected);
    for (ll n : {6, 7, 30, 33, 100, 301, 302, 303, 304}) {
        Mod sum = 0;
        for (int symmetry = 0; symmetry < 8; symmetry++) {
            // the cycles of the squares have the lengths 1, 2 and 4
            map<int, ll> cycles;
            for (int x = 0; x < n; x++)
                for (int y = 0; y < n; y++) {
                    Square s{x, y};
                    int length = 0;
                    do s = moved(s, symmetry, (int)n), length++;
                    while (s != Square{x, y});
                    cycles[length]++;
                }
            for (ll twos = 0; 2 * twos <= n; twos++)
                for (ll fours = 0; 2 * twos + 4 * fours <= n; fours++)
                    sum += choose(cycles[2] / 2, twos) * choose(cycles[4] / 4, fours) * choose(cycles[1], n - 2 * twos - 4 * fours);
        }
        check_term_modulo(19318, n, sum * inverse(8));
    }
}

vector<int> rooks_moved(const vector<int> &rooks, int symmetry) {
    vector<int> image(rooks.size());
    for (int x = 0; x < (int)rooks.size(); x++) {
        const auto [a, b] = moved({x, rooks[x]}, symmetry, (int)rooks.size());
        image[a] = b;
    }
    return image;
}

void test_rooks() {
    // By the symmetries that leave the board as it is. Those of moved(): 3 is a half turn, 4 and 7 reflections about a diagonal
    auto count = [](int n) {
        map<set<int>, ll> boards;
        vector<int> rooks((size_t)n);
        iota(rooks.begin(), rooks.end(), 0);
        do {
            set<int> symmetries;
            for (int s = 0; s < 8; s++)
                if (rooks_moved(rooks, s) == rooks) symmetries.insert(s);
            boards[symmetries]++;
        } while (next_permutation(rooks.begin(), rooks.end()));
        return boards;
    };
    vector<Num> none, diagonal{0}, half_turn, all{1};
    for (int n = 1; n <= 8; n++) {
        map<set<int>, ll> boards = count(n);
        Num orbits = 0;
        for (const auto &[symmetries, number] : boards) orbits = orbits + Num(number * (ll)symmetries.size());
        all.push_back(orbits / Num(8));
        none.push_back(boards[{0}] / 8);
        diagonal.push_back((boards[{0, 4}] + boards[{0, 7}]) / 4);
        if (n % 2 == 0) half_turn.push_back(boards[{0, 3}] / 4);
    }
    all[1] = 1;
    check_terms(903, all);
    check_terms(899, none);
    check_terms(900, diagonal);
    check_terms(901, half_turn);
    // The numbers of boards that a symmetry leaves as they are, by where the rook in the first row is
    constexpr ll LAST = 1200;
    vector<Mod> about_one{1, 1}, half{1, 1}, about_both{1, 1}, quarter{1, 1, 0, 0};
    for (ll n = 2; n <= LAST; n++) {
        about_one.push_back(about_one[n - 1] + Mod(n - 1) * about_one[n - 2]);
        half.push_back(half[n - 2] * (n / 2 * 2));
        about_both.push_back(about_both[n - 2] * 2 + (n >= 4 ? about_both[n - 4] * (n / 2 * 2 - 2) : Mod(0)));
        if (n >= 4) quarter.push_back(n % 4 < 2 ? quarter[n - 4] * (n / 4 * 4 - 2) : Mod(0));
    }
    const Mod eighth = inverse(8);
    check_modulo(903, LAST, [&](ll n) {
        return n < 2 ? Mod(1) : (factorial(n) + half[n] + quarter[n] * 2 + about_one[n] * 2) * eighth;
    });
    check_modulo(899, LAST, [&](ll n) { return n < 2 ? Mod(0) : (factorial(n) - half[n] - about_one[n] * 2 + about_both[n] * 2) * eighth; });
    check_modulo(900, LAST, [&](ll n) { return (about_one[n] - about_both[n]) * inverse(2); });
    check_modulo(901, LAST / 2, [&](ll n) { return (half[2 * n] - quarter[2 * n] - about_both[2 * n]) * inverse(4); });
}

void test_bishops() {
    vector<Num> any{1}, covering{1};
    for (int n = 1; n <= 7; n++) {
        ll found = 0;
        set<vector<Square>> boards;
        vector<Square> bishops;
        // one of the diagonals x + y = 0, 1, ... after the other, with at most one bishop each
        const function<void(int, unsigned)> place = [&](int diagonal, unsigned used) {
            if ((int)bishops.size() == n) {
                found++;
                unsigned rising = 0;
                for (const auto &[x, y] : bishops) rising |= 1u << (x + y);
                for (int x = 0; x < n; x++)
                    for (int y = 0; y < n; y++)
                        if (!(rising >> (x + y) & 1) && !(used >> (x - y + n) & 1)) return;
                vector<Square> least;
                for (int symmetry = 0; symmetry < 8; symmetry++) {
                    vector<Square> image;
                    for (const Square &s : bishops) image.push_back(moved(s, symmetry, n));
                    sort(image.begin(), image.end());
                    if (least.empty() || image < least) least = image;
                }
                boards.insert(least);
                return;
            }
            if (diagonal > 2 * n - 2) return;
            place(diagonal + 1, used);
            for (int x = max(0, diagonal - n + 1); x <= min(diagonal, n - 1); x++) {
                const unsigned falling = 1u << (2 * x - diagonal + n);
                if (used & falling) continue;
                bishops.push_back({x, diagonal - x});
                place(diagonal + 1, used | falling);
                bishops.pop_back();
            }
        };
        place(0, 0);
        any.push_back(found);
        covering.push_back((ll)boards.size());
    }
    check_terms(2465, any);
    check_terms(5635, covering);
    check_modulo(2465, 390, [](ll n) {
        // k bishops on the diagonals of one color, from the shortest one on: each earlier bishop takes one square
        auto on_color = [n](ll color) {
            vector<ll> lengths;
            for (ll d = color; d <= 2 * n - 2; d += 2) lengths.push_back(min(d, 2 * n - 2 - d) + 1);
            sort(lengths.begin(), lengths.end());
            vector<Mod> ways{1};
            for (ll length : lengths) {
                ways.push_back(0);
                for (ll k = (ll)ways.size() - 1; k > 0; k--)
                    if (length >= k) ways[k] += ways[k - 1] * (length - k + 1);
            }
            ways.resize((size_t)n + 1);
            return ways;
        };
        if (n == 0) return Mod(1);
        const vector<Mod> black = on_color(0), white = on_color(1);
        Mod sum = 0;
        for (ll k = 0; k <= n; k++) sum += black[k] * white[n - k];
        return sum;
    });
}

void test_circular_permutations() {
    vector<Num> no_neighbors, patterns;
    for (int n = 1; n <= 8; n++) {
        vector<int> p((size_t)n);
        iota(p.begin(), p.end(), 0);
        ll kings = 0;
        set<vector<int>> orbits;
        do {
            bool apart = true;
            for (int i = 1; i < n && apart; i++) {
                const int step = (p[i] - p[i - 1] + n) % n;
                apart = step != 1 && step != n - 1;
            }
            kings += apart;
            vector<int> least;
            for (int s = 0; s < n; s++)
                for (int t = 0; t < n; t++) {
                    vector<int> image((size_t)n);
                    for (int i = 0; i < n; i++) image[(i + s) % n] = (p[i] + t) % n;
                    if (least.empty() || image < least) least = image;
                }
            orbits.insert(least);
        } while (next_permutation(p.begin(), p.end()));
        no_neighbors.push_back(kings);
        patterns.push_back((ll)orbits.size());
    }
    check_terms(2493, no_neighbors);
    check_terms(2619, patterns);
    // The set of those that are used, and the last one
    for (int n = 9; n <= 16; n++) {
        vector<vector<ll>> ways(1ULL << (n - 1), vector<ll>((size_t)n));  // starts with 0, which is one n-th of all
        ways[0][0] = 1;
        ll total = 0;
        for (size_t used = 0; used < ways.size(); used++)
            for (int last = 0; last < n; last++) {
                if (!ways[used][last]) continue;
                if (used + 1 == ways.size()) total += ways[used][last];
                for (int next = 1; next < n; next++)
                    if (!(used >> (next - 1) & 1) && (next - last + n) % n != 1 && (last - next + n) % n != 1)
                        ways[used | 1ULL << (next - 1)][next] += ways[used][last];
            }
        CHECK_EQUAL(term(2493, n).to_string(), (Num(total) * Num(n)).to_string());
    }
    // a shift of the rows and one of the columns that both have the order d leave (n/d)! d^(n/d) permutations as they are
    check_modulo(2619, 200, [](ll n) {
        Mod sum = 0;
        for (ll s = 0; s < n; s++)
            for (ll t = 0; t < n; t++) {
                const ll d = n / gcd(s, n);
                if (d == n / gcd(t, n)) sum += factorial(n / d) * power(d, n / d);
            }
        return sum * inverse(n * n);
    });
}

// ---- matrices with equal row and column sums ----

// n x n matrices with entries from 0 to most, where the rows and columns have the sum r: one row after the other, with how
// many columns still need 0, 1, ..., r
i128 equal_sums(int n, int r, int most) {
    map<vector<int>, i128> ways;
    vector<int> start((size_t)r + 1);
    start[r] = n;
    ways[start] = 1;
    for (int row = 0; row < n; row++) {
        map<vector<int>, i128> next;
        for (const auto &[columns, count] : ways) {
            // choices of entries for the columns that need the same
            const function<void(int, int, i128, vector<int> &)> fill = [&](int need, int left, i128 choices, vector<int> &after) {
                if (need == 0) {
                    if (left == 0) next[after] += choices;
                    return;
                }
                const function<void(int, int, int, i128)> split = [&](int entry, int same, int rest, i128 ways_here) {
                    if (entry == 0) {
                        after[need] += same;
                        fill(need - 1, rest, ways_here, after);
                        after[need] -= same;
                        return;
                    }
                    i128 chosen = 1;  // binomial(same, k)
                    for (int k = 0; k <= same && k * entry <= rest; k++) {
                        after[need - entry] += k;
                        split(entry - 1, same - k, rest - k * entry, ways_here * chosen);
                        after[need - entry] -= k;
                        chosen = chosen * (same - k) / (k + 1);
                    }
                };
                split(min(need, most), columns[need], left, choices);
            };
            vector<int> after((size_t)r + 1);
            after[0] = columns[0];
            fill(r, r, count, after);
        }
        ways = next;
    }
    vector<int> end((size_t)r + 1);
    end[0] = n;
    return ways[end];
}

void test_equal_sums() {
    for (const auto &[id, r, most, last] : vector<array<int, 4>>{{681, 2, 2, 16}, {1499, 2, 1, 16}, {1500, 3, 3, 14}, {1501, 3, 1, 14}})
        check_function(id, last, [&](ll n) { return to_num(equal_sums((int)n, r, most)); });
    // Matrices with the sum 2 are cycles of rows and columns. The first row is in one with k rows and k columns.
    for (bool twos : {true, false}) {
        vector<Mod> all{1};
        for (ll n = 1; n <= 500; n++) {
            Mod sum = twos ? all[n - 1] * n : Mod(0);
            for (ll k = 2; k <= n; k++)
                sum += choose(n - 1, k - 1) * choose(n, k) * factorial(k) * factorial(k - 1) * inverse(2) * all[n - k];
            all.push_back(sum);
        }
        check_modulo(twos ? 681 : 1499, all);
    }
}

// H(r), the number for a fixed n, is a polynomial of degree (n - 1)^2 with H(-1) = ... = H(1 - n) = 0 and
// H(-n - r) = (-1)^(n - 1) H(r): Ehrhart and Stanley.
void test_magic_squares() {
    for (const auto &[id, n, known, last] : vector<array<int, 4>>{{3438, 5, 7, 1500}, {3439, 6, 11, 1100}, {8552, 7, 5, 0}}) {
        vector<pair<ll, Mod>> points;
        vector<Num> expected;
        for (int r = 0; r < known; r++) {
            expected.push_back(to_num(equal_sums(n, r, r)));
            points.push_back({r, (expected.back() % Num(P)).small()});
            points.push_back({-n - r, points.back().second * (n % 2 ? 1 : -1)});
        }
        for (int r = 1; r < n; r++) points.push_back({-r, 0});
        for (int r = 0; r < known; r++) CHECK_EQUAL(term(id, r).to_string(), expected[(size_t)r].to_string());
        if (!last) continue;
        CHECK((int)points.size() > (n - 1) * (n - 1));
        for (ll x : {known, 20, 777, last}) {  // Lagrange's formula
            Mod value = 0;
            for (const auto &[a, y] : points) {
                Mod product = y;
                for (const auto &other : points)
                    if (other.first != a) product = product * (x - other.first) * inverse(a - other.first);
                value += product;
            }
            check_term_modulo(id, x, value);
        }
    }
}

// Symmetric n x n matrices with entries from 0 to most where every row has the sum 2
ll symmetric_with_sum_two(int n, int most, bool zero_diagonal, bool first_two = false) {
    Matrix m((size_t)n, vector<int>((size_t)n));
    ll found = 0;
    const function<void(int, int)> fill = [&](int i, int j) {
        if (i == n) {
            found++;
            return;
        }
        if (j == n) {
            if (accumulate(m[i].begin(), m[i].end(), 0) == 2) fill(i + 1, i + 1);
            return;
        }
        for (int entry = 0; entry <= most; entry++) {
            if (i == j && zero_diagonal && entry) break;
            if (first_two && i == 0 && j < 2 && entry != 1) continue;
            m[i][j] = m[j][i] = entry;
            if (accumulate(m[i].begin(), m[i].end(), 0) <= 2) fill(i, j + 1);
        }
        m[i][j] = m[j][i] = 0;
    };
    fill(0, 0);
    return found;
}

// How many graphs with n labeled points there are, if there are connected[k] connected ones with k points
vector<Mod> from_components(const vector<Mod> &connected) {
    vector<Mod> all{1};
    for (ll n = 1; n < (ll)connected.size(); n++) {
        Mod sum = 0;
        for (ll k = 1; k <= n; k++) sum += choose(n - 1, k - 1) * connected[k] * all[n - k];
        all.push_back(sum);
    }
    return all;
}

void test_symmetric_matrices() {
    vector<Num> next_to_first{1};
    for (int n = 1; n <= 7; n++) next_to_first.push_back(symmetric_with_sum_two(n + 1, 1, false, true));
    check_terms(1495, next_to_first);
    check_function(985, 8, [](ll n) { return Num(symmetric_with_sum_two((int)n, 2, false)); });
    check_function(986, 8, [](ll n) { return Num(symmetric_with_sum_two((int)n, 1, false)); });
    check_function(1205, 8, [](ll n) { return Num(symmetric_with_sum_two((int)n, 1, true)); });
    check_function(2137, 8, [](ll n) { return Num(symmetric_with_sum_two((int)n, 2, true)); });
    // Cycles of 3 points or more, a pair with an entry 2, a point with a 2, and paths with a 1 for both ends
    constexpr ll LAST = 600;
    const Mod half = inverse(2);
    vector<Mod> cycles(LAST + 1), paths(LAST + 1);
    for (ll k = 2; k <= LAST; k++) {
        if (k > 2) cycles[k] = factorial(k - 1) * half;
        paths[k] = factorial(k) * half;
    }
    auto sum = [](const vector<Mod> &a, const vector<Mod> &b) {
        vector<Mod> result = a;
        for (size_t i = 0; i < a.size(); i++) result[i] += b[i];
        return result;
    };
    vector<Mod> with_twos = cycles;
    with_twos[2] = 1;
    check_modulo(1205, from_components(cycles));
    check_modulo(2137, from_components(with_twos));
    const vector<Mod> zero_one = from_components(sum(cycles, paths));
    check_modulo(986, zero_one);
    with_twos[1] = 1;
    check_modulo(985, from_components(sum(with_twos, paths)));
    check_modulo(1495, LAST, [&](ll n) {  // the path of the first point has k points
        if (n == 0) return Mod(1);
        Mod total = 0;
        for (ll k = 2; k <= n + 1; k++) total += factorial(n - 1) * inverse(factorial(n + 1 - k)) * zero_one[n + 1 - k];
        return total;
    });
}

// A symmetric doubly stochastic matrix is an extreme point if no other one is 0 where it is: its equations then have only one
// solution. The entries of an extreme point are 0, 1/2 and 1.
void test_extreme_points() {
    auto count = [](int n) {
        ll found = 0;
        vector<pair<int, int>> places;
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++) places.push_back({i, j});
        Matrix m((size_t)n, vector<int>((size_t)n));  // twice the entries
        const function<void(size_t)> fill = [&](size_t at) {
            if (at < places.size()) {
                const auto [i, j] = places[at];
                for (int entry = 0; entry <= 2; entry++) {
                    m[i][j] = m[j][i] = entry;
                    if (accumulate(m[i].begin(), m[i].end(), 0) <= 2 && accumulate(m[j].begin(), m[j].end(), 0) <= 2) fill(at + 1);
                }
                m[i][j] = m[j][i] = 0;
                return;
            }
            for (const auto &row : m)
                if (accumulate(row.begin(), row.end(), 0) != 2) return;
            // the rank of the columns, one for each entry that isn't 0, with elimination modulo P
            vector<vector<Mod>> columns;
            for (const auto &[i, j] : places)
                if (m[i][j]) {
                    columns.emplace_back((size_t)n);
                    columns.back()[i] += 1;
                    if (i != j) columns.back()[j] += 1;
                }
            size_t rank = 0;
            for (int row = 0; row < n; row++) {
                size_t pivot = rank;
                while (pivot < columns.size() && columns[pivot][row] == Mod(0)) pivot++;
                if (pivot == columns.size()) continue;
                swap(columns[rank], columns[pivot]);
                const Mod inverted = inverse(columns[rank][row]);
                for (size_t other = rank + 1; other < columns.size(); other++) {
                    const Mod factor = columns[other][row] * inverted;
                    for (int k = 0; k < n; k++) columns[other][k] = columns[other][k] - factor * columns[rank][k];
                }
                rank++;
            }
            found += rank == columns.size();
        };
        fill(0);
        return Num(found);
    };
    check_function(6847, 6, count);
    vector<Mod> connected(601);  // a point, a pair, or an odd cycle with 1/2
    connected[1] = connected[2] = 1;
    for (ll k = 3; k <= 600; k += 2) connected[k] = factorial(k - 1) * inverse(2);
    check_modulo(6847, from_components(connected));
}

// ---- Latin rectangles ----

ll permanent(const vector<unsigned> &rows) {
    vector<ll> ways(1ULL << rows.size());
    ways[0] = 1;
    for (size_t used = 0; used < ways.size(); used++)
        if (ways[used])
            for (unsigned free = rows[(size_t)__builtin_popcountll(used) % rows.size()] & ~(unsigned)used; free && used + 1 < ways.size(); free &= free - 1)
                ways[used | (free & -free)] += ways[used];
    return ways.back();
}

void test_latin_rectangles() {
    // The first row is 0, 1, ..., and the last one is counted with a permanent.
    auto count = [](int n, int rows) {
        ll found = 0;
        vector<unsigned> allowed((size_t)n);
        for (int i = 0; i < n; i++) allowed[i] = ((1u << n) - 1) & ~(1u << i);
        const function<void(int)> add_row = [&](int row) {
            if (row == rows - 1) {
                found += permanent(allowed);
                return;
            }
            const function<void(int, unsigned)> fill = [&](int i, unsigned used) {
                if (i == n) {
                    add_row(row + 1);
                    return;
                }
                for (int x = 0; x < n; x++) {
                    const unsigned bit = 1u << x;
                    if (!(allowed[i] & bit) || (used & bit)) continue;
                    allowed[i] ^= bit;
                    fill(i + 1, used | bit);
                    allowed[i] ^= bit;
                }
            };
            fill(0, 0);
        };
        add_row(1);
        return found;
    };
    vector<Num> three{1}, three_reduced, four, four_reduced;
    for (int n = 1; n <= 7; n++) {
        const ll all = n < 3 ? 0 : count(n, 3);
        three.push_back(all);
        if (n >= 3) three_reduced.push_back(all / ((n - 1) * (n - 2)));  // the first column is in order, too
    }
    for (int n = 4; n <= 6; n++) {
        const ll all = count(n, 4);
        four.push_back(all);
        four_reduced.push_back(all / ((n - 1) * (n - 2) * (n - 3)));
    }
    check_terms(186, three);
    check_terms(1623, three_reduced);
    check_terms(3170, four);
    check_terms(573, four_reduced);
    // Riordan's formula, from derangements and the menage numbers
    vector<Mod> derangements{1, 0}, menage{1, -1};
    for (ll n = 2; n <= 700; n++) {
        derangements.push_back((derangements[n - 1] + derangements[n - 2]) * (n - 1));
        Mod sum = 0;
        for (ll k = 0; k <= n; k++) sum += Mod(k % 2 ? -1 : 1) * (2 * n) * inverse(2 * n - k) * choose(2 * n - k, k) * factorial(n - k);
        menage.push_back(sum);
    }
    auto riordan = [&](ll n) {
        Mod sum = 0;
        for (ll k = 0; 2 * k <= n; k++) sum += choose(n, k) * derangements[n - k] * derangements[k] * menage[n - 2 * k];
        return sum;
    };
    check_modulo(186, 700, riordan);
    check_modulo(1623, 700, [&](ll n) { return riordan(n) * inverse((n - 1) * (n - 2)); });
    // Both sequences with 4 rows belong together
    for (ll n : {8, 90, 101}) CHECK_EQUAL(term(3170, n).to_string(), (term(573, n) * Num((n - 1) * (n - 2) * (n - 3))).to_string());
}

// 4 x n rectangles by the cycles of the second row, and one third row after the other
void test_latin_rectangles_with_7_columns() {
    constexpr int n = 7;
    vector<int> first((size_t)n), third;
    iota(first.begin(), first.end(), 0);
    third = first;
    map<vector<int>, pair<ll, vector<int>>> types;  // the second rows without fixed points, by their cycles
    vector<int> second = first;
    do {
        vector<int> lengths;
        for (int i = 0; i < n; i++) {
            int length = 1;
            for (int j = second[i]; j != i; j = second[j]) length++;
            lengths.push_back(length);
        }
        sort(lengths.begin(), lengths.end());
        if (lengths[0] == 1) continue;
        types[lengths].first++;
        types[lengths].second = second;
    } while (next_permutation(second.begin(), second.end()));
    Num total = 0;
    do {
        for (const auto &[lengths, type] : types) {
            vector<unsigned> allowed;
            for (int i = 0; i < n && third[i] != i && third[i] != type.second[i]; i++)
                allowed.push_back(((1u << n) - 1) & ~(1u << i | 1u << third[i] | 1u << type.second[i]));
            if ((int)allowed.size() == n) total = total + Num(type.first) * Num(permanent(allowed));
        }
    } while (next_permutation(third.begin(), third.end()));
    CHECK_EQUAL(term(3170, n).to_string(), total.to_string());
}

// ---- alternating sign matrices ----

// Calls visit(row, after) for each row of 0, 1 and -1 whose sums from the left are 0 or 1 and end with 1, where the columns
// have the sums 0 or 1 before and after it. "before" and "after" have a bit for each column.
template <class Visit> void for_each_sign_row(int n, unsigned before, Visit visit) {
    vector<int> row((size_t)n);
    const function<void(int, int, unsigned)> fill = [&](int i, int sum, unsigned after) {
        if (i == n) {
            if (sum == 1) visit(row, after);
            return;
        }
        row[i] = 0;
        fill(i + 1, sum, after);
        row[i] = before >> i & 1 ? -1 : 1;  // the only other entry that this column allows
        if (sum + row[i] == 0 || sum + row[i] == 1) fill(i + 1, sum + row[i], after ^ 1u << i);
        row[i] = 0;
    };
    fill(0, 0, before);
}

bool palindrome(const vector<int> &row) { return equal(row.begin(), row.end(), row.rbegin()); }

// How many ways there are to fill the first rows, by the sums of the columns
map<unsigned, i128> first_sign_rows(int n, int rows, bool only_palindromes) {
    map<unsigned, i128> ways{{0, 1}};
    for (int r = 0; r < rows; r++) {
        map<unsigned, i128> next;
        for (const auto &[before, count] : ways)
            for_each_sign_row(n, before, [&](const vector<int> &row, unsigned after) {
                if (!only_palindromes || palindrome(row)) next[after] += count;
            });
        ways = next;
    }
    return ways;
}

void test_alternating_sign_matrices() {
    vector<Num> vertical, half_turn, both, of_the_cube;
    for (int n = 0; n <= 6; n++) {
        const int size = 2 * n + 1;
        vertical.push_back(to_num(first_sign_rows(size, size, true)[(1u << size) - 1]));
        i128 sum = 0;  // the row in the middle has to complete the columns, whose other half is the same
        for (const auto &[before, count] : first_sign_rows(size, n, true))
            for_each_sign_row(size, before, [&, before = before, count = count](const vector<int> &, unsigned after) {
                if ((after ^ before) == (1u << size) - 1) sum += count;
            });
        both.push_back(to_num(sum));
    }
    for (int n = 1; n <= 13; n++) {
        auto turned = [n](unsigned bits) {
            unsigned result = 0;
            for (int i = 0; i < n; i++) result |= (bits >> i & 1) << (n - 1 - i);
            return result;
        };
        i128 sum = 0;  // the second half of the rows is the first one, turned around
        const unsigned all = (1u << n) - 1;
        for (const auto &[before, count] : first_sign_rows(n, n / 2, false)) {
            if (n % 2 == 0) sum += (before ^ turned(before)) == all ? count : 0;
            else
                for_each_sign_row(n, before, [&, before = before, count = count](const vector<int> &row, unsigned after) {
                    if (palindrome(row) && (after ^ turned(before)) == all) sum += count;
                });
        }
        half_turn.push_back(to_num(sum));
    }
    check_terms(5156, vertical);
    check_terms(5161, both);
    check_terms(5158, half_turn);
    of_the_cube.push_back(1);
    for (int n = 1; n <= 6; n++) of_the_cube.push_back(half_turn[2 * n - 1] / to_num(first_sign_rows(n, n, false)[(1u << n) - 1]));
    check_terms(6366, of_the_cube);
    // Cyclically symmetric plane partitions are also a determinant (Andrews): 1 on the diagonal, and binomial(i + j, i)
    check_modulo(6366, 130, [](ll n) {
        vector<vector<Mod>> m((size_t)n, vector<Mod>((size_t)n));
        for (ll i = 0; i < n; i++)
            for (ll j = 0; j < n; j++) m[i][j] = choose(i + j, i) + Mod(i == j);
        Mod result = 1;
        for (ll k = 0; k < n; k++) {
            CHECK(!(m[k][k] == Mod(0)));
            result = result * m[k][k];
            const Mod inverted = inverse(m[k][k]);
            for (ll i = k + 1; i < n; i++) {
                const Mod factor = m[i][k] * inverted;
                for (ll j = k; j < n; j++) m[i][j] = m[i][j] - factor * m[k][j];
            }
        }
        return result;
    });
}

void test_quarter_turns() {
    for (int n = 1; n <= 7; n++) {
        ll found = 0;
        Matrix m;
        const function<void(unsigned)> add_row = [&](unsigned before) {
            const int r = (int)m.size();
            if (r == n) {
                if (before + 1 != 1u << n) return;
                bool same = true;
                for (int i = 0; i < n; i++)
                    for (int j = 0; j < n; j++) same &= m[i][j] == m[j][n - 1 - i];
                found += same;
                return;
            }
            for_each_sign_row(n, before, [&](const vector<int> &row, unsigned after) {
                m.push_back(row);
                add_row(after);
                m.pop_back();
            });
        };
        add_row(0);
        CHECK_EQUAL(term(5160, n).to_string(), Num(found).to_string());
    }
}

void test_symmetric_sign_matrices() {
    // From the diagonal on. The sums of the columns above row i are also the sums of the rows before column i.
    check_function(5163, 16, [](ll n) {
        map<unsigned, i128> ways{{0, 1}};
        for (int i = 0; i < n; i++) {
            map<unsigned, i128> next;
            for (const auto &[before, count] : ways) {
                const function<void(int, int, unsigned)> fill = [&, count = count, before = before](int j, int sum, unsigned after) {
                    if (j == n) {
                        if (sum == 1) next[after & ~((2u << i) - 1)] += count;
                        return;
                    }
                    fill(j + 1, sum, after);
                    if (j == i) {  // the entry on the diagonal only counts for the row
                        fill(j + 1, 1 - sum, after);
                        return;
                    }
                    const int entry = before >> j & 1 ? -1 : 1;
                    if (sum + entry == 0 || sum + entry == 1) fill(j + 1, sum + entry, after ^ 1u << j);
                };
                fill(i, before >> i & 1, before);
            }
            ways = next;
        }
        return to_num(ways[0]);
    });
}

// ---- lines, trees and orbits ----

void test_lines_in_a_grid() {
    const array<int, 11> ids{938, 18808, 18809, 18810, 18811, 18812, 18813, 18814, 18815, 18816, 18817};
    // each line from its first point on, in each direction without a common factor
    auto count = [](int n) {
        array<ll, 11> result{};
        for (int dx = 0; dx < n; dx++)
            for (int dy = dx ? 1 - n : 1; dy < n; dy++) {
                if (gcd(dx, dy) != 1) continue;
                for (int x = 0; x < n; x++)
                    for (int y = 0; y < n; y++) {
                        auto inside = [n](int a, int b) { return a >= 0 && a < n && b >= 0 && b < n; };
                        if (inside(x - dx, y - dy)) continue;
                        ll points = 0;
                        for (int a = x, b = y; inside(a, b); a += dx, b += dy) points++;
                        result[0] += points * (points - 1) * (points - 2) / 6;
                        result[1] += points > 1;
                        if (points >= 2 && points <= 10) result[(size_t)points]++;
                    }
            }
        return result;
    };
    array<vector<Num>, 11> expected;
    for (int n = 1; n <= 36; n++) {
        const auto numbers = count(n);
        for (size_t i = 0; i < ids.size(); i++) expected[i].push_back(numbers[i]);
    }
    for (size_t i = 0; i < ids.size(); i++) {
        if (find_native(ids[i])->offset == 0) expected[i].insert(expected[i].begin(), Num(0));
        check_terms(ids[i], expected[i]);
    }
    // Lines with k points or more, counted once for each k points in a row on them
    const ll n = 1100;
    vector<i128> rows(14);
    for (ll k = 2; k < 14; k++)
        for (ll dx = 0; dx * (k - 1) < n; dx++)
            for (ll dy = 0; dy * (k - 1) < n; dy++)
                if (gcd(dx, dy) == 1) rows[(size_t)k] += (dx && dy ? 2 : 1) * (n - (k - 1) * dx) * (n - (k - 1) * dy);
    CHECK_EQUAL(term(18808, n).to_string(), to_num(rows[2] - rows[3]).to_string());
    for (size_t k = 2; k <= 10; k++) CHECK_EQUAL(term(ids[k], n).to_string(), to_num(rows[k] - 2 * rows[k + 1] + rows[k + 2]).to_string());
    i128 triples = 0;  // by the two points at the ends
    for (ll x = 0; x < n; x++)
        for (ll y = 0; y < n; y++)
            if (x || y) triples += (x && y ? 2 : 1) * (i128)(n - x) * (n - y) * (gcd(x, y) - 1);
    CHECK_EQUAL(term(938, n).to_string(), to_num(triples).to_string());
}

void test_spanning_trees() {
    for (int n = 1; n <= 3; n++) {  // each set of edges
        vector<pair<int, int>> edges;
        for (int i = 0; i < n * n; i++) {
            if (i % n + 1 < n) edges.push_back({i, i + 1});
            if (i + n < n * n) edges.push_back({i, i + n});
        }
        ll found = 0;
        for (unsigned set = 0; set < 1u << edges.size(); set++) {
            if (__builtin_popcount(set) != n * n - 1) continue;
            vector<int> part((size_t)(n * n));
            iota(part.begin(), part.end(), 0);
            bool tree = true;
            for (size_t e = 0; e < edges.size() && tree; e++) {
                if (!(set >> e & 1)) continue;
                const int a = part[edges[e].first], b = part[edges[e].second];
                tree = a != b;
                for (int &p : part)
                    if (p == a) p = b;
            }
            found += tree;
        }
        CHECK_EQUAL(term(7341, n).to_string(), Num(found).to_string());
    }
    // The matrix-tree theorem for all points but the last one. The matrix is 0 further than n from the diagonal.
    for (ll n : {4, 5, 12, 33, 50}) {
        const ll size = n * n - 1;
        vector<vector<Mod>> m((size_t)size, vector<Mod>((size_t)(2 * n + 1)));
        for (ll i = 0; i < size; i++) {
            const ll x = i / n, y = i % n;
            m[i][n] = (x > 0) + (x + 1 < n) + (y > 0) + (y + 1 < n);
            if (y > 0) m[i][n - 1] = -1;
            if (y + 1 < n) m[i][n + 1] = -1;
            m[i][0] = m[i][2 * n] = -1;
        }
        Mod trees = 1;
        for (ll k = 0; k < size; k++) {
            trees = trees * m[k][n];
            const Mod inverted = inverse(m[k][n]);
            for (ll i = k + 1; i <= min(size - 1, k + n); i++) {
                const Mod factor = m[i][n + k - i] * inverted;
                for (ll j = k; j <= min(size - 1, k + n); j++) m[i][n + j - i] = m[i][n + j - i] - factor * m[k][n + j - k];
            }
        }
        check_term_modulo(7341, n, trees);
    }
}

// Matrices of 0 and 1 up to permutations of the rows and columns, and maybe complements of columns: joins each one with those
// that a single exchange or complement gives
ll binary_orbits(int rows, int columns, bool complements) {
    vector<unsigned> parent(1ULL << (rows * columns));
    iota(parent.begin(), parent.end(), 0);
    auto root = [&](unsigned x) {
        while (parent[x] != x) x = parent[x] = parent[parent[x]];
        return x;
    };
    unsigned column = 0;
    for (int r = 0; r < rows; r++) column |= 1u << (r * columns);
    const unsigned row = (1u << columns) - 1;
    ll orbits = (ll)parent.size();
    auto join = [&](unsigned a, unsigned b) {
        a = root(a), b = root(b);
        if (a != b) parent[a] = b, orbits--;
    };
    auto exchange = [](unsigned x, unsigned places, int distance) {
        const unsigned different = (x ^ x >> distance) & places;
        return x ^ different ^ different << distance;
    };
    for (unsigned x = 0; x < parent.size(); x++) {
        for (int r = 0; r + 1 < rows; r++) join(x, exchange(x, row << (r * columns), columns));
        for (int c = 0; c + 1 < columns; c++) join(x, exchange(x, column << c, 1));
        if (complements) join(x, x ^ column);
    }
    return orbits;
}

struct Cycles {
    vector<pair<int, bool>> parts;  // lengths, and whether the cycle has an odd number of complements
    Mod weight;                     // 1 / the number of permutations that commute with it
};
vector<Cycles> all_cycles(int n, bool complements) {
    vector<Cycles> result;
    vector<pair<int, bool>> parts;
    const function<void(int, int, bool, int, Mod)> choose_part = [&](int left, int length, bool odd, int same, Mod weight) {
        if (left == 0) {
            result.push_back({parts, inverse(weight)});
            return;
        }
        for (int next = min(left, length); next >= 1; next--)
            for (bool next_odd : {true, false}) {
                if (next_odd && (!complements || (next == length && !odd))) continue;
                const int count = next == length && odd == next_odd ? same + 1 : 1;
                parts.push_back({next, next_odd});
                choose_part(left - next, next, next_odd, count, weight * next * count * (complements ? 2 : 1));
                parts.pop_back();
            }
    };
    choose_part(n, n + 1, true, 0, 1);
    return result;
}

// Burnside's lemma, with each type of rows and columns
Mod binary_orbits_modulo(int rows, int columns, bool complements) {
    const vector<Cycles> of_rows = all_cycles(rows, false), of_columns = all_cycles(columns, complements);
    Mod sum = 0;
    for (const Cycles &a : of_rows)
        for (const Cycles &b : of_columns) {
            ll free = 0;
            bool possible = true;
            for (const auto &[i, unused] : a.parts)
                for (const auto &[k, odd] : b.parts) {
                    free += gcd(i, k);
                    if (odd && lcm(i, k) / k % 2) possible = false;
                }
            if (possible) sum += a.weight * b.weight * power(2, free);
        }
    return sum;
}

void test_matrices_up_to_permutations() {
    struct Row {
        int id, more;
        bool complements;
    };
    for (const auto &[id, more, complements] : vector<Row>{{2724, 0, false}, {2725, 1, false}, {2728, 2, false}, {6383, 0, true}}) {
        CHECK_EQUAL(term(id, 0).to_string(), "1");
        for (int n = 1; n <= (more == 2 ? 3 : 4); n++)
            CHECK_EQUAL(term(id, n).to_string(), Num(binary_orbits(n, n + more, complements)).to_string());
        for (int n = 5; n <= 14; n++) check_term_modulo(id, n, binary_orbits_modulo(n, n + more, complements));
    }
}

void test_matrices_with_4_rows() {
    // The columns are n of the 16 columns with 4 entries, in any order. A permutation of the rows, and for A006382 also
    // complements of them, moves these 16.
    for (bool complements : {false, true}) {
        const int id = complements ? 6382 : 6148;
        for (int n = 1; n <= 4; n++)
            CHECK_EQUAL(term(id, n).to_string(), Num(complements ? binary_orbits(n, 4, true) : binary_orbits(4, n, false)).to_string());
        constexpr ll LAST = 3000;
        vector<Mod> sums(LAST + 1);
        array<int, 4> order{0, 1, 2, 3};
        ll moves = 0;
        do
            for (unsigned flipped = 0; flipped < (complements ? 16u : 1u); flipped++) {
                moves++;
                vector<Mod> series(LAST + 1);
                series[0] = 1;
                vector<bool> seen(16);
                for (unsigned start = 0; start < 16; start++) {
                    ll length = 0;
                    for (unsigned x = start; !seen[x]; length++) {
                        seen[x] = true;
                        unsigned image = 0;
                        for (int i = 0; i < 4; i++) image |= (x >> i & 1) << order[i];
                        x = image ^ flipped;
                    }
                    for (ll i = length; length && i <= LAST; i++) series[i] += series[i - length];
                }
                for (ll i = 0; i <= LAST; i++) sums[i] += series[i];
            }
        while (next_permutation(order.begin(), order.end()));
        for (Mod &x : sums) x = x * inverse(moves);
        check_modulo(id, sums);
    }
}

// ---- walks and paths ----

void test_pieces_on_a_board() {
    auto walks = [](bool knight, int x, int y) {
        vector<Mod> result;
        vector<vector<Mod>> now(8, vector<Mod>(8));
        now[0][0] = 1;
        for (int n = 0; n <= 1200; n++) {
            result.push_back(now[x][y]);
            vector<vector<Mod>> next(8, vector<Mod>(8));
            for (int a = 0; a < 64; a++)
                for (int b = 0; b < 64; b++) {
                    const int dx = abs(a / 8 - b / 8), dy = abs(a % 8 - b % 8);
                    if (knight ? dx * dy == 2 : max(dx, dy) == 1) next[b / 8][b % 8] += now[a / 8][a % 8];
                }
            now = next;
        }
        return result;
    };
    check_modulo(25596, walks(false, 0, 0));
    check_modulo(25597, walks(false, 7, 7));
    check_modulo(25598, walks(false, 7, 0));
    check_modulo(25600, walks(true, 0, 0));
    check_modulo(25601, walks(true, 7, 7));
    check_modulo(25602, walks(true, 7, 0));
}

// Paths from a corner of a grid, one by one. Each edge is used at most once, and each point unless "crossing" is true.
ll walk_paths(int width, int layers, int end, bool crossing, bool all_points) {
    ll found = 0;
    set<pair<int, int>> edges;
    vector<int> visits((size_t)(width * layers));
    const int target = end < 0 ? 0 : (layers - 1) * width + end;  // or a cycle
    const function<void(int, int)> go = [&](int at, int visited) {
        if (at == target && (end >= 0 || visited > 1)) {
            found += !all_points || visited == width * layers + (end < 0);
            if (!crossing) return;
        }
        visits[at]++;
        for (const int by : {1, -1, width, -width}) {
            const int next = at + by;
            if (next < 0 || next >= width * layers || (abs(by) == 1 && width > 1 && next / width != at / width)) continue;
            if (width == 1 && abs(by) == 1 && by != width && by != -width) continue;
            if (!crossing && visits[next] && !(end < 0 && next == 0 && visited > 2)) continue;
            if (!edges.insert(minmax(at, next)).second) continue;
            go(next, visited + 1);
            edges.erase(minmax(at, next));
        }
        visits[at]--;
    };
    go(0, 1);
    return end < 0 ? found / 2 : found;
}

void test_paths_in_a_grid() {
    check_function(5390, 3, [](ll n) { return Num(walk_paths(6, 2 * (int)n, -1, false, true)); });
    check_function(5391, 2, [](ll n) { return Num(walk_paths(8, 2 * (int)n, -1, false, true)); });
    check_function(14584, 6, [](ll n) { return Num(n ? walk_paths(5, (int)n, 4, false, true) : 0); });
    check_function(14585, 6, [](ll n) { return Num(n ? walk_paths(5, (int)n, 0, false, true) : 0); });
    check_function(7787, 5, [](ll n) { return Num(walk_paths(5, (int)n, 4, false, false)); });
    for (int k = 3; k <= 8; k++)
        check_function(13992 + k - 3, k == 3 ? 5 : k == 4 ? 4 : 3,
                       [k](ll n) { return Num(n ? walk_paths(k + 1, (int)n, k, true, false) : 1); });
    // The same grids from the other side. That compares each width with all others.
    for (const auto kind : {GridPaths::HAMILTONIAN, GridPaths::ANY, GridPaths::EDGE_DISJOINT}) {
        vector<vector<BigInt>> all;
        for (int width = 1; width <= 9; width++) all.push_back(count_grid_paths({width, 0, width - 1, kind}, 9, no_limits));
        for (size_t a = 0; a < all.size(); a++)
            for (size_t b = 0; b < a; b++) CHECK_EQUAL(all[a][b].to_string(), all[b][a].to_string());
    }
    vector<vector<BigInt>> cycles;
    for (int width = 2; width <= 9; width++) cycles.push_back(count_grid_paths({width, -1, -1, GridPaths::HAMILTONIAN}, 9, no_limits));
    for (size_t a = 0; a < cycles.size(); a++)
        for (size_t b = 0; b < a; b++) CHECK_EQUAL(cycles[a][b + 1].to_string(), cycles[b][a + 1].to_string());
}

void test_other_formulas() {
    // directed animals: walks with the steps -1, 0 and 1 above 0 from 2 on
    constexpr ll LAST = 1500;
    vector<Mod> now(LAST + 4), walks{0};
    now[2] = 1;
    for (ll n = 1; n <= LAST; n++) {
        walks.push_back(accumulate(now.begin(), now.end(), Mod(0)));
        vector<Mod> next(now.size());
        for (size_t i = 0; i < now.size(); i++) {
            if (i) next[i] += now[i - 1];
            next[i] += now[i];
            if (i + 1 < now.size()) next[i] += now[i + 1];
        }
        now = next;
    }
    check_modulo(5774, walks);
    // A003169: the series y with y (1 - y)^2 = x (1 + y)
    vector<Mod> y{0, 1}, square{0, 0}, cube{0, 0};
    for (size_t n = 2; n <= 700; n++) {
        Mod second = 0, third = 0;
        for (size_t i = 1; i < n; i++) second += y[i] * y[n - i];
        square.push_back(second);
        for (size_t i = 1; i < n; i++) third += y[i] * square[n - i];
        cube.push_back(third);
        y.push_back(y[n - 1] + square[n] * 2 - cube[n]);
    }
    check_modulo(3169, {y.begin() + 1, y.end()});
    check_modulo(6675, 500, [](ll n) {  // with harmonic numbers
        Mod harmonic = 0;
        for (ll k = 1; k <= n; k++) harmonic += inverse(k);
        return n ? factorial(n) * n * (harmonic - 1) : Mod(0);
    });
    // the coefficient of t^2 in the product of (n - i) - i t for 0 < i < n, times n
    check_modulo(6676, 300, [](ll n) {
        array<Mod, 3> product{1, 0, 0};
        for (ll i = 1; i < n; i++)
            for (int k = 2; k >= 0; k--) product[k] = product[k] * (n - i) - (k ? product[k - 1] * i : Mod(0));
        return product[2] * n;
    });
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_two_by_two_matrices,
                                   test_determinant_one,
                                   test_binary_matrices,
                                   test_unitriangular_involutions,
                                   test_zero_one_matrices,
                                   test_singular_matrices_with_different_rows,
                                   test_squares_of_a_board,
                                   test_rooks,
                                   test_bishops,
                                   test_circular_permutations,
                                   test_equal_sums,
                                   test_magic_squares,
                                   test_symmetric_matrices,
                                   test_extreme_points,
                                   test_latin_rectangles,
                                   test_latin_rectangles_with_7_columns,
                                   test_alternating_sign_matrices,
                                   test_quarter_turns,
                                   test_symmetric_sign_matrices,
                                   test_lines_in_a_grid,
                                   test_spanning_trees,
                                   test_matrices_up_to_permutations,
                                   test_matrices_with_4_rows,
                                   test_pieces_on_a_board,
                                   test_paths_in_a_grid,
                                   test_other_formulas};
    return run_part(tests, argc, argv);
}
