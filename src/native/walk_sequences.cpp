// The sequences of WL-1: walks and paths, https://oeis.org/A... Most are rows of a table for a
// method from another file: the walks of walks.cpp, the paths in strips of strip_paths.cpp, formulas, generating functions
// and linear recurrences. A formula is used where it gets further than the walks themselves. tests/test_walks.cpp compares
// all of them with walks that are counted directly. The walks that visit no point twice are in self_avoiding_walks.cpp.

#include <cmath>

#include "native/generating_functions.hpp"
#include "native/tools.hpp"
#include "native/walks.hpp"
#include "num/big_math.hpp"

namespace {

struct FormulaRow {
    int id;
    ll offset, largest;
    string formula;
    vector<Num> first = {};  // the terms before the formula starts
};

// Walks on the square lattice with n steps that stay in the quadrant x >= 0, y >= 0 and end on the line y = k. For k = 0,
// there are as many that stay in 0 <= y <= x and end anywhere. By the reflection principle: Guy, Krattenthaler and Sagan,
// "Lattice paths, reflections, & dimension-changing bijections", Ars Combin. 34 (1992), 3.
string column_of_walks(int k) {
    const string m = "n-" + std::to_string(k);
    auto product = [](const string &m) {
        return "binomial(n+1,ceiling((" + m + ")/2))*binomial(n,floor((" + m + ")/2))";
    };
    return product(m) + "-if(n=" + std::to_string(k) + ",0," + product(m + "-1") + ")";
}

const vector<FormulaRow> FORMULAS{
    {1451, 0, 40000, "(5*n)!/((3*n)!*n!^2)"},
    // closed walks on the honeycomb (2n steps), diamond (2n), cubic (2n), hexagonal (n) and f.c.c. lattice (n). The
    // recurrences are those in the entries
    {2893, 0, 20000, "((10*n^2-10*n+3)*a(n-1)-9*(n-1)^2*a(n-2))/n^2", {1, 3}},
    {2895, 0, 20000, "(2*(2*n-1)*(5*n^2-5*n+2)*a(n-1)-64*(n-1)^3*a(n-2))/n^3", {1, 4}},
    {2896, 0, 20000, "(2*(2*n-1)*(10*n^2-10*n+3)*a(n-1)-36*(n-1)*(2*n-1)*(2*n-3)*a(n-2))/n^3", {1, 6}},
    {2898, 0, 20000, "(n*(n-1)*a(n-1)+24*(n-1)^2*a(n-2)+36*(n-1)*(n-2)*a(n-3))/n^2", {1, 0, 6}},
    {2899, 0, 20000,
     "(2*n*(2*n-1)*(n-1)*a(n-1)+16*(n-1)*(5*n^2-10*n+6)*a(n-2)+96*(n-1)*(n-2)*(2*n-3)*a(n-3))/n^3", {1, 0, 12}},
    {3584, 0, 1000000, "3*2^(n-1)*binomial(2*n,n)/((n+1)*(n+2))+2^(n-2)*binomial(2*n,n)"},  // A000257(n) + A069720(n)
    {5558, 0, 500000, column_of_walks(0)},
    {5559, 1, 500000, column_of_walks(1)},
    {5560, 2, 500000, column_of_walks(2)},
    {5561, 3, 500000, column_of_walks(3)},
    {5562, 4, 500000, column_of_walks(4)},
    {5566, 0, 500000, "binomial(n,floor(n/2))*binomial(n+1,floor((n+1)/2))"},
    // Walks in the quadrant with n + 4 steps that end on the line x + y = n, from Guy's letter in the entry. Two steps go
    // back, so the reflection principle gives a sum over the end points of binomial(n + 4, x + 2d) times a polynomial in n
    // and x of degree 2, for d = 0, 1 and 2. That sum is (a polynomial in n) 2^n + (another one), of degree 2 each.
    {5567, 0, 1000000, "n^2+11*n+26+(8*n^2+24*n-16)*2^n"},
    // The same with 2n steps that end on x + y = 2. Those that end at (x, y) with N steps are (x + 1) (y + 1) N! (N + 2)!
    // divided by the factorials of (N - x - y)/2, (N + x - y)/2 + 1, (N - x + y)/2 + 1 and (N + x + y)/2 + 2.
    {5569, 1, 50000, "6*(2*n)!*(2*n+2)!/((n-1)!*n!*(n+2)!*(n+3)!)+4*(2*n)!*(2*n+2)!/((n-1)!*(n+1)!^2*(n+3)!)"},
    {5700, 0, 50000, "6*(2*n)!*(2*n+2)!/(n!*(n+1)!*(n+2)!*(n+3)!)"},
    {5789, 0, 50000, "2*(3*n)!/(n!*(n+1)!*(n+2)!)"},
    // k Dyck paths, none below the one before: determinants of Catalan numbers
    {6149, 0, 30000, "720*(2*n)!*(2*n+2)!*(2*n+4)!/(n!*(n+1)!*(n+2)!*(n+3)!*(n+4)!*(n+5)!)"},
    {6150, 0, 25000, "3628800*(2*n)!*(2*n+2)!*(2*n+4)!*(2*n+6)!/(n!*(n+1)!*(n+2)!*(n+3)!*(n+4)!*(n+5)!*(n+6)!*(n+7)!)"},
    {6151, 0, 20000,
     "1316818944000*(2*n)!*(2*n+2)!*(2*n+4)!*(2*n+6)!*(2*n+8)!/(n!*(n+1)!*(n+2)!*(n+3)!*(n+4)!*(n+5)!*(n+6)!*(n+7)!*(n+8)!"
     "*(n+9)!)"},
    // Numbers a_i <= b_i and a_i <= c_i from 0 to n for i = 1, 2, 3, where a, b and c never go down. Kreweras and Niederhausen
    // count them by paths (European J. Combin. 2, 1981, 55).
    {6859, 0, ANY_64_BIT, "(n+1)*(n+2)^2*(n+3)^2*(n+4)*(2*n+3)*(2*n+5)*(2*n+7)/15120"},
    // The fewest colors for the points of a path with n points so that no two edges have the same pair of colors. That is a
    // walk in the complete graph with k points and a loop at each that uses no edge twice. The longest one has all
    // k (k + 1) / 2 edges if k is odd, and k / 2 - 1 fewer if k is even, because only two points can have an odd degree.
    {6670, 1, ANY_64_BIT, "least(k=max(1,floor(sqrt(2*n))-3),if(k%2=1,k*(k+1)/2+1,k^2/2+2)>=n)"},
};

// Generating functions. M is that of the Motzkin numbers, (1 - x - sqrt(1 - 2x - 3x^2)) / (2x^2).
const vector<GeneratingFunction> SERIES{
    {1558, 0, 10000, "(1-sqrt(1-4*x))/(x*(3-sqrt(1-4*x)))*((1-sqrt(1-4*x))/(2*x))^3"},
    {5554, 1, 10000, "(x+x^2)*(1-x-sqrt(1-2*x-3*x^2))/(2*x^2)"},
    {6319, 0, 10000, "(1-x)*(1-x-sqrt(1-6*x+x^2))/(2*x)"},
    // standard paths in the poset of compositions: Bergeron, Bousquet-Melou and Dulucq, Ann. Sci. Math. Quebec 19 (1995)
    {7555, 0, 3000, "exp(-x)/(cosh(x/sqrt(2))-sqrt(2)*sinh(x/sqrt(2)))^2", 1},
};

// Walks for the engine in walks.cpp
struct WalkRow {
    int id;
    ll offset, largest;
    string rule;
};
const vector<WalkRow> WALKS{
    {2026, 0, 5000, "steps=1 0 -1;region=x>=0;start=1;end=x=0"},
    {5322, 2, 5000, "steps=1 0 -1;region=x>=0;end=x=2"},
    {5323, 3, 5000, "steps=1 0 -1;region=x>=0;end=x=3"},
    {5324, 4, 5000, "steps=1 0 -1;region=x>=0;end=x=4"},
    {5325, 5, 5000, "steps=1 0 -1;region=x>=0;end=x=5"},
    {5572, 0, 5000, "steps=1,0,0 -1,0,0 0,1,0 0,-1,0 0,0,1 0,0,-1;region=z>=0;end=z=0"},
    {5573, 0, 4000, "steps=1,0,0 -1,0,0 0,1,0 0,-1,0 0,0,1 0,0,-1;region=z>=0"},
    // Dyck paths of knight moves. The length is how far they go to the right
    {5220, 0, 5000, "steps=2 1@2 -2 -1@2;region=x>=0;end=x=0"},
    // Schroeder paths that end at the height 2 or 3: a path back to 0 before each of these steps up, and one after the last
    {6320, 0, 3000, "steps=1 -1 0@2;region=x>=0;end=x=2;length=2n+2"},
    {6321, 0, 3000, "steps=1 -1 0@2;region=x>=0;end=x=3;length=2n+3"},
};

// The other Dyck paths of knight moves: Labelle and Yeh, "Dyck paths of knight moves", Discrete Appl. Math. 24 (1989), 213.
// A005220 goes from the height 0 back to 0, A005221 from 0 to 1, A005222 from 1 to 1, and A005223 is only above 0 in between.
// With A for the generating function of A005220, the others are x^2 A^2 / (1 - x A), A + x^4 A^3 / (1 - x A)^2 and 1 - 1 / A.
const string KNIGHTS =
    "((1+2*x+sqrt(1-4*x+4*x^2-4*x^4)-sqrt(2)*sqrt(1-4*x^2-2*x^4+(2*x+1)*sqrt(1-4*x+4*x^2-4*x^4)))/(4*x^2))";
vector<GeneratingFunction> knight_paths() {
    return {
        {5221, 0, 5000, "x^2*" + KNIGHTS + "^2/(1-x*" + KNIGHTS + ")"},
        {5222, 0, 5000, KNIGHTS + "+x^4*" + KNIGHTS + "^3/(1-x*" + KNIGHTS + ")^2"},
        {5223, 0, 5000, "1-1/" + KNIGHTS},
    };
}

// ---- maximal independent sets in a path ----

// Yanco and Bagchi, "k-th order maximal independent sets in path and cycle graphs" (1994, scanned in A007380): an independent
// set is maximal of order k if no other one that differs in at most k points is larger. It is strict if a larger one exists
// at all. In a path with n points, both have a rational generating function, so they follow a linear recurrence:
//   order k: x (1 + 2x + x^3 + x^5 + ... + x^k + x^(k + 1)) / (1 - x^2 - x^(k + 2))
//   strict: x^(k + 2) / ((1 - x^2)^2 (1 - x^2 - x^(k + 2))), and without the empty set for k = -1
using Polynomial = vector<ll>;

Polynomial times(const Polynomial &a, const Polynomial &b) {
    Polynomial product(a.size() + b.size() - 1);
    for (size_t i = 0; i < a.size(); i++)
        for (size_t j = 0; j < b.size(); j++) product[i + j] += a[i] * b[j];
    return product;
}

// The sequence with a(1), a(2), ... as the coefficients of x, x^2, ... in top / bottom, where bottom starts with 1
NativeSequence from_fraction(int id, const Polynomial &top, const Polynomial &bottom) {
    const size_t order = bottom.size() - 1, given = max(order, top.size());
    vector<Num> coefficients, terms(given + 1);  // terms[n] is a(n), and a(0) = 0
    for (size_t i = 1; i <= order; i++) coefficients.push_back(-bottom[i]);
    for (size_t n = 0; n <= given; n++) {
        terms[n] = n < top.size() ? top[n] : 0;
        for (size_t i = 1; i <= min(n, order); i++) terms[n] = terms[n] + coefficients[i - 1] * terms[n - i];
    }
    const vector<Num> first(terms.begin() + 1, terms.end());
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = 1;
    sequence.compute = [=](const Num &n, Limits &limits) {
        return linear_recurrence_term(coefficients, first, n - Num(1), limits);
    };
    sequence.method = "A linear recurrence of order " + std::to_string(order) +
                      ", from the generating function of the maximal independent sets in a path. It reaches a term far away "
                      "without the ones before.";
    return sequence;
}

vector<NativeSequence> independent_sets() {
    vector<NativeSequence> all;
    auto denominator = [](int k) {  // 1 - x^2 - x^(k + 2)
        Polynomial p((size_t)max(3, k + 3));
        p[0] = 1;
        p[2]--;
        p[(size_t)k + 2]--;
        return p;
    };
    const Polynomial square{1, 0, -2, 0, 1};  // (1 - x^2)^2
    for (const auto &[id, k] : vector<pair<int, int>>{{7380, 5}, {7381, 7}}) {
        Polynomial top((size_t)k + 3);
        top[1] = 1;
        top[2] = 2;
        for (int i = 4; i <= k + 1; i += 2) top[(size_t)i] = 1;
        top[(size_t)k + 2] = 1;
        all.push_back(from_fraction(id, top, denominator(k)));
    }
    all.push_back(from_fraction(7382, {0, 0, 0, 3, 1, -2, -1}, times(square, denominator(-1))));
    for (const auto &[id, k] : vector<pair<int, int>>{{7383, 1}, {7384, 3}, {7385, 5}, {7386, 7}}) {
        Polynomial top((size_t)k + 3);
        top[(size_t)k + 2] = 1;
        all.push_back(from_fraction(id, top, times(square, denominator(k))));
    }
    return all;
}

// ---- cycles in the complement of a path ----

// A006184: https://oeis.org/A006184
// Inclusion and exclusion over the edges of the path: choose i pieces of it, with m edges and so i + m points, and join them
// to a cycle, which is possible in (i - 1)! 2^(pieces with an edge) / 2 ways. The pieces are in binomial(n - m, i) places,
// if they have fixed lengths in a fixed order. The 2^(...) added up over all lengths is the coefficient of x^m in
// ((1 + x) / (1 - x))^i. (The formula of Howroyd in the entry, with its inner sum done once for all n.)
vector<Num> cycles_without_path(ll n, Limits &limits) {
    limits.check_digits(lgamma((double)n + 1) / std::log(10.0) - 5);
    // pieces[i][m], from (1 - x) P_i = (1 + x) P_(i - 1)
    vector<vector<BigInt>> pieces((size_t)n + 1);
    for (ll i = 0; i <= n; i++)
        for (ll m = 0; m <= n - i; m++) {
            if (i == 0) {
                pieces[0].push_back(m == 0 ? 1 : 0);
                continue;
            }
            BigInt sum = pieces[i - 1][m];
            if (m > 0) sum += pieces[i - 1][m - 1] + pieces[i][m - 1];
            limits.tick(4 + (ll)sum.a.size());
            pieces[i].push_back(sum);
        }
    vector<vector<BigInt>> choose{{1}};
    for (ll a = 1; a <= n; a++) {
        vector<BigInt> row(a + 1, 1);
        for (ll b = 1; b < a; b++) row[b] = choose[a - 1][b - 1] + choose[a - 1][b];
        limits.tick(4 * a);
        choose.push_back(std::move(row));
    }
    vector<Num> result;
    for (ll points = 0; points <= n; points++) {
        BigInt sum;  // by Horner's rule: the sum over i of (i - 1)! inner(i)
        for (ll i = points; i >= 1; i--) {
            BigInt inner;
            for (ll m = max(0LL, 3 - i); i + m <= points; m++) {  // a cycle has at least 3 points
                const BigInt product = big_mul(choose[points - m][i], pieces[i][m], limits);
                if (m % 2) inner -= product;
                else inner += product;
            }
            sum = sum * i + inner;
        }
        result.push_back(Num(sum / 2));
    }
    return result;
}

// ---- series-parallel networks ----

// A007803: https://oeis.org/A007803
// Networks with a longest path of at most n edges and a largest cut of at most n edges, up to the order of their parts. A
// network in parallel is one edge, or two or more networks in series side by side: its longest path is the largest of theirs,
// and its largest cut the sum. Exchanging series and parallel exchanges paths and cuts. So with P(l, w) for the networks
// in parallel, or of one edge, with paths up to l and cuts up to w,
//   s(w) = P(w, l) - P(w - 1, l) are those in series, or of one edge, with paths up to l and the largest cut w, and
//   P(l, w) - P(l, w - 1) is the coefficient of x^w in the Euler transform of s(1), ..., s(w - 1), and 1 for w = 1.
// Everything on the right has a smaller l + w. The answer is 2 P(n, n) - 1, because one edge is in both kinds.
class Networks {
public:
    Networks(ll n, Limits &limits): n(n), limits(limits), p((size_t)n + 1, vector<BigInt>((size_t)n + 1)) {
        // For each l, the transform b so far, and c(k), the sum of d s(d) over the divisors d of k. Then
        // w b(w) is the sum of c(k) b(w - k) for k from 1 to w
        vector<vector<BigInt>> b((size_t)n + 1, {1}), c((size_t)n + 1, vector<BigInt>((size_t)n + 1));
        for (ll sum = 2; sum <= 2 * n; sum++) {
            for (ll l = max(1LL, sum - n); l <= min(n, sum - 1); l++) {
                const ll w = sum - l;
                BigInt value;  // without s(w), so with two parts or more
                for (ll k = 1; k <= w; k++) value += big_mul(c[l][k], b[l][w - k], limits);
                b[l].push_back(value / w);
                p[l][w] = p[l][w - 1] + (w == 1 ? BigInt(1) : b[l][w]);
                limits.check_digits((double)p[l][w].size());
            }
            for (ll l = max(1LL, sum - n); l <= min(n, sum - 1); l++) {  // now all with this sum are known
                const ll w = sum - l;
                const BigInt s = p[w][l] - p[w - 1][l];
                b[l][w] += s;
                for (ll k = w; k <= n; k += w) c[l][k] += s * w;
            }
        }
    }

    vector<Num> diagonal() const {
        vector<Num> result;
        for (ll k = 1; k <= n; k++) result.push_back(Num(p[k][k] * 2 - BigInt(1)));
        return result;
    }

private:
    ll n;
    Limits &limits;
    vector<vector<BigInt>> p;
};

// ---- Hamiltonian paths in G x P_n ----

// Faase, "On the number of specific spanning subgraphs of the graphs G x P_n", Ars Combin. 49 (1998), 129. The names of the
// small graphs are his: O_5 is the complete graph with 5 points without one edge, D_4 a triangle with a fourth point joined
// to one of its corners, and W_4 the complete graph with 4 points without one edge.
vector<NativeSequence> paths_in_strips() {
    return {
        hamiltonian_path_sequence(3685, 5000, 3, {{0, 1}, {1, 2}}, "P_3"),
        hamiltonian_path_sequence(3732, 3000, 5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0}}, "C_5"),
        hamiltonian_path_sequence(3744, 2000, 5, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}}, "O_5"),
        hamiltonian_path_sequence(3760, 5000, 4, {{0, 1}, {1, 2}, {2, 0}, {0, 3}}, "D_4"),
        hamiltonian_path_sequence(3766, 5000, 4, {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}}, "W_4"),
        hamiltonian_path_sequence(3778, 3000, 5, {{0, 1}, {1, 2}, {2, 3}, {3, 4}}, "P_5"),
        strip_walk_sequence(7825, 500, 3, {{0, 1}, {1, 2}}, 1, "a grid of width 3 without ends, from a point in the middle"),
    };
}

}  // namespace

vector<NativeSequence> walk_table() {
    vector<NativeSequence> all;
    for (const FormulaRow &row : FORMULAS) {
        NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
        sequence.id = row.id;
        sequence.largest = row.largest;
        all.push_back(std::move(sequence));
    }
    for (const GeneratingFunction &row : SERIES) all.push_back(from_generating_function(row));
    for (const GeneratingFunction &row : knight_paths()) all.push_back(from_generating_function(row));
    for (const auto &[id, offset, largest, rule] : WALKS) all.push_back(walk_sequence(id, offset, largest, rule));
    for (auto more : {independent_sets, paths_in_strips, self_avoiding_walks})
        for (NativeSequence &sequence : more()) all.push_back(std::move(sequence));
    all.push_back(from_list(6184, 0, 500, cycles_without_path,
                            "Counts the cycles in the complete graph by inclusion and exclusion over the edges of the path."));
    all.push_back(from_list(7803, 1, 120, [](ll n, Limits &limits) { return Networks(n, limits).diagonal(); },
                            "Builds networks of one kind from those of the other, for each pair of a longest path and a largest "
                            "cut, with the Euler transform."));
    return all;
}
