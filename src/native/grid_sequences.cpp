// The sequences of GT-1: matrices, boards and grids, https://oeis.org/A... Most are formulas and recurrences, and some are walks
// on a chessboard for walks.cpp. Those with an algorithm of their own are in matrix_counts.cpp, matrix_symmetry.cpp and
// grid_paths.cpp. tests/test_grids.cpp compares all of them with matrices, boards and paths that are counted one by one, or
// with a second method.

#include <map>

#include "native/generating_functions.hpp"
#include "native/grids.hpp"
#include "native/walks.hpp"
#include "num/big_math.hpp"

namespace {

struct FormulaRow {
    int id;
    ll offset, largest;
    string formula;
    vector<Num> first = {};  // the terms before the formula starts
};

// ---- rooks on an n x n board ----

// Ways to place n rooks so that none attacks another one, which are the permutations, by their symmetries. Robinson,
// "Counting arrangements of bishops", Lect. Notes Math. 560 (1976), 198
const string ALL = "n!";
const string SYMMETRIC = "sum(k=0,floor(n/2),n!/(k!*(n-2*k)!*2^k))";  // about one diagonal: involutions, A000085
const string CENTRAL = "2^floor(n/2)*floor(n/2)!";                    // half turns, A037223
// about both diagonals, on a board with 2m or 2m + 1 rows: A000898(m)
string about_both(const string &m) { return "sum(k=0,floor(" + m + "/2)," + m + "!/(k!*(" + m + "-2*k)!)*2^(" + m + "-2*k))"; }
const string BOTH = about_both("floor(n/2)");
const string TURNED = "if(n%4<2,(2*floor(n/4))!/floor(n/4)!,0)";      // quarter turns, A037224

// ---- bishops that attack or occupy every square ----

// n of them on an n x n board so that none attacks another one, up to rotations and reflections, from the same paper: all of
// them (A122749), those that a half turn (A122693), a quarter turn (A122747) or a reflection (A122748) doesn't change. Here,
// k = floor(n / 2).
string dominating_bishops() {
    const string k = "floor(n/2)", even_k = "floor(n/2)%2=0", even_n = "n%2=0";
    auto choose = [](const string &condition, const string &a, const string &b) { return "if(" + condition + "," + a + "," + b + ")"; };
    auto involutions = [](const string &m) { return "sum(k=0,floor((" + m + ")/2),(" + m + ")!/(k!*(" + m + "-2*k)!*2^k))"; };
    const string colored = choose(even_k, k + "!*(" + k + "+2)/2", "(" + k + "-1)!*(" + k + "+1)^2/2");  // on one color, for an even n
    const string all = choose(even_n, "(" + colored + ")^2",
                              choose(even_k, k + "!^2*(3*" + k + "^3+16*" + k + "^2+18*" + k + "+8)/12",
                                     "(" + k + "-1)!*(" + k + "+1)!*(3*" + k + "^3+13*" + k + "^2-" + k + "-3)/12"));
    const string half_turn = choose(even_n, "0", choose(even_k, k + "*2^(" + k + "-1)*(" + k + "/2)!^2", "2^" + k + "*((" + k + "+1)/2)!^2"));
    const string quarter_turn = "if(n%8=1,(2*floor(n/8))!^2/floor(n/8)!^2,0)";
    const string reflection = choose(even_n, colored, "(" + involutions(k) + ")*(" + involutions(k + "+1") + ")");
    return "(" + all + "+" + half_turn + "+2*(" + quarter_turn + "+" + reflection + "))/8";
}

// ---- n x n matrices modulo n ----

// The order of SL(n, F_p), as a formula in p
const string SPECIAL_LINEAR = "p^(n*(n-1)/2)*product(k=2,n,p^k-1)";

const vector<FormulaRow> FORMULAS{
    // 2 x 2 matrices modulo n that can be inverted: n^4 (1 - 1/p) (1 - 1/p^2) for the primes p of n. The others are A020479
    {252, 1, ANY_64_BIT, "prodprimes(n,p^(4*e-3)*(p-1)*(p^2-1))"},
    {20479, 2, ANY_64_BIT, "n^4-prodprimes(n,p^(4*e-3)*(p-1)*(p^2-1))"},
    // those with the determinant 0, and the others
    {20478, 1, ANY_64_BIT, "prodprimes(n,p^(2*e-1)*(p^(e+1)+p^e-1))"},
    {5353, 1, ANY_64_BIT, "n^4-prodprimes(n,p^(2*e-1)*(p^(e+1)+p^e-1))"},
    // SL(k, Z/n): each step from p^e to p^(e + 1) gives p^(k^2 - 1) times as many
    {11785, 1, ANY_64_BIT, "prodprimes(n,p^(8*e-5)*(p^2-1)*(p^3-1))"},
    {11786, 1, ANY_64_BIT, "prodprimes(n,p^(15*e-9)*(p^2-1)*(p^3-1)*(p^4-1))"},
    {11787, 1, 1000, "2^(n^2-1)*2^(n*(n-1)/2)*product(k=2,n,2^k-1)"},
    {11788, 1, 500, "prodprimes(n,p^((e-1)*(n^2-1))*" + SPECIAL_LINEAR + ")", {0}},  // the entry has 0 for n = 1

    // matrices of 0 and 1 modulo 2
    {2884, 0, 1500, "2^(n*(n-1)/2)*product(k=1,n,2^k-1)"},
    // A and A + I can both be inverted: neither 0 nor 1 is an eigenvalue. By the cycle index of GL(n, 2) (Kung, Linear
    // Algebra Appl. 36, 1981, 141), a(n) / |GL(n, 2)| is the coefficient of u^n in the product of 1 - u / 2^k for k >= 1,
    // divided by 1 - u. That is the sum of (-1)^k / ((2 - 1) (2^2 - 1) ... (2^k - 1)) for k from 0 to n.
    {2820, 0, 1500, "2^(n-1)*(2^n-1)*a(n-1)+(-1)^n*2^(n*(n-1)/2)", {1}},
    // upper triangular matrices with the square I: Ekhad and Zeilberger, Electron. J. Combin. 3 (1996), R2
    {8964, 1, 2000,
     "if(n%2=0,sum(k=-floor((n+2)/6),floor(n/6),(binomial(n,n/2-3*k)-binomial(n,n/2-3*k-1))*2^(n^2/4-3*k^2-k)),"
     "sum(k=-floor((n+3)/6),floor(n/6),(binomial(n,(n-1)/2-3*k)-binomial(n,(n-1)/2-3*k-1))*2^((n^2-1)/4-3*k^2-2*k)))"},

    // matrices of 0 and 1
    {409, 2, 200, "sum(k=0,n-1,(-1)^(n-k+1)*stirling1(n+1,k+1)*binomial(2^k-1,n))"},
    {2720, 0, 10000, "2*n*a(n-1)-(n-1)^2*a(n-2)", {1, 2}},
    {5019, 1, 1500, "2^(n^2)-(2^n-1)^n"},
    {14235, 0, 700, "sum(k=0,n,k!*stirling2(n+1,k+1)^2)"},  // Ju and Seo, Discrete Math. 312 (2012), 2473
    // n ones, up to rotations and reflections (Burnside's lemma). A reflection of an odd board about a middle line, or any
    // about a diagonal, leaves n squares where they are
    {19318, 1, 3000,
     "(binomial(n^2,n)+if(n%2=0,3,1)*binomial(floor(n^2/2),floor(n/2))+2*if(n%4<2,binomial(floor(n^2/4),floor(n/4)),0)"
     "+if(n%2=0,2,4)*sum(k=0,floor(n/2),binomial((n^2-n)/2,k)*binomial(n,n-2*k)))/8"},

    // Matrices with all row and column sums 2, with entries from 0 on or of 0 and 1. The sums of a(n) x^n / n!^2 are
    // exp(x/2)/sqrt(1-x) and exp(-x/2)/sqrt(1-x)
    {681, 0, 10000, "n^2*a(n-1)-n*(n-1)^2/2*a(n-2)", {1, 1}},
    {1499, 0, 10000, "n*(n-1)*a(n-1)+n*(n-1)^2/2*a(n-2)", {1, 0}},

    // Symmetric matrices with all row sums 2 are graphs of cycles and paths. The recurrences come from y' / y for their
    // exponential generating functions y, which are in the comments
    {985, 0, 10000, "(2*n-1)*a(n-1)-(n-1)*(n-2)*(a(n-2)+a(n-3)-(n-3)*a(n-4)/2)", {1, 1, 3, 11}},  // exp(x^2/4+x/(2-2x))/sqrt(1-x)
    {986, 0, 10000, "2*(n-1)*a(n-1)-(n-1)*(n-3)*(a(n-2)+(n-2)*a(n-4)/2)", {1, 0, 1, 4}},  // exp(-x-x^2/4+x/(2-2x))/sqrt(1-x)
    {1205, 0, 10000, "(n-1)*(a(n-1)+(n-2)*a(n-3)/2)", {1, 0, 0}},                       // exp(-x/2-x^2/4)/sqrt(1-x)
    {2137, 0, 10000, "(n-1)*(a(n-1)+a(n-2)-(n-2)*a(n-3)/2)", {1, 0, 1}},                // exp(-x/2+x^2/4)/sqrt(1-x)
    // The first point is the end of a path with a loop, and the second one its neighbor. With j points that aren't on this
    // path, a(n) is the sum of (n - 1)! / j! A000986(j) for j < n, and this follows from the recurrence for those
    {1495, 0, 10000,
     "(n-1)*a(n-1)+(n-2)^2*a(n-2)-(n-2)*(n-3)*(n-4)*(a(n-3)+a(n-4)/2+(n-5)*a(n-5)/2)", {1, 1, 1, 3, 13}},
    // extreme points are matrices of 1 on the diagonal, pairs, and odd cycles with 1/2: exp((x+x^2)/2)*((1+x)/(1-x))^(1/4)
    {6847, 0, 10000, "a(n-1)+(n-1)^2*a(n-2)-(n-1)*(n-2)*(a(n-3)/2+(n-3)*a(n-4))", {1, 1, 2, 5}},

    // rooks, see above
    {899, 1, 5000, "(" + ALL + "-" + CENTRAL + "-2*" + SYMMETRIC + "+2*" + BOTH + ")/8"},
    {900, 0, 5000, "(" + SYMMETRIC + "-" + BOTH + ")/2"},
    {901, 1, 5000, "(2^n*n!-if(n%2=0,n!/(n/2)!,0)-" + about_both("n") + ")/4"},
    {903, 0, 5000, "(" + ALL + "+" + CENTRAL + "+2*" + TURNED + "+2*" + SYMMETRIC + ")/8", {1, 1}},
    {5635, 0, 5000, dominating_bishops(), {1, 1}},

    // Permutations of a circle of n numbers in which no neighbors differ by 1 modulo n, by inclusion and exclusion: k of the
    // n pairs of numbers are neighbors, and form j blocks
    {2493, 1, 1500, "n!+n*sum(k=1,n-1,(-1)^k*(n-k-1)!*sum(j=1,min(k,n-k),2^j*binomial(k-1,j-1)*binomial(n-k,j)))", {1, 0}},
    // permutation matrices on a torus with one color for the squares, up to shifts of the rows and columns
    {2619, 1, 20000, "sumdiv(k,n,A000010(k)^2*(n/k)!*k^(n/k))/n^2"},

    // alternating sign matrices with symmetries. Kuperberg, Ann. of Math. 156 (2002), 835, and Razumov and Stroganov, Theoret.
    // Math. Phys. 148 (2006), 1174 and 149 (2006), 1639, proved these formulas of Robbins
    {5156, 0, 1500, "a(n-1)*(6*n-2)!*(2*n-1)!/(2*(4*n-1)!*(4*n-2)!)", {1}},
    {5158, 1, 1500,
     "a(n-1)*if(n%2=0,4/3,1)*binomial(3*floor(n/2),floor(n/2))/binomial(2*floor(n/2),floor(n/2))", {1}},
    {5160, 1, 3000, "if(n%4=2,0,A005130(floor((n+1)/4))^2*A005158(n-2*floor((n+1)/4)))", {1}},
    {5161, 0, 2500,
     "product(k=1,floor(n/2),(6*k-2)!*(2*k-1)!/(2*(4*k-1)!*(4*k-2)!))"
     "*product(k=0,ceiling(n/2)-1,(3*k+1)*(6*k)!*(2*k)!/((4*k+1)!*(4*k)!))"},
    // cyclically symmetric plane partitions: Andrews, Invent. Math. 53 (1979), 193
    {6366, 0, 300, "product(k=1,n,(3*k-1)/(3*k-2)*product(j=k,n,(n+k+j-1)/(2*k+j-1)))"},

    // the rest
    {3169, 1, 5000, "sum(k=0,n-1,binomial(n,k)*binomial(3*n-k-2,n-k-1))/n"},  // Lagrange inversion of x (1 - x)^2 / (1 + x)
    {5774, 0, 20000, "(2*n*(n+1)*a(n-1)+3*n*(n-1)*a(n-2))/((n+2)*(n-1))", {0, 1}},
    {6675, 0, 10000, "n*(stirling1(n+1,2)-n!)"},
    {6676, 3, 700, "sum(k=3,n,(-1)^(k+1)*binomial(k,3)*stirling1(n+1,n+1-k)*n^(n-k))"},
};

// A000409 from its formula, where unsigned Stirling numbers and binomial(2^k - 1, n) follow from those for n - 1
vector<Num> all_of_409(ll last, Limits &limits) {
    vector<BigInt> stirling{0, 1};                    // [n + 1, k] for n = 0
    vector<BigInt> binomials((size_t)last, BigInt(1));  // for k < last
    vector<Num> terms;
    for (ll n = 1; n <= last; n++) {
        stirling.push_back(0);
        for (ll k = n + 1; k >= 1; k--) stirling[k] = stirling[k - 1] + stirling[k] * n;
        BigInt power = 1;  // 2^k
        for (BigInt &binomial : binomials) {
            binomial = binomial * (power - BigInt(n)) / BigInt(n);
            power *= 2;
            limits.tick(4 * (1 + (ll)binomial.a.size() * (ll)power.a.size()));
        }
        BigInt sum = 0;
        for (ll k = 0; k < n; k++) {
            const BigInt product = big_mul(stirling[k + 1], binomials[k], limits);
            if ((n - k) % 2) sum += product;
            else sum -= product;
        }
        if (n >= 2) terms.push_back(sum);
    }
    return terms;
}

// Lists for some of the formulas, where each term alone takes long
const map<int, ComputeAll> LISTS{
    {409, all_of_409},
    // The sum over j in the formula is the coefficient of x^k in ((1+x)/(1-x))^(n-k). So with r = n - k, a(n) is n times the
    // coefficient of x^n in the sum of (r-1)! (x (1-x)/(1+x))^r. That is -2 for n = 2, where the sequence has 0.
    {2493, list_from_series("2*x^2+x*derivative(compose(scaled(-log(1-x),n!),x*(1-x)/(1+x)))", 0, 1)},
};

// Walks of a king or a knight on a chessboard, for the engine in walks.cpp
struct BoardRow {
    int id;
    ll largest;
    bool knight;
    int x, y;  // where it ends. It starts in the corner 0, 0
};
const vector<BoardRow> BOARDS{
    {25596, 5000, false, 0, 0}, {25597, 5000, false, 7, 7}, {25598, 5000, false, 7, 0},
    {25600, 5000, true, 0, 0},  {25601, 5000, true, 7, 7},  {25602, 5000, true, 7, 0},
};

NativeSequence board_walk(const BoardRow &row) {
    const string steps = row.knight ? "1,2 1,-2 -1,2 -1,-2 2,1 2,-1 -2,1 -2,-1" : "1,0 1,1 0,1 -1,1 -1,0 -1,-1 0,-1 1,-1";
    return walk_sequence(row.id, 0, row.largest,
                         "steps=" + steps + ";region=x>=0 x<=7 y>=0 y<=7;end=x=" + std::to_string(row.x) + " y=" + std::to_string(row.y));
}

}  // namespace

vector<NativeSequence> grid_table() {
    vector<NativeSequence> all;
    for (const FormulaRow &row : FORMULAS) {
        NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
        sequence.id = row.id;
        sequence.largest = row.largest;
        if (const auto list = LISTS.find(row.id); list != LISTS.end()) sequence.list = list->second;
        all.push_back(std::move(sequence));
    }
    for (const BoardRow &row : BOARDS) all.push_back(board_walk(row));
    for (auto more : {matrix_counts, matrices_up_to_permutations, grid_paths})
        for (NativeSequence &sequence : more()) all.push_back(std::move(sequence));
    return all;
}
