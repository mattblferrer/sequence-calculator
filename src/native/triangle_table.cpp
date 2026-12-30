// The family TR: triangles and arrays given by a layout and a formula, both as text. triangle_formulas.hpp explains them.
// The formula is the definition in the name of the entry, or one that its "Formula" section states as a fact,
// https://oeis.org/A... The rows of later batches go into web/data/tables.

#include "native/native.hpp"

namespace {

struct TriangleRow {
    int id;
    ll offset;
    string layout, formula;
    vector<Num> first = {};  // the entries that the formula doesn't give
};

// a recurrence or formula in n alone, for sequences that are only a triangle in the way they are printed
struct PlainRow {
    int id;
    ll offset;
    string formula;
    vector<Num> first = {};
};

// The Euler polynomials: 2^n E_n(x) has the coefficients 2^n binomial(n,j) e(n-j) of x^j, where e(j) = E_j(0) is
// -2 (2^(j+1) - 1) B(j+1) / (j+1). A027641 / A027642 are the Bernoulli numbers. https://dlmf.nist.gov/24.4, (24.4.26)
string euler_polynomial(const string &j) {
    return "*-2*(2^(" + j + "+1)-1)*A027641(" + j + "+1)/(A027642(" + j + "+1)*(" + j + "+1))";
}

const vector<TriangleRow> &rows() {
    static const vector<TriangleRow> all{
        // formulas for a table with n and k from 0 or 1 on
        {3982, 0, "down 0 0", "n=k"},
        {3983, 1, "down 1 1", "min(n,k)"},
        {3984, 0, "down 0 0", "max(n,k)"},
        {3985, 1, "down 1 1", "bitand(n,k)"},
        {3986, 0, "down 0 0", "bitor(n,k)"},
        {3987, 0, "down 0 0", "xor(n,k)"},
        {3988, 1, "up 1 1", "floor(n/k)"},
        {3989, 1, "down 1 1", "gcd(n,k)"},
        {3990, 1, "down 1 1", "n*k/gcd(n,k)"},
        {3991, 1, "down 1 1", "n*k"},
        {3992, 0, "up 0 0", "n^k"},
        {4070, 0, "up 0 0", "sum(j=0,min(n,k),binomial(k,j))"},
        {4198, 0, "down 0 0", "bitand(n,k)"},
        {4199, 1, "down 1 1", "floor(n/k)"},
        {4247, 0, "down 0 0", "n*k"},
        {4248, 0, "up 0 0", "k^n"},
        // in base 3 without carries. n and k are below 3^21, because they are at most sqrt(2 HUGE_ROWS)
        {4489, 0, "down 0 0", "sum(j=0,20,3^j*((floor(n/3^j)+floor(k/3^j))%3))"},
        {8288, 0, "down 0 0", "sum(j=0,min(n,k),binomial(n,j)*binomial(k,j)*2^j)"},

        // formulas for rows
        {1283, 2, "rows 2 1 n-1", "n*(n+k)"},
        {1497, 0, "rows 0 0 n", "(2*n-k)!/(2^(n-k)*k!*(n-k)!)"},
        {1498, 0, "rows 0 0 n", "(n+k)!/(2^k*k!*(n-k)!)"},
        {1614, 1, "rows 1 1 n", "n^2-2*n+2*k"},  // row n: n numbers in steps of 2, of which the last is n^2
        {2262, 0, "rows 0 0 n", "k"},
        {3506, 1, "rows 1 1 n", "n*binomial(n-1,k-1)"},
        {4053, 2, "rows 2 2 n", "rebase(n,k,10)"},
        {4172, 0, "rows 0 0 2*n", "binomial(2*n,k)" + euler_polynomial("(2*n-k)")},
        {4173, 0, "rows 0 0 2*n", "binomial(2*n,k)" + euler_polynomial("k")},
        {4174, 0, "rows 0 0 n", "2^n*binomial(n,k)" + euler_polynomial("(n-k)")},
        {4175, 0, "rows 0 0 n", "2^n*binomial(n,k)" + euler_polynomial("k")},
        {4197, 0, "rows 0 0 n", "min(k,n-k)"},
        {4202, 1, "rows 1 1 n", "n^2+k"},
        {4209, 2, "rows 2 1 n-1", "rebase(n,n+1-k,10)"},
        {4737, 1, "rows 1 1 2*n-1", "min(k,2*n-k)"},
        {5145, 1, "rows 1 1 n", "A000040(n)"},
        {8276, 1, "rows 1 1 n 2001000", "(-1)^(k-1)*stirling1(n,n-k+1)"},
        {8278, 1, "rows 1 1 n 2001000", "stirling2(n,n-k+1)"},
        {8283, 3, "rows 3 1 n-2 500000", "sum(j=0,floor((k-1)/2),(-1)^j*binomial(k,2*j+1)*A000111(n-2*j-1))"},
        {8290, 0, "rows 0 0 n", "binomial(n,k)*A000166(n-k)"},
        {8291, 2, "rows 2 0 n-2", "binomial(n,k)*A000166(n-k)"},
        {8297, 1, "rows 1 1 n", "(-1)^n*n!*binomial(n-1,k-1)/k!"},
        // Chebyshev polynomials without their zeros. j = floor(n/2)-k is the number of steps of x^2 down from x^n
        {8310, 0, "rows 0 0 floor(n/2)",
         "if(n=0,1,(-1)^(floor(n/2)-k)*2^(2*k+n%2-1)*n*binomial(n-floor(n/2)+k,floor(n/2)-k)/(n-floor(n/2)+k))"},
        {8311, 0, "rows 0 0 floor(n/2)", "if(and(n>0,2*k+n%2=0),binomial(n,floor(n/2))/2,binomial(n,floor(n/2)-k))"},
        {8312, 0, "rows 0 0 floor(n/2)", "(-1)^(floor(n/2)-k)*2^(2*k+n%2)*binomial(n-floor(n/2)+k,floor(n/2)-k)"},
        {8313, 0, "rows 0 0 floor(n/2)", "binomial(n,floor(n/2)-k)-binomial(n,floor(n/2)-k-1)"},

        // each entry from others
        {369, 1, "rows 1 1 n 2001000", "(4*n-4-k)*T(n-1,k)+T(n-1,k-1)", {1}},
        // "Comments", the recurrence for the polynomials of the rows
        {1100, 1, "rows 1 0 n-1 500000",
         "(n+1)*T(n-1,k)-T(n-1,k-1)-(n-2)*T(n-2,k)+(n-5)*T(n-2,k-1)+3*T(n-2,k-2)"
         "-(n-5)*T(n-3,k)+(2*n-11)*T(n-3,k-1)-(n-7)*T(n-3,k-2)-T(n-3,k-3)"
         "+(n-3)*(T(n-4,k)-3*T(n-4,k-1)+3*T(n-4,k-2)-T(n-4,k-3))",
         {1, 0, 2, 0, 4, 2, 2, 10, 10, 2}},
        {1404, 0, "rows 0 0 n 125000", "if(k=0,T(n-1,0)+T(n-1,1),sum(j=0,min(k+1,n-k),T(n-k,j)))", {1}},  // "Prog", Stephan
        {4747, 1, "rows 1 1 n 2001000", "(3*n-3-k)*T(n-1,k)+T(n-1,k-1)", {1}},
        {7754, 0, "down 0 0 1000000", "if(n=0,1,(n+k)*T(n-1,k)-T(n-2,k))"},
        // "Formula": the permutations that k swaps with the first place give
        {7799, 1, "rows 1 0 floor(3*(n-1)/2) 1000000",
         "if(k=0,1,if(k=1,n-1,if(k=2,(n-1)*(n-2),T(n-1,k)+(n-1)*T(n-1,k-1)-(n-2)*T(n-2,k-1)+(n-2)*T(n-2,k-3))))"},
        // The sums of a row of Entringer numbers, from the right to the left and back
        {8280, 0, "rows 0 0 n 1000000", "if(n%2=1,if(k=0,0,T(n,k-1)+T(n-1,k-1)),if(k=n,0,T(n,k+1)+T(n-1,k)))", {1}},
        {8281, 0, "rows 0 0 n 1000000", "if(k=0,0,T(n,k-1)+T(n-1,n-k))", {1}},
        {8282, 1, "rows 1 1 n 1000000", "T(n,k-1)+T(n-1,n-k)", {1}},
        // Take 1 from each of the k different parts. The last one can become 0.
        {8289, 1, "rows 1 1 floor((floor(sqrt(8*n+1))-1)/2) 1000000", "T(n-k,k)+T(n-k,k-1)", {1}},
        // Row n has the coefficients of t^(2k + (n+1) mod 2), and the derivative of t^m is m t^(m-1) + m t^(m+1)
        {8293, 0, "rows 0 0 floor((n+1)/2) 500000",
         "if(n%2=1,(2*k-1)*T(n-1,k-1)+(2*k+1)*T(n-1,k),2*k*T(n-1,k)+(2*k+2)*T(n-1,k+1))", {1}},
        // The same with sec x: that of t^m sec x is (m t^(m-1) + (m+1) t^(m+1)) sec x, for t^(2k + n mod 2)
        {8294, 0, "rows 0 0 floor(n/2) 500000",
         "if(n%2=1,(2*k+1)*T(n-1,k)+(2*k+2)*T(n-1,k+1),2*k*T(n-1,k-1)+(2*k+1)*T(n-1,k))", {1}},
        {8296, 1, "rows 1 1 n 1000000", "(n-1)*T(n-2,k-1)+T(n-1,k-1)+(k-n+1)*T(n-1,k)", {1, 1, 1}},
        {8299, 2, "rows 2 1 floor(n/2) 500000", "k*T(n-1,k)+(n-1)*T(n-2,k-1)", {1}},
        // Poupard, "Comments", Sloane
        {8301, 0, "rows 1 0 2*n-2 500000", "if(k=0,sum(j=0,2*n-4,T(n-1,j)),2*T(n,k-1)-T(n,k-2)-2*T(n-1,k-2))", {1}},
        {8302, 1, "rows 1 0 n*(n-1)/2 1000000", "T(n,k-1)+T(n-1,k)-T(n-1,k-n)", {1}},
        {8303, 1, "rows 1 0 ceiling(n/2)-1 500000", "(2*k+2)*T(n-1,k)+(n-2*k)*T(n-1,k-1)", {1}},
        {8306, 2, "rows 2 1 floor(n/2) 500000", "(n-1)*(T(n-1,k)+T(n-2,k-1))", {1}},
        // The cycle with n has j elements, for a divisor j of k
        {8307, 1, "up 1 1 125000", "sumdiv(j,k,if(j>n,0,(n-1)!/(n-j)!*if(j=n,1,T(n-j,k))))"},
        // tan(x)^m / m! for m = 2k - n mod 2: its derivative is that for m - 1 plus m (m + 1) times that for m + 1
        {8308, 1, "rows 1 1 ceiling(n/2) 500000",
         "if(n%2=1,T(n-1,k-1)+(2*k-1)*2*k*T(n-1,k),T(n-1,k)+2*k*(2*k+1)*T(n-1,k+1))", {1}},
        // arctan(x)^m / m!: 1 + x^2 times its derivative is that for m - 1
        {8309, 1, "rows 1 1 ceiling(n/2) 500000", "T(n-1,k-n%2)-(n-1)*(n-2)*T(n-2,k)", {1}},

        // power series
        {8287, 0, "rows 0 0 3*n 1000000", "[x^k](1+x+x^2+x^3)^N"},
        // "Formula", Irvine: with R(x) for unlabeled rooted trees, T exp(-T) = (1 + y) R exp(-R). So T is the sum of
        // m^(m-1) / m! ((1 + y) R exp(-R))^m.
        {8295, 0, "rows 0 0 n 5150", "[x^n]N!*sum(m=1,m^(m-1)/m!*binomial(m,N)*(A000081*exp(-A000081))^m)", {1}},
        {8298, 1, "rows 1 1 n 500000", "n![x^n]sum(n=1,A000203(n)*x^n/n)^N/N!"},
        {8304, 1, "rows 1 1 n 125250",  // "Formula", Heinz
         "n![x^n]1/(1-x+sum(n=1,((N+1)*n+1-x)*x^((N+1)*n)/((N+1)*n+1)!))-1/(1-x+sum(n=1,(N*n+1-x)*x^(N*n)/(N*n+1)!))"},
    };
    return all;
}

const vector<PlainRow> PLAIN_ROWS{
    {267, 0, "floor(sqrt(4*n+1))"},
    {5836, 1, "rebase(n-1,2,3)"},
    {7306, 0, "A002487(2*n-1)", {1}},
    {7606, 1, "n+floor(sqrt(n-1))*(floor(sqrt(n-1))+1)"},
    {7607, 1, "n+floor((floor(sqrt(4*n))+1)/2)^2"},
};

}  // namespace

vector<NativeSequence> triangle_table() {
    vector<NativeSequence> all;
    for (const TriangleRow &row : rows()) {
        all.push_back(triangle_sequence(row.layout, row.formula, row.offset, row.first));
        all.back().id = row.id;
    }
    for (const PlainRow &row : PLAIN_ROWS) {
        all.push_back(formula_sequence(row.formula, row.offset, row.first));
        all.back().id = row.id;
        all.back().largest = HUGE_ROWS;
    }
    return all;
}
