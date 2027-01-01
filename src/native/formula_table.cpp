// The family FM: sequences given by a formula in n. One method and a table: each row is a formula as text, which
// formulas.cpp evaluates. The formula is the definition in the name of the entry, or one that its "Formula" section
// states as a fact, https://oeis.org/A... The rows of later batches go into web/data/tables.

#include "native/generating_functions.hpp"

namespace {

struct FormulaRow {
    int id;
    ll offset, largest;
    string formula;
    vector<Num> first = {};  // the terms before the formula starts, as in the entry
};

// FM-1
const vector<FormulaRow> ROWS{
    // powers, factorials and binomials
    {139, 0, 50000, "2*(3*n)!/((2*n+1)!*(n+1)!)"},
    {168, 0, 70000, "2*3^n*(2*n)!/(n!*(n+2)!)"},
    {197, 0, 8, "(n!)!"},
    {215, 0, 21, "2^(2^n)+1"},
    {245, 0, 100000, "3*(2*n)!/((n+2)!*(n-1)!)", {0}},
    {344, 2, 1500000, "5*binomial(2*n,n-2)/(n+3)"},
    {346, 0, 1500000, "2^(2*n+1)-binomial(2*n+1,n+1)"},
    {356, 1, 50000, "(2*n)!*(2*n+1)!/(n!^2*(n+1)!*(n+2)!)"},
    {497, 1, 100000, "n*(n+1)*(2*n+1)*(2*n+1)!/(9*2^(n+1)*n!)"},  // "Formula", Kotesovec
    {515, 0, 700000, "(2*n+1)*binomial(2*n,n)^2"},
    {588, 0, 1500000, "7*binomial(2*n,n-3)/(n+4)"},
    {589, 5, 1500000, "11*binomial(2*n,n-5)/(n+6)"},
    {590, 6, 1500000, "13*binomial(2*n,n-6)/(n+7)"},
    {722, 0, 17, "(2^n)!"},
    {777, 0, 1500000, "(n+2)*binomial(2*n,n)/(n+1)-1"},
    {778, 0, 1500000, "binomial(2*n,n)/(n+1)+binomial(2*n+2,n+1)/(n+2)-1"},
    {780, 1, 200000, "(n+1)!/2+(n-1)*(n-1)!"},
    {781, 1, 1500000, "3*binomial(2*n,n)/(n+1)-binomial(2*n-2,n-1)/n-1"},
    {782, 1, 1500000, "2*binomial(2*n,n)/(n+1)-binomial(2*n-2,n-1)/n"},
    {846, 0, 1000000, "binomial(3*n,n)-binomial(2*n,n)"},
    {888, 0, 50000, "(2*n)!^2/((n+1)!*n!^3)"},
    {891, 0, 50000, "(2*n)!*(2*n+1)!/(n!*(n+1)!)^2"},
    {894, 0, 50000, "(2*n)!*(2*n+1)!/((n+1)!*n!^3)"},
    {897, 0, 50000, "(4*n)!/((2*n)!*n!^2)"},
    {911, 0, 100000, "(2*n+3)!/(n!*(n+1)!)"},
    {917, 0, 100000, "(2*n+3)!/(n!*(n+2)!)"},
    {799, 1, 3000000, "floor(2^n/n)"},

    // sums
    {172, 0, 10000, "sum(k=0,n,binomial(n,k)^3)"},
    {276, 4, 5000, "(n-1)!*sum(k=2,n-2,1/k)"},
    {279, 1, 10000, "3*n*sum(k=0,n-1,binomial(n,k+1)*binomial(n,k)*binomial(n-1,k))"},
    {321, 0, 10000, "sum(k=0,floor(n/2),(-1)^(n-k)*k!*binomial(n,k)*binomial(n-k,k))"},
    {371, 0, 21, "sum(k=0,n,(-1)^(n-k)*binomial(n,k)*2^(2^k))"},
    {489, 1, 7000,
     "3*binomial(n,3)*sum(k=0,n-3,binomial(n,k+3)*binomial(n,k)*binomial(n-3,k))"
     "+6*n*binomial(n,2)*sum(k=0,n-3,binomial(n,k+1)*binomial(n-1,k+2)*binomial(n-2,k))"
     "+n^3*sum(k=0,n-1,binomial(n-1,k)^3)"},
    {535, 1, 10000,
     "3*binomial(n,2)*sum(k=0,n-2,binomial(n,k+2)*binomial(n,k)*binomial(n-2,k))"
     "+3*n^2*sum(k=0,n-2,binomial(n,k+1)*binomial(n-1,k+1)*binomial(n-1,k))"},
    {774, 0, 5000, "n!*(1+sum(k=1,n,1/k))"},
    {775, 0, 5000, "n!*(n+1+2*sum(k=1,n,1/k))"},
    {776, 0, 5000, "n!*(1+2*sum(k=1,n,1/k))"},
    {801, 1, 70000, "sum(k=1,n,floor(2^k/k))"},
    {806, 0, 2000, "sum(k=0,n,(n+k)!/((n-k)!*k!)*(-1/2)^k)"},
    {967, 1, 30000, "round(sum(k=1,n,binomial(2*n-k,k-1)/k))"},
    {968, 1, 50000, "round(sum(k=0,floor((n-1)/2),binomial(2*n-2*k-1,2*k)/(2*k+1)))"},
    {1007, 3, 7000, "sum(k=1,floor(2*A000040(n)/3),binomial(A000040(n),k))/A000040(n)^2"},
    // von Staudt and Clausen: the primes p with (p - 1) | 2n. 0^(2n mod k) is 1 if k divides 2n, and 0 if not.
    {146, 1, 1500, "A027641(2*n)/A027642(2*n)+sum(k=1,2*n,0^((2*n)%k)*A010051(k+1)/(k+1))"},

    // Stirling numbers
    {399, 3, 30000, "stirling1(n,3)"},
    {454, 4, 30000, "stirling1(n,4)"},
    {482, 5, 30000, "stirling1(n,5)"},
    // associated2(2n+3,n), with 2-associated Stirling numbers: n! times that is the coefficient of x^(2n+3) / (2n+3)! in
    // (exp(x)-1-x)^n = (x^2/2)^n (1 + x/3 + x^2/12 + x^3/60 + ...)^n, and only these terms can give x^3
    {504, 1, 100000, "(2*n+3)!/(n!*2^n)*(binomial(n,3)/27+n*(n-1)/36+n/60)"},

    // lattice points: x^2 + y^2 <= n^2 has floor(sqrt(n^2 - x^2)) + 1 solutions y >= 0
    {328, 0, 5000000, "1+4*sum(k=1,n,floor(sqrt(k*(2*n-k))))"},
    {603, 0, 3000000, "sum(k=0,n,floor(sqrt(n^2-k^2))+1)"},
    {604, 0, 2000, "sum(j=0,n,sum(k=0,floor(sqrt(n^2-j^2)),floor(sqrt(n^2-j^2-k^2))+1))"},

    // digits
    {989, 0, ANY_64_BIT, "(2*digitsum(n,3)-digitsum(2*n,3))/2"},  // Kummer: the carries in n + n
    {999, 0, ANY_64_BIT, "(2*digitsum(n,5)-digitsum(2*n,5))/4"},

    // roots
    {6, 1, 100000000000, "floor(sqrt(A000040(n)))"},
    {93, 0, ANY_64_BIT, "floor(sqrt(n^3))"},
    {194, 0, ANY_64_BIT, "round(sqrt(n))"},
    {277, 0, ANY_64_BIT, "3*n-2*floor(sqrt(4*n+5))+5"},

    // real numbers
    {62, 1, ANY_64_BIT, "floor(n/(exp(1)-2))"},
    {210, 1, ANY_64_BIT, "floor(n*(exp(1)-1))"},
    {572, 1, ANY_64_BIT, "floor(n*(exp(1)+1))"},
    {149, 0, 700000, "floor(exp(n))"},
    {227, 0, 700000, "round(exp(n))"},
    {471, 0, 700000, "floor(sinh(n))"},
    {495, 0, 700000, "round(sinh(n))"},
    {501, 0, 700000, "floor(cosh(n))"},
    {193, 1, ANY_64_BIT, "round(log(n))"},
    {195, 1, ANY_64_BIT, "floor(log(n))"},
    {520, 1, ANY_64_BIT, "round(log(n)/log(10))"},
    {480, 0, ANY_64_BIT, "floor(cos(n))"},
    {484, 0, ANY_64_BIT, "round(cos(n))"},
    {493, 0, ANY_64_BIT, "floor(sin(n))"},
    {494, 0, ANY_64_BIT, "round(sin(n))"},
    {209, 0, ANY_64_BIT, "round(tan(n))"},
    {503, 0, ANY_64_BIT, "floor(tan(n))"},
};

// NS-1: numbers with a property, or other sequences in that family, that have a formula
const vector<FormulaRow> NUMBER_ROWS{
    {37, 1, ANY_64_BIT, "n+floor(1/2+sqrt(n))"},
    {179, 0, 20000, "((n^2-2*n)*a(n-1)+n*a(n-2)-4*(-1)^n)/(n-2)", {1, -1, 0}},  // "Formula", for n >= 3
    // "Formula", Rathbun, with A000011(n) = (A000013(n) + 2^floor(n/2)) / 2 and A000013(n) = sum(phi(2d) 2^(n/d)) / (2n)
    {206, 0, 1500000,
     "if(n%2=0,(sumdiv(k,2*n,A000010(2*k)*2^(2*n/k))/(8*n)+2^(n-1)+sumdiv(k,n,A000010(2*k)*2^(n/k))/(4*n)+2^(n/2-1)"
     "+2^(n-2)-2^(n/2-1))/2,(sumdiv(k,2*n,A000010(2*k)*2^(2*n/k))/(8*n)+2^(n-1))/2)", {1}},
    {240, 1, 30000, "n*A000166(n-1)"},
    {387, 0, 30000, "binomial(n,2)*A000166(n-2)", {0, 0}},
    {449, 3, 30000, "binomial(n,3)*A000166(n-3)"},
    {475, 4, 30000, "binomial(n,4)*A000166(n-4)"},
    {462, 1, 200000,  // the largest triangular number up to n gives the first digit
     "10^(floor((sqrt(8*n+1)-1)/2)-1)+if(n=floor((sqrt(8*n+1)-1)/2)*floor((sqrt(8*n+1)+1)/2)/2,0,"
     "a(n-floor((sqrt(8*n+1)-1)/2)*floor((sqrt(8*n+1)+1)/2)/2))"},
    {1043, 1, 30000000000, "A000040(n)+A000040(n+1)"},
    {1348, 1, 200000, "2^A000040(n)-1"},
    {1737, 0, ANY_64_BIT, "rebase(n^2,2,10)"},
    {1739, 0, ANY_64_BIT, "rebase(n^2,4,10)"},
    {1740, 0, ANY_64_BIT, "rebase(n^2,5,10)"},
    {1741, 0, ANY_64_BIT, "rebase(n^2,6,10)"},
    {1958, 0, ANY_64_BIT, "floor((n+1/3)*(5+sqrt(13))/2)"},  // "Formula", Mathar
    {1959, 0, ANY_64_BIT, "floor((n+2/3)*(sqrt(13)-1)/2)"},  // "Formula", Mathar
};

// generating functions, computed by generating_functions.cpp. The 1 is for an exponential one
const vector<GeneratingFunction> SERIES{
    {558, 2, 3000, "(exp(exp(x)-1)-1)^2/2", 1},  // "Formula", Jovovic
    {559, 3, 3000, "(exp(exp(x)-1)-1)^3/6", 1},
    // "Formula", an ordinary one: https://oeis.org/A002216
    {2216, 0, 5000,
     "(12+24*x-48*x^2-24*x^3+(1-x)^(3/2)*(1-5*x)^(3/2)-3*(3+5*x)*(1-x^2)^(1/2)*(1-5*x^2)^(1/2)"
     "-4*(1-x^3)^(1/2)*(1-5*x^3)^(1/2))/(24*x^2)"},
};

}  // namespace

vector<NativeSequence> formula_table() {
    vector<NativeSequence> all;
    for (const vector<FormulaRow> &rows : {ROWS, NUMBER_ROWS})
        for (const FormulaRow &row : rows) {
            NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
            sequence.id = row.id;
            sequence.largest = row.largest;
            all.push_back(std::move(sequence));
        }
    for (const GeneratingFunction &row : SERIES) all.push_back(from_generating_function(row));
    return all;
}
