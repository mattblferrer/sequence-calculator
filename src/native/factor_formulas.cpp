// The family FF: sequences given by a formula or a generating function with sums over divisors, phi(n), factorials and so
// on. As in formula_table.cpp, each row is the definition in the name of the entry, or a formula that its "Formula"
// section states as a fact, https://oeis.org/A...

#include "native/generating_functions.hpp"

namespace {

struct FormulaRow {
    int id;
    ll offset;
    optional<ll> largest;
    string formula;
    vector<Num> first = {};  // the terms before the formula starts, as in the entry
};

// FF-1
const vector<FormulaRow> ROWS{
    // factorials, powers and products
    {165, 0, 190000, "2^n*n!"},
    {407, 0, 100000, "(2*n+1)!/n!"},
    {442, 0, 70000, "n!^3"},
    {909, 0, 50000, "(2*n)!*(2*n+1)!/n!^2"},
    {1041, 0, 160000, "12*A002110(n)"},
    {1044, 0, 100000, "n!^2"},
    {1088, 0, 50000, "product(k=1,n,A000010(k))"},
    {1715, 3, 200000, "n!/6"},
    {1720, 4, 200000, "n!/24"},
    {1725, 5, 200000, "n!/5!"},
    {1730, 6, 200000, "n!/6!"},
    {1818, 0, 100000, "((2*n)!/(2^n*n!))^2"},
    {1900, 0, 200000, "2^n*floor(n/2)!*floor((n+1)/2)!"},
    {2109, 0, 800, "product(k=1,n,k^k)"},
    {2301, 3, 200000, "n!/3"},
    {2397, 0, 180000, "n!*A003418(n+1)"},
    {2416, 0, 1800, "2^(n^2)"},
    {2454, 0, 100000, "4^n*n!^2"},
    {2671, 0, 90000, "4^n*(2*n+1)!"},
    {3046, 0, 1800, "product(k=0,n,A000108(k))"},
    {3266, 0, 2000, "product(k=1,n,F(k))"},

    // divisors, phi and the Moebius function
    {441, 1, ANY_64_BIT, "(n/24-n^2/4)*A000203(n)+5*n/24*A001158(n)"},         // "Formula", Oudra
    {477, 1, ANY_64_BIT, "(n^2/24-n^3/6)*A000203(n)+n^2/8*A001158(n)"},        // the same
    {499, 1, ANY_64_BIT, "(n^3/24-n^4/8)*A000203(n)+n^3/12*A001158(n)"},       // the same
    {1226, 1, 1500000, "(2^A000010(2*n-1)-1)/(2*n-1)"},
    {2175, 0, ANY_64_BIT / 12 - 1, "A002654(12*n+1)"},
    {2246, 1, ANY_64_BIT, "4*A000010(n)", {3}},
    {2616, 3, ANY_64_BIT, "A002322(n)/2"},
    {2659, 1, ANY_64_BIT, "2*A000203(n)-1"},
    {2944, 1, 2000000, "A003418(n)/n"},
    {2996, 1, 1500000, "sumdiv(k,n,A008683(k)*A000108(n/k))"},
    {3165, 1, ANY_64_BIT, "floor(n/2)+1-A000005(n)"},
    {5598, 0, 2000000, "1+sum(k=1,n,(n-k+1)*A000010(k))"},
};

// MacMahon's generalized sums of divisors, Proc. London Math. Soc. 19 (1921): the sum of the products t(m) t(m') ... over
// all m < m' < ..., where t(m) = x^m / (1 - x^m)^2, or with odd m only, or with 1 + x^m. Newton's identities write it with
// the sums of t(m)^i over all m.
string sum_of_powers(const string &m, const string &sign, int i) {
    const string power = i == 1 ? "" : "^" + std::to_string(i);
    return "sum(n=1,(x^" + m + "/(1" + sign + "x^" + m + ")^2)" + power + ")";
}

string of_two(const string &m, const string &sign) {
    return "(" + sum_of_powers(m, sign, 1) + "^2-" + sum_of_powers(m, sign, 2) + ")/2";
}

string of_three(const string &m, const string &sign) {
    const string t = sum_of_powers(m, sign, 1);
    return "(" + t + "^3-3*" + t + "*" + sum_of_powers(m, sign, 2) + "+2*" + sum_of_powers(m, sign, 3) + ")/6";
}

const vector<GeneratingFunction> SERIES{
    {2127, 3, 100000, of_two("n", "-")},
    {2128, 6, 100000, of_three("n", "-")},
    {2130, 3, 100000, of_two("n", "+")},
    {2132, 4, 100000, of_two("(2*n-1)", "-")},
};

}  // namespace

vector<NativeSequence> factor_formulas() {
    vector<NativeSequence> all;
    for (const FormulaRow &row : ROWS) {
        NativeSequence sequence = formula_sequence(row.formula, row.offset, row.first);
        sequence.id = row.id;
        sequence.largest = row.largest;
        all.push_back(std::move(sequence));
    }
    for (const GeneratingFunction &row : SERIES) all.push_back(from_generating_function(row));
    return all;
}
