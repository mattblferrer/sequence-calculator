// Tests for src/native/column_formulas.cpp: every value has to be the same as from formulas.cpp.

#include <map>
#include <regex>

#include "native/column_formulas.hpp"
#include "native_checks.hpp"

namespace {

// The values for these numbers, where the place of the i-th one is i + 5. At most "unknown" may be missing. "same" is
// another formula for formulas.cpp.
void check(const string &text, const vector<ll> &numbers, ll low, ll high, size_t unknown = 0, const string &same = "") {
    const optional<ColumnFormula> formula = ColumnFormula::read(text);
    if (!formula) cerr << text << "\n";
    CHECK(formula.has_value());
    if (!formula) return;
    vector<ll> places;
    for (size_t i = 0; i < numbers.size(); i++) places.push_back((ll)i + 5);
    const Column values = formula->at(numbers, places, low, high, no_limits);
    const FormulaValue exact = formula_in_n_and_k(same.empty() ? text : same)(no_limits);
    size_t missing = 0;
    for (size_t i = 0; i < numbers.size(); i++) {
        if (!values.is_known(i)) {
            missing++;
            continue;
        }
        const optional<Num> expected = exact(places[i], numbers[i]);
        if (expected ? values.bottom_at(i) != 1 || Num(values.top_at(i)) != *expected : values.bottom_at(i) == 1) {
            cerr << text << " for k = " << numbers[i] << ": " << values.top_at(i) << "/" << values.bottom_at(i) << "\n";
            CHECK(false);
            return;
        }
    }
    if (missing > unknown) cerr << text << " has " << missing << " unknown values from k = " << low << " on\n";
    CHECK(missing <= unknown);
}

vector<ll> all_between(ll low, ll high, ll step = 1) {
    vector<ll> numbers;
    for (ll k = low; k < high; k += step) numbers.push_back(k);
    return numbers;
}

void check_everywhere(const string &text, const string &same = "") {
    check(text, all_between(1, 2000), 1, 2000, 0, same);
    check(text, all_between(200000000, 200000500), 200000000, 200000500, 0, same);
    check(text, all_between(2000001, 2030000, 97), 2000001, 2030000, 0, same);  // these are factored alone
    if (text.find("k^2") == string::npos) check(text, all_between(999999000000, 999999000003), 999999000000, 999999000003, 0, same);
}

void test_arithmetic() {
    for (const char *text : {"k", "n", "7", "2*k-n", "k^2+k+1", "-k", "k/6", "k/6+n/4", "(k/6)*(n/10)", "(k/6)/(n/10)", "k/6-k/10",
                             "k%7", "(3-k)%7", "2^(k%60)", "gcd(k,360)", "max(k,2*n)", "min(k/7,k/5-3)", "abs(500-k)", "sign(500-k)",
                             "xor(k,12)", "bitor(k,12)", "bitand(k,12)", "numerator(k/12)", "denominator(k/12)"})
        check_everywhere(text);
}

void test_rounding() {
    for (const char *text : {"floor(k/7)", "floor((3-k)/7)", "ceiling(k/7)", "ceiling((3-k)/7)", "floor(k/7+n/4)", "floor(sqrt(k))",
                             "floor(sqrt(k/3))", "floor((k/3)/(n/7))", "ceiling(k/3-n/4)"})
        check_everywhere(text);
}

void test_conditions() {
    for (const char *text : {"k<n+990", "k>=1000", "k/7<=n/5", "k/6=n/4", "k<>1005", "not(k%3)", "and(k%2=1,k%3=1)", "or(k%2=1,k%3=1)",
                             "if(k%2=1,k/3,n)", "k%3=n%2"})
        check_everywhere(text);
    // an error in a part that isn't needed doesn't matter
    check("or(k>=3,1/(k-2)>0)", all_between(1, 100), 1, 100, 1);
    check("and(k%2=1,1/(k%2)=1)", all_between(1, 100), 1, 100);
    check("if(k%2=1,1/(k%2),5)", all_between(1, 100), 1, 100);
}

void test_digits() {
    for (const char *text : {"digitsum(k,10)", "digitsum(k,2)", "A000120(k)", "A000196(k)", "A004086(k)", "A007953(k)", "A007954(k)",
                             "A010052(k)", "A055642(k)", "k/digitsum(k,10)", "A004086(k+1)=k"})
        check_everywhere(text);
}

void test_functions_of_the_prime_factors() {
    const map<int, string> same{
        {5, "prodprimes(x,e+1)"}, {10, "prodprimes(x,p^e-p^(e-1))"}, {203, "prodprimes(x,(p^(e+1)-1)/(p-1))"},
        {1065, "prodprimes(x,(p^(e+1)-1)/(p-1))-x"}, {1221, "sumprimes(x,1)"}, {1222, "sumprimes(x,e)"}, {1414, "sumprimes(x,p*e)"},
        {1615, "prodprimes(x,p^e+p^(e-1))"}, {2322, "A002322(x)"}, {3415, "sumprimes(x,(x)*e/p)"}, {6530, "max(1,maxprimes(x,p))"},
        {7947, "prodprimes(x,p)"}, {8472, "sumprimes(x,p)"}, {8683, "prodprimes(x,0-(e=1))"}, {8966, "prodprimes(x,e=1)"},
        {10051, "isprime(x)"}, {20639, "max(1,minprimes(x,p))"}, {34444, "prodprimes(x,2)"}, {34448, "prodprimes(x,p^e+1)"},
        {47994, "prodprimes(x,p^e-1)"}, {51903, "maxprimes(x,e)"}, {51904, "minprimes(x,e)"}, {51953, "x-prodprimes(x,p^e-p^(e-1))"}};
    for (const auto &[id, formula] : same)
        for (const string argument : {"k", "k+2", "3*k+1", "6*k-2", "k^2+1"}) {
            const string with_argument = regex_replace(formula, regex("\\bx\\b"), "(" + argument + ")");
            check_everywhere(a_number(id) + "(" + argument + ")", with_argument);
        }
    check_everywhere("A000203(A000010(k))");
}

void test_several_functions_from_one_sieve() {
    check_everywhere("A000010(k)=A000010(k+2)");
    check_everywhere("A000203(k)-2*k");
    check_everywhere("A000005(k)+100*A000005(k+3)-A001221(2*k+1)+A001222(2*k+7)");
    check_everywhere("isprime(k)+isprime(k+2)+isprime(k^2+k+1)");
    check("A000010(k-10)", all_between(1, 100), 1, 100, 10);  // there is no phi of 0 and below
    check("A000005(10^17+k)", all_between(1, 20), 1, 20, 20);
}

void test_sums_over_primes() {
    for (const char *text : {"sumprimes(k,p*e)", "sumprimes(k,digitsum(e,2))%2=0", "prodprimes(k,p%4<>3)", "maxprimes(k,p%10)",
                             "minprimes(k,e)", "sumprimes(k+1,p*r)", "sumprimes(k,k%p+n)", "sumprimes(k^2+1,p)", "sumprimes(2*k+1,e*r)",
                             "prodprimes(k,p+1)", "sumprimes(k,k/p)", "sumprimes(k,1/p)", "prodprimes(k,1+1/p)", "sumprimes(k,A000010(e))"})
        check_everywhere(text);
}

void test_too_large_for_64_bits() {
    check("k^7", all_between(100, 1000), 100, 1000, 900 - (512 - 100));
    check("(k^4)*(k^4)/k^8", all_between(1, 1000), 1, 1000, 999);
    check("2^k", all_between(1, 100), 1, 100, 37);
}

void test_what_it_does_not_know() {
    for (const char *text : {"F(k)", "sum(j=1,k,j)", "sqrt(k)", "A000045(k)", "sumprimes(k,sumprimes(p+1,p))"}) CHECK(!ColumnFormula::read(text));
}

}  // namespace

int main() {
    test_arithmetic();
    test_rounding();
    test_conditions();
    test_digits();
    test_functions_of_the_prime_factors();
    test_several_functions_from_one_sieve();
    test_sums_over_primes();
    test_too_large_for_64_bits();
    test_what_it_does_not_know();
    return test_result();
}
