// Tests of the functions in formulas.cpp that count factorizations and sets of divisors, against direct calculations that list
// all of them.

#include <functional>
#include <set>

#include "native_checks.hpp"

namespace {

using Factors = vector<ll>;

// all factorizations of n into factors above 1, in increasing order
void list_factorizations(ll n, ll least, Factors &before, const function<void(const Factors &)> &visit) {
    if (n == 1) return visit(before);
    for (ll d = least; d <= n; d++) {
        if (n % d) continue;
        before.push_back(d);
        list_factorizations(n / d, d, before, visit);
        before.pop_back();
    }
}

ll count_factorizations(ll n, const function<ll(const Factors &)> &value) {
    ll sum = 0;
    Factors none;
    list_factorizations(n, 2, none, [&](const Factors &factors) { sum += value(factors); });
    return sum;
}

ll orders(const Factors &factors) {  // in how many ways they can be ordered
    ll ways = 1, same = 1;
    for (size_t i = 0; i < factors.size(); i++) {
        same = i && factors[i] == factors[i - 1] ? same + 1 : 1;
        ways = ways * (ll)(i + 1) / same;  // binomial coefficients, so it stays whole
    }
    return ways;
}

bool squarefree(ll n) {
    for (ll d = 2; d * d <= n; d++)
        if (n % (d * d) == 0) return false;
    return true;
}

bool all_different(const Factors &factors) { return set<ll>(factors.begin(), factors.end()).size() == factors.size(); }

void check(const string &text, ll last, const function<ll(ll n)> &expected) {
    const NativeSequence sequence = formula_sequence(text, 1);
    for (ll n = 1; n <= last; n++) {
        const Num value = compute_native(sequence, n, no_limits);
        if (value != Num(expected(n))) cerr << text << " at n = " << n << "\n";
        CHECK_EQUAL(value.to_string(), to_string(expected(n)));
    }
}

void test_factorizations() {
    const auto all_squarefree = [](const Factors &factors) { return all_of(factors.begin(), factors.end(), squarefree); };
    check("factorizations(k,n,1)", 400, [](ll n) { return count_factorizations(n, [](const Factors &) { return 1; }); });
    check("factorizations(k,n,A008966(k))", 400, [&](ll n) { return count_factorizations(n, all_squarefree); });
    check("factorizations(k,n,-1)", 400, [](ll n) { return count_factorizations(n, [](const Factors &f) { return f.size() % 2 ? -1 : 1; }); });
    // k kinds of the factor k: m times the same one can have binomial(k + m - 1, m) kinds, or binomial(k, m) if they are different
    const auto of_kinds = [](bool strict) {
        return [=](ll n) {
            return count_factorizations(n, [=](const Factors &f) {
                ll ways = 1, same = 0;
                for (size_t i = 0; i < f.size(); i++) {
                    same = i && f[i] == f[i - 1] ? same + 1 : 1;
                    ways = ways * (strict ? f[i] - same + 1 : f[i] + same - 1) / same;
                }
                return ways;
            });
        };
    };
    check("factorizations(k,n,k)", 256, of_kinds(false));
    check("strictfactorizations(k,n,k)", 256, of_kinds(true));
    check("strictfactorizations(k,n,-1)", 256, [](ll n) {
        return count_factorizations(n, [](const Factors &f) { return !all_different(f) ? 0 : f.size() % 2 ? -1 : 1; });
    });
    check("strictfactorizations(k,n,1)", 400, [](ll n) { return count_factorizations(n, all_different); });
    check("strictfactorizations(k,n,A008966(k))", 400,
          [&](ll n) { return count_factorizations(n, [&](const Factors &f) { return all_different(f) && all_squarefree(f); }); });
    check("orderedfactorizations(k,n,1)", 400, [](ll n) { return count_factorizations(n, orders); });
    check("orderedfactorizations(k,n,A008966(k))", 400,
          [&](ll n) { return count_factorizations(n, [&](const Factors &f) { return all_squarefree(f) ? orders(f) : 0; }); });
    // one inside a sum, and with n in the condition
    check("sumdiv(j,n,strictfactorizations(k,j,k<n))", 150, [](ll n) {
        ll sum = 0;
        for (ll j = 1; j <= n; j++)
            if (n % j == 0) sum += count_factorizations(j, [&](const Factors &f) { return all_different(f) && (f.empty() || f.back() < n); });
        return sum;
    });
}

void test_fitting() {
    const auto each_two = [](const function<bool(ll, ll)> &fits) {
        return [=](ll n) {
            return count_factorizations(n, [&](const Factors &factors) {
                for (size_t i = 0; i < factors.size(); i++)
                    for (size_t j = i + 1; j < factors.size(); j++)
                        if (!fits(factors[i], factors[j])) return false;
                return true;
            });
        };
    };
    check("fittingfactorizations(j,k,n,1)", 400, each_two([](ll, ll) { return true; }));
    check("fittingfactorizations(j,k,n,gcd(j,k)>1)", 400, each_two([](ll a, ll b) { return gcd(a, b) > 1; }));
    check("fittingfactorizations(j,k,n,j<>k)", 400, each_two([](ll a, ll b) { return a != b; }));
    check("fittingfactorizations(j,k,n,or(j=k,k%j>0))", 400, each_two([](ll a, ll b) { return a == b || b % a > 0; }));
}

// the sums of all sets of these numbers
vector<ll> all_sums(const vector<ll> &numbers) {
    vector<ll> sums{0};
    for (ll number : numbers)
        for (size_t i = sums.size(); i-- > 0;) sums.push_back(sums[i] + number);
    return sums;
}

vector<ll> divisors(ll n, const function<bool(ll)> &wanted) {
    vector<ll> found;
    for (ll d = 1; d <= n; d++)
        if (n % d == 0 && wanted(d)) found.push_back(d);
    return found;
}

void test_sets() {
    check("divisorsets(k,n,n,if(k<n,k,0))", 400, [](ll n) {
        const vector<ll> sums = all_sums(divisors(n, [&](ll d) { return d < n; }));
        return count(sums.begin(), sums.end(), n);
    });
    check("divisorsets(k,n,floor(A000203(n)/2),k)", 360, [](ll n) {
        const vector<ll> all = divisors(n, [](ll) { return true; }), sums = all_sums(all);
        return count(sums.begin(), sums.end(), accumulate(all.begin(), all.end(), 0LL) / 2);
    });
    check("divisorsums(k,n,k)", 360, [](ll n) {
        const vector<ll> sums = all_sums(divisors(n, [](ll) { return true; }));
        return (ll)set<ll>(sums.begin(), sums.end()).size();
    });
    check("divisorsums(k,n,if(gcd(k,n/k)=1,k,0))", 360, [](ll n) {
        const vector<ll> sums = all_sums(divisors(n, [&](ll d) { return gcd(d, n / d) == 1; }));
        return (ll)set<ll>(sums.begin(), sums.end()).size();
    });
    // 720720 has 240 divisors, so these counts are longer than 64 bits
    check("divisorsets(k,720720,40*n,1)-binomial(240,40*n)", 3, [](ll) { return 0; });
}

void test_mistakes() {
    for (const char *text : {"factorizations(n,n,1)", "factorizations(k,n)", "fittingfactorizations(k,k,n,1)", "divisorsets(k,n,1)", "divisorsums(n,1)"})
        check_error([&] { formula_sequence(text, 1); }, "");
    check_error([] { compute_native(formula_sequence("divisorsums(k,n,-k)", 1), 6, no_limits); }, "");
    check_error([] { compute_native(formula_sequence("factorizations(k,n-9,1)", 1), 6, no_limits); }, "");
}

}  // namespace

int main(int argc, char **argv) { return run_part({test_factorizations, test_fitting, test_sets, test_mistakes}, argc, argv); }
