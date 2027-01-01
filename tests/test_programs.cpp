// The language of programs.hpp: numbers, polynomials, lists, and functions that remember their values. Programs for well-known
// triangles are compared with direct counts that go further than the OEIS entries.
//
// usage: test_programs [part] [parts]    runs every test, or only part 0, 1, ... of them

#include <algorithm>
#include <map>
#include <numeric>
#include <set>

#include "native/programs.hpp"
#include "native/triangle_formulas.hpp"
#include "native_checks.hpp"

namespace {

Num value_of(const string &program, ll n = 0, ll k = 0) { return Program(program).at(n, k, no_limits); }

string text_of(const string &program, ll n = 0, ll k = 0) { return value_of("f(n)=n;" + program, n, k).to_string(); }

// A list of whole numbers, one by one
vector<string> items_of(const string &list, ll n = 0, ll k = 0) {
    vector<string> items;
    const ll size = value_of("f(n)=n;len(" + list + ")", n, k).small();
    for (ll i = 1; i <= size; i++) items.push_back(text_of("(" + list + ")[" + std::to_string(i) + "]", n, k));
    return items;
}

bool is_list(const string &list, const vector<string> &expected) { return items_of(list) == expected; }

bool cannot_be_read(const string &program) {
    try {
        Program{program};
    }
    catch (const runtime_error &) {
        return true;
    }
    return false;
}

bool fails(const string &program, ll n = 0, ll k = 0) {
    try {
        value_of("f(n)=n;" + program, n, k);
    }
    catch (const EvalError &) {
        return true;
    }
    return false;
}

bool takes_too_long(const string &program, ll n) {
    ll looks = 0;
    Limits few([&looks] { return (double)looks++; }, 3, 1000);  // stops when it has looked at this clock a few times
    try {
        Program(program).at(n, 0, few);
    }
    catch (const EvalError &error) {
        return error.kind == Failure::Time;
    }
    return false;
}

void test_numbers() {
    CHECK_EQUAL(text_of("2+3*4^2-1"), "49");
    CHECK_EQUAL(text_of("-2^2"), "-4");
    CHECK_EQUAL(text_of("2^3^2"), "512");
    CHECK_EQUAL(text_of("(1/2+1/3)*6"), "5");
    CHECK_EQUAL(text_of("numerator(6/4)*10+denominator(6/4)"), "32");
    CHECK_EQUAL(text_of("floor(-7/2)"), "-4");
    CHECK_EQUAL(text_of("ceiling(-7/2)"), "-3");
    CHECK_EQUAL(text_of("-7%3"), "2");
    CHECK_EQUAL(text_of("25!/24!"), "25");
    CHECK_EQUAL(text_of("gcd(12,18,27)*lcm(4,6)"), "36");
    CHECK_EQUAL(text_of("binomial(40,20)"), "137846528820");
    CHECK_EQUAL(text_of("stirling1(5,2)+stirling2(5,2)"), "65");  // without signs
    CHECK_EQUAL(text_of("isqrt(99)*10+ilog(1000,10)"), "93");
    CHECK_EQUAL(text_of("bitand(12,10)*10000+bitor(12,10)*100+xor(12,10)"), "81406");
    CHECK_EQUAL(text_of("isprime(97)-isprime(91)"), "1");
    CHECK_EQUAL(text_of("min(3,[2,5],4)+max([1,7],3)"), "9");
    CHECK_EQUAL(text_of("if(and(1<2,or(2<1,3>=3)),10,20)"), "10");
    CHECK_EQUAL(text_of("let(p=n+1,p^2)", 4), "25");
    CHECK_EQUAL(text_of("sum(j=1,10,j)+product(d:divisors(6),d)"), "91");
    CHECK_EQUAL(text_of("sum(j=1,0,j)+product(j=1,0,j)"), "1");
    CHECK_EQUAL(text_of("first(j=90,isprime(j))"), "97");
    CHECK_EQUAL(text_of("A000041(n)+A007318(n,k)", 10, 3), "162");
}

void test_polynomials() {
    const string power = "(1+x)^5";
    CHECK_EQUAL(text_of("coef(" + power + ",2)"), "10");
    CHECK_EQUAL(text_of("coef(" + power + ",6)"), "0");
    CHECK_EQUAL(text_of("degree(x^3+x)*10+lowest(x^3+x)"), "31");
    CHECK_EQUAL(text_of("degree(0*x)"), "-1");
    CHECK_EQUAL(text_of("at(diff(x^4+2*x),3)"), "110");
    CHECK_EQUAL(text_of("coef((x^5-1)/(x-1),3)"), "1");  // without a remainder
    CHECK(fails("coef((x^5-2)/(x-1),3)"));
    CHECK_EQUAL(text_of("coef((1+x)/x^2,-2)"), "1");  // exponents below 0
    CHECK_EQUAL(text_of("at(poly([1,2,3]),10)"), "321");
    CHECK(is_list("coefs(x^3-2)", {"-2", "0", "0", "1"}));
    CHECK_EQUAL(text_of("coef((1/2+x/3)^2,1)*3"), "1");
    CHECK_EQUAL(text_of("if((1+x)^2=1+2*x+x^2,1,0)"), "1");
}

void test_lists() {
    CHECK(is_list("join([3,1],[2],[])", {"3", "1", "2"}));
    CHECK(is_list("sort([3,1,2,1])", {"1", "1", "2", "3"}));
    CHECK(is_list("set([3,1,2,1])", {"1", "2", "3"}));
    CHECK(is_list("reverse(slice([5,6,7,8],2,3))", {"7", "6"}));
    CHECK(is_list("replace([5,6,7],2,0)", {"5", "0", "7"}));
    CHECK(is_list("remove([5,6,7],2)", {"5", "7"}));
    CHECK(is_list("pad([1,2],[10,20,30])", {"11", "22", "30"}));
    CHECK(is_list("flat([[1],[],[2,3]])", {"1", "2", "3"}));
    CHECK(is_list("list(i=2,4,i^2)", {"4", "9", "16"}));
    CHECK(is_list("list(d:divisors(12),d+1)", {"2", "3", "4", "5", "7", "13"}));
    CHECK(is_list("filter(d:divisors(12),d%2=0)", {"2", "4", "6", "12"}));
    CHECK(is_list("list(f:factors(360),f[1]*100+f[2])", {"203", "302", "501"}));
    CHECK(is_list("digits(13,2)", {"1", "0", "1", "1"}));
    CHECK_EQUAL(text_of("[4,5,6][-1]+len([1,1])+count([1,2,1],1)+has([1,2],2)"), "11");
    CHECK(fails("[1,2][3]"));
    CHECK(fails("[1,2]"));  // the value has to be a number
}

// The functions that wait for each other are far more than fit on the stack
void test_deep_recursion() {
    CHECK_EQUAL(value_of("f(n)=if(n=0,0,f(n-1)+1);f(n)", 200000).to_string(), "200000");
    ll a = 1, b = 1;
    for (ll i = 1; i <= 30000; i++) tie(a, b) = pair(b + 1, 2 * a % 1000);
    CHECK_EQUAL(value_of("a(n)=if(n=0,1,b(n-1)+1);b(n)=if(n=0,1,2*a(n-1)%1000);a(n)", 30000).to_string(), std::to_string(a));
}

bool calls_itself() {  // with the same arguments
    try {
        value_of("f(n)=g(n)+1;g(n)=f(n);f(n)");
    }
    catch (const EvalError &error) {
        return error.kind != Failure::Time;
    }
    return false;
}

void test_errors() {
    CHECK(Program::is_one("f(n)=n;f(k)"));
    CHECK(!Program::is_one("binomial(n,k)"));
    for (const char *wrong : {"f(n)=n;", "f(n)=n;f(1,2)", "f(n)=n;g(1)", "f(n)=m;f(1)", "f(n)=n;f(1", "f(n)=n;1+", "f(n)=n;[1,2", "f(n=n;1", "f(n)=n;f(n)=n;1"})
        CHECK(cannot_be_read(wrong));
    CHECK(fails("1/0"));
    CHECK(fails("x"));
    CHECK(calls_itself());
    CHECK(takes_too_long("f(n)=if(n=0,1,f(n-1)+1);f(n)", 100000));
    CHECK(takes_too_long("f(n)=n;first(j=1,0)", 0));  // never ends
    CHECK(takes_too_long("f(n)=f(n+1);f(n)", 0));
}

// A copy works alone, and values for other n can use what is remembered
void test_copies() {
    const Program first("b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,b(n-i*j,i-1))));b(n,n)");
    CHECK_EQUAL(first.at(50, 0, no_limits).to_string(), "204226");
    Program second(first);
    CHECK_EQUAL(second.at(100, 0, no_limits).to_string(), "190569292");
    second = Program("f(n)=n;n+k");
    CHECK_EQUAL(second.at(2, 3, no_limits).to_string(), "5");
    CHECK_EQUAL(first.at(10, 0, no_limits).to_string(), "42");
}

// ---- well-known triangles, counted one by one ----

// How often a number comes up in all partitions of n
map<ll, ll> counted_partitions(ll n, const function<ll(const vector<ll> &)> &what) {
    map<ll, ll> counts;
    vector<ll> parts;
    const function<void(ll, ll)> go = [&](ll left, ll most) {
        if (left == 0) return void(counts[what(parts)]++);
        for (ll part = min(left, most); part >= 1; part--) {
            parts.push_back(part);
            go(left - part, part);
            parts.pop_back();
        }
    };
    go(n, n);
    return counts;
}

void check_counts(const string &program, ll last, const function<map<ll, ll>(ll)> &counts) {
    const Program tested(program);
    for (ll n = 0; n <= last; n++) {
        const map<ll, ll> expected = counts(n);
        for (ll k = 0; k <= n + 1; k++) {
            const auto found = expected.find(k);
            CHECK_EQUAL(tested.at(n, k, no_limits).to_string(), std::to_string(found == expected.end() ? 0 : found->second));
        }
    }
}

void test_partitions() {
    check_counts("b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,if(j>0,x,1)*b(n-i*j,i-1))));coef(b(n,n),k)", 30, [](ll n) {  // different parts
        return counted_partitions(n, [](const vector<ll> &parts) { return (ll)set<ll>(parts.begin(), parts.end()).size(); });
    });
    check_counts("b(n,i)=if(n=0,1,if(i<1,0,sum(j=0,n/i,x^(if(j=1,1,0))*b(n-i*j,i-1))));coef(b(n,n),k)", 30, [](ll n) {  // parts that are there once
        return counted_partitions(n, [](const vector<ll> &parts) {
            return (ll)count_if(parts.begin(), parts.end(), [&](ll part) { return count(parts.begin(), parts.end(), part) == 1; });
        });
    });
    // the same with lists of counts instead of polynomials
    check_counts("b(n,i)=if(n=0,[1],if(i<1,[],let(l=b(n,i-1),if(i>n,l,pad(l,join([0],b(n-i,i)))))));let(l=b(n,n),if(k<len(l),l[k+1],0))", 30,
                 [](ll n) { return counted_partitions(n, [](const vector<ll> &parts) { return (ll)parts.size(); }); });
}

void test_permutations() {
    // by descents: u of the numbers left over are above the last one, and o below
    check_counts("b(u,o)=if(u+o=0,1,sum(j=1,o,b(u+j-1,o-j))+x*sum(j=1,u,b(u-j,o+j-1)));coef(b(n,0)/if(n>0,x,1),k)", 8, [](ll n) {
        map<ll, ll> counts;
        vector<int> order((size_t)n);
        iota(order.begin(), order.end(), 0);
        do {
            ll descents = 0;
            for (size_t i = 1; i < order.size(); i++) descents += order[i] < order[i - 1];
            counts[descents]++;
        } while (next_permutation(order.begin(), order.end()));
        return counts;
    });
    // Dyck paths of 2n steps by their peaks
    check_counts("b(m,y,t)=if(or(y<0,y>m),0,if(m=0,1,b(m-1,y-1,0)*if(t,x,1)+b(m-1,y+1,1)));coef(b(2*n,0,0),k)", 9, [](ll n) {
        map<ll, ll> counts;
        for (ll path = 0; path < 1LL << (2 * n); path++) {
            ll height = 0, peaks = 0;
            for (ll i = 0; i < 2 * n && height >= 0; i++) {
                const bool up = path >> i & 1;
                peaks += !up && i && (path >> (i - 1) & 1);
                height += up ? 1 : -1;
            }
            if (height == 0) counts[peaks]++;
        }
        return counts;
    });
}

// With a layout, as in web/data/tables
void test_triangles() {
    const NativeSequence triangle = triangle_sequence("rows 0 0 b(n)=if(n=0,1,x*b(n-1)+1);degree(b(n))", "b(n)=if(n=0,1,(1+x)*b(n-1));coef(b(n),k)", 0, {});
    ll index = 0;
    for (ll n = 0; n <= 40; n++)
        for (ll k = 0; k <= n; k++) CHECK(triangle.compute(Num(index++), no_limits) == Num(binomial(BigInt(n), k, no_limits)));
    CHECK(EntryFormula("f(n)=n;f(n)+k").is_program());
    CHECK(!EntryFormula("n+k").is_program());
    EntryFormula copied("n+k");
    copied = EntryFormula("f(n)=n;f(n)*k");
    CHECK_EQUAL(copied.at(6, 7, no_limits).to_string(), "42");
}

}  // namespace

int main(int argc, char **argv) {
    const vector<void (*)()> tests{test_numbers, test_polynomials, test_lists,        test_deep_recursion, test_errors,
                                   test_copies,  test_partitions,  test_permutations, test_triangles};
    return run_part(tests, argc, argv);
}
