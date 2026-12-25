// Reads lines "operation a b" and prints one result per line, for big_numbers_vs_python.py.

#include <functional>
#include <map>

#include "check.hpp"
#include "num/big_math.hpp"
#include "num/num.hpp"

static const map<string, function<Num(const Num &a, const Num &b, Limits &limits)>> OPERATIONS = {
    {"add", [](auto &a, auto &b, auto &) { return a + b; }},
    {"sub", [](auto &a, auto &b, auto &) { return a - b; }},
    {"mul", [](auto &a, auto &b, auto &) { return a * b; }},
    {"div", [](auto &a, auto &b, auto &) { return a / b; }},
    {"mod", [](auto &a, auto &b, auto &) { return a % b; }},
    {"size", [](auto &a, auto &, auto &) { return Num(a.digits()); }},
    {"pow", [](auto &a, auto &b, auto &limits) { return Num(big_pow(a.to_big(), b.small(), limits)); }},
    {"gcd", [](auto &a, auto &b, auto &limits) { return Num(big_gcd(a.to_big(), b.to_big(), limits)); }},
    {"root", [](auto &a, auto &b, auto &limits) { return Num(big_root(a.to_big(), b.small(), limits)); }},
    {"log", [](auto &a, auto &b, auto &limits) { return Num(big_log(a.to_big(), b.to_big(), limits)); }},
    {"range", [](auto &a, auto &b, auto &limits) { return Num(product_range(a.to_big(), b.small(), limits)); }},
    {"binomial", [](auto &a, auto &b, auto &limits) { return Num(binomial(a.to_big(), b.small(), limits)); }},
    {"digit_sum", [](auto &a, auto &b, auto &limits) { return Num(digit_sum(a.to_big(), b.to_big(), limits)); }},
    {"and", [](auto &a, auto &b, auto &limits) { return Num(bitwise(a.to_big(), b.to_big(), BitOp::And, limits)); }},
    {"or", [](auto &a, auto &b, auto &limits) { return Num(bitwise(a.to_big(), b.to_big(), BitOp::Or, limits)); }},
    {"xor", [](auto &a, auto &b, auto &limits) { return Num(bitwise(a.to_big(), b.to_big(), BitOp::Xor, limits)); }},
    {"times", [](auto &a, auto &b, auto &limits) {  // how often b goes into a
        BigInt rest = a.to_big();
        return Num(remove_factor(rest, b.to_big(), limits));
    }},
    {"without", [](auto &a, auto &b, auto &limits) {  // a divided by b that often
        BigInt rest = a.to_big();
        remove_factor(rest, b.to_big(), limits);
        return Num(rest);
    }},
};

int main() {
    ios::sync_with_stdio(false);
    string name, a, b;
    while (cin >> name >> a >> b) {
        Limits limits(nullptr, 0, 10000000);
        try {
            cout << OPERATIONS.at(name)(Num(a), Num(b), limits).to_string() << "\n";
        }
        catch (const exception &error) {
            cout << "error: " << error.what() << "\n";
        }
    }
}
