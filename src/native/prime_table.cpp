// Searches for primes, and for some other numbers, that are given by a line of text in web/data/tables (kind "prime"). It
// is in the column "formula", and has parts with a semicolon between them:
//
//     primes; mod 40 7 19 23; prime (p-1)/2           the primes p = 7, 19 or 23 mod 40 with (p-1)/2 also prime
//     values 1 k^2+1                                  the primes of the form k^2 + 1, for k = 1, 2, 3, ...
//     primes; give rebase(p,2,10)                     the primes in binary
//
// The first part is where the numbers p come from, in the order of the sequence. Each has a number k too:
//   primes                      all primes; p is the k-th one
//   numbers                     p = k = 1, 2, 3, ... The only source with numbers that aren't prime, besides "made"
//   made <m> <r> ...            1 and the numbers where all prime factors are one of the r mod m
//   values <k> <formula>        the primes among the values of a formula in k, from this k on. They have to increase
//   form <where> <d> <c> ...    the primes (c0 x^e + c1 x^(e-1) y + ... + ce y^e) / d. The form has to be positive, and
//                               "where" is all, nonneg or pos: x and y can be any whole numbers, only >= 0, or only > 0
//   digits <b> <d> ...          the primes that only have the digits d in base b
//   terms <A-number>            the primes in an increasing sequence that is native, also in a table; p is its term for n = k
//
// Then there can be conditions. Formulas have p, and also k where the source has one, and all that formulas.cpp knows:
//   mod <m> <r> ...             p is one of the r mod m
//   prime <formula>, composite <formula>       the value is prime, or it is above 1 and not prime
//   if <formula>                the value isn't 0, such as digitsum(p,10)=7
//   order <b> <k>               the order of b mod p is (p-1)/k. With k = 1, b is a primitive root
//   root <g>                    the smallest positive primitive root mod p is g
//   symbol <a> <s>              the Kronecker symbol (a/p) is s
//   power <m> <a>, nopower <m> <a>             x^m = a mod p has a solution, or none
//   reaches <b> <c>             b^x = c mod p has a solution
//   rank <P> <Q> <k>            the first n > 0 where p divides U(n) is (p - (D/p))/k, for the Lucas sequence with
//                               U(n) = P U(n-1) - Q U(n-2) and D = P^2 - 4Q. (1, -1) are the Fibonacci numbers
//   gaps <g> ...                the differences between p and the next primes
//
// In the end, there can be
//   give <formula>              the term, if it isn't p
//   last <n>                    the largest n, instead of the one for this kind of search
//
// The status is empty if all numbers are certain to be prime. If a number above 3.3 * 10^24 only passes the Baillie-PSW
// test, which isn't a proof, the calculation stops, except with the status "unproven".

#include <cmath>
#include <numeric>
#include <regex>
#include <sstream>

#include "native/prime_sieve.hpp"
#include "native/tools.hpp"
#include "num/a_number.hpp"
#include "num/big_math.hpp"

namespace {

using Take = function<bool(const Num &p, ll k)>;  // takes the next number, and returns false when there are enough
using Source = function<void(const Take &take, Limits &limits)>;
using Condition = function<bool(const Num &p, ll k)>;
using MakeCondition = function<Condition(Limits &limits)>;

struct Search {
    Source source;
    vector<MakeCondition> conditions;
    string formula;  // for the terms; empty if they are p
    ll largest = 300000;
    bool all_primes = false, only_primes = true, unproven = false;
    vector<int> sources = {};  // the other sequences that it needs
};

// ---- reading ----

string trimmed(const string &text) {
    const size_t from = text.find_first_not_of(' '), to = text.find_last_not_of(' ');
    return from == string::npos ? "" : text.substr(from, to - from + 1);
}

ll read_ll(const string &text) {
    size_t used = 0;
    const ll value = stoll(text, &used);
    if (used != text.size()) throw runtime_error(text + " isn't a number");
    return value;
}

struct Part {
    string name, text;  // text is all after the name

    vector<ll> numbers(size_t least, size_t most = SIZE_MAX) const {
        istringstream words(text);
        vector<ll> found;
        for (string word; words >> word;) found.push_back(read_ll(word));
        if (found.size() < least || found.size() > most) throw runtime_error("wrong number of values after " + name);
        return found;
    }
};

vector<Part> read_parts(const string &line) {
    vector<Part> parts;
    istringstream items(line);
    for (string item; getline(items, item, ';');) {
        item = trimmed(item);
        const size_t space = item.find(' ');
        parts.push_back({item.substr(0, space), space == string::npos ? "" : trimmed(item.substr(space))});
    }
    if (parts.empty()) throw runtime_error("the search is missing");
    return parts;
}

// formulas.cpp calls the first variable n
function<FormulaValue(Limits &)> formula_in_p(const string &text) {
    static const regex P("\\bp\\b");
    return formula_in_n_and_k(regex_replace(text, P, "n"));
}

// ---- tests ----

bool certain_prime(const Num &value, bool unproven, Limits &limits) {
    const Primality found = primality(value, limits);
    if (found == Primality::Probable && !unproven)
        throw EvalError(Failure::TooLarge, "a number got too large for a test that proves that it is prime");
    return found != Primality::Composite;
}

ll positive_rest(ll a, ll m) { return (a % m + m) % m; }

ll mod_power(ll base, ll exponent, ll p) {  // base in [0, p) and p prime
    if (p == 2) return exponent ? base : 1;
    const OddModulus mod(p);
    return mod.times(mod.power(mod.to(base), exponent), 1);
}

// is the order of b mod p (p-1)/k?
bool has_order(ll b, ll k, ll p, Limits &limits) {
    limits.tick(100);
    const ll rest = positive_rest(b, p);
    if (rest == 0 || (p - 1) % k) return false;
    const ll order = (p - 1) / k;
    if (p == 2) return true;
    const OddModulus mod(p);
    const ll one = mod.to(1), base = mod.to(rest);
    if (mod.power(base, order) != one) return false;
    if (order % 2 == 0 && mod.power(base, order / 2) == one) return false;  // most of the others, without factoring
    if (order % 3 == 0 && mod.power(base, order / 3) == one) return false;
    limits.tick(1000);
    for (auto [q, e] : factorize(order, limits))
        if (q > 3 && mod.power(base, order / q) == one) return false;
    return true;
}

bool smallest_root_is(ll g, ll p, Limits &limits) {
    if (!has_order(g, 1, p, limits)) return false;
    for (ll smaller = 1; smaller < g; smaller++)
        if (has_order(smaller, 1, p, limits)) return false;
    return true;
}

bool is_power(ll m, ll a, ll p) {
    const ll rest = positive_rest(a, p);
    return rest == 0 || mod_power(rest, (p - 1) / gcd(m, p - 1), p) == 1;
}

ll order_of(ll b, ll p, Limits &limits) {  // b isn't 0 mod p
    ll order = p - 1;
    limits.tick(1000);
    for (auto [q, e] : factorize(p - 1, limits))
        while (order % q == 0 && mod_power(b, order / q, p) == 1) order /= q;
    return order;
}

// The powers of b are the group of all c whose order divides that of b, because the group mod p is cyclic.
bool reaches(ll b, ll c, ll p, Limits &limits) {
    b = positive_rest(b, p), c = positive_rest(c, p);
    if (b == 0) return c <= 1;  // b^0 = 1
    return c && mod_power(c, order_of(b, p, limits), p) == 1;
}

// U(n) mod p for the Lucas sequence, by doubling: U(2n) = U(n) (2 U(n+1) - P U(n)) and U(2n+1) = U(n+1)^2 - Q U(n)^2
ll lucas_u(ll big_p, ll q, ll n, ll p) {
    const auto product = [p](ll a, ll b) { return (ll)((i128)a * b % p); };
    ll u = 0, next = 1 % p;
    for (int i = 63 - __builtin_clzll((ull)n); i >= 0; i--) {
        const ll twice = product(u, positive_rest(2 * next - product(big_p, u), p));
        const ll odd = positive_rest(product(next, next) - product(q, product(u, u)), p);
        u = twice, next = odd;
        if (n >> i & 1) {
            const ll after = positive_rest(product(big_p, next) - product(q, u), p);
            u = next, next = after;
        }
    }
    return u;
}

// If p doesn't divide Q, the n with p | U(n) are the multiples of the first one, and p - (D/p) is one of them (Lucas).
bool has_rank(ll big_p, ll q, ll k, ll p, Limits &limits) {
    limits.tick(2000);
    if (q % p == 0) return false;
    const ll all = p - kronecker(big_p * big_p - 4 * q, p);
    if (all % k) return false;
    const ll rank = all / k, first = positive_rest(big_p, p), second = positive_rest(q, p);
    if (lucas_u(first, second, rank, p) != 0) return false;
    for (auto [prime, e] : factorize(rank, limits))
        if (lucas_u(first, second, rank / prime, p) == 0) return false;
    return true;
}

// ---- conditions ----

ll small_prime(const Num &p) {
    if (!p.is_small() || p > Num(1000000000000000000)) throw EvalError(Failure::TooLarge, "a prime got above 10^18");
    return p.small();
}

MakeCondition for_small(function<bool(ll p, Limits &limits)> test) {
    return [test](Limits &limits) -> Condition { return [&limits, test](const Num &p, ll) { return test(small_prime(p), limits); }; };
}

MakeCondition one_of_residues(const vector<ll> &numbers) {
    const ll m = numbers[0];
    if (m < 1 || m > 100000000) throw runtime_error("the modulus is too small or too large");
    auto wanted = make_shared<vector<char>>(m);
    for (size_t i = 1; i < numbers.size(); i++) (*wanted)[positive_rest(numbers[i], m)] = 1;
    return [=](Limits &) -> Condition { return [=](const Num &p, ll) { return (*wanted)[(p % m).small()]; }; };
}

MakeCondition with_formula(const string &name, const string &text, bool unproven) {
    const auto formula = formula_in_p(text);
    return [=](Limits &limits) -> Condition {
        const FormulaValue value_of = formula(limits);
        return [=, &limits](const Num &p, ll k) {
            const optional<Num> value = value_of(p, k);
            if (name == "if") return !value || !value->is_zero();  // a fraction isn't 0
            if (!value || *value <= Num(1)) return false;
            return certain_prime(*value, unproven, limits) == (name == "prime");
        };
    };
}

bool has_gaps(ll p, const vector<ll> &gaps) {
    ll at = p;
    for (ll gap : gaps) {
        if (!is_prime(at + gap)) return false;  // most of the others, without looking at what is between
        at += gap;
    }
    at = p;
    for (ll gap : gaps) {
        if (next_prime(at) != at + gap) return false;
        at += gap;
    }
    return true;
}

MakeCondition read_condition(const Part &part, bool unproven) {
    const string &name = part.name;
    if (name == "if" || name == "prime" || name == "composite") return with_formula(name, part.text, unproven);
    if (name == "mod") return one_of_residues(part.numbers(2));
    if (name == "gaps") {
        const vector<ll> gaps = part.numbers(1);
        if (any_of(gaps.begin(), gaps.end(), [](ll gap) { return gap < 1; })) throw runtime_error("a gap is at least 1");
        return for_small([=](ll p, Limits &limits) { return limits.tick(1000), has_gaps(p, gaps); });
    }
    const vector<ll> x = part.numbers(name == "root" ? 1 : name == "rank" ? 3 : 2, 3);
    if (any_of(x.begin(), x.end(), [](ll value) { return llabs(value) > 1000000000; })) throw runtime_error("a number is too large");
    const auto need = [](bool fine) { if (!fine) throw runtime_error("a number has to be above 0"); };
    if (name == "order") return need(x[1] > 0), for_small([=](ll p, Limits &limits) { return has_order(x[0], x[1], p, limits); });
    if (name == "root") return need(x[0] > 0), for_small([=](ll p, Limits &limits) { return smallest_root_is(x[0], p, limits); });
    if (name == "symbol") return for_small([=](ll p, Limits &limits) { return limits.tick(50), kronecker(x[0], p) == x[1]; });
    if (name == "power" || name == "nopower") {
        const bool wanted = name == "power";
        return need(x[0] > 0), for_small([=](ll p, Limits &limits) { return limits.tick(200), is_power(x[0], x[1], p) == wanted; });
    }
    if (name == "reaches") return for_small([=](ll p, Limits &limits) { return reaches(x[0], x[1], p, limits); });
    if (name == "rank") return need(x[2] > 0), for_small([=](ll p, Limits &limits) { return has_rank(x[0], x[1], x[2], p, limits); });
    throw runtime_error("unknown condition " + name);
}

// ---- sources ----

void all_primes(const Take &take, Limits &limits) {
    ll k = 0;
    PrimeSieve(0, limits).visit([&](ll p) { return take(p, ++k); });
}

void all_numbers(const Take &take, Limits &limits) {
    for (ll k = 1; take(k, k); k++) limits.tick(5);
}

Source numbers_made_of(const vector<ll> &numbers) {
    const auto wanted = one_of_residues(numbers);
    return [=](const Take &take, Limits &limits) {
        const Condition is_wanted = wanted(limits);
        ll k = 0;
        for (ll low = 1, size = 1024;; low += size, size = min(2 * size, 1LL << 20)) {
            vector<char> fits(size, 1);
            factor_block(low, low + size, [&](ll i, ll p, int) { fits[i] &= is_wanted(p, 0); }, limits);
            for (ll i = 0; i < size; i++)
                if (fits[i] && !take(low + i, ++k)) return;
        }
    };
}

Source values_of(const string &text, bool unproven) {
    const size_t space = text.find(' ');
    if (space == string::npos) throw runtime_error("values needs the first k and a formula");
    const ll first = read_ll(text.substr(0, space));
    const auto formula = formula_in_n_and_k(text.substr(space + 1));
    return [=](const Take &take, Limits &limits) {
        const FormulaValue value_of = formula(limits);
        for (ll k = first;; k++) {
            const optional<Num> value = value_of(0, k);
            if (value) limits.check_digits((double)value->digits());
            if (value && *value > Num(1) && certain_prime(*value, unproven, limits) && !take(*value, k)) return;
        }
    };
}

int read_a_number(const string &name) {
    if (name.size() != 7 || name[0] != 'A') throw runtime_error("terms needs an A-number");
    return (int)read_ll(name.substr(1));
}

Source primes_in(int id, const FindSequence &find, bool unproven) {
    return [=](const Take &take, Limits &limits) {
        const NativeSequence *sequence = find(id);  // only now, because its table may be read later than this one
        if (!sequence) throw EvalError(Failure::NotAvailable, "it needs " + a_number(id));
        const ll first = sequence->offset, end = sequence->largest.value_or(LLONG_MAX);
        const ComputeOne one = compute_several(*sequence);
        Num before = -1;
        auto next = [&](const Num &p, ll k) {
            limits.tick(20);
            const bool again = p == before;
            before = p;
            return again || p < Num(2) || !certain_prime(p, unproven, limits) || take(p, k);
        };
        if (!sequence->list) {
            for (ll k = first; k <= end; k++)
                if (!next(one(k, limits), k)) return;
        }
        else for (ll count = 1000, done = 0; first + done <= end; count *= 4) {  // longer and longer lists
            const vector<Num> terms = sequence->list(min(end, first + count - 1), limits);
            for (; done < (ll)terms.size(); done++)
                if (!next(terms[(size_t)done], first + done)) return;
        }
        throw EvalError(Failure::TooLarge, "there are too few primes among the terms that it can compute");
    };
}

// Counts up in base b with only these digits, from the shortest numbers to the longest.
Source primes_with_digits(const vector<ll> &numbers, bool unproven) {
    const ll base = numbers[0];
    vector<ll> digits(numbers.begin() + 1, numbers.end());
    sort(digits.begin(), digits.end());
    digits.erase(unique(digits.begin(), digits.end()), digits.end());
    if (base < 2 || base > 1000 || digits[0] < 0 || digits.back() >= base) throw runtime_error("a digit is too large");
    if (digits.back() == 0) throw runtime_error("there is no number with only the digit 0");
    return [=](const Take &take, Limits &limits) {
        ll k = 0;
        // the numbers with the digits so far, in order; those with one more digit come from each of them
        vector<size_t> places{digits[0] == 0 ? size_t{1} : 0};
        while (true) {
            Num value = 0;
            for (size_t place : places) value = value * base + digits[place];
            limits.tick(10 * (ll)places.size());
            limits.check_digits((double)value.digits());
            if (certain_prime(value, unproven, limits) && !take(value, ++k)) return;
            size_t i = places.size();
            while (i > 0 && places[i - 1] + 1 == digits.size()) places[--i] = 0;
            if (i > 0) places[i - 1]++;
            else {
                places[0] = digits[0] == 0 ? 1 : 0;
                places.push_back(0);
            }
        }
    };
}

// c0 x^e + c1 x^(e-1) y + ... + ce y^e
class Form {
public:
    explicit Form(vector<ll> coefficients): c(std::move(coefficients)), degree((int)c.size() - 1) {}

    i128 operator()(ll x, ll y) const {
        i128 value = 0, power = 1;
        for (ll coefficient : c) value = value * x + coefficient * power, power *= y;
        return value;
    }

    // Numbers s and t > 0 with f(x, y) >= s |x|^e and f(x, y) >= t |y|^e, or 0 if it isn't positive. In the square with
    // the corners (1, 1) and (-1, -1), it looks at small steps on the sides. Between two points with the distance h, f is at
    // least its value at one of them minus h / 2 times the largest slope. The other points are multiples of these.
    pair<double, double> bounds(bool only_positive) const {
        constexpr int STEPS = 4000;
        double slope = 0;
        for (ll coefficient : c) slope += degree * fabs((double)coefficient);
        const auto at = [&](double x, double y) {
            double value = 0, power = 1;
            for (ll coefficient : c) value = value * x + (double)coefficient * power, power *= y;
            return value;
        };
        double of_x = INFINITY, of_y = INFINITY;
        for (int i = only_positive ? 0 : -STEPS; i < STEPS; i++) {
            const double from = (double)i / STEPS, to = (double)(i + 1) / STEPS;
            const double most = pow(max(fabs(from), fabs(to)), degree), step = slope / STEPS;
            const double beside = min(at(1, from), at(1, to)) - step, above = min(at(from, 1), at(to, 1)) - step;
            of_x = min({of_x, beside, above / most});
            of_y = min({of_y, above, beside / most});
        }
        if (degree == 2) {  // the steps are too large for x^2 + 18480 y^2, but a x^2 + b xy + c y^2 has its exact minimum
            const double rest = 4.0 * (double)c[0] * (double)c[2] - (double)c[1] * (double)c[1];  // below 4 * 10^12, so exact
            if (c[0] > 0 && rest > 0) of_x = max(of_x, rest / (4.0 * (double)c[2])), of_y = max(of_y, rest / (4.0 * (double)c[0]));
        }
        return {max(of_x, 0.0), max(of_y, 0.0)};
    }

    vector<ll> c;
    int degree;
};

Source primes_of_form(const string &text, bool unproven) {
    istringstream words(text);
    string where, divisor;
    words >> where >> divisor;
    vector<ll> coefficients;
    for (string word; words >> word;) coefficients.push_back(read_ll(word));
    const ll d = read_ll(divisor);
    if ((where != "all" && where != "nonneg" && where != "pos") || d < 1) throw runtime_error("form needs all, nonneg or pos, and d > 0");
    if (coefficients.size() < 3 || coefficients.size() > 13) throw runtime_error("a form has the degree 2 to 12");
    if (any_of(coefficients.begin(), coefficients.end(), [](ll c) { return llabs(c) > 1000000; })) throw runtime_error("a number is too large");
    const Form form(coefficients);
    const bool all = where == "all";
    if (all && form.degree % 2) throw runtime_error("a form of odd degree isn't positive everywhere");
    const auto [of_x, of_y] = form.bounds(!all);
    if (of_x <= 0 || of_y <= 0) throw runtime_error("the form isn't positive");
    return [=](const Take &take, Limits &limits) {
        const double sizes = accumulate(form.c.begin(), form.c.end(), 0.0, [](double sum, ll c) { return sum + fabs((double)c); });
        i128 before = 0;
        ll k = 0;
        for (double bound = 1000;; bound *= 8) {  // all primes up to the bound, after those up to the last one
            const auto most = [&](double least) { return (ll)(pow(bound * (double)d / least, 1.0 / form.degree) * (1 + 1e-9)) + 1; };
            const ll x_most = most(of_x), y_most = most(of_y), first = where == "pos" ? 1 : 0;
            if (sizes * pow((double)max(x_most, y_most), form.degree) > 1e38 || bound * (double)d > 1e38)
                throw EvalError(Failure::TooLarge, "a prime needs more than 128 bits");
            const i128 limit = (i128)bound * d;
            vector<i128> values;
            for (ll y = first; y <= y_most; y++) {  // (-x, -y) has the same value as (x, y)
                const ll x_least = all ? -x_most : first;
                limits.tick(form.degree * (x_most - x_least + 1));
                for (ll x = x_least; x <= x_most; x++) {
                    const i128 value = form(x, y);
                    if (value > limit || value <= before * d || (d > 1 && value % d)) continue;
                    const i128 p = d > 1 ? value / d : value;
                    if (p % 2 || p == 2) values.push_back(p);
                }
            }
            limits.tick(20 * (ll)values.size());
            sort(values.begin(), values.end());
            values.erase(unique(values.begin(), values.end()), values.end());
            for (i128 p : values) {
                const Num value = to_num(p);
                if (certain_prime(value, unproven, limits) && !take(value, ++k)) return;
            }
            before = (i128)bound;
        }
    };
}

void read_source(const Part &part, const FindSequence &find, Search &search) {
    if (part.name == "primes") search.source = all_primes, search.all_primes = true;
    else if (part.name == "numbers") search.source = all_numbers, search.only_primes = false;
    else if (part.name == "made") search.source = numbers_made_of(part.numbers(2)), search.largest = 1000000, search.only_primes = false;
    else if (part.name == "values") search.source = values_of(part.text, search.unproven);
    else if (part.name == "form") search.source = primes_of_form(part.text, search.unproven), search.largest = 100000;
    else if (part.name == "digits") search.source = primes_with_digits(part.numbers(2), search.unproven), search.largest = 100000;
    else if (part.name == "terms") {
        search.sources = {read_a_number(part.text)};
        search.source = primes_in(search.sources[0], find, search.unproven), search.largest = 100000;
    }
    else throw runtime_error("unknown source " + part.name);
}

// ---- the sequence ----

Num term_from(const FormulaValue &formula, const Num &p, ll k) {
    const optional<Num> value = formula(p, k);
    if (!value) throw EvalError(Failure::Internal, "the formula doesn't give a whole number here");
    return *value;
}

vector<Num> run(const Search &search, const function<FormulaValue(Limits &)> &give, ll count, bool all, Limits &limits) {
    vector<Condition> conditions;
    for (const MakeCondition &make : search.conditions) conditions.push_back(make(limits));
    const FormulaValue formula = give ? give(limits) : nullptr;
    vector<Num> terms;
    ll found = 0;
    search.source([&](const Num &p, ll k) {
        for (const Condition &fits : conditions)
            if (!fits(p, k)) return true;
        found++;
        if (all || found == count) terms.push_back(formula ? term_from(formula, p, k) : p);
        return found < count;
    }, limits);
    return terms;
}

string method_text(const vector<Part> &parts, const Search &search) {
    string text = search.all_primes ? "Sieves the primes" : search.only_primes ? "Tests numbers for primes" : "Goes through the numbers";
    text += " in order, and keeps those that fit: ";
    for (size_t i = 0; i < parts.size(); i++) {
        if (parts[i].name == "last") continue;
        text += (i ? "; " : "") + parts[i].name + (parts[i].text.empty() ? "" : " " + parts[i].text);
    }
    return text + ".";
}

}  // namespace

NativeSequence read_prime_search(const TableRow &row, const FindSequence &find) {
    if (!row.status.empty() && row.status != "unproven") throw runtime_error("the status of a search is unproven or empty");
    const vector<Part> parts = read_parts(row.formula);
    auto search = make_shared<Search>();
    search->unproven = row.status == "unproven";
    read_source(parts[0], find, *search);
    bool only_residues = true;  // then more primes are practical
    optional<ll> last;
    for (size_t i = 1; i < parts.size(); i++) {
        if (parts[i].name == "give") search->formula = parts[i].text;
        else if (parts[i].name == "last") last = parts[i].numbers(1, 1)[0];
        else {
            if (last || !search->formula.empty()) throw runtime_error("a condition comes after give or last");
            search->conditions.push_back(read_condition(parts[i], search->unproven));
            only_residues &= parts[i].name == "mod" || parts[i].name == "symbol";
        }
    }
    if (search->all_primes && only_residues) search->largest = 10000000;
    const ll offset = row.offset;
    const function<FormulaValue(Limits &)> give = search->formula.empty() ? nullptr : formula_in_p(search->formula);

    NativeSequence sequence;
    sequence.offset = offset;
    sequence.largest = last.value_or(offset - 1 + search->largest);
    if (*sequence.largest < offset) throw runtime_error("the largest n is too small");
    sequence.proven = !search->unproven;
    sequence.sources = search->sources;
    sequence.list = [=](ll n, Limits &limits) { return run(*search, give, n - offset + 1, true, limits); };
    if (search->all_primes && search->conditions.empty()) {  // a function of the n-th prime
        if (!last) sequence.largest = 100000000000;
        sequence.list_up_to = 1000000;
        sequence.compute = [=](const Num &n, Limits &limits) {
            const Num k = n - offset + 1, p = nth_prime(k, limits);
            return give ? term_from(give(limits), p, k.small()) : p;
        };
        sequence.method = "Finds the n-th prime p by counting primes" + (give ? ", and then " + search->formula : "") + ".";
        return sequence;
    }
    sequence.compute = [=](const Num &n, Limits &limits) { return run(*search, give, n.small() - offset + 1, false, limits).back(); };
    sequence.slow_alone = true;
    sequence.method = method_text(parts, *search);
    if (search->unproven)
        sequence.method += " Those above 3.3 * 10^24 pass the Baillie-PSW test, which isn't a proof that they are prime.";
    return sequence;
}
