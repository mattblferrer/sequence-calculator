#include "native/column_formulas.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

#include "native/search_parts.hpp"

namespace {

// ---- functions of the prime factors ----

constexpr ll LARGEST_FACTORED = 100000000000000000;  // 10^17, so that the sum of the divisors fits in 64 bits

// "include" is called for each prime power p^e that exactly divides m, with increasing p, and "finish" at the end.
struct FactorFunction {
    int id;
    ll start;
    void (*include)(ll &value, ll m, ll p, int e);
    void (*finish)(ll &value, ll m) = nullptr;
};

const vector<FactorFunction> FACTOR_FUNCTIONS{  // sorted by id
    {5, 1, [](ll &v, ll, ll, int e) { v *= e + 1; }},                                        // the number of divisors
    {10, 1, [](ll &v, ll, ll p, int e) { v *= power(p, e - 1) * (p - 1); }},                 // Euler's phi
    {203, 1, [](ll &v, ll, ll p, int e) { v *= (power(p, e) - 1) / (p - 1) * p + 1; }},      // the sum of the divisors
    {1065, 1, [](ll &v, ll, ll p, int e) { v *= (power(p, e) - 1) / (p - 1) * p + 1; }, [](ll &v, ll m) { v -= m; }},
    {1221, 0, [](ll &v, ll, ll, int) { v++; }},                                              // the number of primes
    {1222, 0, [](ll &v, ll, ll, int e) { v += e; }},                                         // with repeats
    {1414, 0, [](ll &v, ll, ll p, int e) { v += p * e; }},                                   // their sum, with repeats
    {1615, 1, [](ll &v, ll, ll p, int e) { v *= power(p, e - 1) * (p + 1); }},               // Dedekind's psi
    {2322, 1, [](ll &v, ll, ll p, int e) { v = lcm(v, power(p, e - 1) * (p - 1) / (p == 2 && e > 2 ? 2 : 1)); }},
    {3415, 0, [](ll &v, ll m, ll p, int e) { v += m / p * e; }},                             // the arithmetic derivative
    {6530, 1, [](ll &v, ll, ll p, int) { v = p; }},                                          // the largest prime
    {7947, 1, [](ll &v, ll, ll p, int) { v *= p; }},                                         // the product of the primes
    {8472, 0, [](ll &v, ll, ll p, int) { v += p; }},                                         // their sum
    {8683, 1, [](ll &v, ll, ll, int e) { v = e > 1 ? 0 : -v; }},                             // Moebius
    {8966, 1, [](ll &v, ll, ll, int e) { v = e > 1 ? 0 : v; }},                              // is it squarefree?
    {10051, 0, [](ll &v, ll, ll, int e) { v += e; }, [](ll &v, ll) { v = v == 1; }},         // is it prime?
    {20639, 1, [](ll &v, ll, ll p, int) { v = v == 1 ? p : v; }},                            // the smallest prime
    {34444, 1, [](ll &v, ll, ll, int) { v *= 2; }},                                          // unitary divisors
    {34448, 1, [](ll &v, ll, ll p, int e) { v *= power(p, e) + 1; }},                        // their sum
    {47994, 1, [](ll &v, ll, ll p, int e) { v *= power(p, e) - 1; }},                        // the unitary phi
    {51903, 0, [](ll &v, ll, ll, int e) { v = max(v, (ll)e); }},                             // the largest exponent
    {51904, 0, [](ll &v, ll, ll, int e) { v = v ? min(v, (ll)e) : e; }},                     // the smallest exponent
    {51953, 1, [](ll &v, ll, ll p, int e) { v *= power(p, e - 1) * (p - 1); }, [](ll &v, ll m) { v = m - v; }},
};

const FactorFunction *factor_function(ll id) {
    for (const FactorFunction &function : FACTOR_FUNCTIONS)
        if (function.id == id) return &function;
    return nullptr;
}

ll factored(const FactorFunction &function, ll m, Limits &limits) {  // m >= 1
    limits.tick(300);
    ll value = function.start;
    for (auto [p, e] : factorize(m, limits)) function.include(value, m, p, e);
    if (function.finish) function.finish(value, m);
    return value;
}

// ---- functions of the digits, and roots ----

ll digit_total(ll x, ll base) {
    ll sum = 0;
    for (; x; x /= base) sum += x % base;
    return sum;
}

ll reversed_digits(ll x) {  // or -1 if it doesn't fit
    ll result = 0;
    for (; x; x /= 10)
        if (__builtin_mul_overflow(result, 10, &result) || __builtin_add_overflow(result, x % 10, &result)) return -1;
    return result;
}

struct PlainFunction {
    int id;
    ll (*of)(ll x);  // for x >= 0. Below 0, the value is unknown
};

const vector<PlainFunction> PLAIN_FUNCTIONS{
    {120, [](ll x) -> ll { return __builtin_popcountll((ull)x); }},                                  // ones in binary
    {196, [](ll x) { return x < 9000000000000000000 ? isqrt(x) : -1; }},
    {4086, reversed_digits},
    {7953, [](ll x) { return digit_total(x, 10); }},
    {7954, [](ll x) { ll product = x % 10; while (x /= 10) product *= x % 10; return product; }},  // of the digits
    {10052, [](ll x) -> ll { return x < 9000000000000000000 ? isqrt(x) * isqrt(x) == x : -1; }},     // is it a square?
    {55642, [](ll x) -> ll { ll digits = 1; while (x /= 10) digits++; return digits; }},             // how many digits
};

const PlainFunction *plain_function(ll id) {
    for (const PlainFunction &function : PLAIN_FUNCTIONS)
        if (function.id == id) return &function;
    return nullptr;
}

// ---- what a node needs ----

// {a, b} if the node is a k + b
optional<pair<ll, ll>> linear_in_k(const Node &node) {
    constexpr ll MOST = 1000000000;
    optional<pair<ll, ll>> result;
    if (node.kind == '0' && node.number.is_small()) result = {0, node.number.small()};
    else if (node.kind == 'v' && node.number == Num(1)) result = {1, 0};
    else if (node.kind == '+' || node.kind == '-' || node.kind == '*') {
        const auto x = linear_in_k(node.parts[0]), y = linear_in_k(node.parts[1]);
        if (!x || !y) return nullopt;
        if (node.kind == '+') result = {x->first + y->first, x->second + y->second};
        else if (node.kind == '-') result = {x->first - y->first, x->second - y->second};
        else if (x->first == 0) result = {x->second * y->first, x->second * y->second};
        else if (y->first == 0) result = {y->second * x->first, y->second * x->second};
    }
    if (result && (llabs(result->first) > MOST || llabs(result->second) > MOST)) return nullopt;
    return result;
}

bool is_over_primes(const Node &node) { return node.kind >= '4' && node.kind <= '7'; }

// The kinds that are calculated from the columns of all their parts
const string FROM_PARTS = "+-*/%^<=~BgNGMmEVnDKOI13";

// ---- arithmetic ----

bool store(i128 top, i128 bottom, ll &result_top, ll &result_bottom) {  // top / bottom, for a bottom that isn't 0
    if (bottom < 0) top = -top, bottom = -bottom;
    if (bottom != 1) {
        i128 a = top < 0 ? -top : top, b = bottom;
        while (b) a = exchange(b, a % b);
        top /= a, bottom /= a;
    }
    result_top = (ll)top, result_bottom = (ll)bottom;
    return result_top == top && result_bottom == bottom && result_top != LLONG_MIN;
}

ll floor_quotient(ll a, ll b) { return a / b - (a % b < 0); }  // b > 0

int compared(const Column &x, const Column &y, size_t i) {
    const i128 a = (i128)x.top_at(i) * y.bottom_at(i), b = (i128)y.top_at(i) * x.bottom_at(i);
    return a < b ? -1 : a > b;
}

bool whole_result(char kind, ll x, ll y, ll &result) {  // false if there is none in 64 bits
    switch (kind) {
        case '%': return y > 0 && (result = x % y + (x % y < 0 ? y : 0), true);
        case '^':
            if (y < 0 || y > 64) return false;
            result = 1;
            for (ll i = 0; i < y; i++)
                if (__builtin_mul_overflow(result, x, &result)) return false;
            return true;
        case 'G': result = gcd(x, y); return true;
        case 'E': result = x ^ y; return x >= 0 && y >= 0;
        case 'V': result = x | y; return x >= 0 && y >= 0;
        case 'n': result = x & y; return x >= 0 && y >= 0;
        case 'D': return x >= 0 && y >= 2 && (result = digit_total(x, y), true);
        default: return false;
    }
}

}  // namespace

// ---- calculating ----

class ColumnCalculation {
public:
    ColumnCalculation(const ColumnFormula &formula, const vector<ll> &numbers, const vector<ll> &places, ll low, ll high, Limits &limits)
        : formula(formula), numbers(numbers), low(low), high(high), limits(limits), size(numbers.size()) {
        variables[0].top = places, variables[1].top = numbers;
        for (const ColumnFormula::Sieved &group : formula.sieved) sieve(group);
    }

    Column of(const Node &node) {
        limits.tick(1 + 2 * (ll)size);
        const vector<Node> &parts = node.parts;
        switch (node.kind) {
            case '0': return {{node.number.small()}, {}, {}};
            case 'v': return variables[(size_t)node.number.small()];
            case 'a': return term(node);
            case 'f':
            case 'U': return rounded(node);
            case 'i': return of_whole(of(parts[0]), [](ll x, ll &result) { return result = x > 1 && is_prime(x), true; }, 100);
            case '4':
            case '5':
            case '6':
            case '7': return over_primes(node);
            default: break;
        }
        if (parts.size() == 1) return of_one(node.kind, of(parts[0]));
        if (node.kind == 'I') return chosen(of(parts[0]), of(parts[1]), of(parts[2]));
        return of_two(node.kind, of(parts[0]), of(parts[1]));
    }

private:
    struct PrimePower {
        ll i, p;  // it divides a (low + i) + first
        int e;
    };
    struct Factors {  // what one sieve found, for k = low, low + 1, ...
        const ColumnFormula::Sieved *group;
        ll valid;  // the first place where the number is above 0
        vector<pair<int, vector<ll>>> values;  // of each function
        vector<PrimePower> primes;
    };

    void sieve(const ColumnFormula::Sieved &group) {
        const ll count = high - low + (group.last - group.first) / group.a;
        const auto at = [&](ll i) { return (i128)group.a * (low + i) + group.first; };
        if (at(count) > LARGEST_FACTORED) return;
        // Factoring one number takes as long as sieving about 20 of them, or going through 1,000 primes.
        const double primes = sqrt((double)max((i128)100, at(count))) / 5;
        if (20 * (double)size < (double)count + primes / 50) return;
        Factors found{&group, 0, {}, {}};
        if (at(0) < 1) found.valid = min(count, (ll)((group.a - at(0)) / group.a));
        for (int id : group.functions) found.values.push_back({id, vector<ll>((size_t)count, factor_function(id)->start)});
        vector<pair<decltype(FactorFunction::include), ll *>> includes;
        for (auto &[id, values] : found.values) includes.push_back({factor_function(id)->include, values.data()});
        const ll from = found.valid;
        const auto visit = [&](ll i, ll p, int e) {
            const ll m = (ll)at(from + i);
            for (auto [include, values] : includes) include(values[from + i], m, p, e);
            if (group.needs_primes) found.primes.push_back({from + i, p, e});
        };
        if (from < count) factor_progression((ll)at(from), group.a, count - from, visit, limits);
        for (auto &[id, values] : found.values)
            if (const auto finish = factor_function(id)->finish)
                for (ll i = from; i < count; i++) finish(values[(size_t)i], (ll)at(i));
        limits.tick(count * (group.needs_primes ? 40 : 10) + 5 * count * (ll)group.functions.size());
        factors.push_back(std::move(found));
    }

    const Factors *factors_of(ll a, ll b) const {
        for (const Factors &found : factors)
            if (found.group->a == a && positive_rest(found.group->first, a) == positive_rest(b, a)) return &found;
        return nullptr;
    }

    // ---- one part ----

    template <class Function>
    Column of_whole(const Column &x, Function function, ll cost) {
        const size_t count = max(x.top.size(), x.bottom.size());
        Column result{vector<ll>(count), {}, x.unknown};
        limits.tick(cost * (ll)count);
        for (size_t i = 0; i < count; i++)
            if (x.is_known(i) && (x.bottom_at(i) != 1 || !function(x.top_at(i), result.top[i]))) mark(result, i, count);
        return result;
    }

    static void mark(Column &column, size_t i, size_t count) {
        if (column.unknown.size() < count) column.unknown.assign(count, column.unknown.empty() ? 0 : column.unknown[0]);
        column.unknown[i] = 1;
    }

    Column of_one(char kind, Column x) {
        for (size_t i = 0; i < x.top.size(); i++) {
            ll &value = x.top[i];
            if (kind == '~') value = -value;
            else if (kind == 'B') value = abs(value);
            else if (kind == 'g') value = (value > 0) - (value < 0);
            else if (kind == 'N') value = !value;
            else if (kind == '3') value = x.bottom_at(i);
        }
        if (kind != '~' && kind != 'B') x.bottom.clear();  // a numerator is just the top, because it is in lowest terms
        return x;
    }

    Column rounded(const Node &node) {
        const Node &part = node.parts[0];
        const bool up = node.kind == 'U';
        if (part.kind == 'q') {
            Column x = of(part.parts[0]);
            for (size_t i = 0; i < x.top.size(); i++) x.top[i] = floor_quotient(x.top[i], x.bottom_at(i));
            x.bottom.clear();
            return of_whole(x, [](ll value, ll &root) {
                return value >= 0 && value < 9000000000000000000 && (root = isqrt(value), true);
            }, 5);
        }
        Column x;
        if (part.kind == '/') {  // without making a fraction first
            x = of(part.parts[0]);
            const Column y = of(part.parts[1]);
            if (x.bottom.empty() && y.bottom.empty()) {
                const size_t count = max(x.top.size(), y.top.size());
                Column result{vector<ll>(count), {}, {}};
                for (size_t i = 0; i < count; i++) {
                    const ll a = x.top_at(i), b = y.top_at(i);
                    if (!x.is_known(i) || !y.is_known(i) || b <= 0) mark(result, i, count);
                    else result.top[i] = floor_quotient(a, b) + (up && a % b);
                }
                return result;
            }
            x = of_two('/', x, y);
        }
        else x = of(part);
        for (size_t i = 0; i < x.top.size(); i++) {
            const ll a = x.top[i], b = x.bottom_at(i);
            x.top[i] = floor_quotient(a, b) + (up && a % b);
        }
        x.bottom.clear();
        return x;
    }

    // ---- two or three parts ----

    Column of_two(char kind, const Column &x, const Column &y) {
        const size_t count = max({x.top.size(), y.top.size(), x.bottom.size(), y.bottom.size(), x.unknown.size(), y.unknown.size()});
        Column result{vector<ll>(count), {}, {}};
        const bool all_whole = x.bottom.empty() && y.bottom.empty();
        for (size_t i = 0; i < count; i++) {
            const bool known_x = x.is_known(i), known_y = y.is_known(i);
            if (kind == 'K' || kind == 'O') {  // one part can be enough
                const bool enough = kind == 'O';  // what one part has to be
                if ((known_x && (x.top_at(i) != 0) == enough) || (known_x && known_y && (y.top_at(i) != 0) == enough)) result.top[i] = enough;
                else if (known_x && known_y) result.top[i] = !enough;
                else mark(result, i, count);
                continue;
            }
            if (!known_x || !known_y) {
                mark(result, i, count);
                continue;
            }
            const ll a = x.top_at(i), b = y.top_at(i);
            ll &value = result.top[i];
            bool fine = true;
            if (kind == '<') value = compared(x, y, i) < 0;
            else if (kind == '=') value = compared(x, y, i) == 0;
            else if (kind == 'M' || kind == 'm') {
                const Column &other = (compared(x, y, i) < 0) == (kind == 'M') ? y : x;
                value = other.top_at(i);
                if (!all_whole) set_bottom(result, i, count, other.bottom_at(i));
            }
            else if (all_whole && kind == '+') fine = !__builtin_add_overflow(a, b, &value) && value != LLONG_MIN;
            else if (all_whole && kind == '-') fine = !__builtin_sub_overflow(a, b, &value) && value != LLONG_MIN;
            else if (all_whole && kind == '*') fine = !__builtin_mul_overflow(a, b, &value) && value != LLONG_MIN;
            else if (kind == '/' && all_whole && b && a % b == 0) value = a / b;
            else if (kind == '+' || kind == '-' || kind == '*' || kind == '/') fine = with_fractions(kind, x, y, i, count, result);
            else fine = x.bottom_at(i) == 1 && y.bottom_at(i) == 1 && whole_result(kind, a, b, value) && value != LLONG_MIN;
            if (!fine) mark(result, i, count);
        }
        return result;
    }

    static void set_bottom(Column &column, size_t i, size_t count, ll bottom) {
        if (bottom != 1 && column.bottom.empty()) column.bottom.assign(count, 1);
        if (!column.bottom.empty()) column.bottom[i] = bottom;
    }

    static bool with_fractions(char kind, const Column &x, const Column &y, size_t i, size_t count, Column &result) {
        const i128 a = x.top_at(i), b = x.bottom_at(i), c = y.top_at(i), d = y.bottom_at(i);
        ll bottom = 1;
        bool fine;
        if (kind == '+' || kind == '-') {
            i128 left = a * d, right = kind == '+' ? c * b : -c * b, sum;
            fine = !__builtin_add_overflow(left, right, &sum) && store(sum, b * d, result.top[i], bottom);
        }
        else if (kind == '*') fine = store(a * c, b * d, result.top[i], bottom);
        else fine = c != 0 && store(a * d, b * c, result.top[i], bottom);
        set_bottom(result, i, count, fine ? bottom : 1);
        return fine;
    }

    Column chosen(const Column &condition, const Column &yes, const Column &no) {
        const size_t count = max(size, size_t{1});
        Column result{vector<ll>(count), {}, {}};
        for (size_t i = 0; i < count; i++) {
            const Column &part = condition.top_at(i) ? yes : no;
            if (!condition.is_known(i) || !part.is_known(i)) mark(result, i, count);
            else {
                result.top[i] = part.top_at(i);
                set_bottom(result, i, count, part.bottom_at(i));
            }
        }
        return result;
    }

    // ---- factors ----

    Column term(const Node &node) {
        const ll id = node.number.small();
        if (const PlainFunction *plain = plain_function(id))
            return of_whole(of(node.parts[0]), [plain](ll x, ll &result) { return x >= 0 && (result = plain->of(x)) >= 0; }, 15);
        const FactorFunction &function = *factor_function(id);
        if (const auto linear = in_primes ? nullopt : linear_in_k(node.parts[0]); linear && linear->first > 0)
            if (const Factors *found = factors_of(linear->first, linear->second)) {
                const ll shift = (linear->second - found->group->first) / linear->first - low;
                for (const auto &[other, values] : found->values)
                    if (other == id) {
                        Column result{vector<ll>(size), {}, {}};
                        for (size_t i = 0; i < size; i++) {
                            const ll place = numbers[i] + shift;
                            result.top[i] = values[(size_t)place];
                            if (place < found->valid) mark(result, i, size);
                        }
                        return result;
                    }
            }
        return of_whole(of(node.parts[0]), [&](ll x, ll &result) {
            return x >= 1 && x <= LARGEST_FACTORED && (result = factored(function, x, limits), true);
        }, 0);
    }

    // The value of parts[1] for each prime power in the numbers, in one column, and then what they give together
    Column over_primes(const Node &node) {
        const auto linear = linear_in_k(node.parts[0]);
        const Factors *found = linear && linear->first > 0 ? factors_of(linear->first, linear->second) : nullptr;
        vector<ll> of_number, p, e, r;  // which number, and the prime power
        vector<char> unknown;
        const auto add = [&](size_t i, ll prime, int exponent, ll rank) {
            of_number.push_back((ll)i), p.push_back(prime), e.push_back(exponent), r.push_back(rank);
        };
        const auto mark_unknown = [&](size_t i) { unknown.resize(size), unknown[i] = 1; };
        if (found) {
            const ll shift = (linear->second - found->group->first) / linear->first;
            vector<ll> at((size_t)(high - low), -1), rank(size);
            for (size_t i = 0; i < size; i++) {
                at[(size_t)(numbers[i] - low)] = (ll)i;
                if (numbers[i] - low + shift < found->valid) mark_unknown(i);
            }
            for (const PrimePower &power : found->primes)
                if (power.i >= shift && power.i - shift < high - low)
                    if (const ll i = at[(size_t)(power.i - shift)]; i >= 0) add((size_t)i, power.p, power.e, ++rank[(size_t)i]);
        }
        else {
            const Column x = of(node.parts[0]);
            for (size_t i = 0; i < size; i++) {
                if (!x.is_known(i) || x.bottom_at(i) != 1 || x.top_at(i) < 1 || x.top_at(i) > LARGEST_FACTORED) mark_unknown(i);
                else {
                    limits.tick(300);
                    ll rank = 0;
                    for (auto [prime, exponent] : factorize(x.top_at(i), limits)) add(i, prime, exponent, ++rank);
                }
            }
        }
        const Column values = for_primes(node.parts[1], of_number, p, e, r);
        return together(node.kind, values, of_number, unknown);
    }

    // The column of a node where p, e and r are these
    Column for_primes(const Node &node, const vector<ll> &of_number, vector<ll> &p, vector<ll> &e, vector<ll> &r) {
        if (p.empty()) return {{0}, {}, {}};
        const auto saved = variables;
        const size_t saved_size = size;
        for (size_t place : {0, 1}) {
            vector<ll> &top = variables[place].top;
            const vector<ll> all = std::move(top);
            top.resize(p.size());
            for (size_t j = 0; j < p.size(); j++) top[j] = all[(size_t)of_number[j]];
        }
        variables[PRIME_INDEX].top = std::move(p);
        variables[PRIME_INDEX + 1].top = std::move(e);
        variables[PRIME_INDEX + 2].top = std::move(r);
        size = of_number.size(), in_primes = true;
        const Column result = of(node);
        variables = saved, size = saved_size, in_primes = false;
        return result;
    }

    // a sum ('4'), a product, the largest or the smallest of the values of each number
    Column together(char kind, const Column &values, const vector<ll> &of_number, const vector<char> &unknown) {
        Column result{vector<ll>(size, kind == '5' ? 1 : 0), {}, unknown};
        vector<char> has_one(size);
        limits.tick(3 * (ll)of_number.size());
        for (size_t j = 0; j < of_number.size(); j++) {
            const size_t i = (size_t)of_number[j];
            ll &total = result.top[i];
            const ll value = values.top_at(j);
            bool fine = values.is_known(j);
            if (values.bottom_at(j) != 1) {  // rare, such as in sumprimes(k,1/p)
                Column one{{value}, {values.bottom_at(j)}, {}}, before{{total}, {result.bottom_at(i)}, {}};
                if (kind == '4' || kind == '5') {
                    Column next{{0}, {}, {}};
                    fine &= with_fractions(kind == '4' ? '+' : '*', before, one, 0, 1, next);
                    total = next.top[0];
                    set_bottom(result, i, size, next.bottom_at(0));
                }
                else fine = false;
            }
            else if (result.bottom_at(i) != 1) fine = false;
            else if (kind == '4') fine &= !__builtin_add_overflow(total, value, &total);
            else if (kind == '5') fine &= !__builtin_mul_overflow(total, value, &total);
            else if (!has_one[i] || (value > total) == (kind == '6')) total = value;
            has_one[i] = 1;
            if (!fine) mark(result, i, size);
        }
        return result;
    }

    const ColumnFormula &formula;
    const vector<ll> &numbers;
    ll low, high;
    Limits &limits;
    size_t size;
    array<Column, 10> variables;
    vector<Factors> factors;
    bool in_primes = false;  // is it inside of a sum over primes?
};

// ---- reading ----

void ColumnFormula::add_sieved(ll a, ll b, int function) {
    for (Sieved &group : sieved) {
        if (group.a != a || (group.first - b) % a) continue;
        // one sieve for all of them, as long as they are close to each other
        if (max(group.last, b) - min(group.first, b) > 1000 * a) return;
        group.first = min(group.first, b), group.last = max(group.last, b);
        if (function && find(group.functions.begin(), group.functions.end(), function) == group.functions.end()) group.functions.push_back(function);
        if (!function) group.needs_primes = true;
        return;
    }
    sieved.push_back({a, b, b, function ? vector<int>{function} : vector<int>{}, function == 0});
}

// Is everything in it known here? It also finds out what to sieve.
bool ColumnFormula::prepare(Node &node, bool over_primes) {
    if (node.kind == '0') return node.number.is_small() && node.number != Num(LLONG_MIN);
    if (node.kind == 'v') return node.number <= Num(1) || (over_primes && node.number >= Num(PRIME_INDEX));
    if (node.kind == 'i') {
        // a sieve is faster if it is about all numbers in the stretch. For 0 and below, A010051 is unknown
        if (linear_in_k(node.parts[0]) && !over_primes) node.kind = 'a', node.number = 10051;
        return prepare(node.parts[0], over_primes) && (node.kind == 'i' || prepare(node, over_primes));
    }
    if (is_over_primes(node)) {
        if (over_primes) return false;
        if (const auto linear = linear_in_k(node.parts[0]); linear && linear->first > 0) add_sieved(linear->first, linear->second, 0);
        return prepare(node.parts[0], false) && prepare(node.parts[1], true);
    }
    if (node.kind == 'a') {
        const ll id = node.number.small();
        if (!plain_function(id) && !factor_function(id)) return false;
        if (const auto linear = linear_in_k(node.parts[0]); linear && linear->first > 0 && !over_primes && factor_function(id))
            add_sieved(linear->first, linear->second, (int)id);
        return prepare(node.parts[0], over_primes);
    }
    if (node.kind == 'f' || node.kind == 'U') {
        Node &part = node.parts[0];
        return prepare(part.kind == 'q' && node.kind == 'f' ? part.parts[0] : part, over_primes);
    }
    if (FROM_PARTS.find(node.kind) == string::npos) return false;
    for (Node &part : node.parts)
        if (!prepare(part, over_primes)) return false;
    return true;
}

optional<ColumnFormula> ColumnFormula::read(const string &text) {
    ColumnFormula result;
    Node node = read_expression(text, FORMULA_FUNCTIONS);
    if (!result.prepare(node, false)) return nullopt;
    result.formula = make_shared<const Node>(std::move(node));
    return result;
}

Column ColumnFormula::at(const vector<ll> &numbers, const vector<ll> &places, ll low, ll high, Limits &limits) const {
    return ColumnCalculation(*this, numbers, places, low, high, limits).of(*formula);
}
