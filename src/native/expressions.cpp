// Reads formulas. See expressions.hpp.

#include "native/expressions.hpp"

#include <algorithm>

class Reader {
public:
    Reader(const string &text, const vector<FunctionName> &functions, bool series)
        : text(text), functions(functions), series(series) {}

    Node read_all() {
        Node node = value();
        if (at < text.size()) fail();
        return node;
    }

private:
    const string &text;
    const vector<FunctionName> &functions;
    const bool series;
    size_t at = 0;
    bool in_primes = false;  // is it inside sumprimes or the like, where p, e and r are numbers?

    [[noreturn]] void fail() { throw runtime_error("cannot read the formula " + text); }
    bool accept(const string &word) {
        if (text.compare(at, word.size(), word) != 0) return false;
        at += word.size();
        return true;
    }
    void expect(const string &word) {
        if (!accept(word)) fail();
    }
    static Node combine(char kind, vector<Node> parts) {
        bool has_x = false;
        for (const Node &part : parts) has_x |= part.has_x;
        return {kind, 0, std::move(parts), has_x};
    }

    // operators of the same rank, from left to right
    Node chain(const string &operators, Node (Reader::*operand)()) {
        Node left = (this->*operand)();
        while (at < text.size() && operators.find(text[at]) != string::npos) {
            char kind = text[at++];
            Node right = (this->*operand)();
            left = combine(kind, {left, right});
        }
        return left;
    }
    // In a formula in n, also a condition such as n<=5, which is 1 or 0
    Node value() {
        Node left = sum();
        if (series) return left;
        const auto opposite = [](Node node) { return combine('N', {std::move(node)}); };
        if (accept("<>")) return opposite(combine('=', {left, sum()}));
        if (accept("<=")) return opposite(combine('<', {sum(), left}));
        if (accept(">=")) return opposite(combine('<', {left, sum()}));
        if (accept("<")) return combine('<', {left, sum()});
        if (accept(">")) return combine('<', {sum(), left});
        if (accept("=")) return combine('=', {left, sum()});
        return left;
    }
    Node sum() { return chain("+-", &Reader::product); }
    Node product() { return chain("*/%", &Reader::sign); }
    Node sign() {
        if (accept("-")) return combine('~', {sign()});
        return power();
    }
    Node power() {  // 2^3^n is 2^(3^n)
        Node base = single();
        while (accept("!")) base = combine('!', {base});
        if (accept("^")) return combine('^', {base, sign()});
        return base;
    }
    string digits() {
        size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        return text.substr(start, at - start);
    }
    Node sequence_or_unknown() {  // after an A
        const string number = digits();
        if (!number.empty() && number.size() != 6) fail();
        if (!accept("(")) return {number.empty() ? 'Y' : 'A', Num(number), {}, true};
        Node inside = sum();
        if (!series && accept(",")) {
            Node column = sum();
            expect(")");
            return {',', Num(number), {inside, column}};
        }
        expect(")");
        if (number.empty()) return {'@', 0, {inside}, true};
        if (inside.has_x) fail();
        return {'a', Num(number), {inside}};
    }
    Node single() {
        if (string number = digits(); !number.empty()) return {'0', Num(number), {}};
        if (accept("(")) {
            Node inside = value();
            expect(")");
            return inside;
        }
        for (const FunctionName &function : functions) {
            if (!accept(function.opening)) continue;
            vector<Node> arguments{value()};
            for (char separator : function.separators) {
                expect(string(1, separator));
                arguments.push_back(value());
            }
            expect(")");
            Node node = combine(function.kind, std::move(arguments));
            node.has_x |= function.of_x;
            return node;
        }
        if (series && accept("x")) return {'x', 0, {}, true};
        if (!series && accept("sumdiv(")) return over_divisors('|');
        if (!series && accept("proddiv(")) return over_divisors(':');
        if (!series && accept("sumprimes(")) return over_primes('4');
        if (!series && accept("prodprimes(")) return over_primes('5');
        if (!series && accept("maxprimes(")) return over_primes('6');
        if (!series && accept("minprimes(")) return over_primes('7');
        if (!series && accept("gcdprimes(")) return over_primes('8');
        if (!series && accept("lcmprimes(")) return over_primes('9');
        if (!series && accept("gcddiv(")) return over_divisors('(');
        if (!series && accept("lcmdiv(")) return over_divisors(')');
        if (!series && accept("maxdiv(")) return over_divisors('>');
        if (!series && accept("mindiv(")) return over_divisors('?');
        if (!series && accept("sumtotient(")) return over_divisors('_');
        if (!series && accept("maxtotient(")) return over_divisors('"');
        if (!series && accept("mintotient(")) return over_divisors('\'');
        if (!series && accept("factorizations(")) return over_divisors(ANY_FACTORS);
        if (!series && accept("strictfactorizations(")) return over_divisors(STRICT_FACTORS);
        if (!series && accept("orderedfactorizations(")) return over_divisors(ORDERED_FACTORS);
        if (!series && accept("fittingfactorizations(")) return fitting_factorizations();
        if (!series && accept("divisorsets(")) return divisor_sets();
        if (!series && accept("divisorsums(")) return over_divisors(DIVISOR_SUMS);
        if (!series && accept("sumdigits(")) return over_digits(';');
        if (!series && accept("proddigits(")) return over_digits('.');
        if (!series && accept("least(")) return search('W');
        if (!series && accept("greatest(")) return search('w');
        if (!series && accept("nth(")) return search('k');
        if (!series && accept("ways(")) return ways();
        if (!series && accept("pi")) return {'P', 0, {}};
        if (!series && accept("maxof(")) return large_operator("$]");
        if (!series && accept("minof(")) return large_operator("$[");
        if (!series && accept("gcdof(")) return large_operator("${");
        if (!series && accept("lcmof(")) return large_operator("$}");
        if (accept("sum(")) return large_operator("&u|");
        if (accept("product(")) return large_operator("$p:");
        if (series && accept("dirichlet(")) return large_operator("X");
        if (accept("A")) {
            Node node = sequence_or_unknown();
            if (!series && node.kind != 'a' && node.kind != ',') fail();  // a formula in n only has terms
            return node;
        }
        if (accept("a(")) {
            Node inside = sum();
            expect(")");
            if (inside.has_x) fail();
            return {series ? 'z' : 'T', 0, {inside}};
        }
        return {'v', index(), {}};
    }
    ll index() {
        const size_t found = at < text.size() ? INDEX_NAMES.find(text[at]) : string::npos;
        if (found == string::npos) fail();
        const ll which = (ll)found;
        const bool about_primes = which >= PRIME_INDEX && which < OTHER_VARIABLE;
        const bool in_formula = (in_primes && about_primes) || string("nkjmi").find(text[at]) != string::npos;
        if (series ? about_primes : !in_formula) fail();
        at++;
        return which;
    }
    ll own_index() {  // for a sum or a search. n, p, e and r aren't free
        const ll which = index();
        if (which == 0 || which >= PRIME_INDEX) fail();
        return which;
    }
    // after "sum(" or "product(": n=1,y or n=1,5,y or d|n,y. These are the three kinds
    Node large_operator(const string &kinds) {
        const ll which = index();
        if (which >= TERM_INDEX || (!series && which == 0)) fail();
        const bool divisors = series && accept("|");
        if (!divisors) expect("=");
        vector<Node> parts{sum()};
        expect(",");
        parts.push_back(sum());
        const bool ends = !divisors && accept(",");
        if (ends) parts.push_back(value());
        if (!series && !ends) fail();
        expect(")");
        for (size_t i = 0; i + 1 < parts.size(); i++)
            if (parts[i].has_x) fail();
        const size_t kind = divisors ? 2 : ends ? 1 : 0;
        if (kind >= kinds.size()) fail();
        Node node = combine(kinds[kind], std::move(parts));
        node.number = which;
        node.has_x |= node.kind == 'X';
        return node;
    }
    // after "sumdiv(", "sumtotient(" and the like: k,n,y is the same as k|n,y in a series. The | of a row is between its formulas.
    Node over_divisors(char kind) {
        const ll which = own_index();
        expect(",");
        vector<Node> parts{sum()};
        expect(",");
        parts.push_back(value());
        expect(")");
        return {kind, which, std::move(parts)};
    }
    // after "divisorsets(": k,n,m,y counts the sets of divisors k of n whose values y add up to m
    Node divisor_sets() {
        const ll which = own_index();
        expect(",");
        vector<Node> parts{sum()};
        for (int i = 0; i < 2; i++) {
            expect(",");
            parts.push_back(value());
        }
        expect(")");
        return {DIVISOR_SETS, which, std::move(parts)};
    }
    // after "fittingfactorizations(": j,k,n,c counts the factorizations of n where c is true for each two factors j <= k
    Node fitting_factorizations() {
        const ll first = own_index();
        expect(",");
        const ll second = own_index();
        if (first == second) fail();
        expect(",");
        vector<Node> parts{sum(), {'0', first, {}}};
        expect(",");
        parts.push_back(value());
        expect(")");
        return {FITTING_FACTORS, second, std::move(parts)};
    }
    // after "sumprimes(" and the like: n,y is y for each prime p that divides n, which has p^e in it and is the r-th one
    Node over_primes(char kind) {
        vector<Node> parts{sum()};
        expect(",");
        const bool before = in_primes;
        in_primes = true;
        parts.push_back(value());
        in_primes = before;
        expect(")");
        return {kind, 0, std::move(parts)};
    }
    // after "sumdigits(" or "proddigits(": k,n,10,y is y for each digit k of n in base 10
    Node over_digits(char kind) {
        const ll which = own_index();
        vector<Node> parts;
        for (int i = 0; i < 3; i++) {
            expect(",");
            parts.push_back(value());
        }
        expect(")");
        return {kind, which, std::move(parts)};
    }
    // after "least(" or "greatest(": k=n,c is the first k from n on, up or down, for which c is true. After "nth(":
    // k=n,m,c is the m-th one
    Node search(char kind) {
        const ll which = own_index();
        expect("=");
        vector<Node> parts{sum()};
        expect(",");
        if (kind == 'k') {
            parts.push_back(sum());
            expect(",");
        }
        parts.push_back(value());
        expect(")");
        return {kind, which, std::move(parts)};
    }
    // after "ways(": x,i<j<=k,y counts for how many i, j and k less than n the value y is x. With i:j, the order is free.
    Node ways() {
        vector<Node> parts{sum()}, indices;
        expect(",");
        vector<Node> relation;
        do {
            const ll which = own_index();
            indices.push_back({'v', which, relation});
            if (accept("<=")) relation = {{'~', 0, {}}};
            else if (accept("<")) relation = {{'<', 0, {}}};
            else if (accept(":")) relation = {};
            else break;
        } while (true);
        expect(",");
        parts.push_back(sum());
        expect(")");
        parts.insert(parts.end(), indices.begin(), indices.end());
        return {'o', 0, std::move(parts)};
    }
};

static bool all_simple(const vector<Node> &parts) {
    return all_of(parts.begin(), parts.end(), [](const Node &part) { return part.is_simple; });
}

static bool is_simple(const Node &node) {
    const vector<Node> &parts = node.parts;
    if (node.kind == '0') return node.number.is_small();
    if (node.kind == 'f' || node.kind == 'U') return all_simple(parts[0].kind == '/' ? parts[0].parts : parts);
    if (node.kind == '^') {  // a small power, or one of 1 or -1
        const Node &base = parts[0].kind == '~' ? parts[0].parts[0] : parts[0];
        const Node &exponent = parts[1];
        return all_simple(parts) && ((exponent.kind == '0' && exponent.number.sign() >= 0 && exponent.number <= Num(3)) ||
                                     (base.kind == '0' && base.number == Num(1)));
    }
    return string("v+-*~%BgMmG<=NKOI").find(node.kind) != string::npos && all_simple(parts);
}

// Sets is_real and is_simple for all nodes of a formula in n
static void mark(Node &node) {
    bool has_real = false;
    for (Node &part : node.parts) mark(part), has_real |= part.is_real;
    const auto is_one_of = [&](const char *kinds) { return string(kinds).find(node.kind) != string::npos; };
    node.is_real = is_one_of("qrelsctSCP") || (has_real && !is_one_of("fRU<=NKOih#yjHWw"));
    node.is_simple = is_simple(node);
}

Node read_expression(const string &text, const vector<FunctionName> &functions, bool series) {
    Node node = Reader(text, functions, series).read_all();
    if (!series) mark(node);
    return node;
}
