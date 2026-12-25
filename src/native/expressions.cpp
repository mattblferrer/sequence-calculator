// Reads formulas. See expressions.hpp.

#include "native/expressions.hpp"

class Reader {
public:
    Reader(const string &text, const vector<FunctionName> &functions, bool series)
        : text(text), functions(functions), series(series) {}

    Node read_all() {
        Node node = sum();
        if (at < text.size()) fail();
        return node;
    }

private:
    const string &text;
    const vector<FunctionName> &functions;
    const bool series;
    size_t at = 0;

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
        expect(")");
        if (number.empty()) return {'@', 0, {inside}, true};
        if (inside.has_x) fail();
        return {'a', Num(number), {inside}};
    }
    Node single() {
        if (string number = digits(); !number.empty()) return {'0', Num(number), {}};
        if (accept("(")) {
            Node inside = sum();
            expect(")");
            return inside;
        }
        for (const FunctionName &function : functions) {
            if (!accept(function.opening)) continue;
            vector<Node> arguments{sum()};
            for (char separator : function.separators) {
                expect(string(1, separator));
                arguments.push_back(sum());
            }
            expect(")");
            Node node = combine(function.kind, std::move(arguments));
            node.has_x |= function.of_x;
            return node;
        }
        if (series && accept("x")) return {'x', 0, {}, true};
        if (accept("k")) return {'k', 0, {}};
        if (!series && accept("j")) return {'j', 0, {}};
        if (!series && accept("pi")) return {'P', 0, {}};
        if (accept("A")) {
            Node node = sequence_or_unknown();
            if (!series && node.kind != 'a') fail();  // a formula in n only has terms
            return node;
        }
        expect("n");
        return {'n', 0, {}};
    }
};

Node read_expression(const string &text, const vector<FunctionName> &functions, bool series) {
    return Reader(text, functions, series).read_all();
}
