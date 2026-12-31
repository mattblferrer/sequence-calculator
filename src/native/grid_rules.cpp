// Reads the rules for arrays, see grids.cpp for their format.

#include <map>
#include <set>
#include <sstream>

#include "native/grid_rules.hpp"

namespace {

[[noreturn]] void refuse(const string &message) { throw runtime_error(message); }

const map<string, vector<CellOffset>> DIRECTIONS{
    {"n", {{-1, 0}}},          {"s", {{1, 0}}},           {"w", {{0, -1}}},          {"e", {{0, 1}}},
    {"nw", {{-1, -1}}},        {"ne", {{-1, 1}}},         {"sw", {{1, -1}}},         {"se", {{1, 1}}},
    {"h", {{0, -1}, {0, 1}}},  {"v", {{-1, 0}, {1, 0}}},  {"d", {{-1, -1}, {1, 1}}}, {"a", {{-1, 1}, {1, -1}}},
    {"king", {{-1, -1}, {-1, 0}, {-1, 1}, {0, -1}, {0, 1}, {1, -1}, {1, 0}, {1, 1}}},
    {"knight", {{-2, -1}, {-2, 1}, {-1, -2}, {-1, 2}, {1, -2}, {1, 2}, {2, -1}, {2, 1}}},
};

// ---- conditions ----

// What an expression can use: the values of the cells, and the neighbor y inside of count() and sum()
struct Place {
    const GridCondition::Content &content;
    ll y;
};
using Expression = function<ll(const Place &)>;

// Reads an expression such as "x=0 | count(h+v:y=1) in 1,3" from left to right. From the weakest to the strongest:
// |, then &, then !, then = != < <= > >= in, then + -, then * / %, then a sign.
class ConditionReader {
public:
    // The least value is what the first allowed one stands for.
    ConditionReader(const string &text, ll least): text(text), least(least) {}

    GridCondition around_each() {
        condition.cells = {{0, 0}};
        const Expression expression = whole();
        return finish(expression);
    }

    GridCondition of_block(int rows, int columns) {
        condition.block = true;
        for (int r = 0; r < rows; r++)
            for (int c = 0; c < columns; c++) condition.cells.push_back({r, c});
        return finish(whole());
    }

private:
    const string text;
    const ll least;
    size_t at = 0;
    bool in_set = false;  // are we inside count() or sum(), where there is a y?
    GridCondition condition;
    vector<vector<CellOffset>> sets;  // those of count() and sum(), in their order
    // where the cells of each set are in the condition. Known at the end, so the expressions share it
    shared_ptr<vector<vector<size_t>>> members = make_shared<vector<vector<size_t>>>();

    [[noreturn]] void fail() const { refuse("can't read the condition " + text + " from " + (at < text.size() ? text.substr(at) : "its end") + " on"); }

    bool take(const string &token) {
        while (at < text.size() && text[at] == ' ') at++;
        if (text.compare(at, token.size(), token) != 0) return false;
        at += token.size();
        return true;
    }
    void need(const string &token) {
        if (!take(token)) fail();
    }

    string word() {
        take("");
        const size_t start = at;
        while (at < text.size() && islower((unsigned char)text[at])) at++;
        return text.substr(start, at - start);
    }

    Expression whole() {
        const Expression result = either();
        take("");
        if (at != text.size()) fail();
        return result;
    }

    Expression either() {
        Expression left = both();
        while (take("|")) left = [left, right = both()](const Place &p) -> ll { return left(p) || right(p); };
        return left;
    }

    Expression both() {
        Expression left = negated();
        while (take("&")) left = [left, right = negated()](const Place &p) -> ll { return left(p) && right(p); };
        return left;
    }

    Expression negated() {
        if (take("!")) return [inner = negated()](const Place &p) -> ll { return !inner(p); };
        return comparison();
    }

    Expression comparison() {
        const Expression left = sum();
        if (take("in ")) {
            vector<ll> list;
            do list.push_back(number());
            while (take(","));
            return [left, list](const Place &p) -> ll { return count(list.begin(), list.end(), left(p)) > 0; };
        }
        if (take("!=")) return [left, right = sum()](const Place &p) -> ll { return left(p) != right(p); };
        if (take("<=")) return [left, right = sum()](const Place &p) -> ll { return left(p) <= right(p); };
        if (take(">=")) return [left, right = sum()](const Place &p) -> ll { return left(p) >= right(p); };
        if (take("=")) return [left, right = sum()](const Place &p) -> ll { return left(p) == right(p); };
        if (take("<")) return [left, right = sum()](const Place &p) -> ll { return left(p) < right(p); };
        if (take(">")) return [left, right = sum()](const Place &p) -> ll { return left(p) > right(p); };
        return left;
    }

    Expression sum() {
        Expression left = product();
        while (true) {
            if (take("+")) left = [left, right = product()](const Place &p) { return left(p) + right(p); };
            else if (take("-")) left = [left, right = product()](const Place &p) { return left(p) - right(p); };
            else return left;
        }
    }

    Expression product() {
        Expression left = factor();
        while (true) {
            if (take("*")) left = [left, right = factor()](const Place &p) { return left(p) * right(p); };
            else if (take("/") || take("%")) {  // rounded down, and a remainder from 0 on
                const bool remainder = text[at - 1] == '%';
                const ll divisor = number();
                if (divisor < 1) fail();
                left = [left, divisor, remainder](const Place &p) {
                    const ll value = left(p), rest = (value % divisor + divisor) % divisor;
                    return remainder ? rest : (value - rest) / divisor;
                };
            }
            else return left;
        }
    }

    ll number() {
        take("");
        const bool negative = take("-");
        const size_t start = at;
        while (at < text.size() && isdigit((unsigned char)text[at])) at++;
        if (at == start || at > start + 6) fail();
        const ll value = stoll(text.substr(start, at - start));
        return negative ? -value : value;
    }

    Expression factor() {
        if (take("-")) return [inner = factor()](const Place &p) { return -inner(p); };
        if (take("(")) {
            const Expression inner = either();
            need(")");
            return inner;
        }
        if (at < text.size() && isdigit((unsigned char)text[at])) return [value = number()](const Place &) { return value; };
        const string name = word();
        if (name == "x" && !condition.block) return cell(0);
        if (name == "y" && in_set) return [](const Place &p) { return p.y; };
        if (name == "abs") {
            need("(");
            const Expression inner = either();
            need(")");
            return [inner](const Place &p) { return abs(inner(p)); };
        }
        if (name == "pick") return pick();
        if ((name == "count" || name == "sum") && !condition.block && !in_set) return over_set(name == "count");
        if (condition.block && name.size() == 1 && (size_t)(name[0] - 'a') < condition.cells.size()) return cell((size_t)(name[0] - 'a'));
        fail();
    }

    // Before finish(), the element itself is the only cell of "each", but it can get another index. So it is a set, too.
    Expression cell(size_t index) {
        sets.push_back({condition.cells[index]});
        return [members = members, set = sets.size() - 1, least = least](const Place &p) {
            return least + p.content[(*members)[set][0]];
        };
    }

    Expression pick() {  // pick(x,2,0,1): 2 if x is 0, 0 if it is 1, or 1 if it is 2
        need("(");
        const Expression index = either();
        vector<ll> list;
        while (take(",")) list.push_back(number());
        need(")");
        return [index, list, text = text](const Place &p) {
            const ll i = index(p);
            if (i < 0 || i >= (ll)list.size()) throw EvalError(Failure::Internal, "pick() needs more numbers: " + text);
            return list[(size_t)i];
        };
    }

    // count(h+v) is how many of these neighbors there are, count(h+v:y=x) for how many of them y = x, and sum(h+v:y) the sum
    Expression over_set(bool counts) {
        need("(");
        set<CellOffset> cells;
        do {
            const auto found = DIRECTIONS.find(word());
            if (found == DIRECTIONS.end()) fail();
            cells.insert(found->second.begin(), found->second.end());
        } while (take("+"));
        sets.push_back({cells.begin(), cells.end()});
        const size_t set = sets.size() - 1;
        Expression inner = [](const Place &) { return 1; };
        if (take(":")) {
            in_set = true;
            inner = either();
            in_set = false;
        }
        else if (!counts) fail();
        need(")");
        return [members = members, set, inner, counts, least = least](const Place &p) {
            ll total = 0;
            for (const size_t i : (*members)[set])
                if (p.content[i] >= 0) {
                    const ll value = inner({p.content, least + p.content[i]});
                    total += counts ? value != 0 : value;
                }
            return total;
        };
    }

    GridCondition finish(const Expression &expression) {
        set<CellOffset> all(condition.cells.begin(), condition.cells.end());
        for (const auto &cells : sets) all.insert(cells.begin(), cells.end());
        condition.cells.assign(all.begin(), all.end());
        // Cells that are in the same sets can be exchanged.
        vector<vector<size_t>> sets_of_cell(condition.cells.size());
        members->clear();
        for (size_t s = 0; s < sets.size(); s++) {
            members->emplace_back();
            for (size_t i = 0; i < condition.cells.size(); i++)
                if (count(sets[s].begin(), sets[s].end(), condition.cells[i])) {
                    members->back().push_back(i);
                    sets_of_cell[i].push_back(s);
                }
        }
        map<vector<size_t>, int> groups;
        for (size_t i = 0; i < condition.cells.size(); i++) {
            vector<size_t> key = sets_of_cell[i];
            if (condition.cells[i] == CellOffset{0, 0} || condition.block) key.push_back(sets.size() + i);  // alone
            condition.group.push_back(groups.insert({key, (int)groups.size()}).first->second);
        }
        condition.holds = [expression](const GridCondition::Content &content) { return expression({content, 0}) != 0; };
        return condition;
    }
};

// ---- the rest of a rule ----

// Reads a sum such as 2n+1 or 3k
GridSize read_size(const string &text) {
    GridSize size;
    size_t i = 0;
    while (i < text.size()) {
        ll factor = 1;
        if (text[i] == '+' || text[i] == '-') factor = text[i++] == '-' ? -1 : 1;
        else if (i > 0) refuse("no + or - in " + text);
        const size_t digits = i;
        while (i < text.size() && isdigit((unsigned char)text[i])) i++;
        if (i > digits + 4) refuse("too large: " + text);
        if (i > digits) factor *= stoll(text.substr(digits, i - digits));
        if (i < text.size() && (text[i] == 'n' || text[i] == 'k')) (text[i++] == 'n' ? size.per_n : size.per_k) += factor;
        else if (i > digits) size.constant += factor;
        else refuse("can't read " + text);
    }
    if (text.empty()) refuse("a number is missing");
    return size;
}

pair<string, string> split_at(const string &text, const string &separator) {
    const size_t at = text.find(separator);
    if (at == string::npos) refuse("no " + separator + " in " + text);
    return {text.substr(0, at), text.substr(at + separator.size())};
}

ll read_fixed(const string &text) {
    const GridSize size = read_size(text);
    if (!size.fixed()) refuse("this has to be a number: " + text);
    return size.constant;
}

}  // namespace

bool GridCondition::accepts(const Content &content) const {
    if (block) {
        if (count(content.begin(), content.end(), -1)) return true;
    }
    else if (content[(size_t)(find(cells.begin(), cells.end(), CellOffset{0, 0}) - cells.begin())] < 0) return true;
    return holds(content);
}

GridCondition GridCondition::transposed() const {
    vector<pair<CellOffset, size_t>> order;
    for (size_t i = 0; i < cells.size(); i++) order.push_back({{cells[i].column, cells[i].row}, i});
    sort(order.begin(), order.end());
    GridCondition result;
    result.block = block;
    for (const auto &[cell, i] : order) {
        result.cells.push_back(cell);
        result.group.push_back(group[i]);
    }
    result.holds = [order, holds = holds](const Content &content) {
        Content original(content.size());
        for (size_t i = 0; i < order.size(); i++) original[order[i].second] = content[i];
        return holds(original);
    };
    return result;
}

GridRule read_grid_rule(const string &text) {
    GridRule rule;
    ll least = 0;
    bool has_rows = false, has_columns = false;
    istringstream items(text);
    for (string item; getline(items, item, ';');) {
        const auto [key, value] = split_at(item, "=");
        if (key == "rows") rule.rows = read_size(value), has_rows = true;
        else if (key == "columns") rule.columns = read_size(value), has_columns = true;
        else if (key == "values") {
            string range = value;
            if (const size_t order = value.find(" in order"); order != string::npos && order + 9 == value.size()) {
                rule.in_order = true;
                range = value.substr(0, order);
            }
            const auto [low, high] = split_at(range, "..");
            least = read_fixed(low);
            const ll count = read_fixed(high) - least + 1;
            if (count < 1 || count > 100) refuse("a rule can have 1 to 100 values: " + item);
            rule.values = (int)count;
        }
        else if (key == "first") {
            if (value != "least") refuse("the first element can only be the least one: " + item);
            rule.first_is_least = true;
        }
        else if (!rule.values) refuse("the values have to come before " + item);
        else if (key == "each") rule.conditions.push_back(ConditionReader(value, least).around_each());
        else if (key == "block") {
            const auto [size, condition] = split_at(value, ":");
            const auto [rows, columns] = split_at(size, "x");
            const ll height = read_fixed(rows), width = read_fixed(columns);
            if (height < 1 || width < 1 || height * width > 26) refuse("a block has 1 to 26 cells: " + item);
            rule.conditions.push_back(ConditionReader(condition, least).of_block((int)height, (int)width));
        }
        else if (key == "failures") {
            const size_t range = value.find("..");
            rule.most_failures = read_size(range == string::npos ? value : value.substr(range + 2));
            rule.least_failures = read_size(range == string::npos ? value : value.substr(0, range));
        }
        else refuse("unknown part of a rule: " + item);
    }
    if (!has_rows || !has_columns || !rule.values) refuse("a rule needs rows, columns and values");
    if (rule.rows.per_n < 0 || rule.rows.per_k < 0 || rule.columns.per_n < 0 || rule.columns.per_k < 0) refuse("an array can't become smaller");
    if (!rule.table() && rule.rows.fixed() && rule.columns.fixed()) refuse("the array has to grow with n");
    if (rule.table() && (rule.rows.per_k ? rule.columns.per_k || !rule.columns.per_n || rule.rows.per_n : !rule.rows.per_n || rule.columns.per_n))
        refuse("one side of T(n,k) has to grow with n, and the other one with k");
    return rule;
}
