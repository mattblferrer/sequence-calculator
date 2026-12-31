// Arrays of numbers where a condition holds around each element, or for each block of cells. One engine reads a rule such as
//
//     rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2      no element is equal to 2 or more neighbors
//     rows=n;columns=n;values=0..1;first=least;each=count(king:y=x) in 0,1,3
//     rows=n;columns=k;values=0..4;each=count(h+v:y=pick(x,2,0,1,3,4))=x      T(n,k), read by antidiagonals
//     rows=n+1;columns=4;values=0..3;block=2x2:a+d!=b+c
//     rows=n;columns=5;values=0..2 in order;each=count(h+v:y=x)<2;failures=1
//
// The same rules can be rows of web/data/tables, with the kind "grid": see read_grid. What each part means:
//
//     rows=, columns=   the size. If one of them has a k, it is T(n,k), in the order T(1,1), T(1,2), T(2,1), T(1,3), ...
//     values=           the least and the largest value. "0..2 in order" only counts the arrays where new values come in
//                       order, row by row, so one of all those that only differ in the names of the values
//     first=least       the upper left element has the least value
//     each=             what has to hold for each element x. count(h+v:y=x) is the number of its neighbors y in these
//                       directions for which y = x, count(h+v) the number of all of them, and sum(h+v:y) a sum. The directions
//                       are h, v, d and a (horizontal, vertical, diagonal and antidiagonal, two each), n, e, s, w, nw, ne,
//                       sw, se, king and knight. pick(x,2,0,1) is 2, 0 or 1 if x is 0, 1 or 2
//     block=2x2:        what has to hold for each block of this size, where the cells are a, b, c, ... row by row. So
//                       block=1x3:!(a=0&b=0&c=1) avoids 0 0 1 horizontally
//     failures=         how many of all these conditions don't hold: 1, or 0..2 for at most 2. Without it, all have to
//
// each= and block= can come several times. An expression can use + - * / % (rounded down, by a fixed number), = != < <= > >=,
// x in 1,3 for a list, and ! & | for not, and, or.
//
// How it calculates: it fills in one cell after the other, along the shorter side, and counts the ways for each state (a
// transfer matrix). For each condition that isn't settled yet, the state has what the cells so far mean for it, as a node of
// an automaton. Nodes from which the same can follow are one, so the state only has what matters, and a way ends as soon as a
// condition can't hold anymore. The moves are listed once. Numbers that fit into 64 bits are exact. If they could be larger,
// this is done modulo many primes.

#include <cmath>
#include <map>

#include "native/grid_rules.hpp"
#include "native/modular_series.hpp"

namespace {

// ---- one condition ----

constexpr int DONE = 0, FAILED = 1;  // the nodes where the rest of the array doesn't matter anymore

// What can still follow for one condition at one place. It sees some of the next cells, and the ends of rows, where the array
// can end.
struct Node {
    vector<int> next;           // for each value of the cell, or only one if it comes after the end of a row
    bool fails_at_end = false;  // if the array ends here
};

// The automaton for all conditions of a rule, where equal nodes are one
class Nodes {
public:
    static constexpr int END_OF_ROW = -1;
    // What a condition sees one after the other: the index of a cell in the condition, or END_OF_ROW
    using Events = vector<int>;

    // in_order: only one of the arrays that differ in the names of the values counts, so the names can't matter
    Nodes(int values, bool in_order): values(values), in_order(in_order), nodes(2) {}
    const Node &operator[](int node) const { return nodes[(size_t)node]; }

    // The node before the first event of the condition, if it hasn't seen any cell
    int start(const GridCondition &condition, const Events &events) {
        const auto [found, added] = starts.insert({{&condition, events}, 0});
        if (added) {
            known.clear();
            found->second = node(condition, events, 0, GridCondition::Content(condition.cells.size(), -1));
        }
        return found->second;
    }

private:
    static constexpr size_t MOST = 65000;  // so that they fit into 16 bits
    const int values;
    const bool in_order;
    vector<Node> nodes;
    map<pair<const GridCondition *, Events>, int> starts;
    map<pair<bool, vector<int>>, int> same;                // to find equal nodes
    map<pair<size_t, GridCondition::Content>, int> known;  // for the current condition

    int node(const GridCondition &condition, const Events &events, size_t event, const GridCondition::Content &content) {
        if (event == events.size()) return accepts(condition, content) ? DONE : FAILED;
        const auto [found, added] = known.insert({{event, content}, 0});
        if (!added) return found->second;
        Node result;
        if (events[event] == END_OF_ROW) {
            result.fails_at_end = !accepts(condition, content);
            result.next.push_back(node(condition, events, event + 1, content));
        }
        else
            for (int value = 0; value < values; value++)
                result.next.push_back(node(condition, events, event + 1, with(condition, content, (size_t)events[event], value)));
        return known[{event, content}] = join(result, events[event] == END_OF_ROW);
    }

    bool accepts(const GridCondition &condition, const GridCondition::Content &content) const {
        const bool result = condition.accepts(content);
        // Exchanging the first two values, and moving all by one, give every order.
        for (int kind = 0; in_order && kind < 2; kind++) {
            GridCondition::Content renamed = content;
            for (signed char &value : renamed)
                if (value >= 0) value = (signed char)(kind ? (value + 1) % values : value < 2 && values > 1 ? 1 - value : value);
            if (condition.accepts(renamed) != result) throw runtime_error("values can only be in order if their names don't matter");
        }
        return result;
    }

    // Adds a value. In a group, it doesn't matter which cell has which value, so they are sorted there.
    static GridCondition::Content with(const GridCondition &condition, GridCondition::Content content, size_t cell, int value) {
        signed char moved = (signed char)value;
        for (size_t i = 0; i < content.size(); i++)
            if (condition.group[i] == condition.group[cell] && content[i] < moved) swap(content[i], moved);
        return content;
    }

    int join(const Node &node, bool end_of_row) {
        const int first = node.next[0];
        const bool settled = first <= FAILED && all_of(node.next.begin(), node.next.end(), [&](int next) { return next == first; });
        if (settled && (!end_of_row || node.fails_at_end == (first == FAILED))) return first;
        const auto [found, added] = same.insert({{node.fails_at_end, node.next}, (int)nodes.size()});
        if (added) nodes.push_back(node);
        if (nodes.size() > MOST) throw EvalError(Failure::TooLarge, "the conditions have too many cases");
        return found->second;
    }
};

// ---- the moves of a transfer matrix ----

// Different states, which all have the same length, with an index for each. There can be millions, so this is a plain hash
// table.
class StateTable {
public:
    using State = vector<uint16_t>;

    size_t size() const { return count; }
    State operator[](size_t index) const {
        const auto start = keys.begin() + (ptrdiff_t)(index * length);
        return {start, start + (ptrdiff_t)length};
    }

    uint32_t add(const State &state) {  // or finds it
        if (count == 0) length = state.size();
        if (2 * count >= places.size()) grow();
        uint32_t &place = find_place(state.data());
        if (place == EMPTY) {
            place = (uint32_t)count++;
            keys.insert(keys.end(), state.begin(), state.end());
        }
        return place;
    }

private:
    static constexpr uint32_t EMPTY = UINT32_MAX;
    size_t length = 0, count = 0;
    vector<uint16_t> keys;
    vector<uint32_t> places;  // the index of a state, or EMPTY

    uint32_t &find_place(const uint16_t *state) {
        ull hash = 0;
        for (size_t i = 0; i < length; i++) hash = (hash ^ state[i]) * 0x9E3779B97F4A7C15ULL, hash ^= hash >> 29;
        size_t at = hash & (places.size() - 1);  // the size is a power of 2
        while (places[at] != EMPTY && !equal(state, state + length, keys.begin() + (ptrdiff_t)(places[at] * length)))
            at = (at + 1) & (places.size() - 1);
        return places[at];
    }

    void grow() {
        places.assign(max<size_t>(16, 2 * places.size()), EMPTY);
        for (size_t i = 0; i < count; i++) find_place(&keys[i * length]) = (uint32_t)i;
    }
};

// A condition at a place that has seen a cell, but not all: which condition, its column, and its row from the current one
struct Open {
    size_t condition;
    int column, row;
    auto operator<=>(const Open &) const = default;
};

// For each cell of a row, what happens to the conditions there
struct CellPlan {
    struct Part {
        int from;    // where the node is in the state before, or -1 if the condition starts here
        int start;   // its first node in that case
        bool sees;   // does the condition see this cell?
        int to;      // where the node is in the state after the cell, or -1 if this was its last cell
    };
    vector<Part> parts;
    size_t slots = 0;  // the nodes in the state after the cell
};

class Sweep {
public:
    Sweep(const GridRule &rule, const vector<GridCondition> &conditions, int width, ll most_failures, Limits &limits)
        : rule(rule), conditions(conditions), width(width), most_failures(most_failures), limits(limits), nodes(rule.values, rule.in_order),
          plans((size_t)width), cells((size_t)width) {
        make_plans();
    }

    // The numbers of arrays with 1, 2, ..., "rows" rows and 0, 1, ..., most_failures failures, one after the other
    template <class Numbers>
    vector<typename Numbers::Value> count(const Numbers &numbers, ll rows) {
        using Value = typename Numbers::Value;
        find_moves(rows);
        const size_t kinds = (size_t)most_failures + 1;
        vector<Value> result, now(1, numbers.one());
        for (ll row = 0; row < rows; row++) {
            result.resize(result.size() + kinds);
            for (int c = 0; c < width; c++) {
                const Cell &cell = cells[(size_t)c];
                vector<Value> next(cells[(size_t)((c + 1) % width)].states.size());
                for (size_t s = 0; s < now.size(); s++) {
                    if (now[s] == 0) continue;
                    for (size_t m = cell.first_move[s]; m < cell.first_move[s + 1]; m++) {
                        if (cell.moves[m] != NOWHERE) next[cell.moves[m]] = numbers.add(next[cell.moves[m]], now[s]);
                        if (c == width - 1 && failures_at_end[m] <= most_failures) {
                            Value &target = result[result.size() - kinds + (size_t)failures_at_end[m]];
                            target = numbers.add(target, now[s]);
                        }
                    }
                }
                limits.tick((ll)cell.moves.size() / 2 + 1);
                now = std::move(next);
            }
        }
        return result;
    }

private:
    // The nodes of all open conditions, then the number of failures, and how many values were introduced
    using State = StateTable::State;

    // The states before a cell of the row, and the moves from there: those of state s are first_move[s] to first_move[s + 1]
    struct Cell {
        StateTable states;
        vector<size_t> first_move{0};
        vector<uint32_t> moves;
    };

    static constexpr size_t MOST_BYTES = 800000000;
    static constexpr uint32_t NOWHERE = UINT32_MAX;  // the array can end after this move, but not go on
    const GridRule &rule;
    const vector<GridCondition> &conditions;
    const int width;
    const ll most_failures;
    Limits &limits;
    Nodes nodes;
    vector<CellPlan> plans;
    vector<Cell> cells;
    vector<uint16_t> failures_at_end;  // if the array ends after the last cell of a row, for each move of that cell
    ll rows_found = 0;
    size_t bytes = 0;  // of all states and moves, about

    bool in_width(const Open &open, const CellOffset &cell) const {
        return open.column + cell.column >= 0 && open.column + cell.column < width;
    }

    bool exists(size_t condition, int column) const {
        const GridCondition &c = conditions[condition];
        return !c.block || all_of(c.cells.begin(), c.cells.end(), [&](const CellOffset &cell) { return in_width({condition, column, 0}, cell); });
    }

    // What the condition sees, from the row "first_row" on, which is relative to its own one
    Nodes::Events events(const Open &open, int first_row) const {
        Nodes::Events result;
        optional<int> row;
        for (size_t i = 0; i < conditions[open.condition].cells.size(); i++) {
            const CellOffset &cell = conditions[open.condition].cells[i];
            if (!in_width(open, cell) || cell.row < first_row) continue;
            if (row)
                for (; *row < cell.row; ++*row) result.push_back(Nodes::END_OF_ROW);
            row = cell.row;
            result.push_back((int)i);
        }
        return result;
    }

    // Those that have seen a cell before the one in this column of the current row, but not all
    vector<Open> open_before(int column) const {
        vector<Open> result;
        for (size_t i = 0; i < conditions.size(); i++) {
            const int first = conditions[i].cells.front().row, last = conditions[i].cells.back().row;
            for (int row = -last; row <= -first + 1; row++)
                for (int c = 0; c < width; c++) {
                    if (!exists(i, c)) continue;
                    const Open open{i, c, row};
                    bool seen = false, left = false;
                    for (const CellOffset &cell : conditions[i].cells) {
                        if (!in_width(open, cell)) continue;
                        const bool before = CellOffset{row + cell.row, c + cell.column} < CellOffset{0, column};
                        (before ? seen : left) = true;
                    }
                    if (seen && left) result.push_back(open);
                }
        }
        return result;
    }

    void make_plans() {
        vector<Open> before = open_before(0);
        // Before the first row, those of the rows above it don't exist, and the others don't see anything there.
        State state;
        for (const Open &open : before) {
            const int first = -open.row;
            const bool possible = open.row >= 0 && (!conditions[open.condition].block || conditions[open.condition].cells.front().row >= first);
            // If its next cell isn't in the first row, it waits for the ends of the rows before that one.
            Nodes::Events seen = events(open, first);
            int waits = 0;
            if (possible)
                for (const CellOffset &cell : conditions[open.condition].cells)
                    if (in_width(open, cell) && cell.row >= first) {
                        waits = cell.row - first;
                        break;
                    }
            seen.insert(seen.begin(), (size_t)waits, Nodes::END_OF_ROW);
            state.push_back((uint16_t)(possible ? nodes.start(conditions[open.condition], seen) : DONE));
        }
        state.push_back(0);
        state.push_back(0);
        cells[0].states.add(state);
        for (int c = 0; c < width; c++) {
            CellPlan &plan = plans[(size_t)c];
            vector<Open> after = open_before(c + 1);  // for c + 1 = width, these are in the order of the next row
            plan.slots = after.size();
            const auto place = [](const vector<Open> &list, const Open &open) {
                const auto found = find(list.begin(), list.end(), open);
                return found == list.end() ? -1 : (int)(found - list.begin());
            };
            const auto sees = [&](const Open &open) {
                const auto &all = conditions[open.condition].cells;
                return find(all.begin(), all.end(), CellOffset{-open.row, c - open.column}) != all.end();
            };
            for (const Open &open : before) plan.parts.push_back({place(before, open), 0, sees(open), place(after, open)});
            for (size_t i = 0; i < conditions.size(); i++)
                for (int column = 0; column < width; column++) {
                    if (!exists(i, column)) continue;
                    for (int row = -conditions[i].cells.back().row; row <= -conditions[i].cells.front().row; row++) {
                        const Open open{i, column, row};
                        if (place(before, open) >= 0 || !sees(open)) continue;
                        const Nodes::Events all = events(open, conditions[i].cells.front().row);
                        plan.parts.push_back({-1, nodes.start(conditions[i], all), true, place(after, open)});
                    }
                }
            before = after;
        }
        // The state after the last cell has the conditions in the order for the next row, where each row is one less.
        const vector<Open> next = open_before(0);
        for (CellPlan::Part &part : plans.back().parts)
            if (part.to >= 0) {
                Open open = before[(size_t)part.to];
                open.row--;
                part.to = (int)(find(next.begin(), next.end(), open) - next.begin());
            }
        plans.back().slots = next.size();
    }

    // Each row can lead to new states for the next one.
    void find_moves(ll rows) {
        for (; rows_found < rows; rows_found++)
            for (int c = 0; c < width; c++) {
                Cell &cell = cells[(size_t)c];
                const size_t states = cell.states.size();  // for one column, new ones come while this goes on
                for (size_t s = cell.first_move.size() - 1; s < states; s++) {
                    const StateTable &next = cells[(size_t)((c + 1) % width)].states;
                    const size_t states_before = next.size();
                    add_moves(c, cell.states[s]);
                    cell.first_move.push_back(cell.moves.size());
                    bytes += 4 * (cell.first_move[s + 1] - cell.first_move[s]);
                    bytes += (2 * plans[(size_t)c].slots + 24) * (next.size() - states_before);
                    if (bytes > MOST_BYTES) throw EvalError(Failure::TooLarge, "there are too many states for this width");
                    limits.tick((ll)plans[(size_t)c].parts.size() * rule.values / 4 + 10);
                }
            }
    }

    void add_moves(int c, const State &before) {
        const CellPlan &plan = plans[(size_t)c];
        Cell &cell = cells[(size_t)c];
        const int introduced = before.back();
        int most = rule.values;
        if (rule.in_order) most = min(most, introduced + 1);
        else if (rule.first_is_least && introduced == 0) most = 1;
        State after(plan.slots + 2, DONE);
        for (int value = 0; value < most; value++) {
            ll failures = before[before.size() - 2];
            for (const CellPlan::Part &part : plan.parts) {
                int node = part.from < 0 ? part.start : before[(size_t)part.from];
                if (part.sees && node > FAILED) node = nodes[node].next[(size_t)value];
                if (node == FAILED) {
                    failures++;
                    node = DONE;
                }
                if (part.to >= 0) after[(size_t)part.to] = (uint16_t)node;
            }
            int at_end = 0;
            if (c == width - 1) {
                at_end = (int)failures;
                for (size_t i = 0; i < plan.slots; i++) {
                    if (after[i] <= FAILED) continue;
                    const Node &node = nodes[after[i]];
                    at_end += node.fails_at_end;
                    failures += node.next[0] == FAILED;
                    after[i] = (uint16_t)(node.next[0] == FAILED ? DONE : node.next[0]);
                }
                if (min<ll>(at_end, failures) > most_failures) continue;
                failures_at_end.push_back((uint16_t)min<ll>(at_end, most_failures + 1));
            }
            else if (failures > most_failures) continue;
            uint32_t to = NOWHERE;
            if (failures <= most_failures) {
                after[plan.slots] = (uint16_t)failures;
                after[plan.slots + 1] = (uint16_t)(rule.in_order ? max(introduced, value + 1) : (int)rule.first_is_least);
                to = cells[(size_t)((c + 1) % width)].states.add(after);
            }
            cell.moves.push_back(to);
        }
    }
};

// ---- the terms ----

struct Exact {  // whole numbers modulo 2^64, where the results are known to be smaller
    using Value = ull;
    static ull add(ull a, ull b) { return a + b; }
    static ull one() { return 1; }
};

struct Modular {
    using Value = Residue;
    const Field &f;
    Residue add(Residue a, Residue b) const { return f.add(a, b); }
    Residue one() const { return f.one(); }
};

class Counter {
public:
    explicit Counter(const GridRule &rule): rule(rule) {
        for (const GridCondition &condition : rule.conditions) transposed.push_back(condition.transposed());
    }

    // The numbers for all pairs of n and k. They are quicker together if the shorter side is the same.
    vector<Num> count(const vector<pair<ll, ll>> &places, Limits &limits) const {
        struct Part {
            size_t place;
            ll length, least_failures, most_failures;
        };
        map<pair<ll, bool>, vector<Part>> parts;  // by the shorter side, and whether the rows are the shorter one
        vector<Num> result(places.size());
        for (size_t i = 0; i < places.size(); i++) {
            const auto [n, k] = places[i];
            const ll rows = rule.rows.at(n, k), columns = rule.columns.at(n, k);
            const Part part{i, max(rows, columns), rule.least_failures.at(n, k), rule.most_failures.at(n, k)};
            if (rows < 0 || columns < 0) throw EvalError(Failure::Internal, "the array has a side below 0");
            if (part.most_failures < part.least_failures || part.most_failures < 0) continue;
            if (rows == 0 || columns == 0) result[i] = part.least_failures <= 0;  // only the empty array
            else parts[{min(rows, columns), columns > rows}].push_back(part);
        }
        for (const auto &[key, list] : parts) {
            const auto [width, wide] = key;
            ll longest = 0, most_failures = 0;
            for (const Part &part : list) {
                longest = max(longest, part.length);
                most_failures = max(most_failures, part.most_failures);
            }
            if (width > 200) throw EvalError(Failure::TooLarge, "the array is too wide");
            if (most_failures > 10000) throw EvalError(Failure::TooLarge, "too many conditions can fail");
            Sweep sweep(rule, wide ? transposed : rule.conditions, (int)width, most_failures, limits);
            const auto total = [&, most = most_failures](const auto &numbers, const auto &counts, const Part &part) {
                auto sum = counts[0];
                sum = 0;
                for (ll f = max(0LL, part.least_failures); f <= part.most_failures; f++)
                    sum = numbers.add(sum, counts[(size_t)((part.length - 1) * (most + 1) + f)]);
                return sum;
            };
            if ((double)(width * longest) * log2(rule.values) < 63) {
                const vector<ull> counts = sweep.count(Exact{}, longest);
                for (const Part &part : list) result[part.place] = Num((ll)total(Exact{}, counts, part));
                continue;
            }
            const auto remainders = [&](const Field &f) {
                const vector<Residue> counts = sweep.count(Modular{f}, longest);
                Series values;
                for (const Part &part : list) values.push_back(total(Modular{f}, counts, part));
                return values;
            };
            vector<BigInt> numbers = whole_numbers(list.size(), 16, remainders, limits);
            for (size_t i = 0; i < list.size(); i++) result[list[i].place] = Num(std::move(numbers[i]));
        }
        return result;
    }

private:
    const GridRule rule;
    vector<GridCondition> transposed;
};

// The i-th place of T(n,k), from 0 on: T(1,1), T(1,2), T(2,1), T(1,3), T(2,2), ...
pair<ll, ll> table_place(ll i) {
    ll diagonal = 1;
    while (i >= diagonal) i -= diagonal++;
    return {i + 1, diagonal - i};
}

}  // namespace

NativeSequence grid_sequence(int id, ll offset, ll largest, const string &text) {
    const GridRule rule = read_grid_rule(text);
    const auto place = [offset, table = rule.table()](ll n) { return table ? table_place(n - offset) : pair{n, 0LL}; };
    if (!rule.table() && (rule.rows.at(offset) < 0 || rule.columns.at(offset) < 0)) throw runtime_error("the first array has a side below 0");
    const auto counter = make_shared<const Counter>(rule);
    NativeSequence sequence;
    sequence.id = id;
    sequence.offset = offset;
    sequence.largest = largest;
    sequence.compute = [counter, place](const Num &n, Limits &limits) { return counter->count({place(n.small())}, limits)[0]; };
    sequence.list = [counter, place, offset](ll n, Limits &limits) {
        vector<pair<ll, ll>> places;
        for (ll i = offset; i <= n; i++) places.push_back(place(i));
        return counter->count(places, limits);
    };
    sequence.slow_alone = !rule.table() && (rule.rows.fixed() || rule.columns.fixed());
    sequence.method = "Counts the arrays with the rule " + text + " with a transfer matrix, one cell after the other. A state has what "
                      "the cells so far mean for each condition that isn't settled yet. Large numbers are calculated modulo many "
                      "primes, and put back together.";
    return sequence;
}

// A row such as A005566,1,grid,,210,,"rows=n;columns=3;values=0..1;each=count(h+v:y=x)<2": the largest n, and the rule
NativeSequence read_grid(const TableRow &row) {
    if (!row.status.empty() || !row.first_terms.empty()) throw runtime_error("a grid has no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 1 || !numbers[0].is_small() || numbers[0] < Num(row.offset)) throw runtime_error("a grid needs its largest n");
    return grid_sequence(0, row.offset, numbers[0].small(), row.formula);
}
