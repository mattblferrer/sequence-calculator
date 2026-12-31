// Paths that visit no point twice in the graph G x P_n: n copies of a small graph G in a row, the layers, where each point is
// also joined to its copies in the next layer and the one before. If G is a path with 3 points, that is a grid of width 3.
//
// A path is counted as the set of its edges, one layer after the other (a transfer matrix). All that later layers need to
// know is which points of the last layer have an edge to the next one, and how the parts of the path behind these edges
// hang together: that is a state. Every layer has the same moves from state to state, so they are listed once.

#include <map>

#include "native/tools.hpp"
#include "native/walks.hpp"
#include "num/big_math.hpp"

namespace {

// For each point of the layer: NONE if it has no edge to the next layer, or else the point whose edge is at the other end of
// the same part of the path, or END if that part has an end of the path there.
constexpr signed char NONE = -1, END = -2, INSIDE = -3;
struct State {
    vector<signed char> other;
    int ends = 0;  // how many ends of the path there are so far. The fixed start of a walk isn't counted
    bool operator<(const State &s) const { return tie(ends, other) < tie(s.ends, s.other); }
};

struct Move {
    int to;     // the index of a state, or DONE if the path is complete
    int edges;  // new ones: inside the layer, and to the next one
    ll ways;
};
constexpr int DONE = -1;

struct LayerRules {
    int points;
    vector<pair<int, int>> edges;
    bool visit_all;     // does the path have to visit every point?
    int most_ends = 2;
    int start = -1;     // a point that has to be an end of the path, not counted in most_ends
};

// Goes through all ways to continue the path through one layer.
class Layer {
public:
    Layer(const LayerRules &rules, const State &before): rules(rules), ends(before.ends) {
        for (int v = 0; v < rules.points; v++) {
            const signed char other = before.other[v];
            mate.push_back(other == NONE ? (signed char)v : other);
        }
    }

    // calls visit(State, edges) for each way, with an empty state and complete = true if the path ends in this layer
    template <class Visit> void go_through(Visit visit) {
        choose_edge(0, 0, visit);
    }

private:
    const LayerRules &rules;
    int ends;
    bool complete = false;
    // For each point: itself if it has no edge yet; INSIDE if it has two; or the other end of its part of the path, which is
    // a point of this layer, or END
    vector<signed char> mate;

    template <class Visit> void choose_edge(size_t i, int edges, Visit &visit) {
        if (i == rules.edges.size()) {
            finish(edges, visit);
            return;
        }
        choose_edge(i + 1, edges, visit);
        const auto [a, b] = rules.edges[i];
        const signed char end_a = mate[a], end_b = mate[b];
        if (complete || end_a == INSIDE || end_b == INSIDE || end_a == b) return;  // that would close a loop
        const vector<signed char> saved = mate;
        if (end_a != a) mate[a] = INSIDE;
        if (end_b != b) mate[b] = INSIDE;
        if (end_a != END) mate[end_a] = end_b;
        if (end_b != END) mate[end_b] = end_a;
        complete = end_a == END && end_b == END;
        choose_edge(i + 1, edges + 1, visit);
        complete = false;
        mate = saved;
    }

    // Which points have an edge to the next layer?
    template <class Visit> void finish(int edges, Visit &visit) {
        for (int up = 0; up < 1 << rules.points; up++) {
            State after{vector<signed char>(rules.points, NONE), ends};
            bool possible = true, done = complete;
            int parts = complete;  // that don't go on
            for (int v = 0; v < rules.points && possible; v++) {
                const bool goes_up = up >> v & 1;
                const int degree = mate[v] == INSIDE ? 2 : (mate[v] != v) + goes_up;
                if (mate[v] == INSIDE && goes_up) possible = false;
                else if (degree == 0) possible = !rules.visit_all && v != rules.start;
                else if (v == rules.start) possible = degree == 1;
                else if (degree == 1) after.ends++;
                if (!possible || mate[v] == INSIDE || degree == 0) continue;
                if (mate[v] == v) after.other[v] = END;  // the path starts here, and goes up
                else {
                    const signed char u = mate[v];
                    const bool other_goes_up = u != END && (up >> u & 1);
                    if (goes_up) after.other[v] = other_goes_up ? u : END;
                    else if (!other_goes_up && (u == END || v < u)) parts++, done = true;  // both ends of the part are here
                }
            }
            if (!possible || after.ends > rules.most_ends) continue;
            if (done && (parts > 1 || up)) continue;  // something else would be left over
            visit(after, edges + __builtin_popcount((unsigned)up), done);
        }
    }
};

// All states that can be reached, and the moves between them. State 0 is the one before the path starts.
class Moves {
public:
    explicit Moves(const LayerRules &rules) {
        add(State{vector<signed char>(rules.points, NONE), 0});
        follow(rules);
    }

    // The moves from each state so far through one layer with other rules. The states behind it are new ones too, with
    // their moves through the usual layers.
    vector<vector<Move>> through(const LayerRules &other, const LayerRules &usual) {
        vector<vector<Move>> result;
        const size_t count = states.size();
        for (size_t s = 0; s < count; s++) result.push_back(list(other, states[s]));
        follow(usual);
        return result;
    }

    size_t size() const { return states.size(); }
    const vector<Move> &from(size_t s) const { return moves[s]; }

private:
    vector<State> states;
    map<State, int> known;
    vector<vector<Move>> moves;

    void follow(const LayerRules &rules) {  // from all states that have no moves yet
        for (size_t s = moves.size(); s < states.size(); s++) moves.push_back(list(rules, states[s]));
    }

    int add(const State &state) {
        const auto [at, is_new] = known.insert({state, (int)states.size()});
        if (is_new) states.push_back(state);
        return at->second;
    }

    vector<Move> list(const LayerRules &layer, const State state) {
        map<pair<int, int>, ll> ways;  // for each new state and number of edges
        Layer(layer, state).go_through([&](const State &after, int edges, bool done) {
            const bool empty = all_of(after.other.begin(), after.other.end(), [](signed char c) { return c == NONE; });
            if (!done && empty && edges == 0) return;  // nothing in this layer: not counted, the caller knows
            ways[{done ? DONE : add(after), edges}]++;
        });
        vector<Move> result;
        for (const auto &[key, count] : ways) result.push_back({key.first, key.second, count});
        return result;
    }
};

Num times_small(const Num &a, ll b) { return b == 1 ? a : a * b; }

// Hamiltonian paths of G x P_n for each n up to the last one, without a direction
vector<Num> hamiltonian_paths(const Moves &moves, ll last, Limits &limits) {
    vector<Num> now(moves.size()), result;
    now[0] = 1;
    for (ll n = 1; n <= last; n++) {
        vector<Num> next(moves.size());
        Num complete = 0;
        ll work = 0;
        for (size_t s = 0; s < now.size(); s++) {
            if (now[s].is_zero()) continue;
            work += (ll)moves.from(s).size() * now[s].limbs();
            for (const Move &move : moves.from(s)) {
                Num &to = move.to == DONE ? complete : next[(size_t)move.to];
                to = to + times_small(now[s], move.ways);
            }
        }
        limits.tick(4 * work);
        limits.check_digits((double)complete.digits());
        result.push_back(complete);
        now = std::move(next);
    }
    return result;
}

// ---- walks in a strip that has no ends, by their number of steps ----

using Counts = vector<Num>;  // by the number of edges, 0 to n

void add_moves(const vector<Move> &moves, const Counts &from, vector<Counts> &to, Counts &complete, Limits &limits) {
    for (const Move &move : moves) {
        Counts &target = move.to == DONE ? complete : to[(size_t)move.to];
        for (size_t i = 0; i + (size_t)move.edges < from.size(); i++) {
            if (from[i].is_zero()) continue;
            Num &sum = target[i + (size_t)move.edges];
            sum = sum + times_small(from[i], move.ways);
            limits.tick(2 + from[i].limbs());
        }
    }
}

bool all_zero(const vector<Counts> &counts) {
    for (const Counts &c : counts)
        for (const Num &x : c)
            if (!x.is_zero()) return false;
    return true;
}

// Self-avoiding walks with 1, ..., n steps that start at the point "start" of one layer. The path is built from the left: any
// number of layers before that one, then the layer itself, where the start has to be one of the two ends, then the others.
vector<Num> strip_walks(const LayerRules &rules, int start, ll n, Limits &limits) {
    LayerRules plain = rules, middle = rules;
    plain.most_ends = middle.most_ends = 1;
    middle.start = start;
    Moves moves(plain);
    const vector<vector<Move>> through_middle = moves.through(middle, plain);
    const vector<Counts> zero(moves.size(), Counts((size_t)n + 1));

    vector<Counts> before = zero, now = zero;
    Counts complete((size_t)n + 1);
    now[0][0] = before[0][0] = 1;
    // every layer has at least one edge to the next, so this ends after n layers
    while (true) {
        vector<Counts> next = zero;
        for (size_t s = 0; s < now.size(); s++) add_moves(moves.from(s), now[s], next, complete, limits);
        if (all_zero(next)) break;
        for (size_t s = 0; s < now.size(); s++)
            for (size_t i = 0; i < next[s].size(); i++) before[s][i] = before[s][i] + next[s][i];
        now = std::move(next);
    }
    complete.assign((size_t)n + 1, 0);  // these were without the start
    now = zero;
    for (size_t s = 0; s < through_middle.size(); s++) add_moves(through_middle[s], before[s], now, complete, limits);
    now[0].assign((size_t)n + 1, 0);
    while (!all_zero(now)) {
        vector<Counts> next = zero;
        for (size_t s = 0; s < now.size(); s++) add_moves(moves.from(s), now[s], next, complete, limits);
        now = std::move(next);
    }
    return complete;
}

}  // namespace

NativeSequence hamiltonian_path_sequence(int id, ll largest, int points, const vector<pair<int, int>> &edges, const string &name) {
    auto list = [=](ll n, Limits &limits) {
        return hamiltonian_paths(Moves(LayerRules{points, edges, true}), n, limits);
    };
    return from_list(id, 1, largest, list,
                     "Builds the paths in " + name + " x P_n layer by layer, with a transfer matrix: it counts the ways for each "
                     "pattern of how the parts of the path so far hang together.");
}

NativeSequence strip_walk_sequence(int id, ll largest, int points, const vector<pair<int, int>> &edges, int start, const string &name) {
    auto list = [=](ll n, Limits &limits) {
        vector<Num> counts = strip_walks(LayerRules{points, edges, false}, start, n, limits);
        counts[0] = 1;
        return counts;
    };
    return from_list(id, 0, largest, list,
                     "Builds the walks on " + name + " layer by layer, with a transfer matrix: it counts the ways for each number of "
                     "steps and each pattern of how the parts of the walk so far hang together.");
}
