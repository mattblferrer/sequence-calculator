// Paths and cycles in a grid of a fixed width, from one corner to another one.
//
// They are counted as sets of edges, one cell of the grid after the other, along the short side (a transfer matrix). The
// edges that go from the cells so far to the others are the frontier, which has width + 1 places. All that matters for the
// rest is which of them are used and how the parts of the path behind them hang together: that is a state. This is much
// quicker than one layer at a time, as in strip_paths.cpp, because a cell only has a few cases.
//
// Where the path starts and ends is one more edge into the first layer and one out of the last layer. So every cell has an
// even number of edges, and the grid is complete when only that last edge is left.

#include <map>

#include "native/grids.hpp"
#include "native/modular_series.hpp"
#include "native/tools.hpp"

namespace {

// For each place in the frontier: NONE if that edge isn't used, or the place at the other end of the same part of the path,
// or START if that part begins at the start
constexpr signed char NONE = -1, START = -2;
using Frontier = vector<signed char>;

struct Move {
    int from, to;  // indexes of states
};

// For the cell with the index r in its layer, the frontier has these places:
//     0 to r - 1       from the cells of this layer to the next one
//     r                from the cell before to this one
//     r + 1 to width   from the layer before to this one, for the cells r to width - 1
// The edges of the cell are those at r and r + 1. After it, these are the edge to the next layer and the one to the next cell.
class Cell {
public:
    Cell(const GridPaths &paths, int r, const Frontier &before): paths(paths), r(r), before(before) {}

    // Calls visit(Frontier) for each way to use the edges of this cell, and closed() if that ends a cycle.
    template <class Visit, class Closed> void go_through(Visit visit, Closed closed) const {
        const bool left = before[r] != NONE, down = before[r + 1] != NONE;
        const bool last = r + 1 == paths.width;  // no next cell in this layer
        if (left && down) {
            Frontier after = before;
            const bool crossing = paths.kind == GridPaths::EDGE_DISJOINT && !last;  // all four edges can be used
            if (join(after)) {
                visit(after);
                if (crossing) {
                    begin_part(after);
                    visit(after);
                }
            }
            else if (last && all_of(after.begin(), after.end(), [](signed char other) { return other == NONE; })) closed();
            if (crossing) {  // both parts go on, in one of two ways
                visit(before);
                after = before;
                swap_places(after);
                visit(after);
            }
        }
        else if (left || down) {
            if (left || !last) visit(before);
            Frontier after = before;
            swap_places(after);
            if (down || !last) visit(after);
        }
        else {
            if (paths.kind != GridPaths::HAMILTONIAN) visit(before);
            Frontier after = before;
            if (!last) {
                begin_part(after);
                visit(after);
            }
        }
    }

private:
    const GridPaths &paths;
    const int r;
    const Frontier &before;

    // The parts at both places are joined in this cell. False if they are the same part, so that it is a cycle now.
    bool join(Frontier &f) const {
        const signed char a = f[r], b = f[r + 1];
        f[r] = f[r + 1] = NONE;
        if (a == r + 1) return false;
        if (a != START) f[a] = b;
        if (b != START) f[b] = a;
        return true;
    }

    void begin_part(Frontier &f) const {
        f[r] = (signed char)(r + 1);
        f[r + 1] = (signed char)r;
    }

    void swap_places(Frontier &f) const {
        if (f[r] == r + 1) return;
        swap(f[r], f[r + 1]);
        for (const int place : {r, r + 1})
            if (f[place] >= 0) f[f[place]] = (signed char)place;
    }
};

// All moves for the cells of a layer. States are listed separately for each cell.
class LayerMoves {
public:
    explicit LayerMoves(const GridPaths &paths): paths(paths), states((size_t)paths.width), moves((size_t)paths.width) {
        Frontier first((size_t)paths.width + 1, NONE);
        if (paths.start >= 0) first[(size_t)paths.start + 1] = START;
        start = index(0, first);
        // The layers repeat, so new states of the first cell can still come from the last one.
        for (bool more = true; more;) {
            more = false;
            for (int r = 0; r < paths.width; r++)
                while (done[r] < states[r].size()) {
                    add_moves(r, (int)done[r]++);
                    more = true;
                }
        }
        if (paths.start >= 0) {
            Frontier last((size_t)paths.width + 1, NONE);
            last[(size_t)paths.end + 1] = START;
            end = index(0, last);
        }
    }

    // The numbers of paths in the first 1, 2, ..., "layers" layers
    Series count(const Field &f, ll layers) const {
        Series result, now(states[0].size());
        now[(size_t)start] = f.one();
        for (ll layer = 1; layer <= layers; layer++) {
            Residue cycles = 0;
            for (int r = 0; r < paths.width; r++) {
                Series next(states[(size_t)(r + 1) % states.size()].size());
                for (const Move &move : moves[(size_t)r]) {
                    Residue &target = move.to == CLOSED ? cycles : next[(size_t)move.to];
                    target = f.add(target, now[(size_t)move.from]);
                }
                now = std::move(next);
                f.limits.tick((ll)moves[(size_t)r].size() / 2 + 1);
            }
            result.push_back(paths.start < 0 ? cycles : now[(size_t)end]);
        }
        return result;
    }

private:
    static constexpr int CLOSED = -1;
    const GridPaths paths;
    vector<map<Frontier, int>> indexes{(size_t)paths.width};
    vector<vector<Frontier>> states;  // those before the cell r, by index
    vector<vector<Move>> moves;
    vector<size_t> done = vector<size_t>((size_t)paths.width);  // how many states of each cell have their moves
    int start = 0, end = 0;

    int index(int r, const Frontier &f) {
        const auto [found, added] = indexes[(size_t)r].insert({f, (int)states[(size_t)r].size()});
        if (added) states[(size_t)r].push_back(f);
        return found->second;
    }

    void add_moves(int r, int from) {
        const Frontier before = states[(size_t)r][(size_t)from];
        Cell(paths, r, before).go_through(
            [&](Frontier after) {
                if (r + 1 == paths.width) {  // the next layer starts: its first cell has no edge from a cell before it
                    rotate(after.begin(), after.end() - 1, after.end());
                    for (signed char &other : after)
                        if (other >= 0) other++;
                }
                moves[(size_t)r].push_back({from, index((r + 1) % paths.width, after)});
            },
            [&] { moves[(size_t)r].push_back({from, CLOSED}); });
    }
};

}  // namespace

vector<BigInt> count_grid_paths(const GridPaths &paths, ll layers, Limits &limits) {
    const LayerMoves moves(paths);
    return whole_numbers((size_t)layers, 16, [&](const Field &f) { return moves.count(f, layers); }, limits);
}

vector<NativeSequence> grid_paths() {
    struct Row {
        int id;
        ll offset, largest;
        GridPaths paths;
        int layers = 1;  // for each n
        ll empty = 0;    // a(0), if the offset is 0
    };
    const auto corner_paths = [](int width, int end, GridPaths::Kind kind) { return GridPaths{width, 0, end, kind}; };
    const auto cycles = [](int width) { return GridPaths{width, -1, -1, GridPaths::HAMILTONIAN}; };
    const vector<Row> rows{
        {5390, 1, 5000, cycles(6), 2},
        {5391, 1, 2000, cycles(8), 2},
        {14584, 0, 10000, corner_paths(5, 4, GridPaths::HAMILTONIAN)},
        {14585, 0, 10000, corner_paths(5, 0, GridPaths::HAMILTONIAN)},
        {7787, 1, 10000, corner_paths(5, 4, GridPaths::ANY)},
        // k x (n - 1) squares for k = 3, ..., 8, so k + 1 points in each of n layers. a(0) = 1 is a convention
        {13992, 0, 10000, corner_paths(4, 3, GridPaths::EDGE_DISJOINT), 1, 1},
        {13993, 0, 5000, corner_paths(5, 4, GridPaths::EDGE_DISJOINT), 1, 1},
        {13994, 0, 2000, corner_paths(6, 5, GridPaths::EDGE_DISJOINT), 1, 1},
        {13995, 0, 800, corner_paths(7, 6, GridPaths::EDGE_DISJOINT), 1, 1},
        {13996, 0, 400, corner_paths(8, 7, GridPaths::EDGE_DISJOINT), 1, 1},
        {13997, 0, 150, corner_paths(9, 8, GridPaths::EDGE_DISJOINT), 1, 1},
    };
    vector<NativeSequence> all;
    for (const Row &row : rows) {
        auto list = [row](ll n, Limits &limits) {
            const vector<BigInt> counts = count_grid_paths(row.paths, n * row.layers, limits);
            vector<Num> result;
            if (row.offset == 0) result.push_back(row.empty);
            for (size_t i = (size_t)row.layers - 1; i < counts.size(); i += (size_t)row.layers) result.push_back(Num(counts[i]));
            return result;
        };
        all.push_back(listed(row.id, row.offset, row.largest, list,
                             "Builds the paths cell by cell, with a transfer matrix: it counts the ways for each pattern of how "
                             "the parts of the path so far hang together. That is done modulo many primes, and put back together."));
    }
    return all;
}
