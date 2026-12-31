// Self-avoiding walks and trails that are counted one by one, because no better way is known, or none that is worth it for
// as few terms as the OEIS has. Symmetry and formulas for the last one to three steps make that up to 10,000 times faster
// than visiting each walk. All of them count the walks with up to n steps in one search.

#include <array>

#include "native/tools.hpp"
#include "native/walks.hpp"

namespace {

vector<Num> to_nums(const vector<ll> &counts) { return {counts.begin(), counts.end()}; }

// ---- points that can be visited a few times ----

// Walks on the hexagonal (triangular) lattice that visit no point more than "most" times. (Guttmann, Byrnes and Frankel,
// "A generalized self-avoiding walk", J. Phys. A 17, 1984, L457.)
class RepeatedVisits {
public:
    RepeatedVisits(int most, ll n, Limits &limits)
        : n(n), side(2 * n + 11), limits(limits), points((size_t)(side * side), Point{(signed char)most, 6, 36}), counts((size_t)n + 4) {
        directions = {1, side, side - 1, -1, -side, 1 - side};  // by their angle, in steps of 60 degrees
    }

    vector<Num> count() {
        const ll origin = side * (n + 5) + n + 5;
        enter(origin);
        counts[0] = 1;
        for (ll d : directions) {  // none of the points has been visited yet, so all 6 are possible
            counts[1]++;
            counts[2] += at(origin + d).open_neighbors;
        }
        counts[3] = three_more(origin);
        // The other first steps are the same, after a rotation.
        if (n > 3) walk(origin + directions[0], 1, true);
        counts.resize((size_t)n + 1);
        return to_nums(counts);
    }

private:
    struct Point {
        signed char left;            // how often it can still be visited
        signed char open_neighbors;  // how many of its neighbors can still be visited
        signed char two_more;        // open_neighbors added up over those neighbors: the ways to go on for two steps
    };
    ll n, side;
    Limits &limits;
    vector<Point> points;
    vector<ll> counts;
    array<ll, 6> directions;

    Point &at(ll p) { return points[(size_t)p]; }
    const Point &at(ll p) const { return points[(size_t)p]; }

    void enter(ll p) {
        if (--at(p).left == 0) close(p, -1);
    }
    void leave(ll p) {
        if (at(p).left++ == 0) close(p, 1);
    }
    // p can't be visited any more (change = -1), or it can again (change = 1)
    void close(ll p, int change) {
        for (ll d : directions) {
            Point &q = at(p + d);
            q.two_more = (signed char)(q.two_more + change * at(p).open_neighbors);
            q.open_neighbors = (signed char)(q.open_neighbors + change);
            if (q.left)
                for (ll e : directions) at(p + d + e).two_more = (signed char)(at(p + d + e).two_more + change);
        }
    }

    ll three_more(ll p) const {  // the ways to go on from p for three steps
        ll ways = 0;
        for (ll d : directions) {
            const Point &q = at(p + d);
            // If this is the last visit to q, then no neighbor of it can go back to it, but their open_neighbors have it.
            ways += (q.left > 0) * (q.two_more - (q.left == 1) * q.open_neighbors);
        }
        return ways;
    }

    // The same from p after one more visit to it, which hasn't been entered. If that is the last one, it closes p. Then
    // open_neighbors is 1 less for each neighbor of p, and two_more for a neighbor q is less too: by the open_neighbors of
    // p, and by 1 for each of the two points that are next to both.
    ll three_more_after_visit(ll p) const {
        if (at(p).left > 1) return three_more(p);
        array<int, 8> open;  // can the neighbors be visited? In a circle, from the last one to the first one
        for (int i = 0; i < 6; i++) open[i + 1] = at(p + directions[i]).left > 0;
        open[0] = open[6];
        open[7] = open[1];
        ll ways = 0;
        for (int i = 0; i < 6; i++) {
            const Point &q = at(p + directions[i]);
            const int two = q.two_more - at(p).open_neighbors - open[i] - open[i + 2];
            ways += open[i + 1] * (two - (q.left == 1) * (q.open_neighbors - 1));
        }
        return ways;
    }

    // Step number "steps" goes to p. A walk that has stayed on one line stands for 6, one for each direction, and any
    // other for 12, because it can also be reflected at the line of its first step.
    static ll copies(bool on_line) { return on_line ? 6 : 12; }
    void walk(ll p, ll steps, bool on_line) {
        limits.tick(20);
        enter(p);
        counts[(size_t)steps + 3] += copies(on_line) * three_more(p);
        if (steps + 3 < n)
            for (int i = 0; i < (on_line ? 4 : 6); i++) {  // the first step off the line goes to the left
                const ll q = p + directions[i];
                if (!at(q).left) continue;
                const bool still_on_line = on_line && i % 3 == 0;
                if (steps + 4 < n) walk(q, steps + 1, still_on_line);
                else counts[(size_t)n] += copies(still_on_line) * three_more_after_visit(q);
            }
        leave(p);
    }
};

// ---- trails ----

// Trails on the cubic lattice: walks that use no edge twice, in either direction, but can visit a point again.
class CubicTrails {
public:
    CubicTrails(ll n, Limits &limits)
        : n(n), limits(limits), used((size_t)((2 * n + 7) * (2 * n + 7) * (2 * n + 7))), counts((size_t)n + 4) {
        const ll side = 2 * n + 7;
        directions = {1, side, side * side, -1, -side, -side * side};  // direction i + 3 is the opposite of i
    }

    vector<Num> count() {
        const ll origin = (directions[0] + directions[1] + directions[2]) * (n + 3);
        counts[0] = 1;
        counts[1] = 6;
        counts[2] = 30;
        counts[3] = three_more(origin);
        if (n > 3) walk(origin, 0, 1, 0);
        counts.resize((size_t)n + 1);
        return to_nums(counts);
    }

private:
    ll n;
    Limits &limits;
    vector<unsigned char> used;  // the edges of each point that the trail has: bit i for direction i
    vector<ll> counts;
    array<ll, 6> directions;

    static int opposite(int i) { return i < 3 ? i + 3 : i - 3; }

    ll three_more(ll p) const {
        ll ways = 0;
        for (int i = 0; i < 6; i++) {
            if (used[(size_t)p] >> i & 1) continue;
            const ll q = p + directions[i];
            const int taken = used[(size_t)q] | 1 << opposite(i);
            for (int j = 0; j < 6; j++)  // to r, where every edge is possible that isn't used and isn't the one from q
                if (!(taken >> j & 1)) ways += 5 - __builtin_popcount(used[(size_t)(q + directions[j])]);
        }
        return ways;
    }

    // Step number "steps" leaves p in direction i. The axes are numbered in the order in which the trail first uses them,
    // and it goes up in each one first: so with 1, 2 or 3 axes, it stands for 6, 24 or 48. "axes" is that number minus 1.
    void walk(ll p, int i, ll steps, int axes) {
        limits.tick(20);
        const ll q = p + directions[i];
        used[(size_t)p] ^= (unsigned char)(1 << i);
        used[(size_t)q] ^= (unsigned char)(1 << opposite(i));
        counts[(size_t)steps + 3] += (axes == 0 ? 6 : axes == 1 ? 24 : 48) * three_more(q);
        if (steps + 3 < n)
            for (int j = 0; j < 6; j++) {
                if (used[(size_t)q] >> j & 1) continue;
                if (j % 3 > axes + 1 || (j % 3 == axes + 1 && j >= 3)) continue;
                walk(q, j, steps + 1, max(axes, j % 3));
            }
        used[(size_t)p] ^= (unsigned char)(1 << i);
        used[(size_t)q] ^= (unsigned char)(1 << opposite(i));
    }
};

// ---- walks as networks of conductors ----

// Self-avoiding walks on the square lattice, where all points of the walk that are next to each other are joined by a link,
// also if they aren't one step apart. (Manna, Guttmann and Roy, "Diffusion on self-avoiding walk networks", J. Phys. A 22,
// 1989, 3621.) Added up over all walks with n steps, and divided by 4 for the first step:
//   A006816: the number of links
//   A006814: those that a current from the first to the last point has to go through, because there is no way around them
class LinkedWalks {
public:
    LinkedWalks(bool only_bridges, ll n, Limits &limits)
        : only_bridges(only_bridges), n(n), side(2 * n + 5), limits(limits), place((size_t)(side * side), -1),
          totals((size_t)n + 1) {
        directions = {1, side, -1, -side};
    }

    vector<Num> count() {
        const ll origin = side * (n + 2) + n + 2;
        place[(size_t)origin] = 0;
        totals[1] = 1;
        if (n > 1) walk(origin + 1, 1, 0, 1, true);
        return {totals.begin() + 1, totals.end()};
    }

private:
    bool only_bridges;
    ll n, side;
    Limits &limits;
    vector<signed char> place;  // the step that got to each point, or -1
    vector<ll> totals;
    array<ll, 4> directions;

    // Step number "steps" goes to p. "extra" is the number of links that aren't steps, and "bridges" has bit i - 1 if there
    // is no way around step i. A walk that isn't straight stands for its reflection too.
    void walk(ll p, ll steps, ll extra, ull bridges, bool straight) {
        limits.tick(10);
        place[(size_t)p] = (signed char)steps;
        ll sum = 0;
        for (int i = 0; i < 4; i++) {
            const ll q = p + directions[i];
            if (place[(size_t)q] >= 0) continue;
            ll links = 0, first = steps;  // the first point of the walk that is next to q
            for (ll d : directions)
                if (const ll at = place[(size_t)(q + d)]; at >= 0) links++, first = min(first, at);
            // A link from q to point number "first" is a way around all steps after that one.
            const ull after = links == 1 ? bridges | 1ull << steps : bridges & ((1ull << first) - 1);
            const ll extra_after = extra + links - 1;
            sum += only_bridges ? __builtin_popcountll(after) : steps + 1 + extra_after;
            if (steps + 1 < n && !(straight && i == 3)) walk(q, steps + 1, extra_after, after, straight && i == 0);
        }
        totals[(size_t)steps + 1] += straight ? sum : 2 * sum;
        place[(size_t)p] = -1;
    }
};

// ---- the Manhattan lattice ----

// A006745: self-avoiding walks on the square lattice where the streets are one-way, in turn to the right and left, or up and
// down. Only those that could go on forever are counted. (Manna and Guttmann, "Kinetic growth walks and trails on oriented
// square lattices", J. Phys. A 22, 1989, 3113.) Divided by 2 for the first step.
class ManhattanWalks {
public:
    ManhattanWalks(ll n, Limits &limits)
        : n(n), side(2 * n + 7), limits(limits), taken((size_t)(side * side)), seen((size_t)(side * side)), counts((size_t)n + 1) {}

    vector<Num> count() {
        const ll middle = (n + 3) / 2 * 2;  // an even number, so the streets there go to the right and up
        taken[(size_t)at(middle, middle)] = 1;
        counts[1] = 1;
        if (n > 1) walk(middle + 1, middle, 1, {middle, middle + 1, middle, middle});
        return {counts.begin() + 1, counts.end()};
    }

private:
    struct Box {
        ll left, right, bottom, top;
    };
    ll n, side;
    Limits &limits;
    vector<char> taken;
    vector<ll> seen;  // the number of the last search that got to each point
    vector<ll> counts, open;
    ll searches = 0;

    ll at(ll x, ll y) const { return y * side + x; }
    static ll along(ll street) { return street % 2 ? -1 : 1; }

    // Can a walk that goes on from the free point (x, y) leave the box around all points so far?
    bool can_escape(ll x, ll y, const Box &box) {
        auto outside = [&](ll x, ll y) { return x < box.left || x > box.right || y < box.bottom || y > box.top; };
        for (ll u = x; !taken[(size_t)at(u, y)]; u += along(y))  // mostly, one of the two streets is free
            if (outside(u, y)) return true;
        for (ll v = y; !taken[(size_t)at(x, v)]; v += along(x))
            if (outside(x, v)) return true;
        searches++;
        open = {at(x, y)};
        while (!open.empty()) {
            const ll p = open.back(), px = p % side, py = p / side;
            open.pop_back();
            if (outside(px, py)) return true;
            for (ll q : {at(px + along(py), py), at(px, py + along(px))})
                if (!taken[(size_t)q] && seen[(size_t)q] != searches) {
                    seen[(size_t)q] = searches;
                    open.push_back(q);
                }
        }
        return false;
    }

    // Step number "steps" goes to (x, y), and the walk can go on forever from there.
    void walk(ll x, ll y, ll steps, Box box) {
        limits.tick(20);
        box = {min(box.left, x), max(box.right, x), min(box.bottom, y), max(box.top, y)};
        taken[(size_t)at(x, y)] = 1;
        const ll next_x = x + along(y), next_y = y + along(x);
        const bool sideways = !taken[(size_t)at(next_x, y)], upwards = !taken[(size_t)at(x, next_y)];
        // If only one step is possible, then going on forever has to start with it.
        const bool both = sideways && upwards;
        if (sideways && (!both || can_escape(next_x, y, box))) {
            counts[(size_t)steps + 1]++;
            if (steps + 1 < n) walk(next_x, y, steps + 1, box);
        }
        if (upwards && (!both || can_escape(x, next_y, box))) {
            counts[(size_t)steps + 1]++;
            if (steps + 1 < n) walk(x, next_y, steps + 1, box);
        }
        taken[(size_t)at(x, y)] = 0;
    }
};

// ---- spirals ----

// A000511: self-avoiding walks on the hexagonal lattice that go straight on or turn to the left by 120 degrees, with a fixed
// first step. (Joyce and Brak, "An exact solution for a spiral self-avoiding walk model on the triangular lattice", J. Phys.
// A 18, 1985, L293.) There are only about 5 * 10^7 with 95 steps, so they are counted one by one.
class Spirals {
public:
    Spirals(ll n, Limits &limits): n(n), side(2 * n + 3), limits(limits), taken((size_t)(side * side)), counts((size_t)n + 1) {
        directions = {1, side - 1, -side};
    }

    vector<Num> count() {
        const ll origin = side * (n + 1) + n + 1;
        taken[(size_t)origin] = 1;
        counts[0] = 1;
        if (n > 0) walk(origin + directions[0], 0, 1);
        return to_nums(counts);
    }

private:
    ll n, side;
    Limits &limits;
    vector<char> taken;
    vector<ll> counts;
    array<ll, 3> directions;

    void walk(ll p, int direction, ll steps) {
        limits.tick(4);
        counts[(size_t)steps]++;
        if (steps == n) return;
        taken[(size_t)p] = 1;
        const int turned = direction == 2 ? 0 : direction + 1;
        if (!taken[(size_t)(p + directions[direction])]) walk(p + directions[direction], direction, steps + 1);
        if (!taken[(size_t)(p + directions[turned])]) walk(p + directions[turned], turned, steps + 1);
        taken[(size_t)p] = 0;
    }
};

}  // namespace

vector<NativeSequence> self_avoiding_walks() {
    return {
        listed(511, 0, 100, [](ll n, Limits &limits) { return Spirals(n, limits).count(); },
               "Goes through all of these spirals, step by step."),
        listed(6745, 1, 34, [](ll n, Limits &limits) { return ManhattanWalks(n, limits).count(); },
               "Goes through all of these walks, and leaves a step out if there is no way to infinity after it."),
        listed(6814, 1, 22, [](ll n, Limits &limits) { return LinkedWalks(true, n, limits).count(); },
               "Goes through all self-avoiding walks, except for rotations and reflections, and keeps track of the steps "
               "that no link leads around."),
        listed(6816, 1, 22, [](ll n, Limits &limits) { return LinkedWalks(false, n, limits).count(); },
               "Goes through all self-avoiding walks, except for rotations and reflections, and counts the neighbors of each "
               "new point."),
        listed(6819, 0, 16, [](ll n, Limits &limits) { return CubicTrails(n, limits).count(); },
               "Goes through all trails, except for rotations and reflections, up to three steps before the end. The last "
               "three are counted at once."),
        listed(7274, 0, 16, [](ll n, Limits &limits) { return RepeatedVisits(2, n, limits).count(); },
               "Goes through all of these walks, except for rotations and reflections, up to three steps before the end. The "
               "last three are counted at once."),
        listed(7275, 0, 16, [](ll n, Limits &limits) { return RepeatedVisits(3, n, limits).count(); },
               "Goes through all of these walks, except for rotations and reflections, up to three steps before the end. The "
               "last three are counted at once."),
    };
}
