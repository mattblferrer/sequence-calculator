// Toothpicks of several shapes that are added at the free ends of those before. A free end is one that nothing else touches.

#include "native/tools.hpp"

namespace {

// Points of a grid, with how many things touch each of them. Two are enough to know.
class Touched {
public:
    explicit Touched(ll radius): width(2 * radius + 1), touching(width * width) {}
    ll center() const { return (ll)touching.size() / 2; }
    ll step(int down, int right) const { return down * width + right; }
    void touch(ll point) {
        if (touching[point] < 2) touching[point]++;
    }
    int operator[](ll point) const { return touching[point]; }

private:
    ll width;
    vector<char> touching;
};

// The six directions on a triangular grid, one after the other, in a slanted grid
constexpr int DOWN[6]{0, 1, 1, 0, -1, -1}, RIGHT[6]{1, 0, -1, -1, 0, 1};

struct End {
    ll point;
    int direction;
};

// https://oeis.org/A161328: an E-toothpick has a middle and three ends, in a direction and in the two next to it. New ones
// have their middle at a free end and continue in its direction, unless one of their ends would be at an old end. Counts
// the new ones for each stage, starting with one, or with two in opposite directions: https://oeis.org/A161330
vector<ll> new_e_toothpicks(ll last, bool two, Limits &limits) {
    Touched points(last + 3);
    vector<ll> steps;
    for (int i = 0; i < 6; i++) steps.push_back(points.step(DOWN[i], RIGHT[i]));
    vector<End> latest{{points.center(), 0}};
    if (two) latest.push_back({points.center(), 3});
    vector<ll> added;
    for (ll stage = 1; stage <= last; stage++) {
        added.push_back((ll)latest.size());
        vector<End> ends;
        for (End e : latest)
            for (int turn : {5, 0, 1}) {
                const int direction = (e.direction + turn) % 6;
                ends.push_back({e.point + steps[direction], direction});
                points.touch(ends.back().point);
            }
        limits.tick(20 * (ll)latest.size());
        latest.clear();
        for (End e : ends) {
            bool fits = points[e.point] == 1;
            for (int turn : {5, 0, 1}) fits = fits && points[e.point + steps[(e.direction + turn) % 6]] == 0;
            if (fits) latest.push_back(e);
        }
    }
    return added;
}
vector<ll> from_one_e(ll last, Limits &limits) { return new_e_toothpicks(last, false, limits); }
vector<ll> from_two_e(ll last, Limits &limits) { return new_e_toothpicks(last, true, limits); }

// https://oeis.org/A160120: a Y-toothpick has a middle and three ends around it on a triangular grid, all of them in the same
// three directions. New ones have their middle at a free end.
vector<ll> y_toothpicks(ll last, Limits &limits) {
    Touched points(last + 2);
    const ll steps[3]{points.step(0, 1), points.step(1, -1), points.step(-1, 0)};
    vector<ll> latest{points.center()}, added;
    for (ll stage = 1; stage <= last; stage++) {
        added.push_back((ll)latest.size());
        vector<ll> ends;
        for (ll middle : latest) {
            points.touch(middle);
            for (ll step : steps) points.touch(middle + step), ends.push_back(middle + step);
        }
        limits.tick(12 * (ll)latest.size());
        latest.clear();
        for (ll end : ends)
            if (points[end] == 1) latest.push_back(end);
    }
    return added;
}

// https://oeis.org/A351837: toothpicks that are 1 long, on a square grid. Two new ones start at every free end, at right
// angles to the old one, but not where they would reach another old one. After two stages, no end is more than one place
// further out in both directions.
vector<ll> right_angles(ll last, Limits &limits) {
    Touched points(last / 2 + 3);
    vector<ll> added;
    vector<ll> ends{points.center(), points.center() + 1};
    points.touch(ends[0]), points.touch(ends[1]);
    ll count = 1;
    for (ll stage = 1; stage <= last; stage++) {
        added.push_back(count);
        const ll step = stage % 2 ? points.step(1, 0) : 1;
        vector<ll> next;
        for (ll end : ends) {
            if (points[end] != 1) continue;
            for (ll other : {end - step, end + step})
                if (points[other] == 0) next.push_back(other);
        }
        // the free ends themselves aren't free any more, but nothing looks at them again except as places that are taken
        for (ll end : next) points.touch(end);
        limits.tick(8 * (ll)ends.size() + 1);
        count = (ll)next.size();
        ends = std::move(next);
    }
    return added;
}

using Added = vector<ll> (*)(ll last, Limits &limits);

NativeSequence toothpicks(int id, Added added, ll largest, ll (*value)(ll total, ll latest, ll n), ll stages_more = 0) {
    auto list = [=](ll n, Limits &limits) {
        const vector<ll> latest = added(n + stages_more, limits);
        vector<Num> all{0};
        ll total = 0;
        for (ll i = 0; i < stages_more; i++) total += latest[i];
        for (ll k = 1; k <= n; k++) {
            total += latest[k + stages_more - 1];
            all.push_back(value(total, latest[k + stages_more - 1], k));
        }
        return all;
    };
    return from_list(id, 0, largest, list, "Adds toothpicks at all free ends, stage by stage, and counts them.");
}

ll all_of_them(ll total, ll, ll) { return total; }
ll new_ones(ll, ll latest, ll) { return latest; }

}  // namespace

vector<NativeSequence> toothpick_automata() {
    return {
        toothpicks(161328, from_one_e, 3000, all_of_them),
        toothpicks(161330, from_two_e, 3000, all_of_them),
        // https://oeis.org/A220478, one of six parts between two of the first ends, with one toothpick more for each stage
        toothpicks(220478, from_two_e, 3000, [](ll total, ll, ll n) { return (total - 2) / 6 + n; }, 1),
        toothpicks(211964, from_two_e, 3000, [](ll total, ll, ll n) { return ((total - 2) / 6 + n) / 2; }, 1),
        toothpicks(160120, y_toothpicks, 5000, all_of_them),
        // https://oeis.org/A253770, six triangles for each of them
        toothpicks(253770, y_toothpicks, 5000, [](ll total, ll, ll) { return 6 * total; }),
        toothpicks(253771, y_toothpicks, 5000, [](ll, ll latest, ll) { return 6 * latest; }),
        toothpicks(351837, right_angles, 8200, all_of_them),
        toothpicks(351838, right_angles, 8200, new_ones),
    };
}
