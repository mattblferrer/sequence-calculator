// Counts of necklaces, trees, graphs and simple groups, mostly up to symmetry.

#include <cmath>
#include <map>
#include <numeric>
#include <set>

#include "native/tools.hpp"
#include "num/big_math.hpp"

using Series = vector<BigInt>;  // the coefficients of 1, x, x^2, ...

static vector<Num> to_nums(const Series &values) { return {values.begin(), values.end()}; }

// ---- necklaces ----

// The sum of weight(d) 2^(n / d) over the divisors d of n, where weight gets d and its factors
static BigInt divisor_sum_of_powers(ll n, const function<ll(ll d, const vector<Factor> &)> &weight, Limits &limits) {
    limits.check_digits(0.30102 * (double)n - log10((double)n + 1) - 2);
    BigInt sum;
    for (ll d = 1; d * d <= n; d++) {
        if (n % d) continue;
        for (ll divisor : set<ll>{d, n / d})
            if (ll factor = weight(divisor, factorize(divisor, limits))) sum += big_pow(2, n / divisor, limits) * factor;
    }
    return sum;
}

static ll phi_of(ll d, const vector<Factor> &factors) {
    for (auto [p, e] : factors) d = d / p * (p - 1);
    return d;
}

static ll mu_of(ll, const vector<Factor> &factors) {
    ll result = 1;
    for (auto [p, e] : factors) result = e > 1 ? 0 : -result;
    return result;
}

// A000031, necklaces with n beads of 2 colors (MacMahon): https://oeis.org/A000031
static Num necklaces(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    return divisor_sum_of_powers(n.small(), phi_of, limits) / n.small();
}

// A000029, bracelets, which can be turned over: https://oeis.org/A000029
// The average of the necklaces and of those that a reflection keeps the same.
static Num bracelets(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    ll half = n.small() / 2;
    BigInt mirrored = n.is_odd() ? big_pow(2, half + 1, limits) : big_pow(2, half - 1, limits) * 3;
    return (necklaces(n, limits) + mirrored) / 2;
}

// A001037, irreducible polynomials over GF(2), or necklaces without a shorter period (Gauss): https://oeis.org/A001037
static Num irreducible_polynomials(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    return divisor_sum_of_powers(n.small(), mu_of, limits) / n.small();
}

// A000048, the same if the two colors may be swapped: https://oeis.org/A000048
// Only the odd divisors count, and the sum is halved (Fine, "Classes of periodic sequences", Illinois J. Math. 2, 1958).
static Num necklaces_with_swap(const Num &n, Limits &limits) {
    if (n.is_zero()) return 1;
    auto weight = [](ll d, const vector<Factor> &factors) { return d % 2 ? mu_of(d, factors) : 0; };
    return divisor_sum_of_powers(n.small(), weight, limits) / (2 * n.small());
}

// ---- trees ----

// sum of a[i] b[n - i step] for i step <= n, the coefficient of x^n in a(x^step) b(x)
static BigInt product_term(const Series &a, const Series &b, ll n, Limits &limits, ll step = 1) {
    SumOfProducts sum;
    for (ll i = 0; i * step <= n; i++) sum.add(a[i], b[n - i * step], limits);
    return sum.value();
}

// the same for a(x)^2, with half the work
static BigInt square_term(const Series &a, ll n, Limits &limits) {
    SumOfProducts sum;
    for (ll i = 0; 2 * i < n; i++) sum.add(a[i], a[n - i], limits);
    BigInt twice = sum.value() * 2;
    return n % 2 ? twice : twice + big_mul(a[n / 2], a[n / 2], limits);
}

static BigInt term_or_0(const Series &a, ll n, ll step) { return n % step ? BigInt() : a[n / step]; }  // of a(x^step)

// The Euler transform: how many multisets have a total size of n, if there are t[k] kinds of things of size k? Call
// set(k, t[k]) for k = 1, 2, ... in order. After set(k), the number for size k is there. n m(n) is the sum of s(k) m(n -
// k) for k from 1 to n, where s(k) is the sum of d t[d] over the divisors d of k.
class Multisets {
public:
    Multisets(ll largest, Limits &limits): limits(limits), sums(largest + 1) {}
    void set(ll k, const BigInt &kinds) {
        for (ll i = k; i < (ll)sums.size(); i += k) sums[i] += kinds * k;
        limits.tick(2 * (ll)sums.size() / k);
        SumOfProducts sum;
        for (ll i = 1; i <= k; i++) sum.add(sums[i], counts[k - i], limits);
        counts.push_back(sum.value() / k);
    }
    const BigInt &operator[](ll n) const { return counts[n]; }

private:
    Limits &limits;
    Series sums, counts{1};
};

// Rooted trees by number of nodes, up to n: a root, and a multiset of smaller trees (Cayley, Polya)
static Series rooted_trees(ll n, Limits &limits) {
    Series trees(n + 1);
    Multisets below(n, limits);
    for (ll i = 1; i <= n; i++) {
        trees[i] = below[i - 1];
        below.set(i, trees[i]);
    }
    return trees;
}

// A000081: https://oeis.org/A000081
static vector<Num> rooted_tree_counts(ll n, Limits &limits) { return to_nums(rooted_trees(n, limits)); }

// Otter: in any tree, the nodes, minus the edges, plus the edges whose two sides look the same, make 1, if those that
// look the same are counted once. So the unrooted trees are those rooted at a node, minus those rooted at an edge, plus
// those rooted at a symmetric edge. If r counts the possible sides of an edge, the last two are (r(x)^2 - r(x^2)) / 2.
static BigInt edge_term(const Series &sides, ll n, Limits &limits) {
    return (square_term(sides, n, limits) - term_or_0(sides, n, 2)) / 2;
}

// A000055: https://oeis.org/A000055
static vector<Num> trees(ll n, Limits &limits) {
    Series rooted = rooted_trees(n, limits);
    vector<Num> result{1};
    for (ll i = 1; i <= n; i++) result.push_back(rooted[i] - edge_term(rooted, i, limits));
    return result;
}

// A000014, trees without a node of degree 2 (Harary and Prins): https://oeis.org/A000014
// The side of an edge is a node with any multiset of sides below it, except for exactly one. A node as the root can have
// any multiset of them, except for two.
static vector<Num> series_reduced_trees(ll n, Limits &limits) {
    Series sides(n + 1);
    Multisets below(n, limits);
    vector<Num> result{0};
    for (ll i = 1; i <= n; i++) {
        sides[i] = below[i - 1] - sides[i - 1];
        below.set(i, sides[i]);
        BigInt two = (square_term(sides, i - 1, limits) + term_or_0(sides, i - 1, 2)) / 2;
        result.push_back(below[i - 1] - two - edge_term(sides, i, limits));
    }
    return result;
}

// A000602, trees with n nodes of degree at most 4, the alkanes: https://oeis.org/A000602
// "branches" counts the empty tree too, so a node always has 3 branches below it, or 4 if it is the root. Polya's
// formulas for multisets of 3 and 4 are (b^3 + 3 b b2 + 2 b3) / 6 and (b^4 + 6 b^2 b2 + 3 b2^2 + 8 b b3 + 6 b4) / 24,
// with bk = b(x^k).
static vector<Num> quartic_trees(ll n, Limits &limits) {
    Series branches{1}, squares, thirds, paired;  // b, b^2, b(x^3), b(x^2)
    vector<Num> result{1};
    for (ll i = 1; i <= n; i++) {
        const ll m = i - 1;  // nodes without the root
        squares.push_back(square_term(branches, m, limits));
        paired.push_back(term_or_0(branches, m, 2));
        thirds.push_back(term_or_0(branches, m, 3));
        BigInt with_pair = product_term(branches, branches, m, limits, 2);
        BigInt three = product_term(branches, squares, m, limits);
        branches.push_back((three + with_pair * 3 + thirds[m] * 2) / 6);
        BigInt four = square_term(squares, m, limits) + product_term(branches, squares, m, limits, 2) * 6 +
                      square_term(paired, m, limits) * 3 + product_term(branches, branches, m, limits, 3) * 8 +
                      term_or_0(branches, m, 4) * 6;
        // the sides of an edge can't be empty: take the empty one out again
        Series sides = branches;
        sides[0] = BigInt();
        result.push_back(four / 24 - edge_term(sides, i, limits));
    }
    return result;
}

// A001190, Wedderburn-Etherington numbers, binary trees with n leaves: https://oeis.org/A001190
// Two subtrees without order: w = x + (w(x)^2 + w(x^2)) / 2
static vector<Num> binary_trees(ll n, Limits &limits) {
    Series w{0, 1};
    for (ll i = 2; i <= n; i++) {
        w.emplace_back();  // w[0] is 0, so it isn't used yet
        w[i] = (square_term(w, i, limits) + term_or_0(w, i, 2)) / 2;
    }
    w.resize(n + 1);
    return to_nums(w);
}

// A005588, trees that can be hung up at some node so that they are binary, with height n: https://oeis.org/A005588 These
// are the trees with degrees up to 3 in which a node of degree 1 or 2 has distance n to the farthest node. In a tree with
// the radius r, that distance is r + (the distance d to the center). So for each r and each kind of center (a node or an
// edge) this takes all trees, minus those where every node at distance d = n - r from the center has degree 3.
class HangingTrees {
public:
    explicit HangingTrees(Limits &limits): limits(limits) {}
    BigInt count(ll n) {
        BigInt sum;
        for (ll r = (n + 1) / 2; r <= n; r++) {
            const ll d = n - r;
            sum += around_node(r, -1, true) - around_node(r, d - 1, d > 0);
            if (d < r) sum += around_edge(r, -1) - around_edge(r, d);
        }
        return sum;
    }

private:
    // Trees that hang from an edge, with height at most h, where all nodes at depth d have two subtrees; any trees for d
    // = -1
    const BigInt &hanging(ll h, ll d) {
        auto [place, is_new] = known.try_emplace({h, d});
        if (!is_new || h < 0) return place->second;
        BigInt below = d < 0 ? hanging(h - 1, -1) : hanging(h - 1, d - 1);  // d = 0: the subtrees are any trees
        BigInt result = big_mul(below, below + BigInt(1), limits) / 2;
        if (d != 0) result += below + BigInt(1);
        return known[{h, d}] = result;
    }
    // the center is a node, with 2 or 3 subtrees up to height r - 1, and at least two of that height
    BigInt around_node(ll r, ll d, bool two_are_enough) {
        BigInt lower = hanging(r - 2, d), high = hanging(r - 1, d) - lower;
        BigInt pairs = big_mul(high, high + BigInt(1), limits) / 2;
        BigInt result = big_mul(pairs, lower, limits) + big_mul(pairs, high + BigInt(2), limits) / 3;
        return two_are_enough ? result + pairs : result;
    }
    // the center is an edge, with a tree of height r - 1 on both sides
    BigInt around_edge(ll r, ll d) {
        BigInt high = hanging(r - 1, d) - hanging(r - 2, d);
        return big_mul(high, high + BigInt(1), limits) / 2;
    }
    Limits &limits;
    map<pair<ll, ll>, BigInt> known;
};

// a guess for the number of digits of a sequence where they double from one term to the next, for an early stop
static double doubling_digits(const Num &n, double factor) {
    return n < Num(60) ? factor * pow(2, (double)n.small()) : 1e18;
}

static Num hanging_binary_trees(const Num &n, Limits &limits) {
    limits.check_digits(doubling_digits(n, 0.19) - 10);
    return HangingTrees(limits).count(n.small());
}

// ---- graphs ----

// Polya and Harary: the graphs with n nodes up to relabeling are the average, over all n! permutations of the nodes, of
// the graphs that a permutation keeps. That is 2 to the power of its cycles of pairs of nodes: gcd(r, s) for two cycles
// of lengths r and s, and floor(r / 2) inside one. With directions it is twice the gcd, and r - 1.
//
// Going through every set of cycle lengths gets slow from about 70 nodes on. So it chooses the cycles from the longest to
// the shortest, and merges the choices that make no difference for the shorter ones: those with as many nodes, and the
// same sum of gcd(r, s) over their cycles r, for each length s that is still possible. The fixed nodes (cycles of length
// 1) come last, so one calculation gives all terms up to the largest n.
class GraphCounter {
public:
    enum Kind { Undirected, Directed, WithLoops };  // the last is undirected, with an edge from a node to itself or not
    GraphCounter(ll largest, Kind kind, Limits &limits)
        : largest(largest), arrows(kind == Directed ? 2 : 1), loops(kind == WithLoops), limits(limits),
          all(product_range(1, largest, limits)) {}

    Series count() {
        States states;
        states[key_of(0, vector<ll>(largest + 2), largest)][0] = all;
        for (ll r = largest; r >= 2; r--) states = add_cycles(states, r);
        // for each n, the permutations by the exponent of 2, still times all / n!
        vector<map<ll, BigInt>> totals(largest + 1);
        for (auto &[key, weights] : states) {
            const ll moved = key[0], cycles = key[1];
            for (ll n = moved; n <= largest; n++) {
                const ll fixed = n - moved, more = arrows * (fixed * cycles + fixed * (fixed - 1) / 2) + loops * fixed;
                const BigInt orders = product_range(1, fixed, limits);
                for (auto &[exponent, weight] : weights) totals[n][exponent + more] += weight * (all / orders);
                limits.tick(20 * (ll)weights.size());
            }
        }
        Series counts;
        for (const auto &by_exponent : totals) {
            BigInt sum;  // Horner's method, from the highest power of 2
            ll last = by_exponent.empty() ? 0 : by_exponent.rbegin()->first;
            for (auto it = by_exponent.rbegin(); it != by_exponent.rend(); ++it) {
                sum = big_mul(sum, big_pow(2, last - it->first, limits), limits) + it->second;
                last = it->first;
            }
            counts.push_back(big_mul(sum, big_pow(2, last, limits), limits) / (all * all));
        }
        return counts;
    }

private:
    // {nodes used, sum of gcd(r, 1), sum of gcd(r, 2), ...} -> {exponent of 2 -> all / (the product of r^m m!)}, where m
    // is how often the length r was used
    using States = map<vector<ll>, map<ll, BigInt>>;

    // gcds[s] is the sum of gcd(r, s). It keeps those for the lengths up to "longest" that there is still room for.
    vector<ll> key_of(ll used, const vector<ll> &gcds, ll longest) const {
        vector<ll> key{used};
        for (ll s = 1; s <= max(min(longest, largest - used), 1LL); s++) key.push_back(gcds[s]);
        return key;
    }

    States add_cycles(const States &states, ll r) {
        States next;
        const ll inside = (arrows == 2 ? r - 1 : r / 2) + loops;  // the cycles of pairs, and of loops, within one cycle
        for (auto &[key, weights] : states) {
            const ll used = key[0];
            vector<ll> gcds(largest + 2);  // a key has gcds[1] even if there are no nodes
            for (size_t s = 1; s < key.size(); s++) gcds[s] = key[s];
            BigInt divisor = 1;
            ll exponent = 0;
            for (ll m = 0; used + m * r <= largest; m++) {
                if (m > 0) {
                    divisor *= r * m;
                    exponent += inside + arrows * gcds[r];  // gcds[r] has the m - 1 other cycles of this length in it
                    for (ll s = 1; s <= r; s++) gcds[s] += gcd(r, s);
                }
                map<ll, BigInt> &merged = next[key_of(used + m * r, gcds, r - 1)];
                for (auto &[before, weight] : weights) merged[before + exponent] += m ? weight / divisor : weight;
                limits.tick(20 * (ll)weights.size());
            }
        }
        return next;
    }

    ll largest, arrows, loops;  // arrows between two nodes, and loops at each
    Limits &limits;
    BigInt all;  // largest!
};

// A000088: https://oeis.org/A000088
static vector<Num> graphs(ll n, Limits &limits) { return to_nums(GraphCounter(n, GraphCounter::Undirected, limits).count()); }

// A000273: https://oeis.org/A000273
static vector<Num> directed_graphs(ll n, Limits &limits) { return to_nums(GraphCounter(n, GraphCounter::Directed, limits).count()); }

// A000666, symmetric relations, which are graphs where nodes can have loops: https://oeis.org/A000666
static vector<Num> graphs_with_loops(ll n, Limits &limits) {
    return to_nums(GraphCounter(n, GraphCounter::WithLoops, limits).count());
}

// A000250, half of these: https://oeis.org/A000250
static vector<Num> half_graphs_with_loops(ll n, Limits &limits) {
    vector<Num> counts = graphs_with_loops(n, limits);
    counts.erase(counts.begin());  // its offset is 1
    for (Num &count : counts) count = count / 2;
    return counts;
}

// A001349, connected graphs: https://oeis.org/A001349
// All graphs are multisets of connected ones, so this turns the formula of Multisets around.
static vector<Num> connected_graphs(ll n, Limits &limits) {
    Series all = GraphCounter(n, GraphCounter::Undirected, limits).count(), sums(n + 1);
    vector<Num> result{1};
    for (ll i = 1; i <= n; i++) {
        BigInt sum = all[i] * i;
        for (ll k = 1; k < i; k++) sum -= big_mul(sums[k], all[i - k], limits);
        sums[i] = sum;
        for (ll d = 1; d < i; d++)
            if (i % d == 0) sum -= (result[d] * d).to_big();
        result.push_back(sum / i);
    }
    return result;
}

// A000612, functions of n switches up to their order, halved: https://oeis.org/A000612
// The average again, over the permutations of n switches, of 2 to the power of the cycles on the 2^n settings. The t-th
// power of a permutation keeps 2^(sum of gcd(r, t)) settings, and the number of cycles is the average of that over t
// (Burnside).
static Num switching_functions(const Num &n, Limits &limits) {
    limits.check_digits(doubling_digits(n, 0.30102) - 100);
    map<ll, BigInt, greater<ll>> by_cycles;  // the number of cycles, and how many permutations have it
    vector<ll> lengths;
    auto choose = [&](auto &self, ll left, ll longest, const BigInt &permutations) -> void {
        if (left == 0) {
            ll period = 1, sum = 0;
            for (ll r : lengths) period = lcm(period, r);
            for (ll t = 0; t < period; t++) {
                ll exponent = 0;
                for (ll r : lengths) exponent += gcd(r, t);
                sum += 1LL << exponent;
            }
            limits.tick(10 * period);
            by_cycles[sum / period] += permutations;
            return;
        }
        for (ll r = min(left, longest); r >= 1; r--) {
            BigInt rest = permutations;
            const size_t before = lengths.size();
            for (ll m = 1; m * r <= left; m++) {
                rest /= r * m;
                lengths.push_back(r);
                if (r > 1 || m == left) self(self, left - m * r, r - 1, rest);
            }
            lengths.resize(before);
        }
    };
    const BigInt all = product_range(1, n.small(), limits);
    choose(choose, n.small(), n.small(), all);
    BigInt sum;
    ll exponent = by_cycles.begin()->first;
    for (auto &[cycles, permutations] : by_cycles) {
        sum = big_mul(sum, big_pow(2, exponent - cycles, limits), limits) + permutations;
        exponent = cycles;
    }
    return big_mul(sum, big_pow(2, exponent - 1, limits), limits) / all;
}

// ---- simple groups ----

// a product that stays at LARGE when it gets too large
static constexpr i128 LARGE = (i128)1 << 120;
static i128 times(i128 a, i128 b) { return b != 0 && a > LARGE / b ? LARGE : a * b; }
static i128 to_power(i128 q, int e) {
    i128 result = 1;
    while (e--) result = times(result, q);
    return result;
}

// Orders of the noncyclic simple groups up to a bound, by their classification: the alternating groups, the groups of Lie
// type, and the 26 sporadic groups (Conway et al., ATLAS of Finite Groups, tables 5 and 6). E6, 2E6, E7, E8 and three
// sporadic groups are left out, because they are larger than MOST.
static constexpr i128 MOST = (i128)7 * 10000000000 * 1000000000000;  // 7 * 10^22

static vector<i128> simple_group_orders(i128 bound, Limits &limits) {
    vector<i128> orders{17971200};  // the Tits group
    for (ll order : {7920LL, 95040LL, 175560LL, 443520LL, 604800LL, 10200960LL, 44352000LL, 50232960LL, 244823040LL, 898128000LL,
                     4030387200LL, 145926144000LL, 448345497600LL, 460815505920LL, 495766656000LL, 42305421312000LL,
                     64561751654400LL, 273030912000000LL, 51765179004000000LL, 90745943887872000LL, 4089470473293004800LL,
                     4157776806543360000LL})
        orders.push_back(order);
    orders.push_back((i128)86775571046077562 * 1000 + 880);  // J4
    i128 alternating = 60;
    for (int n = 5; alternating <= bound; n++, alternating *= n) orders.push_back(alternating);

    auto add = [&](i128 order, i128 divisor) {  // false if it is too large, and so are all that come after it
        if (order == LARGE || order / divisor > bound) return false;
        orders.push_back(order / divisor);
        return true;
    };
    // the smallest group for q has order q (q^2 - 1) / 2, or without the 1/2 for even q
    const ll largest_q = (ll)cbrt(2.0 * (double)bound) + 2;
    vector<ll> prime_powers;
    for (ll p : primes_up_to(largest_q, limits))
        for (ll q = p; q <= largest_q; q *= p) prime_powers.push_back(q);
    for (ll q : prime_powers) {
        limits.tick(200);
        const i128 q2 = (i128)q * q;
        // A_(n-1)(q) = L_n(q) and 2A_(n-1)(q) = U_n(q)
        for (int n = 2; ; n++) {
            i128 linear = to_power(q, n * (n - 1) / 2);
            for (int i = 2; i <= n; i++) linear = times(linear, to_power(q, i) - 1);
            if (n == 2 && q <= 3) continue;  // these two aren't simple
            if (!add(linear, gcd((ll)n, q - 1))) break;
        }
        for (int n = 3; ; n++) {
            i128 unitary = to_power(q, n * (n - 1) / 2);
            for (int i = 2; i <= n; i++) unitary = times(unitary, to_power(q, i) - (i % 2 ? -1 : 1));
            if (n == 3 && q == 2) continue;
            if (!add(unitary, gcd((ll)n, q + 1))) break;
        }
        // B_n(q) and C_n(q) have the same order
        for (int n = 2; ; n++) {
            i128 symplectic = to_power(q, n * n);
            for (int i = 1; i <= n; i++) symplectic = times(symplectic, to_power(q, 2 * i) - 1);
            if (n == 2 && q == 2) continue;
            if (!add(symplectic, gcd(2LL, q - 1))) break;
        }
        // D_n(q) and 2D_n(q)
        for (int sign : {1, -1}) {
            for (int n = 4; ; n++) {
                const i128 middle = to_power(q, n) - sign;
                i128 orthogonal = times(to_power(q, n * (n - 1)), middle);
                for (int i = 1; i < n; i++) orthogonal = times(orthogonal, to_power(q, 2 * i) - 1);
                if (!add(orthogonal, gcd(4LL, (ll)(middle % 4)))) break;
            }
        }
        auto product = [&](int power, initializer_list<i128> factors) {
            i128 order = to_power(q, power);
            for (i128 factor : factors) order = times(order, factor);
            return order;
        };
        const i128 q3 = to_power(q, 3), q4 = to_power(q, 4), q6 = to_power(q, 6);
        const i128 q8 = to_power(q, 8), q12 = to_power(q, 12);
        if (q > 2) add(product(6, {q6 - 1, q2 - 1}), 1);                       // G2(q)
        add(product(12, {q8 + q4 + 1, q6 - 1, q2 - 1}), 1);                    // 3D4(q)
        add(product(24, {q12 - 1, q8 - 1, q6 - 1, q2 - 1}), 1);                // F4(q)
        const Factor base = factorize(q, limits)[0];
        if (base.exponent % 2 == 0 || base.exponent == 1) continue;
        if (base.prime == 2) add(product(2, {q2 + 1, q - 1}), 1);                      // Suzuki groups
        if (base.prime == 2) add(product(12, {q6 + 1, q4 - 1, q3 + 1, q - 1}), 1);  // Ree groups 2F4(q)
        if (base.prime == 3) add(product(3, {q3 + 1, q - 1}), 1);                      // Ree groups 2G2(q)
    }
    sort(orders.begin(), orders.end());
    orders.erase(unique(orders.begin(), orders.end()), orders.end());
    while (orders.back() > bound) orders.pop_back();
    return orders;
}

// A001034: https://oeis.org/A001034
static Num simple_group_order(const Num &n, Limits &limits) {
    // most have order p (p^2 - 1) / 2 for a prime p
    double prime = (double)n.small() * log((double)n.small() + 10) + 10;
    for (i128 bound = (i128)(prime * prime * prime / 2);; bound *= 2) {
        if (bound > MOST) throw EvalError(Failure::Internal, "the list of simple groups isn't complete here");
        vector<i128> orders = simple_group_orders(bound, limits);
        if ((ll)orders.size() >= n.small()) return to_num(orders[n.small() - 1]);
    }
}

vector<NativeSequence> structure_counts() {
    return {
        {31, 0, ANY_64_BIT, necklaces,
         "The average number of colorings that a rotation keeps: a sum of phi(d) 2^(n/d) over the divisors d of n."},
        {29, 0, ANY_64_BIT, bracelets, "The average number of colorings that a rotation or reflection keeps."},
        {1037, 0, ANY_64_BIT, irreducible_polynomials,
         "Gauss: a sum of mu(d) 2^(n/d) over the divisors d of n, divided by n."},
        {48, 0, ANY_64_BIT, necklaces_with_swap, "A sum of mu(d) 2^(n/d) over the odd divisors d of n, divided by 2n."},
        from_list(81, 0, 2500, rooted_tree_counts,
                 "A root with any multiset of smaller trees below it, counted size by size with the Euler transform."),
        from_list(55, 0, 2500, trees,
                 "Counts rooted trees, then uses Otter's formula: those rooted at a node, minus those rooted at an edge"
                 " without symmetry."),
        from_list(14, 0, 2500, series_reduced_trees,
                 "Counts rooted trees without a node of degree 2, then uses Otter's formula to remove the root."),
        from_list(602, 0, 1500, quartic_trees,
                 "Counts rooted trees with Polya's formula for up to 4 branches, then uses Otter's formula to remove "
                 "the root."),
        from_list(1190, 0, 3000, binary_trees,
                 "Every tree is a pair of smaller ones without order, counted by the number of leaves."),
        {5588, 1, nullopt, hanging_binary_trees,
         "Goes through the possible centers of the tree, and leaves out the trees where every node at the right "
         "distance has degree 3."},
        from_list(88, 0, 90, graphs,
                 "Polya's method: the average number of graphs that a permutation of the nodes keeps, for every set of "
                 "cycle lengths."),
        from_list(250, 1, 90, half_graphs_with_loops,
                  "Counts the relations that each permutation of the nodes keeps, for all cycle lengths together."),
        from_list(666, 0, 90, graphs_with_loops,
                  "Counts the relations that each permutation of the nodes keeps, for all cycle lengths together."),
        from_list(273, 0, 85, directed_graphs,
                 "Polya's method: the average number of graphs that a permutation of the nodes keeps, for every set of "
                 "cycle lengths."),
        from_list(1349, 0, 90, connected_graphs,
                 "Counts all graphs with Polya's method, then removes those made of several connected parts."),
        {612, 0, nullopt, switching_functions,
         "Polya's method: the average number of functions that a permutation of the switches keeps, for every set of "
         "cycle lengths."},
        {1034, 1, 1000000, simple_group_order,
         "Lists the orders of all simple groups up to a bound, from their classification, and takes the n-th."},
    };
}
