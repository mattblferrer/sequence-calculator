// How long the cycles of cellular automata are, on a ring of n cells. For additive ones, a state is a polynomial modulo x^n - 1,
// with coefficients modulo m, and a step multiplies it by T = 1/x + c + x. See O. Martin, A. M. Odlyzko and S. Wolfram,
// Algebraic properties of cellular automata, Comm. Math. Physics 93 (1984), which has the tables that these are from.

#include <map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using u128 = unsigned __int128;
using Factors = map<ll, int>;  // prime -> exponent

// polynomials modulo x^n - 1 with coefficients modulo m
struct Ring {
    ll n, m;
    Limits &limits;
    using Element = vector<int>;

    Element constant(int value) const {
        Element e(n);
        e[0] = (int)(value % m);
        return e;
    }
    Element rule(int middle) const {  // 1/x + middle + x
        Element e = constant(middle);
        e[1 % n]++, e[n - 1]++;
        for (int &c : e) c %= (int)m;
        return e;
    }
    Element add(const Element &a, const Element &b) const {
        Element sum(n);
        for (ll i = 0; i < n; i++) sum[i] = (int)((a[i] + b[i]) % m);
        return sum;
    }
    Element multiply(const Element &a, const Element &b) const {
        vector<int> sums(2 * n);  // each is at most n m^2
        for (ll i = 0; i < n; i++)
            if (a[i])
                for (ll j = 0; j < n; j++) sums[i + j] += a[i] * b[j];
        Element product(n);
        for (ll i = 0; i < n; i++) product[i] = (int)((sums[i] + sums[i + n]) % m);
        limits.tick(n * n / 4);
        return product;
    }
};

// Pairs a + b y of ring elements, where y^2 = T y + 1. Multiplying by y is a step of the automaton that also adds the
// state before the last one: (a, b) becomes (b, a + T b).
struct SecondOrder {
    Ring ring;
    Ring::Element rule;
    using Element = pair<Ring::Element, Ring::Element>;

    Element multiply(const Element &x, const Element &y) const {
        const Ring::Element high = ring.multiply(x.second, y.second);
        return {ring.add(ring.multiply(x.first, y.first), high),
                ring.add(ring.add(ring.multiply(x.first, y.second), ring.multiply(x.second, y.first)), ring.multiply(high, rule))};
    }
};

template <class Structure, class Element>
Element power_of(const Structure &structure, Element base, u128 exponent, Element result) {  // result * base^exponent
    for (; exponent > 0; exponent /= 2) {
        if (exponent % 2) result = structure.multiply(result, base);
        if (exponent > 1) base = structure.multiply(base, base);
    }
    return result;
}

u128 product_of_factors(const Factors &factors) {
    u128 product = 1;
    for (auto [p, exponent] : factors)
        for (int i = 0; i < exponent; i++) product *= p;
    return product;
}

// The least k > 0 with start * step^k = start, from the factors of any such k: takes away primes for as long as it holds
template <class Structure, class Element>
Factors least_period(const Structure &structure, const Element &start, const Element &step, Factors factors) {
    if (power_of(structure, step, product_of_factors(factors), start) != start)
        throw EvalError(Failure::Internal, "the period of the automaton isn't among the expected ones");
    for (auto &[p, exponent] : factors)
        while (exponent > 0) {
            exponent--;
            if (power_of(structure, step, product_of_factors(factors), start) == start) continue;
            exponent++;
            break;
        }
    return factors;
}

struct Frobenius {
    int repeats;  // the exponent of p in n
    int order;    // the least s > 0 where p^s is 1 or -1 modulo the rest of n
    ll power;     // p^s
};

// With p^s as here and q the power of p in n, T(x)^(q p^s) = T(x^(q p^s)) = T(x^q) = T(x)^q modulo p, because T is the
// same for x and 1/x.
Frobenius frobenius(ll n, ll p) {
    Frobenius f{0, 1, p};
    for (; n % p == 0; n /= p) f.repeats++;
    while ((f.power - 1) % n != 0 && (f.power + 1) % n != 0) {
        if (f.power > LLONG_MAX / 2 / p) throw EvalError(Failure::NotAvailable, "the period is too long to factor");
        f.power *= p, f.order++;
    }
    return f;
}

void multiply_in(Factors &factors, ll number, Limits &limits) {
    for (auto [p, exponent] : factorize(number, limits)) factors[p] += exponent;
}

// The period of a single cell after it reached a cycle. All other cycles have a length that divides it (Lemma 3.4 there).
Factors cell_period(const Ring &ring, ll prime, int middle) {
    const Frobenius f = frobenius(ring.n, prime);
    Factors factors{{prime, f.repeats}};
    multiply_in(factors, f.power - 1, ring.limits);
    for (ll m = ring.m; m > prime; m /= prime) factors[prime]++;  // if a = b modulo p, then a^p = b^p modulo p^2
    const Ring::Element rule = ring.rule(middle);
    const Ring::Element on_cycle = power_of(ring, rule, 4 * ring.n, ring.constant(1));
    return least_period(ring, on_cycle, rule, factors);
}

Num as_num(const Factors &factors) { return to_num((i128)product_of_factors(factors)); }

NativeSequence period_on_ring(int id, ll offset, ll largest, ll prime, ll modulus, int middle) {
    const string rule = middle == 0 ? "the two neighbors" : middle == 1 ? "a cell and its neighbors"
                        : "the two neighbors and " + std::to_string(middle) + " times the cell";
    return {.id = id, .offset = offset, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) {
                return as_num(cell_period(Ring{n.small(), modulus, limits}, prime, middle));
            },
            .method = "The rule adds " + rule + " modulo " + std::to_string(modulus) + ", so its states are polynomials. The "
                      "period divides a known number, and this finds the smallest divisor by taking away primes."};
}

// A085596, the same for Rule 150 plus the state two steps before, modulo 2: https://oeis.org/A085596
// Modulo 2, y + 1/y = T. So y^(p^s) is y or 1/y where n is odd, and the period divides 4^s - 1. Every 2 in n doubles it,
// and a double root does once more.
Num second_order_period(const Num &size, Limits &limits) {
    const ll n = size.small();
    const Frobenius f = frobenius(n, 2);
    Factors factors{{2, f.repeats + 1}};
    multiply_in(factors, f.power - 1, limits);
    multiply_in(factors, f.power + 1, limits);
    const Ring ring{n, 2, limits};
    const SecondOrder pairs{ring, ring.rule(1)};
    const SecondOrder::Element one{ring.constant(1), ring.constant(0)}, step{ring.constant(0), ring.constant(1)};
    return as_num(least_period(pairs, one, step, factors));
}

// ---- all cycles of Rule 90 ----

using Polynomial = vector<char>;  // modulo 2, the constant term first

ll degree(const Polynomial &a) {
    ll d = (ll)a.size() - 1;
    while (d >= 0 && !a[d]) d--;
    return d;
}

ll degree_of_gcd(Polynomial a, Polynomial b, Limits &limits) {
    ll d = degree(a), e = degree(b);
    while (e >= 0) {
        for (; d >= e; d = degree(a)) {
            for (ll i = 0; i <= e; i++) a[d - e + i] ^= b[i];
            limits.tick(e + 1);
        }
        swap(a, b), swap(d, e);
    }
    return d;
}

// A083843, the number of cycles of Rule 90 on a ring of n cells: https://oeis.org/A083843
// A state v comes back after d steps if (T^d - 1) v = 0 modulo x^n - 1. The number of such v is 2 to the degree of
// gcd(T^d - 1, x^n - 1). Without those that come back earlier, d of them make one cycle.
Num cycles_of_rule_90(const Num &size, Limits &limits) {
    const ll n = size.small();
    const Ring ring{n, 2, limits};
    const Ring::Element rule = ring.rule(0);
    Polynomial whole(n + 1);
    whole[0] = whole[n] = 1;
    vector<ll> divisors{1};
    for (auto [p, exponent] : cell_period(ring, 2, 0)) {
        const size_t before = divisors.size();
        for (size_t i = 0; i < before * exponent; i++) divisors.push_back(divisors[divisors.size() - before] * p);
    }
    sort(divisors.begin(), divisors.end());
    vector<Num> states;  // those with exactly this period
    Num cycles = 0;
    for (size_t i = 0; i < divisors.size(); i++) {
        const Ring::Element change = ring.add(power_of(ring, rule, divisors[i], ring.constant(1)), ring.constant(1));
        Num count = Num(big_pow(2, degree_of_gcd(whole, Polynomial(change.begin(), change.end()), limits), limits));
        for (size_t j = 0; j < i; j++)
            if (divisors[i] % divisors[j] == 0) count = count - states[j];
        limits.tick((ll)i);
        states.push_back(count);
        cycles = cycles + count / divisors[i];
    }
    return cycles;
}

// A086839, the steps until Rule 90 has reversed any row of 2n cells, with OFF cells around it: https://oeis.org/A086839
// Such a row is part of a ring of 2N cells, N = 2n + 1, with its mirror image on the other side. Let m be the period on a
// ring of N cells, which is odd. Then the row comes back after 2m steps, but not after m, and all periods of the row divide
// 2m. The reversal is a power of the rule that isn't the identity and gives it when done twice, so it is the m-th.
Num steps_to_reverse(const Num &n, Limits &limits) {
    return as_num(cell_period(Ring{2 * n.small() + 1, 2, limits}, 2, 0));
}

// A334512, the same as "cell_period" for Rule 105, the complement of Rule 150: https://oeis.org/A334512
// A step is s -> T s + J, where J has all cells ON, and T J = J, as each cell adds up three. So k steps make T^k s + k J.
// That is s again if T^k s = s for even k, or T^k s = s + J for odd k. The latter needs T^(2k) s = s.
Num period_of_rule_105(const Num &size, Limits &limits) {
    const Ring ring{size.small(), 2, limits};
    const u128 period = product_of_factors(cell_period(ring, 2, 1));
    if (period % 2) return to_num((i128)period * 2);
    if (period % 4 == 0) return to_num((i128)period);
    const Ring::Element rule = ring.rule(1), on_cycle = power_of(ring, rule, 4 * ring.n, ring.constant(1));
    const Ring::Element half = power_of(ring, rule, period / 2, on_cycle), change = ring.add(half, on_cycle);
    const bool all_on = count(change.begin(), change.end(), 1) == ring.n;
    return to_num((i128)(all_on ? period / 2 : period));
}

// ---- other rules, step by step ----

// Rule numbers as in elementary_automata.cpp, on a ring of n cells. Each word has 64 of them.
class RingOfCells {
public:
    RingOfCells(int rule, ll n, Limits &limits): rule(rule), n(n), limits(&limits), cells((n + 63) / 64) { cells[0] = 1; }
    bool operator==(const RingOfCells &other) const { return cells == other.cells; }

    void next() {
        const size_t words = cells.size();
        const int top = (int)((n - 1) % 64);  // where the last cell is in the last word
        const uint64_t first = cells[0], last = cells[words - 1] >> top & 1;
        uint64_t before = last;  // the cell on the right of this word, in its lowest bit
        for (size_t i = 0; i < words; i++) {
            const uint64_t middle = cells[i], right = middle << 1 | before;
            const uint64_t left = i + 1 < words ? middle >> 1 | cells[i + 1] << 63 : middle >> 1 | (first & 1) << top;
            uint64_t result = 0;
            for (int k = 0; k < 8; k++)
                if (rule >> k & 1) result |= (k & 4 ? left : ~left) & (k & 2 ? middle : ~middle) & (k & 1 ? right : ~right);
            before = middle >> 63;
            cells[i] = i + 1 < words || top == 63 ? result : result & ((uint64_t(2) << top) - 1);
        }
        limits->tick((ll)words * 4);
    }

private:
    int rule;
    ll n;
    Limits *limits;  // a pointer, so that rings can be assigned
    vector<uint64_t> cells;
};

// The same in one number, for up to 127 cells, because some periods there are longer than 2^29. The rule is a sum modulo 2 of
// products of the three cells, such as left + middle + middle right.
class SmallRing {
public:
    SmallRing(int rule, ll n): n((int)n), all(((u128)1 << n) - 1) {
        for (int product = 0; product < 8; product++) {
            int used = 0;  // the coefficient is the sum of the rule for all parts of the product
            for (int part = 0; part < 8; part++)
                if ((part & product) == part) used ^= rule >> part & 1;
            masks[product] = used ? all : 0;
        }
    }
    bool operator==(const SmallRing &other) const { return cells == other.cells; }
    void next() {
        const u128 middle = cells, right = (middle << 1 | middle >> (n - 1)) & all, left = middle >> 1 | (middle & 1) << (n - 1);
        const u128 both = middle & right;
        cells = masks[0] ^ (masks[1] & right) ^ (masks[2] & middle) ^ (masks[3] & both) ^
                (left & (masks[4] ^ (masks[5] & right) ^ (masks[6] & middle) ^ (masks[7] & both)));
    }

private:
    int n;
    u128 all, cells = 1, masks[8];
};

Num period_on_small_ring(int rule, ll n, Limits &limits) {
    SmallRing ring(rule, n), compared = ring;
    for (ll period = 1, until = 1;; period++) {
        ring.next();
        if (ring == compared) return period;
        if (period % 1024 == 0) limits.tick(4096);
        if (period == until) compared = ring, period = 0, until *= 2;
    }
}

// Compares every state with one that is moved on after 1, 2, 4, 8, ... more steps (Brent).
Num period_from_one_cell(int rule, ll n, Limits &limits) {
    if (n < 128) return period_on_small_ring(rule, n, limits);
    RingOfCells ring(rule, n, limits), compared = ring;
    for (ll period = 1, until = 1;; period++) {
        ring.next();
        if (ring == compared) return period;
        if (period == until) compared = ring, period = 0, until *= 2;
    }
}

// How many steps are there before the cycle? A second ring that is ahead by one period is the same from there on.
Num steps_before_cycle(int rule, ll n, Limits &limits) {
    const ll period = period_from_one_cell(rule, n, limits).small();
    RingOfCells ring(rule, n, limits), ahead = ring;
    for (ll i = 0; i < period; i++) ahead.next();
    for (ll steps = 0;; steps++, ring.next(), ahead.next())
        if (ring == ahead) return steps;
}

// Rule 26 on a ring: https://oeis.org/A334504. With an even n, the ON cells of a step are all in even or all in odd places, as
// a cell only turns ON next to one of them. Without two in a row, Rule 26 is the same as Rule 90. The others are short.
Num period_of_rule_26(const Num &size, Limits &limits) {
    if (size.is_odd()) return period_from_one_cell(26, size.small(), limits);
    return as_num(cell_period(Ring{size.small(), 2, limits}, 2, 0));
}

NativeSequence simulated_period(int id, int rule, ll largest) {
    return {.id = id, .offset = 1, .largest = largest,
            .compute = [=](const Num &n, Limits &limits) { return period_from_one_cell(rule, n.small(), limits); },
            .method = "Runs Rule " + std::to_string(rule) + " on a ring of cells, 64 at a time, until the same state comes back."};
}

}  // namespace

vector<NativeSequence> automaton_cycles() {
    // The largest n are those where p^s - 1 fits in 64 bits for all sizes up to there, see "frobenius".
    return {
        period_on_ring(85587, 1, 130, 2, 2, 0),
        period_on_ring(85589, 3, 82, 3, 3, 0),
        period_on_ring(85590, 3, 82, 3, 3, 1),
        period_on_ring(85591, 3, 82, 3, 3, 2),
        period_on_ring(85592, 3, 130, 2, 4, 0),
        period_on_ring(85593, 3, 130, 2, 4, 1),
        period_on_ring(85595, 3, 130, 2, 4, 3),
        {85596, 3, 130, second_order_period,
         "Adds Rule 150 and the state two steps before, modulo 2, as pairs of polynomials. The period divides a known number, "
         "and this finds the smallest divisor by taking away primes."},
        {83843, 3, 130, cycles_of_rule_90,
         "For every divisor d of the longest period, counts the states that come back after d steps with a greatest common "
         "divisor of polynomials modulo 2."},
        {334512, 1, 82, period_of_rule_105,
         "Rule 105 is the complement of Rule 150. The period of that divides a known number, and this finds the smallest divisor by "
         "taking away primes."},
        // https://oeis.org/A180001, and the same for other rules
        simulated_period(180001, 110, 1000),
        simulated_period(174444, 22, 200),
        simulated_period(334501, 190, 1000),
        {334504, 1, 130, period_of_rule_26,
         "For an even n, the period of Rule 90, from polynomials modulo 2. Else runs Rule 26 on a ring of cells, 64 at a time, until "
         "the same state comes back."},
        simulated_period(334506, 161, 130),
        simulated_period(334507, 122, 1000),
        simulated_period(334509, 41, 100),
        simulated_period(334510, 73, 100),
        simulated_period(334511, 9, 100),
        simulated_period(334513, 25, 100),
        simulated_period(334514, 107, 100),
        // https://oeis.org/A367054
        {367054, 1, 130, [](const Num &n, Limits &limits) { return steps_before_cycle(161, n.small(), limits); },
         "Runs Rule 161 on a ring of cells, 64 at a time, until the same state comes back."},
        {86839, 1, 64, steps_to_reverse, "The period of Rule 90 on a ring of 2n + 1 cells, from polynomials modulo 2."},
    };
}
