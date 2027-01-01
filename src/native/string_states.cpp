// States of strings in physics by their symmetry, from PW-1. tests/test_words.cpp compares them with states that are counted one
// by one.

#include "native/generating_functions.hpp"
#include "native/words.hpp"

namespace {

// ---- four dimensions ----

// Curtright and Thorn, "Symmetry patterns in the mass spectra of dual string models", Nuclear Phys. B 274 (1986), 520. In 4
// dimensions, a string has two directions to vibrate in, which turn a state by 1 or -1 around its axis. So with z for that angle,
// the states of a bosonic string are the product of 1 / ((1 - z x^k) (1 - x^k / z)) for k >= 1. A state with the spin J has each of
// the angles -J, ..., J once, so the spin J comes (states with the angle J) - (states with J + 1) times.
//
// The coefficient of z^j there is C(j) / eta(x)^2, where C(j) is the sum of (-1)^(k-1) x^(k j + k (k-1) / 2) (1 - x^k) over k >= 1, for j >= 0.
// Superstrings also have the product of (1 + z x^k) (1 + x^k / z), where k is 1/2, 3/2, 5/2, ... (Neveu and Schwarz) or 0, 1, 2, ...
// (Ramond, where the first one is z^(1/2) + z^(-1/2)). By Jacobi's triple product, these are theta functions: the sum of z^m x^(m^2 / 2)
// and that of z^(m + 1/2) x^(m (m + 1) / 2), divided by eta(x). Everything is in y = x^(1/2) here.
enum class String { BOSONIC, NEVEU_SCHWARZ, RAMOND };

// The number of states with the spin J, or J + 1/2 for Ramond strings, by powers of y
SeriesMaker spin_states(String kind, ll spin) {
    return [kind, spin](const Field &f, ll size) {
        Series sum(size);
        // adds sign * y^from C(j)
        const auto add = [&](ll j, ll from, bool minus) {
            j = abs(j);
            for (ll k = 1; from + 2 * k * j + k * (k - 1) < size; k++) {
                const ll low = from + 2 * k * j + k * (k - 1);
                for (ll at : {low, low + 2 * k}) {
                    if (at >= size) continue;
                    const int signs = minus + (k % 2 == 0) + (at != low);
                    sum[at] = signs % 2 ? f.sub(sum[at], f.one()) : f.add(sum[at], f.one());
                }
            }
        };
        for (ll m = 0;; m++) {
            bool any = false;
            for (ll signed_m : {m, -m - 1}) {  // all whole numbers
                const ll from = kind == String::RAMOND ? signed_m * (signed_m + 1) : signed_m * signed_m;
                if (from >= size || (kind == String::BOSONIC && signed_m)) continue;
                add(spin - signed_m, from, false);
                add(spin + 1 - signed_m, from, true);
                any = true;
            }
            f.limits.tick(size);
            if (!any) break;
        }
        static const SeriesMaker vibrations[]{read_series("1/eta(x^2)^2"), read_series("1/eta(x^2)^3")};
        return multiply(f, sum, vibrations[kind == String::BOSONIC ? 0 : 1](f, size));
    };
}

struct SpinRow {
    int id;
    ll offset;
    String kind;
    ll spin;
    ll shift;  // a(n) is the coefficient of y^(2n + shift)
};
const vector<SpinRow> SPINS{
    {5290, 0, String::BOSONIC, 0, 0},
    {5291, 1, String::BOSONIC, 1, 0},
    {5292, 2, String::BOSONIC, 2, 0},
    {5293, 3, String::BOSONIC, 3, 0},
    {5294, 4, String::BOSONIC, 4, 0},
    {5295, 0, String::NEVEU_SCHWARZ, 0, 0},
    {5296, 0, String::NEVEU_SCHWARZ, 1, 2},
    {5297, 1, String::NEVEU_SCHWARZ, 2, 2},
    {5298, 2, String::NEVEU_SCHWARZ, 3, 2},
    {5299, 0, String::NEVEU_SCHWARZ, 0, 1},
    {5300, 0, String::NEVEU_SCHWARZ, 1, 1},
    {5301, 1, String::NEVEU_SCHWARZ, 2, 1},
    {5302, 2, String::NEVEU_SCHWARZ, 3, 1},
    {5303, 0, String::RAMOND, 0, 0},
};

// The product above gives -1 for the first term of A005299, and the entry has 1. All others are the same.
void start_with_one(NativeSequence &sequence) {
    sequence.given = 1;
    sequence.compute = [compute = sequence.compute](const Num &n, Limits &limits) { return n == Num(0) ? Num(1) : compute(n, limits); };
    if (sequence.list)
        sequence.list = [list = sequence.list](ll n, Limits &limits) {
            vector<Num> terms = list(n, limits);
            terms[0] = 1;
            return terms;
        };
}

// ---- many dimensions ----

// Curtright, "Counting symmetry patterns in the spectra of strings" (1987). In d dimensions, where d is large, the states of a
// bosonic string are made from vectors v(1), v(2), ... with d - 2 coordinates, where v(k) raises the level by k. As
// representations of the rotations in d - 1 dimensions, one vector is that of d - 1 coordinates without one fixed state, so they are
// the product of 1 - x^k times all states made from vectors with d - 1 coordinates. Of those, the ones that no rotation changes are
// products of v(j) . v(k) with j <= k, and there are floor(m / 2) of them for j + k = m. A vector is v(k) times such a product.
const vector<GeneratingFunction> MANY_DIMENSIONS{
    // scalars: the product of 1 / (1 - x^k)^(floor(k / 2) - 1)
    {5307, 0, 20000, "euler(x^2/((1-x)*(1-x^2))-x/(1-x))"},
    {5308, 1, 20000, "x/(1-x)*euler(x^2/((1-x)*(1-x^2))-x/(1-x))"},
    // fermionic strings: the product of ((1 + x^k) / (1 - x^k))^(k - 1)
    {5309, 0, 20000, "euler(2*x^2/(1-x)^2-x^4/(1-x^2)^2)"},
};

}  // namespace

vector<NativeSequence> string_states() {
    vector<NativeSequence> all;
    for (const SpinRow &row : SPINS) {
        const string text = "the states with the angle J minus those with J + 1, from Jacobi's triple product";
        all.push_back(from_generating_function({row.id, row.offset, 20000, text, 0, 2, row.shift, spin_states(row.kind, row.spin)}));
        if (row.id == 5299) start_with_one(all.back());
    }
    for (const GeneratingFunction &row : MANY_DIMENSIONS) all.push_back(from_generating_function(row));
    return all;
}
