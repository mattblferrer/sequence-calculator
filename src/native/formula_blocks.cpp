// The values of a part of a formula for many values of one index at once. See formula_blocks.hpp.

#include "native/formula_blocks.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

using Values = FormulaBlock::Values;

void Values::spread(size_t count) {
    if (same) fill(list + 1, list + count, list[0]);
    same = false;
}

// result = f(a, b) for all of them, where f(a, b, result) returns false if it doesn't fit. A result of LLONG_MIN counts as
// too large too, so that -x and abs(x) always fit.
template <class F>
static bool for_all(Values &a, Values &b, size_t count, Values &result, F f) {
    result.same = a.same && b.same;
    if (result.same) count = 1;
    else a.spread(count), b.spread(count);
    bool fits = true;
    for (size_t i = 0; i < count; i++) {
        ll value = 0;
        const bool good = f(a.list[i], b.list[i], value);
        fits &= good & (value != LLONG_MIN);
        result.list[i] = value;
    }
    return fits;
}

// the same for one number each, which always fits
template <class F>
static bool for_all(const Values &a, size_t count, Values &result, F f) {
    result.same = a.same;
    if (a.same) count = 1;
    for (size_t i = 0; i < count; i++) result.list[i] = f(a.list[i]);
    return true;
}

static ll quotient(ll a, ll b) {  // a division of 32 bits is quicker
    return ((a | b) >> 32) == 0 ? (ll)((unsigned)a / (unsigned)b) : a / b;
}

static ll floor_quotient(ll a, ll b) {  // b > 0
    const ll result = quotient(a, b);
    return result - (a < result * b);
}

bool FormulaBlock::find(const Node &node, const ll *index, size_t count, Values &result) {
    limits.tick((ll)count);
    const vector<Node> &parts = node.parts;
    switch (node.kind) {
        case '0':
            result.same = true;
            result.list[0] = node.number.small();
            return node.number.is_small();
        case 'v':
            if (node.number == Num((ll)which)) {
                result.same = false;
                copy(index, index + count, result.list);
                return true;
            }
            result.same = true;
            result.list[0] = indices[(size_t)node.number.small()].small();
            return indices[(size_t)node.number.small()].is_small();
        case 'I':
        case 'K':
        case 'O': return find_choice(node, index, count, result);
        case 'f':
        case 'U': return find_floor(node, index, count, result);
        case '^': return find_power(node, index, count, result);
        case '~':
        case 'B':
        case 'g':
        case 'N':
        case 'a':
        case 'T': break;
        case '%':
            if (parts[0].kind == '^') return find_alone(node, index, count, result);  // without the whole power
            break;
        default:
            if (string("+-*/<=GMmEVn").find(node.kind) == string::npos) return find_alone(node, index, count, result);
    }

    Values a;
    if (!find(parts[0], index, count, a)) return false;
    switch (node.kind) {
        case '~': return for_all(a, count, result, [](ll x) { return -x; });
        case 'B': return for_all(a, count, result, [](ll x) { return abs(x); });
        case 'g': return for_all(a, count, result, [](ll x) { return (ll)(x > 0) - (x < 0); });
        case 'N': return for_all(a, count, result, [](ll x) { return (ll)!x; });
        case 'a':
            result.same = a.same;
            return others.small_terms((int)node.number.small(), a.list, a.same ? 1 : count, result.list, limits);
        case 'T':
            result.same = a.same;
            return find_earlier(a.list, a.same ? 1 : count, result.list);
        default: break;
    }

    Values b;
    if (!find(parts[1], index, count, b)) return false;
    switch (node.kind) {
        case '+': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return !__builtin_add_overflow(x, y, &z); });
        case '-': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return !__builtin_sub_overflow(x, y, &z); });
        case '*': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return !__builtin_mul_overflow(x, y, &z); });
        case '/':
            limits.tick(4 * (ll)count);
            return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return y != 0 && (z = quotient(x, y)) * y == x; });
        case '%':
            limits.tick(4 * (ll)count);
            return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return y > 0 && (z = x - floor_quotient(x, y) * y, true); });
        case '<': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = x < y, true; });
        case '=': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = x == y, true; });
        case 'M': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = max(x, y), true; });
        case 'm': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = min(x, y), true; });
        case 'E': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = x ^ y, (x | y) >= 0; });
        case 'V': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = x | y, (x | y) >= 0; });
        case 'n': return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = x & y, (x | y) >= 0; });
        default:
            limits.tick(40 * (ll)count);
            return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return z = gcd(x, y), true; });
    }
}

bool FormulaBlock::find_alone(const Node &node, const ll *index, size_t count, Values &result) {
    result.same = false;
    for (size_t i = 0; i < count; i++) {
        const optional<ll> value = alone(node, index[i]);
        if (!value || *value == LLONG_MIN) return false;
        result.list[i] = *value;
    }
    return true;
}

bool FormulaBlock::find_earlier(const ll *places, size_t count, ll *result) const {
    if (!earlier) return false;
    for (size_t i = 0; i < count; i++) {
        if (places[i] < offset || places[i] - offset >= (ll)earlier->size()) return false;
        const Num &term = (*earlier)[(size_t)(places[i] - offset)];
        if (!term.is_small() || term == Num(LLONG_MIN)) return false;
        result[i] = term.small();
    }
    return true;
}

// if, and, or: only calculates what each value of the index needs, because the rest may not exist
bool FormulaBlock::find_choice(const Node &node, const ll *index, size_t count, Values &result) {
    Values condition;
    if (!find(node.parts[0], index, count, condition)) return false;
    condition.spread(count);
    result.same = false;
    for (const bool is_true : {true, false}) {
        ll chosen[LENGTH];
        size_t places[LENGTH], many = 0;
        for (size_t i = 0; i < count; i++)
            if ((condition.list[i] != 0) == is_true) chosen[many] = index[i], places[many++] = i;
        if (many == 0) continue;
        if (node.kind != 'I' && is_true == (node.kind == 'O')) {  // true or ..., false and ...
            for (size_t i = 0; i < many; i++) result.list[places[i]] = is_true;
            continue;
        }
        Values value;
        if (!find(node.parts[node.kind == 'I' && !is_true ? 2 : 1], chosen, many, value)) return false;
        value.spread(many);
        for (size_t i = 0; i < many; i++) result.list[places[i]] = node.kind == 'I' ? value.list[i] : value.list[i] != 0;
    }
    return true;
}

// floor and ceiling of a whole number, a fraction or, for a floor, a square root
bool FormulaBlock::find_floor(const Node &node, const ll *index, size_t count, Values &result) {
    const Node &inside = node.parts[0];
    Values a;
    const bool is_power = inside.kind == '^' && inside.parts[0].kind == '/';  // (a/b)^c = a^c / b^c
    if (inside.kind == '/' || is_power) {
        const Node &quotient = is_power ? inside.parts[0] : inside;
        Values b;
        if (!find(quotient.parts[0], index, count, a) || !find(quotient.parts[1], index, count, b)) return false;
        if (is_power) {
            Values exponent, result_a, result_b;
            const auto raise = [](ll x, ll y, ll &z) { return small_power(x, y, z); };
            const auto raise_divisor = [](ll x, ll y, ll &z) { return x != 0 && small_power(x, y, z); };  // also for x^0
            if (!find(inside.parts[1], index, count, exponent)) return false;
            limits.tick(8 * (ll)count);
            if (!for_all(a, exponent, count, result_a, raise) || !for_all(b, exponent, count, result_b, raise_divisor)) return false;
            a = result_a, b = result_b;
        }
        limits.tick(4 * (ll)count);
        if (node.kind == 'f')
            return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return y > 0 && (z = floor_quotient(x, y), true); });
        return for_all(a, b, count, result, [](ll x, ll y, ll &z) { return y > 0 && (z = -floor_quotient(-x, y), true); });
    }
    if (inside.kind == 'q' && node.kind == 'f') {
        if (!find(inside.parts[0], index, count, a)) return false;
        limits.tick(4 * (ll)count);
        Values unused{true, {0}};
        return for_all(a, unused, count, result, [](ll x, ll, ll &z) {
            if (x < 0) return false;
            z = (ll)sqrt((double)x);  // at most 1 off
            z -= (__int128)z * z > x;
            z += (__int128)(z + 1) * (z + 1) <= x;
            return true;
        });
    }
    return find(inside, index, count, result);
}

bool FormulaBlock::find_power(const Node &node, const ll *index, size_t count, Values &result) {
    Values base, exponent;
    if (!find(node.parts[0], index, count, base) || !find(node.parts[1], index, count, exponent)) return false;
    if (exponent.same && exponent.list[0] >= 1 && exponent.list[0] <= 8) {  // such as k^2
        const auto multiply = [](ll x, ll y, ll &z) { return !__builtin_mul_overflow(x, y, &z); };
        result.same = base.same;
        copy(base.list, base.list + (base.same ? 1 : count), result.list);
        for (ll i = 1; i < exponent.list[0]; i++) {
            limits.tick((ll)count);
            if (!for_all(result, base, count, result, multiply)) return false;
        }
        return true;
    }
    limits.tick(8 * (ll)count);
    return for_all(base, exponent, count, result, [](ll x, ll y, ll &z) { return small_power(x, y, z); });
}
