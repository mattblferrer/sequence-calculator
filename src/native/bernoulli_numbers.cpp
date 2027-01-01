// Bernoulli, tangent and secant numbers, see bernoulli_numbers.hpp.
//
// Each list comes from one quotient of two power series. The functions are even, or x times an even one, so the series are in
// y = x^2. Modulo a prime, no coefficient is long, and the exact numbers come from their remainders modulo many primes.

#include "native/bernoulli_numbers.hpp"

#include "native/modular_series.hpp"

// The sum of (sign y)^j / (2j + odd)! for j < count: with y = x^2, this is cos(x) or sin(x) / x for the sign -1, and
// cosh(x) or sinh(x) / x for 1
static Series inverse_factorials(const Field &f, ll count, int odd, int sign) {
    Series result;
    for (ll j = 0; j < count; j++) {
        const Residue value = f.inverse_factorial(2 * j + odd);
        result.push_back(sign < 0 && j % 2 ? f.negative(value) : value);
    }
    return result;
}

vector<BigInt> tangent_numbers(ll count, Limits &limits) {  // tan(x) / x = (sin(x) / x) / cos(x)
    return whole_numbers((size_t)count, 2 * count, [&](const Field &f) {
        Series result = divide(f, inverse_factorials(f, count, 1, -1), inverse_factorials(f, count, 0, -1));
        for (ll j = 0; j < count; j++) result[j] = f.mul(result[j], f.factorial(2 * j + 1));
        return result;
    }, limits);
}

vector<BigInt> secant_numbers(ll count, Limits &limits) {
    return whole_numbers((size_t)count, 2 * count, [&](const Field &f) {
        Series one((size_t)count);
        one[0] = f.one();
        Series result = divide(f, one, inverse_factorials(f, count, 0, -1));
        for (ll j = 0; j < count; j++) result[j] = f.mul(result[j], f.factorial(2 * j));
        return result;
    }, limits);
}

// The denominator of B(2i) is the product of the primes p for which p - 1 divides 2i (von Staudt and Clausen).
static vector<vector<ll>> even_denominators(ll last, Limits &limits) {
    vector<vector<ll>> result((size_t)last + 1, {1});
    for (ll p : primes_up_to(2 * last + 1, limits)) {
        const ll step = max(1LL, (p - 1) / 2);
        for (ll i = step; i <= last; i += step) {
            ll &factor = result[i].back();
            if (factor * p < 4000000000LL) factor *= p;
            else result[i].push_back(p);
        }
    }
    return result;
}

// x cosh(x) / sinh(x) is the sum of 4^i B(2i) x^(2i) / (2i)!: https://dlmf.nist.gov/4.19, (4.19.6) for i x
EvenBernoulliNumbers even_bernoulli_numbers(ll last, Limits &limits) {
    EvenBernoulliNumbers result{{}, even_denominators(last, limits)};
    const ll count = last + 1;
    result.numerators = whole_numbers((size_t)count, 2 * count, [&](const Field &f) {
        Series values = divide(f, inverse_factorials(f, count, 0, 1), inverse_factorials(f, count, 1, 1));
        const Residue quarter = f.invert(f.from(4));
        Residue power = f.one();  // 1 / 4^i
        for (ll i = 0; i < count; i++, power = f.mul(power, quarter)) {
            values[i] = f.mul(values[i], f.mul(power, f.factorial(2 * i)));
            for (ll factor : result.denominators[i]) values[i] = f.mul(values[i], f.from(factor));
        }
        return values;
    }, limits);
    return result;
}
