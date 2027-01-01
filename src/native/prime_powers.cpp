#include "native/prime_powers.hpp"

#include <unordered_map>

#include "native/tools.hpp"

static constexpr ll LARGEST_SIEVE = 20000000;    // the terms take 480 MB then, far more than any list needs
static constexpr ll LISTED = 100000;             // after that, a few terms alone are quicker than all of them
static constexpr ll LARGEST_REMEMBERED = 1000000;  // larger prime powers hardly ever come up twice

// The linear sieve (Gries and Misra, Comm. ACM 21, 1978): each composite number is reached once, as its least prime times
// the rest.
PrimePowers sieve_prime_powers(ll last, Limits &limits) {
    if (last > LARGEST_SIEVE) throw EvalError(Failure::TooLarge, "the list of all terms would be too long");
    PrimePowers result;
    vector<ll> &primes = result.primes;
    vector<int> &least = result.least;
    least.resize((size_t)last + 1);
    for (ll m = 2; m <= last; m++) {
        limits.tick(4);
        if (!least[(size_t)m]) {
            least[(size_t)m] = (int)m;
            primes.push_back(m);
        }
        for (const ll p : primes) {
            if (p * m > last) break;
            if (m % p == 0) {  // p is the least prime of m too
                least[(size_t)(p * m)] = least[(size_t)m] * (int)p;
                break;
            }
            least[(size_t)(p * m)] = (int)p;
        }
    }
    return result;
}

void add_shared_prime_powers(NativeSequence &sequence, StartPrimePowers start, ll factor, ll shift, vector<Num> first,
                             bool slow) {
    const ll offset = sequence.offset;
    sequence.remembering = [=]() -> ComputeOne {
        auto known = make_shared<unordered_map<ll, Num>>();  // by p^e
        return [=, value = start()](const Num &n, Limits &limits) -> Num {
            if (n < Num(offset + (ll)first.size())) return first[(size_t)(n - Num(offset)).small()];
            Num result = 1;
            for (const auto &[p, e] : factorize((n * factor + shift).small(), limits)) {
                const ll q = power(p, e);
                if (q > LARGEST_REMEMBERED) result = result * value(p, e, limits);
                else {
                    auto found = known->find(q);
                    if (found == known->end()) found = known->emplace(q, value(p, e, limits)).first;
                    result = result * found->second;
                }
                if (result.is_zero()) break;
                limits.check_digits((double)result.digits());
            }
            return result;
        };
    };
    // With the factor 2 and an odd shift, no term needs f(2^e), which may not have a value. Then all other prime powers
    // up to the last number are terms themselves, so the list never asks for one that the terms don't need.
    const bool only_odd = factor == 2 && shift % 2 != 0;
    if (slow || (factor != 1 && !only_odd)) return;
    sequence.list_up_to = LISTED;
    sequence.list = [=](ll n, Limits &limits) {
        vector<Num> terms(first.begin(), first.begin() + min((ll)first.size(), n - offset + 1));
        if ((ll)terms.size() == n - offset + 1) return terms;
        const vector<Num> f = from_prime_powers(factor * n + shift, start(), multiplies<Num>(), 1, only_odd, limits);
        terms.reserve((size_t)(n - offset + 1));
        for (ll i = offset + (ll)terms.size(); i <= n; i++) terms.push_back(f[(size_t)(factor * i + shift)]);
        return terms;
    };
}
