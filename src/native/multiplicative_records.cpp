// The numbers where a multiplicative function f gets larger than for all smaller numbers. See multiplicative_records.hpp.
//
// Let k = r p^e be such a record, where p doesn't divide r. Then r is a record among the numbers without p: if a smaller s had
// f(s) >= f(r), then s p^e would be smaller than k with f(s p^e) >= f(k). So it takes one prime after the other, and only keeps
// the records among the numbers with the primes so far, times all powers of the next one.
//
// Primes that are too large don't matter: if a prime p divides k, but a smaller one q doesn't, then q in place of p makes k
// smaller and f(k) no smaller, because f(p^e) doesn't grow with p. So a record has the first few primes, and their product is at
// most k.
//
// For the difference f - g of two such functions with g <= f, a number r also counts if no smaller s has both f(s) >= f(r) and
// f(s) - g(s) >= f(r) - g(r), because f(p^e) f(s) - g(p^e) g(s) = f(p^e) (f(s) - g(s)) + g(s) (f(p^e) - g(p^e)), and also
// g(p^e) (f(s) - g(s)) + f(s) (f(p^e) - g(p^e)), where no factor is negative.

#include "native/multiplicative_records.hpp"

#include <algorithm>
#include <map>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

struct Ratio {
    Num top, bottom = 1;

    bool operator<=(const Ratio &other) const { return top * other.bottom <= other.top * bottom; }
    bool operator==(const Ratio &other) const { return top == other.top && bottom == other.bottom; }
};

struct Candidate {
    Num number;
    Ratio value;
    Num other;  // g, if there is one
};

struct Rule {
    string value, wanted, other;  // the parts
};

class Finder {
public:
    Finder(const Rule &rule, Limits &limits): limits(limits), has_other(!rule.other.empty()) {
        top = formula_in_n_and_k("numerator(" + rule.value + ")")(limits);
        bottom = formula_in_n_and_k("denominator(" + rule.value + ")")(limits);
        if (!rule.wanted.empty()) wanted = formula_in_n_and_k(rule.wanted)(limits);
        if (has_other) other = formula_in_n_and_k(rule.other)(limits);
    }

    // The numbers up to a bound
    vector<Num> up_to(const Num &bound) {
        vector<Candidate> found{{1, {1}, 1}};
        Num product = 1;
        for (ll p = next_wanted(1); product * p <= bound; p = next_wanted(p)) {
            product = product * p;
            const vector<Candidate> powers = powers_of(p, bound);
            if (!has_other && none_helps(powers)) break;
            found = with_powers(found, powers, bound);
        }
        vector<Num> numbers;
        optional<Ratio> best;
        for (const Candidate &one : found) {
            const Ratio value = has_other ? Ratio{one.value.top - one.other} : one.value;
            if (best && value <= *best) continue;
            best = value;
            numbers.push_back(one.number);
        }
        return numbers;
    }

private:
    static constexpr ll LARGEST_PRIME = 100000;

    ll next_wanted(ll p) {
        while (p < LARGEST_PRIME) {
            limits.tick(100);
            p = next_prime(p);
            const optional<Num> fits = wanted ? wanted(p, 0) : optional<Num>(1);
            if (!fits || !fits->is_zero()) return p;
        }
        throw EvalError(Failure::TooLarge, "it needs too many primes");
    }

    Num whole_at(const FormulaValue &formula, ll p, ll e) const {
        const optional<Num> value = formula(p, e);
        if (!value || value->sign() < 0) throw EvalError(Failure::Internal, "a value at a prime power is negative or a fraction");
        return *value;
    }

    // at p^1, p^2, ..., and compares them with those of the prime before
    vector<Candidate> powers_of(ll p, const Num &bound) {
        vector<Candidate> powers;
        Num power = p;
        for (ll e = 1; power <= bound; e++, power = power * p) {
            powers.push_back({power, {whole_at(top, p, e), whole_at(bottom, p, e)}, has_other ? whole_at(other, p, e) : Num(1)});
            const Candidate &now = powers.back();
            if ((size_t)e > before.size()) continue;
            const Candidate &last = before[(size_t)e - 1];
            if (has_other ? !(now.value == last.value) || now.other != last.other : !(now.value <= last.value))
                throw EvalError(Failure::Internal, "the value at a prime power grows with the prime, or depends on it");
        }
        for (const Candidate &one : powers)
            if (has_other && (one.value.bottom != Num(1) || one.value.top < one.other))
                throw EvalError(Failure::Internal, "the function to subtract is larger, or not whole");
        return before = powers;
    }

    // If f(p^e) <= 1 for all e, the numbers without p are better, and it is the same for all larger primes
    static bool none_helps(const vector<Candidate> &powers) {
        for (const Candidate &power : powers)
            if (power.value.top > power.value.bottom) return false;
        return true;
    }

    vector<Candidate> with_powers(const vector<Candidate> &numbers, const vector<Candidate> &powers, const Num &bound) {
        vector<Candidate> all = numbers;
        for (const Candidate &one : numbers) {
            for (const Candidate &power : powers) {
                const Num product = one.number * power.number;
                if (product > bound) break;
                limits.tick(60 + 4 * product.limbs());
                Ratio value{one.value.top * power.value.top, one.value.bottom * power.value.bottom};
                all.push_back({product, value, one.other * power.other});
            }
        }
        limits.tick(20 * (ll)all.size());
        sort(all.begin(), all.end(), [](const Candidate &a, const Candidate &b) { return a.number < b.number; });
        return has_other ? best_of_two(all) : best_of(all);
    }

    static vector<Candidate> best_of(vector<Candidate> &all) {
        vector<Candidate> kept;
        for (Candidate &one : all)
            if (kept.empty() || !(one.value <= kept.back().value)) kept.push_back(std::move(one));
        return kept;
    }

    // Leaves out a number if a smaller one has at least the same f and f - g
    static vector<Candidate> best_of_two(vector<Candidate> &all) {
        vector<Candidate> kept;
        map<Num, Num> differences;  // for each f, the largest f - g. It decreases, because the others don't matter
        for (Candidate &one : all) {
            const Num &f = one.value.top, difference = f - one.other;
            auto at = differences.lower_bound(f);
            if (at != differences.end() && difference <= at->second) continue;
            while (at != differences.begin() && prev(at)->second <= difference) differences.erase(prev(at));
            differences.insert_or_assign(f, difference);
            kept.push_back(std::move(one));
        }
        return kept;
    }

    Limits &limits;
    FormulaValue top, bottom, wanted, other;
    bool has_other;
    vector<Candidate> before;  // the powers of the last prime
};

}  // namespace

NativeSequence multiplicative_records(const vector<string> &parts, ll offset) {
    if (parts.empty() || parts.size() > 3) throw runtime_error("multiplicative_records needs one to three formulas");
    const Rule rule{parts[0], parts.size() > 1 ? parts[1] : "", parts.size() > 2 ? parts[2] : ""};
    for (const string &part : parts) formula_in_n_and_k(part);  // so that one that can't be read is an error now
    NativeSequence sequence;
    sequence.offset = offset;
    sequence.list = [=](ll n, Limits &limits) {
        const size_t count = (size_t)(n - offset + 1);
        for (int digits = 4;; digits += digits / 2) {
            limits.check_digits(digits);
            Finder finder(rule, limits);
            vector<Num> numbers = finder.up_to(big_pow(10, digits, limits));
            if (numbers.size() >= count) {
                numbers.resize(count);
                return numbers;
            }
            if (digits > 3000) throw EvalError(Failure::TooLarge, "the numbers get too large");
        }
    };
    sequence.compute = [list = sequence.list](const Num &n, Limits &limits) { return list(n.small(), limits).back(); };
    sequence.slow_alone = true;
    sequence.method = "the numbers where the product of " + rule.value + " over their prime powers n^k is a record, found with one prime n after the other" +
                      (rule.wanted.empty() ? "" : ", only with primes for which " + rule.wanted) +
                      (rule.other.empty() ? "" : ", after subtracting the product of " + rule.other);
    return sequence;
}
