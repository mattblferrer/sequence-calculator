// The family PT: partitions and compositions of n with rules for their parts. One engine reads a rule such as
//
//     parts=1,5,10,25,50                  ways to make change for n cents with these coins
//     parts=k^2;count<=3                  partitions into at most 3 squares
//     parts=1 mod 2;each=1                partitions into distinct odd parts
//     parts=all;kinds=2,2,1               two kinds of 1 and of 2, one kind of the other parts
//     order=composition;count=3;gcd=1     compositions into 3 parts without a common factor
//
// and the rows of PT-1 are rules for it, in partition_table() below. The same rules can be rows of web/data/tables, with
// the kind "partition": see read_partition. What each part of a rule means:
//
//     parts=    all; primes; k^E (the E-th powers of k >= 1); B^k (1, B, B^2, ...); "r1,r2 mod m" (the parts that leave
//               these remainders); or a list of numbers. A number that is twice in the list comes in two kinds
//     kinds=    how many kinds of the parts 1, 2, 3, ... there are; the last number holds for all larger parts
//     each=     how often a part, of one kind, can be used: 1 for distinct parts. Without it, as often as it fits
//     count=    exactly this many parts, or count<= at most this many
//     order=    partition (the default), or composition, where the order of the parts matters
//     gcd=1     only those whose parts have no common factor, from the others by Moebius inversion. Only for all parts
//
// How it calculates:
//   - A finite set of parts without a count has a fraction of two polynomials as its generating function, such as
//     1/((1-x)(1-x^5)...). So its terms follow a linear recurrence, and a term far away needs no others.
//   - Everything else is a power series modulo many primes. Without a count, the product over the parts is exp of a sum,
//     as in the Euler transform; with one, there is a table of the number of ways with j parts, for each j.

#include <sstream>

#include "native/generating_functions.hpp"
#include "native/tools.hpp"

namespace {

struct PartRule {
    string parts = "all";
    vector<ll> kinds;           // of the parts 1, 2, 3, ...; empty for one kind each
    ll each = 0;                // 0 for any number
    ll count = 0;               // 0 for no rule about the number of parts
    bool at_most = false;       // count is the most, not the exact number
    bool composition = false;
    bool coprime = false;       // gcd=1

    // a list of numbers, so a finite set
    optional<vector<ll>> listed() const {
        if (parts.find_first_not_of("0123456789,") != string::npos) return nullopt;
        vector<ll> list;
        istringstream items(parts);
        for (string item; getline(items, item, ',');) list.push_back(stoll(item));
        return list;
    }
};

ll read_number(const string &text) {
    size_t used = 0;
    const ll value = text.empty() ? -1 : stoll(text, &used);
    if (used != text.size() || value < 0) throw runtime_error("not a number: " + text);
    return value;
}

PartRule read_rule(const string &text) {
    PartRule rule;
    istringstream items(text);
    for (string item; getline(items, item, ';');) {
        const size_t sign = item.find_first_of("=<");
        if (sign == string::npos) throw runtime_error("no = in " + item);
        const string key = item.substr(0, sign);
        const bool at_most = item.compare(sign, 2, "<=") == 0;
        const string value = item.substr(sign + (at_most ? 2 : 1));
        if (at_most && key != "count") throw runtime_error("only count can have <=");
        if (key == "parts") rule.parts = value;
        else if (key == "kinds") {
            istringstream numbers(value);
            for (string number; getline(numbers, number, ',');) rule.kinds.push_back(read_number(number));
        }
        else if (key == "each") rule.each = read_number(value);
        else if (key == "count") rule.count = read_number(value), rule.at_most = at_most;
        else if (key == "order") {
            if (value != "partition" && value != "composition") throw runtime_error("unknown order " + value);
            rule.composition = value == "composition";
        }
        else if (key == "gcd") {
            if (value != "1") throw runtime_error("gcd can only be 1");
            rule.coprime = true;
        }
        else throw runtime_error("unknown part of a rule: " + key);
    }
    if (rule.count == 0 && rule.at_most) throw runtime_error("count<=0 leaves only the empty partition");
    if (rule.coprime && (rule.parts != "all" || !rule.kinds.empty() || rule.each))
        throw runtime_error("gcd=1 needs all parts, of one kind each");
    if (rule.composition && rule.each) throw runtime_error("compositions can't limit how often a part is used");
    if (rule.listed() && !rule.kinds.empty()) throw runtime_error("a list of parts has its kinds in the list");
    return rule;
}

// For each part k from 1 to last: how many kinds of it there are, or 0 if it isn't a part.
vector<ll> kinds_up_to(const PartRule &rule, ll last, Limits &limits) {
    vector<ll> kinds(last + 1);
    const string &parts = rule.parts;
    if (const auto list = rule.listed()) {
        for (ll k : *list) {
            if (k == 0) throw runtime_error("a part can't be 0");
            if (k <= last) kinds[k]++;
        }
        return kinds;
    }
    if (parts == "all") fill(kinds.begin() + 1, kinds.end(), 1);
    else if (parts == "primes") {
        for (ll p : primes_up_to(last, limits)) kinds[p] = 1;
    }
    else if (parts.rfind("k^", 0) == 0) {
        const ll e = read_number(parts.substr(2));
        if (e < 1) throw runtime_error("k^0 isn't a set of parts");
        for (ll k = 1;; k++) {
            i128 value = 1;
            for (ll i = 0; i < e && value <= last; i++) value *= k;
            if (value > last) break;
            kinds[(ll)value] = 1;
        }
    }
    else if (parts.size() > 2 && parts.compare(parts.size() - 2, 2, "^k") == 0) {
        const ll base = read_number(parts.substr(0, parts.size() - 2));
        if (base < 2) throw runtime_error("the base of B^k has to be at least 2");
        for (ll value = 1; value <= last; value *= base) {
            kinds[value] = 1;
            if (value > last / base) break;
        }
    }
    else if (const size_t mod = parts.find(" mod "); mod != string::npos) {
        const ll m = read_number(parts.substr(mod + 5));
        if (m < 1) throw runtime_error("mod 0");
        istringstream remainders(parts.substr(0, mod));
        for (string item; getline(remainders, item, ',');) {
            const ll r = read_number(item);
            if (r >= m) throw runtime_error("a remainder has to be below the modulus");
            for (ll k = r ? r : m; k <= last; k += m) kinds[k] = 1;
        }
    }
    else throw runtime_error("unknown set of parts: " + parts);
    if (!rule.kinds.empty())
        for (ll k = 1; k <= last; k++)
            if (kinds[k]) kinds[k] = rule.kinds[min(k, (ll)rule.kinds.size()) - 1];
    return kinds;
}

// ---- a finite set of parts, as a linear recurrence ----

using Polynomial = vector<BigInt>;

Polynomial times_binomial(const Polynomial &p, ll degree, int sign) {  // p (1 + sign x^degree)
    Polynomial result = p;
    result.resize(p.size() + degree);
    for (size_t i = 0; i < p.size(); i++) result[i + degree] += sign > 0 ? p[i] : -p[i];
    return result;
}

// The generating function as numerator / denominator, both with whole coefficients
pair<Polynomial, Polynomial> fraction_of(const PartRule &rule, const vector<ll> &parts) {
    Polynomial numerator{1}, denominator{1};
    if (rule.composition) {  // 1 / (1 - the sum of x^k)
        for (ll k : parts) {
            denominator.resize(max((ll)denominator.size(), k + 1));
            denominator[k] -= BigInt(1);
        }
        return {numerator, denominator};
    }
    for (ll k : parts) {
        denominator = times_binomial(denominator, k, -1);
        if (rule.each) numerator = times_binomial(numerator, k * (rule.each + 1), -1);
    }
    return {numerator, denominator};
}

struct Recurrence {
    vector<Num> coefficients, first;
};

Recurrence recurrence_of(const PartRule &rule, const vector<ll> &parts) {
    auto [numerator, denominator] = fraction_of(rule, parts);
    while (denominator.size() > 1 && denominator.back().is_zero()) denominator.pop_back();
    const size_t order = denominator.size() - 1, length = max(order, numerator.size());
    Recurrence recurrence;
    for (size_t i = 1; i <= order; i++) recurrence.coefficients.push_back(-denominator[i]);
    // the first terms: numerator / denominator, one coefficient after the other
    vector<BigInt> a(length);
    for (size_t n = 0; n < length; n++) {
        a[n] = n < numerator.size() ? numerator[n] : BigInt(0);
        for (size_t i = 1; i <= min(n, order); i++) a[n] -= denominator[i] * a[n - i];
    }
    recurrence.first.assign(a.begin(), a.end());
    return recurrence;
}

// ---- everything else, as power series modulo a prime ----

// The product over the parts k of (1 + x^k + x^(2k) + ... + x^(each k))^kinds(k): log of it is the sum over k and j of
// kinds(k) (x^(kj) - x^(k (each + 1) j)) / j.
Series product_over_parts(const Field &f, const vector<ll> &kinds, ll each, ll size) {
    Series sum(size);
    for (ll k = 1; k < size; k++) {
        if (!kinds[k]) continue;
        const Residue c = f.from(kinds[k]);
        for (ll j = 1; k * j < size; j++) sum[k * j] = f.add(sum[k * j], f.mul(c, f.inverse(j)));
        if (each)
            for (ll j = 1; k * (each + 1) * j < size; j++)
                sum[k * (each + 1) * j] = f.sub(sum[k * (each + 1) * j], f.mul(c, f.inverse(j)));
        f.limits.tick(size / k + 1);
    }
    return exp(f, sum);
}

// ways[j][m] for partitions of m into j parts, for j up to the count
Series with_count(const Field &f, const PartRule &rule, const vector<ll> &kinds, ll size) {
    const ll most = rule.count;
    vector<Series> ways(most + 1, Series(size));
    ways[0][0] = f.one();
    for (ll k = 1; k < size; k++)
        for (ll kind = 0; kind < kinds[k]; kind++) {
            f.limits.tick(most * size);
            if (!rule.each) {  // any number: add one more k to any partition, also one that has k already
                for (ll j = 1; j <= most; j++)
                    for (ll m = k; m < size; m++) ways[j][m] = f.add(ways[j][m], ways[j - 1][m - k]);
                continue;
            }
            const vector<Series> before = ways;  // t more of the part k, for t from 1 to each
            for (ll j = 1; j <= most; j++)
                for (ll t = 1; t <= min(rule.each, j) && t * k < size; t++)
                    for (ll m = t * k; m < size; m++) ways[j][m] = f.add(ways[j][m], before[j - t][m - t * k]);
        }
    Series result = ways[most];
    if (rule.at_most)
        for (ll j = 0; j < most; j++) result = add(f, result, ways[j]);
    return result;
}

Series compositions(const Field &f, const PartRule &rule, const vector<ll> &kinds, ll size) {
    Series parts(size);  // the sum of kinds(k) x^k
    for (ll k = 1; k < size; k++) parts[k] = f.from(kinds[k]);
    Series one(size);
    one[0] = f.one();
    if (!rule.count) return divide(f, one, subtract(f, one, parts));
    Series result = rule.at_most ? one : Series(size), power = one;
    for (ll j = 1; j <= rule.count; j++) {
        power = multiply(f, power, parts);
        if (rule.at_most || j == rule.count) result = add(f, result, power);
    }
    return result;
}

// Moebius inversion: a(n) is the sum of mu(d) b(n / d) over the divisors d of n, because those with all parts multiples
// of d are those of n / d, times d.
Series without_common_factor(const Field &f, const Series &all) {
    const ll size = (ll)all.size();
    vector<int> mu(size, 1);
    vector<char> composite(size);
    for (ll p = 2; p < size; p++) {
        if (composite[p]) continue;
        for (ll m = p; m < size; m += p) {
            if (m > p) composite[m] = 1;
            mu[m] = -mu[m];
        }
        for (ll m = p * p; m < size; m += p * p) mu[m] = 0;
    }
    Series result(size);
    result[0] = all[0];
    for (ll d = 1; d < size; d++) {
        if (!mu[d]) continue;
        for (ll m = d, q = 1; m < size; m += d, q++)
            result[m] = mu[d] > 0 ? f.add(result[m], all[q]) : f.sub(result[m], all[q]);
        f.limits.tick(size / d + 1);
    }
    return result;
}

Series rule_series(const Field &f, const PartRule &rule, ll size) {
    const vector<ll> kinds = kinds_up_to(rule, size - 1, f.limits);
    Series result = rule.composition ? compositions(f, rule, kinds, size)
                    : rule.count     ? with_count(f, rule, kinds, size)
                                     : product_over_parts(f, kinds, rule.each, size);
    return rule.coprime ? without_common_factor(f, result) : result;
}

string describe(const PartRule &rule, const string &text) {
    const string what = rule.composition ? "compositions" : "partitions";
    if (const auto list = rule.listed(); list && !rule.count && !rule.coprime)
        return "Counts the " + what + " with the rule " + text +
               ". Their generating function is a fraction of two polynomials, so the terms follow a linear recurrence "
               "of order " + std::to_string(recurrence_of(rule, *list).coefficients.size()) +
               ", which reaches a term far away without the ones before.";
    return "Counts the " + what + " with the rule " + text + " as a power series modulo many primes" +
           (rule.count ? ", with a table of the number of ways for each number of parts" : ", as exp of a sum") +
           (rule.coprime ? ", then by Moebius inversion over the divisors" : "") +
           ", and puts the whole numbers back together.";
}

}  // namespace

NativeSequence partition_sequence(int id, ll offset, ll largest, const string &text) {
    const PartRule rule = read_rule(text);
    Limits limits;
    kinds_up_to(rule, 1, limits);  // refuses an unknown set of parts, or a part 0, now and not at the first term
    NativeSequence sequence;
    if (const auto list = rule.listed(); list && !rule.count && !rule.coprime) {
        const Recurrence recurrence = recurrence_of(rule, *list);
        sequence.id = id;
        sequence.offset = offset;
        sequence.compute = [recurrence](const Num &n, Limits &limits) {
            return linear_recurrence_term(recurrence.coefficients, recurrence.first, n, limits);
        };
        sequence.list = [recurrence, offset](ll n, Limits &limits) {  // one term after the other
            vector<Num> all = recurrence.first;
            const size_t k = recurrence.coefficients.size();
            while ((ll)all.size() <= n) {
                Num next = 0;
                for (size_t j = 1; j <= k; j++)
                    if (!recurrence.coefficients[j - 1].is_zero())
                        next = next + recurrence.coefficients[j - 1] * all[all.size() - j];
                limits.tick((ll)k);
                limits.check_digits((double)next.digits());
                all.push_back(next);
            }
            all.resize(n + 1);
            return vector<Num>(all.begin() + offset, all.end());
        };
        sequence.list_up_to = 1000000;
    }
    else {
        sequence = from_generating_function(
            {.id = id, .offset = offset, .largest = largest, .text = text,
             .maker = [rule](const Field &f, ll size) { return rule_series(f, rule, size); }});
    }
    sequence.method = describe(rule, text);
    return sequence;
}

// A row such as A001300,0,partition,,1000000,,"parts=1,5,10,25,50": the largest n, and the rule
NativeSequence read_partition(const TableRow &row) {
    if (!row.status.empty() || !row.first_terms.empty())
        throw runtime_error("a partition rule has no status and no first terms");
    const vector<Num> numbers = read_numbers(row.coefficients);
    if (numbers.size() != 1 || !numbers[0].is_small() || numbers[0] < Num(row.offset))
        throw runtime_error("a partition rule needs its largest n");
    return partition_sequence(0, row.offset, numbers[0].small(), row.formula);  // a recurrence needs no largest n
}
