// Reads the rules for the parts of partitions, and finds the parts. See part_rules.hpp for the language.

#include "native/part_rules.hpp"

#include <regex>
#include <set>

#include "native/search_parts.hpp"

namespace {

vector<string> split(const string &text, const string &separator) {
    vector<string> pieces;
    size_t start = 0;
    for (size_t at; (at = text.find(separator, start)) != string::npos; start = at + separator.size())
        pieces.push_back(text.substr(start, at - start));
    pieces.push_back(text.substr(start));
    return pieces;
}

ll read_number(const string &text) {
    const ll value = read_ll(text);
    if (value < 0) throw runtime_error("not a number: " + text);
    return value;
}

bool is_list(const string &text) { return !text.empty() && text.find_first_not_of("0123456789,") == string::npos; }

vector<ll> read_list(const string &text) {
    vector<ll> list;
    for (const string &item : split(text, ",")) list.push_back(read_number(item));
    return list;
}

bool is_sequence(const string &text) {
    return text.size() == 7 && text[0] == 'A' && text.find_first_not_of("0123456789", 1) == string::npos;
}

bool starts_with(const string &text, const string &start) { return text.compare(0, start.size(), start) == 0; }

bool has_n(const string &formula) {
    static const regex N("\\bn\\b");
    return regex_search(formula, N);
}

// "values 3 k^2" as the first k and the formula
pair<ll, string> read_values(const string &text) {
    const size_t start = string("values ").size(), space = text.find(' ', start);
    if (space == string::npos) throw runtime_error("values needs the first k and a formula");
    return {read_ll(text.substr(start, space - start)), text.substr(space + 1)};
}

bool depends_on_n(const PartRule::Atom &atom) {
    return atom.text == "divisors" || atom.text == "n^k" || has_n(atom.where) ||
           ((starts_with(atom.text, "if ") || starts_with(atom.text, "values ")) && has_n(atom.text));
}

// Calls add(k) for each part k up to last
template <class Add>
void visit_parts(const string &parts, ll n, ll last, const FindSequence &find, Limits &limits, Add add) {
    limits.tick(last);
    if (parts == "all") {
        for (ll k = 1; k <= last; k++) add(k);
    }
    else if (is_list(parts)) {
        for (ll k : read_list(parts)) {
            if (k == 0) throw runtime_error("a part can't be 0");
            if (k <= last) add(k);
        }
    }
    else if (parts == "primes") {
        for (ll p : primes_up_to(last, limits)) add(p);
    }
    else if (parts == "divisors") {
        for (ll d = 1; d <= min(n, last); d++)
            if (n % d == 0) add(d);
    }
    else if (is_sequence(parts)) {
        const int id = read_a_number(parts);
        const NativeSequence *sequence = find(id);  // only now, because its table may be read later than this one
        if (!sequence) throw EvalError(Failure::Internal, "it needs " + parts + ", which isn't native");
        // The first few can be in any order, such as 2, 1, 3, 4, 7 for the Lucas numbers
        static constexpr size_t FIRST = 8;
        vector<Num> terms;
        for (size_t count = FIRST;; count *= 2) {
            if (sequence->largest) count = min(count, (size_t)(*sequence->largest - sequence->offset + 1));
            terms = sequence->list ? sequence->list(sequence->offset + (ll)count - 1, limits) : vector<Num>();
            if (!sequence->list) {
                const ComputeOne compute = compute_several(*sequence);
                for (size_t i = 0; i < count; i++) {
                    limits.tick(100);
                    terms.push_back(compute(Num(sequence->offset + (ll)i), limits));
                }
            }
            if (Num(last) < terms.back()) break;
            if (sequence->largest && sequence->offset + (ll)count - 1 >= *sequence->largest)
                throw EvalError(Failure::TooLarge, "it needs more terms of " + parts);
        }
        set<ll> seen;
        for (const Num &k : terms)
            if (Num(0) < k && !(Num(last) < k) && seen.insert(k.small()).second) add(k.small());
    }
    else if (starts_with(parts, "if ")) {
        const FormulaValue value_of = formula_in_n_and_k(parts.substr(3))(limits);
        for (ll k = 1; k <= last; k++) {
            limits.tick(20);
            const optional<Num> value = value_of(n, k);
            if (!value || !value->is_zero()) add(k);  // a fraction isn't 0 either
        }
    }
    else if (starts_with(parts, "values ")) {
        const auto [first, text] = read_values(parts);
        const FormulaValue value_of = formula_in_n_and_k(text)(limits);
        Num before = 0;
        ll repeated = 0;
        for (ll k = first;; k++) {
            limits.tick(20);
            const optional<Num> value = value_of(n, k);
            if (!value || *value < before) throw EvalError(Failure::Internal, "the values for the parts decrease");
            repeated = *value == before ? repeated + 1 : 0;
            if (repeated > 1000) throw EvalError(Failure::Internal, "the values for the parts don't increase");
            before = *value;
            if (Num(last) < before) break;
            if (!before.is_zero() && repeated == 0) add(before.small());
        }
    }
    else if (starts_with(parts, "k^")) {
        const ll e = read_number(parts.substr(2));
        if (e < 1) throw runtime_error("k^0 isn't a set of parts");
        for (ll k = 1;; k++) {
            i128 value = 1;
            for (ll i = 0; i < e && value <= last; i++) value *= k;
            if (value > last) break;
            add((ll)value);
        }
    }
    else if (parts.size() > 2 && parts.compare(parts.size() - 2, 2, "^k") == 0) {
        const bool of_n = parts == "n^k";
        const ll base = of_n ? n : read_number(parts.substr(0, parts.size() - 2));
        if (of_n && base < 2) {  // all powers of 1 are 1, and so is the first power of 0
            if (last >= 1) add(1);
            return;
        }
        if (base < 2) throw runtime_error("the base of B^k has to be at least 2");
        for (ll value = 1; value <= last; value *= base) {
            add(value);
            if (value > last / base) break;
        }
    }
    else if (const size_t mod = parts.find(" mod "); mod != string::npos) {
        const ll m = read_number(parts.substr(mod + 5));
        if (m < 1) throw runtime_error("mod 0");
        for (ll r : read_list(parts.substr(0, mod))) {
            if (r >= m) throw runtime_error("a remainder has to be below the modulus");
            for (ll k = r ? r : m; k <= last; k += m) add(k);
        }
    }
    else throw runtime_error("unknown set of parts: " + parts);
}

PartRule::Atom read_atom(string text) {
    PartRule::Atom atom;
    const vector<string> pieces = split(text, " where ");
    if (pieces.size() > 2) throw runtime_error("where is there twice");
    if (pieces.size() == 2) atom.where = pieces[1];
    text = pieces[0];
    if (starts_with(text, "not ")) atom.negated = true, text = text.substr(4);
    atom.text = text;
    if (!is_sequence(text)) {  // refuses an unknown set of parts, or a part 0, now and not at the first term
        Limits limits;
        visit_parts(text, 1, 1, nullptr, limits, [](ll) {});
    }
    if (!atom.where.empty()) formula_in_n_and_k(atom.where);  // throws if it can't be read
    return atom;
}

string without_index(const string &formula, const string &from, const string &to) {
    return regex_replace(formula, regex("\\b" + from + "\\b"), to);
}

}  // namespace

PartRule::PartRule(const string &text) {
    string parts = "all";
    for (const string &item : split(text, ";")) {
        const size_t sign = item.find_first_of("=<>");
        if (sign == string::npos) throw runtime_error("no = in " + item);
        const string key = item.substr(0, sign);
        const bool at_most = item.compare(sign, 2, "<=") == 0, at_least = item.compare(sign, 2, ">=") == 0;
        if ((at_most || at_least || item[sign] != '=') && key != "count") throw runtime_error("only count can have <= or >=");
        if (!at_most && !at_least && item[sign] != '=') throw runtime_error("count can have =, <= or >=");
        const string value = item.substr(sign + (at_most || at_least ? 2 : 1));
        if (value.empty()) throw runtime_error("nothing after " + key);
        if (key == "parts") parts = value;
        else if (key == "kinds") {
            if (is_list(value)) kinds = read_list(value);
            else kinds_formula = value, formula_in_n_and_k(value);
        }
        else if (key == "each") each = read_number(value);
        else if (key == "times") {
            if (has_n(value)) throw runtime_error("times can't depend on n");
            times = without_index(value, "m", "n");  // formulas with two indices have n and k
            formula_in_n_and_k(times);
        }
        else if (key == "count") {
            if (at_most || at_least) {
                count = read_number(value), count_rule = at_most ? Count::AtMost : Count::AtLeast;
                if (count == 0) throw runtime_error("count<=0 leaves only the empty partition, and count>=0 all");
            }
            else if (value == "even" || value == "odd") count_rule = value == "even" ? Count::Even : Count::Odd;
            else if (is_list(value)) count = read_number(value), count_rule = Count::Exactly;
            else {
                count_rule = Count::Formula;
                if (regex_search(value, regex("\\bk\\b"))) throw runtime_error("count is a formula in j and n");
                count_formula = without_index(value, "j", "k");
                formula_in_n_and_k(count_formula);
            }
        }
        else if (key == "with") with = read_list(value);
        else if (key == "least") least = value, formula_in_n_and_k(value);
        else if (key == "greatest") greatest = value, formula_in_n_and_k(value);
        else if (key == "order") {
            if (value != "partition" && value != "composition") throw runtime_error("unknown order " + value);
            composition = value == "composition";
        }
        else if (key == "zeros") {
            if (value != "1") throw runtime_error("zeros can only be 1");
            zeros = true;
        }
        else if (key == "gcd") {
            if (value != "1" && value != "common") throw runtime_error("gcd can only be 1 or common");
            (value == "1" ? coprime : common_factor) = true;
        }
        else if (key == "of") of = value, formula_in_n_and_k(value);
        else if (key == "empty") empty = read_number(value);
        else throw runtime_error("unknown part of a rule: " + key);
    }
    for (const string &group : split(parts, " and ")) {
        groups.emplace_back();
        for (const string &atom : split(group, " or ")) groups.back().push_back(read_atom(atom));
    }
    if (each && !times.empty()) throw runtime_error("each and times say the same");
    if (zeros && (!composition || each || !times.empty() || (count_rule != Count::Exactly && count_rule != Count::AtMost)))
        throw runtime_error("zeros=1 is for compositions with a count");
    if (!least.empty() || !greatest.empty()) {
        const bool table = count_rule != Count::Any && count_rule != Count::Even && count_rule != Count::Odd;
        if (composition || table || (!least.empty() && !greatest.empty()))
            throw runtime_error("least or greatest can't be with this");
    }
    if (listed() && (!kinds.empty() || !kinds_formula.empty()))
        throw runtime_error("a list of parts has its kinds in the list");
    if (groups.size() - 1 + with.size() > 6) throw runtime_error("too many parts that have to be there");
}

bool PartRule::each_term_alone() const {
    for (const auto &group : groups)
        if (any_of(group.begin(), group.end(), depends_on_n)) return true;
    return has_n(kinds_formula) || has_n(count_formula) || has_n(least) || has_n(greatest);
}

optional<vector<ll>> PartRule::listed() const {
    if (groups.size() != 1 || groups[0].size() != 1) return nullopt;
    const Atom &atom = groups[0][0];
    return is_list(atom.text) && !atom.negated && atom.where.empty() ? optional(read_list(atom.text)) : nullopt;
}

bool PartRule::is_fraction() const {
    return listed() && times.empty() && count_rule == Count::Any && with.empty() && least.empty() && greatest.empty() &&
           !coprime && !common_factor && !(composition && each) && !empty;
}

optional<PartRule::Bound> PartRule::bound() const {
    if (groups.size() != 1 || groups[0].size() != 1 || groups[0][0].negated) return nullopt;
    Bound result{*this, "", "", false};
    Atom &atom = result.base.groups[0][0];
    const bool is_if = atom.where.empty() && atom.text.starts_with("if ");
    string formula = is_if ? atom.text.substr(3) : atom.where, rest;
    static const regex BOUND("([^<>=]*\\bk\\b[^<>=]*)<(=?)([^<>=]*\\bn\\b[^<>=]*)"),
        K("\\bk\\b");
    smatch match;
    if (const auto at = formula.rfind(")*("); at != string::npos && formula.back() == ')') {  // (k>1)*(k^2<=n)
        rest = formula.substr(0, at + 1);
        formula = formula.substr(at + 3, formula.size() - at - 4);
    }
    if (!regex_match(formula, match, BOUND) || has_n(match[1]) || regex_search(match[3].first, match[3].second, K) || has_n(rest))
        return nullopt;
    result.left = match[1];
    result.right = match[3];
    result.strict = match[2].length() == 0;
    if (is_if) atom.text = rest.empty() ? "all" : "if " + rest;
    else atom.where = rest;
    return result.base.each_term_alone() ? nullopt : optional(result);
}

bool PartRule::is_plain() const {
    return groups.size() == 1 && groups[0].size() == 1 && groups[0][0].text == "all" && !groups[0][0].negated &&
           groups[0][0].where.empty() && kinds.empty() && kinds_formula.empty() && !each && times.empty() &&
           count_rule == Count::Any && with.empty() && least.empty() && greatest.empty() && !composition && !coprime &&
           !common_factor && !empty;
}

vector<int> PartRule::sources() const {
    vector<int> ids;
    for (const auto &group : groups)
        for (const Atom &atom : group)
            if (is_sequence(atom.text)) ids.push_back(read_a_number(atom.text));
    return ids;
}

vector<vector<ll>> PartRule::kinds_up_to(ll n, ll last, const FindSequence &find, Limits &limits) const {
    vector<vector<ll>> result;
    for (const auto &group : groups) {
        vector<ll> all(last + 1);
        for (const Atom &atom : group) {
            vector<ll> found(last + 1);
            visit_parts(atom.text, n, last, find, limits, [&](ll k) { found[k]++; });
            if (atom.negated)
                for (ll k = 1; k <= last; k++) found[k] = found[k] == 0;
            if (!atom.where.empty()) {
                const FormulaValue value_of = formula_in_n_and_k(atom.where)(limits);
                for (ll k = 1; k <= last; k++) {
                    if (!found[k]) continue;
                    limits.tick(20);
                    const optional<Num> value = value_of(n, k);
                    if (value && value->is_zero()) found[k] = 0;
                }
            }
            for (ll k = 1; k <= last; k++) all[k] = max(all[k], found[k]);
        }
        if (!kinds.empty())
            for (ll k = 1; k <= last; k++)
                if (all[k]) all[k] = kinds[min(k, (ll)kinds.size()) - 1];
        if (!kinds_formula.empty()) {
            const FormulaValue value_of = formula_in_n_and_k(kinds_formula)(limits);
            for (ll k = 1; k <= last; k++) {
                if (!all[k]) continue;
                limits.tick(20);
                const optional<Num> value = value_of(n, k);
                if (!value || *value < Num(0)) throw EvalError(Failure::Internal, "the kinds of a part aren't a number from 0 on");
                if (!value->is_small()) throw EvalError(Failure::TooLarge, "there are too many kinds of a part");
                all[k] = value->small();
            }
        }
        result.push_back(all);
    }
    return result;
}
