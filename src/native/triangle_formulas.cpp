// Triangles and arrays from a layout and a formula. See triangle_formulas.hpp.

#include "native/triangle_formulas.hpp"

#include <map>
#include <numeric>
#include <set>
#include <sstream>

#include "native/generating_functions.hpp"
#include "native/tools.hpp"

// ---- the layout ----

namespace {

// How a whole number that depends on n goes on: value(n + period) = value(n) + growth
struct Steps {
    ll period, growth;
};

constexpr ll LONGEST_PERIOD = 1000;

// only for sums, differences, multiples and quotients of n and numbers, with floor, ceiling and remainders. Nothing for others
optional<Steps> steps_of(const Node &node) {
    if (node.kind == '0') return node.number.is_small() ? optional(Steps{1, 0}) : nullopt;
    if (node.kind == 'v') return node.number.is_zero() ? optional(Steps{1, 1}) : nullopt;
    if (string("+-*%~fU").find(node.kind) == string::npos) return nullopt;
    // the divisor of a quotient or remainder
    const bool quotient = (node.kind == 'f' || node.kind == 'U') && node.parts[0].kind == '/';
    const vector<Node> &parts = quotient ? node.parts[0].parts : node.parts;
    const optional<Steps> x = steps_of(parts.front()), y = parts.size() > 1 ? steps_of(parts.back()) : Steps{1, 0};
    if (!x || !y) return nullopt;
    if (quotient || node.kind == '%') {
        const Node &divisor = parts.back();
        if (divisor.kind != '0' || divisor.number < Num(1) || divisor.number > Num(LONGEST_PERIOD)) return nullopt;
        const ll d = divisor.number.small(), shared = gcd(x->growth, d), period = x->period * (d / shared);
        if (period > LONGEST_PERIOD) return nullopt;
        return Steps{period, quotient ? x->growth / shared : 0};
    }
    if (node.kind == 'f' || node.kind == 'U') return x;
    if (node.kind == '~') return Steps{x->period, -x->growth};
    if (node.kind == '*') {
        const bool number_first = parts.front().kind == '0';
        const Node &factor = number_first ? parts.front() : parts.back();
        if (factor.kind != '0' || factor.number > Num(LONGEST_PERIOD)) return nullopt;
        const Steps &other = number_first ? *y : *x;
        return Steps{other.period, other.growth * factor.number.small()};
    }
    const ll period = lcm(x->period, y->period);
    if (period > LONGEST_PERIOD) return nullopt;
    const ll left = x->growth * (period / x->period), right = y->growth * (period / y->period);
    return Steps{period, node.kind == '+' ? left + right : left - right};
}

ll read_small(const string &text) {
    size_t used = 0;
    const ll number = text.empty() ? 0 : stoll(text, &used);
    if (text.empty() || used != text.size()) throw runtime_error("a number of the layout is wrong");
    return number;
}

}  // namespace

Layout::Layout(const string &text, const FindSequence &find) {
    vector<string> words;
    istringstream items(text);
    for (string item; items >> item;) words.push_back(item);
    if (words.empty()) throw runtime_error("the layout is missing");
    kind = words[0] == "rows" ? 'r' : words[0] == "up" ? 'u' : words[0] == "down" ? 'd' : ' ';
    const size_t needed = kind == 'r' ? 4 : 3;
    if (kind == ' ' || words.size() < needed || words.size() > needed + 1) throw runtime_error("bad layout " + text);
    first_n = read_small(words[1]);
    if (words.size() > needed) largest = read_small(words[needed]);
    if (kind != 'r') {
        first_k = read_small(words[2]);
        return;
    }
    from.emplace(words[2], find);
    to.emplace(words[3], find);
    Limits limits;
    find_steady(limits);
}

void Layout::find_steady(Limits &limits) {
    const optional<Steps> left = steps_of(from->tree()), right = steps_of(to->tree());
    if (!left || !right) return;
    const ll period = lcm(left->period, right->period);
    if (period > LONGEST_PERIOD) return;
    const ll growth = right->growth * (period / right->period) - left->growth * (period / left->period);
    if (growth < 0) throw runtime_error("the rows of the layout get shorter");
    vector<ll> sizes;
    for (ll i = 0; i < period; i++) sizes.push_back(size_of(i, limits));
    if (growth == 0 && accumulate(sizes.begin(), sizes.end(), 0LL) == 0) throw runtime_error("the rows of the layout are empty");
    steady = {period, growth, sizes};
}

ll Layout::first_column(ll which, Limits &limits) const {
    const Num column = from->at(first_n + which, 0, limits);
    if (!column.is_small()) throw EvalError(Failure::TooLarge, "a column got far too large");
    return column.small();
}

ll Layout::size_of(ll which, Limits &limits) const {
    if (kind != 'r') return which + 1;
    const Num size = to->at(first_n + which, 0, limits) - first_column(which, limits) + 1;
    if (size.sign() < 0) throw EvalError(Failure::Internal, "a row has less than no entries");
    // A row that is too long for 64 bits has more entries than any index that anybody asks for.
    return size > Num(4 * HUGE_ROWS) ? 4 * HUGE_ROWS : size.small();
}

const Layout::Row &Layout::row(ll which, Limits &limits) {
    while ((ll)rows.size() <= which) {
        const ll next = (ll)rows.size();
        const ll start = rows.empty() ? 0 : min(4 * HUGE_ROWS, rows.back().start + rows.back().size);
        rows.push_back({start, size_of(next, limits), kind == 'r' ? first_column(next, limits) : 0});
        limits.tick(20);
    }
    return rows[(size_t)which];
}

Layout::Place Layout::locate(ll index, Limits &limits) {
    if (kind != 'r') {
        const ll which = (isqrt(8 * index + 1) - 1) / 2;
        return {which, index - which * (which + 1) / 2};
    }
    if (!steady) {
        ll low = 0;
        if (!rows.empty() && rows.back().start > index) {  // it is in one of the rows that are known already
            const auto after = upper_bound(rows.begin(), rows.end(), index,
                                           [](ll value, const Row &row) { return value < row.start; });
            low = after - rows.begin() - 1;
        }
        else low = max((ll)rows.size() - 1, 0LL);
        while (row(low, limits).start + row(low, limits).size <= index) low++;
        return {low, index - row(low, limits).start};
    }
    // the first t periods together have t * block + growth * period * t (t - 1) / 2 entries
    const i128 block = accumulate(steady->sizes.begin(), steady->sizes.end(), 0LL), step = (i128)steady->growth * steady->period;
    const auto before = [&](ll t) { return t * block + step * ((i128)t * (t - 1) / 2); };
    ll low = 0, high = 1;
    while (before(high) <= index) high *= 2;
    while (high - low > 1) {
        const ll middle = low + (high - low) / 2;
        (before(middle) <= index ? low : high) = middle;
    }
    ll left = (ll)(index - before(low));
    for (ll i = 0;; i++) {
        const ll size = steady->sizes[(size_t)i] + steady->growth * low;
        if (left < size) return {low * steady->period + i, left};
        left -= size;
    }
}

Layout::Entry Layout::entry(const Place &place, Limits &limits) {
    if (kind == 'u') return {first_n + place.row - place.position, first_k + place.position};
    if (kind == 'd') return {first_n + place.position, first_k + place.row - place.position};
    const bool known = place.row < (ll)rows.size();
    return {first_n + place.row, (known ? rows[(size_t)place.row].first_column : first_column(place.row, limits)) + place.position};
}

optional<Layout::Place> Layout::find(ll n, ll k, ll last_row, Limits &limits) {
    if (n < first_n) return nullopt;
    if (kind != 'r') {
        if (k < first_k) return nullopt;
        const ll which = (n - first_n) + (k - first_k);
        return Place{which, which > last_row ? 0 : kind == 'u' ? k - first_k : n - first_n};
    }
    const ll which = n - first_n;
    if (which > last_row) return Place{which, 0};
    const Row &found = row(which, limits);
    if (k < found.first_column || k - found.first_column >= found.size) return nullopt;
    return Place{which, k - found.first_column};
}

// The start of a row without those before it, if the rows grow in steady steps
optional<ll> Layout::index_of(ll n, ll k, Limits &limits) {
    if (n < first_n || (kind != 'r' && k < first_k)) return nullopt;
    if (kind != 'r') {
        const i128 which = (i128)(n - first_n) + (k - first_k), index = which * (which + 1) / 2 + (kind == 'u' ? k - first_k : n - first_n);
        if (index >= HUGE_ROWS) throw EvalError(Failure::TooLarge, "it needs an entry that is too far away");
        return (ll)index;
    }
    const ll which = n - first_n;
    if (!steady) {
        const Row &found = row(which, limits);
        if (k < found.first_column || k - found.first_column >= found.size) return nullopt;
        return found.start + (k - found.first_column);
    }
    const ll first = first_column(which, limits), t = which / steady->period, i = which % steady->period;
    if (k < first || k - first >= steady->sizes[(size_t)i] + steady->growth * t) return nullopt;
    i128 index = (i128)(k - first) + (i128)steady->growth * i * t;
    for (ll j = 0; j < steady->period; j++) index += (i128)steady->sizes[(size_t)j] * (t + (j < i));
    index += (i128)steady->growth * steady->period * ((i128)t * (t - 1) / 2);
    if (index >= HUGE_ROWS) throw EvalError(Failure::TooLarge, "it needs an entry that is too far away");
    return (ll)index;
}

// ---- a formula with other entries ----

namespace {

// for an entry in the same row that needs another one first
struct NotKnownYet {};

bool has_entries(const Node &node) {
    return node.kind == '2' || any_of(node.parts.begin(), node.parts.end(), has_entries);
}

// the c of n+c, n-c or n, or the same for k. Nothing for anything else
optional<ll> shift_from(const Node &node, ll index) {
    const auto is_index = [&](const Node &part) { return part.kind == 'v' && part.number == Num(index); };
    if (is_index(node)) return 0;
    if ((node.kind != '+' && node.kind != '-') || !is_index(node.parts[0]) || node.parts[1].kind != '0' ||
        !node.parts[1].number.is_small())
        return nullopt;
    return node.kind == '+' ? node.parts[1].number.small() : -node.parts[1].number.small();
}

// How many rows back the formula needs, if that is a fixed number. Otherwise nothing.
optional<ll> rows_back(const Node &node, bool by_antidiagonals) {
    ll most = 0;
    if (node.kind == '2') {
        const optional<ll> down = shift_from(node.parts[0], 0);
        const optional<ll> right = by_antidiagonals ? shift_from(node.parts[1], 1) : 0;
        if (!down || !right) return nullopt;
        most = -(*down + *right);
    }
    for (const Node &part : node.parts) {
        const optional<ll> needed = rows_back(part, by_antidiagonals);
        if (!needed) return nullopt;
        most = max(most, *needed);
    }
    return most;
}

// Everything to calculate the terms of one sequence. Each calculation makes a copy of it, because it remembers a lot.
struct Triangle {
    static constexpr ll MOST_LIMBS = 50000000;  // of all entries that are kept, 200 MB

    Layout layout;
    EntryFormula formula;
    vector<Num> first;
    optional<ll> back;  // see rows_back

    vector<Num> found = {};  // all entries, by index
    vector<char> known = {};  // which ones of the current row
    ll current = 0;

    Num earlier(ll n, ll k, Limits &limits) {
        const auto place = layout.find(n, k, current, limits);
        if (!place) return 0;
        if (place->row > current || (place->row == current && !known[(size_t)place->position])) throw NotKnownYet();
        return found[(size_t)(layout.row(place->row, limits).start + place->position)];
    }

    void fill_row(const Layout::Row &row, bool forward, const EntryFormula::Earlier &get, Limits &limits) {
        fill(known.begin(), known.end(), 0);
        for (ll i = 0; i < row.size; i++) {
            const ll position = forward ? i : row.size - 1 - i, index = row.start + position;
            if (index < (ll)first.size()) found[(size_t)index] = first[(size_t)index];
            else {
                const auto [n, k] = layout.entry({current, position}, limits);
                found[(size_t)index] = formula.at(n, k, limits, &get);
            }
            known[(size_t)position] = 1;
        }
    }

    // The entries of all rows up to the one with this index. Without "all", only those of the last row are certain to be there.
    void calculate(ll index, bool all, Limits &limits) {
        const EntryFormula::Earlier get = [&](ll n, ll k) { return earlier(n, k, limits); };
        ll limbs = 0;
        for (current = 0;; current++) {
            const Layout::Row row = layout.row(current, limits);
            if (row.start > index) break;
            if (row.size > 100000000) throw EvalError(Failure::TooLarge, "a row has too many entries");
            found.resize((size_t)(row.start + row.size));
            known.resize((size_t)row.size);
            try {
                fill_row(row, true, get, limits);
            }
            catch (const NotKnownYet &) {  // each entry can need the one to the right of it
                try {
                    fill_row(row, false, get, limits);
                }
                catch (const NotKnownYet &) {
                    throw EvalError(Failure::Internal, "the formula needs an entry that isn't known yet");
                }
            }
            for (ll i = row.start; i < row.start + row.size; i++) limbs += found[(size_t)i].limbs();
            if (!all && back && current >= *back) {
                const Layout::Row old = layout.row(current - *back, limits);
                if (*back > 0)
                    for (ll i = old.start; i < old.start + old.size; i++) {
                        limbs -= found[(size_t)i].limbs();
                        found[(size_t)i] = 0;
                    }
            }
            if (limbs > MOST_LIMBS) throw EvalError(Failure::TooLarge, "the entries before it need too much memory");
        }
    }
};

}  // namespace

// ---- a power series ----

// An exponent, which has to be small
static ll small_value(const EntryFormula &formula, const Layout::Entry &entry, Limits &limits) {
    const Num value = formula.at(entry.n, entry.k, limits);
    if (!value.is_small()) throw EvalError(Failure::TooLarge, "an exponent got far too large");
    return value.small();
}

optional<SeriesOfPairs> SeriesOfPairs::read(const string &formula) {
    const size_t start = formula.find("[x^"), end = formula.find(']'), middle = formula.find("*y^");
    if (start == string::npos || end == string::npos || middle == string::npos || middle < start || middle > end) return nullopt;
    SeriesOfPairs series;
    series.power = formula.substr(start + 3, middle - start - 3);
    series.other = formula.substr(middle + 3, end - middle - 3);
    series.text = formula.substr(end + 1);
    // the factorials before it: n, k or something in brackets, with a ! after each
    bool divided = false;
    for (size_t at = 0; at < start;) {
        if (at > 0) {
            if (formula[at] != '*' && formula[at] != '/') throw runtime_error("something else than factorials before a power series");
            divided = formula[at++] == '/';
        }
        const size_t mark = formula.find('!', at);
        if (mark == string::npos || mark > start || mark == at) throw runtime_error("something else than factorials before a power series");
        (divided ? series.below : series.above).push_back(formula.substr(at, mark - at));
        at = mark + 1;
    }
    vector<string> indices = series.above;
    indices.insert(indices.end(), series.below.begin(), series.below.end());
    indices.insert(indices.end(), {series.power, series.other});
    for (const string &index : indices)
        if (EntryFormula(index).has_real_numbers()) throw runtime_error("an exponent of x isn't a whole number");
    return series;
}

PlacesOfPairs::PlacesOfPairs(const SeriesOfPairs &series)
    : above(series.above.begin(), series.above.end()), below(series.below.begin(), series.below.end()),
      power(series.power), other(series.other) {}

SeriesInTwo::Place PlacesOfPairs::find(const Layout::Entry &entry, Limits &limits) const {
    SeriesInTwo::Place place{small_value(power, entry, limits), small_value(other, entry, limits)};
    if (place.x < 0 || place.y < 0) return place;  // it is 0, also if a factorial has no value
    for (const EntryFormula &index : above) place.above.push_back(small_value(index, entry, limits));
    for (const EntryFormula &index : below) place.below.push_back(small_value(index, entry, limits));
    return place;
}

optional<SeriesOfLines> SeriesOfLines::read(const string &formula) {
    const size_t start = formula.find("[x^"), end = formula.find(']');
    if (start == string::npos || end == string::npos || end < start) return nullopt;
    const string inside = formula.substr(start + 3, end - start - 3), before = formula.substr(0, start);
    const size_t comma = inside.find(",N=");
    const string power = inside.substr(0, comma);
    if (!before.empty() && before != power + "!") return nullopt;
    if (comma == string::npos && power != "n" && power != "k") throw runtime_error("the series doesn't say what N is");
    SeriesOfLines series;
    series.factorials = !before.empty();
    series.power = power;
    series.other = comma != string::npos ? inside.substr(comma + 3) : power == "n" ? "k" : "n";
    series.text = formula.substr(end + 1);
    for (const string &index : {series.power, series.other})
        if (EntryFormula(index).has_real_numbers()) throw runtime_error("an exponent of x isn't a whole number");
    return series;
}

vector<Num> SeriesOfLines::coefficients(ll line, ll first, ll last, Limits &limits) const {
    vector<Num> values((size_t)(max(min(last, -1LL) - first + 1, 0LL)));
    if (last < 0) return values;
    for (Num &value : coefficients_of(text, factorials, line, max(first, 0LL), last, limits)) values.push_back(std::move(value));
    return values;
}

// The parts of if(condition,value,other), or nothing for anything else
static vector<string> parts_of_if(const string &formula) {
    if (!formula.starts_with("if(") || formula.back() != ')') return {};
    vector<string> parts(1);
    int depth = 0;
    for (size_t i = 3; i + 1 < formula.size(); i++) {
        const char c = formula[i];
        depth += (c == '(' || c == '[') - (c == ')' || c == ']');
        if (depth < 0) return {};  // the bracket ends before
        if (c == ',' && depth == 0) parts.emplace_back();
        else parts.back() += c;
    }
    return parts.size() == 3 ? parts : vector<string>{};
}

optional<SeriesInPieces> SeriesInPieces::read(const string &formula) {
    if (Program::is_one(formula) || formula.find("[x^") == string::npos) return nullopt;
    SeriesInPieces result;
    string left = formula;
    const auto add = [&](const string &condition, const string &text) {
        const optional<SeriesOfPairs> pairs = SeriesOfPairs::read(text);
        const optional<SeriesOfLines> series = pairs ? nullopt : SeriesOfLines::read(text);
        if (!series && !pairs && text.find("[x^") != string::npos) throw runtime_error("a power series inside of a formula");
        result.pieces.push_back({condition, series, pairs, series || pairs ? "" : text});
    };
    for (vector<string> parts; !(parts = parts_of_if(left)).empty(); left = parts[2]) add(parts[0], parts[1]);
    add("", left);
    return result;
}

SeriesInPieces::Places::Places(const SeriesInPieces &series) {
    for (const Piece &piece : series.pieces) {
        Formulas formulas;
        if (!piece.condition.empty()) formulas.condition.emplace(piece.condition);
        if (piece.series) {
            formulas.power.emplace(piece.series->power);
            formulas.other.emplace(piece.series->other);
        }
        else if (piece.pairs) formulas.pairs.emplace(*piece.pairs);
        else formulas.value.emplace(piece.formula);
        pieces.push_back(std::move(formulas));
    }
}

SeriesInPieces::Places::Place SeriesInPieces::Places::find(const Layout::Entry &entry, Limits &limits) const {
    size_t which = 0;
    while (pieces[which].condition && pieces[which].condition->at(entry.n, entry.k, limits).is_zero()) which++;
    const Formulas &piece = pieces[which];
    if (piece.value) return {.piece = which, .value = piece.value->at(entry.n, entry.k, limits)};
    if (piece.pairs) return {.piece = which, .pair = piece.pairs->find(entry, limits)};
    return {.piece = which, .line = small_value(*piece.other, entry, limits), .exponent = small_value(*piece.power, entry, limits)};
}

// ---- comparing with known entries ----

FromKnownEntries::FromKnownEntries(const Layout &layout, const EntryFormula &formula, const vector<Num> &known)
    : layout(layout), formula(formula), known(known), recurrence(::has_entries(formula.tree())) {}

Layout::Entry FromKnownEntries::entry(ll index, Limits &limits) { return layout.entry(layout.locate(index, limits), limits); }

Num FromKnownEntries::at(ll index, Limits &limits) {
    const Layout::Place place = layout.locate(index, limits);
    const auto [n, k] = layout.entry(place, limits);
    if (!recurrence) return formula.at(n, k, limits);
    const EntryFormula::Earlier get = [&](ll row, ll column) -> Num {
        const auto found = layout.find(row, column, place.row, limits);
        if (!found) return 0;
        const ll other = found->row > place.row ? index : layout.row(found->row, limits).start + found->position;
        if (other == index || other >= (ll)known.size()) throw EvalError(Failure::Internal, "the formula needs an entry that isn't known yet");
        return known[(size_t)other];
    };
    return formula.at(n, k, limits, &get);
}

// ---- the sequences ----

static ll place_in(const Num &n, ll offset) { return (n - Num(offset)).small(); }

static string description(const SeriesInPieces &series) {
    string text;
    for (const SeriesInPieces::Piece &piece : series.pieces) {
        if (piece.series) {
            const SeriesOfLines &lines = *piece.series;
            text += "the coefficient of x^" + lines.power + (lines.factorials ? " times " + lines.power + "!" : "") + " in " + lines.text +
                    ", where N is " + lines.other;
        }
        else if (piece.pairs) {
            const SeriesOfPairs &pairs = *piece.pairs;
            text += "the coefficient of x^" + pairs.power + " y^" + pairs.other;
            for (const string &index : pairs.above) text += " times " + index + "!";
            for (const string &index : pairs.below) text += " divided by " + index + "!";
            text += " in " + pairs.text + ", from its values for many y";
        }
        else text += piece.formula;
        text += piece.condition.empty() ? "" : " if " + piece.condition + ", and otherwise ";
    }
    return text + ". Calculates the power series modulo many primes, then puts the whole number back together.";
}

static NativeSequence from_series(const Layout &layout, const SeriesInPieces &series, ll offset, const vector<Num> &first) {
    for (const SeriesInPieces::Piece &piece : series.pieces) {
        if (piece.series) read_series(piece.series->text);  // throws if it can't be read
        if (piece.pairs) SeriesInTwo{piece.pairs->text};
    }
    SeriesInPieces::Places{series};
    NativeSequence sequence;
    // the values for many y give all powers of x up to the last one, so one term takes as long as the list
    sequence.slow_alone = any_of(series.pieces.begin(), series.pieces.end(), [](const auto &piece) { return piece.pairs.has_value(); });
    sequence.method = description(series);
    sequence.compute = [=](const Num &n, Limits &limits) {
        const ll index = place_in(n, offset);
        if (index < (ll)first.size()) return first[(size_t)index];
        Layout places = layout;
        const auto found = SeriesInPieces::Places(series).find(places.entry(places.locate(index, limits), limits), limits);
        if (const optional<SeriesOfPairs> &pairs = series.pieces[found.piece].pairs)
            return SeriesInTwo(pairs->text).coefficients({found.pair}, limits)[0];
        const optional<SeriesOfLines> &lines = series.pieces[found.piece].series;
        return lines ? lines->coefficients(found.line, found.exponent, found.exponent, limits)[0] : found.value;
    };
    sequence.list = [=](ll n, Limits &limits) {  // all of one line at once
        Layout places = layout;
        const SeriesInPieces::Places of_entry(series);
        map<pair<size_t, ll>, vector<pair<ll, size_t>>> lines;  // for each piece and line the exponents, and where they go
        map<size_t, pair<vector<SeriesInTwo::Place>, vector<size_t>>> pairs;  // for each piece, the same for series in x and y
        vector<Num> found(first.begin(), first.begin() + (ptrdiff_t)min((ll)first.size(), n - offset + 1));
        found.resize((size_t)(n - offset + 1));
        for (ll row = 0, index = 0; index <= n - offset; row++) {
            const ll size = places.row(row, limits).size;
            for (ll position = 0; position < size && index <= n - offset; position++, index++) {
                if (index < (ll)first.size()) continue;
                const auto place = of_entry.find(places.entry({row, position}, limits), limits);
                if (series.pieces[place.piece].series) lines[{place.piece, place.line}].push_back({place.exponent, (size_t)index});
                else if (series.pieces[place.piece].pairs) {
                    pairs[place.piece].first.push_back(place.pair);
                    pairs[place.piece].second.push_back((size_t)index);
                }
                else found[(size_t)index] = place.value;
            }
        }
        for (const auto &[line, wanted] : lines) {
            const auto [least, most] = minmax_element(wanted.begin(), wanted.end());
            const vector<Num> values =
                series.pieces[line.first].series->coefficients(line.second, least->first, most->first, limits);
            for (const auto &[exponent, index] : wanted) found[index] = values[(size_t)(exponent - least->first)];
        }
        for (const auto &[piece, wanted] : pairs) {
            vector<Num> values = SeriesInTwo(series.pieces[piece].pairs->text).coefficients(wanted.first, limits);
            for (size_t i = 0; i < values.size(); i++) found[wanted.second[i]] = std::move(values[i]);
        }
        return found;
    };
    return sequence;
}

static NativeSequence from_entries(const Layout &layout, const string &text, ll offset, const vector<Num> &first, const FindSequence &find) {
    const EntryFormula formula(text, find);
    NativeSequence sequence;
    sequence.method = text;
    if (has_entries(formula.tree())) {
        const auto triangle =
            make_shared<const Triangle>(Triangle{layout, formula, first, rows_back(formula.tree(), layout.by_antidiagonals())});
        sequence.method += layout.by_antidiagonals() ? ", one antidiagonal after the other." : ", one row after the other.";
        sequence.compute = [=](const Num &n, Limits &limits) {
            Triangle work = *triangle;
            work.calculate(place_in(n, offset), false, limits);
            return work.found[(size_t)place_in(n, offset)];
        };
        sequence.list = [=](ll n, Limits &limits) {
            Triangle work = *triangle;
            work.calculate(n - offset, true, limits);
            work.found.resize((size_t)(n - offset + 1));
            return std::move(work.found);
        };
        sequence.slow_alone = true;
        return sequence;
    }
    if (formula.is_program()) sequence.method += ". Each function in it remembers its values.";
    else sequence.method += ", with exact fractions.";
    if (formula.has_real_numbers())
        sequence.method += " Real numbers in it get a bound on their error, and more digits until the result is certain.";
    const auto one = [offset, first](const Num &n, Layout &places, const EntryFormula &entries, Limits &limits) {
        const ll index = place_in(n, offset);
        if (index < (ll)first.size()) return first[(size_t)index];
        const auto [row, column] = places.entry(places.locate(index, limits), limits);
        return entries.at(row, column, limits);
    };
    sequence.compute = [=](const Num &n, Limits &limits) {
        Layout places = layout;
        return one(n, places, EntryFormula(formula), limits);
    };
    sequence.remembering = [=]() -> ComputeOne {
        return [one, places = make_shared<Layout>(layout), entries = EntryFormula(formula)](const Num &n, Limits &limits) {
            return one(n, *places, entries, limits);
        };
    };
    return sequence;
}

// The A-numbers in a text
static vector<int> sequences_in(const string &text) {
    set<int> ids;
    for (size_t at = text.find('A'); at != string::npos; at = text.find('A', at + 1))
        if (at + 1 < text.size() && isdigit((unsigned char)text[at + 1])) ids.insert(stoi(text.substr(at + 1, 6)));
    return {ids.begin(), ids.end()};
}

NativeSequence triangle_sequence(const string &layout_text, const string &formula, ll offset, const vector<Num> &first, const FindSequence &find) {
    const Layout layout(layout_text, find);
    const optional<SeriesInPieces> series = SeriesInPieces::read(formula);
    NativeSequence sequence =
        series ? from_series(layout, *series, offset, first) : from_entries(layout, formula, offset, first, find);
    sequence.method = string("Finds ") + (layout.by_antidiagonals() ? "the antidiagonal" : "the row n and the column k") +
                      " of the term. Then T(n,k) = " + sequence.method;
    sequence.offset = offset;
    sequence.largest = layout.largest ? *layout.largest : HUGE_ROWS;
    sequence.from_oeis = true;
    sequence.layout = layout_text;
    sequence.sources = sequences_in(layout_text + " " + formula);
    return sequence;
}

// A row such as A008277,1,triangle,,rows 1 1 n 2001000,1,k*T(n-1,k)+T(n-1,k-1)
// The columns have the layout, the first entries, which the formula doesn't have to give, and the formula. A recurrence and a
// power series need a largest index.
NativeSequence read_triangle(const TableRow &row, const FindSequence &find) {
    if (!row.status.empty()) throw runtime_error("a triangle has no status");
    const NativeSequence sequence = triangle_sequence(row.coefficients, row.formula, row.offset, read_numbers(row.first_terms), find);
    if (*sequence.largest < row.offset) throw runtime_error("the largest n of a triangle is too small");
    if (sequence.list && *sequence.largest == HUGE_ROWS) throw runtime_error("this triangle needs a largest n");
    return sequence;
}
