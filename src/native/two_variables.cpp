// Coefficients of power series in two variables. See two_variables.hpp.

#include "native/two_variables.hpp"

#include <algorithm>
#include <bit>
#include <map>
#include <stdexcept>

static constexpr ll SPARE = 8;               // dividing by a power of x costs some coefficients
static constexpr ll SPARE_TO_SOLVE = 24;     // and solving an equation needs more, see generating_functions.cpp
static constexpr ll MOST_NUMBERS = 1 << 26;  // of all polynomials together, for 256 MB

SeriesInTwo::SeriesInTwo(const string &text) : maker(read_series_in_two(text)) {}

namespace {

// The polynomials in y for some powers of x
class Polynomials {
public:
    Polynomials(const SeriesInTwoMaker &maker, vector<ll> exponents)
        : maker(maker), exponents(std::move(exponents)), size(this->exponents.back() + 1 + SPARE) {}

    ll size_of_field() const { return max(size, points) + SPARE_TO_SOLVE; }

    // Finds out how many places are enough, modulo one prime. With too few, the polynomials are wrong at one more place.
    void find_degree(Limits &limits) {
        // The degree is rarely above n^2 / 2 for x^n. Without a limit, a series such as 1/(1-y) would go on for a long time.
        const ll largest = exponents.back() + 2, most = 8 * largest * largest;
        ll below = 1 << 30;
        for (points = (ll)std::bit_ceil((uint64_t)largest);; points *= 2) {
            if (points > most) throw EvalError(Failure::Internal, "the coefficients aren't polynomials in y");
            if (points * (ll)exponents.size() > MOST_NUMBERS) throw EvalError(Failure::TooLarge, "the polynomials in y are too long");
            if (with_next_prime(size_of_field(), below, limits, [&](const Field &f) { return enough(f, modulo(f)); })) return;
        }
    }

    // The coefficients, for each of the exponents of x
    vector<Series> modulo(const Field &f) const {
        const Residue scale = elsewhere(f, 1);
        Series places((size_t)points);  // the values of scale * y at the roots of unity, in the order of the transform
        places[1] = scale;
        f.transform(places);
        vector<Series> rows(exponents.size(), Series((size_t)points));
        for (size_t i = 0; i < places.size(); i++) {
            const Series values = at(f, places[i]);
            for (size_t row = 0; row < rows.size(); row++) rows[row][i] = values[row];
        }
        const Residue back = f.invert(scale);
        for (Series &row : rows) {
            f.transform_back(row);
            Residue factor = f.one();
            for (Residue &coefficient : row) {
                coefficient = f.mul(coefficient, factor);
                factor = f.mul(factor, back);
            }
        }
        f.limits.tick(2 * points * (ll)rows.size());
        return rows;
    }

private:
    // Numbers without any pattern, so that a formula hardly ever divides by 0 there
    static Residue elsewhere(const Field &f, int which) { return f.power(f.from(which == 1 ? 271828182 : 314159265), 5); }

    Series at(const Field &f, Residue y) const {
        const Series all = maker(f, size, y);
        Series wanted;
        for (const ll exponent : exponents) wanted.push_back(all.at((size_t)exponent));
        return wanted;
    }

    bool enough(const Field &f, const vector<Series> &rows) const {
        const Residue y = elsewhere(f, 2);
        const Series right = at(f, y);
        f.limits.tick(points * (ll)rows.size());
        for (size_t row = 0; row < rows.size(); row++) {
            Residue value = 0;
            for (size_t i = rows[row].size(); i-- > 0;) value = f.add(f.mul(value, y), rows[row][i]);
            if (value != right[row]) return false;
        }
        return true;
    }

    const SeriesInTwoMaker &maker;
    const vector<ll> exponents;  // of x, in order
    const ll size;
    ll points = 2;
};

template <class Function>
auto with_enough_coefficients(Function function) {
    try {
        return function();
    }
    catch (const out_of_range &) {
        throw EvalError(Failure::Internal, "the power series has too few coefficients");
    }
}

}  // namespace

vector<Num> SeriesInTwo::coefficients(const vector<Place> &places, Limits &limits) const {
    map<ll, vector<size_t>> by_exponent;  // of x
    ll largest_factorial = 0;
    for (size_t i = 0; i < places.size(); i++) {
        if (places[i].x < 0 || places[i].y < 0) continue;
        by_exponent[places[i].x].push_back(i);
        for (const auto &factorials : {places[i].above, places[i].below})
            for (const ll n : factorials) {
                if (n < 0) throw EvalError(Failure::Internal, "the factorial of a negative number");
                largest_factorial = max(largest_factorial, n);
            }
    }
    vector<Num> result(places.size());
    if (by_exponent.empty()) return result;
    vector<ll> exponents;
    vector<size_t> order;  // which place each of the numbers is for
    for (const auto &[exponent, wanted] : by_exponent) {
        exponents.push_back(exponent);
        order.insert(order.end(), wanted.begin(), wanted.end());
    }
    return with_enough_coefficients([&] {
        Polynomials polynomials(maker, exponents);
        polynomials.find_degree(limits);
        const auto remainders = [&](const Field &f) {
            const vector<Series> rows = polynomials.modulo(f);
            Series wanted;
            size_t row = 0;
            for (const auto &[exponent, those] : by_exponent) {
                const Series &polynomial = rows[row++];
                for (const size_t i : those) {
                    const Place &place = places[i];
                    Residue value = place.y < (ll)polynomial.size() ? polynomial[(size_t)place.y] : 0;
                    for (const ll n : place.above) value = f.mul(value, f.factorial(n));
                    for (const ll n : place.below) value = f.mul(value, f.inverse_factorial(n));
                    wanted.push_back(value);
                }
            }
            return wanted;
        };
        const ll size = max(polynomials.size_of_field(), largest_factorial + 1);
        vector<BigInt> values = whole_numbers(order.size(), size, remainders, limits);
        for (size_t i = 0; i < order.size(); i++) result[order[i]] = Num(std::move(values[i]));
        return result;
    });
}

SeriesInTwo::Rows SeriesInTwo::rows(ll count, Limits &limits) const {
    vector<ll> exponents;
    for (ll i = 0; i < count; i++) exponents.push_back(i);
    return with_enough_coefficients([&] {
        Polynomials polynomials(maker, exponents);
        polynomials.find_degree(limits);
        ll below = 1 << 30;
        Rows result;
        result.remainders = with_next_prime(polynomials.size_of_field(), below, limits, [&](const Field &f) {
            vector<vector<ll>> all;
            for (const Series &row : polynomials.modulo(f)) {
                all.emplace_back();
                for (const Residue coefficient : row) all.back().push_back(f.remainder(coefficient));
            }
            return all;
        });
        result.prime = below;
        return result;
    });
}
