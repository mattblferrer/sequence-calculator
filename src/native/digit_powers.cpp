// The family DF, digit functions, part 4: powers that begin or end with some digits, more look and say, concatenations,
// and squares with a pattern in their digits. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <cmath>
#include <set>

#include "native/constants.hpp"
#include "native/digit_tools.hpp"
#include "num/big_math.hpp"

using namespace digit_tools;

namespace {

using u128 = unsigned __int128;
using ull = unsigned long long;

// ---- the least power that begins with n ----

// The least x >= 0 with low <= (a x mod m) <= high, for 0 <= low <= high < m, or nothing if there is none. Like Euclid's
// algorithm: if no multiple of a is in the range, how often a x goes past m is the same question mod a.
optional<BigInt> first_in_range(BigInt a, const BigInt &m, BigInt low, BigInt high, Limits &limits) {
    limits.tick(10);
    if (low.is_zero()) return BigInt(0);
    a %= m;
    if (a.is_zero()) return nullopt;
    if (a * 2 > m) {
        a = m - a;
        const BigInt mirrored = m - high;
        high = m - low, low = mirrored;
    }
    const BigInt steps = (low + a - BigInt(1)) / a;
    if (steps * a <= high) return steps;
    const optional<BigInt> rounds = first_in_range((a - m % a) % a, a, low % a, high % a, limits);
    if (!rounds) return nullopt;
    return (m * *rounds + low + a - BigInt(1)) / a;
}

bool power_of_10(const string &text) { return text[0] == '1' && text.find_first_not_of('0', 1) == string::npos; }

// The least k >= first where 10^(k slope + shift) begins with the digits of n. Both are given as expressions, and the
// exponent can also be wrong by 10^-(places - 2 D - 11) for a number n with D digits. Nothing if that isn't exact enough.
optional<BigInt> least_exponent(const Num &n, const string &slope, const string &shift, ll first, ll places, Limits &limits) {
    const ll digits = n.digits();
    const BigInt m = big_pow(10, places, limits), whole = m * BigInt(digits - 1);
    const Num after = n + 1;
    // the exponents where the first digits are n: from log10(n) to log10(n + 1), without the whole part
    const BigInt low = power_of_10(n.to_string())
                           ? BigInt(0)
                           : floor_scaled("log(" + n.to_string() + ")/log(10)", 10, places, limits) - whole;
    const BigInt high = power_of_10(after.to_string())
                            ? m
                            : floor_scaled("log(" + after.to_string() + ")/log(10)", 10, places, limits) - whole;
    const BigInt a = floor_scaled(slope, 10, places, limits);
    const BigInt start = a * BigInt(first) + (shift.empty() ? BigInt(0) : floor_scaled(shift, 10, places, limits));
    const BigInt error = big_pow(10, 2 * digits + 10, limits);  // of a k, for k up to half of this

    auto search = [&](const BigInt &from, const BigInt &to) -> optional<BigInt> {
        if (from > to) return nullopt;
        const BigInt x = ((from - start) % m + m) % m, y = ((to - start) % m + m) % m;
        if (x > y) return BigInt(0);  // the range goes past m, so 0 is in it
        return first_in_range(a, m, x, y, limits);
    };
    const optional<BigInt> surely = search(low + error, high - error), maybe = search(low - error, high + error);
    if (!surely || !maybe || *surely != *maybe || *surely * 2 > error) return nullopt;
    return *surely + BigInt(first);
}

// A018856 and others: the least k where b^k begins with n, for b < 10: https://oeis.org/A018856
Num least_power(const Num &n, ll base, Limits &limits) {
    // Only one power is in [n, b n), and it begins with n if it is n. Later ones are never n 10^j or (n + 1) 10^j, as b
    // has no factor 5, or no factor 2, so the logarithms never hit the ends of the range exactly.
    BigInt power = 1;
    ll k = 0;
    for (; Num(power) < n; k++) power *= base;
    if (Num(power) == n) return k;
    if (Num(power) == n + 1) k++;
    const string slope = "log(" + to_string(base) + ")/log(10)";
    for (ll places = 3 * n.digits() + 20;; places *= 2)
        if (const auto found = least_exponent(n, slope, "", k, places, limits)) return *found;
}

// A020344: the least k where the Fibonacci number F(k) begins with n: https://oeis.org/A020344
// F(k) is phi^k / sqrt(5), with a relative error of phi^(-2k).
Num least_fibonacci(const Num &n, Limits &limits) {
    if (n == Num(0)) return 0;
    const string digits = n.to_string();
    BigInt now = 1, next = 1;
    ll k = 1;
    for (ll places = 3 * n.digits() + 20;; places *= 2) {
        const ll exact_from = 5 * (places - 2 * n.digits() - 10) / 2 + 10;
        for (; k < exact_from; k++) {
            if (now.to_string().compare(0, digits.size(), digits) == 0) return k;
            limits.tick((ll)now.a.size());
            swap(now, next), next += now;
        }
        if (const auto found = least_exponent(n, "log((1+sqrt(5))/2)/log(10)", "1-log(5)/(2*log(10))", k, places, limits))
            return *found;
    }
}

// A018851 and others: the least k where k^e begins with n: https://oeis.org/A018851
Num least_base(const Num &n, ll exponent, Limits &limits) {
    if (n == Num(0)) return 0;
    for (BigInt low = n.to_big(), size = 1;; low *= 10, size *= 10) {  // k^e from low to low + size - 1
        BigInt k = big_root(low, exponent, limits);
        BigInt power = big_pow(k, exponent, limits);
        if (power < low) k += BigInt(1), power = big_pow(k, exponent, limits);
        if (power < low + size) return k;
    }
}

// A018801: the least k where k (k + 1) / 2 begins with n: https://oeis.org/A018801
Num least_triangular(const Num &n, Limits &limits) {
    for (BigInt low = n.to_big(), size = 1;; low *= 10, size *= 10) {
        BigInt k = (big_root(low * 8 + BigInt(1), 2, limits) - BigInt(1)) / 2;
        if (k * (k + BigInt(1)) < low * 2) k += BigInt(1);
        if (k * (k + BigInt(1)) < (low + size) * 2) return k;
    }
}

// ---- the last digits of powers ----

// The x with n digits, maybe with zeros in front, where x^2 ends in x and x ends in 6: https://oeis.org/A016090
// 3 x^2 - 2 x^3 is right for twice as many digits as x.
BigInt automorphic_6(ll n, Limits &limits) {
    BigInt x = 6;
    for (ll right = 1; right < n;) {
        right = min(2 * right, n);
        const BigInt ten = big_pow(10, right, limits), square = big_mul(x, x, limits) % ten;
        tick_division(square, ten, limits);
        x = ((square * 3 - big_mul(square, x, limits) * 2) % ten + ten) % ten;
    }
    return x;
}

vector<Num> last_digits(const BigInt &x, ll count) {  // from the last one on
    string text = reversed(x.to_string());
    text.resize(count, '0');
    vector<Num> digits;
    for (char c : text) digits.push_back(c - '0');
    return digits;
}
vector<Num> digits_of_automorphic_6(ll last, Limits &limits) { return last_digits(automorphic_6(last + 1, limits), last + 1); }
// A018247 ends in 5. It is 1 minus the one that ends in 6: https://oeis.org/A018247
vector<Num> digits_of_automorphic_5(ll last, Limits &limits) {
    return last_digits(big_pow(10, last + 1, limits) + BigInt(1) - automorphic_6(last + 1, limits), last + 1);
}

// A023396 and others: the only number with n digits, all of them the given even or odd one, that 2^n divides:
// https://oeis.org/A023396. A larger power of 2 ends in such a number. If 2^n q is the number, its next digit d has to make
// q + 5^n d even.
ComputeAll power_of_2_endings(int even, int odd) {
    return [=](ll last, Limits &limits) {
        vector<Num> digits;
        BigInt q = 0, five = 1;
        while ((ll)digits.size() < last) {
            const int digit = digits.empty() || !q.is_odd() ? even : odd;
            digits.push_back(digit);
            q = (q + five * digit) / 2;
            five *= 5;
            limits.tick(4 * (ll)five.a.size());
        }
        return digits;
    };
}

// ---- how long a number is ----

BigInt floor_of(const string &expression, Limits &limits) { return floor_scaled(expression, 10, 0, limits); }

// A020914 and A020915: how many digits a^n has in base b, where neither is a power of the other: https://oeis.org/A020914
Num length_of_power(const Num &n, ll a, ll base, Limits &limits) {
    if (n == Num(0)) return 1;
    return floor_of(n.to_string() + "*log(" + to_string(a) + ")/log(" + to_string(base) + ")", limits) + BigInt(1);
}

// A020909, A020911 and A020912: how many digits the Fibonacci number F(n) has in base b: https://oeis.org/A020909
// No F(n) with n > 90 is a power, and phi^n / sqrt(5) is less than 1/2 away from it, so both have the same length.
Num length_of_fibonacci(const Num &n, ll base, Limits &limits) {
    if (n <= Num(90)) {  // F(n) fits in 64 bits
        ll length = 0;
        for (ll rest = fibonacci(n, limits).small(); rest > 0; rest /= base) length++;
        return length;
    }
    return floor_of("(" + n.to_string() + "*log((1+sqrt(5))/2)-log(5)/2)/log(" + to_string(base) + ")", limits) + BigInt(1);
}

// ---- concatenations ----

Num odd_numbers(const Num &n, Limits &) {  // A019519: https://oeis.org/A019519
    string text;
    for (ll k = 1; k <= n.small(); k++) text += to_string(2 * k - 1);
    return Num(text);
}
Num even_numbers(const Num &n, Limits &) {  // A019520: https://oeis.org/A019520
    string text;
    for (ll k = 1; k <= n.small(); k++) text += to_string(2 * k);
    return Num(text);
}
Num squares(const Num &n, Limits &) {  // A019521: https://oeis.org/A019521
    string text;
    for (ll k = 1; k <= n.small(); k++) text += to_string(k * k);
    return Num(text);
}
Num cubes(const Num &n, Limits &) {  // A019522: https://oeis.org/A019522
    string text;
    for (ll k = 1; k <= n.small(); k++) text += to_string(k * k * k);
    return Num(text);
}
Num fibonacci_numbers(const Num &n, Limits &limits) {  // A019523: https://oeis.org/A019523
    string text;
    BigInt now = 1, next = 1;
    for (ll k = 1; k <= n.small(); k++) {
        text += now.to_string();
        limits.check_digits((double)text.size());
        limits.tick((ll)now.a.size());
        swap(now, next), next += now;
    }
    return Num(text);
}

// A019566: n, ..., 2, 1 minus 1, 2, ..., n, each as one number: https://oeis.org/A019566
Num down_minus_up(const Num &n, Limits &) {
    string down, up;
    for (ll k = 1; k <= n.small(); k++) up += to_string(k), down += to_string(n.small() + 1 - k);
    return Num(down) - Num(up);
}

// A018238: n, then all terms before one after the other: https://oeis.org/A018238
vector<Num> before_all_others(ll last, Limits &limits) {
    vector<Num> all;
    string others;
    for (ll n = 1; n <= last; n++) {
        const string term = to_string(n) + others;
        limits.check_digits((double)term.size());
        all.push_back(Num(term));
        others += term;
    }
    return all;
}

// A019516: all numbers without their digits 2, 3, 5 and 7, if anything is left: https://oeis.org/A019516
Num without_primes(const Num &n, Limits &) {
    const Num x = least_with_count(n.small() + 1, (i128)10 * n.small() + 10,
                                   [](i128 y) { return y + 1 - count_with_only(y, "2357"); });
    string kept;
    for (char c : x.to_string())
        if (string("2357").find(c) == string::npos) kept += c;
    return Num(kept);
}

// A020654: numbers without a 4 in base 5: https://oeis.org/A020654
Num without_4_in_base_5(const Num &n, Limits &limits) { return from_base(to_base((n - 1).to_big(), 4, limits), 5, limits); }

// ---- describing terms ----

// How often a digit is there, or the length for 'a', or the digit sum for 's', of terms described from the right. They are
// longer than what a term can be, and only the current one is kept.
ComputeAll described_from_right(string start, char what) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        string term = start;
        for (ll n = 1; n <= last; n++) {
            if (n > 1) term = say_from_right(term, n, limits);
            ll total = 0;
            if (what == 's') for (char c : term) total += c - '0';
            else total = what == 'a' ? (ll)term.size() : count(term.begin(), term.end(), what);
            all.push_back(total);
            limits.tick(3 * (ll)term.size());
        }
        return all;
    };
}

// ---- searches ----

// A016087: the least number with at least two digits in base n that is the sum of their m-th powers, where m is how many
// there are: https://oeis.org/A016087. Each digit d at place i gives d^m - d n^i, and these have to add up to 0. The
// digits are split into four quarters. The sums of the two low ones go in a table, and those of the two high ones are
// looked up in it. So that the table stays small, this is done for one class of sums mod a power of 2 at a time, and the
// lists of the quarters are sorted by these classes, so that each sum is only made once.
Num armstrong(const Num &n, Limits &limits) {
    struct Part {
        ll difference, value;
    };
    const ll base = n.small();
    for (int m = 2;; m++) {
        if (m * pow((double)base - 1, m) > 4e18) throw EvalError(Failure::Internal, "the sums of powers get too large");
        vector<ll> powers, places{1};  // d^m, and n^i
        for (ll d = 0; d < base; d++) powers.push_back(power(d, m));
        for (int i = 0; i < m; i++) places.push_back(places.back() * base);
        // all digits on the places from "from" to "to", the last of them not 0 if "leading"
        auto quarter = [&](int from, int to, bool leading) {
            vector<Part> all{{0, 0}};
            for (int i = from; i < to; i++) {
                vector<Part> longer;
                for (ll d = leading && i == to - 1; d < base; d++)
                    for (const Part &rest : all)
                        longer.push_back({rest.difference + powers[d] - d * places[i], rest.value + d * places[i]});
                all = std::move(longer);
            }
            limits.tick(4 * (ll)all.size());
            return all;
        };
        const int half = m / 2;
        const vector<Part> low_1 = quarter(0, half / 2, false), low_2 = quarter(half / 2, half, false);
        const vector<Part> high_1 = quarter(half, (half + m) / 2, false), high_2 = quarter((half + m) / 2, m, true);
        const ll low_count = (ll)(low_1.size() * low_2.size());
        ull classes = 1;
        while (low_count / (ll)classes > 2000000) classes *= 2;
        auto class_of = [&](ll x) { return (ull)x & (classes - 1); };  // x mod classes, also for x < 0
        auto by_class = [&](const vector<Part> &parts) {
            vector<vector<Part>> sorted(classes);
            for (const Part &part : parts) sorted[class_of(part.difference)].push_back(part);
            return sorted;
        };
        const vector<vector<Part>> low_2_by_class = by_class(low_2), high_2_by_class = by_class(high_2);

        size_t size = 1024;
        while ((ll)size < 3 * low_count / (ll)classes) size *= 2;
        vector<Part> table(size);  // a difference, and the least value that has it
        vector<char> used(size);
        auto place_of = [&](ll difference) {
            size_t at = (size_t)(((ull)difference * 0x9E3779B97F4A7C15ULL) >> 20) & (size - 1);
            while (used[at] && table[at].difference != difference) at = (at + 1) & (size - 1);
            return at;
        };
        ll best = LLONG_MAX;
        for (ull c = 0; c < classes; c++) {
            fill(used.begin(), used.end(), 0);
            for (const Part &a : low_1)
                for (const Part &b : low_2_by_class[class_of((ll)c - a.difference)]) {
                    const Part sum{a.difference + b.difference, a.value + b.value};
                    const size_t at = place_of(sum.difference);
                    if (!used[at] || sum.value < table[at].value) table[at] = sum;
                    used[at] = 1;
                }
            for (const Part &a : high_1)  // the high digits need the opposite difference, in the class -c
                for (const Part &b : high_2_by_class[class_of(-(ll)c - a.difference)]) {
                    const size_t at = place_of(-(a.difference + b.difference));
                    if (used[at]) best = min(best, a.value + b.value + table[at].value);
                }
            limits.tick(4 * low_count / (ll)classes + 4 * (ll)(high_1.size() * high_2.size()) / (ll)classes);
        }
        if (best != LLONG_MAX) return best;
    }
}

// A018232 and A018233: k^2 from 10^t to 2 10^t, and m^2 = k^2 + 10^t: https://oeis.org/A018232
// m - k and m + k are divisors 2^i 5^j of 10^t. If neither i nor j is as small or as large as possible, 10 divides both m
// and k. As k is between 10^(t/2) and 1.42 10^(t/2), m - k is between 0.317 and 0.415 times that, so for each such i only
// one j can work, and the other way around.
vector<Num> squares_from_1_to_2(ll last, bool larger, Limits &limits) {
    vector<Num> all;
    const double log_2 = log10(2.0), log_5 = log10(5.0);
    for (ll t = 1; (ll)all.size() < last; t++) {
        const BigInt ten = big_pow(10, t, limits);
        set<pair<ll, ll>> exponents;
        const double from = t / 2.0 + log10(0.317), to = t / 2.0 + log10(0.415);
        auto try_both = [&](double first, double step, const function<void(ll)> &add) {
            for (ll e = max(0LL, (ll)ceil((from - first) / step - 1e-6)); first + e * step < to + 1e-6; e++) add(e);
        };
        for (ll j : {0LL, t}) try_both(j * log_5, log_2, [&](ll i) { exponents.insert({i, j}); });
        for (ll i : {1LL, t - 1}) try_both(i * log_2, log_5, [&](ll j) { exponents.insert({i, j}); });
        vector<pair<Num, Num>> found;
        for (auto [i, j] : exponents) {
            if (i < 1 || i > t - 1 || j > t) continue;
            const BigInt a = big_pow(2, i, limits) * big_pow(5, j, limits), b = ten / a;
            const BigInt k = (b - a) / 2, m = (a + b) / 2, square = k * k;
            limits.tick(10 * (ll)ten.a.size() * (ll)ten.a.size());
            if (a >= b || square < ten || square >= ten * 2 || (k.mod_small(10) == 0 && m.mod_small(10) == 0)) continue;
            found.push_back({m, k});
        }
        sort(found.begin(), found.end());
        for (auto &[m, k] : found) all.push_back(larger ? m : k);
    }
    all.resize(last);
    return all;
}

ll root_of(u128 x) {  // floor(sqrt(x)) for x < 10^36
    ll root = (ll)sqrtl((long double)x);
    while ((u128)root * root > x) root--;
    while ((u128)(root + 1) * (root + 1) <= x) root++;
    return root;
}

// A018849: squares that are the same upside down, on a calculator: https://oeis.org/A018849
// The last digits of k give those of k^2, and so the first ones of k^2 too. That leaves few k.
vector<Num> upside_down_squares(ll last, Limits &limits) {
    const int turned[10] = {0, 1, 2, -1, -1, 5, 9, -1, 8, 6};
    vector<Num> all{0};
    u128 tens[40] = {1};
    for (int i = 1; i < 38; i++) tens[i] = tens[i - 1] * 10;
    for (int length = 1; (ll)all.size() < last; length++) {
        const int half = length / 4 + 1;
        vector<u128> found;
        auto check = [&](ll ending, u128 first) {  // the last digits of k, and the first ones of k^2
            const ll high = root_of((first + 1) * tens[length - half] - 1), step = (ll)tens[half];
            ll k = root_of(first * tens[length - half]);
            k += ((ending - k) % step + step) % step;
            for (; k <= high; k += step) {
                const u128 square = (u128)k * k;
                if (square < tens[length - 1]) continue;
                bool fits = true;
                for (int low = 0, top = length - 1; low <= top && fits; low++, top--)
                    fits = turned[(int)(square / tens[low] % 10)] == (int)(square / tens[top] % 10);
                if (fits) found.push_back(square);
            }
        };
        function<void(int, ll, u128)> extend = [&](int place, ll ending, u128 first) {
            limits.tick(20);
            if (place == half) return check(ending, first);
            for (int d = place == 0; d < 10; d++) {
                const ll k = ending + d * (ll)tens[place];
                const int digit = turned[k * k / (ll)tens[place] % 10];
                if (digit >= 0) extend(place + 1, k, first * 10 + digit);
            }
        };
        if (half <= length) extend(0, 0, 0);
        else all.push_back(1);  // one digit
        sort(found.begin(), found.end());
        for (u128 square : found) all.push_back(to_num((i128)square));
    }
    all.resize(last);
    return all;
}

// A018885: squares with one or two different digits: https://oeis.org/A018885
// Tries the digits of the root k from the last one on, as long as the last digits of k^2 fit.
vector<Num> two_digit_squares(ll last, Limits &limits) {
    for (int length = 6;; length = min(length + 5, 21)) {  // digits of k. Then k^2 / 10^length still fits in 128 bits.
        set<Num> found{0};
        u128 tens[40] = {1};
        for (int i = 1; i < 39; i++) tens[i] = tens[i - 1] * 10;
        // k has "place" digits so far, and k^2 without its last "place" digits is "rest". The digits used are first and
        // second, or second is -1 if there is only one so far.
        function<void(int, u128, u128, int, int)> extend = [&](int place, u128 k, u128 rest, int first, int second) {
            limits.tick(10);
            if (place > 0 && k >= tens[place - 1]) {  // is the whole square fine?
                int other = second;
                u128 left = rest;
                for (; left > 0; left /= 10) {
                    const int digit = (int)(left % 10);
                    if (digit == first || digit == other) continue;
                    if (other >= 0) break;
                    other = digit;
                }
                if (left == 0) {
                    Num square = to_num((i128)k) * to_num((i128)k);
                    const bool zeros = other <= 0;  // then 00 can come after it
                    for (; square.digits() <= 2 * length; square = square * 100) {
                        found.insert(square);
                        if (!zeros) break;
                    }
                }
            }
            if (place == length) return;
            const int last_digit = (int)(k % 10), next = (int)(rest % 10);
            for (int d = 0; d < 10; d++) {
                if (place == 0) {
                    if (d > 0) extend(1, d, d * d / 10, d * d % 10, -1);
                    continue;
                }
                const int digit = (next + 2 * last_digit * d) % 10;
                if (digit != first && digit != second && second >= 0) continue;
                const u128 square_rest = rest + 2 * k * d + (u128)(d * d) * tens[place];
                extend(place + 1, k + d * tens[place], square_rest / 10, first, digit != first ? digit : second);
            }
        };
        extend(0, 0, 0, -1, -1);
        if ((ll)found.size() < last && length < 21) continue;
        vector<Num> all(found.begin(), found.end());
        all.resize(last);
        return all;
    }
}

// A019548: cubes that are other cubes one after the other: https://oeis.org/A019548
vector<Num> cubes_of_cubes(ll last, Limits &limits) {
    vector<Num> all;
    for (ll k = 1; (ll)all.size() < last; k++) {
        const string text = to_string(k * k * k);
        vector<char> possible(text.size() + 1);  // up to this place
        possible[0] = true;
        for (size_t from = 0; from < text.size(); from++) {
            if (!possible[from]) continue;
            const size_t longest = text[from] == '0' ? 1 : text.size() - from - (from == 0);  // not all of it
            ll part = 0;
            for (size_t length = 1; length <= longest; length++) {
                part = 10 * part + (text[from + length - 1] - '0');
                const ll root = llround(cbrt((double)part));
                if (root * root * root == part) possible[from + length] = true;
            }
        }
        limits.tick(200);
        if (text.size() > 1 && possible[text.size()]) all.push_back(k * k * k);
    }
    return all;
}

// A020342: products of at least two numbers that have the same digits, all together, as the product: https://oeis.org/A020342
// Mod 9, the product is then the sum of the factors. A product f1 f2 ... has as many digits as its factors only if the
// f / 10^(digits of f) give at least 1/10.
vector<Num> vampires(ll last, Limits &limits) {
    for (ll bound = 100000;; bound *= 10) {
        vector<ll> found;
        // with a product and a sum of factors, their digits, and the product of f / 10^(digits of f)
        function<void(ll, ll, unsigned long long, double, ll)> extend = [&](ll product, ll sum, unsigned long long digits,
                                                                            double size, ll least) {
            if (product > 1) {  // the last factor
                for (ll residue = 0; residue < 9; residue++) {
                    if ((product % 9 * residue - sum - residue) % 9 != 0) continue;
                    ll factor = least + ((residue - least) % 9 + 9) % 9;
                    limits.tick(2 * max(0LL, bound / product - factor) / 9 + 1);
                    for (; product * factor <= bound; factor += 9)
                        if (digits + digit_counts(factor) == digit_counts(product * factor))
                            found.push_back(product * factor);
                }
            }
            for (ll factor = least, ten = 10; product * factor * factor <= bound; factor++) {
                while (factor >= ten) ten *= 10;
                const double new_size = size * (double)factor / (double)ten;
                if (new_size < 0.0999999) continue;
                extend(product * factor, (sum + factor) % 9, digits + digit_counts(factor), new_size, factor);
            }
        };
        extend(1, 0, 0, 1, 2);
        sort(found.begin(), found.end());
        found.erase(unique(found.begin(), found.end()), found.end());
        if ((ll)found.size() >= last) return vector<Num>(found.begin(), found.begin() + last);
    }
}

// A020665: the largest k where n^k has no 0, if there is none with more than 3000 digits: https://oeis.org/A020665
Num last_power_without_0(const Num &n, Limits &limits) {
    constexpr ll TEN_18 = 1000000000000000000;
    const ll most = (ll)(3000 / log10((double)n.small()));
    ll largest = 0, ending = 1;  // the last 18 digits
    bool longer = false;
    for (ll k = 1; k <= most; k++) {
        const i128 product = (i128)ending * n.small();
        longer = longer || product >= TEN_18;
        ending = (ll)(product % TEN_18);
        const string text = to_string(ending);
        if ((longer && text.size() < 18) || text.find('0') != string::npos) continue;
        if (!longer || big_pow(n.to_big(), k, limits).to_string().find('0') == string::npos) largest = k;
    }
    return largest;
}

// A020666: the least k where k^n has every digit: https://oeis.org/A020666
Num least_with_every_digit(const Num &n, Limits &limits) {
    const ll exponent = n.small();
    for (BigInt k = max(big_root(1023456788, exponent, limits) + BigInt(1), BigInt(2));; k += BigInt(1)) {
        int seen = 0;
        for (char c : big_pow(k, exponent, limits).to_string()) seen |= 1 << (c - '0');
        if (seen == 1023) return k;
    }
}

// A023106: numbers that are a power of the sum of their digits: https://oeis.org/A023106
// With up to 18 q digits, that sum s is at most 162 q. Mod 9, s^e has to be s.
vector<Num> powers_of_digit_sum(ll last, Limits &limits) {
    constexpr ll PART = 1000000000000000000;
    static const vector<unsigned char> SUMS = [] {
        vector<unsigned char> sums(1000000);
        for (size_t i = 1; i < sums.size(); i++) sums[i] = (unsigned char)(sums[i / 10] + i % 10);
        return sums;
    }();
    for (size_t parts = 1;; parts *= 2) {  // of 18 digits
        vector<Num> found{0, 1};
        for (ll s = 2; s <= 162 * (ll)parts; s++) {
            vector<ll> power{1};
            ll residue = 1;
            for (ll e = 1;; e++) {
                i128 carry = 0;
                for (ll &part : power) carry += (i128)part * s, part = (ll)(carry % PART), carry /= PART;
                if (carry > 0) power.push_back((ll)carry);
                if (power.size() > parts) break;
                limits.tick(2 * (ll)power.size());
                residue = residue * s % 9;
                if (residue != s % 9) continue;
                ll sum = 0;
                for (ll part : power) sum += SUMS[part % 1000000] + SUMS[part / 1000000 % 1000000] + SUMS[part / 1000000000000];
                if (sum == s) found.push_back(big_pow(s, e, limits));
            }
        }
        if ((ll)found.size() < last + 1) continue;
        sort(found.begin(), found.end());
        found.resize(last + 1);
        return found;
    }
}

}  // namespace

vector<NativeSequence> digit_powers() {
    const string LEAST_LOG = " Looks for the first multiple of the logarithm whose fraction is in the right range, with a "
                             "method like Euclid's algorithm.";
    vector<NativeSequence> all{
        {16087, 3, 269, armstrong,
         "For numbers with 2, 3, ... digits, splits them in two halves and looks for a pair that fits."},
        {16090, 1, 300000, [](const Num &n, Limits &limits) -> Num { return automorphic_6(n.small(), limits); },
         "Starts with 6 and doubles the number of right digits with 3x^2 - 2x^3."},
        {18801, 1, nullopt, least_triangular, "For each number of digits, tests the first triangular number from n 10^d on."},
        {19516, 0, 1000000000000000000, without_primes,
         "Finds the number by bisection, counting those with only the digits 2, 3, 5 and 7, then deletes its digits."},
        {19519, 1, 175925, odd_numbers, "Writes 1, 3, ..., 2n - 1 one after the other."},
        {19520, 1, 175925, even_numbers, "Writes 2, 4, ..., 2n one after the other."},
        {19521, 1, 104200, squares, "Writes 1, 4, ..., n^2 one after the other."},
        {19522, 1, 72400, cubes, "Writes 1, 8, ..., n^3 one after the other."},
        {19523, 1, 3090, fibonacci_numbers, "Writes the first n Fibonacci numbers one after the other."},
        {19566, 1, 185000, down_minus_up, "Writes n, ..., 1 and 1, ..., n one after the other, and subtracts them."},
        {20344, 0, 100000000000000000, least_fibonacci, "Tests small Fibonacci numbers, and later uses phi^k / sqrt(5)." + LEAST_LOG},
        {20654, 1, nullopt, without_4_in_base_5, "Writes n - 1 in base 4 and reads it in base 5."},
        {20666, 1, 1000000, least_with_every_digit, "Tests the n-th powers from 1023456789 on."},
        {20914, 0, 100000000000000000, [](const Num &n, Limits &limits) { return length_of_power(n, 3, 2, limits); },
         "floor(n log(3) / log(2)) + 1."},
        {20915, 0, 100000000000000000, [](const Num &n, Limits &limits) { return length_of_power(n, 2, 3, limits); },
         "floor(n log(2) / log(3)) + 1."},
    };
    for (auto [id, base] : vector<pair<int, ll>>{{20909, 2}, {20911, 3}, {20912, 4}})
        all.push_back({id, 1, 100000000000000000, [base](const Num &n, Limits &limits) { return length_of_fibonacci(n, base, limits); },
                       "From n = 91 on, floor(log(phi^n / sqrt(5)) / log(" + to_string(base) + ")) + 1."});
    for (auto [id, base] : vector<pair<int, ll>>{
             {18856, 2}, {18858, 3}, {18860, 4}, {18862, 5}, {18864, 6}, {18866, 7}, {18868, 8}, {18870, 9}})
        all.push_back({id, 1, 100000000000000000, [base](const Num &n, Limits &limits) { return least_power(n, base, limits); },
                       "Tests n itself." + LEAST_LOG});
    for (auto [id, exponent] : vector<pair<int, ll>>{{18851, 2}, {18852, 3}, {18853, 4}, {18872, 5}, {18874, 6}, {18876, 7},
                                                     {18878, 8}, {18880, 9}, {18882, 10}})
        all.push_back({id, 0, nullopt, [exponent](const Num &n, Limits &limits) { return least_base(n, exponent, limits); },
                       "For each number of digits, tests the first power from n 10^d on."});
    for (auto [id, factor] : vector<pair<int, int>>{{19550, 2}, {19551, 3}, {19552, 4}, {19553, 5}})
        all.push_back({id, 1, nullopt,
                       [factor](const Num &n, Limits &) { return Num(n.to_string() + (n * factor).to_string()); },
                       "Writes n and " + to_string(factor) + "n one after the other."});

    NativeSequence without_0{20665, 2, 1000000, last_power_without_0,
                             "Tests all powers with up to 3000 digits. That no larger one has no 0 isn't proven."};
    without_0.proven = false;
    all.push_back(without_0);

    all.push_back(from_list(16081, 1, 1000000, iterate(1, "3", add_then_reverse<4>), "Adds 4 to the term before, then writes "
                            "the digits backward."));
    all.push_back(from_list(16082, 1, 1000000, iterate(1, "10", add_then_reverse<4>), "Adds 4 to the term before, then writes "
                            "the digits backward."));
    all.push_back(from_list(18232, 1, 1000, [](ll n, Limits &limits) { return squares_from_1_to_2(n, true, limits); },
                            "Tries the few divisors 2^i 5^j of 10^t that m - k can be, for t = 1, 2, 3, ..."));
    all.push_back(from_list(18233, 1, 1000, [](ll n, Limits &limits) { return squares_from_1_to_2(n, false, limits); },
                            "Tries the few divisors 2^i 5^j of 10^t that m - k can be, for t = 1, 2, 3, ..."));
    all.push_back(from_list(18238, 1, 19, before_all_others, "Writes n and all terms before one after the other."));
    all.push_back(from_list(18247, 0, 300000, digits_of_automorphic_5,
                            "1 minus the number of A018248, which comes from 6 with 3x^2 - 2x^3."));
    all.push_back(from_list(18248, 0, 300000, digits_of_automorphic_6,
                            "Starts with 6 and doubles the number of right digits with 3x^2 - 2x^3."));
    all.push_back(from_list(18849, 1, 40, upside_down_squares,
                            "Tries the last digits of the root. They give the last digits of the square, and so the first ones."));
    all.push_back(from_list(18885, 1, 85, two_digit_squares,
                            "Tries the digits of the root from the last one on, as long as those of the square fit."));
    all.push_back(from_list(19548, 1, 20000, cubes_of_cubes, "Goes through all cubes and tries to split each one into cubes."));
    all.push_back(from_list(20342, 1, 4000, vampires,
                            "Goes through all products up to a bound whose factors have the right sum mod 9."));
    all.push_back(from_list(23106, 0, 1250, powers_of_digit_sum,
                            "Goes through the powers of all possible digit sums."));

    for (auto [id, even, odd] : vector<array<int, 3>>{{23396, 2, 1}, {23397, 2, 3}, {23398, 2, 5}, {23399, 2, 7}, {23400, 2, 9},
                                                      {23401, 4, 1}, {23402, 4, 3}, {23403, 4, 5}, {23404, 4, 7}, {23405, 4, 9},
                                                      {23406, 6, 1}, {23407, 6, 3}, {23408, 6, 5}, {23410, 6, 9}, {23411, 8, 1},
                                                      {23412, 8, 3}, {23413, 8, 5}, {23414, 8, 7}, {23415, 8, 9}})
        all.push_back(from_list(id, 1, 50000, power_of_2_endings(even, odd),
                                "Adds the one digit in front that makes the number divisible by the next power of 2."));
    all.push_back(from_list(23409, 0, 50000,
                            [](ll last, Limits &limits) { return power_of_2_endings(6, 7)(last + 1, limits); },
                            "Adds the one digit in front that makes the number divisible by the next power of 2."));

    // look and say: the length of a run and then its digit is method A, the digit first is method B
    const string A = "Describes the term before from the right: how long each run of equal digits is, then the digit.";
    const string B = "Describes the term before: each run of equal digits becomes the digit, then its length.";
    const string B_FROM_RIGHT = "Describes the term before from the right: each run of equal digits becomes the digit, then its "
                                "length.";
    for (auto [id, start] : vector<pair<int, ll>>{
             {22470, 2}, {22499, 3}, {22500, 4}, {22501, 5}, {22502, 6}, {22503, 7}, {22504, 8}, {22505, 9}})
        all.push_back(from_list(id, 1, 49, iterate(1, to_string(start), say_digit_first), B));
    all.push_back(from_list(22482, 1, 47, iterate(1, "2", say_from_right), A));
    for (auto [id, start] : vector<pair<int, ll>>{
             {22506, 0}, {22507, 3}, {22508, 4}, {22509, 5}, {22510, 6}, {22511, 7}, {22512, 8}, {22513, 9}})
        all.push_back(from_list(id, 0, 45, iterate(0, to_string(start), say_from_right), A));
    for (auto [id, start] : vector<pair<int, ll>>{{22481, 1}, {22488, 2}})
        all.push_back(from_list(id, 1, start == 1 ? 49 : 47, iterate(1, to_string(start), say_digit_first_from_right), B_FROM_RIGHT));
    for (auto [id, start] : vector<pair<int, ll>>{
             {22514, 3}, {22515, 4}, {22516, 5}, {22517, 6}, {22518, 7}, {22519, 8}, {22520, 9}})
        all.push_back(from_list(id, 0, 45, iterate(0, to_string(start), say_digit_first_from_right), B_FROM_RIGHT));
    for (auto [id, start, what] : vector<tuple<int, string, char>>{
             {22476, "1", 'a'}, {22478, "1", '2'}, {22479, "1", '3'}, {22480, "1", 's'},
             {22484, "2", '1'}, {22485, "2", '2'}, {22486, "2", '3'}, {22487, "2", 's'}})
        all.push_back(from_list(id, 1, 56, described_from_right(start, what),
                                "Writes each term of the other sequence and counts its digits."));
    return all;
}
