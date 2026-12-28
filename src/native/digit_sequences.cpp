// The family DF, digit functions: sequences about the digits of n or of another sequence, in base 10 or another base.
// Each one cites its entry, https://oeis.org/A..., for the definition. digits.cpp has the older ones.

#include <algorithm>
#include <cmath>
#include <map>

#include "native/constants.hpp"
#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

// ---- what several of them need ----

string reversed(string text) {
    reverse(text.begin(), text.end());
    return text;
}

Num from_text(const string &text) { return text.empty() ? Num(0) : Num(text); }  // leading zeros are dropped

// x >= 0 written in a base up to 10, read as a decimal number, as in "2^n written in base 5"
Num written_in_base(const Num &x, ll base, Limits &limits) {
    limits.check_digits((double)x.digits() * log(10.0) / log((double)base));
    vector<ll> digits = to_base(x.to_big(), base, limits);
    while (!digits.empty() && digits.back() == 0) digits.pop_back();
    string text;
    for (auto d = digits.rbegin(); d != digits.rend(); ++d) text += char('0' + *d);
    return from_text(text);
}

Num decimal_digit_sum(const Num &x, Limits &limits) { return digit_sum(x.abs().to_big(), 10, limits); }

Num written_backward(const Num &x, Limits &) { return from_text(reversed(x.to_string())); }

Num without_trailing_zeros(const Num &x, Limits &) {
    string text = x.to_string();
    while (text.size() > 1 && text.back() == '0') text.pop_back();
    return Num(text);
}

ll pow_mod(ll base, ll exponent, ll modulus) {
    i128 result = 1 % modulus, b = base % modulus;
    for (; exponent > 0; exponent /= 2, b = b * b % modulus)
        if (exponent % 2) result = result * b % modulus;
    return (ll)result;
}

// the multiplicative order of 10 mod m, for m coprime to 10: the least k >= 1 with 10^k = 1 (mod m)
ll order_of_10(ll m, Limits &limits) {
    if (m == 1) return 1;
    ll order = carmichael_lambda(m, limits).small();  // a multiple of the order
    for (auto [p, e] : factorize(order, limits))
        while (order % p == 0 && pow_mod(10, order / p, m) == 1) order /= p;
    return order;
}

// ---- digit sums and reversals of other sequences ----

using Source = function<Num(ll n, Limits &limits)>;

Source nth_powers(ll k) {
    return [k](ll n, Limits &limits) { return Num(big_pow(n, k, limits)); };
}

Num power_of_2(ll n, Limits &limits) { return big_pow(2, n, limits); }
Num power_of_3(ll n, Limits &limits) { return big_pow(3, n, limits); }
Num fibonacci_number(ll n, Limits &limits) { return fibonacci(n, limits); }
Num catalan_number(ll n, Limits &limits) { return catalan(n, limits); }
Num factorial_number(ll n, Limits &limits) { return factorial(n, limits); }
Num up_down_number(ll n, Limits &limits) { return compute_native(*find_native(111), n, limits); }  // A000111
Num totient(ll n, Limits &limits) { return euler_phi(n, limits); }

// A000110, the Bell numbers B(0) to B(last), from the Bell triangle: each row starts with the end of the one before it,
// and each next number adds the one above it. B(k) starts row k.
vector<Num> bell_numbers(ll last, Limits &limits) {
    vector<Num> bell{1}, row{1};
    for (ll k = 1; k <= last; k++) {
        vector<Num> next{row.back()};
        for (const Num &above : row) next.push_back(next.back() + above);
        limits.tick((ll)row.size() * row.back().limbs());
        row = std::move(next);
        bell.push_back(row[0]);
    }
    return bell;
}

using Change = Num (*)(const Num &x, Limits &limits);

struct DerivedRow {
    int id;
    ll offset, largest;
    Source source;  // a(n) = change(source(n))
    Change change;
    string of;  // the source, for the method
    ComputeAll source_list = {};  // all values of the source from the offset on, if that is quicker
};

NativeSequence derived(const DerivedRow &row) {
    const string action = row.change == decimal_digit_sum        ? "adds up its decimal digits"
                          : row.change == written_backward       ? "writes its decimal digits backward"
                                                                 : "takes away the zeros at its end";
    NativeSequence sequence{row.id, row.offset, row.largest,
                            [source = row.source, change = row.change](const Num &n, Limits &limits) {
                                return change(source(n.small(), limits), limits);
                            },
                            "Computes " + row.of + ", then " + action + "."};
    if (row.source_list)
        sequence.list = [source = row.source_list, change = row.change, offset = row.offset](ll n, Limits &limits) {
            vector<Num> all = source(n, limits);
            all.erase(all.begin(), all.begin() + offset);
            for (Num &value : all) value = change(value, limits);
            return all;
        };
    return sequence;
}

// ---- single digits ----

// A000030, the initial digit of n: https://oeis.org/A000030
Num initial_digit(const Num &n, Limits &) { return n.to_string()[0] - '0'; }

// A002993 and A002994, the initial digits of n^2 and n^3
Num initial_of_square(const Num &n, Limits &limits) { return initial_digit(n * n, limits); }
Num initial_of_cube(const Num &n, Limits &limits) { return initial_digit(n * n * n, limits); }

// A001613, n without its odd digits, 0 if none are left: https://oeis.org/A001613
Num even_digits(const Num &n, Limits &) {
    string text;
    for (char c : n.to_string())
        if ((c - '0') % 2 == 0) text += c;
    return from_text(text);
}

// A003132, the sum of the squares of the digits of n: https://oeis.org/A003132
Num digit_square_sum(const Num &n, Limits &) {
    ll sum = 0;
    for (char c : n.to_string()) sum += (c - '0') * (c - '0');
    return sum;
}

// ---- concatenations ----

// A000422, n, n - 1, ..., 1 written one after the other: https://oeis.org/A000422
Num count_down(const Num &n, Limits &limits) {
    double digits = 0;
    for (ll k = 1; k <= n.small(); k++) digits += (double)std::to_string(k).size();
    limits.check_digits(digits);
    string text;
    for (ll k = n.small(); k >= 1; k--) text += std::to_string(k);
    limits.tick((ll)text.size());
    return Num(text);
}

// A000461, n written n times: https://oeis.org/A000461
Num n_times_n(const Num &n, Limits &limits) {
    const string once = n.to_string();
    limits.check_digits((double)n.small() * (double)once.size());
    string text;
    for (ll k = 0; k < n.small(); k++) text += once;
    limits.tick((ll)text.size());
    return Num(text);
}

// A001703 and A001704: n, n + 1 and n + 2, and n and n + 1, written one after the other
Num three_in_a_row(const Num &n, Limits &) { return Num(n.to_string() + (n + 1).to_string() + (n + 2).to_string()); }
Num two_in_a_row(const Num &n, Limits &) { return Num(n.to_string() + (n + 1).to_string()); }

// A003590, the numbers in row n of Pascal's triangle, written one after the other: https://oeis.org/A003590
Num pascal_row(const Num &n, Limits &limits) {
    string text;
    BigInt entry = 1;  // binomial(n, k)
    for (ll k = 0; k <= n.small(); k++) {
        text += entry.to_string();
        limits.check_digits((double)text.size());
        limits.tick(1 + (ll)entry.a.size());
        entry = entry * (n.small() - k) / (k + 1);
    }
    return Num(text);
}

// ---- other bases ----

// A000695, n in binary read in base 4: https://oeis.org/A000695
Num binary_in_base_4(const Num &n, Limits &limits) {
    return from_base(to_base(n.to_big(), 2, limits), 4, limits);
}

// A001196, numbers with only runs of even length in binary: each digit of n in binary twice: https://oeis.org/A001196
Num doubled_bits(const Num &n, Limits &limits) { return binary_in_base_4(n, limits) * 3; }

// A003278, Szekeres's sequence: a(n) - 1 in ternary is n - 1 in binary: https://oeis.org/A003278
Num szekeres(const Num &n, Limits &limits) { return Num(from_base(to_base((n - 1).to_big(), 2, limits), 3, limits)) + 1; }

// A003602, k for n = (2k - 1) 2^m: https://oeis.org/A003602
Num odd_part_index(const Num &n, Limits &) {
    const ll odd = n.small() >> __builtin_ctzll(n.small());
    return odd / 2 + 1;
}

// A000433, n written with the place values ..., 27, 8, 1: the digit at k^3 says how often the greedy algorithm
// subtracts k^3: https://oeis.org/A000433
Num in_cubes(const Num &n, Limits &limits) {
    ll rest = n.small(), k = (ll)cbrt((double)rest);
    while ((k + 1) * (k + 1) * (k + 1) <= rest) k++;
    while (k > 0 && k * k * k > rest) k--;
    limits.check_digits((double)k);
    string text;
    for (; k >= 1; k--) {
        const ll cube = k * k * k;
        text += char('0' + rest / cube);
        rest %= cube;
    }
    limits.tick((ll)text.size());
    return from_text(text);
}

// A000788, the number of ones in binary in 0, 1, ..., n: https://oeis.org/A000788
// In place i, the ones come in blocks of 2^i in every 2^(i + 1) numbers.
i128 ones_up_to(i128 n) {
    i128 total = 0;
    for (int i = 0; ((i128)1 << i) <= n; i++) {
        const i128 block = (i128)1 << (i + 1), half = (i128)1 << i;
        total += (n + 1) / block * half + max((i128)0, (n + 1) % block - half);
    }
    return total;
}
Num binary_ones_up_to(const Num &n, Limits &) { return to_num(ones_up_to(n.small())); }

// ---- the digits of a list of numbers, one after the other ----

// the digit in place "at" from the left, counted from 0, of x >= 0
int digit_at(i128 x, ll at) { return to_num(x).to_string()[at] - '0'; }

// A000455, the digits of 1, 2, 4, 8, 16, ...: https://oeis.org/A000455
// 2^k has floor(k log10(2)) + 1 digits. k log10(2) stays more than 10^-7 away from whole numbers for k up to 10^6 (see
// the continued fraction of log10(2)), so a long double gets it right.
Num digits_of_powers_of_2(const Num &n, Limits &limits) {
    const long double log10_2 = 0.30102999566398119521373889472449302677L;
    ll rest = n.small(), k = 0;
    for (;; k++) {
        const ll length = (ll)floorl(k * log10_2) + 1;
        if (rest < length) break;
        rest -= length;
        limits.tick();
    }
    return big_pow(2, k, limits).to_string()[rest] - '0';
}

// A001191, the digits of 1, 4, 9, 16, ...: https://oeis.org/A001191
// The squares with d digits are those of isqrt(10^(d - 1) - 1) + 1 to isqrt(10^d - 1).
Num digits_of_squares(const Num &n, Limits &) {
    i128 rest = n.small() - 1;
    ll ten = 1;  // 10^(d - 1)
    for (ll d = 1;; d++, ten *= 10) {
        const ll first = isqrt(ten - 1) + 1, last = isqrt(ten * 10 - 1);
        const i128 digits = (i128)(last - first + 1) * d;
        if (rest < digits) {
            const ll k = first + (ll)(rest / d);
            return digit_at((i128)k * k, (ll)(rest % d));
        }
        rest -= digits;
    }
}

// A001073, a ruler where each label takes as many cm as it has digits: the labels are 0, 1, ..., 9, 10, 12, ..., 98, 100,
// 103, ..., and a(n) is the digit at cm n: https://oeis.org/A001073
Num ruler_digits(const Num &n, Limits &) {
    i128 rest = n.small(), label = 0, ten = 10;  // the first label with d digits, and 10^d
    for (ll d = 1;; d++, ten *= 10) {
        const i128 labels = (ten - label + d - 1) / d;  // label, label + d, ... below 10^d
        if (rest < labels * d) return digit_at(label + rest / d * d, (ll)(rest % d));
        rest -= labels * d;
        label += labels * d;
    }
}

// A001369, the digits 1234567891012345678910... (1 to 10 again and again) cut into blocks of 1, 2, 3, ... digits, without
// the zeros at the start of a block: https://oeis.org/A001369
Num repeating_blocks(const Num &n, Limits &limits) {
    static const string DIGITS = "12345678910";
    const ll k = n.small(), from = k * (k - 1) / 2;
    string text;
    for (ll i = 0; i < k; i++) text += DIGITS[(from + i) % 11];
    limits.tick(k);
    return from_text(text);
}

// A003607, where the zeros are in 0, 1, 10, 11, 100, ... (the numbers in binary, one after the other):
// https://oeis.org/A003607
// The numbers with L >= 2 digits have (L - 1) 2^(L - 2) zeros. Among them, those up to x have L (x - 2^(L - 1) + 1)
// digits, of which the ones are those of 0 to x minus those of 0 to 2^(L - 1) - 1.
Num binary_zeros_at(const Num &n, Limits &limits) {
    i128 rest = n.small(), place = 2;  // the zeros still to pass, and where the numbers with L digits start
    if (rest == 0) return 0;
    rest--;  // the 0 at place 0
    for (int L = 2;; L++) {
        const i128 low = (i128)1 << (L - 1), zeros = (i128)(L - 1) << (L - 2);
        if (rest < zeros) {
            auto zeros_to = [&](i128 x) { return L * (x - low + 1) - (ones_up_to(x) - ones_up_to(low - 1)); };
            i128 a = low, b = 2 * low - 1;  // the first x with more than "rest" zeros up to it
            while (a < b) {
                const i128 middle = (a + b) / 2;
                if (zeros_to(middle) > rest) b = middle;
                else a = middle + 1;
                limits.tick(L);
            }
            rest -= a > low ? zeros_to(a - 1) : 0;
            place += (a - low) * L;
            for (int bit = L - 1;; bit--, place++)
                if (!((a >> bit) & 1) && rest-- == 0) return to_num(place);
        }
        rest -= zeros;
        place += low * L;
    }
}

// ---- numbers with some digits ----

// A000787, the numbers that are the same turned upside down, with the digits 0, 1, 6, 8 and 9: https://oeis.org/A000787
// In increasing order, they go through the first half of the digits like a number in mixed bases: 4 choices for the
// first digit (1, 6, 8, 9), 5 for the others, and 3 for a digit in the middle (0, 1, 8).
Num strobogrammatic(const Num &n, Limits &) {
    static const string OUTER = "1689", INNER = "01689", MIDDLE = "018";
    auto turned = [](char c) { return c == '6' ? '9' : c == '9' ? '6' : c; };
    i128 rest = n.small() - 1;
    if (rest < 3) return MIDDLE[rest] - '0';
    rest -= 3;
    for (ll length = 2;; length++) {
        const ll half = length / 2;
        i128 count = 4 * (length % 2 ? 3 : 1);
        for (ll i = 1; i < half; i++) count *= 5;
        if (rest >= count) {
            rest -= count;
            continue;
        }
        string middle;
        if (length % 2) middle = MIDDLE[rest % 3], rest /= 3;
        string first(half, ' ');
        for (ll i = half - 1; i >= 1; i--) first[i] = INNER[rest % 5], rest /= 5;
        first[0] = OUTER[rest];
        string second;
        for (auto c = first.rbegin(); c != first.rend(); ++c) second += turned(*c);
        return Num(first + middle + second);
    }
}

const string NO_LOOPS = "123457";  // A001729: 0, 6, 8 and 9 have loops

// A001729, the numbers whose digits have no loops: https://oeis.org/A001729
// They are n written in bijective base 6, with these six digits.
Num without_loops(const Num &n, Limits &) {
    string text;
    for (ll rest = n.small(); rest > 0; rest = (rest - 1) / 6) text += NO_LOOPS[(rest - 1) % 6];
    return Num(reversed(text));
}

// how many numbers from 1 to x have no digit with a loop: all with fewer digits, then digit by digit those with as many
i128 count_without_loops(ll x) {
    if (x == 0) return 0;
    const string text = std::to_string(x);
    const ll length = (ll)text.size();
    vector<i128> powers{1};  // 6^k
    for (ll k = 1; k <= length; k++) powers.push_back(powers.back() * 6);
    i128 count = 0;
    for (ll k = 1; k < length; k++) count += powers[k];
    for (ll i = 0; i < length; i++) {
        const auto below = count_if(NO_LOOPS.begin(), NO_LOOPS.end(), [&](char c) { return c < text[i]; });
        count += below * powers[length - 1 - i];
        if (NO_LOOPS.find(text[i]) == string::npos) return count;
    }
    return count + 1;
}

// A001746, the numbers with a digit that has a loop, 0 included: https://oeis.org/A001746
Num with_loops(const Num &n, Limits &limits) {
    ll low = 0, high = 2 * n.small() + 100;  // the least x with n of them up to x
    while (low < high) {
        const ll middle = low + (high - low) / 2;
        if ((i128)middle + 1 - count_without_loops(middle) >= n.small()) high = middle;
        else low = middle + 1;
        limits.tick(20);
    }
    return low;
}

// A000966, the numbers of zeros that no factorial ends in: https://oeis.org/A000966
// m! ends in Z(m) = floor(m / 5) + floor(m / 25) + ... zeros, and the values are Z(5k) = k + Z(k), which increase. So the
// values up to x are those for k = 0 to K(x), and x - K(x) numbers up to x are missing.
Num zeros_never_at_end(const Num &n, Limits &limits) {
    auto zeros = [](ll m) {
        ll z = 0;
        for (; m > 0; m /= 5) z += m / 5;
        return z;
    };
    auto missing = [&](ll x) {
        ll low = 0, high = x;  // the largest k with Z(5k) <= x
        while (low < high) {
            const ll middle = high - (high - low) / 2;
            if (middle + zeros(middle) <= x) low = middle;
            else high = middle - 1;
        }
        return x - low;
    };
    ll low = 0, high = 6 * n.small() + 10;
    while (low < high) {
        const ll middle = low + (high - low) / 2;
        if (missing(middle) >= n.small()) high = middle;
        else low = middle + 1;
        limits.tick(100);
    }
    return low;
}

// ---- periods of fractions ----

// A002329, the period of 1/m for the m-th number that is coprime to 10: https://oeis.org/A002329
Num period_coprime_to_10(const Num &n, Limits &limits) {
    static constexpr ll LAST_DIGITS[] = {1, 3, 7, 9};
    const ll k = n.small() - 1;
    return order_of_10(10 * (k / 4) + LAST_DIGITS[k % 4], limits);
}

// A000976, the period of 1/n! in base 10: https://oeis.org/A000976
// It is the order of 10 mod the part m of n! without 2 and 5, 0 if m = 1. For a prime p, the order mod p^e is t p^(e - s)
// if e > s, where t is the order mod p and p^s exactly divides 10^t - 1, and otherwise t. The order mod m is the least
// common multiple of those for the prime powers in m.
Num factorial_period(const Num &n, Limits &limits) {
    const ll last = n.small();
    if (last < 3) return 0;
    map<ll, ll> exponents;  // of the least common multiple
    auto include = [&](ll p, ll e) { exponents[p] = max(exponents[p], e); };
    for (ll p : primes_up_to(last, limits)) {
        if (p == 2 || p == 5) continue;
        ll e = 0;
        for (ll m = last; m > 0; m /= p) e += m / p;
        const ll t = order_of_10(p, limits);
        for (auto [q, f] : factorize(t, limits)) include(q, f);
        ll s = 1;
        for (i128 modulus = (i128)p * p; s < e; modulus *= p, s++) {
            if (modulus > (i128)4e18) throw EvalError(Failure::Internal, "10^t - 1 has too many factors p");
            if (pow_mod(10, t, (ll)modulus) != 1) break;
        }
        if (e > s) include(p, e - s);
    }
    vector<ll> factors;
    for (auto [p, e] : exponents) factors.insert(factors.end(), e, p);
    return product_of(factors, limits);
}

// A004042, the periods of 1/p for the primes p where it has p - 1 digits (A006883), from the first digit that isn't 0,
// and 0 for p = 2: https://oeis.org/A004042
// The period is the p - 1 digits of (10^(p - 1) - 1) / p, with zeros in front, so those zeros go to the end.
Num long_prime_period(const Num &n, Limits &limits) {
    if (n == Num(1)) return 0;
    ll p = 2;
    for (ll found = 1; found < n.small();) {
        p = next_prime(p);
        found += p != 5 && order_of_10(p, limits) == p - 1;
    }
    const BigInt period = (big_pow(10, p - 1, limits) - BigInt(1)) / p;
    return period * big_pow(10, p - 1 - period.size(), limits);
}

// A001165, the first place after the point in sqrt(n) with an even digit: https://oeis.org/A001165
Num first_even_place(const Num &n, Limits &limits) {
    for (ll places = 30;; places *= 2) {
        const BigInt root = big_root(n.to_big() * big_pow(10, 2 * places, limits), 2, limits);
        const string text = (root % big_pow(10, places, limits) + big_pow(10, places, limits)).to_string();
        for (ll i = 1; i <= places; i++)  // text[0] is the 1 in front
            if ((text[i] - '0') % 2 == 0) return i;
    }
}

// A003076, the n-th digit after the point of sqrt(n): https://oeis.org/A003076
Num sqrt_digit(const Num &n, Limits &limits) {
    return big_root(n.to_big() * big_pow(100, n.small(), limits), 2, limits).mod_small(10);
}

// ---- changing the digits of n ----

// A004176 to A004184: n without the digit, 0 if none are left: https://oeis.org/A004176
Num without_digit(const Num &n, char digit) {
    string text = n.to_string();
    text.erase(remove(text.begin(), text.end(), digit), text.end());
    return from_text(text);
}

// A004720 to A004728: term number "index", counting from 0, of the same list, where numbers without any other digit,
// such as 7, 77 and 777, are skipped instead: https://oeis.org/A004720
Num delete_digit(ll index, int digit) {
    i128 number = index;
    for (i128 skipped = digit; skipped <= number; skipped = skipped * 10 + digit) number++;
    return without_digit(to_num(number), char('0' + digit));
}

// A004185 and A004186, the digits of n in increasing order without zeros, and in decreasing order
Num digits_increasing(const Num &n, Limits &) {
    string text = n.to_string();
    sort(text.begin(), text.end());
    return from_text(text);
}
Num digits_decreasing(const Num &n, Limits &) {
    string text = n.to_string();
    sort(text.rbegin(), text.rend());
    return from_text(text);
}

// A006942, the segments that light up for n on a calculator display: https://oeis.org/A006942
Num display_segments(const Num &n, Limits &) {
    static const int SEGMENTS[]{6, 2, 5, 5, 4, 5, 6, 3, 7, 6};
    ll total = 0;
    for (char c : n.to_string()) total += SEGMENTS[c - '0'];
    return total;
}

// A006968, the letters of n in Roman numerals: https://oeis.org/A006968
Num roman_letters(const Num &n, Limits &) {
    static const int LETTERS[]{0, 1, 2, 3, 2, 1, 2, 3, 4, 2};  // for 0 to 9, and the same for tens and hundreds
    ll total = n.small() / 1000;
    for (ll rest = n.small() % 1000; rest > 0; rest /= 10) total += LETTERS[rest % 10];
    return total;
}

enum class Round { Down, Nearest, Up };

// A004426 and A004427, the mean of the digits of n: https://oeis.org/A004426
Num digit_mean(const Num &n, Round round) {
    const string text = n.to_string();
    const ll count = (ll)text.size();
    ll sum = 0;
    for (char c : text) sum += c - '0';
    return (sum + (round == Round::Up ? count - 1 : 0)) / count;
}

// A004428 to A004430, the geometric mean of the k digits of n, the k-th root of their product: https://oeis.org/A004428
// It is at least m + 1/2 if (2m + 1)^k >= 2^k times the product. They are never equal, because one is odd.
Num digit_geometric_mean(const Num &n, Round round) {
    const string text = n.to_string();
    i128 target = 1;  // 2^k times the product
    for (char c : text) target *= 2 * (c - '0');
    auto kth_power = [&](ll x) {
        i128 power = 1;
        for (size_t i = 0; i < text.size(); i++) power *= x;
        return power;
    };
    ll mean = 0;
    if (round == Round::Down)
        while (kth_power(2 * mean + 2) <= target) mean++;
    else if (round == Round::Nearest)
        while (kth_power(2 * mean + 1) <= target) mean++;
    else
        while (kth_power(2 * mean) < target) mean++;
    return mean;
}

// A004170 and A004192, the values of a function for k = 0, 1, 2, ... written backward, then sorted. The digits of the
// k-th one, without the zeros at its end, have to be at least least_digits(k), which has to grow from k = 3 on.
ComputeAll sorted_reversals(Source source, double (*least_digits)(ll k)) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        size_t most_digits = 0;
        for (ll k = 0; k <= max(last, 3LL) || least_digits(k) <= (double)most_digits; k++) {
            all.push_back(written_backward(source(k, limits), limits));
            const size_t digits = all.back().to_string().size();
            if (k <= last) most_digits = max(most_digits, digits);  // the first last + 1 terms can't have more
            limits.tick((ll)digits);
        }
        sort(all.begin(), all.end());
        all.resize(last + 1);
        return all;
    };
}

// F(k) >= 10^(0.2089 k - 0.35) for k >= 1, and ends in at most log5(k) zeros
double fibonacci_digits(ll k) { return 0.2089 * (double)k - 0.35 - log((double)max(k, 1LL)) / log(5.0); }
// k! ends in fewer than k / 4 zeros
double factorial_digits(ll k) { return lgamma((double)k + 1) / log(10.0) - (double)k / 4; }

// ---- without carries, and other bases ----

// The digits of x and y added mod the base, without carries: https://oeis.org/A004520
Num sum_without_carries(const Num &x, const Num &y, ll base, Limits &limits) {
    vector<ll> a = to_base(x.to_big(), base, limits), b = to_base(y.to_big(), base, limits);
    if (a.size() < b.size()) swap(a, b);
    for (size_t i = 0; i < b.size(); i++) a[i] += b[i];
    for (ll &digit : a) digit %= base;
    return from_base(a, base, limits);
}

// A006287, the sum of the squares of the ternary digits of n: https://oeis.org/A006287
Num ternary_square_sum(const Num &n, Limits &limits) {
    ll sum = 0;
    for (ll digit : to_base(n.to_big(), 3, limits)) sum += digit * digit;
    return sum;
}

// A005351 and A005352, n in base -2, read in binary: https://oeis.org/A005351
// Adding 1010...10 in binary and then flipping those bits changes the sign of the odd places.
Num negabinary(i128 n) {
    const i128 odd_places = ((i128)1 << 80) / 3 * 2;  // the bits 1, 3, ..., 79
    return to_num((n + odd_places) ^ odd_places);
}

// A004760, the numbers that don't begin with 10 in binary: https://oeis.org/A004760
// After 0 and 1, 2^m numbers of each length m + 2 begin with 11: a(2^m + k + 2) = 3 2^m + k.
Num not_beginning_10(const Num &n, Limits &) {
    if (n <= Num(2)) return n - 1;
    const ll rest = n.small() - 2;
    return to_num((i128)rest + ((i128)2 << (63 - __builtin_clzll(rest))));
}

// For a function where f(2j) and f(2j + 1) come from f(j) and f(j - 1): goes through the binary digits of n from the
// top, and always keeps f(m) and f(m - 1), from f(0) = f(-1) = 0.
struct Halving {
    Num (*even)(const Num &j, const Num &f, const Num &before);  // f(2j)
    Num (*odd)(const Num &j, const Num &f);                      // f(2j + 1)
};
Num by_halving(const Num &n, const Halving &rule, Limits &limits) {
    Num m = 0, f = 0, before = 0;
    vector<ll> bits = to_base(n.to_big(), 2, limits);
    for (auto bit = bits.rbegin(); bit != bits.rend(); ++bit) {
        const Num even = rule.even(m, f, before);
        if (*bit) f = rule.odd(m, f), before = even;
        else before = rule.odd(m - 1, before), f = even;
        m = m * 2 + *bit;
        limits.tick(4 * m.limbs());
    }
    return f;
}

// A005536, from the recurrence that defines it: https://oeis.org/A005536
Num von_koch(const Num &n, Limits &limits) {
    static const Halving RULE{[](const Num &j, const Num &f, const Num &before) { return j - f - before; },
                              [](const Num &j, const Num &f) { return j - f * 2 + 1; }};
    return n.is_zero() ? Num(0) : by_halving(n, RULE, limits);
}

// A006583, the sum of k OR (n - k) for 0 < k < n: https://oeis.org/A006583
// k OR (n - k) = n - (k AND (n - k)). The last bits of k and n - k are both 1 or both 0 for an even n, and differ for an
// odd n, which gives the sum of k AND (n - k).
Num or_sum(const Num &n, Limits &limits) {
    static const Halving AND_SUM{[](const Num &j, const Num &f, const Num &before) { return f * 2 + before * 2 + j; },
                                 [](const Num &, const Num &f) { return f * 4; }};
    return n * (n - 1) - by_halving(n, AND_SUM, limits);
}

// A006556, the cycles of digits of 1/p, ..., (p - 1)/p, each of them as long as the order of 10 mod p, for the n-th prime
// p, but with 3 in place of 5: https://oeis.org/A006556
Num digit_cycles(const Num &n, Limits &limits) {
    const ll p = n == Num(3) ? 3 : nth_prime(n, limits).small();
    return (p - 1) / order_of_10(p, limits);
}

// ---- iterations ----

// The terms from a(offset) = start to a(last), where a(k + 1) = step(a(k), k)
ComputeAll iterate(ll offset, string start, string (*step)(const string &, ll k, Limits &limits)) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        string term = start;
        for (ll k = offset; k <= last; k++) {
            all.push_back(Num(term));
            if (k == last) break;
            term = step(term, k, limits);
            limits.check_digits((double)term.size());
            limits.tick((ll)term.size());
        }
        return all;
    };
}

// Look and say: each run of equal digits becomes its length, written in the base, then the digit
string say(const string &term, int base) {
    string result;
    for (size_t i = 0; i < term.size();) {
        size_t j = i;
        while (j < term.size() && term[j] == term[i]) j++;
        string count;
        for (size_t length = j - i; length > 0; length /= base) count += char('0' + length % base);
        result += reversed(count) + term[i];
        i = j;
    }
    return result;
}
string say_10(const string &term, ll, Limits &) { return say(term, 10); }
string say_3(const string &term, ll, Limits &) { return say(term, 3); }
string say_2(const string &term, ll, Limits &) { return say(term, 2); }

// A006711: reads the term before from the right: https://oeis.org/A006711
string say_from_right(const string &term, ll, Limits &) { return say(reversed(term), 10); }

// A006937 and A006938: the term before in binary: https://oeis.org/A006938
string in_binary(const string &term, ll, Limits &limits) { return written_in_base(Num(term), 2, limits).to_string(); }

// A001098: twice the term before, in binary: https://oeis.org/A001098
string double_in_binary(const string &term, ll, Limits &limits) {
    return written_in_base(Num(term) * 2, 2, limits).to_string();
}

// A001128: the term before times itself backward: https://oeis.org/A001128
string times_backward(const string &term, ll, Limits &limits) {
    return big_mul(BigInt(term), BigInt(reversed(term)), limits).to_string();
}

// the sum of two numbers in decimal, as text
string add_text(const string &x, const string &y) {
    string sum;
    int carry = 0;
    for (size_t i = 0; i < max(x.size(), y.size()) || carry; i++) {
        const int digit = carry + (i < x.size() ? x[x.size() - 1 - i] - '0' : 0) + (i < y.size() ? y[y.size() - 1 - i] - '0' : 0);
        sum += char('0' + digit % 10);
        carry = digit / 10;
    }
    return reversed(sum);
}

string strip_zeros(string text) {
    const size_t first = text.find_first_not_of('0');
    return first == string::npos ? "0" : text.substr(first);
}

// A004000, RATS: add the term backward, then sort the digits: https://oeis.org/A004000
string reverse_add_sort(const string &term, ll, Limits &) {
    string sum = add_text(term, strip_zeros(reversed(term)));
    sort(sum.begin(), sum.end());
    return strip_zeros(sum);
}

// A004071: each digit i becomes 12...i, then the last digit goes up by 1: https://oeis.org/A004071
string expand_digits(const string &term) {
    string result;
    for (char c : term)
        for (char d = '1'; d <= c; d++) result += d;
    return result;
}
string expand_and_add(const string &term, ll, Limits &) {
    string result = expand_digits(term);
    result.back()++;
    return result;
}

// A004073: each digit i becomes 12...i, then n goes at the end: https://oeis.org/A004073
string expand_and_append(const string &term, ll k, Limits &) { return expand_digits(term) + std::to_string(k + 1); }

// A001129, Iccanobif numbers: a(n) = a(n - 1) backward + a(n - 2) backward, from 0 and 1: https://oeis.org/A001129
vector<Num> iccanobif(ll last, Limits &limits) {
    vector<string> all{"0", "1"};
    while ((ll)all.size() <= last) {
        const string &a = all[all.size() - 1], &b = all[all.size() - 2];
        all.push_back(add_text(strip_zeros(reversed(a)), strip_zeros(reversed(b))));
        limits.tick((ll)all.back().size());
    }
    vector<Num> result;
    for (ll k = 0; k <= last; k++) result.push_back(Num(all[k]));
    return result;
}

// A001114, the digits of e cut into blocks that increase, where a block never starts with 0: https://oeis.org/A001114
// A block has as many digits as the one before if that makes it larger, and otherwise one more. If the digit after it
// is 0, that belongs to it too, and so on.
vector<Num> blocks_of_e(ll last, Limits &limits) {
    for (ll places = 100 + last * last / 2;; places *= 2) {
        optional<BigInt> digits = digits_up_to(evaluate("e", Precision::at_least(places + 20, limits)), 10, places);
        if (!digits) continue;
        const string text = digits->to_string();
        vector<Num> result;
        string before;
        size_t at = 0;
        while ((ll)result.size() < last && at < text.size()) {
            size_t length = text.compare(at, before.size(), before) > 0 && !before.empty() ? before.size() : before.size() + 1;
            while (at + length < text.size() && text[at + length] == '0') length++;
            if (at + length >= text.size()) break;  // more digits might belong to it
            before = text.substr(at, length);
            result.push_back(Num(before));
            at += length;
        }
        if ((ll)result.size() == last) return result;
    }
}

// A004065: a(0) = 1, and a(n) is the sum of a(m) for the m that come from n in binary by changing a 10 into 01, or a 1
// at the end into 0: https://oeis.org/A004065
// Each of those is smaller than n: changing the 10 at places i + 1 and i takes 2^i away.
vector<Num> binary_predecessors(ll last, Limits &limits) {
    vector<Num> a{1};
    for (ll m = 1; m <= last; m++) {
        Num sum = m % 2 ? a[m - 1] : Num(0);
        for (int i = 0; ((ll)2 << i) <= m; i++)
            if (((m >> (i + 1)) & 1) && !((m >> i) & 1)) sum = sum + a[m - ((ll)1 << i)];
        limits.tick(64);
        a.push_back(sum);
    }
    return a;
}

// A006919: the prime factors of the term before with repeats, one after the other: https://oeis.org/A006919
// From a prime on, the terms stay the same.
Num append_factors(const Num &n, Limits &limits) {
    ll term = 8;
    for (ll k = 1; k < n.small() && !is_prime(term); k++) {
        string text;
        for (auto [p, e] : factorize(term, limits))
            for (int i = 0; i < e; i++) text += std::to_string(p);
        term = Num(text).small();
    }
    return term;
}

// A006920: how often 1, 2, 3, ... were among the numbers so far, up to the largest one there: https://oeis.org/A006920
// The counts themselves are the next numbers, so a count of 11 is the number 11.
vector<Num> count_so_far(ll last, Limits &limits) {
    vector<Num> all{1};
    vector<ll> seen{0, 1};  // seen[x] = how often x was there
    while ((ll)all.size() < last) {
        string text;
        const vector<ll> counts(seen.begin() + 1, seen.end());
        for (ll count : counts) {
            text += std::to_string(count);
            if (count >= (ll)seen.size()) seen.resize(count + 1);
            seen[count]++;
        }
        limits.check_digits((double)text.size());
        limits.tick((ll)text.size());
        all.push_back(Num(text));
    }
    return all;
}

// A004207: from the second 1 on, each term adds its digit sum to get the next one: https://oeis.org/A004207
vector<Num> add_digit_sums(ll last, Limits &limits) {
    vector<Num> all{1};
    for (ll term = 1; (ll)all.size() <= last; limits.tick(10)) {
        all.push_back(term);
        for (ll rest = term; rest > 0; rest /= 10) term += rest % 10;
    }
    return all;
}

// The binary words w(n) = w(n - 1) w(n - 2), read in a base. The length of each is a Fibonacci number.
// A005203: from w(0) = 0 and w(1) = 1, in base 2: https://oeis.org/A005203
// A005205: from w(1) = 1 and w(2) = 10, in base 3: https://oeis.org/A005205
vector<Num> rabbit_words(ll count, ll base, Num before, Num word, Limits &limits) {
    vector<Num> all{before, word};
    ll length_before = 1, length = word < Num(base) ? 1 : 2;
    while ((ll)all.size() < count) {
        limits.check_digits((double)(length + length_before) * log10((double)base));
        const Num next = word * Num(big_pow(base, length_before, limits)) + before;
        before = word, word = next;
        swap(length, length_before), length += length_before;
        limits.tick(word.limbs());
        all.push_back(word);
    }
    all.resize(count);
    return all;
}

// ---- words ----

// The name of 0 <= n < 10^9 in US English, without spaces or hyphens, as in "onehundredone"
string english(ll n) {
    static const vector<string> SMALL{"",        "one",     "two",       "three",    "four",     "five",    "six",
                                      "seven",   "eight",   "nine",      "ten",      "eleven",   "twelve",  "thirteen",
                                      "fourteen", "fifteen", "sixteen",   "seventeen", "eighteen", "nineteen"};
    static const vector<string> TENS{"", "", "twenty", "thirty", "forty", "fifty", "sixty", "seventy", "eighty", "ninety"};
    if (n == 0) return "zero";
    auto below_1000 = [&](ll m) {
        string text;
        if (m >= 100) text += SMALL[m / 100] + "hundred", m %= 100;
        if (m >= 20) text += TENS[m / 10], m %= 10;
        return text + SMALL[m];
    };
    string text;
    if (n >= 1000000) text += below_1000(n / 1000000) + "million", n %= 1000000;
    if (n >= 1000) text += below_1000(n / 1000) + "thousand", n %= 1000;
    return text + below_1000(n);
}

// A000052 and A001058: the numbers with 1 digit (0 too), then those with 2 digits, and so on, each in the order of their
// names in English
ComputeAll by_name(bool backward) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        for (ll first = 0, end = 10; (ll)all.size() < last; first = end, end *= 10) {
            vector<pair<string, ll>> names;
            for (ll k = first; k < end; k++) names.push_back({english(k), k});
            sort(names.begin(), names.end());
            if (backward) reverse(names.begin(), names.end());
            limits.tick(20 * (ll)names.size());
            for (auto &[name, k] : names) all.push_back(k);
        }
        all.resize(last);
        return all;
    };
}

// A002963, the chisel strokes for n in Roman numerals: I takes 1, V, X, L and C 2, D 3, and M 4: https://oeis.org/A002963
Num chisel_strokes(const Num &n, Limits &) {
    static const vector<pair<ll, int>> VALUES{{1000, 4}, {900, 2 + 4}, {500, 3}, {400, 2 + 3}, {100, 2}, {90, 2 + 2},
                                              {50, 2},   {40, 2 + 2},  {10, 2},  {9, 1 + 2},   {5, 2},   {4, 1 + 2},
                                              {1, 1}};
    ll rest = n.small(), strokes = 0;
    for (auto [value, cost] : VALUES)
        for (; rest >= value; rest -= value) strokes += cost;
    return strokes;
}

// A001048, n! + (n - 1)! = (n + 1) (n - 1)!: https://oeis.org/A001048
Num two_factorials(const Num &n, Limits &limits) { return factorial(n - 1, limits) * (n + 1); }

// A001344, n! + 2 (n + 1)! + (n + 2)! = n! (n^2 + 5n + 5), with a(-1) = 2 from the entry: https://oeis.org/A001344
Num three_factorials(const Num &n, Limits &limits) {
    if (n == Num(-1)) return 2;
    return factorial(n, limits) * (n * n + n * 5 + 5);
}

Num tetrahedral(ll n, Limits &) { return to_num((i128)n * (n + 1) * (n + 2) / 6); }

}  // namespace

vector<NativeSequence> digit_sequences() {
    auto polynomial = [](i128 (*f)(i128 n)) { return [f](ll n, Limits &) { return to_num(f(n)); }; };
    const Source even = polynomial([](i128 n) { return 2 * n; }), odd = polynomial([](i128 n) { return 2 * n + 1; }),
                 triangular = polynomial([](i128 n) { return n * (n + 1) / 2; }),
                 pentagonal = polynomial([](i128 n) { return n * (3 * n - 1) / 2; });
    constexpr ll BIG = 1000000000000;  // for polynomials, which fit in 128 bits up to there
    const vector<DerivedRow> rows{
        {1370, 0, 3000000, power_of_2, decimal_digit_sum, "2^n"},
        {4094, 0, 3000000, power_of_2, written_backward, "2^n"},
        {4166, 0, 2000000, power_of_3, decimal_digit_sum, "3^n"},
        {4167, 0, 2000000, power_of_3, written_backward, "3^n"},
        {4090, 0, 4000000, fibonacci_number, decimal_digit_sum, "the Fibonacci number F(n)"},
        {4091, 0, 4000000, fibonacci_number, written_backward, "the Fibonacci number F(n)"},
        {4092, 0, BIG, even, decimal_digit_sum, "2n"},
        {4093, 0, BIG, even, written_backward, "2n"},
        {4155, 0, BIG, odd, decimal_digit_sum, "2n + 1"},
        {4156, 0, BIG, odd, written_backward, "2n + 1"},
        {4157, 0, BIG, triangular, decimal_digit_sum, "n (n + 1) / 2"},
        {4158, 0, BIG, triangular, written_backward, "n (n + 1) / 2"},
        {4160, 1, BIG, tetrahedral, decimal_digit_sum, "n (n + 1) (n + 2) / 6"},
        {4161, 0, BIG, tetrahedral, written_backward, "n (n + 1) (n + 2) / 6"},
        {4162, 1, BIG, pentagonal, decimal_digit_sum, "n (3n - 1) / 2"},
        {4163, 0, BIG, pentagonal, written_backward, "n (3n - 1) / 2"},
        {4159, 0, BIG, nth_powers(2), decimal_digit_sum, "n^2"},
        {2942, 1, BIG, nth_powers(2), written_backward, "n^2"},
        {4164, 0, BIG, nth_powers(3), decimal_digit_sum, "n^3"},
        {4165, 1, BIG, nth_powers(3), written_backward, "n^3"},
        {2108, 1, BIG, nth_powers(4), written_backward, "n^4"},
        {2118, 0, BIG, nth_powers(5), written_backward, "n^5"},
        {2138, 0, BIG, nth_powers(6), written_backward, "n^6"},
        {2140, 0, BIG, nth_powers(7), written_backward, "n^7"},
        {2232, 0, BIG, nth_powers(8), written_backward, "n^8"},
        {2239, 0, BIG, nth_powers(9), written_backward, "n^9"},
        {2241, 0, BIG, nth_powers(10), written_backward, "n^10"},
        {4095, 0, 1000000, catalan_number, decimal_digit_sum, "the Catalan number binomial(2n, n) / (n + 1)"},
        {4096, 0, 1000000, catalan_number, written_backward, "the Catalan number binomial(2n, n) / (n + 1)"},
        {4097, 0, 3000, nullptr, decimal_digit_sum, "the Bell number B(n) with the Bell triangle", bell_numbers},
        {4098, 0, 3000, nullptr, written_backward, "the Bell number B(n) with the Bell triangle", bell_numbers},
        {4150, 0, 3000, up_down_number, written_backward, "the Euler up/down number A000111(n)"},
        {4152, 0, 200000, factorial_number, decimal_digit_sum, "n!"},
        {4153, 0, 200000, factorial_number, written_backward, "n!"},
        {4154, 0, 200000, factorial_number, without_trailing_zeros, "n!"},
        {4085, 1, ANY_64_BIT, totient, decimal_digit_sum, "phi(n), the numbers from 1 to n that are coprime to n"},
    };
    vector<NativeSequence> all;
    for (DerivedRow row : rows) {
        if (!row.source) row.source = [list = row.source_list](ll n, Limits &limits) { return list(n, limits).back(); };
        all.push_back(derived(row));
    }
    const vector<NativeSequence> more{
        {30, 0, nullopt, initial_digit, "The first decimal digit of n."},
        {2993, 0, nullopt, initial_of_square, "The first decimal digit of n^2."},
        {2994, 0, nullopt, initial_of_cube, "The first decimal digit of n^3."},
        {1613, 0, nullopt, even_digits, "Writes n in decimal and leaves out the odd digits."},
        {3132, 0, nullopt, digit_square_sum, "Adds up the squares of the decimal digits of n."},
        {4151, 1, nullopt, without_trailing_zeros, "Takes away the zeros at the end of n."},
        {422, 1, 185000, count_down, "Writes n, n - 1, ..., 1 one after the other."},
        {461, 1, 166666, n_times_n, "Writes n n times."},
        {1703, 0, nullopt, three_in_a_row, "Writes n, n + 1 and n + 2 one after the other."},
        {1704, 1, nullopt, two_in_a_row, "Writes n and n + 1 one after the other."},
        {3590, 0, 2000, pascal_row, "Writes binomial(n, 0), binomial(n, 1), ..., binomial(n, n) one after the other."},
        {695, 0, nullopt, binary_in_base_4, "Writes n in binary, then reads that in base 4."},
        {1196, 0, nullopt, doubled_bits, "Writes n in binary, reads that in base 4, and multiplies by 3."},
        {3278, 1, nullopt, szekeres, "Writes n - 1 in binary, reads that in base 3, and adds 1."},
        {3602, 1, ANY_64_BIT, odd_part_index, "(m + 1) / 2, where m is n without its factors 2."},
        {433, 0, 1000000000000000, in_cubes,
         "Subtracts the largest cube k^3 up to n as often as it goes, then (k - 1)^3, and so on, and writes how often."},
        {788, 0, ANY_64_BIT, binary_ones_up_to,
         "Adds up the ones in each place: in place i, they come in blocks of 2^i in every 2^(i + 1) numbers."},
        {468, 0, 900000, [](const Num &n, Limits &limits) { return written_in_base(big_pow(10, n.small(), limits), 8, limits); },
         "Writes 10^n in base 8."},
        {866, 0, 1000000, [](const Num &n, Limits &limits) { return written_in_base(big_pow(2, n.small(), limits), 5, limits); },
         "Writes 2^n in base 5."},
        {1357, 0, 1000000, [](const Num &n, Limits &limits) { return written_in_base(big_pow(2, n.small(), limits), 9, limits); },
         "Writes 2^n in base 9."},
        {1738, 0, nullopt, [](const Num &n, Limits &limits) { return written_in_base(n * n, 3, limits); },
         "Writes n^2 in base 3."},
        {455, 0, 10000000000, digits_of_powers_of_2,
         "Counts the digits of 1, 2, 4, 8, ... with floor(k log10(2)) + 1 for 2^k, to find the power and the place."},
        {1191, 1, 100000000000000000, digits_of_squares,
         "Counts the squares with 1, 2, 3, ... digits with square roots, to find the square and the place."},
        {1073, 0, 100000000000000000, ruler_digits,
         "Counts the labels with 1, 2, 3, ... digits, which are that far apart, to find the label and the place."},
        {1369, 1, 1000000, repeating_blocks,
         "Block n starts at place n (n - 1) / 2 of 1234567891012345678910..., which repeats after 11 digits."},
        {3607, 0, 1000000000000000, binary_zeros_at,
         "Counts the zeros of the binary numbers with 1, 2, 3, ... digits, then finds the number by bisection, with the "
         "ones up to it."},
        {787, 1, ANY_64_BIT, strobogrammatic,
         "Counts those with 1, 2, 3, ... digits, then chooses the first half like the digits of a number in mixed bases, "
         "and turns it to get the rest."},
        {1729, 1, ANY_64_BIT, without_loops, "Writes n in bijective base 6, with the digits 1, 2, 3, 4, 5 and 7."},
        {1746, 1, 1000000000000000000, with_loops,
         "Finds a(n) by bisection, counting the numbers up to it whose digits are all 1, 2, 3, 4, 5 or 7."},
        {966, 1, 100000000000000000, zeros_never_at_end,
         "Finds a(n) by bisection: up to x, x - K numbers are missing, where Z(5K) = K + Z(K) is the last count of zeros of "
         "a factorial up to x."},
        {2329, 1, 1000000000000000000, period_coprime_to_10,
         "Finds the n-th number m coprime to 10, then the order of 10 mod m from Carmichael's lambda(m)."},
        {976, 1, 100000, factorial_period,
         "The least common multiple of the orders of 10 mod the prime powers in n!, except 2 and 5."},
        {4042, 1, 1000, long_prime_period,
         "Finds the n-th prime p where 10 has order p - 1 mod p, then (10^(p - 1) - 1) / p, with the zeros in front moved to "
         "the end."},
        {1165, 1, 1000000000000000, first_even_place,
         "Computes sqrt(n) to 30 places, or more if needed, with an integer square root, and finds the first even digit."},
        {3076, 0, 100000, sqrt_digit, "The integer square root of n 100^n, mod 10."},
        {2963, 1, 3999, chisel_strokes, "Writes n in Roman numerals, then adds up the strokes of each letter."},
        {4185, 0, nullopt, digits_increasing, "Sorts the decimal digits of n, then drops the zeros in front."},
        {4186, 0, nullopt, digits_decreasing, "Sorts the decimal digits of n, the largest first."},
        {4426, 0, nullopt, [](const Num &n, Limits &) { return digit_mean(n, Round::Down); },
         "The sum of the decimal digits of n divided by how many there are, rounded down."},
        {4427, 0, nullopt, [](const Num &n, Limits &) { return digit_mean(n, Round::Up); },
         "The sum of the decimal digits of n divided by how many there are, rounded up."},
        {4428, 0, ANY_64_BIT, [](const Num &n, Limits &) { return digit_geometric_mean(n, Round::Down); },
         "The largest m where m^k is at most the product of the k digits of n."},
        {4429, 0, ANY_64_BIT, [](const Num &n, Limits &) { return digit_geometric_mean(n, Round::Nearest); },
         "The largest m where (m - 1/2)^k is at most the product of the k digits of n."},
        {4430, 0, ANY_64_BIT, [](const Num &n, Limits &) { return digit_geometric_mean(n, Round::Up); },
         "The least m where m^k is at least the product of the k digits of n."},
        {4719, 1, nullopt, [](const Num &n, Limits &) { return without_digit(n, '0'); },
         "Writes n in decimal and leaves out the zeros."},
        {4760, 1, ANY_64_BIT, not_beginning_10,
         "n - 2 with a 1 written in front of its binary digits, because 2^m of these numbers have m + 2 binary digits."},
        {5351, 0, ANY_64_BIT, [](const Num &n, Limits &) { return negabinary(n.small()); },
         "Adds 1010...10 in binary to n and flips the bits that are 1 in it, which gives the digits in base -2."},
        {5352, 1, ANY_64_BIT, [](const Num &n, Limits &) { return negabinary(-(i128)n.small()); },
         "Adds 1010...10 in binary to -n and flips the bits that are 1 in it, which gives the digits in base -2."},
        {5536, 0, nullopt, von_koch,
         "Goes through the binary digits of n with a(2n) = n - a(n) - a(n - 1) and a(2n + 1) = n - 2 a(n) + 1."},
        {6287, 0, nullopt, ternary_square_sum, "Converts n to ternary and adds up the squares of the digits."},
        {6556, 3, 100000000000, digit_cycles,
         "(p - 1) divided by the order of 10 mod p, for the n-th prime p."},
        {6583, 2, nullopt, or_sum,
         "k OR (n - k) = n - (k AND (n - k)), where the sum of k AND (n - k) for n comes from those for about n / 2."},
        {6919, 1, ANY_64_BIT, append_factors, "Factors each term to get the next one, until a term is prime."},
        {6942, 0, nullopt, display_segments, "Adds up the segments of each decimal digit of n."},
        {6968, 1, 3999, roman_letters, "Adds up the letters for each decimal digit of n."},
        {1048, 1, 200000, two_factorials, "(n + 1) (n - 1)!."},
        {1344, -1, 200000, three_factorials, "n! (n^2 + 5n + 5).", false, true, 1},
    };
    all.insert(all.end(), more.begin(), more.end());
    for (int digit = 1; digit <= 9; digit++) {
        all.push_back({4175 + digit, 0, nullopt, [=](const Num &n, Limits &) { return without_digit(n, char('0' + digit)); },
                       "Writes n in decimal and leaves out each " + to_string(digit) + "."});
        const ll offset = digit == 1 ? 1 : 0;
        all.push_back({4719 + digit, offset, ANY_64_BIT,
                       [=](const Num &n, Limits &) { return delete_digit(n.small() - offset, digit); },
                       "Counts the numbers with only the digit " + to_string(digit) +
                           ", which are skipped, to find the right one, then leaves out each " + to_string(digit) + "."});
    }
    // n + n without carries in bases 3 to 12, and n + a constant in base 3
    for (auto [id, base] : vector<pair<int, ll>>{{4488, 3}, {4514, 4}, {4515, 5}, {4516, 6}, {4517, 7}, {4518, 8},
                                                 {4519, 9}, {4520, 10}, {4521, 11}, {4522, 12}})
        all.push_back({id, 0, nullopt, [base](const Num &n, Limits &limits) { return sum_without_carries(n, n, base, limits); },
                       "Doubles each digit of n in base " + to_string(base) + " mod " + to_string(base) + "."});
    for (int added = 9; added <= 24; added++)
        if (added != 11 && added != 12)  // A004500 and A004501 are in another family
            all.push_back({4489 + added, 0, nullopt,
                           [added](const Num &n, Limits &limits) { return sum_without_carries(n, added, 3, limits); },
                           "Adds the ternary digits of n and " + to_string(added) + " mod 3, without carries."});
    struct Powers {
        int id;
        ll largest, of, base;
    };
    // Above base 10, the entries end where the next term has a digit that isn't decimal.
    for (Powers row : vector<Powers>{{4642, 1500000, 2, 3}, {4645, 2500000, 2, 6}, {4646, 2800000, 2, 7}, {4651, 6, 2, 12},
                                     {4653, 10, 2, 14},     {4654, 13, 2, 15},     {4656, 630000, 3, 2},  {4658, 1260000, 3, 4},
                                     {4659, 1460000, 3, 5}, {4660, 1630000, 3, 6}, {4661, 1770000, 3, 7}, {4662, 1890000, 3, 8},
                                     {4665, 7, 3, 11},      {4666, 8, 3, 12},      {4667, 6, 3, 13},      {4668, 7, 3, 26}})
        all.push_back({row.id, 0, row.largest,
                       [row](const Num &n, Limits &limits) {
                           return written_in_base(big_pow(row.of, n.small(), limits), row.base, limits);
                       },
                       "Writes " + to_string(row.of) + "^n in base " + to_string(row.base) + "."});
    all.push_back(from_list(4170, 0, 10000, sorted_reversals(fibonacci_number, fibonacci_digits),
                            "Writes the Fibonacci numbers backward and sorts them, up to one so large that all later ones "
                            "have more digits."));
    all.push_back(from_list(4192, 0, 3000, sorted_reversals(factorial_number, factorial_digits),
                            "Writes 0!, 1!, 2!, ... backward and sorts them, up to one so large that all later ones have "
                            "more digits."));
    const string SAY = "Describes the term before: each run of equal digits becomes its length, then the digit.";
    for (auto [id, seed] : vector<pair<int, string>>{
             {1140, "4"}, {1141, "5"}, {1143, "6"}, {1145, "7"}, {1151, "8"}, {1154, "9"}, {1155, "0"}})
        all.push_back(from_list(id, 1, 49, iterate(1, seed, say_10), SAY));
    all.push_back(from_list(5150, 1, 50, iterate(1, "1", say_10), SAY));
    all.push_back(from_list(6751, 1, 49, iterate(1, "2", say_10), SAY));
    all.push_back(from_list(6715, 1, 49, iterate(1, "3", say_10), SAY));
    all.push_back(from_list(6711, 1, 49, iterate(1, "1", say_from_right), SAY + " It reads the term from the right."));
    all.push_back(from_list(1387, 1, 35, iterate(1, "1", say_2), SAY + " The lengths are in binary."));
    all.push_back(from_list(1391, 1, 35, iterate(1, "10", say_2), SAY + " The lengths are in binary."));
    all.push_back(from_list(1388, 1, 47, iterate(1, "1", say_3), SAY + " The lengths are in base 3."));
    all.push_back(from_list(1389, 1, 46, iterate(1, "2", say_3), SAY + " The lengths are in base 3."));
    all.push_back(from_list(1098, 1, 12, iterate(1, "1", double_in_binary),
                            "Doubles the term before, read as a decimal number, and writes that in binary."));
    all.push_back(from_list(1128, 1, 20, iterate(1, "2", times_backward),
                            "Multiplies the term before by itself written backward."));
    all.push_back(from_list(4000, 1, 20000, iterate(1, "1", reverse_add_sort),
                            "Adds the term before written backward to it, then sorts the digits."));
    all.push_back(from_list(4071, 0, 8, iterate(0, "1", expand_and_add),
                            "Replaces each digit i of the term before by 12...i, then adds 1 to the last digit."));
    all.push_back(from_list(4073, 1, 9, iterate(1, "1", expand_and_append),
                            "Replaces each digit i of the term before by 12...i, then writes n after it."));
    all.push_back(from_list(6937, 1, 12, iterate(1, "10", in_binary), "Writes the term before in binary."));
    all.push_back(from_list(6938, 1, 13, iterate(1, "3", in_binary), "Writes the term before in binary."));
    all.push_back(from_list(6960, 0, 20000,
                            iterate(0, "196",
                                    [](const string &term, ll, Limits &) {
                                        return add_text(term, strip_zeros(reversed(term)));
                                    }),
                            "Adds the term before written backward to it."));
    all.push_back(from_list(4207, 0, 1000000, add_digit_sums, "Adds the digit sum of the term before to it."));
    all.push_back(from_list(6920, 1, 700, count_so_far, "Keeps how often each number was there, and adds each new count."));
    all.push_back(from_list(5203, 0, 31,
                            [](ll last, Limits &limits) { return rabbit_words(last + 1, 2, 0, 1, limits); },
                            "Writes the two binary words before one after the other, as 2^k a(n - 1) + a(n - 2)."));
    all.push_back(from_list(5205, 1, 30,
                            [](ll last, Limits &limits) { return rabbit_words(last, 3, 1, 3, limits); },
                            "Writes the two binary words before one after the other, as 3^k a(n - 1) + a(n - 2)."));
    all.push_back(from_list(1129, 0, 20000, iccanobif, "Adds the two terms before, each written backward."));
    all.push_back(from_list(1114, 1, 1500, blocks_of_e,
                            "Computes e to enough places, then cuts the digits into blocks, each one the shortest that "
                            "is larger than the one before and isn't followed by a 0."));
    all.push_back(from_list(4065, 0, 1 << 20, binary_predecessors,
                            "Computes all terms up to n, each as the sum of the earlier ones it comes from."));
    all.push_back(from_list(52, 1, 99999, by_name(false),
                            "Names the numbers with 1 digit, 2 digits, and so on in English, and sorts each group."));
    all.push_back(from_list(1058, 1, 99999, by_name(true),
                            "Names the numbers with 1 digit, 2 digits, and so on in English, and sorts each group "
                            "backward."));
    return all;
}
