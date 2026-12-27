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
        {1048, 1, 200000, two_factorials, "(n + 1) (n - 1)!."},
        {1344, -1, 200000, three_factorials, "n! (n^2 + 5n + 5).", false, true, 1},
    };
    all.insert(all.end(), more.begin(), more.end());
    const string SAY = "Describes the term before: each run of equal digits becomes its length, then the digit.";
    for (auto [id, seed] : vector<pair<int, string>>{
             {1140, "4"}, {1141, "5"}, {1143, "6"}, {1145, "7"}, {1151, "8"}, {1154, "9"}, {1155, "0"}})
        all.push_back(from_list(id, 1, 49, iterate(1, seed, say_10), SAY));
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
