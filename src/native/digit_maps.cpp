// The family DF, digit functions, part 6: palindromes of quadratic forms, maps of the digits, digits of roots, and
// numbers whose digits appear in their powers. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>
#include <climits>
#include <cmath>

#include "native/digit_tools.hpp"
#include "num/big_math.hpp"

using namespace digit_tools;

namespace {

i128 power_of(ll base, ll exponent) {  // only where it fits
    i128 result = 1;
    for (ll i = 0; i < exponent; i++) result *= base;
    return result;
}

// the decimal digits of x >= 0, as bits 0 to 9
int digit_set(i128 x) {
    constexpr ll PART = 1000000000000000000;  // so that most divisions are of 64-bit numbers
    int set = 0;
    while (x >= PART) {
        ll part = (ll)(x % PART);
        x /= PART;
        for (int i = 0; i < 18; i++, part /= 10) set |= 1 << (part % 10);
    }
    ll rest = (ll)x;
    do set |= 1 << (rest % 10), rest /= 10;
    while (rest > 0);
    return set;
}

// ---- palindromes of quadratic forms ----

// a k^2 + b k + c for k >= first, where it increases, with a > 0 and b, c >= 0
struct Quadratic {
    ll a, b, c, first;

    i128 at(i128 k) const { return (a * k + b) * k + c; }

    // the least k >= first with at(k) >= x
    i128 reaching(i128 x) const {
        const long double d = (long double)b * b - 4.0L * a * ((long double)c - (long double)x);
        i128 k = d <= 0 ? first : (i128)max(0.0L, (sqrtl(d) - b) / (2.0L * a));
        k = max<i128>(k - 1, first);
        while (at(k) < x) k++;
        while (k > first && at(k - 1) >= x) k--;
        return k;
    }
};

// All k where the quadratic has a palindrome with the given number of digits. The last j digits of its value only depend
// on k mod base^j, and they fix the first j digits, so k is in a range. It adds one digit at both ends at a time, until
// the range has only a few k with that residue. That takes about base^(length / 4) steps.
class PalindromeSearch {
public:
    PalindromeSearch(const Quadratic &form, ll base, ll length, Limits &limits)
        : form(form), base(base), length(length), limits(limits) {
        for (ll j = 0; j <= length; j++) powers.push_back(power_of(base, j));
    }

    vector<i128> values() {
        search(0, 0, 0, form.reaching(powers[length - 1]), form.reaching(powers[length]) - 1);
        sort(found.begin(), found.end());
        return found;
    }

private:
    bool is_palindrome(i128 x) const {
        vector<int> digits;
        for (; x > 0; x /= base) digits.push_back((int)(x % base));
        return equal(digits.begin(), digits.begin() + (ll)digits.size() / 2, digits.rbegin());
    }

    // k in [low, high] with k = residue (mod base^j), where "top" is the value of the first j digits
    void search(ll j, i128 residue, i128 top, i128 low, i128 high) {
        if (low > high) return;
        limits.tick(4 * base);
        const i128 step = powers[j];
        if ((high - low) / step <= 2 * base || 2 * (j + 1) > length) {
            for (i128 k = low + ((residue - low) % step + step) % step; k <= high; k += step) {
                limits.tick(4 * length);
                if (const i128 value = form.at(k); is_palindrome(value)) found.push_back(value);
            }
            return;
        }
        const i128 place = powers[length - 1 - j];  // of the new digit at the front
        vector<i128> starts(base + 1);              // the least k for each next digit at the front
        for (ll d = 0; d <= base; d++) starts[d] = form.reaching(top + d * place);
        for (ll d = 0; d < base; d++) {
            const i128 next = residue + d * step;
            const ll digit = (ll)(form.at(next) % powers[j + 1] / step);  // j-th from the end, so also from the front
            if (j == 0 && digit == 0) continue;
            search(j + 1, next, top + digit * place, max(low, starts[digit]), min(high, starts[digit + 1] - 1));
        }
    }

    const Quadratic form;
    const ll base, length;
    Limits &limits;
    vector<i128> powers, found;
};

// A027574 and others: the palindromes in the base of the form a k^2 + b k + c, for k >= first: https://oeis.org/A027713
ComputeAll quadratic_palindromes(Quadratic form, ll base) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        if (form.at(form.first) == 0) all.push_back(0);
        for (ll length = 1; (ll)all.size() < last; length++) {
            if (power_of(base, length) > power_of(10, 36))
                throw EvalError(Failure::TooLarge, "the palindromes are too long");
            for (i128 value : PalindromeSearch(form, base, length, limits).values()) all.push_back(to_num(value));
        }
        all.resize(last);
        return all;
    };
}

// ---- maps of the digits ----

// A027615: how many 1's n has in base -2: https://oeis.org/A027615
Num negabinary_ones(const Num &n, Limits &) {
    ll x = n.small(), ones = 0;
    while (x != 0) {
        const ll bit = x & 1;
        ones += bit;
        x = (x - bit) / -2;
    }
    return ones;
}

// A028897 to A028904: the decimal digits of n as digits in another base: https://oeis.org/A028897
Num decimal_digits_in_base(const Num &n, ll base) {
    i128 value = 0, place = 1;
    for (ll x = n.small(); x > 0; x /= 10, place *= base) value += x % 10 * place;
    return to_num(value);
}

// A030101 to A030103: n written backward in the base, read in that base: https://oeis.org/A030101
Num backward_in_base(const Num &n, ll base) {
    i128 value = 0;
    for (ll x = n.small(); x > 0; x /= base) value = value * base + x % base;
    return to_num(value);
}

// A028907 to A028910: the digits of x sorted, where zeros at the front fall away: https://oeis.org/A028907
Num sorted_digits(const BigInt &x, bool down) {
    string text = x.to_string();
    sort(text.begin(), text.end());
    if (down) reverse(text.begin(), text.end());
    return from_text(text);
}

// A030076: 10 minus the largest digit: https://oeis.org/A030076
Num ten_minus_largest_digit(const Num &n, Limits &) {
    const string text = n.to_string();
    return 10 - (*max_element(text.begin(), text.end()) - '0');
}

// n, floor(log_b n), floor(log_b of that), ..., up to the first that is at most 1
vector<ll> logarithm_chain(ll n, ll base) {
    vector<ll> chain{n};
    do {
        ll log = 0;
        for (ll x = chain.back(); x >= base; x /= base) log++;
        chain.push_back(log);
    } while (chain.back() > 1);
    return chain;
}

// A028423 to A028440: the chain written in base b from n on (Golc), or backward, ending with n (Clog), read in base b:
// https://oeis.org/A028423 and https://oeis.org/A028432
Num logarithm_concatenation(const Num &n, ll base, bool ending_with_n, Limits &limits) {
    vector<ll> chain = logarithm_chain(n.small(), base);
    if (!ending_with_n) reverse(chain.begin(), chain.end());
    vector<ll> digits;  // the last one first
    for (ll x : chain) {
        do digits.push_back(x % base), x /= base;
        while (x > 0);
    }
    return from_base(digits, base, limits);
}

// A029837: log_2(n), rounded up: https://oeis.org/A029837
Num binary_order(const Num &n, Limits &) {
    const unsigned long long x = n.small() - 1;
    return x == 0 ? 0 : 64 - __builtin_clzll(x);
}

// A027868: how many zeros n! ends in, the sum of floor(n / 5^i): https://oeis.org/A027868
Num factorial_trailing_zeros(const Num &n, Limits &) {
    ll zeros = 0;
    for (ll x = n.small() / 5; x > 0; x /= 5) zeros += x;
    return zeros;
}

ll zero_digits(const BigInt &x) {  // for x > 0
    ll zeros = 0;
    for (size_t i = 0; i < x.a.size(); i++) {
        int digits = 0;
        for (ll limb = x.a[i]; limb > 0; limb /= 10, digits++) zeros += limb % 10 == 0;
        if (i + 1 < x.a.size()) zeros += 9 - digits;  // a limb inside has 9 digits
    }
    return zeros;
}

// A027869 and A027870: how many 0's n! and 2^n have: https://oeis.org/A027869
vector<Num> zeros_of_factorials(ll last, Limits &limits) {
    vector<Num> all;
    BigInt factorial = 1;
    for (ll n = 0; n <= last; n++) {
        if (n > 1) factorial *= n;
        all.push_back(zero_digits(factorial));
        limits.tick(2 * (ll)factorial.a.size());
    }
    return all;
}

vector<Num> zeros_of_powers_of_2(ll last, Limits &limits) {
    vector<Num> all;
    BigInt power = 1;
    for (ll n = 0; n <= last; n++, power *= 2) {
        all.push_back(zero_digits(power));
        limits.tick(2 * (ll)power.a.size());
    }
    return all;
}

// A028359: 121212... cut into pieces, where the digits of the n-th one add up to n: https://oeis.org/A028359
vector<Num> two_bell_pieces(ll last, Limits &limits) {
    vector<Num> all;
    ll position = 0;  // in 121212...
    for (ll n = 1; n <= last; n++) {
        string piece;
        ll sum = 0;
        while (sum < n) {
            const int digit = position++ % 2 == 0 ? 1 : 2;
            piece += char('0' + digit);
            sum += digit;
        }
        if (sum != n) throw EvalError(Failure::Internal, "the digits don't add up to n");
        all.push_back(Num(piece));
        limits.tick((ll)piece.size());
    }
    return all;
}

// ---- searches ----

ll digit_sum(ll x) {
    ll sum = 0;
    for (; x > 0; x /= 10) sum += x % 10;
    return sum;
}

// A028839: numbers whose digits add up to a square: https://oeis.org/A028839
vector<Num> square_digit_sums(ll last, Limits &limits) {
    vector<Num> all;
    for (ll n = 1; (ll)all.size() < last; n++) {
        const ll sum = digit_sum(n), root = isqrt(sum);
        if (root * root == sum) all.push_back(n);
        limits.tick(8);
    }
    return all;
}

// A028890: numbers whose digits multiply to a Fibonacci number other than 0: https://oeis.org/A028890
// The product only has primes below 10, and by Carmichael's theorem, from F(13) on, each Fibonacci number has a prime
// factor that none before it has, which is at least 12. So the product is 1, 2, 3, 5, 8, 21 or 144. Goes through the
// digits from the first one on, while the product still divides one of them.
vector<Num> fibonacci_digit_products(ll last, Limits &limits) {
    const vector<ll> targets{1, 2, 3, 5, 8, 21, 144};
    auto divides_one = [&](ll product) {
        return any_of(targets.begin(), targets.end(), [&](ll target) { return target % product == 0; });
    };
    vector<Num> all;
    string digits;
    function<void(ll, size_t)> extend = [&](ll product, size_t length) {
        limits.tick(4);
        if (digits.size() == length) {
            if (find(targets.begin(), targets.end(), product) != targets.end()) all.push_back(Num(digits));
            return;
        }
        for (int d = 1; d <= 9 && (ll)all.size() < last; d++)
            if (divides_one(product * d)) {
                digits.push_back(char('0' + d));
                extend(product * d, length);
                digits.pop_back();
            }
    };
    for (size_t length = 1; (ll)all.size() < last; length++) {
        limits.check_digits((double)length);
        extend(1, length);
    }
    return all;
}

// how many palindromes there are from 1 to x
i128 palindromes_up_to(i128 x) {
    if (x <= 0) return 0;
    const string text = to_num(x).to_string();
    const ll length = (ll)text.size(), half = (length + 1) / 2;
    i128 count = 0;
    for (ll shorter = 1; shorter < length; shorter++) count += 9 * power_of(10, (shorter + 1) / 2 - 1);
    const string first = text.substr(0, half);
    count += (i128)stoll(first) - power_of(10, half - 1);  // those with a smaller first half
    return count + (first + reversed(first.substr(0, length / 2)) <= text ? 1 : 0);
}

// A029742: numbers that aren't palindromes: https://oeis.org/A029742
Num nonpalindrome(const Num &n, Limits &) {
    return least_with_count(n.small(), 2 * (i128)n.small() + 100, [](i128 x) { return x - palindromes_up_to(x); });
}

// A029950 and A029951: palindromes whose first digit, and so last digit, is odd, or even. 0 is even.
// https://oeis.org/A029950
Num palindrome_with_first_digit(const Num &n, const string &firsts, bool with_zero) {
    i128 index = n.small() - 1;
    if (with_zero) {
        if (index == 0) return 0;
        index--;
    }
    for (ll length = 1;; length++) {
        const ll half = (length + 1) / 2;
        const i128 rest = power_of(10, half - 1), count = (i128)firsts.size() * rest;
        if (index < count) {
            const string tail = half == 1 ? "" : to_num(index % rest).to_string();
            const string first = firsts[(size_t)(index / rest)] + string(half - 1 - tail.size(), '0') + tail;
            return Num(first.substr(0, half) + reversed(first.substr(0, length / 2)));
        }
        index -= count;
    }
}

// A030094: n where 666 n is a palindrome. That is even, so its first digit is too: https://oeis.org/A030094
vector<Num> times_666_palindromes(ll last, Limits &limits) {
    vector<Num> all{0};
    for (ll length = 1; (ll)all.size() <= last; length++) {
        if (length > 18) throw EvalError(Failure::TooLarge, "the palindromes are too long");
        const ll half = (length + 1) / 2;
        for (ll first = power_of(10, half - 1); first < power_of(10, half) && (ll)all.size() <= last; first++) {
            if (first / power_of(10, half - 1) % 2 != 0) {
                first += power_of(10, half - 1) - 1;  // to the next first digit
                continue;
            }
            ll palindrome = first;
            for (ll rest = length % 2 == 0 ? first : first / 10; rest > 0; rest /= 10)
                palindrome = palindrome * 10 + rest % 10;
            if (palindrome % 666 == 0) all.push_back(palindrome / 666);
            limits.tick(8);
        }
    }
    all.resize(last + 1);
    return all;
}

// A029772, A029776, A029778: numbers k from 0 on where every digit of k is in k^e, or every digit of k^e is in k.
// https://oeis.org/A029772
ComputeAll digits_in_power(int exponent, bool of_k_in_power) {
    return [=](ll last, Limits &limits) {
        vector<Num> all;
        for (ll k = 0; (ll)all.size() < last; k++) {
            const int of_k = digit_set(k), of_power = digit_set(power_of(k, exponent));
            if (of_k_in_power ? (of_k & ~of_power) == 0 : (of_power & ~of_k) == 0) all.push_back(k);
            limits.tick(20);
        }
        return all;
    };
}

// A029783: n that have no digit of n^2. From 10^4 on, the last 4 digits of n and n^2 already have to differ, which only
// a few residues mod 10^4 allow.
vector<Num> exclusionary_squares(ll last, Limits &limits) {
    constexpr ll BLOCK = 10000;
    auto padded_set = [](ll x) {  // of 4 digits, with zeros in front
        int set = 0;
        for (int i = 0; i < 4; i++, x /= 10) set |= 1 << (x % 10);
        return set;
    };
    vector<ll> residues;
    for (ll r = 0; r < BLOCK; r++)
        if ((padded_set(r) & padded_set(r * r % BLOCK)) == 0) residues.push_back(r);
    vector<Num> all;
    auto test = [&](ll n) {
        if ((digit_set(n) & digit_set((i128)n * n)) == 0) all.push_back(n);
    };
    for (ll n = 1; n < BLOCK && (ll)all.size() < last; n++) test(n);
    for (ll block = BLOCK; (ll)all.size() < last; block += BLOCK) {
        for (ll r : residues) test(block + r);
        limits.tick(20 * (ll)residues.size());
    }
    all.resize(last);
    return all;
}

// A030081, A030082, A030088, A030089: p^e for the primes p where every digit of p is in p^e, or none is:
// https://oeis.org/A030081
ComputeAll prime_powers_by_digits(int exponent, bool all_in) {
    return [=](ll last, Limits &limits) {
        constexpr ll BLOCK = 1 << 20;
        vector<Num> all;
        for (ll low = 2; (ll)all.size() < last; low += BLOCK)
            for (ll p : primes_between(low, low + BLOCK - 1, limits)) {
                const i128 value = power_of(p, exponent);
                const int of_p = digit_set(p), of_power = digit_set(value);
                if (all_in ? (of_p & ~of_power) == 0 : (of_p & of_power) == 0) all.push_back(to_num(value));
                if ((ll)all.size() == last) break;
            }
        return all;
    };
}

// A029944 and A029946: the least k >= 1 where k^e has the n-th prime in its digits. Goes through k and marks each prime
// in the digits of k^e that has no k yet.
ComputeAll least_power_with_prime(int exponent) {
    return [=](ll last, Limits &limits) {
        const vector<ll> primes = first_primes(last, limits);
        vector<ll> index(primes.back() + 1, -1);
        for (ll i = 0; i < last; i++) index[primes[i]] = i;
        vector<Num> all(last);
        ll left = last;
        for (ll k = 1; left > 0; k++) {
            const string text = to_num(power_of(k, exponent)).to_string();
            limits.tick(2 * (ll)(text.size() * text.size()));
            for (size_t i = 0; i < text.size(); i++) {
                if (text[i] == '0') continue;
                ll value = 0;
                for (size_t j = i; j < text.size() && (value = value * 10 + (text[j] - '0')) <= primes.back(); j++)
                    if (const ll at = index[value]; at >= 0 && all[at] == Num(0)) all[at] = k, left--;
            }
        }
        return all;
    };
}

// A029943: numbers that are in the digits of their square and their cube. They are the automorphic numbers, whose square
// ends in them (A003226), times powers of 10: https://oeis.org/A029943. The automorphic number with m digits that ends
// in 5 is 5^(2^m) mod 10^m, and the one ending in 6 is 10^m + 1 minus that, if they have m digits.
vector<Num> in_square_and_cube(ll last, Limits &limits) {
    for (ll digits = 2;; digits *= 2) {
        limits.check_digits((double)digits);
        const BigInt modulus = big_pow(10, digits, limits);
        BigInt five = 5;
        for (ll i = 0; i < digits; i++) five = five * five % modulus, limits.tick(4 * (ll)modulus.a.size());
        vector<BigInt> automorphic{1};
        BigInt place = 1;  // 10^(m - 1)
        for (ll m = 1; m <= digits; m++, place *= 10) {
            const BigInt five_m = five % (place * 10), six_m = place * 10 + BigInt(1) - five_m;
            for (const BigInt &x : {five_m, six_m})
                if (x >= place) automorphic.push_back(x);
        }
        vector<BigInt> found{0};
        for (const BigInt &x : automorphic)
            for (BigInt y = x; y < modulus; y *= 10) found.push_back(y);
        if ((ll)found.size() < last) continue;
        sort(found.begin(), found.end());
        return vector<Num>(found.begin(), found.begin() + last);
    }
}

// ---- roots and logarithms ----

// round(10^places sqrt(n)), which is floor((floor(sqrt(4 n 10^(2 places))) + 1) / 2): https://oeis.org/A027662
Num rounded_square_root(const Num &n, ll places, Limits &limits) {
    return (big_root(n.to_big() * big_pow(10, 2 * places, limits) * 4, 2, limits) + BigInt(1)) / 2;
}

// round(10^places log_10(n)), where 10^places log_10(n) + 1/2 is never a whole number: https://oeis.org/A027665
Num rounded_logarithm(const Num &n, ll places, Limits &limits) {
    const string scale = to_num(power_of(10, places)).to_string();
    return floor_scaled("log(" + n.to_string() + ")*" + scale + "/log(10)+1/2", 10, 0, limits);
}

// A029683 and others: the n-th digit after the point of the k-th root of n, in the base, from the whole part of the k-th
// root of n base^(k n): https://oeis.org/A029683
Num digit_of_root(const Num &n, ll k, ll base, Limits &limits) {
    return big_root(n.to_big() * big_pow(base, k * n.small(), limits), k, limits).mod_small(base);
}

// A029881: the Moebius transform of the Thue-Morse sequence A001285, which is 1, and 2 where d - 1 has an odd number of
// binary 1's: the sum of mu(e) A001285(n / e - 1) over the squarefree divisors e of n: https://oeis.org/A029881
Num moebius_of_thue_morse(const Num &n, Limits &limits) {
    vector<ll> primes;
    for (const Factor &factor : factorize(n.small(), limits)) primes.push_back(factor.prime);
    ll sum = 0;
    for (ll subset = 0; subset < 1LL << primes.size(); subset++) {
        ll divisor = 1;
        for (size_t i = 0; i < primes.size(); i++)
            if (subset >> i & 1) divisor *= primes[i];
        const ll thue_morse = 1 + __builtin_popcountll(n.small() / divisor - 1) % 2;
        sum += __builtin_popcountll(subset) % 2 == 0 ? thue_morse : -thue_morse;
    }
    return sum;
}

// A list from a search, where one term takes as long as all before it
NativeSequence searched(int id, ll offset, ll largest, ComputeAll list, const string &method) {
    NativeSequence sequence = from_list(id, offset, largest, std::move(list), method);
    sequence.slow_alone = true;
    return sequence;
}

}  // namespace

vector<NativeSequence> digit_maps() {
    vector<NativeSequence> all;
    const string PALINDROMES = "Searches the values with each number of digits, from both ends of the digits at once.";
    // largest: how many have up to 26 digits, which takes about 2 seconds, and each digit more about 3 times as long. For
    // A027725, 27 digits, as far as its entry goes, and for A029806, 28 in base 8.
    for (auto [id, a, b, c, first, largest] : vector<array<ll, 6>>{
             {27574, 3, 6, 5, 1, 30},  {27577, 4, 12, 14, 0, 10}, {27713, 1, 1, 2, 0, 81}, {27715, 1, 1, 3, 0, 59},
             {27717, 1, 1, 4, 0, 36},  {27720, 1, 0, 1, 0, 48},   {27721, 1, 1, 6, 0, 41}, {27723, 1, 1, 7, 0, 45},
             {27725, 1, 1, 8, 0, 19},  {27727, 1, 1, 9, 0, 77},   {27728, 1, 1, 5, 0, 46}, {28349, 1, 3, 1, 0, 95},
             {28414, 1, 1, 1, 0, 69},  {28554, 1, 3, 0, 0, 45},   {28556, 1, 4, 0, 0, 53}, {28562, 1, 6, 0, 0, 40},
             {28565, 1, 7, 0, 0, 61},  {28571, 1, 9, 0, 0, 48},   {28985, 2, 0, 0, 1, 68}})
        all.push_back(searched((int)id, 1, largest, quadratic_palindromes({a, b, c, first}, 10), PALINDROMES));
    all.push_back(searched(29806, 1, 729, quadratic_palindromes({1, 0, 0, 0}, 8), PALINDROMES));

    all.push_back({27615, 0, 1000000000000000000, negabinary_ones, "Writes n in base -2."});
    for (ll places : {3, 5, 7})
        all.push_back({27660 + (int)(places + 1) / 2, 1, nullopt,
                       [places](const Num &n, Limits &limits) { return rounded_square_root(n, places, limits); },
                       "Rounds the square root of 4 n 10^" + to_string(2 * places) + ", and halves it."});
    for (ll places : {5, 7})
        all.push_back({27665 + (int)(places - 5) / 2, 1, 100000000000000000,
                       [places](const Num &n, Limits &limits) { return rounded_logarithm(n, places, limits); },
                       "Computes log(n) / log(10) to " + to_string(places) + " places, and rounds it."});
    all.push_back({27868, 0, 1000000000000000000, factorial_trailing_zeros, "Adds up floor(n / 5^i)."});
    all.push_back(searched(27869, 0, 20000, zeros_of_factorials, "Counts the 0's of each factorial."));
    all.push_back(searched(27870, 0, 50000, zeros_of_powers_of_2, "Counts the 0's of each power of 2."));
    all.push_back(
        searched(28359, 1, 10000, two_bell_pieces, "Cuts 121212... into pieces with the digit sums 1, 2, 3, ..."));
    for (ll base = 2; base <= 10; base++) {
        all.push_back({28421 + (int)base, 1, 1000000000000000000,
                       [base](const Num &n, Limits &limits) { return logarithm_concatenation(n, base, true, limits); },
                       "Writes floor(log), floor(log(floor(log))), ... in base " + to_string(base) + " in front of n."});
        all.push_back({28430 + (int)base, 1, 1000000000000000000,
                       [base](const Num &n, Limits &limits) { return logarithm_concatenation(n, base, false, limits); },
                       "Writes floor(log), floor(log(floor(log))), ... in base " + to_string(base) + " after n."});
    }
    all.push_back(searched(28839, 1, 1000000, square_digit_sums, "Goes through the numbers and adds up their digits."));
    all.push_back(searched(28890, 1, 1000000, fibonacci_digit_products,
                            "Builds the numbers from the first digit on, while the product of the digits divides 1, "
                            "2, 3, 5, 8, 21 or 144."));
    for (ll base = 2; base <= 9; base++)
        all.push_back({28895 + (int)base, 0, 1000000000000000000,
                       [base](const Num &n, Limits &) { return decimal_digits_in_base(n, base); },
                       "Reads the decimal digits of n in base " + to_string(base) + "."});
    for (bool down : {false, true})
        all.push_back({28907 + down, 0, nullopt,
                       [down](const Num &n, Limits &limits) {
                           return sorted_digits(big_mul(n.to_big(), n.to_big(), limits), down);
                       },
                       "Sorts the digits of n^2."});
    for (bool down : {false, true})
        all.push_back({28909 + down, 0, 100000,
                       [down](const Num &n, Limits &limits) { return sorted_digits(big_pow(2, n.small(), limits), down); },
                       "Sorts the digits of 2^n."});
    for (ll k = 3; k <= 9; k++)
        all.push_back({29680 + (int)k, 1, 20000,
                       [k](const Num &n, Limits &limits) { return digit_of_root(n, k, 10, limits); },
                       "The last digit of the whole part of (n 10^(" + to_string(k) + " n))^(1/" + to_string(k) + ")."});
    all.push_back({29691, 1, 200000, [](const Num &n, Limits &limits) { return digit_of_root(n, 2, 2, limits); },
                   "The last binary digit of the whole part of (n 4^n)^(1/2)."});
    all.push_back({29693, 1, 100000, [](const Num &n, Limits &limits) { return digit_of_root(n, 3, 2, limits); },
                   "The last binary digit of the whole part of (n 8^n)^(1/3)."});
    all.push_back({29742, 1, 1000000000000000000, nonpalindrome,
                   "Counts the palindromes up to a number, to find the n-th other one."});
    all.push_back(searched(29772, 1, 1000000, digits_in_power(2, true), "Compares the digits of each k and k^2."));
    all.push_back(searched(29776, 1, 1000000, digits_in_power(3, true), "Compares the digits of each k and k^3."));
    all.push_back(searched(29778, 1, 3000, digits_in_power(3, false), "Compares the digits of each k and k^3."));
    all.push_back(searched(29783, 1, 12000, exclusionary_squares,
                            "Compares the digits of n and n^2, for the few n whose last 4 digits allow it."));
    all.push_back({29837, 1, 1000000000000000000, binary_order, "The number of binary digits of n - 1."});
    all.push_back({29881, 1, 1000000000000000000, moebius_of_thue_morse,
                   "Adds up mu(e) A001285(n / e - 1) over the squarefree divisors e of n."});
    all.push_back(searched(29943, 1, 100000, in_square_and_cube, "Multiplies the automorphic numbers by powers of 10."));
    all.push_back(searched(29944, 1, 100000, least_power_with_prime(2),
                            "Goes through the squares and marks the primes in their digits."));
    all.push_back(searched(29946, 1, 50000, least_power_with_prime(3),
                            "Goes through the cubes and marks the primes in their digits."));
    all.push_back({29950, 1, 1000000000000000000,
                   [](const Num &n, Limits &) { return palindrome_with_first_digit(n, "13579", false); },
                   "Counts the palindromes of each length, then mirrors the first half."});
    all.push_back({29951, 1, 1000000000000000000,
                   [](const Num &n, Limits &) { return palindrome_with_first_digit(n, "2468", true); },
                   "Counts the palindromes of each length, then mirrors the first half."});
    all.push_back({30076, 1, nullopt, ten_minus_largest_digit, "Finds the largest digit of n."});
    for (auto [id, exponent, all_in, largest] : vector<array<ll, 4>>{
             {30081, 2, 1, 1000000}, {30082, 3, 1, 1000000}, {30088, 2, 0, 600}, {30089, 3, 0, 40}})
        all.push_back(searched((int)id, 1, largest, prime_powers_by_digits((int)exponent, all_in),
                                "Compares the digits of each prime and its power."));
    all.push_back(searched(30094, 0, 1000000, times_666_palindromes, "Goes through the even palindromes."));
    for (ll base = 2; base <= 4; base++)
        all.push_back({30099 + (int)base, 0, 1000000000000000000,
                       [base](const Num &n, Limits &) { return backward_in_base(n, base); },
                       "Writes n backward in base " + to_string(base) + "."});
    return all;
}
