// The family DF, digit functions, part 5: numbers whose digits in some base are in order or all different, numbers in
// fractional bases, and digits of roots. Each one cites its entry, https://oeis.org/A..., for the definition.

#include <algorithm>

#include "native/constants.hpp"
#include "native/digit_tools.hpp"
#include "num/big_math.hpp"

using namespace digit_tools;

namespace {

// ---- numbers whose digits are in order ----

enum class Order { Up, Down, StrictlyDown, AllDifferent };  // for Up and Down, digits can be equal

i128 choose(ll n, ll k) {  // only for results far below 2^127
    if (k < 0 || k > n) return 0;
    k = min(k, n - k);
    i128 result = 1;
    for (ll i = 1; i <= k; i++) result = result * (n - k + i) / i;
    return result;
}

// How many ways are there to write "rest" more digits after the digit d, when "used" digits are there already?
i128 ways_to_go_on(Order order, ll base, ll d, ll used, ll rest) {
    switch (order) {
        case Order::Up: return choose(base - d + rest - 1, rest);  // from d to base - 1
        case Order::Down: return choose(d + rest, rest);           // from 0 to d
        case Order::StrictlyDown: return choose(d, rest);
        case Order::AllDifferent: break;
    }
    i128 ways = 1;
    for (ll i = 0; i < rest; i++) ways *= max(base - used - i, 0LL);
    return ways;
}

// The n-th number whose digits are in this order, where 0 is the first: https://oeis.org/A023745 (Up), A023759 (Down),
// A023796 (StrictlyDown) and A023803 (AllDifferent). Counts those with each length, and then with each next digit.
Num with_ordered_digits(const Num &n, Order order, ll base, Limits &limits) {
    if (n == Num(1)) return 0;
    i128 left = n.small() - 2;  // how many positive ones come before it
    ll length = 1;
    for (;; length++) {
        i128 count = 0;
        for (ll d = 1; d < base; d++) count += ways_to_go_on(order, base, d, 1, length - 1);
        limits.tick(50 * base);
        if (left < count) break;
        left -= count;
    }
    vector<ll> digits;
    while ((ll)digits.size() < length) {
        const ll used = (ll)digits.size();
        limits.tick(50 * base);
        for (ll d = 0; d < base; d++) {
            if (digits.empty()) {
                if (d == 0) continue;
            } else if ((order == Order::Up && d < digits.back()) || (order == Order::Down && d > digits.back()) ||
                       (order == Order::StrictlyDown && d >= digits.back()) ||
                       (order == Order::AllDifferent && find(digits.begin(), digits.end(), d) != digits.end())) {
                continue;
            }
            const i128 ways = ways_to_go_on(order, base, d, used + 1, length - used - 1);
            if (left < ways) {
                digits.push_back(d);
                break;
            }
            left -= ways;
        }
    }
    reverse(digits.begin(), digits.end());
    return from_base(digits, base, limits);
}

// ---- fractional bases ----

// A024629 and others: n in base p/q. The last digit is n mod p, and what is before it is q floor(n / p):
// https://oeis.org/A024629
Num in_fractional_base(const Num &n, ll p, ll q, Limits &limits) {
    string text;
    BigInt rest = n.to_big();
    while (!rest.is_zero()) {
        text += char('0' + rest.mod_small(p));
        rest /= p, rest *= q;
        limits.tick(4 * (ll)rest.a.size());
        limits.check_digits((double)text.size());
    }
    return from_text(reversed(text));
}

// ---- digits of roots ----

// A023961 and others: the first digit after the point of the k-th root of n: https://oeis.org/A023961
Num first_digit_of_root(const Num &n, ll k, Limits &limits) {
    return big_root(n.to_big() * big_pow(10, k, limits), k, limits).mod_small(10);
}

// A023957, A023959 and A023977: a digit after the point of the n-th root of n, which is irrational for n > 1:
// https://oeis.org/A023957
Num digit_of_own_root(const Num &n, ll base, ll place, Limits &limits) {
    if (n == Num(1)) return 0;
    const string text = n.to_string();
    return floor_scaled("exp(log(" + text + ")/" + text + ")", base, place, limits).mod_small(base);
}

// ---- others ----

// A027386 to A027389: how many ends the digits of n have, drawn in different ways: https://oeis.org/A027386
Num ends_of_digits(const Num &n, const array<int, 10> &ends) {
    ll total = 0;
    for (char c : n.to_string()) total += ends[c - '0'];
    return total;
}

// A023989: how often each digit is in the term before, from 0 to 9: https://oeis.org/A023989
string summarize_upward(const string &term, ll, Limits &) {
    string sorted = term;
    sort(sorted.begin(), sorted.end());
    return say(sorted, 10);
}

// A025016: the last digits of 0! + 1! + 2! + ..., from the last one on: https://oeis.org/A025016
// That is 1 + 1 (1 + 2 (1 + 3 (1 + ...))). From some k on, k! ends in enough zeros.
vector<Num> digits_of_factorial_sum(ll last, Limits &limits) {
    constexpr ll PART = 1000000000;
    const ll count = last + 1;
    ll k = 5, zeros = 1;  // of k!
    while (zeros < count) {
        k += 5;
        for (ll rest = k; rest % 5 == 0; rest /= 5) zeros++;
    }
    vector<ll> sum(count / 9 + 1);  // 9 digits each, the last ones first
    for (; k >= 0; k--) {           // times k + 1, plus 1
        ll carry = 1;
        for (ll &part : sum) carry += part * (k + 1), part = carry % PART, carry /= PART;
        limits.tick(3 * (ll)sum.size());
    }
    vector<Num> digits;
    for (ll i = 0; i < count; i++) {
        digits.push_back(sum[i / 9] % 10);
        sum[i / 9] /= 10;
    }
    return digits;
}

}  // namespace

vector<NativeSequence> digit_bases() {
    vector<NativeSequence> all;
    // offset 1, and for the last two orders, the lists end
    auto ordered = [&](int id, Order order, ll base, ll largest, const string &rule) {
        all.push_back({id, 1, largest,
                       [=](const Num &n, Limits &limits) { return with_ordered_digits(n, order, base, limits); },
                       "Counts the numbers in base " + to_string(base) + " with each length, and then with each next digit, " +
                           "whose digits " + rule + "."});
    };
    const vector<ll> bases{3, 4, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16};
    for (size_t i = 0; i < bases.size(); i++) {
        ordered(23745 + (int)i, Order::Up, bases[i], 100000000000, "never decrease");
        ordered(23759 + (int)i, Order::Down, bases[i], 100000000000, "never increase");
    }
    ordered(23796, Order::StrictlyDown, 15, 32767, "decrease");
    ordered(23797, Order::StrictlyDown, 16, 65535, "decrease");
    for (auto [id, base, count] : vector<tuple<int, ll, ll>>{
             {23803, 8, 95901}, {23804, 9, 876809}, {23805, 11, 98641011}, {23806, 12, 1193556233}, {23807, 13, 15624736141},
             {23808, 14, 220048367319}, {23809, 15, 3317652307271}, {23810, 16, 53319412081141}})
        ordered(id, Order::AllDifferent, base, count, "are all different");

    int id = 24629;
    for (ll p = 3; p <= 10; p++)
        for (ll q = 2; q < p; q++, id++)
            all.push_back({id, 0, nullopt, [p, q](const Num &n, Limits &limits) { return in_fractional_base(n, p, q, limits); },
                           "The last digit is n mod " + to_string(p) + ", and those before it are " + to_string(q) +
                               " floor(n / " + to_string(p) + ") in the same base."});
    for (int k = 2; k <= 9; k++)
        all.push_back({23959 + k, 1, nullopt, [k](const Num &n, Limits &limits) { return first_digit_of_root(n, k, limits); },
                       "The last digit of the whole part of (10^" + to_string(k) + " n)^(1/" + to_string(k) + ")."});
    all.push_back({23957, 1, 100000, [](const Num &n, Limits &limits) { return digit_of_own_root(n, 10, n.small(), limits); },
                   "Computes exp(log(n) / n) to n places."});
    all.push_back({23959, 1, 300000, [](const Num &n, Limits &limits) { return digit_of_own_root(n, 2, n.small(), limits); },
                   "Computes exp(log(n) / n) to n binary places."});
    all.push_back({23977, 1, 100000000000000000,
                   [](const Num &n, Limits &limits) { return digit_of_own_root(n, 10, 1, limits); },
                   "The first digit after the point of exp(log(n) / n)."});

    const vector<array<int, 10>> ends{{0, 2, 2, 2, 2, 2, 1, 2, 0, 1},
                                      {0, 2, 2, 2, 4, 2, 1, 2, 0, 1},
                                      {0, 2, 2, 2, 2, 2, 1, 4, 0, 1},
                                      {0, 2, 2, 2, 4, 2, 1, 4, 0, 1}};
    for (size_t i = 0; i < ends.size(); i++)
        all.push_back({27386 + (int)i, 0, nullopt, [e = ends[i]](const Num &n, Limits &) { return ends_of_digits(n, e); },
                       "Adds up the ends of each decimal digit of n."});

    all.push_back(from_list(23989, 0, 1000000, iterate(0, "2", summarize_upward),
                            "Counts how often each digit is in the term before, from 0 to 9."));
    all.push_back(from_list(25016, 0, 60000, digits_of_factorial_sum,
                            "Computes 1 + 1 (1 + 2 (1 + 3 (...))) mod a power of 10, up to a factorial that ends in enough zeros."));
    return all;
}
