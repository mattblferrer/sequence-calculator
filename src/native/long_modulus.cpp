#include "native/long_modulus.hpp"

#include "num/big_math.hpp"

Words words_of(const BigInt &n, Limits &limits) {
    vector<ll> halves = to_base(n, 1LL << 32, limits);
    while (halves.size() > 2 && halves.back() == 0) halves.pop_back();
    if (halves.size() % 2) halves.push_back(0);
    Words words;
    for (size_t i = 0; i < halves.size(); i += 2) words.push_back((ull)halves[i] | (ull)halves[i + 1] << 32);
    while (words.size() > 1 && words.back() == 0) words.pop_back();
    if (words.empty()) words.push_back(0);
    return words;
}

bool is_zero(const Words &a) { return all_of(a.begin(), a.end(), [](ull word) { return word == 0; }); }

bool bit(const Words &a, size_t i) { return a[i / 64] >> (i % 64) & 1; }

size_t bit_length(const Words &a) {
    size_t words = a.size();
    while (words && !a[words - 1]) words--;
    return words ? 64 * words - (size_t)__builtin_clzll(a[words - 1]) : 0;
}

Words shifted(Words a, size_t shift) {
    const size_t whole = shift / 64, rest = shift % 64;
    a.erase(a.begin(), a.begin() + (ptrdiff_t)whole);
    for (size_t i = 0; rest && i < a.size(); i++)
        a[i] = a[i] >> rest | (i + 1 < a.size() ? a[i + 1] << (64 - rest) : 0);
    return a;
}

size_t trailing_zeros(const Words &a) {
    size_t zeros = 0;
    while (!bit(a, zeros)) zeros++;
    return zeros;
}

LongOddModulus::LongOddModulus(const BigInt &number, Limits &limits, size_t spare): limits(limits), n(words_of(number, limits)) {
    length = (bit_length(n) + spare + 63) / 64;
    n.resize(length);
    inverse = n[0];
    for (int i = 0; i < 5; i++) inverse *= 2 - n[0] * inverse;
    inverse = 0 - inverse;
    one = words_of(big_pow(2, 64 * (ll)length, limits) % number, limits);
    one.resize(length);
    with_size(length, [&]<size_t SIZE>() { kernel_add = ::add_product<SIZE>, kernel_reduce = ::reduce<SIZE>; });
    const Words two = plus(one, one);
    square = power(two, {64 * (ull)length});
}

Words LongOddModulus::from(ll x) const {
    Words small(length);
    small[0] = x < 0 ? 0 - (ull)x : (ull)x;
    const Words result = times(small, square);
    return x < 0 ? minus(Words(length), result) : result;
}

Words LongOddModulus::plain(const Words &a) const {
    Words sum = a, result(length);
    sum.resize(2 * length + 1);
    kernel_reduce(result.data(), sum.data(), n.data(), inverse, length);
    return result;
}

Words LongOddModulus::plus(const Words &a, const Words &b) const {
    Words sum = a;
    if (long_add(sum.data(), b.data(), length) || !long_less(sum.data(), n.data(), length)) long_subtract(sum.data(), n.data(), length);
    return sum;
}

Words LongOddModulus::minus(const Words &a, const Words &b) const {
    Words difference = a;
    if (long_subtract(difference.data(), b.data(), length)) long_add(difference.data(), n.data(), length);
    return difference;
}

Words LongOddModulus::half(Words a) const {
    const ull carry = a[0] & 1 ? long_add(a.data(), n.data(), length) : 0;
    a = shifted(std::move(a), 1);
    a[length - 1] |= carry << 63;
    return a;
}

Words LongOddModulus::times(const Words &a, const Words &b) const {
    limits.tick(2 * work_of_product());
    Words sum(2 * length + 1), result(length);
    kernel_add(sum.data(), a.data(), b.data(), length);
    kernel_reduce(result.data(), sum.data(), n.data(), inverse, length);
    return result;
}

Words LongOddModulus::power(const Words &a, const Words &exponent) const {
    Words result = one, sum(2 * length + 1);
    const auto multiply = [&](const Words &by) {
        limits.tick(2 * work_of_product());
        fill(sum.begin(), sum.end(), 0);
        kernel_add(sum.data(), result.data(), by.data(), length);
        kernel_reduce(result.data(), sum.data(), n.data(), inverse, length);
    };
    for (size_t i = bit_length(exponent); i-- > 0;) {
        multiply(result);
        if (bit(exponent, i)) multiply(a);
    }
    return result;
}
