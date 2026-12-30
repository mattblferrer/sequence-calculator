// One step of a one-dimensional cellular automaton on the binary digits of n, and what can be asked about that: which
// numbers have a predecessor, how many, and which one. Place i of a number is the digit for 2^i.

#include <bit>
#include <cmath>

#include "native/tools.hpp"
#include "num/big_math.hpp"

namespace {

using Word = uint64_t;

constexpr ll LARGEST = ANY_64_BIT / 8;  // the results are up to 4 times as large

// The digit in place i of the result is the new cell for the digits i, i - 1 and i - 2 of x as left, middle and right. The
// rule number has it at bit 4 left + 2 middle + right, as usual. So the pattern can grow by two places, and the result is 2
// or 4 times what it would be if the cells stayed in their places.
Word step(int rule, Word x) {
    const Word left = x, middle = x << 1, right = x << 2;
    Word result = 0;
    for (int i = 0; i < 8; i++)
        if (rule >> i & 1) result |= (i & 4 ? left : ~left) & (i & 2 ? middle : ~middle) & (i & 1 ? right : ~right);
    return result;
}

// 2^shift is for the places on the right that a definition leaves out
NativeSequence one_step(int id, int rule, int shift, const string &where) {
    return {.id = id, .offset = 0, .largest = LARGEST,
            .compute = [=](const Num &n, Limits &) -> Num { return (ll)(step(rule, n.small()) >> shift); },
            .method = "One step of Rule " + std::to_string(rule) + " on n in binary, for all digits at once" + where + "."};
}

// ---- predecessors ----

// How many x have step(rule, x) = y? Goes through the places from the right, and counts the possible digits of x so far by
// the last two. This is for rules like 110 and 124, where cells stay OFF without an ON cell above, and the one to the left of
// a pattern always turns ON. So x ends before y does.
ll predecessors(int rule, Word y) {
    ll counts[4] = {1, 0, 0, 0};  // at 2 last + the one before
    for (; y; y >>= 1) {
        ll next[4] = {};
        for (int last_two = 0; last_two < 4; last_two++)
            for (int digit = 0; digit < 2; digit++)
                if ((rule >> (4 * digit + last_two) & 1) == (int)(y & 1)) next[2 * digit + last_two / 2] += counts[last_two];
        copy(next, next + 4, counts);
    }
    // From here on, the digits of x are 0, and those of the result have to be 0 too.
    ll all = 0;
    for (int last_two = 0; last_two < 4; last_two++)
        if (!(rule >> last_two & 1) && !(rule >> (last_two / 2) & 1)) all += counts[last_two];
    return all;
}

// https://oeis.org/A269162: the only x that becomes y with Rule 30, or 0 if there is none. As left is the exclusive or of the
// new cell and (middle or right), the digits of x follow from the right one by one.
Word before_rule_30(Word y) {
    Word x = 0;
    for (int i = 0; i < bit_width(y); i++) x |= ((y ^ (x << 1 | x << 2)) >> i & 1) << i;
    return x < (Word(1) << 61) && step(30, x) == y ? x : 0;
}

// The oldest ancestor of n with Rule 30, and how many steps there are from it to n: https://oeis.org/A269165
pair<Word, ll> oldest_ancestor(Word n) {
    ll steps = 0;
    for (Word before = before_rule_30(n); before; before = before_rule_30(n)) n = before, steps++;
    return {n, steps};
}

NativeSequence search(int id, ll offset, bool (*belongs)(Word), const string &what) {
    auto block = [=](ll low, ll high) {
        vector<char> marks(high - low);
        for (ll n = low; n < high; n++) marks[n - low] = belongs(n);
        return marks;
    };
    return {.id = id, .offset = offset, .largest = 2000000,
            .compute = [=](const Num &n, Limits &limits) -> Num { return nth_by_sweep(n.small() - offset + 1, 0, block, limits); },
            .method = "Goes through all numbers, and finds out digit by digit " + what + ".",
            .list = [=](ll n, Limits &limits) { return list_by_sweep(n - offset + 1, 0, block, limits); },
            .list_up_to = 2000000};
}

// ---- rules that depend on n, or for other neighborhoods ----

// https://oeis.org/A352528: place i is the new cell of rule 2n mod 256 for the digits i + 2, i + 1 and i
Num rule_of_itself(const Num &n, Limits &) { return (ll)(step((int)(2 * n.small() % 256), n.small()) >> 2); }

// https://oeis.org/A356215: the same with two digits, i + 1 and i, and rule 2n mod 16
Num rule_of_itself_for_two(const Num &n, Limits &) {
    const Word x = n.small(), rule = 2 * x % 16;
    Word result = 0;
    for (int i = 0; x >> i; i++) result |= (rule >> (x >> i & 3) & 1) << i;
    return (ll)result;
}

// https://oeis.org/A356195: place i is the digit of 2n in place w, where w is how many ones n has from place i on
Num totalistic_rule_of_itself(const Num &n, Limits &) {
    const Word x = n.small();
    Word result = 0;
    for (int i = 0; x >> i; i++) result |= (2 * x >> popcount(x >> i) & 1) << i;
    return (ll)result;
}

// https://oeis.org/A202857: a cell turns ON if 2 or 4 of the five cells around it, with itself, are. Without the zeros at the
// end. It is the same for 2n and n, so this can start with an odd number.
Num code_20(const Num &n, Limits &) {
    Word x = n.small(), result = 0;
    if (x == 0) return 0;
    x >>= countr_zero(x);
    for (int i = 0; i < 64; i++) {
        const int ones = popcount((x << 4 >> i) & 31);
        if (ones == 2 || ones == 4) result |= Word(1) << i;
    }
    return result ? (ll)(result >> countr_zero(result)) : 0;
}

// https://oeis.org/A268669: n as a polynomial modulo 2, divided by x + 1 as often as possible. It is divisible if it has an
// even number of ones. Place i of the quotient is then the sum of the places above i.
Num without_x_plus_1(const Num &n, Limits &) {
    Word x = n.small();
    while (popcount(x) % 2 == 0) {
        x >>= 1;
        for (int shift = 1; shift < 64; shift *= 2) x ^= x >> shift;
    }
    return (ll)x;
}

// https://oeis.org/A332464, one step of Rule 124 on the sum of the divisors
Num rule_124_on_sigma(const Num &n, Limits &limits) {
    Word sum = 1;
    for (auto [prime, exponent] : factorize(n.small(), limits)) {
        Word powers = 1;
        for (int i = 0; i < exponent; i++) powers = powers * prime + 1;
        sum *= powers;
    }
    return (ll)step(124, sum);
}

// ---- triangles of exclusive ors that stay the same when they are turned ----

// The n-digit numbers, with zeros in front, whose triangle has the same three sides, read around it: https://oeis.org/A335061
// Every row of the triangle has the exclusive ors of the neighbors above. If the right side, from the top, is the first row,
// then the rest is too, because the rule looks the same from all three sides. The last digit of row j is the sum of
// binomial(j, i) x_i over the last digits x_0, x_1, ... of the number. So these are linear equations for the digits. The
// result has solutions that all others are sums of, each with its own highest digit, which the others don't have.
vector<Word> turning_triangles(int n) {
    vector<Word> equations;
    for (int row = 0; row < n; row++) {
        Word equation = Word(1) << (n - 1 - row);  // digit number "row" from the left
        for (int i = 0; i <= row; i++)
            if ((row & i) == i) equation ^= Word(1) << i;
        equations.push_back(equation);
    }
    // Gauss: give every equation a lowest digit that the others don't have
    vector<int> solved_at(n, -1);
    size_t used = 0;
    for (int place = 0; place < n; place++) {
        size_t pivot = used;
        while (pivot < equations.size() && !(equations[pivot] >> place & 1)) pivot++;
        if (pivot == equations.size()) continue;
        swap(equations[used], equations[pivot]);
        for (size_t i = 0; i < equations.size(); i++)
            if (i != used && equations[i] >> place & 1) equations[i] ^= equations[used];
        solved_at[place] = (int)used++;
    }
    // The equations give the digits in the solved places from the free ones above them.
    vector<Word> solutions;
    for (int free = 0; free < n; free++) {
        if (solved_at[free] >= 0) continue;
        Word solution = Word(1) << free;
        for (int place = 0; place < free; place++)
            if (solved_at[place] >= 0 && equations[solved_at[place]] >> free & 1) solution |= Word(1) << place;
        solutions.push_back(solution);
    }
    return solutions;
}

Num turning_triangle(const Num &n, Limits &limits) {
    ll index = n.small() - 1;
    for (int digits = 1;; digits++) {
        limits.tick(digits * digits);
        const vector<Word> solutions = turning_triangles(digits);
        if (index >> solutions.size()) {
            index -= 1LL << solutions.size();
            continue;
        }
        Word result = 0;  // in increasing order, because the highest digits are different
        for (size_t i = 0; i < solutions.size(); i++)
            if (index >> i & 1) result ^= solutions[i];
        return (ll)result;
    }
}

}  // namespace

vector<NativeSequence> automaton_steps() {
    const string stay = ", without the new cell on the right";
    const string by_digits = "how many predecessors they have with Rule 124";
    return {
        // https://oeis.org/A161903 and A269160 to A269174 are one step of Rules 110, 30, 86, 126 and 124
        one_step(161903, 110, 1, stay),
        one_step(269160, 30, 0, ""),
        one_step(269161, 86, 0, ""),
        one_step(269173, 126, 0, ""),
        one_step(269174, 124, 0, ""),
        // https://oeis.org/A292680 and A292681, Rule 6, https://oeis.org/A292682, Rule 230
        one_step(292680, 6, 0, ""),
        one_step(292681, 6, 1, stay),
        one_step(292682, 230, 1, stay),
        // https://oeis.org/A387312 and A396059
        one_step(387312, 30, 1, stay),
        one_step(396059, 90, 1, stay),
        {332464, 1, 100000000000000000, rule_124_on_sigma, "Factors n, and does one step of Rule 124 on the sum of its divisors in binary."},
        {269162, 0, LARGEST, [](const Num &n, Limits &) -> Num { return (ll)before_rule_30(n.small()); },
         "Finds the digits of the predecessor one by one from the right."},
        {269165, 0, LARGEST, [](const Num &n, Limits &) -> Num { return (ll)oldest_ancestor(n.small()).first; },
         "Goes back with Rule 30 for as long as there is a predecessor."},
        {269166, 0, LARGEST, [](const Num &n, Limits &) -> Num { return oldest_ancestor(n.small()).second; },
         "Goes back with Rule 30 for as long as there is a predecessor, and counts the steps."},
        {269175, 0, LARGEST, [](const Num &n, Limits &) -> Num { return predecessors(124, n.small()); },
         "Counts the predecessors digit by digit, from their last two digits."},
        // https://oeis.org/A269163 and A269164
        search(269163, 0, [](Word n) { return n == 0 || before_rule_30(n) != 0; }, "if they have a predecessor with Rule 30"),
        search(269164, 1, [](Word n) { return n > 0 && before_rule_30(n) == 0; }, "if they have a predecessor with Rule 30"),
        // https://oeis.org/A269176 to A269178
        search(269176, 1, [](Word n) { return predecessors(124, n) == 0; }, by_digits),
        search(269177, 0, [](Word n) { return predecessors(124, n) > 0; }, by_digits),
        search(269178, 0, [](Word n) { return predecessors(124, n) == 1; }, by_digits),
        // https://oeis.org/A186083, the values of A161903, which are half of the results of Rule 110
        search(186083, 1, [](Word n) { return predecessors(110, 2 * n) > 0; }, "how many predecessors they have with Rule 110"),
        {352528, 0, LARGEST, rule_of_itself, "One step of rule 2n mod 256 on n in binary, for all digits at once."},
        {356215, 0, LARGEST, rule_of_itself_for_two, "One step of rule 2n mod 16 for two neighbors, digit by digit."},
        {356195, 0, LARGEST, totalistic_rule_of_itself, "Counts the ones from every digit of n on, and looks up that digit of 2n."},
        {202857, 1, LARGEST / 4, code_20, "Counts the ones among five digits around every place."},
        {268669, 1, ANY_64_BIT, without_x_plus_1, "Divides the polynomial by x + 1 while it has an even number of ones."},
        {335061, 1, 10000000, turning_triangle, "Solves the linear equations for the digits modulo 2, row by row."},
        // https://oeis.org/A208148: n^(3n - 2), a state for each sum of three cells from 0 to 3 (n - 1)
        {208148, 1, nullopt,
         [](const Num &n, Limits &limits) -> Num {
             limits.check_digits(n.is_small() ? 3 * (double)n.small() * log10((double)n.small() + 1) : 1e30);
             return big_pow(n.small(), 3 * n.small() - 2, limits);
         },
         "Calculates the power n^(3n - 2)."},
    };
}
