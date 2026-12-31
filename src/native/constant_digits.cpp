// Digits of real constants, in any base. The table at the end has an expression for each constant of CD-1. The others are in
// web/data/tables, made by scripts/constants.py.
//
// The offset in the OEIS is the number of digits before the point, and n counts on from there: pi = 3.14... has offset 1, so
// a(1) = 3. For 0.0012... it is 0, and a(0) is the first digit after the point.

#include <cmath>
#include <set>

#include "native/constants.hpp"
#include "native/tools.hpp"

struct Constant {
    int id;
    ll offset;
    int base;
    string expression;  // see constants.hpp
};

// What an expression can use, how many decimal places that alone gets to in 2 to 4 seconds on the page, and how it works
struct Ingredient {
    string name;
    ll places;
    string method;
};

static const vector<Ingredient> INGREDIENTS{
    {"pi", 1000000, "pi comes from the Chudnovsky series, with about 14 digits from each term."},
    {"e", 1000000, "e is the sum of 1 / k!, added up in halves of similar size."},
    {"phi", 1000000, "phi is (1 + sqrt(5)) / 2, with the square root by Newton's method."},
    // with one more, a power of 2 in the algorithm doubles, and it takes about twice as long
    {"gamma", 56800, "gamma, Euler's constant, comes from Brent and McMillan's algorithm: a quotient of two sums, minus a "
     "logarithm."},
    {"zeta3", 500000, "zeta(3) comes from the series of Amdeberhan and Zeilberger, with 3 digits from each term."},
    {"catalan", 150000, "Catalan's constant comes from a series of Lupas, where each term is about 1/4 of the one before."},
    {"glaisher", 10010, "The 12th root of 4 pi e^(gamma + 12 S / pi^2), where S is the sum of (-1)^(k+1) log(k) / k^2, with "
     "the method of Cohen, Rodriguez Villegas and Zagier."},
    {"khinchin", 6000, "Khinchin's constant comes from a series of Bailey, Borwein and Crandall, with the values of the zeta "
     "function at even numbers."},
    {"dottie", 120000, "Newton's method for cos(x) = x, with twice as many digits in each step."},
    {"sqrt", 1000000, "The square root comes from Newton's method."},
    {"cbrt", 1000000, "The cube root comes from Newton's method."},
    {"log", 250000, "The logarithm comes from the arithmetic-geometric mean."},
    {"log(n)", 500000, "The logarithm comes from series for artanh(1/m), added up in halves of similar size."},
    {"root", 1000000, "The root comes from Newton's method."},
    {"power", 130000, "The power x^y is e^(y log(x))."},
    {"exp", 160000, "The exponential function comes from its series, after halving the number many times."},
    {"sin", 150000, "Sine and cosine come from the series of the cosine, after halving the angle many times."},
    {"cos", 150000, "Sine and cosine come from the series of the cosine, after halving the angle many times."},
    {"tan", 100000, "The tangent is a quotient of sine and cosine, from the series of the cosine."},
    {"arcsin", 60000, "The angle comes from sines and cosines, with three times as many digits in each step."},
    {"arccos", 60000, "The angle comes from sines and cosines, with three times as many digits in each step."},
    {"arctan", 60000, "The angle comes from sines and cosines, with three times as many digits in each step."},
    {"sinh", 100000, "Hyperbolic functions come from the exponential function."},
    {"cosh", 100000, "Hyperbolic functions come from the exponential function."},
    {"tanh", 60000, "Hyperbolic functions come from the exponential function."},
    {"arcsinh", 250000, "The logarithm comes from the arithmetic-geometric mean."},
    {"arccosh", 250000, "The logarithm comes from the arithmetic-geometric mean."},
    {"arctanh", 250000, "The logarithm comes from the arithmetic-geometric mean."},
    {"Gamma", 130000, "Gamma comes from a series for its integral up to some N, where the rest doesn't matter."},
    {"Gamma(k/12)", 250000, "Gamma(k/12) comes from Gamma(1/3) and Gamma(1/4), and these from arithmetic-geometric means."},
    {"zeta", 150000, "The zeta function at an odd number comes from a series like the one of Amdeberhan and Zeilberger for "
     "zeta(3), with 3 digits from each term. For few places it is an alternating series, with the method of Cohen, Rodriguez "
     "Villegas and Zagier, and for large numbers a product over primes."},
    {"zeta(2k)", 1000000, "The zeta function at an even number is a Bernoulli number times a power of pi."},
    {"zeta(s,a,m)", 10010, "Zeta functions and their derivatives come from the Euler-Maclaurin formula, with a bound for the "
     "error."},
    {"solve", 1000000, "solve(f,s) is the x near s where f is 0. It comes from Newton's method, and the slope of f proves that "
     "there is exactly one."},
    {"series", 0, "The terms of sum(f,s) and product(f,s) are for k = s, s + 1, and so on. If they get small fast, it "
     "ends when a bound for their size proves that the rest doesn't matter. If not, the rest comes from a power series in 1/k "
     "and the Euler-Maclaurin formula, with a bound for the error, and with powers of log(k) from derivatives of the zeta "
     "function. If k only stands in prime(k), it comes from a power series in 1/p and values of the zeta function, or for the "
     "primes of a class, of L-functions. An alternating sum of a completely monotone function of k, such as (-1)^k/log(k), "
     "uses the weights of Cohen, Rodriguez Villegas and Zagier, which are off by less than the first term over 5.8^n."},
};

static size_t end_of_brackets(const string &expression, size_t start) {  // start is after the first one
    for (int depth = 1; depth > 0 && start < expression.size(); start++)
        depth += (expression[start] == '(') - (expression[start] == ')');
    return start;
}

// Is this a whole number or a fraction whose denominator divides 12, as Gamma needs for its fast formulas?
static bool is_twelfth(const string &x) {
    if (x.empty() || x.find_first_not_of("0123456789/-") != string::npos) return false;
    const size_t slash = x.find('/');
    if (slash == string::npos) return true;
    const string bottom = x.substr(slash + 1);
    return bottom == "1" || bottom == "2" || bottom == "3" || bottom == "4" || bottom == "6" || bottom == "12";
}

static Ingredient series_with(const string &kind, const string &inside) {  // such as 1/2^k,0
    Ingredient series = INGREDIENTS.back();
    Limits limits(nullptr, 0, 10000000);
    const size_t comma = inside.rfind(',');
    if (comma == string::npos) throw runtime_error("a sum needs a start");
    series.places = most_places_of_series(kind, inside.substr(0, comma), inside.substr(comma + 1), limits);
    return series;
}

// Those that take time, each as often as it is calculated. Newton's method calculates an equation many times, but mostly
// with few places, so that takes about 2.7 times as long as once: 0.55^-1.7.
static vector<Ingredient> ingredients_of(const string &expression) {
    vector<Ingredient> used;
    set<string> constants;
    size_t equation_end = 0;  // where the last solve(...) ends
    double slower = 1;        // a factor for the number of places
    auto add = [&](const string &word, bool called, size_t at) {
        for (Ingredient ingredient : INGREDIENTS) {
            if (ingredient.name != word || !(called || constants.insert(word).second)) continue;
            if (at < equation_end) ingredient.places = (ll)(0.55 * (double)ingredient.places);
            ingredient.places = (ll)(slower * (double)ingredient.places);
            used.push_back(ingredient);
        }
    };
    for (size_t start = 0, end; start < expression.size(); start = end + 1) {
        for (end = start; end < expression.size() && isalnum((unsigned char)expression[end]);) end++;
        string word = expression.substr(start, end - start);
        const bool called = end < expression.size() && expression[end] == '(';
        if (word == "log") {  // of a whole number?
            const size_t after = expression.find_first_not_of("0123456789", end + 1);
            if (after > end + 1 && expression[after] == ')') word = "log(n)";
        }
        if (called && (word == "sum" || word == "product")) {
            const size_t after = end_of_brackets(expression, end + 1);
            used.push_back(series_with(word, expression.substr(end + 1, after - end - 2)));
            end = after - 1;
            continue;
        }
        const string inside = called ? expression.substr(end + 1, end_of_brackets(expression, end + 1) - end - 2) : "";
        if (called && word == "Gamma" && is_twelfth(inside)) {
            add("Gamma(k/12)", false, start);  // the same for all of them
            continue;
        }
        if (called && (word == "zeta" || word == "stieltjes" || word == "L")) {
            if (word != "zeta" || inside.find_first_not_of("0123456789") != string::npos) {
                word = "zeta(s,a,m)";
                // without fractions, each term needs a logarithm and a power, and L(d,s) needs one sum for each k below |d|.
                // Measured: zeta(pi) takes 7 s with 5,000 places.
                if (inside.find_first_not_of("0123456789,/-") != string::npos) slower = 0.5;
                else if (expression[start] == 'L') slower = pow(4 / max(4.0, abs(stod(inside))), 0.6);
            }
            else if (const ll s = max(2LL, stoll(inside)); s == 3) word = "zeta3";
            else if (s % 2 == 0) word = "zeta(2k)";
            else {  // the series has this many times more numbers than for zeta(3), but few places never need it
                const double count = s % 4 == 3 ? (double)(s + 1) / 4 : (double)(s - 1) / 2;
                slower = max(2 / count, 0.14);
            }
        }
        add(word, called, start);
        slower = 1;
        if (word == "solve" && start >= equation_end) equation_end = end_of_brackets(expression, end + 1);
        if (end + 1 < expression.size() && expression[end] == '^') {
            const size_t exponent = expression[end + 1] == '-' ? end + 2 : end + 1;
            if (!isdigit((unsigned char)expression[exponent])) add("power", true, end);
        }
    }
    return used;
}

// The largest number of places for an expression. The time grows about as places^1.7, and that of all parts is added up.
// Several parts together may take 1.5 times as long as one.
static double most_places(const vector<Ingredient> &ingredients) {
    double time = 0, least = 1000000;
    for (const Ingredient &ingredient : ingredients) {
        time += pow((double)ingredient.places, -1.7);
        least = min(least, (double)ingredient.places);
    }
    if (ingredients.size() < 2) return least;
    const double places = pow(time / 1.5, -1 / 1.7), unit = pow(10, floor(log10(places)) - 1);
    return min(least, floor(places / unit) * unit);  // two digits are enough
}

Practical practical(const string &expression) {
    const vector<Ingredient> ingredients = ingredients_of(expression);
    string method;
    set<string> said;
    for (const Ingredient &ingredient : ingredients)
        if (said.insert(ingredient.method).second) method += " " + ingredient.method;
    return {(ll)most_places(ingredients), method};
}

// All digits up to this many places after the point (or before it, if negative), as one whole number in that base. Starts
// again with more places until it is certain. sum(1/10^(3^k),0) needs the most, because it has 118,097 zeros in a row.
static BigInt certain_digits(const Constant &constant, ll places, Limits &limits) {
    const ll decimal_places = (ll)ceil((double)max(places, 0LL) * log10(constant.base));
    for (ll spare = 20; spare < 400000; spare *= 4) {
        const Real x = evaluate(constant.expression, Precision::at_least(decimal_places + spare, limits));
        if (optional<BigInt> digits = digits_up_to(x, constant.base, places)) return *digits;
    }
    throw EvalError(Failure::Internal, "this digit can't be told apart from the next one");
}

static ll places_for(const Constant &constant, ll n) { return n + 1 - 2 * constant.offset; }

static ll digit_of(const Constant &constant, ll n, Limits &limits) {
    return certain_digits(constant, places_for(constant, n), limits).mod_small(constant.base);
}

static vector<Num> digits_until(const Constant &constant, ll n, Limits &limits) {
    // convert to a large power of the base first, and then take those blocks apart
    ll block = constant.base, length = 1;
    for (; block * constant.base <= BigInt::BASE; length++) block *= constant.base;
    vector<Num> digits(n - constant.offset + 1);  // some of the first ones can be 0
    size_t left = digits.size();
    for (ll part : to_base(certain_digits(constant, places_for(constant, n), limits), block, limits))
        for (ll i = 0; i < length && left > 0; i++, part /= constant.base) digits[--left] = part % constant.base;
    return digits;
}

static NativeSequence digits_of(const Constant &constant) {
    const Practical known = practical(constant.expression);
    string method = "Computes " + constant.expression + " with a bound for the error, and with more places until the digit is "
                    "certain.";
    if (constant.base != 10) method += " Then converts it to base " + std::to_string(constant.base) + ".";
    return {.id = constant.id, .offset = constant.offset,
            .largest = (ll)((double)known.places / log10(constant.base)),
            .compute = [constant](const Num &n, Limits &limits) { return Num(digit_of(constant, n.small(), limits)); },
            .method = method + known.method,
            .list = [constant](ll n, Limits &limits) { return digits_until(constant, n, limits); },
            .slow_alone = true};
}

// A line of web/data/tables: the base, if it isn't 10, is in the column "coefficients", and the expression in "formula"
NativeSequence read_constant(const TableRow &row) {
    const string &base = row.coefficients;
    if (!row.status.empty() || !row.first_terms.empty()) throw runtime_error("a constant has no status and no first terms");
    if (base.size() > 4 || base.find_first_not_of("0123456789") != string::npos) throw runtime_error("the base isn't a number");
    const int number = base.empty() ? 10 : stoi(base);
    if (number < 2 || number > 1000) throw runtime_error("the base has to be from 2 to 1000");
    if (row.formula.empty()) throw runtime_error("it has no expression");
    return digits_of({0, row.offset, number, row.formula});
}

// The digits of x and y in turns. Both have to start at n = 1.
static NativeSequence mixed_digits(int id, const Constant &x, const Constant &y, const string &method) {
    auto digit = [x, y](const Num &n, Limits &limits) {
        return Num(digit_of(n.is_odd() ? x : y, (n.small() + 1) / 2, limits));
    };
    auto list = [x, y](ll n, Limits &limits) {
        const vector<Num> odd = digits_until(x, (n + 1) / 2, limits), even = digits_until(y, (n + 1) / 2, limits);
        vector<Num> digits;
        for (ll i = 0; i < n; i++) digits.push_back((i % 2 ? even : odd)[i / 2]);
        return digits;
    };
    return {.id = id, .offset = 1, .largest = 1000000, .compute = digit, .method = method, .list = list};
}

// The digits of 1, 2, 3, ... in some base, one number after the other, from n = 1 on
static NativeSequence counting_digits(int id, ll base) {
    auto digit = [base](const Num &n, Limits &) {
        i128 before = n.small() - 1, first = 1;  // the first number with this length
        for (ll length = 1;; length++, first *= base) {
            const i128 digits = first * (base - 1) * length;
            if (before >= digits) {
                before -= digits;
                continue;
            }
            i128 number = first + before / length;
            for (ll from_right = length - 1 - (ll)(before % length); from_right > 0; from_right--) number /= base;
            return Num((ll)(number % base));
        }
    };
    return {.id = id, .offset = 1, .largest = ANY_64_BIT, .compute = digit,
            .method = "Finds the number that the digit belongs to, from how many numbers there are of each length."};
}

vector<NativeSequence> constant_digits() {
    // A-number, offset, base, expression. The definitions are the names in the OEIS: https://oeis.org/A002161 and so on.
    const vector<Constant> constants{
        {796, 1, 10, "pi"}, {1113, 1, 10, "e"}, {1620, 0, 10, "gamma"}, {1622, 1, 10, "phi"}, {2117, 1, 10, "zeta3"},
        {2161, 1, 10, "sqrt(pi)"}, {2162, 0, 10, "log(2)"}, {2163, 1, 10, "sqrt(5)"}, {2193, 1, 10, "sqrt(2)"},
        {2194, 1, 10, "sqrt(3)"}, {2210, 1, 10, "khinchin"}, {2285, 0, 10, "1/log(10)"}, {2388, 1, 10, "pi^2"},
        {2389, 0, 10, "-log(gamma)"}, {2390, 0, 10, "log(phi)"}, {2391, 1, 10, "log(3)"}, {2392, 1, 10, "log(10)"},
        {2580, 1, 10, "cbrt(2)"}, {2581, 1, 10, "cbrt(3)"}, {3077, 0, 10, "22/7-pi"}, {3881, 0, 10, "pi/4"},
        {3957, 0, 10, "dottie"}, {4539, 1, 2, "sqrt(2)"}, {4540, 1, 3, "sqrt(2)"}, {4541, 1, 4, "sqrt(2)"},
        {4542, 1, 5, "sqrt(2)"}, {4543, 1, 6, "sqrt(2)"}, {4544, 1, 7, "sqrt(2)"}, {4545, 1, 8, "sqrt(2)"},
        {4546, 1, 9, "sqrt(2)"}, {4547, 1, 2, "sqrt(3)"}, {4548, 1, 3, "sqrt(3)"}, {4549, 1, 4, "sqrt(3)"},
        {4550, 1, 5, "sqrt(3)"}, {4551, 1, 6, "sqrt(3)"}, {4552, 1, 7, "sqrt(3)"}, {4553, 1, 8, "sqrt(3)"},
        {4554, 1, 9, "sqrt(3)"}, {4555, 2, 2, "sqrt(5)"}, {4556, 1, 3, "sqrt(5)"}, {4557, 1, 4, "sqrt(5)"},
        {4558, 1, 5, "sqrt(5)"}, {4559, 1, 6, "sqrt(5)"}, {4560, 1, 7, "sqrt(5)"}, {4561, 1, 8, "sqrt(5)"},
        {4562, 1, 9, "sqrt(5)"}, {4563, 1, 4, "sqrt(6)"}, {4564, 1, 5, "sqrt(6)"}, {4565, 1, 6, "sqrt(6)"},
        {4566, 1, 7, "sqrt(6)"}, {4567, 1, 8, "sqrt(6)"}, {4568, 1, 9, "sqrt(6)"}, {4569, 2, 2, "sqrt(7)"},
        {4570, 1, 3, "sqrt(7)"}, {4571, 1, 4, "sqrt(7)"}, {4572, 1, 5, "sqrt(7)"}, {4573, 1, 6, "sqrt(7)"},
        {4574, 1, 7, "sqrt(7)"}, {4575, 1, 8, "sqrt(7)"}, {4576, 1, 9, "sqrt(7)"}, {4578, 1, 3, "sqrt(8)"},
        {4579, 1, 4, "sqrt(8)"}, {4580, 1, 5, "sqrt(8)"}, {4581, 1, 6, "sqrt(8)"}, {4582, 1, 7, "sqrt(8)"},
        {4583, 1, 8, "sqrt(8)"}, {4584, 1, 9, "sqrt(8)"}, {4585, 2, 2, "sqrt(10)"}, {4586, 2, 3, "sqrt(10)"},
        {4587, 1, 4, "sqrt(10)"}, {4588, 1, 5, "sqrt(10)"}, {4589, 1, 6, "sqrt(10)"}, {4590, 1, 7, "sqrt(10)"},
        {4591, 1, 8, "sqrt(10)"}, {4592, 1, 9, "sqrt(10)"}, {4593, 2, 2, "e"}, {4594, 1, 3, "e"}, {4595, 1, 4, "e"},
        {4596, 1, 5, "e"}, {4597, 1, 6, "e"}, {4598, 1, 7, "e"}, {4599, 1, 8, "e"}, {4600, 1, 9, "e"},
        {4601, 2, 2, "pi"}, {4602, 2, 3, "pi"}, {4603, 1, 4, "pi"}, {4604, 1, 5, "pi"}, {4605, 1, 6, "pi"},
        {4606, 1, 7, "pi"}, {4608, 1, 9, "pi"}, {4609, 2, 2, "sqrt(6)"}, {4610, 1, 3, "sqrt(6)"},
        {6752, 0, 10, "catalan"}, {13661, 1, 10, "pi^2/6"}, {74962, 1, 10, "glaisher"},
    };
    vector<NativeSequence> all;
    for (const Constant &constant : constants) all.push_back(digits_of(constant));
    // https://oeis.org/A001355
    all.push_back(mixed_digits(1355, {0, 1, 10, "pi"}, {0, 1, 10, "e"},
                               "The digits of pi, from the Chudnovsky series, and of e, from the sum of 1 / k!, in turns."));
    // https://oeis.org/A003137
    all.push_back(counting_digits(3137, 3));
    return all;
}
