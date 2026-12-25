// Sequences with a(n) = c1 a(n-1) + c2 a(n-2) + ... + ck a(n-k), where the coefficients never change. The table of them
// is in web/data/recurrences, made by scripts/recurrences.py, because it is too large to be part of the program.

#include <sstream>

#include "native/native.hpp"
#include "num/a_number.hpp"

using Polynomial = vector<Num>;  // the coefficient of x^i is at i; always k of them here

static Num multiply(const Num &a, const Num &b, Limits &limits) {
    limits.tick(a.limbs() + b.limbs());
    return a * b;
}

// Replaces x^k by c1 x^(k-1) + ... + ck until only k coefficients are left.
static void reduce(Polynomial &p, const vector<Num> &c, Limits &limits) {
    size_t k = c.size();
    for (size_t i = p.size(); i-- > k;) {
        if (p[i].is_zero()) continue;
        for (size_t j = 1; j <= k; j++)
            if (!c[j - 1].is_zero()) p[i - j] = p[i - j] + multiply(c[j - 1], p[i], limits);
    }
    p.resize(k);
}

static Polynomial squared(const Polynomial &p, Limits &limits) {
    Polynomial result(2 * p.size() - 1);
    for (size_t i = 0; i < p.size(); i++) {
        if (p[i].is_zero()) continue;
        result[2 * i] = result[2 * i] + multiply(p[i], p[i], limits);
        for (size_t j = i + 1; j < p.size(); j++)
            if (!p[j].is_zero()) result[i + j] = result[i + j] + multiply(p[i], p[j], limits) * 2;
    }
    return result;
}

// x^m modulo x^k - c1 x^(k-1) - ... - ck. If it is p0 + p1 x + ..., then a(m + i) = p0 a(i) + p1 a(i+1) + ... for
// every i: that is how a term far away follows from the first ones (Fiduccia, 1985).
static Polynomial power_of_x(Num m, const vector<Num> &c, Limits &limits) {
    vector<bool> bits;
    for (; !m.is_zero(); m = m / 2) bits.push_back(m.is_odd());
    Polynomial p(c.size());
    p[0] = 1;
    while (!bits.empty()) {
        p = squared(p, limits);
        if (bits.back()) p.insert(p.begin(), Num(0));  // times x
        bits.pop_back();
        reduce(p, c, limits);
        // These grow like the terms, up to half the size of the result. If one is too large, the result would be too.
        ll limbs = 0;
        for (const Num &x : p) limbs = max(limbs, x.limbs());
        limits.check_digits(9.0 * (double)(limbs - 1));
    }
    return p;
}

Num linear_recurrence_term(const vector<Num> &coefficients, const vector<Num> &first, const Num &index, Limits &limits) {
    if (index < Num((ll)first.size())) return first[index.small()];
    size_t k = coefficients.size(), before = first.size() - k;  // the terms before that don't fit the recurrence
    Num n = index - Num((ll)before);

    vector<Num> a(first.begin() + before, first.end());
    size_t enough = 4 * k + 64;  // up to here, one term after the other is fast
    if (n > Num((ll)enough)) enough = 2 * k;
    while (a.size() <= enough && Num((ll)a.size()) <= n) {
        Num next = 0;
        for (size_t j = 1; j <= k; j++) next = next + multiply(coefficients[j - 1], a[a.size() - j], limits);
        a.push_back(next);
    }
    Num result = 0;
    if (n < Num((ll)a.size())) result = a[n.small()];
    else {
        // Only go to x^(n/2), and use it twice: that saves the last and largest squaring.
        Polynomial p = power_of_x(n / 2, coefficients, limits);
        size_t odd = n.is_odd();
        for (size_t i = 0; i < k; i++) {
            if (p[i].is_zero()) continue;
            Num later = 0;  // a(n/2 + i + odd)
            for (size_t j = 0; j < k; j++) later = later + multiply(p[j], a[i + j + odd], limits);
            result = result + multiply(p[i], later, limits);
        }
    }
    limits.check_digits((double)result.digits());
    return result;
}

static vector<Num> read_list(const string &text) {
    vector<Num> numbers;
    istringstream items(text);
    for (string item; getline(items, item, ',');) numbers.push_back(Num(item));
    return numbers;
}

static string describe(const vector<Num> &coefficients) {
    if (coefficients.size() > 12) return "A linear recurrence of order " + std::to_string(coefficients.size());
    string text = "a(n) =";
    for (size_t j = 1; j <= coefficients.size(); j++) {
        const Num &c = coefficients[j - 1];
        if (c.is_zero()) continue;
        bool is_first = text.back() == '=';
        text += c.sign() < 0 ? (is_first ? " -" : " - ") : (is_first ? " " : " + ");
        if (c.abs() != Num(1)) text += c.abs().to_string() + " ";
        text += "a(n-" + std::to_string(j) + ")";
    }
    return text.back() == '=' ? "a(n) = 0" : text;
}

// A000073 0 proven 1,1,1 0,0,1     <- A-number, offset, proven or unproven, coefficients, first terms
NativeSequence read_linear_recurrence(const string &line) {
    istringstream words(line);
    string id, basis, coefficient_list, term_list, rest;
    NativeSequence sequence;
    words >> id >> sequence.offset >> basis >> coefficient_list >> term_list;
    vector<Num> coefficients = read_list(coefficient_list), first = read_list(term_list);
    if (!words || words >> rest || id.size() != 7 || coefficients.empty() || first.size() < coefficients.size() ||
        (basis != "proven" && basis != "unproven"))
        throw runtime_error("bad line in a file of recurrences: " + line.substr(0, 80));
    sequence.id = stoi(id.substr(1));
    sequence.from_oeis = true;
    sequence.proven = basis == "proven";
    sequence.given = (ll)first.size();
    sequence.method = describe(coefficients) + ". Repeated squaring of x modulo its characteristic polynomial gets to n "
                                               "without computing every term before it.";
    sequence.compute = [=, offset = sequence.offset](const Num &n, Limits &limits) {
        return linear_recurrence_term(coefficients, first, n - Num(offset), limits);
    };
    return sequence;
}
