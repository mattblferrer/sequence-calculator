#pragma once

// What can go wrong in a calculation, and the limits that stop one that is too long or too large.

#include <functional>
#include <stdexcept>
#include <string>

enum class Failure { BelowOffset, NotAvailable, Time, TooLarge, Internal };

// thrown anywhere inside a calculation; the engine turns it into a result
struct EvalError : std::runtime_error {
    Failure kind;
    bool raising_helps;  // would the calculation go further with a higher limit?
    EvalError(Failure kind, const std::string &detail, bool raising_helps = false)
        : std::runtime_error(detail), kind(kind), raising_helps(raising_helps) {}
};

// The code here never reads a clock itself: the caller passes one in, so it works in a terminal and in a browser.
class Limits {
public:
    using Clock = std::function<double()>;  // milliseconds from any starting point

    Limits(): Limits(nullptr, 0, 1000000) {}  // no time limit
    Limits(Clock clock, double max_ms, long long max_digits);

    // Call this for every step, with a rough cost (1 = one small operation). It looks at the clock now and then.
    void tick(long long cost = 1) {
        budget -= cost;
        if (budget < 0) check_time();
    }
    void check_time();                       // throws EvalError(Time)
    void check_digits(double digits) const;  // throws EvalError(TooLarge); a double, so estimates can be huge
    // The costs so far. Unlike the time, this is the same on every computer.
    long long work() const { return spent + TICKS_PER_CHECK - budget; }
    double elapsed_ms() const { return clock ? clock() - start : 0; }
    long long work_of_proofs = 0;  // how much of it was for proofs that large numbers are prime

private:
    static constexpr long long TICKS_PER_CHECK = 5000;
    Clock clock;
    double start, max_ms;
    long long max_digits, budget = TICKS_PER_CHECK, spent = 0;
};
