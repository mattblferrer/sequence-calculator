#pragma once

// What can go wrong in a calculation, and the limits that stop one that is too long or too large.

#include <algorithm>
#include <climits>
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

// thrown by a part that got only some work, see WorkLimit
struct OutOfWork : EvalError {
    OutOfWork(): EvalError(Failure::Time, "stopped because a part of the calculation took too much work") {}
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
    // For work that was in vain and doesn't count, because other computers don't need it
    void take_back(long long work) { spent -= work; }
    double elapsed_ms() const { return clock ? clock() - start : 0; }
    long long work_of_proofs = 0;  // how much of it was for proofs that large numbers are prime

private:
    friend class WorkLimit;
    static constexpr long long TICKS_PER_CHECK = 5000;
    Clock clock;
    double start, max_ms;
    long long max_digits, budget = TICKS_PER_CHECK, spent = 0;
    long long most_work = LLONG_MAX;
};

// For as long as it exists, a calculation with these limits throws OutOfWork once it took this much more work. That is
// for a method that may not be worth it. Inside another one, it doesn't allow more than that one.
class WorkLimit {
public:
    WorkLimit(Limits &limits, long long work): limits(limits), before(limits.most_work) {
        limits.most_work = std::min(before, limits.work() + work);
    }
    ~WorkLimit() { limits.most_work = before; }
    WorkLimit(const WorkLimit &) = delete;
    WorkLimit &operator=(const WorkLimit &) = delete;

private:
    Limits &limits;
    const long long before;
};
