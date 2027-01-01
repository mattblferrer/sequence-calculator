#include "num/limits.hpp"

#include <sstream>
#include <utility>

Limits::Limits(Clock clock, double max_ms, long long max_digits)
    : clock(std::move(clock)), start(0), max_ms(max_ms), max_digits(max_digits) {
    if (this->clock) start = this->clock();
}

void Limits::check_time() {
    spent += TICKS_PER_CHECK - budget;
    budget = TICKS_PER_CHECK;
    if (spent > most_work) throw OutOfWork();
    if (elapsed_ms() <= max_ms) return;
    std::ostringstream text;
    text << "stopped at the time limit of " << max_ms / 1000 << " s";
    throw EvalError(Failure::Time, text.str(), true);
}

void Limits::check_digits(double digits) const {
    if (digits <= (double)max_digits) return;
    throw EvalError(Failure::TooLarge, "a number passed the limit of " + std::to_string(max_digits) + " digits", true);
}
