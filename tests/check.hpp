#pragma once

// A very small test helper: CHECK prints what failed, and main ends with "return test_result();".

#include <iostream>
#include <string>

inline int failures = 0, checks_done = 0;

#define CHECK(condition) report((condition), #condition, __FILE__, __LINE__)
#define CHECK_EQUAL(actual, expected) report_equal((actual), (expected), #actual, __FILE__, __LINE__)

inline void report(bool passed, const std::string &what, const char *file, int line) {
    checks_done++;
    if (passed) return;
    failures++;
    std::cerr << file << ":" << line << ": failed: " << what << "\n";
}

template <class A, class B>
void report_equal(const A &actual, const B &expected, const std::string &what, const char *file, int line) {
    report(actual == expected, what, file, line);
    if (!(actual == expected)) std::cerr << "    got      " << actual << "\n    expected " << expected << "\n";
}

inline int test_result() {
    std::cout << checks_done << " checks, " << failures << " failures\n";
    return failures ? 1 : 0;
}
