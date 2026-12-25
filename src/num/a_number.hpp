#pragma once

#include <algorithm>
#include <string>

inline std::string a_number(int id) {  // 45 -> "A000045"
    std::string digits = std::to_string(id);
    return "A" + std::string(6 - std::min<size_t>(digits.size(), 6), '0') + digits;
}
