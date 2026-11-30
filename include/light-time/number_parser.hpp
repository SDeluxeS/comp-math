#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

namespace lt {


inline bool parseFiniteNumber(std::string token, double& value) {
    std::replace(token.begin(), token.end(), 'D', 'E');
    std::replace(token.begin(), token.end(), 'd', 'E');

    char* end = nullptr;
    const double parsed = std::strtod(token.c_str(), &end);

    if (end == token.c_str() || *end != '\0' || !std::isfinite(parsed)) {
        return false;
    }

    value = parsed;
    return true;
}

} // namespace lt
