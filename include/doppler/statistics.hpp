#pragma once

#include "doppler/types.hpp"

#include <cstddef>
#include <iosfwd>
#include <utility>
#include <vector>

namespace doppler {

class DopplerStatistics {
public:
    void add(const ObservationResult& result);
    void print(std::ostream& output) const;

private:
    double sumResidual_{};
    double sumAbsoluteResidual_{};
    double maxAbsoluteResidual_{};
    std::size_t processed_{};

    std::vector<std::pair<double, std::size_t>> residuals_;
};

} // namespace doppler