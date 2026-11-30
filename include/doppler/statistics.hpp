#pragma once

#include "doppler/types.hpp"

#include <cstddef>
#include <iosfwd>

namespace doppler {

class DopplerStatistics {
public:
    void add(const ObservationResult& result);
    void print(std::ostream& output) const;

private:
    double sumAbsoluteResidual_{};
    double maxAbsoluteResidual_{};
    std::size_t processed_{};

    double sumWithoutAnomaly_{};
    double maxWithoutAnomaly_{};
    std::size_t processedWithoutAnomaly_{};

    bool anomalyProcessed_{};
    double anomalyObservedHz_{};
    double anomalyModelHz_{};
    double anomalyAbsoluteResidualHz_{};
};

} // namespace doppler
