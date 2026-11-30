#pragma once

#include "doppler/types.hpp"

#include <vector>

namespace doppler {

IntegrationResult integrateRampTable(
    const std::vector<Ramp>& ramps,
    int dsnId,
    const lt::JulianDate& startTai,
    const lt::JulianDate& endTai,
    double precisionWidthSec);

} // namespace doppler
