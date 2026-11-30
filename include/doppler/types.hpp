#pragma once

#include "light-time/JulianDate.hpp"

#include <cstddef>
#include <map>
#include <vector>

namespace doppler {

struct Observation {
    lt::JulianDate timeTagTai;
    int dataTypeId{};
    double countTimeSec{};
    double refFreqHigh{};
    double refFreqLow{};
    int receiverDsn{};
    int transmitterDsn{};
    double observedInteger{};
    double observedFraction{};
    std::size_t lineNumber{};
};

struct Ramp {
    lt::JulianDate startTai;
    lt::JulianDate endTai;
    int dsnId{};
    double rateHzPerSec{};
    double startFrequencyHz{};
};

using RampTable = std::map<int, std::vector<Ramp>>;

struct IntegrationResult {
    double integralCycles{};
    std::size_t rampsUsed{};
};

struct ObservationResult {
    Observation observation;
    lt::JulianDate t3StartTai;
    lt::JulianDate t3EndTai;
    lt::JulianDate t1StartTai;
    lt::JulianDate t1EndTai;
    double transmissionWidthSec{};
    double rhoStartSec{};
    double rhoEndSec{};
    IntegrationResult integration;
    double modelHz{};
    double observedHz{};
};

} // namespace doppler
