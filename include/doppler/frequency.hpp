#pragma once

#include "doppler/types.hpp"

namespace doppler {

inline constexpr double kM2 = 880.0 / 749.0;

inline constexpr double kM2R = 880.0 / 749.0;

double referenceFrequencyFieldHz(const Observation& observation);
double receiverReferenceFrequencyHz(const Observation& observation);
double observedDopplerHz(const Observation& observation);

double calculateModelDopplerHz(
    double referenceFrequencyHz,
    double countTimeSec,
    double transmittedIntegralCycles);

} // namespace doppler
