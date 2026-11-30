#include "doppler/frequency.hpp"

namespace doppler {

double referenceFrequencyFieldHz(const Observation& observation) {
    return (
        observation.refFreqHigh * 16777216.0 +
        observation.refFreqLow
    ) / 1000.0;
}

double receiverReferenceFrequencyHz(const Observation& observation) {
    // Уравнение (13-9): f_REF(t3) = M2R * частота из REF_FREQ.
    return kM2R * referenceFrequencyFieldHz(observation);
}

double observedDopplerHz(const Observation& observation) {
    return observation.observedInteger +
           observation.observedFraction * 1.0e-9;
}

double calculateModelDopplerHz(
    double referenceFrequencyHz,
    double countTimeSec,
    double transmittedIntegralCycles) {
    // Уравнение (13-54).
    return referenceFrequencyHz -
           kM2 / countTimeSec * transmittedIntegralCycles;
}

} // namespace doppler
