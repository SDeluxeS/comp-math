#pragma once

#include "doppler/types.hpp"
#include <array>
#include "light-time/model_context.hpp"

namespace doppler {

struct CalculationContext {
    const RampTable& rampsByStation;
    const lt::LightTimeContext& lightTime;
};

struct ObservationLinearization {
    ObservationResult result;
    // d(OBS - MODEL)/d beta, beta=(x0,y0,z0,vx0,vy0,vz0).
    std::array<double, 6> residualPartialsHz{};
};

ObservationLinearization calculateObservation(
    const Observation& observation,
    const CalculationContext& context);

} // namespace doppler
