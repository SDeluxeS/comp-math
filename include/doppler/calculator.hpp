#pragma once

#include "doppler/types.hpp"
#include "light-time/model_context.hpp"

namespace doppler {

struct CalculationContext {
    const RampTable& rampsByStation;
    const lt::LightTimeContext& lightTime;
};

ObservationResult calculateObservation(
    const Observation& observation,
    const CalculationContext& context);

} // namespace doppler
