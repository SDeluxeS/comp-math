#include "doppler/calculator.hpp"

#include "doppler/frequency.hpp"
#include "doppler/ramp_integrator.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace doppler {

ObservationResult calculateObservation(
    const Observation& observation,
    const CalculationContext& context) {
    const double halfCountTime = observation.countTimeSec / 2.0;

    // Момент наблюдения является серединой интервала приёма.
    const lt::JulianDate t3StartTai =
        observation.timeTagTai.addSeconds(-halfCountTime);
    const lt::JulianDate t3EndTai =
        observation.timeTagTai.addSeconds(halfCountTime);

    // Границы интервала передачи определяются по двум Light-Time решениям.
    const lt::RoundTripTaiResult startSolution =
        context.lightTime.solveRoundTripTai(
            t3StartTai,
            observation.transmitterDsn,
            observation.receiverDsn);
    const lt::RoundTripTaiResult endSolution =
        context.lightTime.solveRoundTripTai(
            t3EndTai,
            observation.transmitterDsn,
            observation.receiverDsn);

    const lt::JulianDate& t1StartTai = startSolution.transmitTai;
    const lt::JulianDate& t1EndTai = endSolution.transmitTai;
    const double rhoStartSec = startSolution.roundTripLightTimeSec();
    const double rhoEndSec = endSolution.roundTripLightTimeSec();

    // Уравнение (13-51)
    const double transmissionWidthSec =
        observation.countTimeSec - (rhoEndSec - rhoStartSec);
    const double endpointWidthSec = t1EndTai.secondsSince(t1StartTai);

    if (transmissionWidthSec <= 0.0 ||
        std::abs(transmissionWidthSec - endpointWidthSec) > 5.0e-4) {
        throw std::runtime_error(
            "Некорректная ширина интервала передачи в строке obs " +
            std::to_string(observation.lineNumber));
    }

    const auto stationRamps = context.rampsByStation.find(
        observation.transmitterDsn);
    if (stationRamps == context.rampsByStation.end()) {
        throw std::runtime_error(
            "Для передающей станции DSN " +
            std::to_string(observation.transmitterDsn) +
            " нет ramp-таблицы");
    }

    const IntegrationResult integration = integrateRampTable(
        stationRamps->second,
        observation.transmitterDsn,
        t1StartTai,
        t1EndTai,
        transmissionWidthSec);

    const double referenceFrequencyHz =
        receiverReferenceFrequencyHz(observation);
    const double observedHz = observedDopplerHz(observation);
    const double modelHz = calculateModelDopplerHz(
        referenceFrequencyHz,
        observation.countTimeSec,
        integration.integralCycles);

    return {
        observation,
        t3StartTai,
        t3EndTai,
        t1StartTai,
        t1EndTai,
        transmissionWidthSec,
        rhoStartSec,
        rhoEndSec,
        integration,
        modelHz,
        observedHz
    };
}

} // namespace doppler
