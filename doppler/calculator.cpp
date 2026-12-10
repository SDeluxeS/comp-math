#include "doppler/calculator.hpp"

#include "doppler/frequency.hpp"
#include "doppler/ramp_integrator.hpp"

#include <cmath>
#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <string>

namespace doppler {

namespace {

double rampFrequencyAt(const std::vector<Ramp>& ramps,
                       int dsnId,
                       const lt::JulianDate& timeTai,
                       bool leftLimit) {
    constexpr double toleranceSec = 1.0e-8;
    const Ramp* selectedRamp = nullptr;
    double bestEndpointDistance = std::numeric_limits<double>::infinity();

    for (const Ramp& ramp : ramps) {
        if (ramp.dsnId != dsnId) {
            continue;
        }
        const double sinceStart = timeTai.secondsSince(ramp.startTai);
        const double untilEnd = ramp.endTai.secondsSince(timeTai);
        if (sinceStart >= -toleranceSec && untilEnd >= -toleranceSec) {
            const double endpointDistance = leftLimit
                ? std::max(0.0, untilEnd)
                : std::max(0.0, sinceStart);
            if (endpointDistance < bestEndpointDistance) {
                selectedRamp = &ramp;
                bestEndpointDistance = endpointDistance;
            }
        }
    }

    if (selectedRamp == nullptr) {
        throw std::runtime_error(
            "Ramp-таблица не определяет частоту на границе передачи");
    }

    const double elapsed = std::max(
        0.0, timeTai.secondsSince(selectedRamp->startTai));
    return selectedRamp->startFrequencyHz +
           selectedRamp->rateHzPerSec * elapsed;
}

} // namespace

ObservationLinearization calculateObservation(
    const Observation& observation,
    const CalculationContext& context) {
    const double halfCountTime = observation.countTimeSec / 2.0;
    const lt::JulianDate t3StartTai =
        observation.timeTagTai.addSeconds(-halfCountTime);
    const lt::JulianDate t3EndTai =
        observation.timeTagTai.addSeconds(halfCountTime);

    const lt::RoundTripTaiPartials start =
        context.lightTime.solveRoundTripTaiWithPartials(
            t3StartTai,
            observation.transmitterDsn,
            observation.receiverDsn);
    const lt::RoundTripTaiPartials end =
        context.lightTime.solveRoundTripTaiWithPartials(
            t3EndTai,
            observation.transmitterDsn,
            observation.receiverDsn);

    const lt::JulianDate& t1StartTai = start.solution.transmitTai;
    const lt::JulianDate& t1EndTai = end.solution.transmitTai;
    const double rhoStartSec = start.solution.roundTripLightTimeSec();
    const double rhoEndSec = end.solution.roundTripLightTimeSec();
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

    const double frequencyAtStart = rampFrequencyAt(
        stationRamps->second, observation.transmitterDsn, t1StartTai, false);
    const double frequencyAtEnd = rampFrequencyAt(
        stationRamps->second, observation.transmitterDsn, t1EndTai, true);

    // Из (13-59): dI/dbeta = f_T(t1e)*dt1e/dbeta - f_T(t1s)*dt1s/dbeta.
    std::array<double, 6> residualPartials{};
    for (std::size_t parameter = 0; parameter < residualPartials.size(); ++parameter) {
        const double integralPartial =
            frequencyAtEnd * end.transmitTaiSecPerBeta[parameter] -
            frequencyAtStart * start.transmitTaiSecPerBeta[parameter];
        residualPartials[parameter] =
            (kM2 / observation.countTimeSec) * integralPartial;
        if (!std::isfinite(residualPartials[parameter])) {
            throw std::runtime_error(
                "Неконечная производная доплеровской невязки в строке obs " +
                std::to_string(observation.lineNumber));
        }
    }

    ObservationResult result{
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
    return {result, residualPartials};
}

} // namespace doppler
