#include "doppler/ramp_integrator.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace doppler {
namespace {

constexpr double kTimeToleranceSeconds = 1.0e-9;

} // namespace

IntegrationResult integrateRampTable(
    const std::vector<Ramp>& ramps,
    int dsnId,
    const lt::JulianDate& startTai,
    const lt::JulianDate& endTai,
    double precisionWidthSec) {

    if (precisionWidthSec <= 0.0 || !std::isfinite(precisionWidthSec)) {
        throw std::runtime_error("Некорректная длительность интервала передачи");
    }

    lt::JulianDate current = startTai;
    double remainingSec = precisionWidthSec;
    double integralCycles = 0.0;
    std::size_t rampsUsed = 0;

    while (remainingSec > 0.0) {
        const Ramp* activeRamp = nullptr;
        double activeRampEndSec = 0.0;

        for (const Ramp& ramp : ramps) {
            if (ramp.dsnId != dsnId) {
                continue;
            }

            const double fromRampStart = current.secondsSince(ramp.startTai);
            const double untilRampEnd = ramp.endTai.secondsSince(current);

            if (fromRampStart >= -kTimeToleranceSeconds && untilRampEnd > 0.0) {
                activeRamp = &ramp;
                activeRampEndSec = std::max(0.0, untilRampEnd);
                break;
            }
        }

        if (activeRamp == nullptr) {
            throw std::runtime_error(
                "Ramp-таблица DSN " + std::to_string(dsnId) +
                " не покрывает интервал передачи");
        }

        const double widthSec = std::min(remainingSec, activeRampEndSec);
        if (widthSec <= 0.0) {
            throw std::runtime_error(
                "Не удалось определить ширину ramp-интервала");
        }

        // Частота на начале отсечённого участка рампы, уравнение (13-60).
        const double elapsedFromRampStart =
            std::max(0.0, current.secondsSince(activeRamp->startTai));
        const double frequencyAtStart =
            activeRamp->startFrequencyHz +
            activeRamp->rateHzPerSec * elapsedFromRampStart;

        // Средняя частота на линейном участке, уравнения (13-64), (13-65).
        const double averageFrequency =
            frequencyAtStart + 0.5 * activeRamp->rateHzPerSec * widthSec;
        integralCycles += averageFrequency * widthSec;

        current = current.addSeconds(widthSec);
        remainingSec -= widthSec;
        ++rampsUsed;

        if (rampsUsed > ramps.size() + 1) {
            throw std::runtime_error(
                "Обнаружено зацикливание при проходе по ramp-таблице");
        }
    }

    const double endDifference = std::abs(endTai.secondsSince(current));
    if (endDifference > 1.0e-7) {
        throw std::runtime_error(
            "Ширина интервала по (13-51) не совпала с границами передачи");
    }

    return {integralCycles, rampsUsed};
}

} // namespace doppler
