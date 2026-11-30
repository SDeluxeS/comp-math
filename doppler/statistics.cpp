#include "doppler/statistics.hpp"
#include "doppler/frequency.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace doppler {
namespace {

constexpr std::size_t kKnownAnomalousObservationLine = 84;

} // namespace

void DopplerStatistics::add(const ObservationResult& result) {
    const double Residual =
        result.observedHz - result.modelHz;
    const double absoluteResidual =
        std::abs(Residual);

    sumResidual_ += Residual;
    maxAbsoluteResidual_ = std::max(maxAbsoluteResidual_, absoluteResidual);
    ++processed_;

    if (result.observation.lineNumber == kKnownAnomalousObservationLine) {
        anomalyProcessed_ = true;
        anomalyObservedHz_ = result.observedHz;
        anomalyModelHz_ = result.modelHz;
        anomalyAbsoluteResidualHz_ = absoluteResidual;
        return;
    }

    sumWithoutAnomaly_ += Residual;
    maxWithoutAnomaly_ = std::max(maxWithoutAnomaly_, absoluteResidual);
    ++processedWithoutAnomaly_;
}

void DopplerStatistics::print(std::ostream& output) const {

    if (processed_ == 0) {
        return;
    }

    output << "\nСтатистика по всем обработанным наблюдениям:\n";
    output << "Количество: " << processed_ << '\n';
    output << "Среднее OBS - MODEL: " << std::setprecision(12)
           << sumResidual_ / processed_ << " Hz\n";
    output << "Максимальное |OBS - MODEL|: "
           << maxAbsoluteResidual_ << " Hz\n";

    output << "\nСтатистика без аномальной строки obs_4.txt №"
           << kKnownAnomalousObservationLine << ":\n";
    if (processedWithoutAnomaly_ > 0) {
        output << "Количество: " << processedWithoutAnomaly_ << '\n';
        output << "Среднее OBS - MODEL: "
               << sumWithoutAnomaly_ / processedWithoutAnomaly_ << " Hz\n";
        output << "Максимальное |OBS - MODEL|: "
               << maxWithoutAnomaly_ << " Hz\n";
    } else {
        output << "Нет наблюдений для расчёта статистики.\n";
    }

    if (anomalyProcessed_) {
        output << "\nВыделенная строка №"
               << kKnownAnomalousObservationLine
               << " OBS: " << anomalyObservedHz_ << " Hz\n"
               << "MODEL: " << anomalyModelHz_ << " Hz\n"
               << "|OBS - MODEL|: " << anomalyAbsoluteResidualHz_ << " Hz\n";
    }
}

} // namespace doppler
