#include "doppler/statistics.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace doppler {

namespace {

void printMetricsBlock(
    std::ostream& output,
    const std::string& title,
    const std::vector<double>& signedResiduals) {
    if (signedResiduals.empty()) {
        return;
    }

    double sumResidual = 0.0;
    double sumAbsoluteResidual = 0.0;
    double maxAbsoluteResidual = 0.0;
    std::size_t withinOneHz = 0;
    std::size_t withinTwoHz = 0;

    for (double residual : signedResiduals) {
        const double absVal = std::abs(residual);
        sumResidual += residual;
        sumAbsoluteResidual += absVal;
        maxAbsoluteResidual = std::max(maxAbsoluteResidual, absVal);

        if (absVal <= 1.0) {
            ++withinOneHz;
        }
        if (absVal <= 2.0) {
            ++withinTwoHz;
        }
    }

    const std::size_t processed = signedResiduals.size();
    const double count = static_cast<double>(processed);

    output << "\n" << title << ":\n";
    output << "Количество: " << processed << '\n';
    output << std::setprecision(12)
           << "Средняя знаковая невязка OBS - MODEL: "
           << sumResidual / count << " Hz\n"
           << "Средняя абсолютная ошибка (MAE): "
           << sumAbsoluteResidual / count << " Hz\n"
           << "Максимальная |OBS - MODEL|: "
           << maxAbsoluteResidual << " Hz\n";

    output << "\n"
           << "|OBS - MODEL| <= 1 Hz: " << withinOneHz << " / "
           << processed << " ("
           << 100.0 * static_cast<double>(withinOneHz) / count
           << " %)\n"
           << "|OBS - MODEL| <= 2 Hz: " << withinTwoHz << " / "
           << processed << " ("
           << 100.0 * static_cast<double>(withinTwoHz) / count
           << " %)\n";
}

} // namespace

void DopplerStatistics::add(const ObservationResult& result) {
    const double residual = result.observedHz - result.modelHz;
    if (!std::isfinite(residual)) {
        throw std::runtime_error(
            "Невязка OBS - MODEL не является конечным числом в строке obs " +
            std::to_string(result.observation.lineNumber));
    }

    const double absoluteResidual = std::abs(residual);

    sumResidual_ += residual;
    sumAbsoluteResidual_ += absoluteResidual;
    maxAbsoluteResidual_ = std::max(maxAbsoluteResidual_, absoluteResidual);
    ++processed_;

    residuals_.emplace_back(residual, result.observation.lineNumber);
}

void DopplerStatistics::print(std::ostream& output) const {
    if (processed_ == 0) {
        return;
    }

    std::vector<double> allResiduals;
    std::vector<double> filteredResiduals;
    allResiduals.reserve(residuals_.size());
    filteredResiduals.reserve(residuals_.size());

    constexpr std::size_t kOutlierLine = 84;

    for (const auto& item : residuals_) {
        allResiduals.push_back(item.first);
        if (item.second != kOutlierLine) {
            filteredResiduals.push_back(item.first);
        }
    }

    printMetricsBlock(
        output,
        "Статистика по всем наблюдениям data_type_id = 12",
        allResiduals);

    printMetricsBlock(
        output,
        "Статистика без строки obs = 84 (исключён выброс)",
        filteredResiduals);
}

} // namespace doppler
