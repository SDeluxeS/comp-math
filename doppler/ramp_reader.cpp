#include "doppler/input_reader.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace doppler {

RampTable readRampTable(const std::string& fileName) {
    std::ifstream input(fileName);
    if (!input.is_open()) {
        throw std::runtime_error(
            "Не удалось открыть файл рамп: " + fileName);
    }

    RampTable rampsByStation;
    std::string line;
    std::size_t lineNumber = 0;

    auto readNextDataLine = [&]() -> bool {
        while (std::getline(input, line)) {
            ++lineNumber;
            if (line.find_first_not_of(" \t\r\n") != std::string::npos) {
                return true;
            }
        }
        return false;
    };

    while (readNextDataLine()) {
        std::istringstream header(line);
        std::string recordType;
        int headerDsn = 0;
        std::size_t numberOfRamps = 0;

        if (!(header >> recordType >> headerDsn >> numberOfRamps) ||
            recordType != "d") {
            throw std::runtime_error(
                "Некорректный заголовок ramp-файла, строка " +
                std::to_string(lineNumber));
        }

        for (std::size_t i = 0; i < numberOfRamps; ++i) {
            if (!readNextDataLine()) {
                throw std::runtime_error(
                    "В ramp-файле не хватает записей для DSN " +
                    std::to_string(headerDsn));
            }

            std::istringstream row(line);
            double startJd1 = 0.0;
            double startJd2 = 0.0;
            int startDsn = 0;
            double rateInteger = 0.0;
            double rateFraction = 0.0;
            double frequency1 = 0.0;
            double frequency2 = 0.0;
            double frequency3 = 0.0;
            int endDsn = 0;
            double endJd1 = 0.0;
            double endJd2 = 0.0;

            if (!(row >> startJd1 >> startJd2 >> startDsn
                      >> rateInteger >> rateFraction
                      >> frequency1 >> frequency2 >> frequency3
                      >> endDsn >> endJd1 >> endJd2)) {
                throw std::runtime_error(
                    "Некорректная запись ramp-файла, строка " +
                    std::to_string(lineNumber));
            }

            if (startDsn != endDsn || startDsn != headerDsn) {
                throw std::runtime_error(
                    "DSN в начале и конце рампы не совпадают, строка " +
                    std::to_string(lineNumber));
            }

            if (!std::isfinite(startJd1) || !std::isfinite(startJd2) ||
                !std::isfinite(endJd1) || !std::isfinite(endJd2)) {
                throw std::runtime_error(
                    "Некорректная дата в ramp-файле, строка " +
                    std::to_string(lineNumber));
            }

            const lt::JulianDate startTai =
                lt::JulianDate::fromSofaParts(startJd1, startJd2);
            const lt::JulianDate endTai =
                lt::JulianDate::fromSofaParts(endJd1, endJd2);

            if (endTai.secondsSince(startTai) <= 0.0) {
                throw std::runtime_error(
                    "Нулевая или отрицательная длительность рампы, строка " +
                    std::to_string(lineNumber));
            }

            const double rateHzPerSec =
                rateInteger + rateFraction * 1.0e-9;
            const double frequency2Part =
                std::fmod(frequency2, 1000000000.0);
            const double startFrequencyHz =
                frequency1 * 1000000000.0 +
                frequency2Part +
                frequency3 * 1.0e-9;

            rampsByStation[headerDsn].push_back({
                startTai,
                endTai,
                headerDsn,
                rateHzPerSec,
                startFrequencyHz
            });
        }
    }

    if (rampsByStation.empty()) {
        throw std::runtime_error("Ramp-файл не содержит рамп");
    }

    for (auto& stationRamps : rampsByStation) {
        auto& stationList = stationRamps.second;
        std::sort(
            stationList.begin(), stationList.end(),
            [](const Ramp& left, const Ramp& right) {
                return right.startTai.secondsSince(left.startTai) > 0.0;
            });
    }

    return rampsByStation;
}

} // namespace doppler
