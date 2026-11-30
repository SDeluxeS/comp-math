#include "doppler/input_reader.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace doppler {

std::vector<Observation> readObservations(const std::string& fileName) {
    std::ifstream input(fileName);
    if (!input.is_open()) {
        throw std::runtime_error(
            "Не удалось открыть файл наблюдений: " + fileName);
    }

    std::string line;
    std::size_t lineNumber = 0;
    std::size_t declaredRows = 0;

    while (std::getline(input, line)) {
        ++lineNumber;
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) {
            continue;
        }

        std::istringstream header(line);
        if (!(header >> declaredRows)) {
            throw std::runtime_error(
                "Некорректный заголовок файла наблюдений: " + fileName);
        }
        break;
    }

    if (declaredRows == 0) {
        throw std::runtime_error(
            "В файле наблюдений отсутствует количество строк: " + fileName);
    }

    std::vector<Observation> observations;
    observations.reserve(declaredRows);

    std::size_t rowsRead = 0;
    while (std::getline(input, line)) {
        ++lineNumber;
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) {
            continue;
        }

        std::istringstream row(line);
        double jd1Tai = 0.0;
        double jd2Tai = 0.0;
        int dataTypeId = 0;
        double compressionTimeMs = 0.0;
        double refFreqHigh = 0.0;
        double refFreqLow = 0.0;
        int receiverDsn = 0;
        int transmitterDsn = 0;
        double observedInteger = 0.0;
        double observedFraction = 0.0;

        if (!(row >> jd1Tai >> jd2Tai >> dataTypeId >> compressionTimeMs
                  >> refFreqHigh >> refFreqLow >> receiverDsn >> transmitterDsn
                  >> observedInteger >> observedFraction)) {
            throw std::runtime_error(
                "Некорректная запись в obs-файле, строка " +
                std::to_string(lineNumber));
        }

        ++rowsRead;
        if (!std::isfinite(jd1Tai) || !std::isfinite(jd2Tai) ||
            !std::isfinite(compressionTimeMs) || compressionTimeMs <= 0.0) {
            throw std::runtime_error(
                "Некорректные числовые значения в obs-файле, строка " +
                std::to_string(lineNumber));
        }

        if (dataTypeId != 12) {
            continue;
        }

        observations.push_back({
            lt::JulianDate::fromSofaParts(jd1Tai, jd2Tai),
            dataTypeId,
            compressionTimeMs / 1000.0,
            refFreqHigh,
            refFreqLow,
            receiverDsn,
            transmitterDsn,
            observedInteger,
            observedFraction,
            lineNumber
        });
    }

    if (input.bad()) {
        throw std::runtime_error(
            "Ошибка чтения файла наблюдений: " + fileName);
    }

    if (rowsRead != declaredRows) {
        throw std::runtime_error(
            "В obs-файле объявлено " + std::to_string(declaredRows) +
            " строк, фактически прочитано " + std::to_string(rowsRead));
    }

    if (observations.empty()) {
        throw std::runtime_error(
            "В obs-файле нет записей с data_type_id = 12");
    }

    return observations;
}

} // namespace doppler
