#include "pipeline/orbit_runner.hpp"
#include "pipeline/lt_runner.hpp"
#include "pipeline/doppler_runner.hpp"
#include "pipeline/project_paths.hpp"

#include <filesystem>
#include <cmath>
#include <cstddef>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    bool skipReference = false;
    std::vector<std::string> positionalArgs;

    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--skip-ref") {
            skipReference = true;
        } else {
            positionalArgs.push_back(arg);
        }
    }

    if (positionalArgs.size() != 3) {
        std::cerr
            << "Usage:\n"
            << " messenger_pipeline <tx_station> <rx_station> "
            << "<t3_TDB_seconds_from_J2000> [--skip-ref]\n\n";
        return 2;
    }

    try {
        const std::string& txStationId = positionalArgs[0];
        const std::string& rxStationId = positionalArgs[1];
        const std::string& t3Arg = positionalArgs[2];

        std::size_t parsedTimeLength = 0;
        const double t3TdbSeconds = std::stod(t3Arg, &parsedTimeLength);
        if (parsedTimeLength != t3Arg.size() || !std::isfinite(t3TdbSeconds)) {
            throw std::invalid_argument(
                "Некорректная эпоха t3_TDB_seconds_from_J2000: " + t3Arg);
        }

        namespace paths = pipeline::project_paths;

        const std::vector<std::string> requiredFiles = {
            paths::kMetaKernel,
            paths::kEopFile,
            paths::kStationFile,
            paths::kObservationFile,
            paths::kRampFile,
            paths::kMercuryGravityFile
        };

        std::vector<std::string> missingFiles;
        for (const std::string& path : requiredFiles) {
            if (!std::filesystem::is_regular_file(path)) {
                missingFiles.push_back(path);
            }
        }

        if (!missingFiles.empty()) {
            std::cerr << "Не найдены необходимые входные файлы:\n";
            for (const std::string& path : missingFiles) {
                std::cerr << "  - " << path << '\n';
            }
            std::cerr << "Проверьте содержимое папки kernels/.\n";
            return 1;
        }

        constexpr int spacecraftCenterNaif = 199;
        constexpr double spacecraftPositionScale = 1.0;

        std::filesystem::create_directories("results");

        std::cout << "\n========== ЭТАП 1/3: ORBIT MODELING ==========\n";
        const int orbitStatus = pipeline::runOrbit(paths::kSpacecraftFile);
        if (orbitStatus != 0) {
            std::cerr << "Ошибка при интегрировании орбиты. Последующие этапы отменены.\n";
            return orbitStatus;
        }
        std::cout << "Этап 1 завершён. Орбита записана в: "
                  << paths::kSpacecraftFile << '\n';

        std::cout << "\n========== ЭТАП 2/3: LIGHT-TIME ==========\n";
        const int lightTimeStatus = pipeline::runLightTime(
            paths::kMetaKernel,
            paths::kEopFile,
            paths::kStationFile,
            paths::kSpacecraftFile,
            txStationId,
            rxStationId,
            t3TdbSeconds,
            spacecraftCenterNaif,
            spacecraftPositionScale,
            paths::kLightTimeOutput);

        if (lightTimeStatus != 0) {
            std::cerr << "Ошибка при решении Light-Time. Последующие этапы отменены.\n";
            return lightTimeStatus;
        }

        std::cout << "\n========== ПРОВЕРКА LIGHT-TIME ПО РЕФЕРЕНСУ (ОПЦИОНАЛЬНО) ==========\n";
        if (skipReference) {
            std::cout << "Проверка по референсу пропущена.\n";
        } else if (std::filesystem::is_regular_file(paths::kLightTimeReference)) {
            const int compareStatus = compareWithReference(
                paths::kMetaKernel,
                paths::kEopFile,
                paths::kStationFile,
                paths::kSpacecraftFile,
                paths::kLightTimeReference,
                spacecraftCenterNaif,
                spacecraftPositionScale);
            if (compareStatus != 0) {
                std::cerr << "Предупреждение: проверка по референсу завершилась с ошибкой (код "
                          << compareStatus << "). Продолжаем выполнение.\n";
            }
        } else {
            std::cout << "Файл референса не найден (" << paths::kLightTimeReference
                      << "). Проверка пропущена.\n";
        }

        std::cout << "\n========== ЭТАП 3/3: RAMPED TWO-WAY DOPPLER ==========\n";
        const int dopplerStatus = pipeline::runRampedDoppler(
            paths::kObservationFile,
            paths::kRampFile,
            paths::kSpacecraftFile,
            paths::kDopplerOutput,
            paths::kMetaKernel,
            paths::kEopFile,
            paths::kStationFile);

        if (dopplerStatus != 0) {
            std::cerr << "Ошибка при расчёте ramped Two-way Doppler.\n";
            return dopplerStatus;
        }

        return 0;
    }
    catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
