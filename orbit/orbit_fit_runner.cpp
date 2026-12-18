#include "pipeline/orbit_fit_runner.hpp"

#include "doppler/calculator.hpp"
#include "doppler/input_reader.hpp"
#include "light-time/model_context.hpp"
#include "pipeline/orbit_runner.hpp"
#include "pipeline/project_paths.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pipeline {
namespace {

using Beta = std::array<double, 6>;
using JacobianRow = std::array<double, 6>;

struct LinearizedObservation {
    doppler::ObservationResult result;
    JacobianRow jacobian{};
    double residualHz{};
};

struct IterationSummary {
    int iteration{};
    double rmsHz{};
    double deltaPositionKm{};
    double deltaVelocityKmSec{};
};

void removePreviousFitOutputs(const std::filesystem::path& resultsDirectory) {
    if (!std::filesystem::exists(resultsDirectory)) {
        return;
    }

    for (const auto& entry : std::filesystem::directory_iterator(resultsDirectory)) {
        if (!entry.is_regular_file()) {
            continue;
        }
        const std::string name = entry.path().filename().string();
        if (name.rfind("orbit_fit_", 0) == 0) {
            std::error_code error;
            std::filesystem::remove(entry.path(), error);
            if (error) {
                throw std::runtime_error(
                    "Не удалось удалить старый файл результатов " +
                    entry.path().string() + ": " + error.message());
            }
        }
    }
}

bool solveGaussJordan(double matrix[6][6], double rhs[6], double solution[6]) {
    double augmented[6][7]{};
    double matrixScale = 0.0;
    for (int row = 0; row < 6; ++row) {
        for (int column = 0; column < 6; ++column) {
            augmented[row][column] = matrix[row][column];
            matrixScale = std::max(matrixScale,
                                   std::abs(matrix[row][column]));
        }
        augmented[row][6] = rhs[row];
    }

    if (!(matrixScale > 0.0) || !std::isfinite(matrixScale)) {
        return false;
    }

    for (int column = 0; column < 6; ++column) {
        int pivotRow = column;
        double pivotMagnitude = std::abs(augmented[column][column]);
        for (int row = column + 1; row < 6; ++row) {
            const double candidate = std::abs(augmented[row][column]);
            if (candidate > pivotMagnitude) {
                pivotMagnitude = candidate;
                pivotRow = row;
            }
        }

        if (!std::isfinite(pivotMagnitude) ||
            pivotMagnitude <= 1.0e-12 * matrixScale) {
            return false;
        }

        if (pivotRow != column) {
            for (int k = column; k <= 6; ++k) {
                std::swap(augmented[column][k], augmented[pivotRow][k]);
            }
        }

        const double pivot = augmented[column][column];
        for (int k = column; k <= 6; ++k) {
            augmented[column][k] /= pivot;
        }

        for (int row = 0; row < 6; ++row) {
            if (row == column) {
                continue;
            }
            const double factor = augmented[row][column];
            for (int k = column; k <= 6; ++k) {
                augmented[row][k] -= factor * augmented[column][k];
            }
        }
    }

    for (int i = 0; i < 6; ++i) {
        solution[i] = augmented[i][6];
        if (!std::isfinite(solution[i])) {
            return false;
        }
    }
    return true;
}

Beta gaussNewtonCorrection(const std::vector<LinearizedObservation>& rows) {
    double normal[6][6]{};
    double gradient[6]{};

    for (const LinearizedObservation& row : rows) {
        for (int i = 0; i < 6; ++i) {
            gradient[i] += row.jacobian[i] *
                           row.residualHz;
            for (int j = 0; j < 6; ++j) {
                normal[i][j] +=
                    row.jacobian[i] *
                    row.jacobian[j];
            }
        }
    }

    // Масштабирование неизвестных при решении системы не является
    // статистическим взвешиванием: минимизируется исходная сумма r_i^2.
    double parameterScale[6]{};
    double scaledNormal[6][6]{};
    double scaledRhs[6]{};
    for (int i = 0; i < 6; ++i) {
        if (!(normal[i][i] > 0.0) || !std::isfinite(normal[i][i])) {
            throw std::runtime_error(
                "Вырожденная нормальная матрица: столбец Якобиана не наблюдаем");
        }
        parameterScale[i] = 1.0 / std::sqrt(normal[i][i]);
    }

    for (int i = 0; i < 6; ++i) {
        scaledRhs[i] = -parameterScale[i] * gradient[i];
        for (int j = 0; j < 6; ++j) {
            scaledNormal[i][j] =
                parameterScale[i] * normal[i][j] * parameterScale[j];
        }
    }

    double scaledSolution[6]{};
    if (!solveGaussJordan(scaledNormal, scaledRhs, scaledSolution)) {
        throw std::runtime_error(
            "Не удалось решить нормальную систему методом Гаусса — Жордана "
            "(матрица вырождена или плохо обусловлена)");
    }

    Beta correction{};
    for (int i = 0; i < 6; ++i) {
        correction[i] =
            parameterScale[i] * scaledSolution[i];
    }
    return correction;
}

std::vector<LinearizedObservation> evaluateWithJacobian(
    const std::vector<doppler::Observation>& observations,
    const doppler::CalculationContext& context) {
    std::vector<LinearizedObservation> rows;
    rows.reserve(observations.size());

    for (std::size_t i = 0; i < observations.size(); ++i) {
        const doppler::ObservationLinearization linearization =
            doppler::calculateObservation(observations[i], context);
        const double residual =
            linearization.result.observedHz - linearization.result.modelHz;
        rows.push_back({linearization.result,
                        linearization.residualPartialsHz,
                        residual});

        const std::size_t processed = i + 1;
        if (processed % 250 == 0 || processed == observations.size()) {
            std::cout << "\rЛинеаризовано наблюдений: " << processed
                      << " / " << observations.size() << std::flush;
        }
    }
    std::cout << '\n';
    return rows;
}

double calculateRms(const std::vector<LinearizedObservation>& rows) {
    if (rows.empty()) {
        throw std::runtime_error("Нет строк для вычисления RMS");
    }
    long double sumSquares = 0.0L;
    for (const auto& row : rows) {
        const long double residual = row.residualHz;
        sumSquares += residual * residual;
    }
    return std::sqrt(sumSquares / rows.size());
}

void writeResiduals(const std::string& fileName,
                    const std::vector<LinearizedObservation>& rows) {
    std::ofstream output(fileName);
    if (!output) {
        throw std::runtime_error("Не удалось создать файл невязок: " + fileName);
    }
    output << "time_tai_seconds_from_J2000,residual_hz,transmitter_dsn,receiver_dsn\n";
    output << std::setprecision(16);
    for (const auto& row : rows) {
        output << row.result.observation.timeTagTai.secondsFromJ2000() << ','
               << row.residualHz << ','
               << row.result.observation.transmitterDsn << ','
               << row.result.observation.receiverDsn << '\n';
    }
    if (!output) {
        throw std::runtime_error("Ошибка записи файла невязок: " + fileName);
    }
}

void writeHistoryHeader(const std::string& fileName) {
    std::ofstream output(fileName);
    if (!output) {
        throw std::runtime_error("Не удалось создать историю МНК: " + fileName);
    }
    output << "iteration,rms_hz,delta_position_km,delta_velocity_km_s\n";
}

void appendHistory(const std::string& fileName, const IterationSummary& summary) {
    std::ofstream output(fileName, std::ios::app);
    if (!output) {
        throw std::runtime_error("Не удалось дописать историю МНК: " + fileName);
    }
    output << std::setprecision(16)
           << summary.iteration << ','
           << summary.rmsHz << ','
           << summary.deltaPositionKm << ','
           << summary.deltaVelocityKmSec << '\n';
}

bool correctionConverged(const Beta& correction) {
    const double positionNorm = std::sqrt(
        correction[0] * correction[0] +
        correction[1] * correction[1] +
        correction[2] * correction[2]);
    const double velocityNorm = std::sqrt(
        correction[3] * correction[3] +
        correction[4] * correction[4] +
        correction[5] * correction[5]);
    return positionNorm < 1.0e-5 && velocityNorm < 1.0e-10;
}

} // namespace

int runOrbitFit(int maximumIterations) {
    try {
        if (maximumIterations < 1 || maximumIterations > 10) {
            throw std::invalid_argument(
                "Число итераций Гаусса — Ньютона должно быть от 1 до 10");
        }

        namespace paths = pipeline::project_paths;
        const std::vector<std::string> inputFiles = {
            paths::kMetaKernel,
            paths::kEopFile,
            paths::kStationFile,
            paths::kObservationFile,
            paths::kRampFile,
            paths::kMercuryGravityFile
        };
        for (const auto& file : inputFiles) {
            if (!std::filesystem::is_regular_file(file)) {
                throw std::runtime_error("Не найден обязательный входной файл: " + file);
            }
        }
        std::filesystem::create_directories("results");
        removePreviousFitOutputs("results");

        const std::vector<doppler::Observation> observations =
            doppler::readObservations(paths::kObservationFile);
        const doppler::RampTable ramps = doppler::readRampTable(paths::kRampFile);
        std::cout << "Наблюдений Doppler для подгонки: " << observations.size() << '\n';

        Beta beta{};
        if (readInitialStateFromBsp(beta) != 0) {
            throw std::runtime_error("Не удалось получить начальное состояние из msgr_final.bsp");
        }

        std::cout << std::setprecision(12)
                  << "Начальные параметры beta из BSP:\n"
                  << "  r0 [км]   = " << beta[0] << ", " << beta[1] << ", " << beta[2] << '\n'
                  << "  v0 [км/с] = " << beta[3] << ", " << beta[4] << ", " << beta[5] << '\n';

        const std::string historyFile = "results/orbit_fit_history.csv";
        writeHistoryHeader(historyFile);
        int completedIterations = 0;

        for (int iteration = 1; iteration <= maximumIterations; ++iteration) {
            std::cout << "\n========== GAUSS-NEWTON ITERATION "
                      << iteration << " / " << maximumIterations << " ==========\n";

            if (runOrbit(paths::kSpacecraftFile, beta) != 0) {
                throw std::runtime_error("Не удалось интегрировать орбиту с матрицей Phi");
            }

            const lt::LightTimeContext lightTime(
                paths::kMetaKernel,
                paths::kEopFile,
                paths::kStationFile,
                paths::kSpacecraftFile,
                199,
                1.0,
                299792.458,
                1.0,
                1.0e-11);
            const doppler::CalculationContext context{ramps, lightTime};
            const std::vector<LinearizedObservation> rows =
                evaluateWithJacobian(observations, context);

            const double rms = calculateRms(rows);
            const Beta correction = gaussNewtonCorrection(rows);
            const std::string residualFile =
                std::string("results/orbit_fit_iteration_") +
                (iteration < 10 ? "0" : "") + std::to_string(iteration) +
                "_residuals.csv";
            writeResiduals(residualFile, rows);

            const double deltaPositionKm = std::sqrt(
                correction[0] * correction[0] +
                correction[1] * correction[1] +
                correction[2] * correction[2]);
            const double deltaVelocityKmSec = std::sqrt(
                correction[3] * correction[3] +
                correction[4] * correction[4] +
                correction[5] * correction[5]);

            IterationSummary summary;
            summary.iteration = iteration;
            summary.rmsHz = rms;
            summary.deltaPositionKm = deltaPositionKm;
            summary.deltaVelocityKmSec = deltaVelocityKmSec;
            appendHistory(historyFile, summary);

            std::cout << std::setprecision(12)
                      << "RMS невязок до коррекции: " << rms << " Hz\n"
                      << "Поправка положения [км]: "
                      << correction[0] << ", " << correction[1] << ", "
                      << correction[2] << " (модуль " << deltaPositionKm << ")\n"
                      << "Поправка скорости [км/с]: "
                      << correction[3] << ", " << correction[4] << ", "
                      << correction[5] << " (модуль " << deltaVelocityKmSec << ")\n"
                      << "Невязки итерации записаны в " << residualFile << '\n';

            // Классический шаг Гаусса — Ньютона: beta_(k+1) = beta_k + delta_beta.
            // Поиск шага и дополнительные пробные решения не используются.
            for (std::size_t parameter = 0; parameter < beta.size(); ++parameter) {
                beta[parameter] += correction[parameter];
            }
            completedIterations = iteration;

            if (correctionConverged(correction)) {
                std::cout << "Сходимость достигнута по величине поправки.\n";
                break;
            }
        }

        // Финальная орбита уже после последней поправки; строим итоговые
        // невязки именно для конечного beta, а не для предпоследнего приближения.
        if (runOrbit(paths::kSpacecraftFile, beta) != 0) {
            throw std::runtime_error("Не удалось построить финальную подогнанную орбиту");
        }
        const lt::LightTimeContext finalLightTime(
            paths::kMetaKernel,
            paths::kEopFile,
            paths::kStationFile,
            paths::kSpacecraftFile,
            199,
            1.0,
            299792.458,
            1.0,
            1.0e-11);
        const doppler::CalculationContext finalContext{ramps, finalLightTime};
        const std::vector<LinearizedObservation> finalRows =
            evaluateWithJacobian(observations, finalContext);
        const double finalRms = calculateRms(finalRows);
        writeResiduals("results/orbit_fit_final_residuals.csv", finalRows);

        std::ofstream finalParameters("results/orbit_fit_final_parameters.txt");
        if (!finalParameters) {
            throw std::runtime_error("Не удалось записать финальные параметры орбиты");
        }
        finalParameters << std::setprecision(16)
                        << "x0_km=" << beta[0] << '\n'
                        << "y0_km=" << beta[1] << '\n'
                        << "z0_km=" << beta[2] << '\n'
                        << "vx0_km_s=" << beta[3] << '\n'
                        << "vy0_km_s=" << beta[4] << '\n'
                        << "vz0_km_s=" << beta[5] << '\n'
                        << "iterations=" << completedIterations << '\n'
                        << "final_rms_hz=" << finalRms << '\n';

        std::cout << "\n========== ORBIT FIT COMPLETE ==========\n"
                  << "Выполнено итераций: " << completedIterations << '\n'
                  << "Итоговый RMS: " << std::setprecision(12)
                  << finalRms << " Hz\n"
                  << "Финальные параметры: results/orbit_fit_final_parameters.txt\n"
                  << "История поправок: results/orbit_fit_history.csv\n"
                  << "Итоговые невязки: results/orbit_fit_final_residuals.csv\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "\nERROR при подгонке орбиты: " << error.what() << '\n';
        return 1;
    }
}

} // namespace pipeline
