#include <iostream>
#include <cstdio>
#include <string>
#include <array>
#include <vector>
#include <algorithm>
#include <math.h>
#include "spice/SpiceUsr.h"     
#include "include/orbit/dynamics.h"
#include "include/orbit/integrator.h"
#include "include/orbit/mercury_gravity.h"
#include "include/pipeline/orbit_runner.hpp"
#include "include/pipeline/project_paths.hpp"

#define AU_KM      149597870.7        
#define DAY_SEC    86400.0            
#define V_SCALE    (AU_KM / DAY_SEC)  

namespace pipeline {
    int readInitialStateFromBsp(std::array<double, 6>& initialStateKmKmSec) {
        constexpr double JD0 = 2455642.78;
        constexpr double J2000_JD = 2451545.0;
        const double et0Sec = (JD0 - J2000_JD) * DAY_SEC;

        furnsh_c(pipeline::project_paths::kMetaKernel);
        if (failed_c()) {
            std::cerr << "Ошибка загрузки SPICE-ядер для начального состояния\n";
            reset_c();
            kclear_c();
            return 1;
        }

        double state[6]{};
        double lightTime = 0.0;
        spkezr_c("MESSENGER", et0Sec, "J2000", "NONE", "MERCURY",
                 state, &lightTime);
        if (failed_c()) {
            std::cerr << "Не удалось получить состояние MESSENGER из BSP\n";
            reset_c();
            kclear_c();
            return 1;
        }

        for (int i = 0; i < 6; ++i) {
            initialStateKmKmSec[i] = state[i];
        }
        kclear_c();
        return 0;
    }

    int runOrbit(
        const std::string& outputFile,
        const std::array<double, 6>& initialStateKmKmSec) {
        constexpr double JD0 = 2455642.78;
        constexpr double J2000_JD = 2451545.0;

        constexpr int stepSeconds = 60;
        constexpr int durationSeconds = 25 * 3600;
        const double stepSec = stepSeconds;
        const double stepDays = stepSec / DAY_SEC;
        const double durationSec = durationSeconds;
        const int steps = durationSeconds / stepSeconds;
        const double et0Sec = (JD0 - J2000_JD) * DAY_SEC;

        const std::size_t sampleCount = steps + 1;
        std::vector<double> times(sampleCount);
        std::vector<double> states(sampleCount * AUGMENTED_STATE_DIM);
        std::array<double, AUGMENTED_STATE_DIM> initial{};

        for (int i = 0; i < 3; ++i) {
            initial[i] =
                initialStateKmKmSec[i] / AU_KM;
            initial[i + 3] =
                initialStateKmKmSec[i + 3] / V_SCALE;
        }
        for (int i = 0; i < STATE_DIM; ++i) {
            initial[STATE_DIM + i * STATE_DIM + i] = 1.0;
        }

        bool spiceInitialized = false;
        FILE* output = nullptr;
        auto cleanup = [&]() {
            if (output != nullptr) {
                std::fclose(output);
                output = nullptr;
            }
            if (spiceInitialized) {
                kclear_c();
                spiceInitialized = false;
            }
        };

        furnsh_c(pipeline::project_paths::kMetaKernel);
        spiceInitialized = true;
        if (failed_c()) {
            std::cerr << "Ошибка при загрузке SPICE-ядер\n";
            reset_c();
            cleanup();
            return 1;
        }

        const int gravityStatus = mercury_gravity_init(
            pipeline::project_paths::kMercuryGravityFile);
        if (gravityStatus <= 0) {
            std::cerr << "Ошибка загрузки HgM009.sha (код "
                      << gravityStatus << ")\n";
            cleanup();
            return 1;
        }

        std::cout << "Интегрирование орбиты и матрицы чувствительности на "
                  << durationSec / 3600.0 << " ч...\n";
        integrate(rhs, et0Sec / DAY_SEC, initial.data(),
                  AUGMENTED_STATE_DIM, stepDays, steps,
                  times.data(), states.data());

        output = std::fopen(outputFile.c_str(), "w");
        if (output == nullptr) {
            std::cerr << "Не удалось создать файл " << outputFile << '\n';
            cleanup();
            return 1;
        }

        std::fprintf(output, "# Epoch_TDB_JD=%.12f\n", JD0);
        std::fprintf(output,
            "# 1:t_hours 2:|dr|_km 3:|dv|_m/s "
            "4:mx_km 5:my_km 6:mz_km 7:mvx_km/s 8:mvy_km/s 9:mvz_km/s "
            "10:rx_km 11:ry_km 12:rz_km 13:rvx_km/s 14:rvy_km/s 15:rvz_km/s "
            "16-51:Phi_rows_position_velocity_cols_initial_position_velocity\n");

        double maxPositionDifference = 0.0;
        double maxVelocityDifference = 0.0;
        double referenceState[6]{};
        double lightTime = 0.0;

        for (std::size_t sample = 0; sample < sampleCount; ++sample) {
            const double* state = states.data() + sample * AUGMENTED_STATE_DIM;
            const double etSec = times[sample] * DAY_SEC;

            double modelKmKmSec[6]{};
            for (int axis = 0; axis < 3; ++axis) {
                modelKmKmSec[axis] = state[axis] * AU_KM;
                modelKmKmSec[axis + 3] = state[axis + 3] * V_SCALE;
            }

            spkezr_c("MESSENGER", etSec, "J2000", "NONE", "MERCURY",
                     referenceState, &lightTime);
            if (failed_c()) {
                std::cerr << "Ошибка SPICE при записи контрольной эфемериды\n";
                reset_c();
                cleanup();
                return 1;
            }

            double dr2 = 0.0;
            double dv2 = 0.0;
            for (int axis = 0; axis < 3; ++axis) {
                const double dr = modelKmKmSec[axis] - referenceState[axis];
                const double dv = modelKmKmSec[axis + 3] - referenceState[axis + 3];
                dr2 += dr * dr;
                dv2 += dv * dv;
            }
            const double dr = std::sqrt(dr2);
            const double dv = std::sqrt(dv2);
            maxPositionDifference = std::max(maxPositionDifference, dr);
            maxVelocityDifference = std::max(maxVelocityDifference, dv);

            std::fprintf(output,
                "%.12f %.15e %.15e "
                "%.15e %.15e %.15e %.15e %.15e %.15e "
                "%.15e %.15e %.15e %.15e %.15e %.15e",
                (etSec - et0Sec) / 3600.0, dr, dv * 1000.0,
                modelKmKmSec[0], modelKmKmSec[1], modelKmKmSec[2],
                modelKmKmSec[3], modelKmKmSec[4], modelKmKmSec[5],
                referenceState[0], referenceState[1], referenceState[2],
                referenceState[3], referenceState[4], referenceState[5]);

            for (int row = 0; row < STATE_DIM; ++row) {
                for (int column = 0; column < STATE_DIM; ++column) {
                    double value = state[STATE_DIM + row * STATE_DIM + column];
                    if (row < 3 && column >= 3) {
                        value *= DAY_SEC;
                    } else if (row >= 3 && column < 3) {
                        value /= DAY_SEC;
                    }
                    std::fprintf(output, " %.15e", value);
                }
            }
            std::fprintf(output, "\n");
        }

        std::fflush(output);
        if (std::ferror(output)) {
            std::cerr << "Ошибка записи расширенной эфемериды\n";
            cleanup();
            return 1;
        }

        std::cout << "Орбита + Phi записаны: " << outputFile << '\n'
                  << "Максимальное отклонение от BSP: "
                  << maxPositionDifference << " км, "
                  << maxVelocityDifference * 1000.0 << " мм/с\n";
        cleanup();
        return 0;
    }

}