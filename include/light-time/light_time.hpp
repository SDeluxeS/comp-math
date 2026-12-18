#pragma once

#include "JulianDate.hpp"
#include "spacecraft_ephemeris.hpp"
#include "stations.hpp"

#include <array>
#include <functional>
#include <vector>

namespace lt {

struct LightTimeLeg {
    double geometricSec{};
    double shapiroSec{};
    double totalSec{};
    double residualSec{};
    int iterations{};
};

struct RoundTripResult {
    LightTimeLeg up;
    LightTimeLeg down;
    JulianDate transmitTdb;
    JulianDate bounceTdb;
    JulianDate receiveTdb;

    double roundTripLightTimeSec() const noexcept {
        return up.totalSec + down.totalSec;
    }
};

struct RoundTripPartials {
    // Производные времён события передачи/отражения по beta=(r0,v0).
    std::array<double, 6> transmitTdbSecPerBeta{};
    std::array<double, 6> bounceTdbSecPerBeta{};
};

class LightTimeSolver {
public:
    LightTimeSolver(const Spice& spice,
                    const SpacecraftEphemeris& spacecraft,
                    const StationTransformer& stationTransformer,
                    double cKmPerSec = 299792.458,
                    double gamma = 1.0,
                    double toleranceSec = 1.0e-7);

    RoundTripResult solveRoundTrip(
        const JulianDate& t3Tdb,
        const Station& transmitter,
        const Station& receiver) const;

    RoundTripPartials differentiateRoundTrip(
        const RoundTripResult& solution,
        const Station& transmitter,
        const Station& receiver) const;

private:
    struct Body {
        int naif{};
        double gmKm3PerSec2{};
    };

    double shapiroDelay(double tA,
                        const std::array<double, 3>& rA,
                        double tB,
                        const std::array<double, 3>& rB) const;

    double legEquation(double tA,
                       const std::array<double, 3>& rA,
                       double tB,
                       const std::array<double, 3>& rB,
                       double* geometric = nullptr,
                       double* shapiro = nullptr) const;

    LightTimeLeg solveBackwardLeg(
        double fixedTimeTdbSec,
        const std::array<double, 3>& fixedPosition,
        const std::function<std::array<double, 3>(double)>& movingPositionAt,
        const char* legName) const;

    LightTimeLeg solveDownlink(double t3TdbSec,
                               const Station& receiver) const;

    LightTimeLeg solveUplink(double t2TdbSec,
                             const Station& transmitter) const;

    const Spice& spice_;
    const SpacecraftEphemeris& spacecraft_;
    const StationTransformer& stationTransformer_;

    double cKmPerSec_{};
    double gamma_{};
    double toleranceSec_{};

    Body sun_;
    std::vector<Body> otherBodies_;
};

}