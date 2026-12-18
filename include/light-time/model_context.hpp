#pragma once

#include "eop.hpp"
#include "light_time.hpp"
#include "spacecraft_ephemeris.hpp"
#include "spice.hpp"
#include "stations.hpp"
#include "time_scales.hpp"

#include <string>
#include <array>

namespace lt {

struct RoundTripTaiResult {
    RoundTripResult tdbSolution;
    JulianDate transmitTai;

    double roundTripLightTimeSec() const noexcept {
        return tdbSolution.roundTripLightTimeSec();
    }
};

struct RoundTripTaiPartials {
    RoundTripTaiResult solution;
    std::array<double, 6> transmitTaiSecPerBeta{};
    std::array<double, 6> bounceTdbSecPerBeta{};
};

// Общий набор данных и объектов, необходимых для решения Light-Time.
class LightTimeContext {
public:
    LightTimeContext(
        const std::string& metaKernel,
        const std::string& eopFile,
        const std::string& stationFile,
        const std::string& spacecraftFile,
        int spacecraftCenterNaif,
        double spacecraftPositionScale,
        double cKmPerSec = 299792.458,
        double gamma = 1.0,
        double toleranceSec = 1.0e-7);

    LightTimeContext(const LightTimeContext&) = delete;
    LightTimeContext& operator=(const LightTimeContext&) = delete;
    LightTimeContext(LightTimeContext&&) = delete;
    LightTimeContext& operator=(LightTimeContext&&) = delete;

    const StationCatalog& stations() const noexcept { return stations_; }
    const LightTimeSolver& solver() const noexcept { return solver_; }
    const TimeScales& timeScales() const noexcept { return timeScales_; }

    RoundTripTaiResult solveRoundTripTai(
        const JulianDate& receiveTai,
        int transmitterDsn,
        int receiverDsn) const;

    RoundTripTaiPartials solveRoundTripTaiWithPartials(
        const JulianDate& receiveTai,
        int transmitterDsn,
        int receiverDsn) const;

private:
    Spice spice_;
    TimeScales timeScales_;
    EopTable eop_;
    StationCatalog stations_;
    SpacecraftEphemeris spacecraft_;
    StationTransformer stationTransformer_;
    LightTimeSolver solver_;
};

} // namespace lt
