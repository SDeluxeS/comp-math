#include "light-time/model_context.hpp"

#include <utility>

namespace lt {

LightTimeContext::LightTimeContext(
    const std::string& metaKernel,
    const std::string& eopFile,
    const std::string& stationFile,
    const std::string& spacecraftFile,
    int spacecraftCenterNaif,
    double spacecraftPositionScale,
    double cKmPerSec,
    double gamma,
    double toleranceSec)
    : spice_(metaKernel),
      timeScales_(spice_),
      eop_(eopFile),
      stations_(StationCatalog::load(stationFile)),
      spacecraft_(spacecraftFile,
                  spacecraftCenterNaif,
                  spacecraftPositionScale),
      stationTransformer_(spice_, timeScales_, eop_),
      solver_(spice_, spacecraft_, stationTransformer_,
              cKmPerSec, gamma, toleranceSec) {}

RoundTripTaiResult LightTimeContext::solveRoundTripTai(
    const JulianDate& receiveTai,
    int transmitterDsn,
    int receiverDsn) const {
    const JulianDate receiveTdb = timeScales_.taiToTdb(receiveTai);

    RoundTripResult tdbSolution = solver_.solveRoundTrip(
        receiveTdb,
        stations_.at(transmitterDsn),
        stations_.at(receiverDsn));

    const JulianDate transmitTai = timeScales_.tdbToTai(
        tdbSolution.transmitTdb);

    return {std::move(tdbSolution), transmitTai};
}


RoundTripTaiPartials LightTimeContext::solveRoundTripTaiWithPartials(
    const JulianDate& receiveTai,
    int transmitterDsn,
    int receiverDsn) const {
    const JulianDate receiveTdb = timeScales_.taiToTdb(receiveTai);
    RoundTripResult tdbSolution = solver_.solveRoundTrip(
        receiveTdb,
        stations_.at(transmitterDsn),
        stations_.at(receiverDsn));

    const RoundTripPartials tdbPartials = solver_.differentiateRoundTrip(
        tdbSolution,
        stations_.at(transmitterDsn),
        stations_.at(receiverDsn));

    const JulianDate transmitTai = timeScales_.tdbToTai(
        tdbSolution.transmitTdb);

    constexpr double timeScaleStepSec = 0.5;
    const JulianDate taiBefore = timeScales_.tdbToTai(
        tdbSolution.transmitTdb.addSeconds(-timeScaleStepSec));
    const JulianDate taiAfter = timeScales_.tdbToTai(
        tdbSolution.transmitTdb.addSeconds(timeScaleStepSec));
    const double taiPerTdb =
        taiAfter.secondsSince(taiBefore) / (2.0 * timeScaleStepSec);

    std::array<double, 6> transmitTaiPartials{};
    for (std::size_t i = 0; i < transmitTaiPartials.size(); ++i) {
        transmitTaiPartials[i] =
            tdbPartials.transmitTdbSecPerBeta[i] * taiPerTdb;
    }

    RoundTripTaiResult solution{
        std::move(tdbSolution), transmitTai
    };
    return {
        std::move(solution),
        transmitTaiPartials,
        tdbPartials.bounceTdbSecPerBeta
    };
}

} // namespace lt
