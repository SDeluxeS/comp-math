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

} // namespace lt
