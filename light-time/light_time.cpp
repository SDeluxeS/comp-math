#include "include/light-time/light_time.hpp"
#include "include/body_constants.h"
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace lt {

namespace {

// Устойчиво вычисляет |a| + |b| - |b-a|.
// Формула через векторное произведение помогает при почти
// противоположных векторах.
double stableSumMinusDistance(const std::array<double, 3>& a,
                              const std::array<double, 3>& b,
                              double normA,
                              double normB,
                              double distanceAB) {
    const double sum = normA + normB;
    const double direct = sum - distanceAB;

    if (vdot(a.data(), b.data()) < 0.0) {
        std::array<double, 3> c{};
        cross3(a.data(), b.data(), c.data());
        const double crossSquared = vdot(c.data(), c.data());

        const double q = normA * normB - vdot(a.data(), b.data());
        const double denominator = q * (sum + distanceAB);

        if (q > 0.0 && denominator > 0.0) {
            const double stable =
                2.0 * crossSquared / denominator;

            if (std::isfinite(stable) && stable > 0.0) {
                return stable;
            }
        }
    }

    return direct;
}

}

LightTimeSolver::LightTimeSolver(
    const Spice& spice,
    const SpacecraftEphemeris& spacecraft,
    const StationTransformer& stationTransformer,
    double cKmPerSec,
    double gamma,
    double toleranceSec)
    : spice_(spice),
      spacecraft_(spacecraft),
      stationTransformer_(stationTransformer),
      cKmPerSec_(cKmPerSec),
      gamma_(gamma),
      toleranceSec_(toleranceSec) {

    if (!(cKmPerSec_ > 0.0) ||
        !(toleranceSec_ > 0.0) ||
        !std::isfinite(gamma_)) {
        throw std::invalid_argument(
            "Invalid light-time solver parameters");
    }

    constexpr double gmScale = BODY_GM_AU3_DAY2_TO_KM3_SEC2;

    sun_ = {10, BODY_GM_SUN_AU3_DAY2 * gmScale};

    struct BodyConstant {
        int naif;
        double gmAu3Day2;
    };

    const std::array<BodyConstant, 10> bodyConstants{{
        {1,   BODY_GM_MERCURY_AU3_DAY2},  // Mercury system
        {2,   BODY_GM_VENUS_AU3_DAY2},    // Venus system
        {399, BODY_GM_EARTH_AU3_DAY2},    // Earth
        {301, BODY_GM_MOON_AU3_DAY2},     // Moon
        {4,   BODY_GM_MARS_AU3_DAY2},     // Mars system
        {5,   BODY_GM_JUPITER_AU3_DAY2},  // Jupiter system
        {6,   BODY_GM_SATURN_AU3_DAY2},   // Saturn system
        {7,   BODY_GM_URANUS_AU3_DAY2},   // Uranus system
        {8,   BODY_GM_NEPTUNE_AU3_DAY2},  // Neptune system
        {9,   BODY_GM_PLUTO_AU3_DAY2}     // Pluto system
    }};

    otherBodies_.reserve(bodyConstants.size());

    for (const BodyConstant& body : bodyConstants) {
        otherBodies_.push_back({
            body.naif,
            body.gmAu3Day2 * gmScale
        });
    }
}

double LightTimeSolver::shapiroDelay(
    double tA,
    const std::array<double, 3>& rA,
    double tB,
    const std::array<double, 3>& rB) const {

    const auto bodyTerm = [&](const Body& body,
                              bool isSun) -> double {
        const std::array<double, 3> bodyA =
            spice_.position(body.naif, tA);
        const std::array<double, 3> bodyB =
            spice_.position(body.naif, tB);

        std::array<double, 3> a{};
        vsub(rA.data(), bodyA.data(), a.data());
        std::array<double, 3> b{};
        vsub(rB.data(), bodyB.data(), b.data());

        const double r1 = vnorm(a.data());
        const double r2 = vnorm(b.data());
        std::array<double, 3> b_diff_a{};
        vsub(b.data(), a.data(), b_diff_a.data());
        const double r12 = vnorm(b_diff_a.data());

        double denominator =
            stableSumMinusDistance(a, b, r1, r2, r12);

        // Солнечное слагаемое уравнения Мойера (8-55)
        // содержит (1+gamma)*GM/c^2 и в числителе,
        // и в знаменателе логарифма.
        if (isSun) {
            denominator +=
                (1.0 + gamma_) * body.gmKm3PerSec2 /
                (cKmPerSec_ * cKmPerSec_);
        }

        if (!(denominator > 0.0) ||
            !std::isfinite(denominator)) {
            throw std::runtime_error(
                "Invalid Shapiro denominator; ray may intersect a body");
        }

        // log((r1+r2+r12+q)/(r1+r2-r12+q))
        // вычисляется через log1p для устойчивости.
        const double logIncrement = 2.0 * r12 / denominator;

        if (!(logIncrement >= 0.0) ||
            !std::isfinite(logIncrement)) {
            throw std::runtime_error(
                "Invalid Shapiro logarithm argument");
        }

        const double logarithm = std::log1p(logIncrement);

        return (1.0 + gamma_) * body.gmKm3PerSec2 /
               (cKmPerSec_ * cKmPerSec_ * cKmPerSec_) *
               logarithm;
    };

    double delay = bodyTerm(sun_, true);

    for (const Body& body : otherBodies_) {
        delay += bodyTerm(body, false);
    }

    return delay;
}

double LightTimeSolver::legEquation(
    double tA,
    const std::array<double, 3>& rA,
    double tB,
    const std::array<double, 3>& rB,
    double* geometric,
    double* shapiro) const {

    std::array<double, 3> delta{};
    vsub(rB.data(), rA.data(), delta.data());

    const double geometricSec = vnorm(delta.data()) / cKmPerSec_;

    const double shapiroSec =
        shapiroDelay(tA, rA, tB, rB);

    if (geometric != nullptr) {
        *geometric = geometricSec;
    }

    if (shapiro != nullptr) {
        *shapiro = shapiroSec;
    }

    return geometricSec + shapiroSec;
}

LightTimeLeg LightTimeSolver::solveBackwardLeg(
    double fixedTimeTdbSec,
    const std::array<double, 3>& fixedPosition,
    const std::function<std::array<double, 3>(double)>& movingPositionAt,
    const char* legName) const {

    const std::array<double, 3> movingPositionAtGuess =
        movingPositionAt(fixedTimeTdbSec);

    std::array<double, 3> initialDelta{};
    vsub(fixedPosition.data(), movingPositionAtGuess.data(), initialDelta.data());
    double tau = vnorm(initialDelta.data()) / cKmPerSec_;

    double residual = 0.0;
    constexpr int maxIterations = 50;

    for (int iteration = 1;
         iteration <= maxIterations;
         ++iteration) {
        const double movingTimeTdbSec = fixedTimeTdbSec - tau;
        const std::array<double, 3> movingPosition =
            movingPositionAt(movingTimeTdbSec);

        const double nextTau = legEquation(
            movingTimeTdbSec,
            movingPosition,
            fixedTimeTdbSec,
            fixedPosition);

        const double step = std::abs(nextTau - tau);
        tau = nextTau;
        residual = step;

        if (step <= toleranceSec_) {
            const double finalMovingTimeTdbSec = fixedTimeTdbSec - tau;
            const std::array<double, 3> finalMovingPosition =
                movingPositionAt(finalMovingTimeTdbSec);

            double geometric = 0.0;
            double shapiro = 0.0;
            const double finalTau = legEquation(
                finalMovingTimeTdbSec,
                finalMovingPosition,
                fixedTimeTdbSec,
                fixedPosition,
                &geometric,
                &shapiro);

            residual = std::abs(finalTau - tau);
            if (residual <= 2.0 * toleranceSec_) {
                return {
                    geometric,
                    shapiro,
                    finalTau,
                    residual,
                    iteration
                };
            }

            tau = finalTau;
        }
    }

    throw std::runtime_error(
        std::string(legName) +
        " light-time solution did not converge; residual=" +
        std::to_string(residual));
}

LightTimeLeg LightTimeSolver::solveDownlink(
    double t3TdbSec,
    const Station& receiver) const {

    const std::array<double, 3> receiverPosition =
        stationTransformer_.barycentric(receiver, t3TdbSec);

    return solveBackwardLeg(
        t3TdbSec,
        receiverPosition,
        [this](double t2TdbSec) {
            return spacecraft_.barycentricPosition(t2TdbSec, spice_);
        },
        "Downlink");
}

LightTimeLeg LightTimeSolver::solveUplink(
    double t2TdbSec,
    const Station& transmitter) const {

    const std::array<double, 3> spacecraftPosition =
        spacecraft_.barycentricPosition(t2TdbSec, spice_);

    return solveBackwardLeg(
        t2TdbSec,
        spacecraftPosition,
        [this, &transmitter](double t1TdbSec) {
            return stationTransformer_.barycentric(transmitter, t1TdbSec);
        },
        "Uplink");
}

RoundTripResult LightTimeSolver::solveRoundTrip(
    const JulianDate& t3Tdb,
    const Station& transmitter,
    const Station& receiver) const {

    const double t3TdbSec = t3Tdb.secondsFromJ2000();
    const LightTimeLeg down = solveDownlink(t3TdbSec, receiver);

    const JulianDate t2Tdb = t3Tdb.addSeconds(-down.totalSec);
    const LightTimeLeg up =
        solveUplink(t2Tdb.secondsFromJ2000(), transmitter);

    const JulianDate t1Tdb = t2Tdb.addSeconds(-up.totalSec);

    return {
        up,
        down,
        t1Tdb,
        t2Tdb,
        t3Tdb
    };
}


RoundTripPartials LightTimeSolver::differentiateRoundTrip(
    const RoundTripResult& solution,
    const Station& transmitter,
    const Station& receiver) const {
    if (!spacecraft_.hasVariationalPartials()) {
        throw std::runtime_error(
            "Light-Time partials require an orbit file with integrated Phi columns");
    }

    struct LegGradient {
        std::array<double, 3> positionA{};
        std::array<double, 3> positionB{};
        double timeA{};
        double timeB{};
    };

    // Нахождение частных производных L по ее аргументам 
    // (L(tA, rA, tB, rB) - время распространения света от точки A (в момент tA) к B (момент tB))
    // (ф-ия legEquation)
    const auto differentiateLeg = [this](
        double tA, const std::array<double, 3>& rA,
        double tB, const std::array<double, 3>& rB) {
        LegGradient gradient;

        // Вектор от A к B и его длина.
        std::array<double, 3> endpointDelta{};
        vsub(rB.data(), rA.data(), endpointDelta.data());
        const double endpointDistance = vnorm(endpointDelta.data());
        if (!(endpointDistance > 0.0)) {
            throw std::runtime_error("Zero endpoint distance in Light-Time derivative");
        }

        // Единичный вектор от A к B.
        std::array<double, 3> endpointDirection{};
        vscale(endpointDelta.data(), 1.0 / endpointDistance,
               endpointDirection.data());

        // Геометрическая часть L = |rB-rA|/c => dL/drA = -u/c, dL/drB = u/c
        for (int axis = 0; axis < 3; ++axis) {
            gradient.positionA[axis] =
                -endpointDirection[axis] / cKmPerSec_;
            gradient.positionB[axis] =
                endpointDirection[axis] / cKmPerSec_;
        }

        /**
         * // Вклад Шапиро для каждого тела
        const auto addBodyGradient = [this, &gradient, tA, tB, &rA, &rB](
            const Body& body, bool isSun) {
            const auto bodyStateA = spice_.state(body.naif, tA);
            const auto bodyStateB = spice_.state(body.naif, tB);

            // Векторы от тела к концам луча и их длины
            std::array<double, 3> a{};
            std::array<double, 3> b{};

            for (int axis = 0; axis < 3; ++axis) {
                a[axis] = rA[axis] - bodyStateA[axis];
                b[axis] = rB[axis] - bodyStateB[axis];
            }

            std::array<double, 3> bMinusA{};
            vsub(b.data(), a.data(), bMinusA.data());

            const double r1 = vnorm(a.data());
            const double r2 = vnorm(b.data());
            const double r12 = vnorm(bMinusA.data());
            if (!(r1 > 0.0) || !(r2 > 0.0) || !(r12 > 0.0)) {
                throw std::runtime_error("Degenerate Shapiro geometry in Light-Time derivative");
            }

            double denominator = stableSumMinusDistance(a, b, r1, r2, r12);
            if (isSun) {
                denominator += (1.0 + gamma_) * body.gmKm3PerSec2 /
                    (cKmPerSec_ * cKmPerSec_);
            }
            if (!(denominator > 0.0) || !std::isfinite(denominator)) {
                throw std::runtime_error("Invalid Shapiro denominator in Light-Time derivative");
            }
            const double numerator = denominator + 2.0 * r12;
            const double coefficient =
                (1.0 + gamma_) * body.gmKm3PerSec2 /
                (cKmPerSec_ * cKmPerSec_ * cKmPerSec_);

            // Единичные векторы a, b и b-a
            std::array<double, 3> aUnit{};
            std::array<double, 3> bUnit{};
            std::array<double, 3> lineUnit{};
            vscale(a.data(), 1.0 / r1, aUnit.data());
            vscale(b.data(), 1.0 / r2, bUnit.data());
            vscale(bMinusA.data(), 1.0 / r12, lineUnit.data());


            // Вычисление частных производных по положению концов луча
            double lineAProjection = 0.0;
            double lineBProjection = 0.0;
            for (int axis = 0; axis < 3; ++axis) {
                const double ua = aUnit[axis];
                const double ub = bUnit[axis];
                const double u = lineUnit[axis];
                const double dNumeratorA = ua - u;
                const double dDenominatorA = ua + u;
                const double dNumeratorB = ub + u;
                const double dDenominatorB = ub - u;

                // L = coefficient * (ln(numerator) - ln(denominator))
                // => dL/drC = coefficient * (dNumeratorC/numerator - dDenominatorC/denominator)
                // C in {A, B}
                gradient.positionA[axis] +=
                    coefficient * (dNumeratorA / numerator -
                                   dDenominatorA / denominator);
                gradient.positionB[axis] +=
                    coefficient * (dNumeratorB / numerator -
                                   dDenominatorB / denominator);

                lineAProjection += u * bodyStateA[axis + 3];
                lineBProjection += u * bodyStateB[axis + 3];
            }

            // Вычисление частных производных по времени концов луча
            const double r1TimeDerivative =
                -(aUnit[0] * bodyStateA[3] +
                  aUnit[1] * bodyStateA[4] +
                  aUnit[2] * bodyStateA[5]);
            const double r2TimeDerivative =
                -(bUnit[0] * bodyStateB[3] +
                  bUnit[1] * bodyStateB[4] +
                  bUnit[2] * bodyStateB[5]);

            // Производные r12 по времени концов луча
            const double r12TimeA = lineAProjection;
            const double r12TimeB = -lineBProjection;

            // Вычисление dL/dtC, C in {A, B} аналогично dL/drC
            const double numeratorTimeA = r1TimeDerivative + r12TimeA;
            const double denominatorTimeA = r1TimeDerivative - r12TimeA;
            const double numeratorTimeB = r2TimeDerivative + r12TimeB;
            const double denominatorTimeB = r2TimeDerivative - r12TimeB;

            gradient.timeA += coefficient * (
                numeratorTimeA / numerator - denominatorTimeA / denominator);
            gradient.timeB += coefficient * (
                numeratorTimeB / numerator - denominatorTimeB / denominator);
        };

        addBodyGradient(sun_, true);
        for (const Body& body : otherBodies_) {
            addBodyGradient(body, false);
        }*/
        return gradient;
    };

    const double t1 = solution.transmitTdb.secondsFromJ2000();
    const double t2 = solution.bounceTdb.secondsFromJ2000();
    const double t3 = solution.receiveTdb.secondsFromJ2000();

    const auto r2 = spacecraft_.barycentricPosition(t2, spice_);
    const auto v2 = spacecraft_.barycentricVelocity(t2, spice_);
    const auto r3 = stationTransformer_.barycentric(receiver, t3);

    // Нахождение dt2/dbeta = (dt2/dbetaj)j=0...5
    // t2 + L(t2, r2, t3, r3) = t3 =>
    // dt2/dbetaj + dL/dt2*dt2/dbetaj + dL/dr2*(v2*dt2/dbetaj + dr2/dbetaj) = 0
    // => dt2/dbetaj = -dL/dr2*dr2/dbetaj / (1 + dL/dt2 + dL/dr2*v2)

    const auto downGradient = differentiateLeg(t2, r2, t3, r3);
    const auto spacecraftPartials = spacecraft_.relativePositionPartials(t2);

    // (1 + dL/dt2 + dL/dr2*v2)
    const double downDenominator =
        1.0 + downGradient.timeA +
        downGradient.positionA[0] * v2[0] +
        downGradient.positionA[1] * v2[1] +
        downGradient.positionA[2] * v2[2];
    if (!std::isfinite(downDenominator) ||
        std::abs(downDenominator) < 1.0e-12) {
        throw std::runtime_error("Singular downlink Light-Time partial denominator");
    }

    RoundTripPartials result;
    for (int parameter = 0; parameter < 6; ++parameter) {
        // dL/dr2*dr2/dbetaj
        const double directPositionPartial =
            downGradient.positionA[0] * spacecraftPartials[parameter] +
            downGradient.positionA[1] * spacecraftPartials[6 + parameter] +
            downGradient.positionA[2] * spacecraftPartials[12 + parameter];
        result.bounceTdbSecPerBeta[parameter] =
            -directPositionPartial / downDenominator;
    }

    // Нахождение dt1/dbeta
    const auto r1 = stationTransformer_.barycentric(transmitter, t1);
    const auto r2ForUp = spacecraft_.barycentricPosition(t2, spice_);    
    const auto upGradient = differentiateLeg(t1, r1, t2, r2ForUp);

    // Нахождение скорости станции через центральную разность
    constexpr double stationVelocityStepSec = 0.5;
    const auto stationBefore = stationTransformer_.barycentric(
        transmitter, t1 - stationVelocityStepSec);
    const auto stationAfter = stationTransformer_.barycentric(
        transmitter, t1 + stationVelocityStepSec);
    const std::array<double, 3> transmitterVelocity = {
        (stationAfter[0] - stationBefore[0]) /
            (2.0 * stationVelocityStepSec),
        (stationAfter[1] - stationBefore[1]) /
            (2.0 * stationVelocityStepSec),
        (stationAfter[2] - stationBefore[2]) /
            (2.0 * stationVelocityStepSec)
    };

    const double upDenominator =
        1.0 + upGradient.timeA +
        upGradient.positionA[0] * transmitterVelocity[0] +
        upGradient.positionA[1] * transmitterVelocity[1] +
        upGradient.positionA[2] * transmitterVelocity[2];
    if (!std::isfinite(upDenominator) ||
        std::abs(upDenominator) < 1.0e-12) {
        throw std::runtime_error("Singular uplink Light-Time partial denominator");
    }

    const double factorBounce =
        1.0 - upGradient.timeB -
        upGradient.positionB[0] * v2[0] -
        upGradient.positionB[1] * v2[1] -
        upGradient.positionB[2] * v2[2];

    for (int parameter = 0; parameter < 6; ++parameter) {
        const double directPositionPartial =
            upGradient.positionB[0] * spacecraftPartials[parameter] +
            upGradient.positionB[1] * spacecraftPartials[6 + parameter] +
            upGradient.positionB[2] * spacecraftPartials[12 + parameter];
        result.transmitTdbSecPerBeta[parameter] =
            (factorBounce *
                 result.bounceTdbSecPerBeta[parameter] -
             directPositionPartial) / upDenominator;
    }

    return result;
}

} // namespace lt