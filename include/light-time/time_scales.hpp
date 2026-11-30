#pragma once

#include "JulianDate.hpp"
#include "spice.hpp"

namespace lt {

class TimeScales {
public:
    explicit TimeScales(const Spice& spice)
        : spice_(spice) {}

    // Прямые преобразования между TAI и TT выполняются средствами SOFA.
    JulianDate taiToTt(const JulianDate& tai) const;
    JulianDate ttToTai(const JulianDate& tt) const;

    // Преобразования между TT и TDB используют существующую реализацию SPICE.
    JulianDate ttToTdb(const JulianDate& tt) const;
    JulianDate tdbToTt(const JulianDate& tdb) const;

    // Составные преобразования через TT.
    JulianDate taiToTdb(const JulianDate& tai) const;
    JulianDate tdbToTai(const JulianDate& tdb) const;

private:
    const Spice& spice_;
};

}