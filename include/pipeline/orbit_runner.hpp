#pragma once

#include <array>
#include <string>

namespace pipeline {

// Initial state: [x,y,z] in km and [vx,vy,vz] in km/s.
int readInitialStateFromBsp(std::array<double, 6>& initialStateKmKmSec);

int runOrbit(const std::string& outputFile,
             const std::array<double, 6>& initialStateKmKmSec);

} // namespace pipeline
