#pragma once

#include "doppler/types.hpp"

#include <string>
#include <vector>

namespace doppler {

std::vector<Observation> readObservations(const std::string& fileName);
RampTable readRampTable(const std::string& fileName);

} // namespace doppler
