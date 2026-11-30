#pragma once

#include <string>

namespace pipeline {

int runRampedDoppler(
    const std::string& observationFile,
    const std::string& rampFile,
    const std::string& spacecraftFile,
    const std::string& outputFile,
    const std::string& metaKernel,
    const std::string& eopFile,
    const std::string& stationFile
);

} // namespace pipeline
