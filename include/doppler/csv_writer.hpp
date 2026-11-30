#pragma once

#include "doppler/types.hpp"

#include <fstream>
#include <string>

namespace doppler {

class CsvWriter {
public:
    explicit CsvWriter(const std::string& fileName);
    void write(const ObservationResult& result);
    void check() const;

private:
    std::ofstream output_;
};

} // namespace doppler
