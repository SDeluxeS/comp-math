#include "pipeline/doppler_runner.hpp"

#include "doppler/calculator.hpp"
#include "doppler/csv_writer.hpp"
#include "doppler/input_reader.hpp"
#include "doppler/statistics.hpp"

#include "light-time/model_context.hpp"

#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string>

namespace pipeline {

int runRampedDoppler(
    const std::string& observationFile,
    const std::string& rampFile,
    const std::string& spacecraftFile,
    const std::string& outputFile,
    const std::string& metaKernel,
    const std::string& eopFile,
    const std::string& stationFile) {
    try {
        const std::vector<doppler::Observation> observations =
            doppler::readObservations(observationFile);
        const doppler::RampTable rampsByStation =
            doppler::readRampTable(rampFile);

        std::cout << "Наблюдений data_type_id = 12: "
                  << observations.size() << '\n';

        const lt::LightTimeContext lightTimeModel(
            metaKernel,
            eopFile,
            stationFile,
            spacecraftFile,
            199,
            1.0,
            299792.458,
            1.0,
            1.0e-11);

        const doppler::CalculationContext context{
            rampsByStation,
            lightTimeModel
        };

        doppler::CsvWriter csvWriter(outputFile);
        doppler::DopplerStatistics statistics;

        for (std::size_t i = 0; i < observations.size(); ++i) {
            const doppler::ObservationLinearization calculation =
                doppler::calculateObservation(observations[i], context);
            const doppler::ObservationResult& result = calculation.result;

            csvWriter.write(result);
            statistics.add(result);

            const std::size_t processed = i + 1;
            if (processed % 1000 == 0 || processed == observations.size()) {
                std::cout << "\rОбработано наблюдений: " << processed
                          << " / " << observations.size() << std::flush;
            }
        }

        csvWriter.check();
        std::cout << "\n\nРезультаты записаны в: " << outputFile << '\n';
        statistics.print(std::cout);
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "\nERROR на этапе ramped Two-way Doppler: "
                  << error.what() << '\n';
        return 1;
    }
}

} // namespace pipeline
