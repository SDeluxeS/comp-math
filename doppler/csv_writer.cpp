#include "doppler/csv_writer.hpp"
#include "doppler/frequency.hpp"

#include <filesystem>
#include <iomanip>
#include <stdexcept>

namespace doppler {
namespace {

void writeDateParts(std::ostream& output, const lt::JulianDate& date) {
    const lt::SofaDate parts = date.sofaParts();
    output << std::setprecision(17) << parts[0] << ',' << parts[1];
}

void writeCsvHeader(std::ostream& output) {
    output
        << "source_line,JD1_TAI,JD2_TAI,data_type_id,Tc_s,dsn_id_recv,"
        << "dsn_id_trans,REF_FREQ_Hz,M2R,f_REF_Hz,OBS_Hz,"
        << "t3s_JD1_TAI,t3s_JD2_TAI,"
        << "t3e_JD1_TAI,t3e_JD2_TAI,t1s_JD1_TAI,t1s_JD2_TAI,"
        << "t1e_JD1_TAI,t1e_JD2_TAI,Tc_prime_s,ramps_used,"
        << "transmitted_integral_cycles,MODEL_Hz,OBS_minus_MODEL_Hz,"
        << "rho_start_s,rho_end_s,rho_end_minus_start_s\n";
}

} // namespace

CsvWriter::CsvWriter(const std::string& fileName) {
    const std::filesystem::path outputPath(fileName);
    if (!outputPath.parent_path().empty()) {
        std::filesystem::create_directories(outputPath.parent_path());
    }

    output_.open(fileName);
    if (!output_.is_open()) {
        throw std::runtime_error(
            "Не удалось создать файл результатов: " + fileName);
    }
    writeCsvHeader(output_);
}

void CsvWriter::write(const ObservationResult& result) {
    const Observation& observation = result.observation;

    output_ << std::setprecision(17)
            << observation.lineNumber << ',';
    writeDateParts(output_, observation.timeTagTai);

    output_ << ',' << observation.dataTypeId << ','
            << observation.countTimeSec << ','
            << observation.receiverDsn << ','
            << observation.transmitterDsn << ','
            << referenceFrequencyFieldHz(observation) << ','
            << kM2R << ','
            << receiverReferenceFrequencyHz(observation) << ','
            << result.observedHz << ',';

    writeDateParts(output_, result.t3StartTai);
    output_ << ',';
    writeDateParts(output_, result.t3EndTai);
    output_ << ',';
    writeDateParts(output_, result.t1StartTai);
    output_ << ',';
    writeDateParts(output_, result.t1EndTai);

    output_ << ',' << result.transmissionWidthSec
            << ',' << result.integration.rampsUsed
            << ',' << result.integration.integralCycles
            << ',' << result.modelHz
            << ',' << result.observedHz - result.modelHz
            << ',' << result.rhoStartSec
            << ',' << result.rhoEndSec
            << ',' << (result.rhoEndSec - result.rhoStartSec)
            << '\n';
}

void CsvWriter::check() const {
    if (!output_) {
        throw std::runtime_error(
            "Ошибка записи файла результатов ramped Doppler");
    }
}

} // namespace doppler
