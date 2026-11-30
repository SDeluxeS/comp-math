#pragma once

namespace pipeline::project_paths {


inline constexpr char kMetaKernel[] = "kernels/meta.tm";
inline constexpr char kEopFile[] = "kernels/eop2.txt";
inline constexpr char kStationFile[] = "kernels/stations_19jul2013.txt";
inline constexpr char kLightTimeReference[] = "kernels/lt_4.txt";
inline constexpr char kObservationFile[] = "kernels/obs_4.txt";
inline constexpr char kRampFile[] = "kernels/ramps_4.txt";

inline constexpr char kMercuryGravityFile[] = "kernels/HgM009.sha";

inline constexpr char kSpacecraftFile[] = "results/orbit_diff.txt";
inline constexpr char kLightTimeOutput[] = "results/light_time.txt";
inline constexpr char kDopplerOutput[] = "results/ramped_doppler.csv";

} // namespace pipeline::project_paths
