#pragma once

#include "offline/terrain_io.hpp"

namespace offline::terrain {

// Raster preparation is deliberately separate from terrain classification.
// A finite source value is not proof of a measured sounding: the operator must
// supply an AOI when the source grid contains an extrapolated frame.
struct PreparationSettings {
    double cell_m = 0.5;
    std::string target_crs;
    std::string source_crs; // Empty means use the raster metadata, not guess.
    std::filesystem::path aoi_file;
    std::string aoi_crs;    // Explicit, including for legacy projected GeoJSON.
    std::string resampling = "median";
    double fill_holes_max_area_m2 = 0;
    std::size_t max_output_cells = 2000000;
    std::string source_json;
};

struct PreparedDem {
    Raster analysis;
    Grid context;       // Full resampled map, for display only outside the AOI.
    Grid aoi_mask;      // 1 inside the polygon; does not certify measurements.
    Grid filled_mask;   // 1 only where a small enclosed hole was interpolated.
    std::string provenance_json;
};

PreparationSettings read_preparation_settings(const std::filesystem::path& path);
PreparedDem prepare_dem(const std::filesystem::path& input, const PreparationSettings& settings);

// Fill only four-connected holes enclosed by finite data inside the AOI.
// Nearest-neighbour values are diagnostic interpolation, not new observations.
Grid fill_enclosed_holes(Grid& dem, const Grid& aoi, double cell_m, double max_area_m2);

} // namespace offline::terrain
