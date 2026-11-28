#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace offline::terrain {

inline constexpr float nodata = std::numeric_limits<float>::quiet_NaN();

// Row-major, north-up raster: columns increase east; rows increase south.
// NaN is the only internal nodata representation. Elevations are metres, positive up.
struct Grid {
    int rows = 0;
    int cols = 0;
    std::vector<float> values;

    Grid() = default;
    Grid(int row_count, int col_count, float initial = nodata);
    std::size_t index(int row, int col) const;
    float& operator()(int row, int col) { return values[index(row, col)]; }
    float operator()(int row, int col) const { return values[index(row, col)]; }
};

struct FeatureSettings {
    double smooth_sigma_cells = 1.0;
    double curvature_sigma_m = 0.5;
    double vrm_window_m = 5.5;
    double bpi_local_scale_m = 5.0;
    double bpi_broad_scale_m = 25.0;
};

struct Features {
    Grid smoothed_dem;
    Grid slope;    // radians, nonnegative
    Grid aspect;   // uphill direction, radians counterclockwise from East
    Grid k1, k2;   // height-field Hessian eigenvalues [1/m], not exact surface curvatures
    Grid vrm;      // dispersion of unit surface normals, dimensionless
    Grid bpi;      // broad minus local Gaussian surface, metres
};

struct PolicySettings {
    double slope_flat_deg = 5.0;
    double slope_steep_deg = 15.0;
    double vrm_steep = 0.06;
    std::optional<double> bpi_sigma;
    double bpi_sigma_mult = 1.0;
    double ridge_min_slope_deg = 3.0;
    double vrm_min_slope_deg = 7.0;
    int mode_size_cells = 3;
};

enum class PolicyClass : std::uint8_t {
    nodata = 0, flat = 1, gentle = 2, steep = 3, ridge_valley = 4
};

struct PolicyResult {
    Grid raw;
    Grid filtered;
    double bpi_sigma_m = 0.0;
};

void validate(const Grid& grid);
void validate(const FeatureSettings& settings, double cell_m);
void validate(const PolicySettings& settings);
int vrm_window_cells(double window_m, double cell_m);
Features extract_features(const Grid& dem, double cell_m, const FeatureSettings& settings);
// 1 = boundary-dependent, 0 = fully supported footprint, NaN = outside DEM.
Grid curvature_boundary_affected(const Grid& dem, double cell_m, const FeatureSettings& settings);
PolicyResult classify_policy(const Features& features, const PolicySettings& settings);
Grid policy_mode_filter(const Grid& policy, int size);

} // namespace offline::terrain
