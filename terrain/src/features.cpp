#include "offline/terrain.hpp"
#include "filters.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace offline::terrain {

int vrm_window_cells(double window_m, double cell_m) {
    if (!std::isfinite(window_m) || !std::isfinite(cell_m) || window_m <= 0 || cell_m <= 0)
        throw std::invalid_argument("VRM window and cell size must be finite and positive");
    const double cells = window_m / cell_m;
    if (!std::isfinite(cells) || cells > 4095)
        throw std::invalid_argument("VRM window exceeds the 4095-cell implementation limit");
    // Odd neighbours are two cells apart; an exact tie chooses the smaller one.
    const int lower = std::max(1, 2 * static_cast<int>(std::floor((cells - 1) / 2)) + 1);
    return cells - lower <= lower + 2 - cells ? lower : lower + 2;
}

void validate(const FeatureSettings& settings, double cell_m) {
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    if (!positive(cell_m) || !std::isfinite(settings.smooth_sigma_cells) ||
        settings.smooth_sigma_cells < 0 || !positive(settings.curvature_sigma_m) ||
        !positive(settings.bpi_local_scale_m) || !positive(settings.bpi_broad_scale_m) ||
        settings.bpi_broad_scale_m <= settings.bpi_local_scale_m)
        throw std::invalid_argument("Invalid feature scales: require finite positive scales, broad > local");
    for (double sigma : {settings.smooth_sigma_cells, settings.curvature_sigma_m / cell_m,
                            settings.bpi_broad_scale_m / cell_m}) {
        if (!std::isfinite(sigma) || sigma > 10000)
            throw std::invalid_argument("Gaussian scale exceeds the 10000-cell implementation limit");
    }
    (void)vrm_window_cells(settings.vrm_window_m, cell_m);
}

Features extract_features(const Grid& dem, double cell_m, const FeatureSettings& settings) {
    validate(dem);
    validate(settings, cell_m);
    using namespace detail;

    // Nodata is filled only in a working surface. Every exported feature is
    // masked again below; filling must never invent new surveyed AOI support.
    Grid surface = gaussian(fill_nearest(dem), settings.smooth_sigma_cells,
                            Boundary::reflect, true);
    Features result{surface, Grid(dem.rows, dem.cols), Grid(dem.rows, dem.cols),
                    Grid(dem.rows, dem.cols), Grid(dem.rows, dem.cols),
                    Grid(dem.rows, dem.cols), Grid(dem.rows, dem.cols)};

    const std::vector<double> derivative{-1, 0, 1}, average{1, 2, 1};
    Grid dx = correlate_axis(correlate_axis(surface, derivative, 1, Boundary::nearest),
                                average, 0, Boundary::nearest);
    Grid dy = correlate_axis(correlate_axis(surface, derivative, 0, Boundary::nearest),
                                average, 1, Boundary::nearest);
    Grid nx(dem.rows, dem.cols), ny(dem.rows, dem.cols), nz(dem.rows, dem.cols);
    for (std::size_t i = 0; i < dem.values.size(); ++i) {
        dx.values[i] /= static_cast<float>(8 * cell_m);
        dy.values[i] /= static_cast<float>(8 * cell_m);
        const float x = dx.values[i], y = dy.values[i];
        result.slope.values[i] = std::atan(std::hypot(x, y));
        // Array rows point south. Reflect only the aspect; slope and dispersion
        // are invariant to this coordinate reflection.
        result.aspect.values[i] = -std::atan2(y, x);
        const float length = std::sqrt(x * x + y * y + 1.0f) + 1e-9f;
        nx.values[i] = -x / length;
        ny.values[i] = -y / length;
        nz.values[i] = 1.0f / length;
    }

    // Reflect rather than invent an elevation-zero wall outside the raster.
    // The Hessian is differentiated on the pixel grid, then converted to 1/m.
    // These height-field bending cues are not exact principal surface curvatures.
    const Grid curvature_surface = gaussian(surface, settings.curvature_sigma_m / cell_m, Boundary::reflect);
    const Grid row_gradient = gradient(curvature_surface, 0);
    const Grid hrr = gradient(row_gradient, 0);
    const Grid hrc = gradient(row_gradient, 1);
    const Grid hcc = gradient(gradient(curvature_surface, 1), 1);
    for (std::size_t i = 0; i < dem.values.size(); ++i) {
        const double cell_squared = cell_m * cell_m;
        const double a = hrr.values[i] / cell_squared;
        const double b = hrc.values[i] / cell_squared;
        const double c = hcc.values[i] / cell_squared;
        const double mean = (a + c) / 2;
        const double delta = std::sqrt(b * b + ((a - c) / 2) * ((a - c) / 2));
        result.k1.values[i] = static_cast<float>(mean + delta);
        result.k2.values[i] = static_cast<float>(mean - delta);
    }

    const int window = vrm_window_cells(settings.vrm_window_m, cell_m);
    // box_mean average vectors (averaging of components / n_vectors)
    const Grid sx = box_mean(nx, window), sy = box_mean(ny, window), sz = box_mean(nz, window);
    const Grid coarse = gaussian(surface, settings.bpi_broad_scale_m / cell_m, Boundary::reflect);
    const Grid fine = gaussian(surface, settings.bpi_local_scale_m / cell_m, Boundary::reflect);
    for (std::size_t i = 0; i < dem.values.size(); ++i) {
        const float x = sx.values[i], y = sy.values[i], z = sz.values[i];
        result.vrm.values[i] = 1.0f - std::sqrt(x * x + y * y + z * z);
        result.bpi.values[i] = coarse.values[i] - fine.values[i];
    }
    for (Grid* grid : {&result.smoothed_dem, &result.slope, &result.aspect, &result.k1, &result.k2, &result.vrm, &result.bpi})
        for (std::size_t i = 0; i < dem.values.size(); ++i)
            if (!std::isfinite(dem.values[i])) grid->values[i] = nodata;
    return result;
}

Grid curvature_boundary_affected(const Grid& dem, double cell_m, const FeatureSettings& settings) {
    validate(dem);
    validate(settings, cell_m);
    const int radius = static_cast<int>(4 * settings.smooth_sigma_cells + 0.5) +
                       static_cast<int>(4 * settings.curvature_sigma_m / cell_m + 0.5) + 2;
    // A summed-area table answers whether each conservative square footprint
    // contains unsupported samples. A footprint extending beyond the rectangular
    // raster is boundary-dependent too, even if every stored pixel is finite.
    const auto stride = static_cast<std::size_t>(dem.cols) + 1;
    std::vector<std::size_t> invalid((static_cast<std::size_t>(dem.rows) + 1) * stride, 0);
    for (int row = 0; row < dem.rows; ++row) {
        std::size_t row_count = 0;
        for (int col = 0; col < dem.cols; ++col) {
            row_count += !std::isfinite(dem(row, col));
            invalid[(row + 1) * stride + col + 1] = invalid[row * stride + col + 1] + row_count;
        }
    }
    Grid affected(dem.rows, dem.cols);
    for (int row = 0; row < dem.rows; ++row) {
        for (int col = 0; col < dem.cols; ++col) {
            if (!std::isfinite(dem(row, col))) continue;
            if (row < radius || col < radius || row + radius >= dem.rows || col + radius >= dem.cols) {
                affected(row, col) = 1;
                continue;
            }
            const auto top = static_cast<std::size_t>(row - radius);
            const auto bottom = static_cast<std::size_t>(row + radius + 1);
            const auto left = static_cast<std::size_t>(col - radius);
            const auto right = static_cast<std::size_t>(col + radius + 1);
            const auto count = (invalid[bottom * stride + right] - invalid[top * stride + right]) -
                               (invalid[bottom * stride + left] - invalid[top * stride + left]);
            affected(row, col) = count > 0 ? 1 : 0;
        }
    }
    return affected;
}

} // namespace offline::terrain
