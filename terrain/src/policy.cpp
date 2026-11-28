#include "offline/terrain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace offline::terrain {

void validate(const PolicySettings& s) {
    for (double value : {s.slope_flat_deg, s.slope_steep_deg, s.vrm_steep,
                         s.bpi_sigma_mult, s.ridge_min_slope_deg,
                         s.vrm_min_slope_deg})
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("Policy thresholds must be finite and nonnegative");
    if (s.slope_flat_deg > s.slope_steep_deg || s.slope_steep_deg > 90 ||
        s.ridge_min_slope_deg > 90 || s.vrm_min_slope_deg > 90 || s.vrm_steep > 1 ||
        (s.bpi_sigma && (!std::isfinite(*s.bpi_sigma) || *s.bpi_sigma < 0)) ||
        s.mode_size_cells < 0 || s.mode_size_cells > 255)
        throw std::invalid_argument("Policy thresholds or mode-filter size are out of range");
}

Grid policy_mode_filter(const Grid& policy, int size) {
    validate(policy);
    if (size < 0 || size > 255)
        throw std::invalid_argument("Policy mode size must be between 0 and 255 cells");
    for (float value : policy.values)
        if (!std::isfinite(value) || value < 0 || value > 4 || std::floor(value) != value)
            throw std::invalid_argument("Policy raster must contain integer classes 0 through 4");
    if (size <= 1) return policy;
    Grid result(policy.rows, policy.cols, 0);
    for (int row = 0; row < policy.rows; ++row) {
        for (int col = 0; col < policy.cols; ++col) {
            if (policy(row, col) == 0) continue;
            std::array<int, 5> counts{};
            for (int r = row - size / 2; r < row - size / 2 + size; ++r)
                for (int c = col - size / 2; c < col - size / 2 + size; ++c)
                    ++counts[static_cast<int>(policy(std::clamp(r, 0, policy.rows - 1), std::clamp(c, 0, policy.cols - 1)))];
            // Ignore nodata votes; ties retain the lowest class, as np.unique
            // followed by argmax does. Never grow a class into an input zero.
            int winner = 1;
            for (int cls = 2; cls <= 4; ++cls)
                if (counts[cls] > counts[winner]) winner = cls;
            result(row, col) = static_cast<float>(winner);
        }
    }
    return result;
}

PolicyResult classify_policy(const Features& features, const PolicySettings& settings) {
    validate(settings);
    validate(features.slope);
    for (const Grid* grid : {&features.vrm, &features.bpi}) {
        validate(*grid);
        if (grid->rows != features.slope.rows || grid->cols != features.slope.cols)
            throw std::invalid_argument("Policy feature rasters are not aligned");
    }
    const auto valid = [&](std::size_t i) {
        return std::isfinite(features.slope.values[i]) && std::isfinite(features.vrm.values[i]) && std::isfinite(features.bpi.values[i]);
    };
    double sum = 0.0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < features.bpi.values.size(); ++i)
        if (valid(i)) { sum += features.bpi.values[i]; ++count; }
    const double mean = count ? sum / count : 0;
    double squared_error = 0.0;
    for (std::size_t i = 0; i < features.bpi.values.size(); ++i)
        if (valid(i)) {
            const double delta = features.bpi.values[i] - mean;
            squared_error += delta * delta;
        }
    PolicyResult result;
    result.bpi_sigma_m = settings.bpi_sigma.value_or(count ? std::sqrt(squared_error / count) : 0);
    const double threshold = settings.bpi_sigma_mult * result.bpi_sigma_m;
    result.raw = Grid(features.slope.rows, features.slope.cols, 0);

    for (std::size_t i = 0; i < result.raw.values.size(); ++i) {
        if (!valid(i)) continue;
        const float slope_deg = features.slope.values[i] * static_cast<float>(180.0 / std::acos(-1.0));
        const float vrm = features.vrm.values[i], bpi = features.bpi.values[i];
        // NumPy compares a float32 feature array with a scalar after converting
        // that scalar to the array dtype. Keep the same gate at rounded ties.
        const bool steep = slope_deg > static_cast<float>(settings.slope_steep_deg) ||
                           (vrm > static_cast<float>(settings.vrm_steep) &&
                            slope_deg >= static_cast<float>(settings.vrm_min_slope_deg));
        const bool ridge = threshold > 0 && std::abs(bpi) >= static_cast<float>(threshold) &&
                           slope_deg >= static_cast<float>(settings.ridge_min_slope_deg);

        // Flat is the low-slope default; it does not imply low roughness.
        // Ridge/Valley and Steep can still override this initial slope class.
        PolicyClass cls = slope_deg <= static_cast<float>(settings.slope_flat_deg) ?
                          PolicyClass::flat : PolicyClass::gentle;
        if (ridge) cls = PolicyClass::ridge_valley;
        if (steep) cls = PolicyClass::steep; // Steep takes priority over Ridge/Valley.
        result.raw.values[i] = static_cast<float>(cls);
    }
    result.filtered = policy_mode_filter(result.raw, settings.mode_size_cells);
    return result;
}

} // namespace offline::terrain
