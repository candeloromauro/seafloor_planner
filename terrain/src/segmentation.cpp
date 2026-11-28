#include "offline/segmentation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>

namespace offline::terrain {

Grid eroded_support(const Grid& dem, int border) {
    validate(dem);
    if (border < 0 || border > 10000) throw std::invalid_argument("Invalid support border width");
    Grid result(dem.rows, dem.cols, 0);
    // Separable square erosion avoids a quadratic loop over the border width.
    Grid horizontal(dem.rows, dem.cols, 0);
    for (int r = 0; r < dem.rows; ++r) {
        int run = 0;
        for (int c = 0; c < dem.cols; ++c) {
            run = std::isfinite(dem(r, c)) ? run + 1 : 0;
            if (run >= 2 * border + 1) horizontal(r, c - border) = 1;
        }
    }
    for (int c = 0; c < dem.cols; ++c) {
        int run = 0;
        for (int r = 0; r < dem.rows; ++r) {
            run = horizontal(r, c) ? run + 1 : 0;
            if (run >= 2 * border + 1) result(r - border, c) = 1;
        }
    }
    return result;
}

Grid superpixel_consensus(const Grid& policy, const Labels& labels, double minimum_fraction) {
    validate(policy);
    validate(labels);
    if (policy.rows != labels.rows || policy.cols != labels.cols || !std::isfinite(minimum_fraction) ||
        minimum_fraction < 0 || minimum_fraction > 1) throw std::invalid_argument("Invalid consensus inputs");
    std::map<int, std::array<std::size_t, 5>> counts;
    for (std::size_t i = 0; i < policy.values.size(); ++i) {
        const float value = policy.values[i];
        if (!std::isfinite(value) || value < 0 || value > 4 || std::floor(value) != value)
            throw std::invalid_argument("Policy must contain integer classes 0..4");
        if (labels.values[i]) ++counts[labels.values[i]][static_cast<int>(value)];
    }
    std::map<int, int> replacement;
    for (const auto& entry : counts) {
        const auto& n = entry.second;
        std::size_t total = n[0];
        int majority = 1;
        for (int c = 1; c <= 4; ++c) { total += n[c]; if (n[c] > n[majority]) majority = c; }
        if (n[majority] && static_cast<double>(n[majority]) / total >= minimum_fraction)
            replacement[entry.first] = majority;
    }
    Grid result = policy;
    for (std::size_t i = 0; i < policy.values.size(); ++i) {
        const auto found = replacement.find(labels.values[i]);
        // Consensus changes classes only on existing policy support. A broader
        // superpixel mask must not invent surveyed terrain in nodata cells.
        if (policy.values[i] > 0 && found != replacement.end()) result.values[i] = found->second;
    }
    return result;
}

SegmentationResult segment_terrain(const Grid& dem, const Features& features, double cell, const PolicySettings& policy, const SegmentationSettings& settings) {
    validate(dem);
    validate(settings, cell);
    auto slic = masked_slic(features, cell, settings);
    if (slic.rows != dem.rows || slic.cols != dem.cols) throw std::invalid_argument("DEM and features differ in shape");
    auto supported = slic;
    auto mask = eroded_support(dem, settings.border_crop_cells);
    if (std::none_of(mask.values.begin(), mask.values.end(), [](float v) { return v > 0; }))
        throw std::invalid_argument("Border crop removes all terrain support; reduce border_crop_cells");
    auto cropped = features;
    for (auto* grid : {&cropped.slope, &cropped.vrm, &cropped.bpi}) {
        validate(*grid);
        if (grid->rows != dem.rows || grid->cols != dem.cols) throw std::invalid_argument("Policy feature shape differs");
        for (std::size_t i = 0; i < mask.values.size(); ++i) if (!mask.values[i]) grid->values[i] = nodata;
    }
    for (std::size_t i = 0; i < mask.values.size(); ++i) if (!mask.values[i]) supported.values[i] = 0;
    // Recompute BPI sigma on the same cropped support as Python's macro runner.
    // The earlier feature-only policy is a different diagnostic, not this layer.
    auto classes = classify_policy(cropped, policy);
    auto consensus = superpixel_consensus(classes.raw, supported, settings.consensus_fraction);
    auto final = policy_mode_filter(consensus, policy.mode_size_cells);
    for (std::size_t i = 0; i < mask.values.size(); ++i) if (!mask.values[i]) final.values[i] = 0;
    return {std::move(slic), std::move(supported), std::move(mask), std::move(classes.raw),
            std::move(consensus), std::move(final), classes.bpi_sigma_m};
}

} // namespace offline::terrain
