#pragma once

#include "offline/terrain.hpp"
#include "offline/terrain_tuning.hpp"
#include <string>
#include <map>

namespace offline::terrain {

// Region IDs need integer storage: a float raster cannot represent every int32
// ID exactly. Zero is always outside the analysis support, never a region.
struct Labels {
    int rows = 0, cols = 0;
    std::vector<std::int32_t> values;
    Labels(int rows, int cols);
    std::size_t index(int row, int col) const;
    std::int32_t& operator()(int row, int col) { return values[index(row, col)]; }
    std::int32_t operator()(int row, int col) const { return values[index(row, col)]; }
};

struct SegmentationSettings {
    double swath_m = 3.0;
    double compactness = 30.0;
    std::vector<std::string> channels{"slope", "k1", "k2", "vrm", "bpi"};
    int border_crop_cells = 3;
    double consensus_fraction = 0.6;
    SlicTuning tuning;
};

struct SegmentationResult {
    Labels slic;               // Before optional border erosion.
    Labels supported_slic;     // Same IDs, restricted to the analysis support.
    Grid support;              // Binary: 1 inside, 0 outside.
    Grid policy_raw;           // Thresholds resolved on the cropped support.
    Grid policy_consensus;     // Majority snapping, before the mode filter.
    Grid policy_final;         // Mode filter followed by explicit support mask.
    double bpi_sigma_m = 0.0;
};

struct MergeSettings {
    double area_cap_m2 = 10000;
    double min_area_m2 = 25;
    double min_area_floor_m2 = 0;
    double boundary_percentile = 98;
    MergeTuning tuning;
};

struct MergeResult {
    Labels labels; // Initial graph merge, before geometric planning cleanup.
    std::map<int, int> classes;
    int absorbed_small_regions = 0;
};

void validate(const Labels& labels);
void validate(const SegmentationSettings& settings, double cell_m);
Labels masked_slic(const Features& features, double cell_m, const SegmentationSettings& settings);
Grid eroded_support(const Grid& dem, int border_cells);
Grid superpixel_consensus(const Grid& policy, const Labels& labels, double minimum_fraction);
SegmentationResult segment_terrain(const Grid& dem, const Features& features, double cell_m,
                                   const PolicySettings& policy, const SegmentationSettings& settings);
void validate(const MergeSettings& settings, double cell_m);
MergeResult merge_superpixels(const Labels& labels, const Grid& policy, const Grid& slope,
                              double cell_m, const MergeSettings& settings);

} // namespace offline::terrain
