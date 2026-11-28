#pragma once

#include "offline/segmentation.hpp"
#include <array>

namespace offline::terrain {

// All distances in metres, all areas in square metres. Swath here controls
// track spacing, not superpixel size. It is a mission input, not a route.
struct CleanupSettings {
    int smooth_radius_cells = 2, min_lines = 2;
    double swath_m = 3, altitude_m = 2, min_altitude_m = 1.5, max_tilt_deg = 30;
    double min_line_length_m = 5.5, margin_m = 0; // Each side of the cross-track projected span.
    bool split_complex = true, prune_arms = true;
    std::vector<int> split_classes{3};
    double split_area_m2 = 2500, child_area_m2 = 200, side_fraction = 0.2;
    double split_quantile = 35, min_abs_bpi_m = 0.5;
    std::optional<double> split_range_m, arm_width_m, arm_area_m2;
    double core_fraction = 0.1;
    int arm_passes = 2;
    CleanupTuning tuning;
    // Indexed by class ID minus one: flat, gentle, steep, ridge/valley.
    std::array<ClassPolicy, 4> class_policy{{
        {0.80, 0, 0, false, 5}, {0.75, 0, 0, false, 10},
        {0.65, 90, 0.3, true, 0}, {0.60, 90, 0.3, true, 0}
    }};
};

struct RegionSummary {
    int id, cls;
    double area_m2, heading_deg, spacing_m, altitude_m, tilt_deg;
    double slope_deg, vrm, bpi_m;
    double width_m, length_m, required_width_m, required_length_m;
    int line_count;
    bool feasible;
    int components; // Eight-connected pieces sharing this ID.
};

struct PlanningRegions {
    Labels terrain, planning,
        pieces; // Each piece has edge-connected cells and exactly one planning parent.
    std::vector<RegionSummary> terrain_rows, planning_rows, piece_rows;
    std::map<int, int> piece_parent;
    int islands = 0, absorbed = 0, split_children = 0, pruned_arms = 0;
};

PlanningRegions clean_regions(const MergeResult &, const Features &, double cell_m,
                              const MergeSettings &, const CleanupSettings &);

} // namespace offline::terrain
