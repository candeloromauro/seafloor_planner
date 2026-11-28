#pragma once

#include "offline/planning_regions.hpp"

namespace offline::terrain {

// Physical distances are explicit: none depend on the name or coordinates of a map.
// An unset prominence or descent limit is resolved from the masked DEM.
struct KnollSettings {
    double min_radius_m = 4.5, max_radius_m = 12, size_relax = 2.5;
    double seed_separation_m = 3.95, prominence_window_m = 30;
    double prominence_floor_m = 0, level_step_m = 0.5, clearance_m = 0;
    double relief_ratio_min = 0.75, max_axis_ratio = 2.6, min_roundness = 0.3;
    std::optional<double> prominence_min_m, descent_max_m;
    std::vector<int> allowed_classes{3, 4};
    ReliefTuning statistics;
    ExpansionTuning expansion;
    RankingTuning ranking;
};

struct KnollBase {
    std::vector<int> cells; // Flat row-major indices; overlap between candidates is allowed.
    double row = 0, col = 0, height_m = 0, radius_m = 0, roundness = 0;
    double major_m = 0, minor_m = 0, angle_deg = 0;
    std::optional<double> axis_ratio;
};

struct KnollCandidate {
    int seed = 0, owner = 0, cls = 0, levels = 0;
    double peak_m = 0;
    std::optional<double> prominence_m, score;
    std::string reason, descent_stop; // "selected" and "near_duplicate" are distinct final outcomes.
    KnollBase core;
    std::vector<int> buffered_cells;
    double buffered_radius_m = 0;
};

struct KnollResult {
    double prominence_min_m = 0, descent_max_m = 0;
    std::vector<KnollCandidate> candidates; // Plateau discovery order, including rejections.
};

// analysis is border-cropped; the seed context may extend beyond it. The AOI
// limits proposals, and no exterior height participates in a base measurement.
KnollResult detect_knolls(const Grid &analysis, const Grid &seed_context, const Grid &aoi,
                          const Labels &planning, const std::vector<RegionSummary> &regions,
                          double cell_m, const KnollSettings &);

} // namespace offline::terrain
