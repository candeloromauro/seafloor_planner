#pragma once

#include "offline/planning_regions.hpp"

namespace offline::terrain {
struct PointXY {
    double x, y;
};
struct Strip {
    int lane;              // Equal lane IDs can have several disjoint survey intervals.
    PointXY start, finish; // Metres relative to the north-west raster corner.
    double length_m;
};
struct StripPattern {
    int piece, parent; // Zero denotes the global comparison, not a planning region.
    double heading_deg, spacing_m, min_length_m;
    int usable_lanes = 0;
    std::vector<Strip> strips;
};

// Compare global and regional straight passes on IDENTICAL planning support.
// Bounds include the pixel edges. No bridges, turns, acquisition footprints,
// or knoll-specific patterns are implied by this inventory.
std::vector<StripPattern> make_survey_strips(const PlanningRegions &, double cell_m,
                                             const CleanupSettings &);
} // namespace offline::terrain
