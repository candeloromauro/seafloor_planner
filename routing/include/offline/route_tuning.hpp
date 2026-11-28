#pragma once
#include "offline/tuning.hpp"

namespace offline::route {
// Finite search, not vehicle limits. The exact fallback cannot exceed its compiled memory ceiling.
struct RouteTuning {
    double fragment_gap_spacings = 1;
    double clipping_min_half_length_m = 1000;
    int seed_improvement_passes = 10;
    int exact_fallback_max_strips = 12;
    double via_edge_clearance_radii = 3;
    double biarc_max_length_chords = 10;
    double biarc_lateral_offset_chords = 0.5;

    template <class Field> void fields(Field field) {
        field("fragment_gap_spacings", fragment_gap_spacings, 0, 100);
        field("clipping_min_half_length_m", clipping_min_half_length_m, 0, 1000000);
        field("seed_improvement_passes", seed_improvement_passes, 0, 100);
        field("exact_fallback_max_strips", exact_fallback_max_strips, 0, 12);
        field("via_edge_clearance_radii", via_edge_clearance_radii, 0, 100);
        field("biarc_max_length_chords", biarc_max_length_chords, 1, 1000);
        field("biarc_lateral_offset_chords", biarc_lateral_offset_chords, 0, 100);
    }
    void check_relations() const {}
};
} // namespace offline::route
