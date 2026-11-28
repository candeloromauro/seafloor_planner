#pragma once
#include "offline/tuning.hpp"

namespace offline::terrain {
// Masked SLIC initialization, local search and connected-component sizing.
struct SlicTuning {
    int seed = 123;
    int initial_iterations = 5;
    int iterations = 10;
    int samples_per_centroid = 100;
    int minimum_patch_cells = 16;
    int minimum_centroids = 10;
    int minimum_cells_per_centroid = 2;
    int window_steps = 2;
    double min_component_factor = 0.5;
    double max_component_factor = 3;

    template <class Field> void fields(Field field) {
        field("seed", seed, 0, 2147483647);
        field("initial_iterations", initial_iterations, 1, 100);
        field("iterations", iterations, 1, 100);
        field("samples_per_centroid", samples_per_centroid, 1, 10000);
        field("minimum_patch_cells", minimum_patch_cells, 1, 1000000);
        field("minimum_centroids", minimum_centroids, 1, 10000);
        field("minimum_cells_per_centroid", minimum_cells_per_centroid, 1, 10000);
        field("window_steps", window_steps, 1, 16);
        field("min_component_factor", min_component_factor, 0, 100);
        field("max_component_factor", max_component_factor, 0.01, 100);
    }
    void check_relations() const {
        if (min_component_factor > max_component_factor)
            throw std::invalid_argument("SLIC component size factors are reversed");
    }
};

// Small-region absorption uses a class-change penalty relative to observed edge strengths.
struct MergeTuning {
    int absorption_passes = 5;
    double class_penalty_factor = 0.5;
    double penalty_percentile = 50;

    template <class Field> void fields(Field field) {
        field("absorption_passes", absorption_passes, 0, 100);
        field("class_penalty_factor", class_penalty_factor, 0, 100);
        field("penalty_percentile", penalty_percentile, 0, 100);
    }
    void check_relations() const {}
};

// Heading is axial: 0 follows slope, 90 follows contours. Tilt is capped by the vehicle limit.
struct ClassPolicy {
    double spacing_fraction = 0.8;
    double heading_offset_deg = 0;
    double altitude_reduction_m = 0;
    bool tilt_follows_slope = false;
    double fixed_tilt_deg = 5;

    template <class Field> void fields(Field field) {
        field("spacing_fraction", spacing_fraction, 0.001, 1);
        field("heading_offset_deg", heading_offset_deg, -90, 90);
        field("altitude_reduction_m", altitude_reduction_m, 0, 10000);
        field("tilt_follows_slope", tilt_follows_slope, 0, 1);
        field("fixed_tilt_deg", fixed_tilt_deg, 0, 90);
    }
    void check_relations() const {}
};

// Automatic rules used when a fixed BPI contrast, arm width or arm area is not supplied.
struct CleanupTuning {
    int infeasible_merge_passes = 8;
    double heading_slope_power = 2;
    double length_spacing_factor = 2;
    double contrast_floor_m = 5;
    double contrast_range_fraction = 0.75;
    double contrast_tail_percentile = 10;
    double arm_area_width_squared_factor = 0.5;
    int arm_minimum_lines = 2;
    bool protect_boundary_arms = true;
    bool prefer_same_class = true;

    template <class Field> void fields(Field field) {
        field("infeasible_merge_passes", infeasible_merge_passes, 0, 100);
        field("heading_slope_power", heading_slope_power, 0, 8);
        field("length_spacing_factor", length_spacing_factor, 0, 100);
        field("contrast_floor_m", contrast_floor_m, 0, 10000);
        field("contrast_range_fraction", contrast_range_fraction, 0, 10);
        field("contrast_tail_percentile", contrast_tail_percentile, 0, 49.9);
        field("arm_area_width_squared_factor", arm_area_width_squared_factor, 0, 100);
        field("arm_minimum_lines", arm_minimum_lines, 1, 10000);
        field("protect_boundary_arms", protect_boundary_arms, 0, 1);
        field("prefer_same_class", prefer_same_class, 0, 1);
    }
    void check_relations() const {}
};

// Statistics use fractions (0..1) of the supported DEM distribution.
struct ReliefTuning {
    double prominence_quantile = 0.75;
    double prominence_fraction = 0.25;
    double descent_prominence_factor = 10;
    double descent_quantile = 0.95;
    double elevation_tail_fraction = 0.02;
    double descent_floor_cells = 2;
    double height_floor_cells = 2;

    template <class Field> void fields(Field field) {
        field("prominence_quantile", prominence_quantile, 0, 1);
        field("prominence_fraction", prominence_fraction, 0, 10);
        field("descent_prominence_factor", descent_prominence_factor, 0, 1000);
        field("descent_quantile", descent_quantile, 0, 1);
        field("elevation_tail_fraction", elevation_tail_fraction, 0, 0.499);
        field("descent_floor_cells", descent_floor_cells, 0.01, 100);
        field("height_floor_cells", height_floor_cells, 0, 100);
    }
    void check_relations() const {}
};

// Fractions of the configured maximum or minimum radius before a sudden jump counts.
struct ExpansionTuning {
    double test_max_radius_fraction = 0.6;
    double previous_min_radius_fraction = 0.45;
    double near_max_radius_fraction = 0.9;
    double early_min_radius_fraction = 0.2;
    double area_jump_ratio = 2;
    double radius_jump_ratio = 1.45;

    template <class Field> void fields(Field field) {
        field("test_max_radius_fraction", test_max_radius_fraction, 0, 1);
        field("previous_min_radius_fraction", previous_min_radius_fraction, 0, 1);
        field("near_max_radius_fraction", near_max_radius_fraction, 0, 1);
        field("early_min_radius_fraction", early_min_radius_fraction, 0, 1);
        field("area_jump_ratio", area_jump_ratio, 1, 100);
        field("radius_jump_ratio", radius_jump_ratio, 1, 100);
    }
    void check_relations() const {
        if (near_max_radius_fraction < test_max_radius_fraction ||
            early_min_radius_fraction > previous_min_radius_fraction)
            throw std::invalid_argument("Inconsistent knoll expansion radius fractions");
    }
};

// Weights rank passing candidates; the duplicate distance is relative to the smaller buffered radius.
struct RankingTuning {
    double height_weight = 10;
    double prominence_weight = 2;
    double relief_ratio_weight = 2;
    double relief_ratio_cap = 3;
    double roundness_weight = 1;
    double elongation_penalty = 0.25;
    double duplicate_radius_fraction = 0.5;

    template <class Field> void fields(Field field) {
        field("height_weight", height_weight, 0, 10000);
        field("prominence_weight", prominence_weight, 0, 10000);
        field("relief_ratio_weight", relief_ratio_weight, 0, 10000);
        field("relief_ratio_cap", relief_ratio_cap, 0, 10000);
        field("roundness_weight", roundness_weight, 0, 10000);
        field("elongation_penalty", elongation_penalty, 0, 10000);
        field("duplicate_radius_fraction", duplicate_radius_fraction, 0, 10);
    }
    void check_relations() const {}
};

// Resolution floor on the local BPI scale in the optional physical-scale derivation.
struct ScaleTuning {
    double minimum_bpi_scale_cells = 2;

    template <class Field> void fields(Field field) {
        field("minimum_bpi_scale_cells", minimum_bpi_scale_cells, 1, 1000);
    }
    void check_relations() const {}
};
} // namespace offline::terrain
