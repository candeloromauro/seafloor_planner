#include "offline/planning_regions.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
namespace t = offline::terrain;

void check(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}

void growing_regions_and_projected_width() {
    const int n = 10;
    t::Features f;
    f.slope = t::Grid(n, n, .1);
    f.aspect = f.vrm = f.bpi = t::Grid(n, n, 0);
    t::CleanupSettings s;
    s.smooth_radius_cells = 0;
    s.split_complex = s.prune_arms = false;
    t::MergeSettings m;
    t::MergeResult init{t::Labels(n, n), {{1, 1}, {2, 1}, {3, 3}}, 0};
    // Each 2x10 Flat patch fails, but their 4x10 union meets both criteria.
    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            init.labels(r, c) = r < 2 ? 1 : r < 4 ? 2 : 3;
    for (bool area : {true, false}) {
        m.min_area_m2 = area ? 30 : 0;
        s.min_lines = area ? 1 : 2;
        const auto result = t::clean_regions(init, f, 1, m, s);
        check(result.planning_rows.size() == 2 && result.planning(0, 0) == result.planning(3, 0) &&
                  init.classes.at(result.planning(0, 0)) == 1 && result.islands + result.absorbed == 1,
              "Already qualified union merged into a different class");
    }
    init.labels = t::Labels(n, n);
    for (int r = 0; r < 4; ++r)
        for (int c = 0; c < 4; ++c)
            init.labels(r, c) = 1;
    std::fill(f.aspect.values.begin(), f.aspect.values.end(), std::acos(-1.) / 4);
    const auto measured = t::clean_regions(init, f, 1, m, s).piece_rows.at(0);
    check(std::abs(measured.width_m - std::sqrt(32.)) < 1e-6 &&
              std::abs(measured.length_m - std::sqrt(32.)) < 1e-6,
          "Oblique cell corners lost");
    s.margin_m = 3;
    check(t::clean_regions(init, f, 1, m, s).piece_rows.at(0).line_count == 0,
          "Negative available width counted as one lane");
}

int main() {
    try {
        growing_regions_and_projected_width();
        constexpr int n = 32;
        t::Features f;
        f.slope = t::Grid(n, n, 0.2);
        f.aspect = t::Grid(n, n, 0);
        f.vrm = t::Grid(n, n, 0);
        f.bpi = t::Grid(n, n, 0);
        t::MergeResult initial{t::Labels(n, n), {{1, 2}, {2, 3}}, 0};
        t::MergeSettings merge;
        merge.min_area_m2 = 0;
        t::CleanupSettings s;
        s.smooth_radius_cells = 0;
        s.min_lines = 1;
        s.split_complex = false;
        s.prune_arms = false;
        s.max_tilt_deg = 2;
        std::fill(initial.labels.values.begin(), initial.labels.values.end(), 1);
        for (int r = 8; r < 23; ++r)
            for (int c = 9; c < 23; ++c)
                initial.labels(r, c) = 2;
        // A one-cell arm reaches into the adjacent region. The main body must
        // survive opening; the arm changes planning ownership only.
        for (int c = 3; c <= 8; ++c)
            initial.labels(15, c) = 2;
        auto run = [&]() { return t::clean_regions(initial, f, 1, merge, s); };
        auto unchanged = run();
        check(unchanged.planning.values == initial.labels.values, "Disabled cleanup changed ownership");
        check(unchanged.planning_rows.front().tilt_deg == 2, "Gentle tilt exceeded mission cap");
        s.prune_arms = true;
        s.arm_width_m = 4;
        s.arm_area_m2 = 3;
        auto pruned = run();
        check(pruned.pruned_arms > 0 && pruned.planning(15, 3) == 1 && pruned.terrain(15, 3) == 2,
              "Interior arm not reassigned");
        s.prune_arms = false;
        s.split_complex = true;
        s.split_area_m2 = 100;
        s.child_area_m2 = 12;
        s.split_range_m = 3;
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                f.bpi(r, c) = c < 15 ? -4 : c > 17 ? 4 : 0;
        // The positive lobe initially covers less than the required upper
        // quantile. Grow it by one column and the same contrast should pass.
        check(run().split_children == 0, "Undersized BPI lobe was accepted");
        for (int r=0;r<n;++r) f.bpi(r,17)=4;
        auto split = run();
        check(split.split_children == 2 && split.planning(15, 11) != split.planning(15, 21),
              "Signed BPI lobes not split");
        s.split_complex = false;
        initial.labels = t::Labels(n, n);
        initial.labels(1, 1) = initial.labels(2, 2) = 1;
        auto corner = run();
        check(corner.planning_rows.size() == 1 && corner.piece_rows.size() == 2,
              "Corner touch is not a finite-width connection");
        check(corner.piece_parent.at(1) == 1 && corner.piece_parent.at(2) == 1, "Piece lost its parent");
        check(!corner.piece_rows.front().feasible, "A single cell was reported strip-feasible");
        s.min_lines = 2;
        initial.labels(1, 2) = 2;
        auto merged = run();
        check(merged.absorbed > 0 && merged.planning_rows.size() == 1,
              "Infeasible neighbours were not absorbed");
        s.swath_m = 0;
        bool rejected = false;
        try {
            (void)run();
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        check(rejected, "Zero swath accepted");
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
