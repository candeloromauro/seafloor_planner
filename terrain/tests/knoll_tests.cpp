#include "offline/knolls.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace t = offline::terrain;
void require(bool condition, const char *why) {
    if (!condition)
        throw std::runtime_error(why);
}
void summit_and_base_geometry() {
    constexpr int n = 41;
    t::Grid context(n, n, 0), aoi(n, n, 1);
    t::Labels labels(n, n);
    std::fill(labels.values.begin(), labels.values.end(), 1);
    t::RegionSummary region{};
    region.id = 1;
    region.cls = 3;
    t::KnollSettings settings;
    settings.prominence_min_m = 1;
    settings.descent_max_m = 7.5;
    auto summit = [&](const t::Grid &analysis) {
        auto result = t::detect_knolls(analysis, context, aoi, labels, {region}, 1, settings);
        for (const auto &p : result.candidates)
            if (p.peak_m == 8)
                return p;
        throw std::runtime_error("Missing test summit");
    };
    for (int c = 16; c <= 24; ++c)
        context(20, c) = 8 - std::abs(c - 20);
    const auto ridge = summit(context);
    require(ridge.reason == "degenerate_footprint" && !ridge.score && !ridge.core.axis_ratio &&
                ridge.core.cells.size() == 9,
            "Collinear base passed the shape gate");

    // Reject only the degenerate level: lower planes can still yield a real base.
    for (int r = 18; r <= 22; ++r)
        for (int c = 17; c <= 23; ++c)
            context(r, c) = std::max(context(r, c), 2.f);
    require(summit(context).reason == "selected", "Degenerate upper level vetoed a resolved lower base");

    for (int r = 0; r < n; ++r)
        for (int c = 0; c < n; ++c)
            context(r, c) =
                std::max(0., 8 - 2 * std::hypot(r - 20, std::min(std::abs(c - 19), std::abs(c - 20))));
    for (bool west : {true, false}) {
        auto analysis = context;
        for (int r = 0; r < n; ++r)
            for (int c = 0; c < n; ++c)
                if (west != (c <= 19))
                    analysis(r, c) = t::nodata;
        const auto p = summit(analysis);
        require(p.reason == "selected" && p.seed % n == (west ? 19 : 20),
                "Mirroring the supported half of the summit changed selection");
    }
    auto unsupported = context;
    unsupported(20, 19) = unsupported(20, 20) = t::nodata;
    require(summit(unsupported).reason == "outside_analysis_support", "Invented a supported summit");
}

int main() {
    try {
        summit_and_base_geometry();
        t::Grid z(41, 41, 0), aoi(41, 41, 1);
        t::Labels labels(41, 41);
        std::fill(labels.values.begin(), labels.values.end(), 17);
        t::RegionSummary region{};
        region.id = 17;
        region.cls = 3;
        t::KnollSettings s;
        s.prominence_min_m = 1;
        s.descent_max_m = 9;
        s.clearance_m = 1;
        // Two peaks in a single region; the lower flat background eventually
        // joins both, and must not be recorded as the base of either peak.
        for (int r = 0; r < 41; ++r)
            for (int c = 0; c < 41; ++c) {
                double dist = std::min(std::hypot(r - 20, c - 10), std::hypot(r - 20, c - 30));
                z(r, c) = static_cast<float>(std::max(0.0, 8 - 2 * dist));
            }
        auto run = [&]() { return t::detect_knolls(z, z, aoi, labels, {region}, 1, s); };
        auto result = run();
        int kept = 0;
        for (const auto &p : result.candidates)
            if (p.reason == "selected") {
                ++kept;
                require(p.owner == 17 && p.cls == 3 && p.peak_m == 8, "Wrong peak or owner");
                require(p.descent_stop == "radius_exceeds_limit" && p.core.height_m < 8 &&
                            p.core.height_m > 6,
                        "Descent used the background instead of the object base");
                require(p.buffered_radius_m > p.core.radius_m &&
                            p.buffered_cells.size() > p.core.cells.size(),
                        "Clearance margin did not enlarge the footprint");
            }
        require(kept == 2, "Distinct features within one region were lost");
        region.cls = 2;
        result = run();
        require(std::count_if(result.candidates.begin(), result.candidates.end(),
                              [](const auto &p) { return p.reason == "class_not_allowed"; }) == 2,
                "Class filter ignored");
        // A high plateau split by nodata must not produce a seed outside the AOI.
        t::Grid flat(3, 3, 4), mask(3, 3, 1);
        t::Labels flat_ids(3, 3);
        mask(0, 0) = 0;
        flat(0, 0) = t::nodata;
        auto plateau = t::detect_knolls(flat, flat, mask, flat_ids, {}, 1, s);
        require(plateau.candidates.size() == 1 && plateau.candidates[0].seed == 4 &&
                    plateau.candidates[0].reason == "prominence_below_threshold",
                "Invalid plateau handling");
        s.level_step_m = 0;
        bool rejected = false;
        try {
            run();
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        require(rejected, "Invalid descent step accepted");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
