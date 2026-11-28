#include "offline/survey_strips.hpp"
#include <algorithm>
#include <utility>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace t = offline::terrain;
void require(bool value, const char *message) {
    if (!value)
        throw std::runtime_error(message);
}

void side_margin() {
    t::Labels box(4, 10);
    std::fill(box.values.begin(), box.values.end(), 1);
    t::RegionSummary row{};
    row.id = 1;
    row.spacing_m = 2;
    row.heading_deg = 0;
    t::PlanningRegions regions{box, box, box, {}, {}, {row}, {{1, 1}}};
    t::CleanupSettings s;
    s.swath_m = 2;
    s.min_line_length_m = 5;
    for (auto [margin, expected] : {std::pair{3., 0}, {2., 1}, {1., 2}, {0., 2}}) {
        s.margin_m = margin;
        for (const auto &p : t::make_survey_strips(regions, 1, s)) {
            require(p.usable_lanes == expected && static_cast<int>(p.strips.size()) == expected,
                    "Wrong strip count after applying side margins");
            for (const auto &strip : p.strips) {
                const double y = strip.start.y;
                require(-y >= margin && 4 + y >= margin && strip.length_m == 10,
                        "Margin violated or along-track endpoints shortened");
            }
        }
    }
    s.margin_m = 2;
    s.swath_m = regions.piece_rows[0].spacing_m = 1e-12;
    for (const auto &p : t::make_survey_strips(regions, 1, s))
        require(p.strips.size() == 1 && p.strips.front().start.y == -2,
                "Exact-fit centre lane lost for tiny positive spacing");
}

int main() {
    try {
        side_margin();
        // Two horizontal strips traverse a gap: no centre-line may bridge it,
        // and two short fragments on the same lane do not make a useful line.
        t::Labels footprint(5, 9);
        for (int r = 0; r < 5; ++r)
            for (int c = 0; c < 9; ++c)
                footprint(r, c) = (r >= 2 && r <= 3 && c >= 3 && c <= 5) ? 0 : 1;
        t::RegionSummary row{};
        row.id = 1;
        row.heading_deg = 0;
        row.spacing_m = 1;
        t::PlanningRegions regions{footprint, footprint, footprint, {}, {}, {row}, {{1, 1}}};
        t::CleanupSettings config;
        config.swath_m = 1;
        config.min_line_length_m = 5;
        auto patterns = t::make_survey_strips(regions, 1, config);
        require(patterns.size() == 2, "Expected global and regional patterns");
        for (const auto &p : patterns) {
            require(p.heading_deg == 0 && p.strips.size() == 7 && p.usable_lanes == 3,
                    "Hole bridged or short strips counted");
            double total = 0;
            for (const auto &s : p.strips) {
                total += s.length_m;
                require((s.finish.x > s.start.x) == (s.lane % 2 == 1), "Not serpentine");
                require(s.length_m == 3 || s.length_m == 9, "Pass does not reach boundary");
            }
            require(total == 39, "Unexpected total inside-region length");
        }
        // Rotating the lines must also rotate their world-frame easting/northing convention.
        regions.piece_rows[0].heading_deg = 90;
        patterns = t::make_survey_strips(regions, 1, config);
        require(patterns[1].usable_lanes == 6, "Wrong north-going strip count");
        for (const auto &s : patterns[1].strips)
            require(s.start.x == s.finish.x, "Not north-going");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
