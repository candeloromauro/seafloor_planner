#include "offline/clearance.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace c = offline::clearance;
using offline::terrain::Grid;

namespace {

const double pi = std::acos(-1.0);
const c::Envelope rov{4.0, 2.5, 0.5};
const c::Margins one_metre{1.0, 1.0};
// Elevations are float32, so heights agree to a fraction of a millimetre, not to 1e-9.
constexpr double float_tolerance = 1e-4;

void check(bool ok, const std::string &why) {
    if (!ok)
        throw std::runtime_error(why);
}

template <typename Call> void check_throws(Call call, const char *why) {
    try {
        call();
    } catch (const std::invalid_argument &) {
        return;
    }
    throw std::runtime_error(why);
}

double rad(double degrees) {
    return degrees * pi / 180;
}
bool near(double a, double b, double tolerance) {
    return std::abs(a - b) <= tolerance;
}

// North-up plane; upslope is counterclockwise from East.
Grid plane(int rows, int cols, double cell, double slope, double upslope) {
    Grid z(rows, cols);
    for (int row = 0; row < rows; ++row)
        for (int col = 0; col < cols; ++col)
            z(row, col) = static_cast<float>(std::tan(slope) * (col * cell * std::cos(upslope) -
                                                                row * cell * std::sin(upslope)));
    return z;
}

Grid rough(int rows, int cols, unsigned seed, double sigma) {
    std::mt19937 generator(seed);
    std::normal_distribution<float> height(0.0F, static_cast<float>(sigma));
    Grid z(rows, cols);
    for (float &value : z.values)
        value = height(generator);
    return z;
}

Grid relief(const Grid &z, double cell, const c::Envelope &box, const c::Margins &margins,
            double heading, c::Support support = c::Support::bilinear) {
    return c::relief_under_box(z, c::make_footprint(box, margins, heading, cell, support));
}

void flat_seabed_floor_is_box_bottom_plus_vertical_margin() {
    const Grid z(60, 60, -1200.0F);
    const auto r = relief(z, 0.5, rov, one_metre, 0.3);
    const auto floor = c::clearance_floor(z, r, rov, one_metre);
    const auto lift = c::required_lift(r, c::standoff_reserve(rov, one_metre, 3.0));
    check(std::isfinite(r(30, 30)) && !std::isfinite(r(0, 0)), "Edge support on a flat seabed");
    for (std::size_t i = 0; i < z.values.size(); ++i) {
        if (std::isfinite(r.values[i]))
            check(r.values[i] == 0 && lift.values[i] == 0 &&
                      near(floor.values[i], -1200.0 + 0.5 + 1.0, float_tolerance),
                  "Flat seabed floor is not bottom plus vertical margin");
        else
            check(!std::isfinite(floor.values[i]) && !std::isfinite(lift.values[i]),
                  "Unknown support produced a floor");
    }
    check(c::standoff_reserve(rov, one_metre, 3.0) == 1.5, "Standoff reserve");
}

void lift_on_a_plane_brackets_the_closed_form() {
    const double cell = 0.25, slope = rad(32.0), a = 3.0, b = 2.25;
    for (const double delta_deg : {0.0, 37.0, 90.0}) {
        for (const double heading_deg : {0.0, 25.0, 120.0}) {
            const double heading = rad(heading_deg), delta = rad(delta_deg);
            const auto z = plane(121, 121, cell, slope, heading + delta);
            const double rise =
                std::tan(slope) * (a * std::abs(std::cos(delta)) + b * std::abs(std::sin(delta)));
            const double exact = std::max(0.0, rise - 1.5);
            const auto lift_at_centre = [&](c::Support support) {
                const auto r = relief(z, cell, rov, one_metre, heading, support);
                check(std::isfinite(r(60, 60)), "Plane centre lost its support");
                return static_cast<double>(c::required_lift(r, 1.5)(60, 60));
            };
            const double nodal = lift_at_centre(c::Support::nodal);
            const double bilinear = lift_at_centre(c::Support::bilinear);
            check(nodal <= exact + float_tolerance, "Nodal support exceeded the exact plane lift");
            check(bilinear >= exact - float_tolerance,
                  "Bilinear support fell below the exact lift");
            check(bilinear - nodal <= std::tan(slope) * cell * 2 * std::sqrt(2.0) + float_tolerance,
                  "Supports differ by more than one cell diagonal each side");
        }
    }
}

void critical_slope_separates_clear_from_violating_planes() {
    const double cell = 0.1;
    for (const double delta_deg : {0.0, 50.0, 90.0}) {
        const double delta = rad(delta_deg);
        const double limit = c::critical_slope(rov, one_metre, 3.0, delta);
        for (const bool clear : {true, false}) {
            const auto z = plane(161, 161, cell, limit + rad(clear ? -1.5 : 1.5), delta);
            const auto r = relief(z, cell, rov, one_metre, 0.0);
            check(std::isfinite(r(80, 80)), "Plane centre lost its support");
            check((c::required_lift(r, 1.5)(80, 80) == 0) == clear,
                  "Critical slope does not separate clear from violating planes");
        }
    }
}

void critical_slope_reference_values() {
    const auto degrees = [](double delta) {
        return c::critical_slope(rov, one_metre, 3.0, delta) * 180 / pi;
    };
    check(near(degrees(0.0), 26.565, 1e-3), "Critical slope heading upslope");
    check(near(degrees(pi / 2), 33.690, 1e-3), "Critical slope heading along the contour");
    check(near(degrees(std::atan2(2.25, 3.0)), 21.801, 1e-3), "Critical slope, worst heading");
    check(c::critical_slope(rov, {1.0, 3.0}, 3.0, 0.0) == 0.0, "No reserve must give zero slope");
    check_throws([] { c::critical_slope({4.0, 2.5, 0.5, 1.0, 0.0}, one_metre, 3.0, 0.0); },
                 "Closed form accepted an offset box");
}

Grid spike() {
    Grid z(41, 41, 0.0F);
    z(20, 20) = 5.0F;
    return z;
}

void offset_box_raises_the_floor_on_the_correct_side_of_a_spike() {
    // The box extends 4 m ahead of the sensor and none behind; no margins, 1 m nodes.
    const c::Envelope box{4.0, 1.0, 0.0, 2.0, 0.0};
    const auto z = spike();
    const auto east = relief(z, 1.0, box, {0.0, 0.0}, 0.0, c::Support::nodal);
    check(east(20, 17) == 5 && east(20, 23) == 0,
          "Heading East: spike must be under the nose only when the sensor is west of it");
    check(c::clearance_floor(z, east, box, {0.0, 0.0})(20, 17) == 5, "Floor over the spike");
    // Row index grows southward, so a sensor 3 m south of the spike is at row 23.
    const auto north = relief(z, 1.0, box, {0.0, 0.0}, pi / 2, c::Support::nodal);
    check(north(23, 20) == 5 && north(17, 20) == 0,
          "Heading North: spike must be under the nose only when the sensor is south of it");
    const auto west = relief(z, 1.0, box, {0.0, 0.0}, pi, c::Support::nodal);
    check(west(20, 23) == 5 && west(20, 17) == 0, "Reversing an offset box must mirror it");
}

void starboard_offset_is_to_the_right_of_forward() {
    const c::Envelope box{1.0, 4.0, 0.0, 0.0, 2.0};
    const auto r = relief(spike(), 1.0, box, {0.0, 0.0}, 0.0, c::Support::nodal);
    // Heading East, starboard is South: the sensor is 3 m north of the spike at row 17.
    check(r(17, 20) == 5 && r(23, 20) == 0, "Starboard offset on the wrong side");
}

void matches_brute_force_on_rough_terrain() {
    const double cell = 0.5, heading = rad(40.0);
    const c::Margins margins{0.5, 0.25};
    const auto z = rough(50, 60, 7, 1.0);
    const auto r = relief(z, cell, rov, margins, heading, c::Support::nodal);
    const auto floor = c::clearance_floor(z, r, rov, margins);
    const int points[][2] = {{25, 30}, {20, 12}, {31, 44}};
    for (const auto &point : points) {
        double highest = -1e9;
        for (int row = 0; row < z.rows; ++row) {
            for (int col = 0; col < z.cols; ++col) {
                const double dx = (col - point[1]) * cell, dy = -(row - point[0]) * cell;
                const double u = dx * std::cos(heading) + dy * std::sin(heading);
                const double v = -dx * std::sin(heading) + dy * std::cos(heading);
                if (std::abs(u) <= 2.5 + 1e-9 && std::abs(v) <= 1.75 + 1e-9)
                    highest = std::max(highest, static_cast<double>(z(row, col)));
            }
        }
        check(std::isfinite(r(point[0], point[1])), "Interior node lost its support");
        check(near(floor(point[0], point[1]), highest + 0.5 + 0.25, float_tolerance),
              "Dilation differs from the brute-force maximum under the rotated box");
    }
}

void missing_support_is_unknown_not_clear() {
    Grid z(60, 60, 0.0F);
    z(30, 30) = offline::terrain::nodata;
    const auto r = relief(z, 0.5, rov, one_metre, 0.0, c::Support::nodal);
    check(!std::isfinite(r(30, 30)), "Invalid node has a relief");
    check(!std::isfinite(r(30, 35)) && !std::isfinite(r(33, 30)),
          "Hole under the inflated box was bridged");
    check(std::isfinite(r(30, 38)) && std::isfinite(r(36, 30)),
          "Hole outside the 3 m by 2.25 m half-extents removed support");
    const auto classes = c::classify(z, r, rov, one_metre, {3.0, 3.67});
    const auto code = [&](int row, int col) {
        return static_cast<c::Feasibility>(static_cast<int>(classes(row, col)));
    };
    check(code(30, 30) == c::Feasibility::outside && code(30, 35) == c::Feasibility::unknown &&
              code(30, 38) == c::Feasibility::nominal,
          "Outside, unknown and nominal codes near a hole");
}

void larger_margins_never_lower_the_floor() {
    const auto z = rough(60, 60, 3, 0.8);
    const c::Margins small{0.5, 0.5};
    const auto low = c::clearance_floor(z, relief(z, 0.5, rov, small, 0.7), rov, small);
    const auto high = c::clearance_floor(z, relief(z, 0.5, rov, one_metre, 0.7), rov, one_metre);
    for (std::size_t i = 0; i < z.values.size(); ++i) {
        if (!std::isfinite(high.values[i]))
            continue;
        check(std::isfinite(low.values[i]), "Larger margins gained support");
        check(high.values[i] >= low.values[i] + 0.5 - float_tolerance,
              "Larger margins lowered the floor");
    }
}

void centred_box_is_unchanged_by_reversing_heading() {
    const auto z = rough(50, 50, 5, 1.0);
    const auto first = relief(z, 0.5, rov, one_metre, 0.4);
    const auto second = relief(z, 0.5, rov, one_metre, 0.4 + pi);
    for (std::size_t i = 0; i < z.values.size(); ++i)
        check(std::isfinite(first.values[i]) == std::isfinite(second.values[i]) &&
                  (!std::isfinite(first.values[i]) || first.values[i] == second.values[i]),
              "Reversing the heading changed a centred box");
}

void bilinear_support_contains_nodal_support() {
    for (const double heading_deg : {0.0, 20.0, 45.0, 90.0, 133.0}) {
        const auto nodal =
            c::make_footprint(rov, one_metre, rad(heading_deg), 0.5, c::Support::nodal);
        const auto bilinear =
            c::make_footprint(rov, one_metre, rad(heading_deg), 0.5, c::Support::bilinear);
        for (const auto &[row, col] : nodal.offsets)
            check(bilinear.covers(row, col), "Bilinear support misses a nodal node");
        check(bilinear.offsets.size() > nodal.offsets.size(), "Bilinear support adds no node");
        check(!nodal.covers(nodal.radius + 1, 0), "Footprint covers a node outside its radius");
    }
    // 4.0 m by 2.5 m box on 0.5 m nodes: 9 nodes along, 5 across.
    check(c::make_footprint(rov, {0.0, 0.0}, 0.0, 0.5, c::Support::nodal).offsets.size() == 9 * 5,
          "Axis-aligned nodal footprint size");
}

void classes_follow_the_range_ceiling() {
    // Reserve 1.5 m and headroom 0.75 m, all exactly representable as float.
    const c::Standoff standoff{3.0, 3.75};
    const Grid z(2, 3, -100.0F);
    Grid r(2, 3);
    r.values = {1.5F, 2.0F, 2.25F, std::nextafter(2.25F, 3.0F), 3.5F, offline::terrain::nodata};
    const auto classes = c::classify(z, r, rov, one_metre, standoff);
    const float expected[] = {1, 2, 2, 3, 3, 4};
    for (std::size_t i = 0; i < 6; ++i)
        check(classes.values[i] == expected[i], "Class does not follow the range ceiling");
    const auto counts = c::count(classes);
    check(counts.nominal == 1 && counts.liftable == 2 && counts.unreachable_overhead == 2 &&
              counts.unknown == 1 && counts.known() == 5 && counts.valid() == 6,
          "Class counts");
    const auto lift = c::required_lift(r, 1.5);
    check(lift.values[0] == 0 && lift.values[1] == 0.5F && !std::isfinite(lift.values[5]),
          "Required lift");
    check_throws([&] { c::classify(z, r, rov, one_metre, {3.0, 2.0}); },
                 "Range ceiling below the nominal standoff was accepted");
}

void range_ceilings() {
    check(near(c::max_range_from_pixel(0.01, 3, 0.002724, 3.0), 3.671, 1e-3),
          "Camera range ceiling for 3 px on 1 cm");
    check(near(c::max_range_from_beam(0.10, 0.05, 1.0, 0.5), 5.729, 1e-3),
          "Nadir multibeam range ceiling");
}

void feasibility_summary_on_a_mound() {
    const double cell = 0.5;
    Grid z(120, 120);
    for (int row = 0; row < 120; ++row) {
        for (int col = 0; col < 120; ++col) {
            const double radius = std::hypot((col - 60) * cell, (row - 60) * cell);
            const double shape = std::max(0.0, 1 - (radius / 6.0) * (radius / 6.0));
            z(row, col) = static_cast<float>(6.0 * shape * shape);
        }
    }
    const c::Standoff standoff{3.0, 3.67};
    const auto sweep =
        c::screen_headings(z, cell, rov, one_metre, standoff, {0.0, rad(45), rad(90), rad(135)});
    check(sweep.headings.size() == 4, "One row per heading");
    for (const auto &row : sweep.headings)
        check(row.counts.valid() == z.values.size() && row.counts.unreachable_overhead > 0 &&
                  row.max_lift_m > 0.67,
              "Mound heading row");
    const auto best = c::classify(z, sweep.per_cell_relief, rov, one_metre, standoff);
    const auto code = [&](int row, int col) {
        return static_cast<c::Feasibility>(static_cast<int>(best(row, col)));
    };
    check(code(60, 60) == c::Feasibility::nominal, "Over the summit the box is clear");
    check(code(60, 70) == c::Feasibility::unreachable_overhead,
          "On the flank no heading is clear within the ceiling");
    check(code(60, 100) == c::Feasibility::nominal, "Flat ground away from the mound");
    check(sweep.per_cell_counts.nominal >= sweep.headings[sweep.best_fixed].counts.nominal &&
              sweep.per_cell_counts.valid() == z.values.size(),
          "Choosing the heading per cell cannot be worse than one fixed heading");
}

void heading_along_the_contour_wins_on_a_ridge() {
    // East-west ridge with 30 degree flanks: between the critical slopes for heading
    // upslope (26.6 degrees) and along the contour (33.7 degrees).
    const double cell = 0.25;
    Grid z(161, 161);
    for (int row = 0; row < 161; ++row)
        for (int col = 0; col < 161; ++col)
            z(row, col) = static_cast<float>(
                std::max(0.0, 6.0 - std::abs(row - 80) * cell * std::tan(rad(30))));
    const c::Standoff standoff{3.0, 3.67};
    const auto sweep = c::screen_headings(z, cell, rov, one_metre, standoff, {0.0, pi / 2});
    check(sweep.best_fixed == 0 &&
              sweep.headings[0].counts.nominal > sweep.headings[1].counts.nominal,
          "Along-contour heading should keep more of the ridge clear");
    const auto along = relief(z, cell, rov, one_metre, 0.0);
    const auto across = relief(z, cell, rov, one_metre, pi / 2);
    const int row = 80 - 20; // mid-flank, 5 m north of the crest
    check(c::required_lift(along, 1.5)(row, 80) == 0 && c::required_lift(across, 1.5)(row, 80) > 0,
          "Mid-flank node must be clear along the contour and not across it");
    check(sweep.per_cell_heading(row, 80) == 0 &&
              sweep.per_cell_relief(row, 80) == along(row, 80) &&
              sweep.best_fixed_relief(row, 80) == along(row, 80),
          "Per-cell and best fixed heading on the flank");
}

void relief_is_independent_of_vertical_settings() {
    const auto z = rough(40, 40, 11, 0.6);
    const auto r = relief(z, 0.5, rov, {1.0, 0.25}, 1.1);
    const auto same = relief(z, 0.5, {4.0, 2.5, 1.7}, {1.0, 2.0}, 1.1);
    check(r.values.size() == same.values.size(), "Relief shape");
    for (std::size_t i = 0; i < r.values.size(); ++i)
        check((!std::isfinite(r.values[i]) && !std::isfinite(same.values[i])) ||
                  r.values[i] == same.values[i],
              "Relief changed with a vertical setting");
}

void inputs_are_validated() {
    check_throws([] { c::validate(c::Margins{-0.1, 0.5}); }, "Negative margin accepted");
    check_throws([] { c::validate(c::Envelope{0.0, 2.5, 0.5}); }, "Zero box length accepted");
    check_throws([] { c::validate(c::Standoff{3.0, 2.9}); }, "Ceiling below standoff accepted");
    check_throws([] { c::make_footprint(rov, one_metre, 0.0, 0.0); }, "Zero cell accepted");
    check_throws([] { c::sweep_headings(0.0, false); }, "Zero heading step accepted");
    const auto half = c::sweep_headings(15.0, false), full = c::sweep_headings(15.0, true);
    check(half.size() == 12 && near(half.back(), rad(165), 1e-12) && full.size() == 24 &&
              c::sweep_headings(7.0, false).size() == 26 && half.front() == 0,
          "Heading sweep");
    check_throws([] { c::screen_headings(Grid(4, 4), 0.5, rov, one_metre, {3.0, 3.67}, {0.0}); },
                 "DEM without valid cells accepted");
}

} // namespace

int main() {
    try {
        flat_seabed_floor_is_box_bottom_plus_vertical_margin();
        lift_on_a_plane_brackets_the_closed_form();
        critical_slope_separates_clear_from_violating_planes();
        critical_slope_reference_values();
        offset_box_raises_the_floor_on_the_correct_side_of_a_spike();
        starboard_offset_is_to_the_right_of_forward();
        matches_brute_force_on_rough_terrain();
        missing_support_is_unknown_not_clear();
        larger_margins_never_lower_the_floor();
        centred_box_is_unchanged_by_reversing_heading();
        bilinear_support_contains_nodal_support();
        classes_follow_the_range_ceiling();
        range_ceilings();
        feasibility_summary_on_a_mound();
        heading_along_the_contour_wins_on_a_ridge();
        relief_is_independent_of_vertical_settings();
        inputs_are_validated();
        std::cout << "clearance tests passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "clearance test failed: " << error.what() << '\n';
        return 1;
    }
}
