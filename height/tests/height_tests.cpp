#include "offline/route_height.hpp"
#include "stations_io.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace c = offline::clearance;
namespace h = offline::height;
using offline::terrain::Grid;

namespace {

const double pi = std::acos(-1.0);
const double nan = std::numeric_limits<double>::quiet_NaN();
const c::Envelope rov{4.0, 2.5, 0.5};
const c::Envelope offset_box{3.0, 1.5, 0.4, 0.7, -0.3};
const c::Margins margins{1.0, 0.5};
// The origin of the measured Case 1 map, so the tests use coordinates of real size.
const h::Frame frame{562625.0, 4030480.0, 0.5};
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
    } catch (const std::runtime_error &) {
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
double node_east(int col) {
    return frame.west_m + (col + 0.5) * frame.cell_m;
}
double node_north(int row) {
    return frame.north_m - (row + 0.5) * frame.cell_m;
}

Grid rough(int rows, int cols, unsigned seed, double sigma) {
    std::mt19937 generator(seed);
    std::normal_distribution<float> height(0.0F, static_cast<float>(sigma));
    Grid z(rows, cols);
    for (float &value : z.values)
        value = height(generator);
    return z;
}

// z = east_slope (east - west edge) + north_slope (north edge - north), at the nodes.
Grid plane(int rows, int cols, double east_slope, double south_slope) {
    Grid z(rows, cols);
    for (int row = 0; row < rows; ++row)
        for (int col = 0; col < cols; ++col)
            z(row, col) = static_cast<float>(east_slope * (col + 0.5) * frame.cell_m +
                                             south_slope * (row + 0.5) * frame.cell_m);
    return z;
}

// Stations on a straight line heading East from (east, north), equally spaced.
std::vector<h::Station> line(double east, double north, double length, int steps) {
    std::vector<h::Station> stations;
    for (int i = 0; i <= steps; ++i) {
        const double s = length * i / steps;
        stations.push_back({s, east + s, north, 0.0, 0.0});
    }
    return stations;
}

void test_seabed() {
    const Grid z = plane(20, 30, 0.25, -0.5);
    std::mt19937 generator(1);
    std::uniform_real_distribution<double> along(0.25, 14.75), down(0.25, 9.75);
    for (int trial = 0; trial < 200; ++trial) {
        const double x = along(generator), y = down(generator);
        const double value = h::seabed_at(z, frame, frame.west_m + x, frame.north_m - y);
        check(near(value, 0.25 * x - 0.5 * y, float_tolerance), "bilinear surface of a plane");
    }
    // At a node the surface is the node value; the outer half cell has no surface.
    check(h::seabed_at(z, frame, node_east(3), node_north(4)) == z(4, 3), "surface at a node");
    check(std::isnan(h::seabed_at(z, frame, frame.west_m + 0.2, frame.north_m - 3.0)), "west rim");
    check(std::isnan(h::seabed_at(z, frame, frame.west_m + 14.8, frame.north_m - 3.0)), "east rim");
    check(std::isnan(h::seabed_at(z, frame, frame.west_m + 3.0, frame.north_m - 9.8)), "south rim");
    check(std::isnan(h::seabed_at(z, frame, nan, frame.north_m - 3.0)), "non-finite point");
    Grid holed = z;
    holed(5, 5) = offline::terrain::nodata;
    check(std::isnan(h::seabed_at(holed, frame, node_east(5) - 0.1, node_north(5) + 0.1)),
          "patch with an invalid node");
    check(std::isfinite(h::seabed_at(holed, frame, node_east(7) - 0.1, node_north(5) + 0.1)),
          "patch away from the invalid node");
}

void test_nominal_height() {
    const Grid z = plane(40, 60, 0.3, 0.0);
    const double east = frame.west_m + 12.0, north = frame.north_m - 9.0, standoff = 3.0;
    check(near(h::nominal_height(z, frame, {0, east, north, 0, 0}, standoff), 0.3 * 12.0 + 3.0,
               float_tolerance),
          "zero pitch: seabed below plus the standoff");
    for (double heading : {0.0, rad(60), rad(180), rad(-90)}) {
        for (double pitch : {rad(-13.6), rad(10), rad(33)}) {
            const double ahead = standoff * std::sin(pitch) * std::cos(heading);
            const double expected = 0.3 * (12.0 + ahead) + standoff * std::cos(pitch);
            check(near(h::nominal_height(z, frame, {0, east, north, heading, pitch}, standoff),
                       expected, float_tolerance),
                  "pitched axis: range s0 from the seabed along the axis");
        }
    }
    check(std::isnan(h::nominal_height(z, frame, {0, frame.west_m - 5, north, 0, 0}, standoff)),
          "no nominal height off the map");
    // Sensor on the map, seabed point ahead of it off the map.
    check(std::isnan(
              h::nominal_height(z, frame, {0, frame.west_m + 29.0, north, 0, rad(40)}, standoff)),
          "no nominal height when the axis leaves the map");
}

void test_highest_matches_raster() {
    Grid z = rough(36, 44, 7, 1.0);
    z(20, 9) = offline::terrain::nodata;
    for (const auto &box : {rov, offset_box}) {
        for (double heading : {0.0, rad(30), rad(90), rad(137), rad(180), rad(-45)}) {
            const auto footprint = c::make_footprint(box, margins, heading, frame.cell_m);
            const Grid relief = c::relief_under_box(z, footprint);
            int known = 0;
            for (int row = 0; row < z.rows; ++row) {
                for (int col = 0; col < z.cols; ++col) {
                    const double highest = h::highest_under_box(
                        z, frame, box, margins, node_east(col), node_north(row), heading);
                    if (std::isnan(relief(row, col))) {
                        // The raster is also unknown where the node itself is invalid.
                        check(std::isnan(highest) || !std::isfinite(z(row, col)),
                              "pose query known where the raster screen is not");
                        continue;
                    }
                    ++known;
                    // The raster stores highest minus node as float32; the same
                    // subtraction of the same two float32 values must give the same bits.
                    check(static_cast<float>(highest - z(row, col)) == relief(row, col),
                          "pose query differs from the raster screen at a node");
                }
            }
            check(known > 100, "raster comparison covers too few nodes");
        }
    }
}

// Largest value of the bilinear surface on a fine lattice inside the rotated box
// with half-extents a and b centred (cx, cy) metres from the station.
double sampled_highest(const Grid &z, double east, double north, double heading, double a, double b,
                       double cx, double cy) {
    double highest = -std::numeric_limits<double>::infinity();
    const int n = 60;
    for (int i = 0; i <= n; ++i) {
        for (int j = 0; j <= n; ++j) {
            const double u = a * (2.0 * i / n - 1), v = b * (2.0 * j / n - 1);
            const double x = east + cx + u * std::cos(heading) - v * std::sin(heading);
            const double y = north + cy + u * std::sin(heading) + v * std::cos(heading);
            const double value = h::seabed_at(z, frame, x, y);
            check(std::isfinite(value), "sample outside the supported surface");
            highest = std::max(highest, value);
        }
    }
    return highest;
}

void box_centre(const c::Envelope &box, double heading, double &cx, double &cy) {
    cx = box.forward_m * std::cos(heading) + box.starboard_m * std::sin(heading);
    cy = box.forward_m * std::sin(heading) - box.starboard_m * std::cos(heading);
}

void test_highest_bounds_surface() {
    const Grid z = rough(60, 70, 11, 1.5);
    std::mt19937 generator(3);
    std::uniform_real_distribution<double> east(8, 27), south(8, 22), angle(-pi, pi);
    std::uniform_real_distribution<double> inflation(0, 0.6);
    for (const auto &box : {rov, offset_box}) {
        for (int trial = 0; trial < 150; ++trial) {
            const double x = frame.west_m + east(generator), y = frame.north_m - south(generator);
            const double heading = angle(generator), extra = inflation(generator);
            const double highest =
                h::highest_under_box(z, frame, box, margins, x, y, heading, extra);
            check(std::isfinite(highest), "interior pose should be known");
            double cx = 0, cy = 0;
            box_centre(box, heading, cx, cy);
            const double a = box.length_m / 2 + margins.horizontal_m + extra;
            const double b = box.width_m / 2 + margins.horizontal_m + extra;
            check(sampled_highest(z, x, y, heading, a, b, cx, cy) <= highest + 1e-9,
                  "bilinear surface under the box exceeds the bound");
            // Not looser than the nodes within one cell diagonal of the box.
            double loose = -std::numeric_limits<double>::infinity();
            const double reach = std::hypot(a, b) + std::sqrt(2.0) * frame.cell_m + 1e-6;
            for (int row = 0; row < z.rows; ++row)
                for (int col = 0; col < z.cols; ++col)
                    if (std::hypot(node_east(col) - x - cx, node_north(row) - y - cy) <= reach)
                        loose = std::max(loose, static_cast<double>(z(row, col)));
            check(highest <= loose, "bound uses a node that no touched patch can own");
        }
    }
    // Unknown where the box overhangs the raster or an invalid node.
    check(std::isnan(h::highest_under_box(z, frame, rov, margins, frame.west_m + 2.0,
                                          frame.north_m - 15.0, 0.0)),
          "box over the raster edge must be unknown");
    check(std::isnan(h::highest_under_box(z, frame, rov, margins, frame.west_m - 500.0,
                                          frame.north_m - 15.0, 0.0)),
          "box far outside the raster must be unknown");
    Grid holed = z;
    holed(30, 30) = offline::terrain::nodata;
    check(std::isnan(h::highest_under_box(holed, frame, rov, margins, node_east(33), node_north(31),
                                          rad(20))),
          "box over an invalid node must be unknown");
    check_throws([&] { h::highest_under_box(z, frame, rov, margins, nan, 0, 0); },
                 "non-finite pose accepted");
    check_throws([&] { h::highest_under_box(z, frame, rov, margins, 0, 0, 0, -0.1); },
                 "negative inflation accepted");
}

void test_allowance() {
    const double reach = h::box_reach(rov, margins);
    check(near(reach, std::hypot(3.0, 2.25), 1e-12), "reach of a centred box");
    check(near(h::box_reach(offset_box, margins), std::hypot(2.5, 1.75) + std::hypot(0.7, 0.3),
               1e-12),
          "reach of an offset box");
    auto stations = line(frame.west_m + 10, frame.north_m - 10, 5.0, 20);
    for (double value : h::motion_allowance(stations, reach))
        check(near(value, 0.25, 1e-9), "straight line: the station step");
    // A turn on the spot, then a longer step: each station takes its larger neighbour step.
    std::vector<h::Station> turn{
        {0, 0, 0, 0, 0},
        {0.25, 0.25, 0, 0, 0},
        {0.25, 0.25, 0, rad(10), 0},
        {1.0, 0.25 + 0.75 * std::cos(rad(10)), 0.75 * std::sin(rad(10)), rad(10), 0}};
    const auto allowance = h::motion_allowance(turn, reach);
    check(near(allowance[0], 0.25, 1e-12), "first station");
    check(near(allowance[1], std::max(0.25, reach * rad(10)), 1e-12), "station before a turn");
    check(near(allowance[2], 0.75, 1e-12), "station after a turn");
    check(near(allowance[3], 0.75, 1e-12), "last station");
    // Headings are compared the short way round.
    std::vector<h::Station> wrap{{0, 0, 0, 3.1, 0}, {0, 0, 0, -3.1, 0}};
    check(near(h::motion_allowance(wrap, 2.0)[0], 2.0 * (2 * pi - 6.2), 1e-12), "heading wrap");
}

// The statement the allowance exists for: a height that meets the floors at two
// neighbouring stations is above the surface under the box everywhere between them.
void test_motion_between_stations() {
    const Grid z = rough(70, 80, 21, 1.5);
    std::mt19937 generator(5);
    std::uniform_real_distribution<double> east(10, 30), south(10, 25), angle(-pi, pi);
    std::uniform_real_distribution<double> step(-0.4, 0.4), yaw(-0.15, 0.15);
    for (const auto &box : {rov, offset_box}) {
        const double reach = h::box_reach(box, margins);
        const double a = box.length_m / 2 + margins.horizontal_m;
        const double b = box.width_m / 2 + margins.horizontal_m;
        for (int trial = 0; trial < 60; ++trial) {
            h::Station from{0, frame.west_m + east(generator), frame.north_m - south(generator),
                            angle(generator), 0};
            h::Station to{0, from.east_m + step(generator), from.north_m + step(generator),
                          from.heading_rad + yaw(generator), 0};
            to.s_m = std::hypot(to.east_m - from.east_m, to.north_m - from.north_m);
            const auto allowance = h::motion_allowance({from, to}, reach);
            const double lower_bound =
                std::min(h::highest_under_box(z, frame, box, margins, from.east_m, from.north_m,
                                              from.heading_rad, allowance[0]),
                         h::highest_under_box(z, frame, box, margins, to.east_m, to.north_m,
                                              to.heading_rad, allowance[1]));
            for (int k = 0; k <= 8; ++k) {
                const double t = k / 8.0;
                const double x = from.east_m + t * (to.east_m - from.east_m);
                const double y = from.north_m + t * (to.north_m - from.north_m);
                const double heading = from.heading_rad + t * (to.heading_rad - from.heading_rad);
                double cx = 0, cy = 0;
                box_centre(box, heading, cx, cy);
                check(sampled_highest(z, x, y, heading, a, b, cx, cy) <= lower_bound + 1e-9,
                      "surface under the moving box exceeds both station bounds");
            }
        }
    }
}

void test_lowest_profile() {
    std::mt19937 generator(9);
    std::uniform_real_distribution<double> step(0.0, 0.6), level(-5, 5), coin(0, 1);
    for (double grade : {0.3, 1.0, 2.5}) {
        for (int trial = 0; trial < 20; ++trial) {
            const std::size_t count = 300;
            std::vector<double> s(count, 0.0), lower(count);
            for (std::size_t i = 0; i < count; ++i) {
                if (i > 0) // one step in five has no length, like a turn on the spot
                    s[i] = s[i - 1] + (coin(generator) < 0.2 ? 0.0 : step(generator));
                lower[i] = coin(generator) < 0.15 ? nan : level(generator);
            }
            const auto height = h::lowest_profile(s, lower, grade);
            for (std::size_t i = 0; i < count; ++i) {
                // The definition, evaluated directly.
                double expected = -std::numeric_limits<double>::infinity();
                for (std::size_t j = 0; j < count; ++j)
                    if (!std::isnan(lower[j]))
                        expected = std::max(expected, lower[j] - grade * std::abs(s[i] - s[j]));
                check(near(height[i], expected, 1e-9), "two passes differ from the definition");
                check(std::isnan(lower[i]) || height[i] >= lower[i], "profile below its bound");
                if (i > 0)
                    check(std::abs(height[i] - height[i - 1]) <= grade * (s[i] - s[i - 1]) + 1e-12,
                          "profile steeper than the grade limit");
            }
            // Already admissible, so nothing changes.
            const auto again = h::lowest_profile(s, height, grade);
            for (std::size_t i = 0; i < count; ++i)
                check(again[i] == height[i], "profile is not a fixed point");
        }
    }
    const auto none = h::lowest_profile({0, 1, 2}, {nan, nan, nan}, 1.0);
    check(std::isnan(none[0]) && std::isnan(none[1]) && std::isnan(none[2]), "nothing asked");
    const auto one = h::lowest_profile({0, 1, 3}, {nan, 2.0, nan}, 0.5);
    check(near(one[0], 1.5, 1e-12) && one[1] == 2.0 && near(one[2], 1.0, 1e-12), "single bound");
    // Runs without any bound: straight between their neighbours, level at the ends.
    {
        const std::vector<double> s{0, 1, 2, 2, 4, 5, 6, 7},
            lower{nan, nan, 3, nan, nan, 1, nan, nan};
        auto height = h::lowest_profile(s, lower, 1.0);
        check(near(height[0], 1.0, 1e-12) && near(height[3], 3.0, 1e-12) &&
                  near(height[4], 1.0, 1e-12) && near(height[7], -1.0, 1e-12),
              "lowest profile dives where nothing is asked");
        h::bridge_unbounded(s, lower, height);
        const double expected[] = {3, 3, 3, 3, 3 - 2.0 * 2 / 3, 1, 1, 1};
        for (std::size_t i = 0; i < s.size(); ++i)
            check(near(height[i], expected[i], 1e-12), "bridged height");
        std::vector<double> nothing{nan, nan};
        h::bridge_unbounded({0, 1}, {nan, nan}, nothing);
        check(std::isnan(nothing[0]) && std::isnan(nothing[1]), "nothing to bridge from");
    }
    check_throws([] { h::lowest_profile({0, 1}, {0, 0}, 0.0); }, "zero grade accepted");
    check_throws([] { h::lowest_profile({1, 0}, {0, 0}, 1.0); }, "decreasing arc length accepted");
    check_throws([] { h::lowest_profile({0, 1}, {0}, 1.0); }, "size mismatch accepted");
}

// Flat seabed at 0 m with a plateau 5 m high to the East; route heading East onto it.
void test_plan_height_at_a_step() {
    const int rows = 60, cols = 120, wall = 80; // first plateau column
    Grid z(rows, cols, 0.0F);
    for (int row = 0; row < rows; ++row)
        for (int col = wall; col < cols; ++col)
            z(row, col) = 5.0F;
    const double wall_east = node_east(wall), north = node_north(30);
    const double step = 0.25;
    h::Settings settings{rov, margins, {3.0, 3.67}, 1.0};
    // From 30 m before the first plateau node to 8 m beyond it.
    auto stations = line(wall_east - 30.0, north, 38.0, 152);
    const auto profile = h::plan_height(z, frame, stations, settings);
    // The floor rises to 5 + 0.5 + 0.5 m as soon as the box (3 m half length, plus the
    // 0.25 m allowance, plus one cell of bilinear support) reaches the first plateau node.
    const double floor_from = -(3.0 + step + frame.cell_m);
    for (std::size_t i = 0; i < stations.size(); ++i) {
        const double x = stations[i].east_m - wall_east; // metres past the first plateau node
        const double seabed = x <= -0.5 ? 0.0 : x >= 0 ? 5.0 : 5.0 * (x + 0.5) / 0.5;
        const double floor = (x >= floor_from - 1e-9 ? 5.0 : 0.0) + 1.0;
        double expected = seabed + 3.0;
        if (x < floor_from)
            expected = std::max(3.0, 6.0 - (floor_from - x));
        else if (x < 0)
            expected = std::max(6.0, 8.0 + x);
        check(near(profile.seabed_m[i], seabed, float_tolerance), "seabed at the step");
        check(near(profile.nominal_m[i], seabed + 3.0, float_tolerance), "nominal at the step");
        check(near(profile.allowance_m[i], step, 1e-9), "allowance at the step");
        check(near(profile.floor_m[i], floor, float_tolerance), "floor at the step");
        check(near(profile.height_m[i], expected, float_tolerance), "height at the step");
        const double lift = expected - (seabed + 3.0);
        const auto state = lift < 1e-6    ? h::State::nominal
                           : lift <= 0.67 ? h::State::lifted
                                          : h::State::beyond_range;
        // Skip stations within a millimetre of a class boundary.
        if (std::abs(lift - 0.67) > 1e-3 && (lift < 1e-6 || lift > 1e-3))
            check(profile.state[i] == state, "state at the step");
        if (x < floor_from - 3.0 - 1e-6 || x > 1e-6)
            check(profile.binding[i] == h::Binding::standoff, "standoff binds on level seabed");
        else if (x > floor_from - 3.0 + 1e-6 && x < floor_from - 1e-6)
            check(profile.binding[i] == h::Binding::grade, "the climb ahead of the step");
        else if (x > floor_from - 1e-6 && x < -2.0 - 1e-6)
            check(profile.binding[i] == h::Binding::clearance, "the floor binds under the box");
    }
    // A steeper grade limit starts the climb later and never plans a higher profile.
    settings.max_grade = 4.0;
    const auto steep = h::plan_height(z, frame, stations, settings);
    bool lower_somewhere = false;
    for (std::size_t i = 0; i < stations.size(); ++i) {
        check(steep.height_m[i] <= profile.height_m[i] + 1e-12, "steeper limit planned higher");
        lower_somewhere = lower_somewhere || steep.height_m[i] < profile.height_m[i] - 0.1;
    }
    check(lower_somewhere, "steeper limit changed nothing");

    // Near the raster edge the floor is unknown and only the standoff is planned.
    auto edge = line(frame.west_m + 1.0, north, 3.0, 12);
    const auto rim = h::plan_height(z, frame, edge, settings);
    check(rim.state[4] == h::State::unknown && std::isnan(rim.floor_m[4]) &&
              near(rim.height_m[4], 3.0, float_tolerance) && rim.binding[4] == h::Binding::standoff,
          "unknown floor near the raster edge");
    auto outside = line(frame.west_m - 3.0, north, 2.0, 8);
    const auto off = h::plan_height(z, frame, outside, settings);
    check(off.state[2] == h::State::no_pose && off.binding[2] == h::Binding::none &&
              std::isnan(off.height_m[2]),
          "stations off the map");
    // A route that leaves the map and comes back: level across the gap, not a dive.
    std::vector<h::Station> loop;
    for (int i = 0; i <= 120; ++i) {
        const double s = 0.25 * i, out = s <= 15 ? s : 30 - s; // 15 m west and back
        loop.push_back({s, frame.west_m + 10.0 - out, north, s <= 15 ? pi : 0.0, 0.0});
    }
    const auto back = h::plan_height(z, frame, loop, settings);
    for (std::size_t i = 0; i < loop.size(); ++i)
        check(near(back.height_m[i], 3.0, float_tolerance), "height across a gap in the map");
    check(back.state[60] == h::State::no_pose && back.binding[60] == h::Binding::none,
          "gap stations keep their state");
}

double total(const h::Timing &timing) {
    return timing.time_s.back();
}

void test_timing() {
    // 10 deg/s and 5 deg/s2 in yaw, 2 deg/s and 1 deg/s2 in pitch.
    const h::Motion motion{0.2, 0.05, 0.2, rad(10), rad(5), rad(2), rad(1)};
    check(near(h::rest_to_rest(rad(90), rad(10), rad(5)), 11.0, 1e-9), "long turn");
    check(near(h::rest_to_rest(rad(-5), rad(10), rad(5)), 2.0, 1e-9), "short turn");
    check(h::rest_to_rest(0.0, 1.0, 1.0) == 0.0, "no turn");

    // Level straight line from rest to rest: L / v + v / a, however it is sampled.
    for (int steps : {1, 7, 400, 3200}) {
        const auto stations = line(0, 0, 100.0, steps);
        const auto timing =
            h::time_route(stations, std::vector<double>(stations.size(), 0.0), motion);
        check(near(total(timing), 100.0 / 0.2 + 0.2 / 0.05, 1e-6), "level line");
        check(timing.stationary_s == 0.0 && near(timing.moving_s, total(timing), 1e-9),
              "level line has no stop");
        for (std::size_t i = 0; i < stations.size(); ++i)
            check(timing.speed_mps[i] <= 0.2 + 1e-12 && timing.speed_mps[i] >= 0, "speed range");
        for (std::size_t i = 1; i < stations.size(); ++i)
            check(timing.time_s[i] > timing.time_s[i - 1], "time must increase");
    }
    // Too short to reach the planned speed: 2 sqrt(L / a).
    for (int steps : {1, 16}) {
        const auto stations = line(0, 0, 0.5, steps);
        const auto timing =
            h::time_route(stations, std::vector<double>(stations.size(), 0.0), motion);
        check(near(total(timing), 2 * std::sqrt(0.5 / 0.05), 1e-9), "short line");
    }
    // A constant grade: the speed along the path is the planned one, so the
    // horizontal speed is 0.2 / sqrt(1 + grade^2), unless the vertical limit is lower.
    for (double grade : {-0.75, 2.0}) {
        const auto stations = line(0, 0, 40.0, 160);
        std::vector<double> heights;
        for (const auto &station : stations)
            heights.push_back(grade * station.s_m);
        const double cap = 0.2 / std::hypot(1.0, grade);
        check(near(total(h::time_route(stations, heights, motion)), 40.0 / cap + cap / 0.05, 1e-6),
              "sloping line");
        h::Motion weak = motion;
        weak.max_vertical_mps = 0.05; // now the vertical speed limit binds
        const double slow = 0.05 / std::abs(grade);
        check(near(total(h::time_route(stations, heights, weak)), 40.0 / slow + slow / 0.05, 1e-6),
              "sloping line at the vertical speed limit");
    }
    // Level, a climb at grade 2 over the middle 30 m, level: slow down before the
    // climb and speed up after it.
    for (int steps : {90, 720}) {
        const auto stations = line(0, 0, 90.0, steps);
        std::vector<double> heights;
        for (const auto &station : stations)
            heights.push_back(2.0 * std::clamp(station.s_m - 30.0, 0.0, 30.0));
        const auto timing = h::time_route(stations, heights, motion);
        const double slow = 0.2 / std::sqrt(5.0);
        const double change = (0.2 - slow) / 0.05, distance = (0.04 - slow * slow) / 0.1;
        const double level = 4.0 + (30.0 - 0.4 - distance) / 0.2 + change;
        check(near(total(timing), 2 * level + 30.0 / slow, 1e-6), "slow zone");
        // NaN heights count as level.
        std::vector<double> unknown(stations.size(), nan);
        check(near(total(h::time_route(stations, unknown, motion)), 90.0 / 0.2 + 4.0, 1e-6),
              "unknown heights");
    }
    // A stop to turn 90 degrees half way, sampled as 45 steps of 2 degrees.
    {
        std::vector<h::Station> stations;
        for (int i = 0; i <= 200; ++i)
            stations.push_back({0.25 * i, 0.25 * i, 0, 0, 0});
        for (int i = 1; i <= 45; ++i)
            stations.push_back({50.0, 50.0, 0, rad(2.0 * i), 0});
        for (int i = 1; i <= 200; ++i)
            stations.push_back({50.0 + 0.25 * i, 50.0, 0.25 * i, rad(90), 0});
        const auto timing =
            h::time_route(stations, std::vector<double>(stations.size(), 0.0), motion);
        check(near(timing.stationary_s, 11.0, 1e-9), "turn on the spot");
        check(near(total(timing), 2 * (50.0 / 0.2 + 4.0) + 11.0, 1e-6), "stop, turn, go");
        check(timing.speed_mps[200] == 0.0 && timing.speed_mps[245] == 0.0, "stopped to turn");
    }
    // A repeated station that changes nothing is not a stop.
    {
        auto stations = line(0, 0, 100.0, 100);
        stations.insert(stations.begin() + 50, stations[50]);
        const auto timing =
            h::time_route(stations, std::vector<double>(stations.size(), 0.0), motion);
        check(near(total(timing), 504.0, 1e-6), "repeated station");
    }
    // Tilting the sensor on the spot, and tilting while moving: 0.5 rad per metre
    // caps the speed at the pitch rate divided by 0.5 rad/m.
    {
        std::vector<h::Station> tilt{{0, 0, 0, 0, 0}, {0, 0, 0, 0, rad(10)}, {5, 5, 0, 0, rad(10)}};
        const auto timing = h::time_route(tilt, {0, 0, 0}, motion);
        check(near(timing.stationary_s, 10.0 / 2 + 2.0 / 1, 1e-9), "tilt on the spot");
        auto stations = line(0, 0, 20.0, 80);
        for (auto &station : stations)
            station.pitch_rad = 0.5 * station.s_m;
        const double cap = rad(2) / 0.5;
        const auto moving =
            h::time_route(stations, std::vector<double>(stations.size(), 0.0), motion);
        check(near(total(moving), 20.0 / cap + cap / 0.05, 1e-6), "tilt while moving");
    }
    // A height change on the spot is made at the vertical speed limit.
    {
        std::vector<h::Station> stations{{0, 0, 0, 0, 0}, {0, 0, 0, 0, 0}, {5, 5, 0, 0, 0}};
        const auto timing = h::time_route(stations, {0, 1.0, 1.0}, motion);
        check(near(timing.stationary_s, 5.0, 1e-9), "vertical move on the spot");
    }
    check_throws([&] { h::time_route(line(0, 0, 1, 2), {0, 0}, motion); }, "size mismatch");
    h::Motion broken = motion;
    broken.max_vertical_mps = 0;
    check_throws([&] { h::time_route(line(0, 0, 1, 2), {0, 0, 0}, broken); }, "zero limit");
}

void test_validation() {
    check_throws([] { h::validate(std::vector<h::Station>{{0, 0, 0, 0, 0}}); }, "one station");
    check_throws([] { h::validate(std::vector<h::Station>{{1, 0, 0, 0, 0}, {0, 0, 0, 0, 0}}); },
                 "decreasing arc length");
    check_throws([] { h::validate(std::vector<h::Station>{{0, 0, 0, 0, 0}, {1, nan, 0, 0, 0}}); },
                 "non-finite station");
    check_throws([] { h::validate(h::Frame{0, 0, 0}); }, "zero cell");
    check_throws([] { h::validate(h::Settings{rov, margins, {3.0, 3.67}, 0.0}); }, "zero grade");
    check_throws([] { h::validate(h::Settings{rov, margins, {3.0, 2.0}, 1.0}); },
                 "range below the standoff");
}

void test_station_file() {
    const auto folder = std::filesystem::temp_directory_path() / "offline_height_tests";
    std::filesystem::create_directories(folder);
    const auto path = folder / "stations.csv";
    const auto write = [&](const char *text) {
        std::ofstream file(path, std::ios::trunc);
        file << text;
    };
    write("s_m,east_m,north_m,heading_rad,pitch_rad,kind\r\n"
          "0.0,562745.0,4030415.0,1.5707963267948966,-0.03,gate_sled\r\n"
          "0.125,562745.125,4030415.0,0.0,0.0,survey\r\n");
    const auto table = h::read_stations(path);
    check(table.stations.size() == 2 && table.has_pitch && table.kinds.size() == 2, "table size");
    check(table.stations[0].heading_rad == 1.5707963267948966 &&
              table.stations[0].pitch_rad == -0.03 && table.stations[1].east_m == 562745.125 &&
              table.kinds[1] == "survey",
          "table values");
    write("extra,heading_rad,north_m,east_m,s_m\n1,0.5,2,3,4\n\n");
    const auto plain = h::read_stations(path);
    check(plain.stations.size() == 1 && !plain.has_pitch && plain.kinds.empty() &&
              plain.stations[0].s_m == 4 && plain.stations[0].east_m == 3 &&
              plain.stations[0].pitch_rad == 0,
          "columns by name");
    write("s_m,east_m,north_m\n0,0,0\n");
    check_throws([&] { h::read_stations(path); }, "missing column accepted");
    write("s_m,east_m,north_m,heading_rad\n0,0,0\n");
    check_throws([&] { h::read_stations(path); }, "short line accepted");
    write("s_m,east_m,north_m,heading_rad\n0,0,abc,0\n");
    check_throws([&] { h::read_stations(path); }, "text accepted as a number");
    write("s_m,east_m,north_m,heading_rad\n0,0,nan,0\n");
    check_throws([&] { h::read_stations(path); }, "NaN accepted");
    check_throws([&] { h::read_stations(folder / "absent.csv"); }, "missing file accepted");
    std::filesystem::remove_all(folder);
}

} // namespace

int main() {
    try {
        test_seabed();
        test_nominal_height();
        test_highest_matches_raster();
        test_highest_bounds_surface();
        test_allowance();
        test_motion_between_stations();
        test_lowest_profile();
        test_plan_height_at_a_step();
        test_timing();
        test_validation();
        test_station_file();
        std::cout << "height tests passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "height test failed: " << error.what() << '\n';
        return 1;
    }
}
