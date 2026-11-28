#pragma once

#include "offline/clearance.hpp"
#include "offline/terrain.hpp"

#include <cstdint>
#include <vector>

// Height of the sensor reference along a prepared route over a prior DEM, and the
// time the route then takes.
//
// A route is a list of stations: arc length, position, heading and sensor pitch.
// Two things bound the height from below at station i.
//
//   nominal_i = z(p_i + s0 sin(pitch_i) t_i) + s0 cos(pitch_i)
//       The height the mapping product asks for: the sensor reference sits at range
//       s0 from the seabed along its pitched axis (t_i is the horizontal unit vector
//       of the heading). With zero pitch this is the seabed below the sensor plus s0.
//       It is the rule the Python route studies use for their poses.
//
//   floor_i = highest_i + bottom_below_sensor + vertical margin
//       The lowest height at which the level vehicle box keeps its margins, with
//       highest_i the highest DEM node under the box inflated by the horizontal
//       margin (offline::clearance) and by the allowance below.
//
// The planned height is the lowest profile at or above both whose grade never
// exceeds g:
//
//     height_i = max_j [ max(nominal_j, floor_j) - g |s_i - s_j| ].
//
// It is the least element of the admissible set: no admissible profile is lower at
// any station. One forward and one backward pass compute it exactly. Where the map
// gives neither bound (off the map), the height is the straight line between the
// neighbouring stations that have one.
//
// Between stations. Position, heading and height are taken to vary linearly from
// one station to the next. A point of the box then moves by at most
// d = |dp| + R |dheading|, R being the largest distance of a box point from the
// sensor reference. Inflating the box at each station by the larger d of its two
// steps (the allowance) makes floor_i valid for every pose on both steps, so a
// height that meets the floors at the stations keeps the margins in between too.
// This holds on the bilinear DEM surface. It is not a statement about navigation
// error, vehicle dynamics, pitch and roll of the box, or terrain the DEM lacks.
//
// Conventions as in offline::clearance: north-up rasters, elevations in metres
// positive up, headings in radians counterclockwise from grid East.
namespace offline::height {

// Georeference of a north-up raster with square cells. Elevations belong to the
// cell centres: node (row, col) is at east = west_m + (col + 0.5) cell_m and
// north = north_m - (row + 0.5) cell_m.
struct Frame {
    double west_m = 0.0;  // outer edge of column 0
    double north_m = 0.0; // outer edge of row 0
    double cell_m = 0.0;
};

struct Station {
    double s_m = 0.0; // horizontal arc length along the route, never decreasing
    double east_m = 0.0, north_m = 0.0;
    double heading_rad = 0.0; // direction of body x
    double pitch_rad = 0.0;   // tilt of the downward sensor axis, positive forward
};

void validate(const Frame &frame);
// Finite values and non-decreasing arc length; at least two stations.
void validate(const std::vector<Station> &stations);

// Bilinear DEM surface at a point [m]. NaN unless the four surrounding nodes exist
// and are valid, so the outer half cell of the raster has no surface.
double seabed_at(const terrain::Grid &dem, const Frame &frame, double east_m, double north_m);

// Height the product asks for at a station [m]; NaN where the seabed it refers to
// is not on the surface.
double nominal_height(const terrain::Grid &dem, const Frame &frame, const Station &station,
                      double standoff_m);

// Highest DEM node [m] among all bilinear patches touched by the box at this pose,
// the box being inflated by the horizontal margin plus extra_m on every side. An
// upper bound of the bilinear surface under the inflated box. NaN where the map
// does not support every such patch. At a node, with extra_m = 0, it equals the
// DEM plus clearance::relief_under_box for bilinear support.
double highest_under_box(const terrain::Grid &dem, const Frame &frame,
                         const clearance::Envelope &envelope, const clearance::Margins &margins,
                         double east_m, double north_m, double heading_rad, double extra_m = 0.0);

// Largest distance of a point of the margin-inflated box from the sensor reference [m].
double box_reach(const clearance::Envelope &envelope, const clearance::Margins &margins);

// Per station, the box inflation [m] that covers the motion to both neighbours:
// the larger of d = |dp| + reach |dheading| over its two steps. Heading steps are
// taken the short way round.
std::vector<double> motion_allowance(const std::vector<Station> &stations, double reach_m);

// Lowest profile at or above lower_m whose grade |dh/ds| never exceeds max_grade.
// NaN entries of lower_m ask for nothing. The result is NaN only if every entry is.
std::vector<double> lowest_profile(const std::vector<double> &s_m,
                                   const std::vector<double> &lower_m, double max_grade);

// Where a run of stations has no lower bound at all (NaN in lower_m), the lowest
// profile would dive at the grade limit, which says nothing about a place the map
// does not cover. This replaces the height on such a run by the straight line
// between the stations either side of it, or by the nearest bounded height at the
// ends of the route. The result is still at or above every bound and within the
// grade limit, and it is unchanged at every station that has a bound.
void bridge_unbounded(const std::vector<double> &s_m, const std::vector<double> &lower_m,
                      std::vector<double> &height_m);

// Codes follow clearance::Feasibility where the meaning is the same.
enum class State : std::uint8_t {
    no_pose = 0,      // no nominal height: the seabed the sensor refers to is off the map
    nominal = 1,      // planned height is the nominal height
    lifted = 2,       // above nominal, by no more than the range headroom
    beyond_range = 3, // above nominal by more than the range headroom
    unknown = 4       // the map does not support the whole box, so no floor is known
};

// What fixes the planned height at a station.
enum class Binding : std::uint8_t {
    none = 0,      // neither bound is known here
    standoff = 1,  // the nominal height
    clearance = 2, // the floor of this station
    grade = 3      // a floor or nominal height elsewhere, through the grade limit
};

struct Settings {
    clearance::Envelope envelope;
    clearance::Margins margins;
    clearance::Standoff standoff; // nominal_m = s0; max_range_m - nominal_m is the headroom
    double max_grade = 0.0;       // largest |d height / d s|
};
void validate(const Settings &settings);

struct Profile {
    std::vector<double> seabed_m;    // DEM surface below the sensor reference
    std::vector<double> nominal_m;   // height the product asks for
    std::vector<double> allowance_m; // box inflation covering the motion between stations
    std::vector<double> highest_m;   // highest DEM node under the inflated box
    std::vector<double> floor_m;     // lowest height that keeps the margins
    std::vector<double> height_m;    // planned height
    std::vector<State> state;
    std::vector<Binding> binding;
};

Profile plan_height(const terrain::Grid &dem, const Frame &frame,
                    const std::vector<Station> &stations, const Settings &settings);

// Limits used to time a route. Angles in radians.
struct Motion {
    double speed_mps = 0.0;         // planned speed along the path, height change included
    double acceleration_mps2 = 0.0; // of the horizontal speed, speeding up and slowing down
    double max_vertical_mps = 0.0;  // vertical speed limit
    double yaw_rate_rps = 0.0, yaw_acceleration_rps2 = 0.0;
    double pitch_rate_rps = 0.0, pitch_acceleration_rps2 = 0.0;
};
void validate(const Motion &motion);

struct Timing {
    std::vector<double> speed_mps; // horizontal speed at each station
    std::vector<double> time_s;    // arrival time at each station
    double moving_s = 0.0;         // steps that change position
    double stationary_s = 0.0;     // turning, tilting or changing height on the spot
};

// Time to turn through angle_rad from rest to rest with a rate and an acceleration limit.
double rest_to_rest(double angle_rad, double rate, double acceleration);

// Minimum time along the stations for the given heights (NaN heights count as level).
//
// On a step that changes position the horizontal speed v is limited four ways:
// v sqrt(1 + grade^2) <= planned speed (the speed along the path, which sets the
// spacing of pings and frames on a slope the vehicle follows), v |grade| <=
// max_vertical, v |dheading/ds| <= yaw_rate and v |dpitch/ds| <= pitch_rate. It
// changes by at most the acceleration limit. Consecutive stations at
// one position are a stop: yaw and pitch each turn from rest to rest, one after the
// other, and a height change there is made at the vertical speed limit. The route
// starts and ends at rest. Vertical, yaw and pitch accelerations of a moving vehicle
// are not limited: the height profile has corners, and nothing here rounds them.
Timing time_route(const std::vector<Station> &stations, const std::vector<double> &height_m,
                  const Motion &motion);

} // namespace offline::height
