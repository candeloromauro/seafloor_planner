#pragma once

#include "offline/terrain.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// Clearance-feasible free space of a level box vehicle over a prior DEM.
//
// With the sensor reference above node x and heading psi, the vehicle keeps its
// margins if and only if the sensor reference is at or above
//
//     floor(x, psi)  = z(x) + relief(x, psi) + bottom_below_sensor + vertical margin
//     relief(x, psi) = max_{u in R_psi} z(x + u) - z(x)
//
// where R_psi is the box footprint, inflated by the horizontal margin and rotated
// to psi. The maximum is a grey-scale dilation of the DEM. The relief depends only
// on the map, the horizontal box and the heading, so vertical margin, standoff and
// range ceiling can be changed without repeating the dilation.
//
// Conventions: north-up rasters (terrain::Grid), elevations in metres positive up,
// heading = direction of body x (forward) in radians counterclockwise from grid
// East, body y to starboard. The box is level: pitch and roll are not modelled.
//
// This is a static, per-pose screen on the prior map. It is a necessary condition
// for a route, not a certificate for the swept motion, navigation error or terrain
// that the DEM does not contain. Where the map does not support the whole inflated
// box the result is unknown (NaN), never assumed clear.
namespace offline::clearance {

// nodal: DEM nodes whose centre lies inside the inflated rectangle.
// bilinear: also every node of each bilinear patch the rectangle touches, so the
// maximum bounds the bilinear surface from above. This is the conservative default.
enum class Support { nodal, bilinear };

// Raster codes; 0 marks nodes outside the valid map, as in the terrain policy layers.
enum class Feasibility : std::uint8_t {
    outside = 0,
    nominal = 1,              // the nominal standoff keeps the margins
    liftable = 2,             // clear only above nominal, still within the range ceiling
    unreachable_overhead = 3, // no clear height within the range ceiling
    unknown = 4               // the map does not support the whole inflated box
};

// Level box around vehicle and payload, located from the sensor reference in the
// body frame (x forward, y starboard, z down).
struct Envelope {
    double length_m = 0.0;              // along body x
    double width_m = 0.0;               // along body y
    double bottom_below_sensor_m = 0.0; // lowest face below the sensor reference
    double forward_m = 0.0;             // box centre, body x
    double starboard_m = 0.0;           // box centre, body y
    bool centred() const { return forward_m == 0.0 && starboard_m == 0.0; }
};

// Clearance margins, applied once to the box faces.
struct Margins {
    double horizontal_m = 0.0;
    double vertical_m = 0.0;
};

// Vertical standoff of the sensor reference above the node below it.
struct Standoff {
    double nominal_m = 0.0;   // mapping target
    double max_range_m = 0.0; // largest standoff at which the product is still usable
};

// DEM nodes under the inflated box for one heading, as offsets from the node
// below the sensor reference: first = rows towards South, second = columns towards East.
struct Footprint {
    int radius = 0;                           // offsets lie in [-radius, radius]
    std::vector<unsigned char> mask;          // (2 radius + 1)^2, row-major, north row first
    std::vector<std::pair<int, int>> offsets; // the nodes with mask = 1
    bool covers(int rows_south, int cols_east) const;
};

void validate(const Envelope &envelope);
void validate(const Margins &margins);
void validate(const Standoff &standoff);

Footprint make_footprint(const Envelope &envelope, const Margins &margins, double heading_rad,
                         double cell_m, Support support = Support::bilinear);

// Highest node under the inflated box minus the node below the sensor reference
// [m]. NaN where the node is invalid, or the box overhangs invalid nodes or the
// raster edge. Nonnegative whenever the footprint contains the sensor reference.
terrain::Grid relief_under_box(const terrain::Grid &dem, const Footprint &footprint);

// Lowest admissible elevation of the sensor reference [m]; NaN where unknown.
terrain::Grid clearance_floor(const terrain::Grid &dem, const terrain::Grid &relief,
                              const Envelope &envelope, const Margins &margins);

// Relief the nominal standoff can absorb: nominal - bottom_below_sensor - vertical
// margin [m]. Zero or negative means that even a flat seabed violates the margin.
double standoff_reserve(const Envelope &envelope, const Margins &margins, double nominal_m);

// Height the sensor must gain above the nominal standoff [m]; NaN where unknown.
terrain::Grid required_lift(const terrain::Grid &relief, double reserve_m);

// Feasibility code per node for one product.
terrain::Grid classify(const terrain::Grid &dem, const terrain::Grid &relief,
                       const Envelope &envelope, const Margins &margins, const Standoff &standoff);

// Steepest plane [rad] on which the nominal standoff keeps the margins, for a box
// centred on the sensor reference. delta is the angle between heading and upslope.
double critical_slope(const Envelope &envelope, const Margins &margins, double nominal_m,
                      double delta_rad);

// Largest camera range that still puts pixels_across on feature_width, from the
// ground sampling distance at a reference range (surface facing the camera).
double max_range_from_pixel(double feature_width_m, double pixels_across, double gsd_at_reference_m,
                            double reference_range_m);

// Largest nadir range at which both beam footprint axes meet their limits.
// Unsteered beam on a surface normal to it: optimistic for outer beams and slopes.
double max_range_from_beam(double limit_along_m, double limit_across_m, double beamwidth_along_deg,
                           double beamwidth_across_deg);

struct Counts {
    std::size_t nominal = 0, liftable = 0, unreachable_overhead = 0, unknown = 0;
    std::size_t known() const { return nominal + liftable + unreachable_overhead; }
    std::size_t valid() const { return known() + unknown; }
};
Counts count(const terrain::Grid &classes);

struct HeadingScreen {
    double heading_rad = 0.0;
    Counts counts;
    double max_lift_m = 0.0; // NaN when no node is known at this heading
};

struct HeadingSweep {
    std::vector<HeadingScreen> headings;
    // Single heading with the most nominal nodes, then the fewest unreachable, then the first.
    std::size_t best_fixed = 0;
    terrain::Grid best_fixed_relief;
    // Per node, the least relief over the headings known there and the heading giving
    // it [rad]. Where several headings are already nominal the choice is not a preference.
    terrain::Grid per_cell_relief, per_cell_heading;
    Counts per_cell_counts;
};

// Equally spaced headings [rad] from 0 over half a turn, or a full turn. Half a
// turn is complete only for a box centred on the sensor reference.
std::vector<double> sweep_headings(double step_deg, bool full_turn);

HeadingSweep screen_headings(const terrain::Grid &dem, double cell_m, const Envelope &envelope,
                             const Margins &margins, const Standoff &standoff,
                             const std::vector<double> &headings_rad,
                             Support support = Support::bilinear);

} // namespace offline::clearance
