#pragma once
#include "offline/planar_route.hpp"
#include <memory>
#include <ogr_geometry.h>
namespace offline::route {
using Geometry = std::unique_ptr<OGRGeometry>;
// The survey target and permitted centre-line domain are deliberately separate.
struct Domain {
    Geometry target, transit, guarded;
    OGRPreparedGeometryUniquePtr prepared_guard;
    Options options;
    Domain(Geometry polygon, double maneuver_buffer_m, const Options &);
    bool inside(const Curve &) const;
    std::vector<XY> vias() const;
    std::vector<Line> strips(double heading_deg, double spacing_m, double phase) const;
};
OGRLineString polyline(const Curve &, double step);
struct Checks {
    double gap = 0, join_deg = 0, gate_error = 0, gate_deg = 0, max_curvature = 0;
    double outside_target = 0, outside_transit = 0, survey_outside = 0, endpoint_error = 0;
};
Checks check_route(const std::vector<Leg> &, const Domain &, Pose gate, bool allow_pivots = false);
} // namespace offline::route
