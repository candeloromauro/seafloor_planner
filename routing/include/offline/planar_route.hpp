#pragma once

#include "offline/route_tuning.hpp"
#include <array>
#include <cmath>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace offline::route {
constexpr double pi = 3.14159265358979323846, tau = 2 * pi;
struct XY {
    double x = 0, y = 0;
};
inline XY operator+(XY a, XY b) { return {a.x + b.x, a.y + b.y}; }
inline XY operator-(XY a, XY b) { return {a.x - b.x, a.y - b.y}; }
inline XY operator*(double k, XY a) { return {k * a.x, k * a.y}; }
inline double dot(XY a, XY b) { return a.x * b.x + a.y * b.y; }
inline double cross(XY a, XY b) { return a.x * b.y - a.y * b.x; }
inline double norm(XY a) { return std::hypot(a.x, a.y); }
inline XY normal(XY a) { return {-a.y, a.x}; }
inline XY direction(double h) { return {std::cos(h), std::sin(h)}; }
// Counterclockwise from east; a full turn is identical, including at cardinal axes.
XY direction_degrees(double heading);
inline double angle(XY v) { return std::atan2(v.y, v.x); }
XY unit(XY a);
struct Pose {
    XY point, tangent;
};
struct Line {
    XY start, end;
    int lane = -1; // Zero-based sweep offset; fragments of one clipped lane share this ID.
};

// A nonzero sweep describes two mirrored Fermat halves. Headings are radians
// CCW from East. The fraction runs in regular spiral parameter, not arc length.
struct Curve {
    XY start, end;
    double heading, sweep, scale, u_max, length, max_curvature;
    bool stationary_yaw = false; // sweep is then body yaw at one point, not spatial curvature.
    static Curve straight(XY p, XY q);
    static Curve fermat(XY p, XY q, double heading, double sweep);
    XY at(double fraction) const;
    std::vector<XY> sample(double step) const;
};
using Link = std::vector<Curve>;
double length(const Link &link);

struct Options {
    double radius_m = 2, check_step_m = 0.15, guard_m = 0.01, grid_m = 12;
    std::vector<double> scaffold_factors{2, 2.5};
    int via_trials = 12, neighbors = 8, passes = 25;
    RouteTuning tuning;
};
using Inside = std::function<bool(const Curve &)>;
void validate(const Options &);
// A missing link means no candidate in the finite search passed; it is not
// permission to insert a straight fallback, or proof of infeasibility.
std::optional<Link> connect(Pose from, Pose to, const Options &, const Inside &,
                            const std::vector<XY> &vias);
struct Leg {
    std::string kind;
    Curve curve;
    int survey_lane = -1;
};
enum class TurnMode { planner_selected, adjacent_pivot, adjacent_wide };
std::vector<Leg> adjacent_route(const std::vector<Line> &strips, XY sweep_axis, Pose gate, TurnMode mode,
                                const Options &, const Inside &, const std::vector<XY> &vias);
enum class SequenceMethod { heuristic, exact_fallback };
std::vector<Leg> closed_route(const std::vector<Line> &strips, Pose gate, const Options &,
                              const Inside &, const std::vector<XY> &vias,
                              SequenceMethod *method = nullptr);
} // namespace offline::route
