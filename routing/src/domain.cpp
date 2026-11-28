#include "domain.hpp"
#include <algorithm>
#include <limits>
#include <numeric>
#include <ogr_api.h>
#include <stdexcept>
#include <tuple>

namespace offline::route {
namespace {
double linear_length(const OGRGeometry &g) {
    if (OGR_GT_IsCurve(g.getGeometryType()))
        return g.toCurve()->get_Length();
    if (OGR_GT_IsSubClassOf(g.getGeometryType(), wkbGeometryCollection)) {
        double sum = 0;
        for (const auto *part : *g.toGeometryCollection())
            sum += linear_length(*part);
        return sum;
    }
    return 0;
}
double outside(const OGRLineString &l, const OGRGeometry &polygon) {
    Geometry diff(l.Difference(&polygon));
    if (!diff)
        throw std::runtime_error("Cannot check polygon difference");
    return linear_length(*diff);
}
void collect_lines(const OGRGeometry &g, XY axis, std::vector<Line> &lines) {
    if (g.IsEmpty())
        return;
    if (wkbFlatten(g.getGeometryType()) == wkbLineString) {
        const auto *l = g.toLineString();
        if (l->get_Length() < 1e-5)
            return;
        int last = l->getNumPoints() - 1;
        Line s{{l->getX(0), l->getY(0)}, {l->getX(last), l->getY(last)}};
        if (dot(s.end - s.start, axis) < 0)
            std::swap(s.start, s.end);
        lines.push_back(s);
    } else if (OGR_GT_IsSubClassOf(g.getGeometryType(), wkbGeometryCollection))
        for (const auto *part : *g.toGeometryCollection())
            collect_lines(*part, axis, lines);
}
struct Fragment {
    Line line;
    int lane;
    double a, b;
};
// At a notch a sweep line can split. Match overlapping intervals across
// adjacent lanes before flattening the groups for the turn-cost search.
std::vector<Line> group_fragments(const std::vector<Fragment> &f, double max_gap) {
    std::vector<int> parent(f.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto root = [&](int i) {
        while (i != parent[i]) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (std::size_t left = 0; left < f.size();) {
        std::size_t mid = left;
        while (mid < f.size() && f[mid].lane == f[left].lane)
            ++mid;
        if (mid == f.size())
            break;
        std::size_t right = mid;
        while (right < f.size() && f[right].lane == f[mid].lane)
            ++right;
        std::vector<std::tuple<double, double, double, int, int>> pairs;
        if (f[mid].lane == 1 + f[left].lane)
            for (auto i = left; i < mid; ++i)
                for (auto j = mid; j < right; ++j) {
                    double gap = std::max({0., f[i].a - f[j].b, f[j].a - f[i].b});
                    if (gap <= max_gap)
                        pairs.emplace_back(
                            gap, -std::max(0., std::min(f[i].b, f[j].b) - std::max(f[i].a, f[j].a)),
                            std::abs((f[i].a + f[i].b - f[j].a - f[j].b) / 2), int(i), int(j));
                }
        std::sort(pairs.begin(), pairs.end());
        std::vector<bool> used(right - left);
        for (auto [gap, overlap, dist, i, j] : pairs)
            if (!used[i - left] && !used[j - left]) {
                parent[root(i)] = root(j);
                used[i - left] = used[j - left] = true;
            }
        left = mid;
    }
    std::vector<std::vector<Line>> groups;
    std::vector<int> group(f.size(), -1);
    for (int i = 0; i < int(f.size()); ++i) {
        int k = root(i);
        if (group[k] < 0) {
            group[k] = int(groups.size());
            groups.emplace_back();
        }
        groups[group[k]].push_back(f[i].line);
    }
    std::vector<Line> result;
    for (const auto &g : groups)
        result.insert(result.end(), g.begin(), g.end());
    return result;
}
} // namespace
OGRLineString polyline(const Curve &c, double step) {
    OGRLineString line;
    for (auto p : c.sample(step))
        line.addPoint(p.x, p.y);
    return line;
}
Domain::Domain(Geometry polygon, double width, const Options &o)
    : target(std::move(polygon)), options(o) {
    if (!target || wkbFlatten(target->getGeometryType()) != wkbPolygon || target->IsEmpty() ||
        !target->IsValid())
        throw std::invalid_argument("Expected one valid nonempty planar AOI polygon");
    validate(o);
    if (!(width >= 0) || !std::isfinite(width))
        throw std::invalid_argument("Invalid maneuver allowance");
    transit.reset(target->Buffer(width, 32));
    if (transit)
        guarded.reset(transit->Buffer(-o.guard_m, 16));
    if (!guarded || guarded->IsEmpty())
        throw std::runtime_error("Maneuver guard leaves no permitted domain");
    prepared_guard.reset(OGRCreatePreparedGeometry(OGRGeometry::ToHandle(guarded.get())));
    if (!prepared_guard)
        throw std::runtime_error("Prepared polygon checks require GEOS-enabled GDAL");
}
bool Domain::inside(const Curve &c) const {
    if (c.stationary_yaw) {
        OGRPoint point(c.start.x, c.start.y);
        return !guarded->Disjoint(&point);
    }
    auto l = polyline(c, options.check_step_m);
    return OGRPreparedGeometryContains(prepared_guard.get(), OGRGeometry::ToHandle(&l)) ||
           (!guarded->Disjoint(&l) && outside(l, *guarded) == 0);
}
std::vector<XY> Domain::vias() const {
    if (options.via_trials == 0) return {};
    OGREnvelope box;
    transit->getEnvelope(&box);
    Geometry edge(transit->Boundary());
    if (!edge)
        throw std::runtime_error("Missing transit boundary");
    std::vector<XY> points;
    const double nx = std::ceil((box.MaxX - box.MinX) / options.grid_m),
                 ny = std::ceil((box.MaxY - box.MinY) / options.grid_m);
    if (!(nx >= 1 && ny >= 1 && nx * ny <= 1000000))
        throw std::invalid_argument("Invalid or oversized detour grid");
    for (int i = 0; i < nx; ++i)
        for (int j = 0; j < ny; ++j) {
            OGRPoint p(box.MinX + i * options.grid_m, box.MinY + j * options.grid_m);
            if (transit->Contains(&p) && edge->Distance(&p) > options.tuning.via_edge_clearance_radii * options.radius_m)
                points.push_back({p.getX(), p.getY()});
        }
    return points;
}
std::vector<Line> Domain::strips(double heading, double spacing, double phase) const {
    if (!std::isfinite(heading) || !(spacing > 0) || !std::isfinite(spacing) ||
        !(std::abs(phase) <= 0.5))
        throw std::invalid_argument("Invalid sweep heading, spacing or phase");
    // Use the reference's zero-setback polygon for strip placement. GEOS
    // can reorder ring vertices; this also fixes the phase origin at large eastings.
    Geometry setback(target->Buffer(0));
    Geometry sweep(setback ? target->Intersection(setback.get()) : nullptr);
    if (!sweep || wkbFlatten(sweep->getGeometryType()) != wkbPolygon)
        throw std::runtime_error("Invalid zero-setback domain");
    const auto *ring = sweep->toPolygon()->getExteriorRing();
    XY origin{};
    for (int i = 0; i < ring->getNumPoints(); ++i)
        origin = origin + XY{ring->getX(i), ring->getY(i)};
    origin = (1. / ring->getNumPoints()) * origin;
    XY axis = direction_degrees(heading), n = normal(axis);
    double low = std::numeric_limits<double>::infinity(), high = -low, span = 0;
    for (int i = 0; i < ring->getNumPoints(); ++i) {
        XY d = XY{ring->getX(i), ring->getY(i)} - origin;
        low = std::min(low, dot(d, n));
        high = std::max(high, dot(d, n));
        span = std::max(span, norm(d));
    }
    const double ratio = (high - low) / spacing;
    // Projection and subtraction at large map coordinates can move an exact
    // multiple of the spacing a few ulps above an integer. Allow for input
    // coordinate precision, but never round away a meaningful fraction of a lane.
    const double scale = std::max({std::abs(origin.x), std::abs(origin.y), span});
    const double tolerance = std::min(1e-7, 8 * std::numeric_limits<double>::epsilon() *
                                                   (scale / spacing + std::max(1., ratio)));
    const double nearest = std::round(ratio);
    const double count = std::max(1., nearest >= 1 && std::abs(ratio - nearest) <= tolerance
                                          ? nearest : std::ceil(ratio));
    if (!std::isfinite(ratio) || count > 250)
        throw std::invalid_argument("Survey exceeds the 250-strip closed-search limit");
    std::vector<Fragment> fragments;
    for (int lane = 0; lane < int(count); ++lane) {
        const XY center = origin + ((high + low) / 2 + (lane - (count - 1) / 2 + phase) * spacing) * n;
        // Always span the polygon, even if the reference clipping extent is smaller.
        const double reach = std::max(options.tuning.clipping_min_half_length_m, span + spacing);
        const XY a = center - reach * axis, b = center + reach * axis;
        OGRLineString line;
        line.addPoint(a.x, a.y);
        line.addPoint(b.x, b.y);
        Geometry cut(sweep->Intersection(&line));
        if (!cut)
            throw std::runtime_error("Strip clipping failed");
        std::vector<Line> clipped;
        collect_lines(*cut, axis, clipped);
        std::sort(clipped.begin(), clipped.end(),
                  [&](Line x, Line y) { return dot(x.start, axis) < dot(y.start, axis); });
        for (auto s : clipped) {
            s.lane = lane;
            double u = dot(s.start - origin, axis), v = dot(s.end - origin, axis);
            if (lane % 2)
                std::swap(s.start, s.end);
            fragments.push_back({s, lane, u, v});
            if (fragments.size() > 250)
                throw std::invalid_argument("Too many clipped survey fragments");
        }
    }
    return group_fragments(fragments, options.tuning.fragment_gap_spacings * spacing);
}

Checks check_route(const std::vector<Leg> &legs, const Domain &domain, Pose gate, bool allow_pivots) {
    if (legs.empty())
        throw std::invalid_argument("Empty route");
    Checks checks;
    auto degrees = [](XY a, XY b) { return std::abs(std::atan2(cross(a, b), dot(a, b))) * 180 / pi; };
    Pose prev = gate;
    Geometry boundary(domain.target->Boundary()), tolerant(domain.target->Buffer(1e-7));
    if (!boundary || !tolerant)
        throw std::runtime_error("Cannot construct validation geometry");
    for (const auto &leg : legs) {
        const Curve &c = leg.curve;
        checks.gap = std::max(checks.gap, norm(c.start - prev.point));
        checks.join_deg = std::max(checks.join_deg, degrees(prev.tangent, direction(c.heading)));
        if (c.stationary_yaw) {
            if (!allow_pivots || leg.kind == "survey" || c.length != 0 || norm(c.start - c.end) != 0 ||
                !std::isfinite(c.sweep) || !std::isfinite(c.heading) || !domain.inside(c))
                throw std::runtime_error("Invalid stationary yaw maneuver");
            prev = {c.end, direction(c.heading + c.sweep)};
            continue;
        }
        checks.max_curvature = std::max(checks.max_curvature, c.max_curvature);
        auto l = polyline(c, domain.options.check_step_m);
        checks.outside_target += outside(l, *domain.target);
        checks.outside_transit += outside(l, *domain.transit);
        if (leg.kind == "survey") {
            checks.survey_outside += outside(l, *tolerant);
            for (XY xy : {c.start, c.end}) {
                OGRPoint p(xy.x, xy.y);
                checks.endpoint_error = std::max(checks.endpoint_error, boundary->Distance(&p));
            }
        }
        prev = {c.end, direction(c.heading + c.sweep)};
    }
    checks.gate_error =
        std::max(norm(legs.front().curve.start - gate.point), norm(prev.point - gate.point));
    checks.gate_deg = std::max(degrees(direction(legs.front().curve.heading), gate.tangent),
                               degrees(prev.tangent, gate.tangent));
    const double join_tolerance_deg = std::acos(1 - 1e-6) * 180 / pi;
    if (checks.gap > 1e-6 || checks.gate_error > 1e-6 || checks.gate_deg > 1e-3 ||
        checks.join_deg > join_tolerance_deg || checks.endpoint_error > 1e-6 ||
        checks.survey_outside > 1e-5 || checks.outside_transit > 1e-6 ||
        checks.max_curvature > (1 + 1e-8) / domain.options.radius_m)
        throw std::runtime_error("Closed route failed final planar validation");
    return checks;
}
} // namespace offline::route
