#include "offline/survey_strips.hpp"
#include "strip_geometry.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace offline::terrain {
namespace {
constexpr double pi = 3.14159265358979323846;
using XY = PointXY;
double dot(XY a, XY b) { return a.x * b.x + a.y * b.y; }
double cross(XY a, XY b, XY c) { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); }
double axial(double a) { return std::fmod(std::fmod(a, 180.0) + 180.0, 180.0); }

// Only the leftmost and rightmost occupied cells in each row can contribute
// vertices to the convex hull. Test each hull edge for the minimum-area box.
double global_heading(const Labels &mask) {
    std::vector<XY> points;
    for (int r = 0; r < mask.rows; ++r) {
        int left = mask.cols, right = -1;
        for (int c = 0; c < mask.cols; ++c)
            if (mask(r, c)) {
                left = std::min(left, c);
                right = c;
            }
        if (right < 0)
            continue;
        for (double y : {-double(r), -double(r + 1)})
            for (double x : {double(left), double(right + 1)})
                points.push_back({x, y});
    }
    if (points.empty())
        throw std::invalid_argument("No support for global survey strips");
    std::sort(points.begin(), points.end(),
              [](XY p, XY q) { return p.x != q.x ? p.x < q.x : p.y < q.y; });
    points.erase(
        std::unique(points.begin(), points.end(), [](XY a, XY b) { return a.x == b.x && a.y == b.y; }),
        points.end());
    auto half = [](auto first, auto last) {
        std::vector<XY> out;
        for (; first != last; ++first) {
            while (out.size() >= 2 && cross(out[out.size() - 2], out.back(), *first) <= 0)
                out.pop_back();
            out.push_back(*first);
        }
        out.pop_back();
        return out;
    };
    auto hull = half(points.begin(), points.end()), upper = half(points.rbegin(), points.rend());
    hull.insert(hull.end(), upper.begin(), upper.end());
    double best = std::numeric_limits<double>::infinity(), heading = 0;
    for (std::size_t i = 0; i < hull.size(); ++i) {
        const auto a = hull[i], b = hull[(i + 1) % hull.size()];
        const double dx = b.x - a.x, dy = b.y - a.y, len = std::hypot(dx, dy);
        XY u{dx / len, dy / len}, v{-u.y, u.x};
        double l = dot(a, u), h = l, bottom = dot(a, v), top = bottom;
        for (auto p : hull) {
            l = std::min(l, dot(p, u));
            h = std::max(h, dot(p, u));
            bottom = std::min(bottom, dot(p, v));
            top = std::max(top, dot(p, v));
        }
        const double width = h - l, height = top - bottom, area = width * height;
        double angle = axial(std::atan2(dy, dx) * 180 / pi + (height > width ? 90 : 0));
        // Equal-area solutions have no scientific preference; choose a stable axis.
        if (area < best - 1e-9 || (std::abs(area - best) <= 1e-9 && angle < heading)) {
            best = area;
            heading = angle;
        }
    }
    return heading;
}

// Clip a parametric line to one closed square by intersecting its x/y slabs.
// The union of the resulting intervals is the intersection with the raster
// footprint, including holes and concave notches (no polygon approximation).
bool clip_axis(double origin, double direction, double lo, double hi, double &begin, double &end) {
    if (direction == 0)
        return origin >= lo && origin <= hi;
    double a = (lo - origin) / direction, b = (hi - origin) / direction;
    if (a > b)
        std::swap(a, b);
    begin = std::max(begin, a);
    end = std::min(end, b);
    return end > begin;
}

StripPattern clip_pattern(const std::vector<int> &cells, int cols, double cell, int piece, int parent,
                          double heading, double spacing, double min_length, double margin) {
    if (!(spacing > 0) || !std::isfinite(spacing) || !std::isfinite(heading) || cells.empty())
        throw std::invalid_argument("Invalid survey strip geometry");
    heading = axial(heading);
    XY u{std::cos(heading * pi / 180), std::sin(heading * pi / 180)};
    if (std::abs(u.x) < 1e-14)
        u.x = 0;
    if (std::abs(u.y) < 1e-14)
        u.y = 0;
    XY v{-u.y, u.x};
    const double half = 0.5 * strips::projected_cell_span(cell, v.x, v.y);
    auto center = [&](int i) { return XY{(i % cols + 0.5) * cell, -(i / cols + 0.5) * cell}; };
    double low = dot(center(cells.front()), v) - half, high = low + 2 * half;
    for (int i : cells) {
        const double d = dot(center(i), v);
        low = std::min(low, d - half);
        high = std::max(high, d + half);
    }
    StripPattern pattern{piece, parent, heading, spacing, min_length, 0, {}};
    const double width = high - low;
    // Preserve the existing centred coverage layout. Reduce the lane count
    // only when its two outer lines would violate the requested side margins.
    const double count = std::min(std::ceil(width / spacing), strips::lane_capacity(width, spacing, margin));
    if (count == 0) return pattern;
    if (!std::isfinite(count) || count > 1000000)
        throw std::invalid_argument("Too many parallel survey lanes");
    const int lanes = std::max(1, static_cast<int>(count));
    const double first = 0.5 * (low + high - (lanes - 1) * spacing);
    using Interval = std::pair<double, double>;
    std::vector<std::vector<Interval>> hits(lanes);
    for (int i : cells) {
        const auto p = center(i);
        const double d = dot(p, v);
        // Only nearby lanes can cross this cell. Include a neighbouring index
        // in the search to avoid rounding a boundary hit out of consideration.
        // Clamp before converting: a large margin can leave a single lane
        // even when the cell is billions of nominal spacings away from it.
        const int from = static_cast<int>(std::clamp(std::floor((d - half - first) / spacing) - 1,
                                                     0., static_cast<double>(lanes)));
        const int to = static_cast<int>(std::clamp(std::ceil((d + half - first) / spacing) + 1,
                                                   -1., static_cast<double>(lanes - 1)));
        for (int k = from; k <= to; ++k) {
            const double offset = first + k * spacing;
            double a = -std::numeric_limits<double>::infinity(), b = -a;
            if (clip_axis(offset * v.x, u.x, p.x - cell / 2, p.x + cell / 2, a, b) &&
                clip_axis(offset * v.y, u.y, p.y - cell / 2, p.y + cell / 2, a, b))
                hits[k].emplace_back(a, b);
        }
    }
    bool reverse = false;
    const double eps =
        64 * std::numeric_limits<double>::epsilon() *
        std::max({1., cell * cols, cell * (1 + *std::max_element(cells.begin(), cells.end()) / cols)});
    for (int k = 0; k < lanes; ++k) {
        auto &intervals = hits[k];
        std::sort(intervals.begin(), intervals.end());
        std::vector<Interval> merged;
        for (auto interval : intervals) {
            if (merged.empty() || interval.first > merged.back().second + eps)
                merged.push_back(interval);
            else
                merged.back().second = std::max(merged.back().second, interval.second);
        }
        if (reverse)
            std::reverse(merged.begin(), merged.end());
        const double offset = first + k * spacing;
        auto point = [&](double t) { return XY{u.x * t + v.x * offset, u.y * t + v.y * offset}; };
        bool any = false, usable = false;
        for (auto [a, b] : merged) {
            const double length = b - a;
            if (length <= eps)
                continue; // A point contact is not a survey segment.
            if (reverse)
                std::swap(a, b);
            pattern.strips.push_back({k + 1, point(a), point(b), length});
            any = true;
            usable |= length + 1e-9 >= min_length;
        }
        pattern.usable_lanes += usable;
        if (any)
            reverse = !reverse;
    }
    return pattern;
}
} // namespace

std::vector<StripPattern> make_survey_strips(const PlanningRegions &regions, double cell,
                                             const CleanupSettings &settings) {
    validate(regions.pieces);
    if (!(cell > 0) || !std::isfinite(cell) || settings.min_line_length_m < 0 ||
        !std::isfinite(settings.min_line_length_m) || settings.margin_m < 0 || !std::isfinite(settings.margin_m) ||
        regions.pieces.values.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Invalid survey strip dimensions");
    std::map<int, std::vector<int>> members;
    std::vector<int> all;
    for (int i = 0; i < static_cast<int>(regions.pieces.values.size()); ++i) {
        const int id = regions.pieces.values[i];
        if (id > 0) {
            all.push_back(i);
            members[id].push_back(i);
        }
    }
    std::vector<StripPattern> patterns;
    if (all.empty())
        return patterns;
    auto add = [&](const auto &cells, int id, int parent, double heading, double spacing) {
        patterns.push_back(clip_pattern(cells, regions.pieces.cols, cell, id, parent, heading, spacing,
                                        settings.min_line_length_m, settings.margin_m));
    };
    add(all, 0, 0, global_heading(regions.pieces), settings.swath_m);
    for (const auto &row : regions.piece_rows)
        add(members.at(row.id), row.id, regions.piece_parent.at(row.id), row.heading_deg, row.spacing_m);
    return patterns;
}
} // namespace offline::terrain
