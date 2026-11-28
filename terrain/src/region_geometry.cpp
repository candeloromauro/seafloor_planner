#include "region_geometry.hpp"
#include "strip_geometry.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace offline::terrain::regions {

Groups group(const Labels &labels) {
    Groups result;
    for (std::size_t i = 0; i < labels.values.size(); ++i)
        if (labels.values[i])
            result[labels.values[i]].push_back(i);
    return result;
}

Mask select(const Labels &labels, int id) {
    Mask result(labels.values.size());
    std::transform(labels.values.begin(), labels.values.end(), result.begin(),
                   [id](int v) { return v == id; });
    return result;
}

Pixels indices(const Mask &mask) {
    Pixels result;
    for (std::size_t i = 0; i < mask.size(); ++i)
        if (mask[i])
            result.push_back(i);
    return result;
}

namespace {
template <class Visit> void adjacent(std::size_t index, int rows, int cols, bool diagonal, Visit visit) {
    const int row = index / cols, col = index % cols;
    for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
            if ((!dx && !dy) || (!diagonal && dx && dy))
                continue;
            const int r = row + dy, c = col + dx;
            if (r >= 0 && c >= 0 && r < rows && c < cols)
                visit(static_cast<std::size_t>(r) * cols + c);
        }
}
} // namespace

std::vector<Pixels> components(Mask mask, int cols, bool diagonals) {
    std::vector<Pixels> result;
    for (std::size_t i = 0; i < mask.size(); ++i)
        if (mask[i]) {
            result.emplace_back(1, i);
            auto &queue = result.back();
            mask[i] = 0;
            for (std::size_t j = 0; j < queue.size(); ++j)
                adjacent(queue[j], mask.size() / cols, cols, diagonals, [&](std::size_t k) {
                    if (mask[k]) {
                        queue.push_back(k);
                        mask[k] = 0;
                    }
                });
        }
    return result;
}

int neighbor(const Labels &labels, const Pixels &source, int id, const std::map<int, int> *classes) {
    // Count each neighbouring pixel once, not once per touching edge.
    std::set<std::size_t> rim;
    for (auto i : source)
        adjacent(i, labels.rows, labels.cols, true, [&](std::size_t k) {
            if (labels.values[k] && labels.values[k] != id)
                rim.insert(k);
        });
    std::map<int, int> counts;
    for (auto i : rim)
        ++counts[labels.values[i]];
    int best = 0;
    std::pair<bool, int> best_score{false, 0};
    for (auto [candidate, count] : counts) {
        std::pair<bool, int> score{classes && classes->at(candidate) == classes->at(id), count};
        if (score > best_score) {
            best_score = score;
            best = candidate;
        }
    }
    return best;
}

Mask morphology(const Mask &src, int cols, int radius, bool dilation, bool ignore_outside) {
    Mask dst(src.size());
    const int rows = src.size() / cols;
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) {
            // Neutral padding for skimage smoothing, zero padding for scipy arm opening.
            bool value = src[static_cast<std::size_t>(r) * cols + c];
            for (int dy = -radius; value != dilation && dy <= radius; ++dy)
                for (int dx = -radius; value != dilation && dx <= radius; ++dx) {
                    if (dy * dy + dx * dx > radius * radius)
                        continue;
                    const int y = r + dy, x = c + dx;
                    const bool bit = y >= 0 && x >= 0 && y < rows && x < cols
                                         ? src[static_cast<std::size_t>(y) * cols + x]
                                         : ignore_outside && !dilation;
                    if (bit == dilation)
                        value = dilation;
                }
            dst[static_cast<std::size_t>(r) * cols + c] = value;
        }
    return dst;
}

Labels smooth(const Labels &source, int radius) {
    if (!radius)
        return source;
    Labels out(source.rows, source.cols);
    auto groups = group(source);
    std::vector<int> order;
    for (const auto &entry : groups)
        order.push_back(entry.first);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return groups.at(a).size() > groups.at(b).size(); });
    for (int id : order) {
        // Closing then opening. Larger regions win where new footprints overlap.
        auto mask = select(source, id);
        for (bool dilation : {true, false, false, true})
            mask = morphology(mask, source.cols, radius, dilation, true);
        if (std::none_of(mask.begin(), mask.end(), [](auto bit) { return bit != 0; }))
            mask = select(source, id);
        for (std::size_t i = 0; i < mask.size(); ++i)
            if (mask[i] && source.values[i] && !out.values[i])
                out.values[i] = id;
    }
    for (std::size_t i = 0; i < out.values.size(); ++i)
        if (!out.values[i])
            out.values[i] = source.values[i];
    return out;
}

RegionSummary measure_region(const Labels &labels, const Pixels &pixels, int id, int cls,
                             const Features &f, double cell, const CleanupSettings &s) {
    const double pi = std::acos(-1.0);
    const auto &rule = s.class_policy.at(cls - 1);
    RegionSummary row{};
    row.id = id;
    row.cls = cls;
    double sine = 0, cosine = 0;
    for (auto i : pixels) {
        const double slope = f.slope.values[i] * 180 / pi;
        row.slope_deg += slope;
        row.vrm += f.vrm.values[i];
        row.bpi_m += f.bpi.values[i];
        const double angle = 2 * (f.aspect.values[i] + (rule.heading_offset_deg * pi / 180));
        const double weight = s.tuning.heading_slope_power == 2 ? slope * slope : std::pow(slope, s.tuning.heading_slope_power);
        sine += weight * std::sin(angle);
        cosine += weight * std::cos(angle);
    }
    row.area_m2 = pixels.size() * cell * cell;
    row.slope_deg /= pixels.size();
    row.vrm /= pixels.size();
    row.bpi_m /= pixels.size();
    const double psi = 0.5 * std::atan2(sine, cosine);
    row.heading_deg = std::fmod(psi * 180 / pi + 360, 360);
    row.spacing_m = rule.spacing_fraction * s.swath_m;
    row.altitude_m = std::max(s.altitude_m - rule.altitude_reduction_m, s.min_altitude_m);
    row.tilt_deg = std::min(s.max_tilt_deg, rule.tilt_follows_slope ? row.slope_deg : rule.fixed_tilt_deg);
    double umin = INFINITY, umax = -INFINITY, vmin = INFINITY, vmax = -INFINITY;
    for (auto i : pixels) {
        const double east = (i % labels.cols + 0.5) * cell;
        const double north = (labels.rows - 0.5 - static_cast<double>(i / labels.cols)) * cell;
        const double u = east * std::cos(psi) + north * std::sin(psi),
                     v = -east * std::sin(psi) + north * std::cos(psi);
        umin = std::min(umin, u);
        umax = std::max(umax, u);
        vmin = std::min(vmin, v);
        vmax = std::max(vmax, v);
    }
    // On a square grid the along-track and cross-track projected cell spans
    // coincide; at 45 degrees each is a diagonal, not a cell side.
    const double span = strips::projected_cell_span(cell, std::cos(psi), std::sin(psi));
    row.width_m = vmax - vmin + span;
    row.length_m = umax - umin + span;
    row.required_width_m = (s.min_lines - 1) * row.spacing_m + 2 * s.margin_m;
    row.required_length_m = std::max(s.min_line_length_m, s.tuning.length_spacing_factor * row.spacing_m);
    const double n = strips::lane_capacity(row.width_m, row.spacing_m, s.margin_m);
    if (!std::isfinite(n) || n > std::numeric_limits<int>::max())
        throw std::invalid_argument("Unrepresentable strip count");
    row.line_count = static_cast<int>(n);
    row.feasible = row.line_count >= s.min_lines && row.width_m + 1e-9 >= row.required_width_m &&
                   row.length_m + 1e-9 >= row.required_length_m;
    return row;
}

std::vector<RegionSummary> summarize(const Labels &labels, const std::map<int, int> &classes,
                                     const Features &f, double cell, const CleanupSettings &s) {
    std::vector<RegionSummary> result;
    for (const auto &[id, pixels] : group(labels)) {
        auto row = measure_region(labels, pixels, id, classes.at(id), f, cell, s);
        row.components = static_cast<int>(components(select(labels, id), labels.cols, true).size());
        result.push_back(row);
    }
    return result;
}
} // namespace offline::terrain::regions
