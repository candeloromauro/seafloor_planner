#include "offline/segmentation.hpp"
#include "filters.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <set>
#include <stdexcept>

namespace offline::terrain {
namespace {

struct Region {
    int parent = 0, nodes = 1, cls = 0;
    std::size_t area = 0;
};

class Components {
public:
    explicit Components(const Labels& labels, const Grid& policy) {
        std::map<int, std::array<std::size_t, 5>> counts;
        for (std::size_t i = 0; i < labels.values.size(); ++i) if (labels.values[i]) {
            const int id = labels.values[i];
            auto& region = regions[id];
            region.parent = id;
            ++region.area;
            ++counts[id][static_cast<int>(policy.values[i])];
        }
        for (auto& entry : regions) {
            const auto& n = counts.at(entry.first);
            for (int c = 1; c <= 4; ++c)
                if (n[c] && (!entry.second.cls || n[c] > n[entry.second.cls])) entry.second.cls = c;
        }
    }

    int find(int id) {
        while (regions.at(id).parent != id) {
            regions.at(id).parent = regions.at(regions.at(id).parent).parent;
            id = regions.at(id).parent;
        }
        return id;
    }

    int join(int a, int b, int cls) {
        a = find(a); b = find(b);
        if (a == b) return a;
        if (regions.at(a).nodes < regions.at(b).nodes) std::swap(a, b);
        // Snapshot the old areas before mutating a root. Class choice must use
        // pre-merge areas, not the newly accumulated area of the union-find root.
        const auto area = regions.at(a).area + regions.at(b).area;
        regions.at(b).parent = a;
        regions.at(a).nodes += regions.at(b).nodes;
        regions.at(a).area = area;
        regions.at(a).cls = cls;
        return a;
    }

    std::vector<int> roots() {
        std::set<int> unique;
        for (const auto& entry : regions) unique.insert(find(entry.first));
        return {unique.begin(), unique.end()};
    }
    std::map<int, Region> regions;
};

struct Edge { int a, b; double strength = 0; std::size_t count = 0; };

std::vector<Edge> boundary_strengths(const Labels& labels, const Grid& slope) {
    using namespace detail;
    const std::vector<double> derivative{-1, 0, 1}, average{1, 2, 1};
    auto dx = correlate_axis(correlate_axis(slope, derivative, 1, Boundary::nearest), average, 0, Boundary::nearest);
    auto dy = correlate_axis(correlate_axis(slope, derivative, 0, Boundary::nearest), average, 1, Boundary::nearest);
    Grid gradient(slope.rows, slope.cols);
    for (std::size_t i = 0; i < gradient.values.size(); ++i)
        if (std::isfinite(slope.values[i])) gradient.values[i] = std::hypot(dx.values[i] / 8.0f, dy.values[i] / 8.0f);
    std::vector<Edge> edges;
    std::map<std::pair<int, int>, std::size_t> lookup;
    const auto accumulate = [&](std::size_t i, std::size_t j) {
        int a = labels.values[i], b = labels.values[j];
        if (!a || !b || a == b) return;
        const float x = gradient.values[i], y = gradient.values[j];
        const int count = static_cast<int>(std::isfinite(x)) + static_cast<int>(std::isfinite(y));
        if (!count) return;
        const float value = ((std::isfinite(x) ? x : 0) + (std::isfinite(y) ? y : 0)) / count;
        if (a > b) std::swap(a, b);
        const auto inserted = lookup.emplace(std::make_pair(a, b), edges.size());
        if (inserted.second) edges.push_back({a, b, 0, 0});
        auto& edge = edges[inserted.first->second];
        edge.strength += value;
        ++edge.count;
    };
    // Preserve the Python insertion order, including ties in the later stable
    // strength sort: first vertical neighbors, then horizontal neighbors.
    for (int r = 1; r < labels.rows; ++r) for (int c = 0; c < labels.cols; ++c)
        accumulate(labels.index(r, c), labels.index(r - 1, c));
    for (int r = 0; r < labels.rows; ++r) for (int c = 1; c < labels.cols; ++c)
        accumulate(labels.index(r, c), labels.index(r, c - 1));
    for (auto& edge : edges) edge.strength /= edge.count;
    return edges;
}

double percentile(std::vector<double> values, double percent) {
    if (values.empty()) return std::numeric_limits<double>::infinity();
    std::sort(values.begin(), values.end());
    const double index = percent / 100.0 * (values.size() - 1);
    const auto lo = static_cast<std::size_t>(std::floor(index)), hi = static_cast<std::size_t>(std::ceil(index));
    const double fraction = index - lo;
    // NumPy's linear interpolation selects the numerically closer endpoint.
    const double delta = values[hi] - values[lo];
    return fraction >= 0.5 ? values[hi] - delta * (1 - fraction) : values[lo] + delta * fraction;
}

std::vector<Edge> component_edges(const std::vector<Edge>& source, Components& components) {
    std::vector<Edge> result;
    std::map<std::pair<int, int>, std::size_t> lookup;
    for (const auto& edge : source) {
        int a = components.find(edge.a), b = components.find(edge.b);
        if (a == b) continue;
        if (a > b) std::swap(a, b);
        const auto inserted = lookup.emplace(std::make_pair(a, b), result.size());
        if (inserted.second) result.push_back({a, b, 0, 0});
        auto& merged = result[inserted.first->second];
        merged.strength += edge.strength;
        ++merged.count;
    }
    // This is the existing equal-edge weighting, NOT boundary-length weighting.
    for (auto& edge : result) edge.strength /= edge.count;
    return result;
}

int absorb_small(Components& components, const std::vector<Edge>& edges, std::size_t minimum,
                 const MergeTuning& tuning) {
    if (!minimum) return 0;
    int absorbed = 0;
    for (int pass = 0; pass < tuning.absorption_passes; ++pass) {
        std::vector<int> small;
        for (int root : components.roots()) if (components.regions.at(root).area < minimum) small.push_back(root);
        if (small.empty()) break;
        const auto neighbors = component_edges(edges, components);
        if (neighbors.empty()) break;
        std::vector<double> strengths;
        for (const auto& edge : neighbors) strengths.push_back(edge.strength);
        const double penalty = tuning.class_penalty_factor * percentile(strengths, tuning.penalty_percentile);
        // Keep the adjacency snapshot for the duration of this pass. This is
        // a heuristic, not a guarantee of the minimum area or the earlier cap.
        for (int root : small) {
            // Eligibility belongs to the current union, not to the queued ID.
            // It may already have grown enough as a result of an earlier join.
            const int a = components.find(root);
            if (components.regions.at(a).area >= minimum) continue;
            int best = 0;
            double best_score = std::numeric_limits<double>::infinity();
            for (const auto& edge : neighbors) {
                const int other = edge.a == root ? edge.b : edge.b == root ? edge.a : 0;
                if (!other) continue;
                const double score = edge.strength + (components.regions.at(root).cls == components.regions.at(other).cls ? 0 : penalty);
                if (score < best_score) { best_score = score; best = other; }
            }
            if (!best) continue;
            const int b = components.find(best);
            if (a == b) continue;
            const auto& left = components.regions.at(a);
            const auto& right = components.regions.at(b);
            const int cls = right.area >= left.area ? right.cls : left.cls;
            components.join(a, b, cls);
            ++absorbed;
        }
    }
    return absorbed;
}
} // namespace

void validate(const MergeSettings& settings, double cell) {
    validate_tuning(settings.tuning);
    if (!std::isfinite(cell) || cell <= 0 || !std::isfinite(settings.boundary_percentile) ||
        settings.boundary_percentile < 0 || settings.boundary_percentile > 100 ||
        !std::isfinite(settings.area_cap_m2) || settings.area_cap_m2 <= 0 ||
        !std::isfinite(settings.min_area_m2) || settings.min_area_m2 < 0 ||
        !std::isfinite(settings.min_area_floor_m2) || settings.min_area_floor_m2 < 0)
        throw std::invalid_argument("Invalid merge areas or boundary percentile");
    for (double area : {settings.area_cap_m2, settings.min_area_m2, settings.min_area_floor_m2})
        if (!std::isfinite(area / (cell * cell)) || area / (cell * cell) > std::numeric_limits<int>::max())
            throw std::invalid_argument("Merge area exceeds implementation cell-count limit");
}

MergeResult merge_superpixels(const Labels& labels, const Grid& policy, const Grid& slope,
                              double cell, const MergeSettings& settings) {
    validate(labels); validate(policy); validate(slope); validate(settings, cell);
    if (labels.rows != policy.rows || labels.cols != policy.cols || labels.rows != slope.rows || labels.cols != slope.cols)
        throw std::invalid_argument("Merge inputs must have identical shapes");
    for (std::size_t i = 0; i < policy.values.size(); ++i) {
        const float cls = policy.values[i];
        if (!std::isfinite(cls) || cls < 0 || cls > 4 || std::floor(cls) != cls)
            throw std::invalid_argument("Invalid policy class in region merge");
        if (labels.values[i] && (!cls || !std::isfinite(slope.values[i])))
            throw std::invalid_argument("Every superpixel cell must have a finite slope and nonzero policy");
    }
    Components components(labels, policy);
    const auto edges = boundary_strengths(labels, slope);
    std::array<std::vector<double>, 5> strengths;
    for (const auto& edge : edges) {
        const int cls = components.regions.at(edge.a).cls;
        if (cls > 0 && cls == components.regions.at(edge.b).cls) {
            strengths[cls].push_back(edge.strength);
            strengths[0].push_back(edge.strength);
        }
    }
    std::array<double, 5> threshold;
    threshold[0] = percentile(strengths[0], settings.boundary_percentile);
    for (int cls = 1; cls <= 4; ++cls)
        threshold[cls] = strengths[cls].empty() ? threshold[0] : percentile(strengths[cls], settings.boundary_percentile);
    const double pixels_per_m2 = 1.0 / (cell * cell);
    const auto cap = static_cast<std::size_t>(std::nearbyint(settings.area_cap_m2 * pixels_per_m2));
    const auto minimum = static_cast<std::size_t>(std::max(std::nearbyint(settings.min_area_m2 * pixels_per_m2),
                                                          std::ceil(settings.min_area_floor_m2 * pixels_per_m2)));
    auto sorted_edges = edges;
    std::stable_sort(sorted_edges.begin(), sorted_edges.end(), [](const Edge& a, const Edge& b) { return a.strength < b.strength; });
    for (const auto& edge : sorted_edges) {
        const int a = components.find(edge.a), b = components.find(edge.b);
        const int cls = components.regions.at(a).cls;
        if (a != b && cls > 0 && cls == components.regions.at(b).cls && edge.strength <= threshold[cls] &&
            components.regions.at(a).area + components.regions.at(b).area <= cap) components.join(a, b, cls);
    }
    const int absorbed = absorb_small(components, edges, minimum, settings.tuning);
    MergeResult result{Labels(labels.rows, labels.cols), {}, absorbed};
    std::map<int, int> remap;
    for (int root : components.roots()) {
        const int id = static_cast<int>(remap.size() + 1);
        remap[root] = id;
        result.classes[id] = components.regions.at(root).cls;
    }
    for (std::size_t i = 0; i < labels.values.size(); ++i)
        if (labels.values[i]) result.labels.values[i] = remap.at(components.find(labels.values[i]));
    return result;
}

} // namespace offline::terrain
