#include "region_geometry.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace offline::terrain {
namespace {
using namespace regions;

void assign(Labels &labels, const Pixels &cells, int id) {
    for (auto i : cells)
        labels.values[i] = id;
}

int absorb_islands(Labels &labels, double minimum) {
    int changes = 0;
    for (const auto &[id, pixels] : group(labels))
        if (pixels.size() < minimum) {
            // Earlier assignments may have enlarged this candidate.
            const auto current = indices(select(labels, id));
            if (current.size() >= minimum) continue;
            if (const int target = neighbor(labels, current, id, nullptr)) {
                assign(labels, current, target);
                ++changes;
            }
        }
    return changes;
}

int absorb_infeasible(Labels &labels, const std::map<int, int> &classes, const Features &features,
                      double cell, const CleanupSettings &s) {
    if (s.min_lines <= 1)
        return 0;
    int total = 0;
    for (int pass = 0; pass < s.tuning.infeasible_merge_passes; ++pass) {
        auto rows = summarize(labels, classes, features, cell, s);
        std::stable_sort(rows.begin(), rows.end(),
                         [](const auto &a, const auto &b) { return a.area_m2 < b.area_m2; });
        int changed = 0;
        for (const auto &row : rows)
            if (!row.feasible) {
                auto pixels = indices(select(labels, row.id));
                // Earlier merges in this pass may have widened this region or
                // rotated its terrain-derived heading. Its old verdict is stale.
                if (pixels.empty() ||
                    measure_region(labels, pixels, row.id, row.cls, features, cell, s).feasible)
                    continue;
                if (const int target = neighbor(labels, pixels, row.id, s.tuning.prefer_same_class ? &classes : nullptr)) {
                    assign(labels, pixels, target);
                    ++changed;
                }
            }
        total += changed;
        if (!changed)
            break;
    }
    return total;
}

double percentile(const std::vector<double> &sorted, double pct) {
    const double index = pct / 100 * (sorted.size() - 1);
    auto i = static_cast<std::size_t>(index);
    return sorted[i] + (index - i) * (sorted[std::min(i + 1, sorted.size() - 1)] - sorted[i]);
}

int split_lobes(Labels &labels, std::map<int, int> &classes, const Grid &bpi, double cell,
                const CleanupSettings &s) {
    if (!s.split_complex)
        return 0;
    std::vector<double> all;
    for (std::size_t i = 0; i < labels.values.size(); ++i)
        if (labels.values[i])
            all.push_back(bpi.values[i]);
    std::sort(all.begin(), all.end());
    const auto range = [&](const auto &sorted) {
        const double tail = s.tuning.contrast_tail_percentile;
        return percentile(sorted, 100 - tail) - percentile(sorted, tail);
    };
    const double contrast =
        s.split_range_m.value_or(std::max(s.tuning.contrast_floor_m, s.tuning.contrast_range_fraction * range(all)));
    const double child_px = std::max(1., std::ceil(s.child_area_m2 / (cell * cell)));
    int last = *std::max_element(labels.values.begin(), labels.values.end()), children = 0;
    for (const auto &[id, pixels] : group(labels)) {
        const int cls = classes.at(id);
        if (std::find(s.split_classes.begin(), s.split_classes.end(), cls) == s.split_classes.end() ||
            pixels.size() * cell * cell < s.split_area_m2 || pixels.size() < 2 * child_px)
            continue;
        std::vector<double> values;
        for (auto i : pixels)
            values.push_back(bpi.values[i]);
        std::sort(values.begin(), values.end());
        const double low = percentile(values, s.split_quantile),
                     high = percentile(values, 100 - s.split_quantile);
        if (range(values) < contrast || low >= -s.min_abs_bpi_m ||
            high <= s.min_abs_bpi_m)
            continue;
        Mask below(labels.values.size()), above(below.size());
        for (auto i : pixels) {
            below[i] = bpi.values[i] <= low;
            above[i] = bpi.values[i] >= high;
        }
        if (std::count(below.begin(), below.end(), 1) < s.side_fraction * pixels.size() ||
            std::count(above.begin(), above.end(), 1) < s.side_fraction * pixels.size())
            continue;
        for (auto *band : {&below, &above})
            for (const auto &piece : components(std::move(*band), labels.cols, true)) {
                if (piece.size() < child_px)
                    continue;
                if (last == std::numeric_limits<int>::max())
                    throw std::overflow_error("Split exceeds label ID limit");
                assign(labels, piece, ++last);
                classes[last] = cls;
                ++children;
            }
    }
    return children;
}

bool touches_boundary(const Labels &labels, const Pixels &pixels) {
    for (auto i : pixels) {
        int r = i / labels.cols, c = i % labels.cols;
        if (!r || !c || r + 1 == labels.rows || c + 1 == labels.cols)
            return true;
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx)
                if (!labels(r + dy, c + dx))
                    return true;
    }
    return false;
}

int prune(Labels &labels, const std::map<int, int> &classes, const std::vector<RegionSummary> &rows,
          double cell, const CleanupSettings &s) {
    if (!s.prune_arms)
        return 0;
    int total = 0;
    for (int pass = 0; pass < s.arm_passes; ++pass) {
        int changed = 0;
        for (const auto &row : rows) {
            auto mask = select(labels, row.id);
            auto pixels = indices(mask);
            if (pixels.empty() || (s.tuning.protect_boundary_arms && touches_boundary(labels, pixels)))
                continue;
            const int lines = std::max(s.tuning.arm_minimum_lines, s.min_lines);
            const double width = s.arm_width_m.value_or(
                std::max(lines * row.spacing_m, (lines - 1) * row.spacing_m + 2 * s.margin_m));
            const double radius = std::ceil(0.5 * width / cell);
            if (!radius)
                continue;
            // A disk larger than this entirely interior footprint cannot survive erosion.
            if (2 * radius + 1 > std::min(labels.rows, labels.cols))
                continue;
            if (radius > 64)
                throw std::invalid_argument("Arm opening exceeds supported radius of 64 pixels");
            auto core = morphology(mask, labels.cols, static_cast<int>(radius), false, false);
            core = morphology(core, labels.cols, static_cast<int>(radius), true, false);
            const auto kept = std::count(core.begin(), core.end(), 1);
            if (!kept || kept < std::ceil(s.core_fraction * pixels.size()))
                continue;
            for (auto i : pixels)
                mask[i] = !core[i];
            const double minimum =
                std::ceil(s.arm_area_m2.value_or(s.tuning.arm_area_width_squared_factor * width * width) / (cell * cell));
            for (const auto &arm : components(std::move(mask), labels.cols, false)) {
                if (arm.size() < minimum)
                    continue;
                if (const int target = neighbor(labels, arm, row.id, s.tuning.prefer_same_class ? &classes : nullptr)) {
                    assign(labels, arm, target);
                    ++changed;
                }
            }
        }
        total += changed;
        if (!changed)
            break;
    }
    return total;
}

void validate_cleanup(const CleanupSettings &s) {
    validate_tuning(s.tuning);
    for (const auto &rule : s.class_policy) validate_tuning(rule);
    for (double value : {s.swath_m, s.altitude_m, s.min_altitude_m, s.max_tilt_deg, s.min_line_length_m,
                         s.margin_m, s.split_area_m2, s.child_area_m2, s.min_abs_bpi_m,
                         s.split_range_m.value_or(0), s.arm_area_m2.value_or(0),
                         s.arm_width_m.value_or(0), s.side_fraction, s.core_fraction, s.split_quantile})
        if (!std::isfinite(value) || value < 0)
            throw std::invalid_argument("Invalid negative/nonfinite cleanup setting");
    if (s.swath_m <= 0 || s.min_altitude_m <= 0 || s.min_altitude_m > s.altitude_m ||
        s.max_tilt_deg > 90 || s.smooth_radius_cells < 0 || s.smooth_radius_cells > 64 ||
        s.min_lines < 1 || s.min_lines > 10000 || s.arm_passes < 1 || s.arm_passes > 32 ||
        s.split_quantile < 5 || s.split_quantile > 45 || s.core_fraction > 1 || s.side_fraction > 0.49 ||
        s.split_classes.empty())
        throw std::invalid_argument("Invalid cleanup settings");
    for (int cls : s.split_classes)
        if (cls < 1 || cls > 4)
            throw std::invalid_argument("Invalid split class");
}
} // namespace

PlanningRegions clean_regions(const MergeResult &initial, const Features &features, double cell,
                              const MergeSettings &merge, const CleanupSettings &s) {
    validate(initial.labels);
    validate(merge, cell);
    validate_cleanup(s);
    const auto &labels = initial.labels;
    if (std::none_of(labels.values.begin(), labels.values.end(), [](int id) { return id > 0; }))
        throw std::invalid_argument("Cannot clean an empty partition");
    for (const auto *grid : {&features.slope, &features.aspect, &features.vrm, &features.bpi}) {
        validate(*grid);
        if (grid->rows != labels.rows || grid->cols != labels.cols)
            throw std::invalid_argument("Feature shape differs from labels");
        for (std::size_t i = 0; i < labels.values.size(); ++i)
            if (labels.values[i] && !std::isfinite(grid->values[i]))
                throw std::invalid_argument("Nonfinite feature inside a region");
    }
    auto classes = initial.classes;
    for (auto id : labels.values)
        if (id && (classes.at(id) < 1 || classes.at(id) > 4))
            throw std::invalid_argument("Invalid region class");
    PlanningRegions out{labels, labels, Labels(labels.rows, labels.cols), {}, {}, {}, {}};
    const double pixel_area = cell * cell;
    out.islands = absorb_islands(out.terrain, std::max(std::nearbyint(merge.min_area_m2 / pixel_area),
                                                       std::ceil(merge.min_area_floor_m2 / pixel_area)));
    out.terrain = regions::smooth(out.terrain, s.smooth_radius_cells);
    out.terrain_rows = regions::summarize(out.terrain, classes, features, cell, s);

    // The terrain partition is retained. Only its planning copy is modified by
    // strip width, canyon lobe splitting, and local appendage reassignment.
    out.planning = out.terrain;
    out.absorbed = absorb_infeasible(out.planning, classes, features, cell, s);
    out.split_children = split_lobes(out.planning, classes, features.bpi, cell, s);
    out.pruned_arms = prune(out.planning, classes,
                            regions::summarize(out.planning, classes, features, cell, s), cell, s);
    out.planning = regions::smooth(out.planning, s.smooth_radius_cells);
    out.absorbed += absorb_infeasible(out.planning, classes, features, cell, s);
    out.planning_rows = regions::summarize(out.planning, classes, features, cell, s);
    // Voting/morphology can leave disconnected patches sharing a policy ID.
    // Decompose without moving boundaries. Four-connectivity excludes joins
    // through a single pixel corner, where there is no finite-width corridor.
    int piece_id = 0;
    std::map<int, int> piece_classes;
    for (const auto &row : out.planning_rows) {
        for (const auto &pixels :
             regions::components(regions::select(out.planning, row.id), labels.cols, false)) {
            assign(out.pieces, pixels, ++piece_id);
            out.piece_parent[piece_id] = row.id;
            piece_classes[piece_id] = row.cls;
        }
    }
    out.piece_rows = regions::summarize(out.pieces, piece_classes, features, cell, s);
    return out;
}
} // namespace offline::terrain
