#include "offline/knolls.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <set>
#include <stdexcept>

namespace offline::terrain {
namespace {
constexpr double pi = 3.14159265358979323846;

// A clipped square window has the same extrema as nearest-edge padding.
// Keeping a monotone deque makes both passes linear even for large windows.
Grid extremum(const Grid &z, int radius, bool maximum) {
    const auto fallback =
        maximum ? -std::numeric_limits<float>::infinity() : std::numeric_limits<float>::infinity();
    auto pass = [&](const Grid &in, bool vertical) {
        Grid out(in.rows, in.cols);
        const int count = vertical ? in.cols : in.rows, length = vertical ? in.rows : in.cols;
        for (int line = 0; line < count; ++line) {
            std::deque<std::pair<int, float>> window;
            int next = 0;
            for (int pos = 0; pos < length; ++pos) {
                const int last = pos + std::min(radius, length - 1 - pos);
                while (next <= last) {
                    const float v = vertical ? in(next, line) : in(line, next);
                    if (std::isfinite(v)) {
                        while (!window.empty() &&
                               (maximum ? window.back().second <= v : window.back().second >= v))
                            window.pop_back();
                        window.emplace_back(next, v);
                    }
                    ++next;
                }
                while (!window.empty() && window.front().first < pos - radius)
                    window.pop_front();
                (vertical ? out(pos, line) : out(line, pos)) =
                    window.empty() ? fallback : window.front().second;
            }
        }
        return out;
    };
    return pass(pass(z, false), true);
}

double percentile(const std::vector<double> &sorted, double fraction) {
    const double i = fraction * (sorted.size() - 1);
    const auto lo = static_cast<std::size_t>(i);
    return sorted[lo] + (i - lo) * (sorted[static_cast<std::size_t>(std::ceil(i))] - sorted[lo]);
}

// Four-connectivity matches the reference: a diagonal contact must not join two bases.
template <class Eligible>
std::vector<int> component(int seed, int cols, int rows, std::vector<unsigned char> &seen,
                           Eligible eligible) {
    std::vector<int> cells{seed};
    seen[seed] = 1;
    auto append = [&](int i) {
        if (!seen[i] && eligible(i)) {
            seen[i] = 1;
            cells.push_back(i);
        }
    };
    for (std::size_t k = 0; k < cells.size(); ++k) {
        const int i = cells[k], c = i % cols, r = i / cols;
        if (c > 0)
            append(i - 1);
        if (c + 1 < cols)
            append(i + 1);
        if (r > 0)
            append(i - cols);
        if (r + 1 < rows)
            append(i + cols);
    }
    return cells;
}

KnollBase measure(std::vector<int> cells, const Grid &z, const std::vector<unsigned char> &member,
                  double cell, double peak) {
    KnollBase base;
    base.cells = std::move(cells);
    const double count = base.cells.size();
    double low = peak;
    for (int i : base.cells) {
        base.row += i / z.cols;
        base.col += i % z.cols;
        low = std::min(low, static_cast<double>(z.values[i]));
    }
    base.row /= count;
    base.col /= count;
    base.height_m = peak - low;
    int boundary = 0;
    double xx = 0, yy = 0, xy = 0, max_dist2 = 0;
    for (int i : base.cells) {
        const int r = i / z.cols, c = i % z.cols;
        const double x = c - base.col, y = r - base.row;
        xx += x * x;
        yy += y * y;
        xy += x * y;
        max_dist2 = std::max(max_dist2, x * x + y * y);
        bool edge = r == 0 || c == 0 || r == z.rows - 1 || c == z.cols - 1;
        for (int dr = -1; !edge && dr <= 1; ++dr)
            for (int dc = -1; !edge && dc <= 1; ++dc)
                edge = !member[(r + dr) * z.cols + c + dc];
        boundary += edge;
    }
    // Reference convention: farthest centre from the centroid plus half a cell,
    // not the equal-area radius or the exact minimum enclosing circle of corners.
    base.radius_m = (std::sqrt(max_dist2) + 0.5) * cell;
    base.roundness = 4 * pi * count / (static_cast<double>(boundary) * boundary);
    if (count >= 3) {
        const double delta = std::hypot(xx - yy, 2 * xy);
        base.major_m = 2 * cell * std::sqrt((xx + yy + delta) / (2 * (count - 1)));
        // Collinear cell centres have no resolved minor axis. On a diagonal,
        // cancellation can leave a small positive residual instead of zero.
        const double minor = xx + yy - delta;
        if (minor > 16 * std::numeric_limits<double>::epsilon() * (xx + yy)) {
            base.minor_m = 2 * cell * std::sqrt(minor / (2 * (count - 1)));
            base.axis_ratio = base.major_m / base.minor_m;
        }
        base.angle_deg = 0.5 * std::atan2(2 * xy, xx - yy) * 180 / pi; // Raster frame, modulo 180.
    }
    return base;
}

std::string gate(const KnollBase &b, const KnollSettings &cfg, double rmin, double soft_max,
                 double height_min) {
    if (b.radius_m > soft_max)
        return "no_footprint_in_radius_band";
    if (b.height_m < height_min)
        return "height_below_threshold";
    const bool tall = b.height_m / b.radius_m >= cfg.relief_ratio_min;
    if (b.radius_m < rmin && !tall)
        return "relief_ratio_below_threshold";
    if (!b.axis_ratio)
        return "degenerate_footprint";
    if (*b.axis_ratio > cfg.max_axis_ratio)
        return "footprint_too_elongated";
    if (b.roundness < cfg.min_roundness && !tall)
        return "footprint_not_compact";
    return {};
}

std::string expansion(const KnollBase &last, const KnollBase &now, double cell, double rmin,
                      double rmax, const ExpansionTuning &rule) {
    if (now.radius_m > rmax)
        return "radius_exceeds_limit";
    if (now.radius_m < std::max(rmin, rule.test_max_radius_fraction * rmax))
        return {};
    if (last.radius_m < std::max(cell, rule.previous_min_radius_fraction * rmin) &&
        !(now.radius_m >= rule.near_max_radius_fraction * rmax && last.radius_m >= std::max(cell, rule.early_min_radius_fraction * rmin)))
        return {};
    if (now.cells.size() / static_cast<double>(last.cells.size()) >= rule.area_jump_ratio)
        return "area_jump";
    if (now.radius_m / last.radius_m >= rule.radius_jump_ratio)
        return "radius_jump";
    return {};
}

void descend(KnollCandidate &p, const Grid &z, std::vector<unsigned char> &seen, double cell,
             const KnollSettings &cfg, const KnollResult &limits) {
    const double rmin = std::max(cell, cfg.min_radius_m), rmax = std::max(rmin + cell, cfg.max_radius_m);
    const double height_min = std::max(cfg.statistics.height_floor_cells * cell, limits.prominence_min_m);
    KnollBase last, best;
    // Reproduce arange's representable increment at the peak's elevation.
    const double step = (p.peak_m - cfg.level_step_m) - p.peak_m;
    if (!(step < 0))
        throw std::invalid_argument("Descent step below elevation precision");
    const auto steps = std::ceil((limits.descent_max_m + 1e-6) / cfg.level_step_m);
    if (steps > 10000)
        throw std::invalid_argument("Too many knoll descent levels");
    for (int level = 0; level < steps; ++level) {
        const double plane = p.peak_m + level * step;
        auto group = component(p.seed, z.cols, z.rows, seen, [&](int i) {
            return std::isfinite(z.values[i]) && z.values[i] >= plane;
        });
        auto now = measure(std::move(group), z, seen, cell, p.peak_m);
        for (int i : now.cells)
            seen[i] = 0;
        ++p.levels;
        if (!last.cells.empty()) {
            p.descent_stop = expansion(last, now, cell, rmin, rmax, cfg.expansion);
            if (!p.descent_stop.empty())
                break; // Never accept the newly joined terrain.
        }
        p.reason = gate(now, cfg, rmin, rmax * cfg.size_relax, height_min);
        if (p.reason.empty())
            best = now;
        last = std::move(now);
    }
    if (!best.cells.empty()) {
        p.core = std::move(best);
        p.reason.clear();
    } else {
        p.core = std::move(last);
    }
}

void add_margin(KnollCandidate &p, const Grid &z, int radius, double cell,
                std::vector<unsigned char> &seen) {
    // The margin is a separate planning footprint, not measured feature relief.
    for (int i : p.core.cells) {
        const int r = i / z.cols, c = i % z.cols;
        for (int dr = -std::min(radius, r); dr <= std::min(radius, z.rows - 1 - r); ++dr) {
            const int span = static_cast<int>(
                std::sqrt(static_cast<double>(radius) * radius - static_cast<double>(dr) * dr));
            for (int dc = -std::min(span, c); dc <= std::min(span, z.cols - 1 - c); ++dc) {
                const int j = (r + dr) * z.cols + c + dc;
                if (!seen[j] && std::isfinite(z.values[j])) {
                    seen[j] = 1;
                    p.buffered_cells.push_back(j);
                }
            }
        }
    }
    auto buffered = measure(std::move(p.buffered_cells), z, seen, cell, p.peak_m);
    p.buffered_radius_m = buffered.radius_m;
    p.buffered_cells = std::move(buffered.cells);
    for (int i : p.buffered_cells)
        seen[i] = 0;
}

void check_settings(const KnollSettings &s, double cell) {
    validate_tuning(s.statistics);
    validate_tuning(s.expansion);
    validate_tuning(s.ranking);
    for (double v :
         {cell, s.min_radius_m, s.max_radius_m, s.size_relax, s.seed_separation_m, s.prominence_window_m,
          s.prominence_floor_m, s.level_step_m, s.clearance_m, s.relief_ratio_min, s.max_axis_ratio,
          s.min_roundness, s.prominence_min_m.value_or(0), s.descent_max_m.value_or(0)})
        if (!std::isfinite(v) || v < 0)
            throw std::invalid_argument("Invalid knoll setting");
    if (cell <= 0 || s.level_step_m <= 0 || s.size_relax < 1 || s.min_radius_m <= 0 ||
        s.max_radius_m < s.min_radius_m || s.max_axis_ratio < 1 || s.seed_separation_m <= 0 ||
        s.prominence_window_m <= 0 || s.descent_max_m.value_or(1) <= 0 ||
        std::max({s.seed_separation_m, s.prominence_window_m, s.clearance_m}) / cell > 10000 ||
        !std::isfinite(s.max_radius_m * s.size_relax))
        throw std::invalid_argument("Invalid knoll dimensions or search limits");
    std::set<int> classes;
    for (int cls : s.allowed_classes)
        if (cls < 1 || cls > 4 || !classes.insert(cls).second)
            throw std::invalid_argument("Invalid knoll class list");
    if (classes.empty())
        throw std::invalid_argument("Specify at least one eligible knoll class");
}
// A plateau is proposed from the wider context, but the seed used for descent
// must be on measured analysis support. Pick an actual summit cell nearest the
// supported plateau centroid; only exact ties use row-major order.
int plateau_seed(const std::vector<int> &plateau, const Grid &analysis) {
    int count = 0;
    double row = 0, col = 0;
    for (int i : plateau) {
        if (!std::isfinite(analysis.values[i]))
            continue;
        ++count;
        row += i / analysis.cols;
        col += i % analysis.cols;
    }
    if (!count)
        return plateau.front(); // Keep an exterior candidate for diagnostics.
    row /= count;
    col /= count;
    int best = plateau.front();
    double nearest = std::numeric_limits<double>::infinity();
    for (int i : plateau) {
        if (!std::isfinite(analysis.values[i]))
            continue;
        const double dr = i / analysis.cols - row, dc = i % analysis.cols - col;
        const double distance = dr * dr + dc * dc;
        if (distance < nearest || (distance == nearest && i < best)) {
            nearest = distance;
            best = i;
        }
    }
    return best;
}
} // namespace

KnollResult detect_knolls(const Grid &z, const Grid &context, const Grid &aoi, const Labels &labels,
                          const std::vector<RegionSummary> &rows, double cell,
                          const KnollSettings &cfg) {
    check_settings(cfg, cell);
    validate(z);
    validate(context);
    validate(aoi);
    validate(labels);
    if (z.rows != context.rows || z.cols != context.cols || z.rows != aoi.rows || z.cols != aoi.cols ||
        z.rows != labels.rows || z.cols != labels.cols ||
        z.values.size() > std::numeric_limits<int>::max())
        throw std::invalid_argument("Knoll inputs must share one raster grid");

    // The relief distribution uses only supported analysis heights. Full-context
    // heights can suppress an artificial edge maximum but never enlarge a base.
    const int win = std::max(1, static_cast<int>(std::ceil(cfg.prominence_window_m / cell)));
    const auto high = extremum(z, win, true), low = extremum(z, win, false);
    std::vector<double> heights, relief;
    for (std::size_t i = 0; i < z.values.size(); ++i) {
        if (!std::isfinite(z.values[i]))
            continue;
        if (!(aoi.values[i] > 0))
            throw std::invalid_argument("Finite analysis height outside knoll AOI");
        heights.push_back(z.values[i]);
        relief.push_back(static_cast<double>(high.values[i]) - low.values[i]);
    }
    std::sort(heights.begin(), heights.end());
    std::sort(relief.begin(), relief.end());
    KnollResult out;
    out.prominence_min_m = cfg.prominence_min_m.value_or(
        std::max(cfg.prominence_floor_m, relief.empty() ? 0 : cfg.statistics.prominence_fraction * percentile(relief, cfg.statistics.prominence_quantile)));
    double depth =
        std::max({cfg.statistics.descent_prominence_factor * out.prominence_min_m,
                  relief.empty() ? 0 : percentile(relief, cfg.statistics.descent_quantile),
                  cfg.statistics.descent_floor_cells * cell});
    if (!heights.empty()) {
        const double range = percentile(heights, 1 - cfg.statistics.elevation_tail_fraction) -
                             percentile(heights, cfg.statistics.elevation_tail_fraction);
        if (range > 0)
            depth = std::min(depth, range);
    }
    out.descent_max_m = cfg.descent_max_m ? std::max(cell, *cfg.descent_max_m) : depth;
    std::map<int, int> classes;
    for (const auto &row : rows)
        classes.emplace(row.id, row.cls);
    const auto maxima =
        extremum(context, std::max(1, static_cast<int>(std::ceil(cfg.seed_separation_m / cell))), true);
    const auto is_peak = [&](int i) {
        return aoi.values[i] > 0 && std::isfinite(context.values[i]) &&
               context.values[i] == maxima.values[i];
    };
    std::vector<unsigned char> visited(z.values.size()), scratch(z.values.size());
    for (int i = 0; i < static_cast<int>(visited.size()); ++i) {
        if (visited[i] || !is_peak(i))
            continue;
        const int seed = plateau_seed(component(i, z.cols, z.rows, visited, is_peak), z);
        auto &p = out.candidates.emplace_back();
        p.seed = seed;
        p.peak_m = context.values[seed];
        if (!std::isfinite(z.values[seed])) {
            p.reason = "outside_analysis_support";
            continue;
        }
        p.peak_m = z.values[seed];
        p.prominence_m = p.peak_m - low.values[seed];
        if (*p.prominence_m < out.prominence_min_m) {
            p.reason = "prominence_below_threshold";
            continue;
        }
        descend(p, z, scratch, cell, cfg, out);
        if (!p.reason.empty())
            continue;

        // A zero label is background, never an owner. Ordered IDs break ties.
        std::map<int, int> votes;
        for (int j : p.core.cells)
            if (labels.values[j] > 0)
                ++votes[labels.values[j]];
        if (votes.empty()) {
            p.reason = "no_macro_support";
            continue;
        }
        p.owner = std::max_element(votes.begin(), votes.end(), [](auto &a, auto &b) {
                      return a.second < b.second;
                  })->first;
        p.cls = classes.at(p.owner);
        if (std::find(cfg.allowed_classes.begin(), cfg.allowed_classes.end(), p.cls) ==
            cfg.allowed_classes.end()) {
            p.reason = "class_not_allowed";
            continue;
        }
        const auto &b = p.core;
        const auto &w = cfg.ranking;
        p.score = w.height_weight * b.height_m + w.prominence_weight * (*p.prominence_m) +
                  w.relief_ratio_weight * std::min(w.relief_ratio_cap, b.height_m / b.radius_m) +
                  w.roundness_weight * b.roundness - w.elongation_penalty * b.axis_ratio.value();
        add_margin(p, z, static_cast<int>(std::ceil(cfg.clearance_m / cell)), cell, scratch);
    }
    // Nearby seeds may describe the same object. Distinct features in one
    // planning region are retained; IDs stay in seed order for diagnostics.
    std::vector<std::size_t> ranked, selected;
    for (std::size_t i = 0; i < out.candidates.size(); ++i)
        if (out.candidates[i].score)
            ranked.push_back(i);
    std::stable_sort(ranked.begin(), ranked.end(), [&](auto a, auto b) {
        return *out.candidates[a].score > *out.candidates[b].score;
    });
    for (auto i : ranked) {
        auto &p = out.candidates[i];
        const bool duplicate = std::any_of(selected.begin(), selected.end(), [&](auto j) {
            const auto &q = out.candidates[j];
            return p.owner == q.owner &&
                   cell * std::hypot(p.core.row - q.core.row, p.core.col - q.core.col) <=
                       cfg.ranking.duplicate_radius_fraction * std::max(cell, std::min(p.buffered_radius_m, q.buffered_radius_m));
        });
        p.reason = duplicate ? "near_duplicate" : "selected";
        if (!duplicate)
            selected.push_back(i);
    }
    return out;
}
} // namespace offline::terrain
