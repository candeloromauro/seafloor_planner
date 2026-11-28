#include "offline/clearance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace offline::clearance {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double quiet_nan = std::numeric_limits<double>::quiet_NaN();
// Tolerances copied from the Python reference so both give the same node counts.
constexpr double edge_tolerance_m = 1e-9;
constexpr double range_tolerance_m = 1e-9;

void finite(double value, const char *name) {
    if (!std::isfinite(value))
        throw std::invalid_argument(std::string(name) + " must be finite");
}

void same_shape(const terrain::Grid &a, const terrain::Grid &b) {
    if (a.rows != b.rows || a.cols != b.cols || a.values.size() != b.values.size())
        throw std::invalid_argument("Clearance rasters must have the same shape");
}

Feasibility feasibility(double relief, double reserve, double headroom) {
    const double lift = std::max(0.0, relief - reserve);
    if (lift <= 0.0)
        return Feasibility::nominal;
    return lift <= headroom + range_tolerance_m ? Feasibility::liftable
                                                : Feasibility::unreachable_overhead;
}

void add(Counts &counts, Feasibility code) {
    switch (code) {
    case Feasibility::nominal:
        ++counts.nominal;
        break;
    case Feasibility::liftable:
        ++counts.liftable;
        break;
    case Feasibility::unreachable_overhead:
        ++counts.unreachable_overhead;
        break;
    case Feasibility::unknown:
        ++counts.unknown;
        break;
    case Feasibility::outside:
        break;
    }
}

} // namespace

void validate(const Envelope &envelope) {
    finite(envelope.length_m, "Box length");
    finite(envelope.width_m, "Box width");
    finite(envelope.bottom_below_sensor_m, "Box bottom");
    finite(envelope.forward_m, "Box forward offset");
    finite(envelope.starboard_m, "Box starboard offset");
    if (envelope.length_m <= 0 || envelope.width_m <= 0)
        throw std::invalid_argument("Box length and width must be positive");
}

void validate(const Margins &margins) {
    finite(margins.horizontal_m, "Horizontal margin");
    finite(margins.vertical_m, "Vertical margin");
    if (margins.horizontal_m < 0 || margins.vertical_m < 0)
        throw std::invalid_argument("Margins cannot be negative");
}

void validate(const Standoff &standoff) {
    finite(standoff.nominal_m, "Nominal standoff");
    finite(standoff.max_range_m, "Range ceiling");
    if (standoff.nominal_m <= 0)
        throw std::invalid_argument("Nominal standoff must be positive");
    if (standoff.max_range_m < standoff.nominal_m)
        throw std::invalid_argument("Range ceiling must be at least the nominal standoff");
}

bool Footprint::covers(int rows_south, int cols_east) const {
    if (std::abs(rows_south) > radius || std::abs(cols_east) > radius)
        return false;
    const auto side = static_cast<std::size_t>(2 * radius + 1);
    return mask[static_cast<std::size_t>(rows_south + radius) * side + (cols_east + radius)] != 0;
}

Footprint make_footprint(const Envelope &envelope, const Margins &margins, double heading_rad,
                         double cell_m, Support support) {
    validate(envelope);
    validate(margins);
    finite(heading_rad, "Heading");
    if (!(cell_m > 0) || !std::isfinite(cell_m))
        throw std::invalid_argument("Cell size must be positive");
    const double a = envelope.length_m / 2 + margins.horizontal_m;
    const double b = envelope.width_m / 2 + margins.horizontal_m;
    const double cosine = std::cos(heading_rad), sine = std::sin(heading_rad);
    // Box centre as (east, north) offsets; starboard is to the right of forward.
    const double cx = envelope.forward_m * cosine + envelope.starboard_m * sine;
    const double cy = envelope.forward_m * sine - envelope.starboard_m * cosine;
    const double pad = support == Support::bilinear ? cell_m : 0.0;
    const double reach = std::hypot(a, b) + std::hypot(cx, cy) + pad;
    if (reach / cell_m > 4096)
        throw std::invalid_argument("Box footprint spans too many cells");
    const double abs_cos = std::abs(cosine), abs_sin = std::abs(sine);

    Footprint footprint;
    footprint.radius = static_cast<int>(std::ceil(reach / cell_m)) + 1;
    const int n = footprint.radius, side = 2 * n + 1;
    footprint.mask.assign(static_cast<std::size_t>(side) * side, 0);
    for (int row = -n; row <= n; ++row) {
        for (int col = -n; col <= n; ++col) {
            const double dx = col * cell_m - cx, dy = -row * cell_m - cy;
            const double u = dx * cosine + dy * sine, v = -dx * sine + dy * cosine;
            // Separating-axis test between the rotated rectangle and an axis-aligned
            // square of half-side pad centred on the node (pad = 0: point in rectangle).
            const bool inside =
                std::abs(u) <= a + pad * (abs_cos + abs_sin) + edge_tolerance_m &&
                std::abs(v) <= b + pad * (abs_cos + abs_sin) + edge_tolerance_m &&
                std::abs(dx) <= a * abs_cos + b * abs_sin + pad + edge_tolerance_m &&
                std::abs(dy) <= a * abs_sin + b * abs_cos + pad + edge_tolerance_m;
            if (!inside)
                continue;
            footprint.mask[static_cast<std::size_t>(row + n) * side + (col + n)] = 1;
            footprint.offsets.emplace_back(row, col);
        }
    }
    if (footprint.offsets.empty())
        throw std::invalid_argument("Box footprint covers no DEM node; use bilinear support");
    return footprint;
}

terrain::Grid relief_under_box(const terrain::Grid &dem, const Footprint &footprint) {
    terrain::validate(dem);
    if (footprint.offsets.empty())
        throw std::invalid_argument("Empty box footprint");
    terrain::Grid relief(dem.rows, dem.cols);
    const int n = footprint.radius;
    std::vector<std::ptrdiff_t> steps;
    steps.reserve(footprint.offsets.size());
    for (const auto &[row, col] : footprint.offsets)
        steps.push_back(static_cast<std::ptrdiff_t>(row) * dem.cols + col);

    for (int row = 0; row < dem.rows; ++row) {
        for (int col = 0; col < dem.cols; ++col) {
            const float here = dem(row, col);
            if (!std::isfinite(here))
                continue;
            float highest = -std::numeric_limits<float>::infinity();
            bool supported = true;
            if (row >= n && row < dem.rows - n && col >= n && col < dem.cols - n) {
                const float *centre = dem.values.data() + dem.index(row, col);
                for (const auto step : steps) {
                    const float value = centre[step];
                    if (!std::isfinite(value)) {
                        supported = false;
                        break;
                    }
                    highest = std::max(highest, value);
                }
            } else {
                for (const auto &[d_row, d_col] : footprint.offsets) {
                    const int r = row + d_row, c = col + d_col;
                    if (r < 0 || r >= dem.rows || c < 0 || c >= dem.cols ||
                        !std::isfinite(dem(r, c))) {
                        supported = false;
                        break;
                    }
                    highest = std::max(highest, dem(r, c));
                }
            }
            // The difference of two float elevations is formed in double; for map
            // elevations it is exactly representable again as float.
            if (supported)
                relief(row, col) =
                    static_cast<float>(static_cast<double>(highest) - static_cast<double>(here));
        }
    }
    return relief;
}

terrain::Grid clearance_floor(const terrain::Grid &dem, const terrain::Grid &relief,
                              const Envelope &envelope, const Margins &margins) {
    validate(envelope);
    validate(margins);
    same_shape(dem, relief);
    terrain::Grid floor(dem.rows, dem.cols);
    const double offset = envelope.bottom_below_sensor_m + margins.vertical_m;
    for (std::size_t i = 0; i < floor.values.size(); ++i)
        if (std::isfinite(dem.values[i]) && std::isfinite(relief.values[i]))
            floor.values[i] = static_cast<float>(static_cast<double>(dem.values[i]) +
                                                 static_cast<double>(relief.values[i]) + offset);
    return floor;
}

double standoff_reserve(const Envelope &envelope, const Margins &margins, double nominal_m) {
    validate(envelope);
    validate(margins);
    finite(nominal_m, "Nominal standoff");
    return nominal_m - envelope.bottom_below_sensor_m - margins.vertical_m;
}

terrain::Grid required_lift(const terrain::Grid &relief, double reserve_m) {
    finite(reserve_m, "Standoff reserve");
    terrain::Grid lift(relief.rows, relief.cols);
    for (std::size_t i = 0; i < lift.values.size(); ++i)
        if (std::isfinite(relief.values[i]))
            lift.values[i] = static_cast<float>(
                std::max(0.0, static_cast<double>(relief.values[i]) - reserve_m));
    return lift;
}

terrain::Grid classify(const terrain::Grid &dem, const terrain::Grid &relief,
                       const Envelope &envelope, const Margins &margins, const Standoff &standoff) {
    validate(standoff);
    same_shape(dem, relief);
    const double reserve = standoff_reserve(envelope, margins, standoff.nominal_m);
    const double headroom = standoff.max_range_m - standoff.nominal_m;
    terrain::Grid classes(dem.rows, dem.cols, static_cast<float>(Feasibility::outside));
    for (std::size_t i = 0; i < classes.values.size(); ++i) {
        if (!std::isfinite(dem.values[i]))
            continue;
        const auto code = std::isfinite(relief.values[i])
                              ? feasibility(relief.values[i], reserve, headroom)
                              : Feasibility::unknown;
        classes.values[i] = static_cast<float>(code);
    }
    return classes;
}

double critical_slope(const Envelope &envelope, const Margins &margins, double nominal_m,
                      double delta_rad) {
    if (!envelope.centred())
        throw std::invalid_argument(
            "The closed form assumes a box centred on the sensor reference");
    const double reserve = standoff_reserve(envelope, margins, nominal_m);
    if (reserve <= 0)
        return 0.0;
    const double a = envelope.length_m / 2 + margins.horizontal_m;
    const double b = envelope.width_m / 2 + margins.horizontal_m;
    return std::atan(reserve /
                     (a * std::abs(std::cos(delta_rad)) + b * std::abs(std::sin(delta_rad))));
}

double max_range_from_pixel(double feature_width_m, double pixels_across, double gsd_at_reference_m,
                            double reference_range_m) {
    if (!(feature_width_m > 0) || !(pixels_across > 0) || !(gsd_at_reference_m > 0) ||
        !(reference_range_m > 0))
        throw std::invalid_argument("Pixel range ceiling needs positive inputs");
    return reference_range_m * (feature_width_m / pixels_across) / gsd_at_reference_m;
}

double max_range_from_beam(double limit_along_m, double limit_across_m, double beamwidth_along_deg,
                           double beamwidth_across_deg) {
    if (!(limit_along_m > 0) || !(limit_across_m > 0) || !(beamwidth_along_deg > 0) ||
        !(beamwidth_across_deg > 0) || beamwidth_along_deg >= 90 || beamwidth_across_deg >= 90)
        throw std::invalid_argument("Beam range ceiling needs positive limits and beamwidths");
    return std::min(limit_along_m / std::tan(beamwidth_along_deg * pi / 180),
                    limit_across_m / std::tan(beamwidth_across_deg * pi / 180));
}

Counts count(const terrain::Grid &classes) {
    Counts counts;
    for (const float value : classes.values)
        if (value >= 1 && value <= 4)
            add(counts, static_cast<Feasibility>(static_cast<int>(value)));
    return counts;
}

std::vector<double> sweep_headings(double step_deg, bool full_turn) {
    const double span = full_turn ? 360.0 : 180.0;
    if (!(step_deg > 0) || step_deg > span)
        throw std::invalid_argument("Heading step must be positive and no larger than the sweep");
    std::vector<double> headings;
    for (int k = 0; k * step_deg < span - 1e-9; ++k)
        headings.push_back(k * step_deg * pi / 180);
    return headings;
}

HeadingSweep screen_headings(const terrain::Grid &dem, double cell_m, const Envelope &envelope,
                             const Margins &margins, const Standoff &standoff,
                             const std::vector<double> &headings_rad, Support support) {
    terrain::validate(dem);
    validate(standoff);
    if (headings_rad.empty())
        throw std::invalid_argument("At least one heading is required");
    if (std::none_of(dem.values.begin(), dem.values.end(),
                     [](float value) { return std::isfinite(value); }))
        throw std::invalid_argument("The DEM has no valid cells");
    const double reserve = standoff_reserve(envelope, margins, standoff.nominal_m);

    HeadingSweep sweep;
    sweep.per_cell_relief = terrain::Grid(dem.rows, dem.cols);
    sweep.per_cell_heading = terrain::Grid(dem.rows, dem.cols);
    for (const double heading : headings_rad) {
        const auto footprint = make_footprint(envelope, margins, heading, cell_m, support);
        auto relief = relief_under_box(dem, footprint);
        HeadingScreen screen;
        screen.heading_rad = heading;
        screen.counts = count(classify(dem, relief, envelope, margins, standoff));
        double highest = -std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < relief.values.size(); ++i) {
            const float value = relief.values[i];
            if (!std::isfinite(value))
                continue;
            highest = std::max(highest, static_cast<double>(value));
            float &least = sweep.per_cell_relief.values[i];
            if (!std::isfinite(least) || value < least) {
                least = value;
                sweep.per_cell_heading.values[i] = static_cast<float>(heading);
            }
        }
        screen.max_lift_m = screen.counts.known() ? std::max(0.0, highest - reserve) : quiet_nan;
        const bool first = sweep.headings.empty();
        const auto &best = first ? screen.counts : sweep.headings[sweep.best_fixed].counts;
        if (first || screen.counts.nominal > best.nominal ||
            (screen.counts.nominal == best.nominal &&
             screen.counts.unreachable_overhead < best.unreachable_overhead)) {
            sweep.best_fixed = sweep.headings.size();
            sweep.best_fixed_relief = std::move(relief);
        }
        sweep.headings.push_back(screen);
    }
    sweep.per_cell_counts =
        count(classify(dem, sweep.per_cell_relief, envelope, margins, standoff));
    return sweep;
}

} // namespace offline::clearance
