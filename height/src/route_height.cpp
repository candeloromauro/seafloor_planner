#include "offline/route_height.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace offline::height {
namespace {

constexpr double two_pi = 6.28318530717958647692;
constexpr double quiet_nan = std::numeric_limits<double>::quiet_NaN();
constexpr double infinity = std::numeric_limits<double>::infinity();
// Same tolerances as offline::clearance, so both include the same boundary nodes.
constexpr double edge_tolerance_m = 1e-9;
constexpr double range_tolerance_m = 1e-9;

void require(bool ok, const char *message) {
    if (!ok)
        throw std::invalid_argument(message);
}

bool positive(double value) {
    return std::isfinite(value) && value > 0;
}

// Size of a heading step taken the short way round [rad].
double turn(double from_rad, double to_rad) {
    return std::abs(std::remainder(to_rad - from_rad, two_pi));
}

} // namespace

void validate(const Frame &frame) {
    require(std::isfinite(frame.west_m) && std::isfinite(frame.north_m),
            "Raster origin must be finite");
    require(positive(frame.cell_m), "Cell size must be positive");
}

void validate(const std::vector<Station> &stations) {
    require(stations.size() >= 2, "A route needs at least two stations");
    for (std::size_t i = 0; i < stations.size(); ++i) {
        const auto &station = stations[i];
        require(std::isfinite(station.s_m) && std::isfinite(station.east_m) &&
                    std::isfinite(station.north_m) && std::isfinite(station.heading_rad) &&
                    std::isfinite(station.pitch_rad),
                "Station values must be finite");
        require(i == 0 || station.s_m >= stations[i - 1].s_m,
                "Arc length must not decrease along the stations");
    }
}

void validate(const Settings &settings) {
    clearance::validate(settings.envelope);
    clearance::validate(settings.margins);
    clearance::validate(settings.standoff);
    require(positive(settings.max_grade), "The grade limit must be positive and finite");
}

void validate(const Motion &motion) {
    require(positive(motion.speed_mps), "The planned speed must be positive");
    require(positive(motion.acceleration_mps2), "The along-track acceleration must be positive");
    require(positive(motion.max_vertical_mps), "The vertical speed limit must be positive");
    require(positive(motion.yaw_rate_rps) && positive(motion.yaw_acceleration_rps2),
            "Yaw rate and acceleration must be positive");
    require(positive(motion.pitch_rate_rps) && positive(motion.pitch_acceleration_rps2),
            "Pitch rate and acceleration must be positive");
}

double seabed_at(const terrain::Grid &dem, const Frame &frame, double east_m, double north_m) {
    // Column and row coordinates of the point, node (0, 0) at the origin.
    const double u = (east_m - frame.west_m) / frame.cell_m - 0.5;
    const double v = (frame.north_m - north_m) / frame.cell_m - 0.5;
    const double left = std::floor(u), top = std::floor(v);
    if (!(left >= 0 && top >= 0 && left < dem.cols - 1 && top < dem.rows - 1))
        return quiet_nan; // also catches a non-finite point
    const int col = static_cast<int>(left), row = static_cast<int>(top);
    const double z00 = dem(row, col), z01 = dem(row, col + 1);
    const double z10 = dem(row + 1, col), z11 = dem(row + 1, col + 1);
    if (!std::isfinite(z00) || !std::isfinite(z01) || !std::isfinite(z10) || !std::isfinite(z11))
        return quiet_nan;
    const double a = u - left, b = v - top;
    return (1 - b) * ((1 - a) * z00 + a * z01) + b * ((1 - a) * z10 + a * z11);
}

double nominal_height(const terrain::Grid &dem, const Frame &frame, const Station &station,
                      double standoff_m) {
    if (!std::isfinite(seabed_at(dem, frame, station.east_m, station.north_m)))
        return quiet_nan;
    // Horizontal distance from the sensor to the seabed point on its pitched axis.
    const double ahead = standoff_m * std::sin(station.pitch_rad);
    return seabed_at(dem, frame, station.east_m + ahead * std::cos(station.heading_rad),
                     station.north_m + ahead * std::sin(station.heading_rad)) +
           standoff_m * std::cos(station.pitch_rad);
}

double highest_under_box(const terrain::Grid &dem, const Frame &frame,
                         const clearance::Envelope &envelope, const clearance::Margins &margins,
                         double east_m, double north_m, double heading_rad, double extra_m) {
    require(std::isfinite(east_m) && std::isfinite(north_m) && std::isfinite(heading_rad),
            "Pose must be finite");
    require(std::isfinite(extra_m) && extra_m >= 0, "Box inflation cannot be negative");
    const double cell = frame.cell_m;
    const double a = envelope.length_m / 2 + margins.horizontal_m + extra_m;
    const double b = envelope.width_m / 2 + margins.horizontal_m + extra_m;
    const double cosine = std::cos(heading_rad), sine = std::sin(heading_rad);
    const double abs_cos = std::abs(cosine), abs_sin = std::abs(sine);
    // Box centre in metres east and north of node (0, 0); starboard is right of forward.
    const double centre_x = ((east_m - frame.west_m) / cell - 0.5) * cell +
                            envelope.forward_m * cosine + envelope.starboard_m * sine;
    const double centre_y = -((frame.north_m - north_m) / cell - 0.5) * cell +
                            envelope.forward_m * sine - envelope.starboard_m * cosine;
    // A node belongs to a touched patch exactly when the box meets the square of
    // half-side one cell around it (separating-axis test, as clearance::make_footprint).
    const double pad = cell;
    const double half_x = a * abs_cos + b * abs_sin + pad + edge_tolerance_m;
    const double half_y = a * abs_sin + b * abs_cos + pad + edge_tolerance_m;
    const double half_u = a + pad * (abs_cos + abs_sin) + edge_tolerance_m;
    const double half_v = b + pad * (abs_cos + abs_sin) + edge_tolerance_m;
    const double first_col = std::floor((centre_x - half_x) / cell);
    const double last_col = std::ceil((centre_x + half_x) / cell);
    const double first_row = std::floor((-centre_y - half_y) / cell);
    const double last_row = std::ceil((-centre_y + half_y) / cell);
    require(last_col - first_col <= 8192 && last_row - first_row <= 8192,
            "Box footprint spans too many cells");
    // A box far outside the raster is unknown; this also keeps the casts in range.
    if (last_col < 0 || last_row < 0 || first_col > dem.cols - 1 || first_row > dem.rows - 1)
        return quiet_nan;
    float highest = -std::numeric_limits<float>::infinity();
    for (int row = static_cast<int>(first_row); row <= static_cast<int>(last_row); ++row) {
        for (int col = static_cast<int>(first_col); col <= static_cast<int>(last_col); ++col) {
            const double dx = col * cell - centre_x, dy = -row * cell - centre_y;
            if (std::abs(dx) > half_x || std::abs(dy) > half_y ||
                std::abs(dx * cosine + dy * sine) > half_u ||
                std::abs(-dx * sine + dy * cosine) > half_v)
                continue;
            if (row < 0 || col < 0 || row >= dem.rows || col >= dem.cols)
                return quiet_nan;
            const float z = dem(row, col);
            if (!std::isfinite(z))
                return quiet_nan;
            highest = std::max(highest, z);
        }
    }
    return std::isfinite(highest) ? static_cast<double>(highest) : quiet_nan;
}

double box_reach(const clearance::Envelope &envelope, const clearance::Margins &margins) {
    clearance::validate(envelope);
    clearance::validate(margins);
    return std::hypot(envelope.length_m / 2 + margins.horizontal_m,
                      envelope.width_m / 2 + margins.horizontal_m) +
           std::hypot(envelope.forward_m, envelope.starboard_m);
}

std::vector<double> motion_allowance(const std::vector<Station> &stations, double reach_m) {
    validate(stations);
    require(std::isfinite(reach_m) && reach_m >= 0, "Box reach cannot be negative");
    std::vector<double> allowance(stations.size(), 0.0);
    for (std::size_t i = 0; i + 1 < stations.size(); ++i) {
        const auto &from = stations[i], &to = stations[i + 1];
        const double moved = std::hypot(to.east_m - from.east_m, to.north_m - from.north_m) +
                             reach_m * turn(from.heading_rad, to.heading_rad);
        allowance[i] = std::max(allowance[i], moved);
        allowance[i + 1] = std::max(allowance[i + 1], moved);
    }
    return allowance;
}

std::vector<double> lowest_profile(const std::vector<double> &s_m,
                                   const std::vector<double> &lower_m, double max_grade) {
    require(s_m.size() == lower_m.size(), "Arc length and lower bound differ in size");
    require(positive(max_grade), "The grade limit must be positive and finite");
    std::vector<double> height(lower_m.size());
    for (std::size_t i = 0; i < height.size(); ++i) {
        require(std::isfinite(s_m[i]) && (i == 0 || s_m[i] >= s_m[i - 1]),
                "Arc length must be finite and must not decrease");
        height[i] = std::isnan(lower_m[i]) ? -infinity : lower_m[i];
    }
    for (std::size_t i = 1; i < height.size(); ++i)
        height[i] = std::max(height[i], height[i - 1] - max_grade * (s_m[i] - s_m[i - 1]));
    for (std::size_t i = height.size(); i-- > 1;)
        height[i - 1] = std::max(height[i - 1], height[i] - max_grade * (s_m[i] - s_m[i - 1]));
    for (double &value : height)
        if (value == -infinity)
            value = quiet_nan;
    return height;
}

void bridge_unbounded(const std::vector<double> &s_m, const std::vector<double> &lower_m,
                      std::vector<double> &height_m) {
    require(s_m.size() == lower_m.size() && s_m.size() == height_m.size(),
            "Arc length, lower bound and height differ in size");
    const std::size_t count = s_m.size();
    for (std::size_t first = 0; first < count;) {
        if (!std::isnan(lower_m[first])) {
            ++first;
            continue;
        }
        std::size_t last = first; // the run [first, last) has no bound
        while (last < count && std::isnan(lower_m[last]))
            ++last;
        const bool before = first > 0, after = last < count;
        for (std::size_t i = first; i < last && (before || after); ++i) {
            if (!before) {
                height_m[i] = height_m[last];
            } else if (!after) {
                height_m[i] = height_m[first - 1];
            } else {
                const double from = height_m[first - 1], to = height_m[last];
                const double span = s_m[last] - s_m[first - 1];
                const double part = span > 0 ? (s_m[i] - s_m[first - 1]) / span : 0.0;
                height_m[i] = from + part * (to - from);
            }
        }
        first = last;
    }
}

Profile plan_height(const terrain::Grid &dem, const Frame &frame,
                    const std::vector<Station> &stations, const Settings &settings) {
    terrain::validate(dem);
    validate(frame);
    validate(stations);
    validate(settings);
    const std::size_t count = stations.size();
    const double nominal_standoff = settings.standoff.nominal_m;
    const double headroom = settings.standoff.max_range_m - nominal_standoff;
    const double bottom = settings.envelope.bottom_below_sensor_m + settings.margins.vertical_m;

    Profile profile;
    profile.allowance_m =
        motion_allowance(stations, box_reach(settings.envelope, settings.margins));
    profile.seabed_m.resize(count);
    profile.nominal_m.resize(count);
    profile.highest_m.resize(count);
    profile.floor_m.resize(count);
    std::vector<double> s(count), lower(count);
    for (std::size_t i = 0; i < count; ++i) {
        const auto &station = stations[i];
        s[i] = station.s_m;
        profile.seabed_m[i] = seabed_at(dem, frame, station.east_m, station.north_m);
        profile.nominal_m[i] = nominal_height(dem, frame, station, nominal_standoff);
        profile.highest_m[i] =
            highest_under_box(dem, frame, settings.envelope, settings.margins, station.east_m,
                              station.north_m, station.heading_rad, profile.allowance_m[i]);
        profile.floor_m[i] = profile.highest_m[i] + bottom;
        lower[i] = std::fmax(profile.nominal_m[i], profile.floor_m[i]); // NaN only if both are
    }
    profile.height_m = lowest_profile(s, lower, settings.max_grade);
    bridge_unbounded(s, lower, profile.height_m);

    profile.state.resize(count);
    profile.binding.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
        const double nominal = profile.nominal_m[i], floor = profile.floor_m[i];
        const double height = profile.height_m[i];
        if (std::isnan(nominal))
            profile.state[i] = State::no_pose;
        else if (std::isnan(floor))
            profile.state[i] = State::unknown;
        else if (height == nominal)
            profile.state[i] = State::nominal;
        else
            profile.state[i] = height - nominal <= headroom + range_tolerance_m
                                   ? State::lifted
                                   : State::beyond_range;
        if (std::isnan(lower[i]))
            profile.binding[i] = Binding::none;
        else if (height > lower[i])
            profile.binding[i] = Binding::grade;
        else
            profile.binding[i] = height == nominal ? Binding::standoff : Binding::clearance;
    }
    return profile;
}

double rest_to_rest(double angle_rad, double rate, double acceleration) {
    require(positive(rate) && positive(acceleration), "Rate and acceleration must be positive");
    require(std::isfinite(angle_rad), "Angle must be finite");
    const double angle = std::abs(angle_rad);
    if (angle == 0)
        return 0.0;
    if (angle * acceleration >= rate * rate) // long enough to reach the rate limit
        return angle / rate + rate / acceleration;
    return 2 * std::sqrt(angle / acceleration);
}

Timing time_route(const std::vector<Station> &stations, const std::vector<double> &height_m,
                  const Motion &motion) {
    validate(stations);
    validate(motion);
    require(height_m.size() == stations.size(), "Heights and stations differ in size");
    const std::size_t count = stations.size(), steps = count - 1;
    const double accel = motion.acceleration_mps2;

    // Per step: length, speed cap while moving, time spent on the spot.
    std::vector<double> length(steps), cap(steps, motion.speed_mps), wait(steps, 0.0);
    std::vector<double> yaw(steps), pitch(steps), climb(steps);
    for (std::size_t i = 0; i < steps; ++i) {
        const auto &from = stations[i], &to = stations[i + 1];
        length[i] = to.s_m - from.s_m;
        yaw[i] = turn(from.heading_rad, to.heading_rad);
        pitch[i] = std::abs(to.pitch_rad - from.pitch_rad);
        const double rise = height_m[i + 1] - height_m[i];
        climb[i] = std::isfinite(rise) ? std::abs(rise) : 0.0;
        if (length[i] > 0) {
            // The planned speed is along the path in three dimensions.
            cap[i] = motion.speed_mps * length[i] / std::hypot(length[i], climb[i]);
            if (climb[i] > 0)
                cap[i] = std::min(cap[i], motion.max_vertical_mps * length[i] / climb[i]);
            if (yaw[i] > 0)
                cap[i] = std::min(cap[i], motion.yaw_rate_rps * length[i] / yaw[i]);
            if (pitch[i] > 0)
                cap[i] = std::min(cap[i], motion.pitch_rate_rps * length[i] / pitch[i]);
        }
    }

    Timing timing;
    timing.speed_mps.assign(count, motion.speed_mps);
    auto &speed = timing.speed_mps;
    speed.front() = speed.back() = 0.0;
    for (std::size_t i = 0; i < steps; ++i) {
        if (length[i] > 0) {
            speed[i] = std::min(speed[i], cap[i]);
            speed[i + 1] = std::min(speed[i + 1], cap[i]);
        }
    }
    // Runs of steps at one position. A run that takes time is a stop.
    for (std::size_t first = 0; first < steps;) {
        if (length[first] > 0) {
            ++first;
            continue;
        }
        std::size_t last = first;
        double yaw_sum = 0, pitch_sum = 0;
        while (last < steps && !(length[last] > 0)) {
            yaw_sum += yaw[last];
            pitch_sum += pitch[last];
            ++last;
        }
        const double yaw_time =
            rest_to_rest(yaw_sum, motion.yaw_rate_rps, motion.yaw_acceleration_rps2);
        const double pitch_time =
            rest_to_rest(pitch_sum, motion.pitch_rate_rps, motion.pitch_acceleration_rps2);
        double run_time = 0;
        for (std::size_t i = first; i < last; ++i) {
            if (yaw_sum > 0)
                wait[i] += yaw_time * yaw[i] / yaw_sum;
            if (pitch_sum > 0)
                wait[i] += pitch_time * pitch[i] / pitch_sum;
            wait[i] += climb[i] / motion.max_vertical_mps;
            run_time += wait[i];
        }
        if (run_time > 0)
            for (std::size_t i = first; i <= last; ++i)
                speed[i] = 0.0;
        first = last;
    }
    // Largest speeds the acceleration limit allows between the caps.
    const auto reach = [&](double from, std::size_t step) {
        return length[step] > 0 ? std::sqrt(from * from + 2 * accel * length[step]) : from;
    };
    for (std::size_t i = 0; i < steps; ++i)
        speed[i + 1] = std::min(speed[i + 1], reach(speed[i], i));
    for (std::size_t i = steps; i-- > 0;)
        speed[i] = std::min(speed[i], reach(speed[i + 1], i));

    timing.time_s.assign(count, 0.0);
    for (std::size_t i = 0; i < steps; ++i) {
        double duration = wait[i];
        if (length[i] > 0) {
            // Speed up to a peak, hold it if the cap is reached, slow down.
            const double v0 = speed[i], v1 = speed[i + 1];
            const double peak =
                std::min(cap[i], std::sqrt(accel * length[i] + (v0 * v0 + v1 * v1) / 2));
            const double ramps = (2 * peak * peak - v0 * v0 - v1 * v1) / (2 * accel);
            duration = (2 * peak - v0 - v1) / accel + std::max(0.0, length[i] - ramps) / peak;
            timing.moving_s += duration;
        } else {
            timing.stationary_s += duration;
        }
        timing.time_s[i + 1] = timing.time_s[i] + duration;
    }
    return timing;
}

} // namespace offline::height
