#include "pivot_profile.hpp"
#include "offline/equipment_config.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace offline::route {
PivotProfile load_pivot_profile(const std::filesystem::path &path) {
    if (path.parent_path().filename() != "vehicles")
        throw std::invalid_argument(
            "pivot_vehicle_profile must identify a vehicle in equipment/vehicles");
    auto root = path.parent_path().parent_path();
    auto file = std::filesystem::path("vehicles") / path.filename();
    auto equipment = offline::equipment::load_equipment(root, file);
    const auto &vehicle = equipment.vehicle;
    if (!vehicle.allow_turn_in_place.value.value_or(false))
        throw std::invalid_argument("Vehicle profile does not explicitly allow turning in place");
    auto yaw = std::find_if(vehicle.axes.begin(), vehicle.axes.end(),
                            [](const auto &axis) { return axis.axis == "yaw" && axis.controlled; });
    if (yaw == vehicle.axes.end())
        throw std::invalid_argument("Pivoting requires a controlled yaw axis");
    PivotProfile p;
    p.id = vehicle.metadata.id;
    for (const auto &src : equipment.sources)
        if (src.relative_path == file.generic_string())
            p.sha256 = src.sha256;
    p.permission_status = equipment::status_name(vehicle.allow_turn_in_place.status);
    p.rate_status = equipment::status_name(yaw->velocity_limits.status);
    p.acceleration_status = equipment::status_name(yaw->acceleration_limits.status);
    // Use the weaker of port/starboard capabilities for a direction-independent
    // estimate. Missing limits do not turn an unknown duration into zero.
    auto symmetric_limit = [](const equipment::Interval &limits) -> std::optional<double> {
        if (!limits.value)
            return std::nullopt;
        double v = std::min(-(*limits.value)[0], (*limits.value)[1]);
        if (!(v > 0))
            throw std::invalid_argument("Pivoting requires bidirectional yaw limits");
        return v;
    };
    p.rate_deg_s = symmetric_limit(yaw->velocity_limits);
    p.acceleration_deg_s2 = symmetric_limit(yaw->acceleration_limits);
    return p;
}
std::optional<double> PivotProfile::seconds(double angle_deg) const {
    if (!rate_deg_s || !acceleration_deg_s2)
        return std::nullopt;
    const double v = *rate_deg_s, a = *acceleration_deg_s2, d = std::abs(angle_deg);
    // Rest to rest: short turns never reach the rate limit (triangular profile).
    return d <= v * v / a ? 2 * std::sqrt(d / a) : d / v + v / a;
}
} // namespace offline::route
