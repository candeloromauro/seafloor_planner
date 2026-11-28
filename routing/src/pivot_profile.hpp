#pragma once

#include <filesystem>
#include <optional>
#include <string>

namespace offline::route {
struct PivotProfile {
    std::string id, sha256, permission_status, rate_status, acceleration_status;
    std::optional<double> rate_deg_s, acceleration_deg_s2;
    std::optional<double> seconds(double angle_deg) const;
};
PivotProfile load_pivot_profile(const std::filesystem::path &path);
} // namespace offline::route
