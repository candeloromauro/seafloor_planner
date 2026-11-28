#pragma once

#include <cmath>
#include <stdexcept>
#include <string>

namespace offline {
// Each group declares its field names and supported ranges once. The numerical
// library can validate settings supplied by a UI without depending on Qt/JSON.
template <class Group> void validate_tuning(Group values) {
    values.fields([](const char *key, auto &value, double low, double high) {
        if (!std::isfinite(static_cast<double>(value)) || value < low || value > high)
            throw std::invalid_argument(std::string("Out of range: ") + key);
    });
    values.check_relations();
}
} // namespace offline
