#pragma once

#include "offline/terrain_io.hpp"

namespace offline::terrain {

// Only the physical scales needed by this stage are derived here. Policy
// thresholds and merging quantiles are still explicit statistical settings.
// This is a flat-bottom scale estimate, not a sensor-quality model.
void apply_physical_scales(Settings& analysis, double cell_m, const std::filesystem::path& profile);

} // namespace offline::terrain
