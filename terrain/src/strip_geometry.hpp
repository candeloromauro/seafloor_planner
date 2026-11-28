#pragma once

#include <algorithm>
#include <cmath>

namespace offline::terrain::strips {

// Span of a square raster cell projected onto a unit axis (east, north).
inline double projected_cell_span(double cell, double east, double north) {
    return cell * (std::abs(east) + std::abs(north));
}

// Maximum number of centre-lines between the two cross-track side margins.
// This is a bounding-box capacity. Holes and short clipped segments can
// reduce the actual usable count; no along-track endpoint setback is implied.
inline double lane_capacity(double width, double spacing, double margin) {
    // Account for roundoff at an exact fit without adding whole lanes when a
    // caller supplies an unusually small spacing.
    const double tolerance_m = std::min(1e-9, 1e-9 * spacing);
    const double usable = width - 2 * margin;
    if (usable < -tolerance_m) return 0;
    if (usable <= 0) return 1;
    return 1 + std::floor((usable + tolerance_m) / spacing);
}

} // namespace offline::terrain::strips
