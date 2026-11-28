#pragma once

#include "offline/terrain.hpp"

namespace offline::terrain::detail {

enum class Boundary { reflect, nearest };

// These helpers deliberately match the Python reference's filter order and
// float32 intermediate arrays. Changing precision is a separate scientific change.
Grid fill_nearest(const Grid& input);
Grid gaussian(const Grid& input, double sigma, Boundary boundary, bool double_passes = false);
Grid correlate_axis(const Grid& input, const std::vector<double>& kernel, int axis,
                    Boundary boundary);
Grid gradient(const Grid& input, int axis);
Grid box_mean(const Grid& input, int window);

} // namespace offline::terrain::detail
