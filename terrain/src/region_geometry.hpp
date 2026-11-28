#pragma once
#include "offline/planning_regions.hpp"

namespace offline::terrain::regions {
using Mask = std::vector<unsigned char>;
using Pixels = std::vector<std::size_t>;
using Groups = std::map<int, Pixels>;

Groups group(const Labels &);
Mask select(const Labels &, int id);
Pixels indices(const Mask &);
std::vector<Pixels> components(Mask mask, int cols, bool diagonals);
int neighbor(const Labels &, const Pixels &, int source, const std::map<int, int> *classes);
Mask morphology(const Mask &, int cols, int radius, bool dilation, bool ignore_outside);
Labels smooth(const Labels &, int radius);
// Measure the current footprint without allocating a full-raster component mask.
// The reporting wrapper below adds the diagnostic connected-component count.
RegionSummary measure_region(const Labels &, const Pixels &, int id, int cls, const Features &,
                             double cell, const CleanupSettings &);
std::vector<RegionSummary> summarize(const Labels &, const std::map<int, int> &, const Features &,
                                     double cell, const CleanupSettings &);
} // namespace offline::terrain::regions
