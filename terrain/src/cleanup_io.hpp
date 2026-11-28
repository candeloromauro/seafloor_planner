#pragma once
#include "offline/planning_regions.hpp"
#include "offline/survey_strips.hpp"
#include "offline/terrain_io.hpp"
namespace offline::terrain {
CleanupSettings read_cleanup(const std::filesystem::path &path, std::string &config_json);
void write_regions(const std::filesystem::path &directory, const Raster &, const PlanningRegions &);
void write_strips(const std::filesystem::path& directory, const Raster&,
                  const std::vector<StripPattern>&, int min_lines);
} // namespace offline::terrain
