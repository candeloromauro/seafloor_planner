#pragma once

#include "offline/knolls.hpp"
#include "offline/terrain_io.hpp"

namespace offline::terrain {
KnollSettings read_knoll_settings(const std::filesystem::path &path, std::string &json);
void write_knolls(const std::filesystem::path &directory, const Raster &raster,
                  const KnollResult &result);
} // namespace offline::terrain
