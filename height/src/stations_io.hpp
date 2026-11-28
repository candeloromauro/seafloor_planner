#pragma once

#include "offline/route_height.hpp"

#include <filesystem>
#include <string>
#include <vector>

namespace offline::height {

struct StationFile {
    std::vector<Station> stations;
    std::vector<std::string> kinds; // empty when the file has no kind column
    bool has_pitch = false;
};

// Reads a comma-separated station table with a header line. Needs the columns
// s_m, east_m, north_m and heading_rad; pitch_rad (zero if absent) and kind are
// optional and other columns are ignored. Throws std::runtime_error naming the
// file and line on a missing column, a short line or a value that is not a finite
// number.
StationFile read_stations(const std::filesystem::path &path);

} // namespace offline::height
