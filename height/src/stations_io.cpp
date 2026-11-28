#include "stations_io.hpp"

#include <cmath>
#include <fstream>
#include <map>
#include <stdexcept>

namespace offline::height {
namespace {

std::vector<std::string> split(const std::string &line) {
    std::vector<std::string> fields;
    std::size_t start = 0;
    while (true) {
        const std::size_t comma = line.find(',', start);
        fields.push_back(line.substr(start, comma - start));
        if (comma == std::string::npos)
            return fields;
        start = comma + 1;
    }
}

void strip_line_end(std::string &line) {
    while (!line.empty() && (line.back() == '\r' || line.back() == '\n'))
        line.pop_back();
}

} // namespace

StationFile read_stations(const std::filesystem::path &path) {
    const std::string name = path.string();
    std::ifstream file(path);
    if (!file)
        throw std::runtime_error("Cannot open stations: " + name);
    std::string line;
    if (!std::getline(file, line))
        throw std::runtime_error(name + ": empty file");
    strip_line_end(line);
    if (line.find('"') != std::string::npos)
        throw std::runtime_error(name + ": quoted fields are not supported");
    std::map<std::string, std::size_t> column;
    const auto header = split(line);
    for (std::size_t i = 0; i < header.size(); ++i)
        column.emplace(header[i], i);
    const auto index = [&](const char *key, bool needed) {
        const auto found = column.find(key);
        if (found == column.end() && needed)
            throw std::runtime_error(name + ": no column " + key);
        return found == column.end() ? header.size() : found->second;
    };
    const std::size_t s = index("s_m", true), east = index("east_m", true);
    const std::size_t north = index("north_m", true), heading = index("heading_rad", true);
    const std::size_t pitch = index("pitch_rad", false), kind = index("kind", false);

    StationFile result;
    result.has_pitch = pitch < header.size();
    for (std::size_t number = 2; std::getline(file, line); ++number) {
        strip_line_end(line);
        if (line.empty())
            continue;
        const std::string where = name + " line " + std::to_string(number);
        const auto fields = split(line);
        if (fields.size() != header.size())
            throw std::runtime_error(where + ": expected " + std::to_string(header.size()) +
                                     " fields");
        const auto value = [&](std::size_t field) {
            std::size_t used = 0;
            double parsed = 0;
            try {
                parsed = std::stod(fields[field], &used);
            } catch (const std::exception &) {
                used = 0;
            }
            if (used == 0 || used != fields[field].size() || !std::isfinite(parsed))
                throw std::runtime_error(where + ": " + header[field] + " is not a finite number");
            return parsed;
        };
        Station station;
        station.s_m = value(s);
        station.east_m = value(east);
        station.north_m = value(north);
        station.heading_rad = value(heading);
        if (result.has_pitch)
            station.pitch_rad = value(pitch);
        result.stations.push_back(station);
        if (kind < header.size())
            result.kinds.push_back(fields[kind]);
    }
    return result;
}

} // namespace offline::height
