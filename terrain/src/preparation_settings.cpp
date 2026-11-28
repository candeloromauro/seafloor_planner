#include "offline/preparation.hpp"
#include "json_config.hpp"

namespace offline::terrain {

PreparationSettings read_preparation_settings(const std::filesystem::path& path) {
    using namespace config_detail;
    const auto root = read_object(path);
    keys(root, {"schema_version", "description", "cell_m", "source_crs", "target_crs",
                "aoi_file", "aoi_crs", "resampling", "elevation_units", "elevation_positive",
                "fill_holes_max_area_m2", "max_output_cells"});
    if (number(root, "schema_version") != 1) throw std::runtime_error("Preparation schema must be 1");
    (void)string(root, "description");
    if (string(root, "elevation_units") != "m" || string(root, "elevation_positive") != "up")
        throw std::runtime_error("Only metre elevations, positive up, are supported");
    PreparationSettings result;
    result.cell_m = number(root, "cell_m");
    result.source_crs = string(root, "source_crs", true);
    result.target_crs = string(root, "target_crs");
    result.aoi_file = string(root, "aoi_file", true);
    result.aoi_crs = string(root, "aoi_crs", true);
    result.resampling = string(root, "resampling");
    result.fill_holes_max_area_m2 = number(root, "fill_holes_max_area_m2");
    const auto limit = number(root, "max_output_cells");
    if (result.cell_m <= 0 || result.fill_holes_max_area_m2 < 0 || limit < 4 ||
        limit > 100000000 || std::floor(limit) != limit)
        throw std::runtime_error("Invalid cell size, hole area, or output cell limit");
    result.max_output_cells = static_cast<std::size_t>(limit);
    if (result.resampling != "median" && result.resampling != "mean" && result.resampling != "nearest")
        throw std::runtime_error("Resampling must be median, mean or nearest");
    if (result.aoi_file.empty() != result.aoi_crs.empty())
        throw std::runtime_error("aoi_file and aoi_crs must either both be set or both be null");
    // Paths belong to the configuration, not to the shell's working directory.
    if (!result.aoi_file.empty()) result.aoi_file = std::filesystem::absolute(path.parent_path() / result.aoi_file);
    result.source_json = serialize(root);
    return result;
}

} // namespace offline::terrain
