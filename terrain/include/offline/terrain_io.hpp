#pragma once

#include "offline/terrain.hpp"
#include "offline/segmentation.hpp"
#include <array>
#include <filesystem>
#include <string>

namespace offline::terrain {

struct Raster {
    Grid grid;
    std::array<double, 6> transform{};
    std::string projection_wkt;
    double cell_m = 0.0;
};

struct Settings {
    FeatureSettings features;
    PolicySettings policy;
    std::optional<SegmentationSettings> segmentation;
    std::optional<MergeSettings> merging;
    std::string source_json;
    std::string preparation_json; // Resolved input preparation provenance, if used.
    std::string physical_scales_json;
    std::string cleanup_json;
    std::string knolls_json;
    double knoll_prominence_m = 0, knoll_descent_m = 0;
    bool strip_inventory = false;
};

// Inputs must already be projected in metres, north-up, single-band, with
// square cells. For raw rasters, use the separate prepare_dem() entry point.
Raster read_dem(const std::filesystem::path& path);
// Read a diagnostic layer on the same metric grid without treating it as elevation.
Raster read_metric_layer(const std::filesystem::path& path);
void write_raster(const std::filesystem::path& path, const Grid& grid,
                  const Raster& reference, const std::string& description,
                  const std::string& units, bool policy_classes = false);
void write_labels(const std::filesystem::path& path, const Labels& labels,
                  const Raster& reference, const std::string& description);
Settings read_settings(const std::filesystem::path& path);
std::string file_sha256(const std::filesystem::path& path);
void write_manifest(const std::filesystem::path& path, const std::filesystem::path& input,
                    const Raster& raster, const Settings& settings, const PolicyResult& policy,
                    const SegmentationResult* segmentation = nullptr, const MergeResult* merging = nullptr);

} // namespace offline::terrain
