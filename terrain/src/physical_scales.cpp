#include "offline/physical_scales.hpp"
#include "json_config.hpp"
#include "offline/tuning_json.hpp"

#include <algorithm>

namespace offline::terrain {
namespace {
// Match Python round() at exact half-cell ties without depending on the
// process floating-point rounding mode.
int round_cells(double value) {
    const double floor = std::floor(value), fraction = value - floor;
    return static_cast<int>(floor + (fraction > 0.5 || (fraction == 0.5 && std::fmod(floor, 2) != 0)));
}
}

void apply_physical_scales(Settings& analysis, double cell_m, const std::filesystem::path& profile) {
    using namespace config_detail;
    auto input = read_object(profile);
    ScaleTuning scale;
    const auto tuning = resolve_tuning(input.take("tuning"), scale);
    keys(input, {"schema_version", "description", "status", "sensor_altitude_m", "sensor_fov_deg",
                 "sensor_samples_across", "sensor_rate_hz", "vehicle_speed_mps", "vehicle_width_m",
                 "vehicle_clearance_radius_m", "min_feature_m", "bpi_broad_to_local_ratio",
                 "slic_patch_m", "border_crop_m"});
    if (number(input, "schema_version") != 1) throw std::runtime_error("Physical-scale schema must be 1");
    (void)string(input, "description");
    (void)string(input, "status");
    auto positive = [&](const char* key) {
        const double value = number(input, key);
        if (value <= 0) throw std::runtime_error(std::string(key) + " must be positive");
        return value;
    };
    if (!std::isfinite(cell_m) || cell_m <= 0) throw std::runtime_error("Physical scales need a positive DEM cell size");
    const auto altitude = positive("sensor_altitude_m"), fov = positive("sensor_fov_deg");
    const auto samples = positive("sensor_samples_across"), rate = positive("sensor_rate_hz");
    const auto speed = positive("vehicle_speed_mps"), width = positive("vehicle_width_m");
    const auto clearance = positive("vehicle_clearance_radius_m"), feature = positive("min_feature_m");
    const auto ratio = positive("bpi_broad_to_local_ratio"), border = number(input, "border_crop_m");
    if (fov >= 180 || std::floor(samples) != samples || ratio <= 1 || border < 0 || border / cell_m > 10000)
        throw std::runtime_error("Invalid FOV, sample count, BPI ratio or border crop");

    const double pi = std::acos(-1.0);
    const double swath = 2 * altitude * std::tan(fov * pi / 360);
    const double sample_spacing = std::max(swath / samples, speed / rate);
    const double smooth_m = std::max(sample_spacing, cell_m);
    auto& features = analysis.features;
    features.smooth_sigma_cells = smooth_m / cell_m;
    features.curvature_sigma_m = smooth_m; // smooth_m is already at least one cell.
    features.vrm_window_m = std::max(width, 2 * clearance);
    features.bpi_local_scale_m = std::max(feature, scale.minimum_bpi_scale_cells * cell_m);
    features.bpi_broad_scale_m = features.bpi_local_scale_m * ratio;
    validate(features, cell_m);
    if (analysis.segmentation) {
        auto& segmentation = *analysis.segmentation;
        segmentation.swath_m = input["slic_patch_m"].isNull() ? std::max(width, feature) : positive("slic_patch_m");
        segmentation.border_crop_cells = round_cells(border / cell_m);
        validate(segmentation, cell_m);
    } else if (!input["slic_patch_m"].isNull()) (void)positive("slic_patch_m");
    if (analysis.merging) {
        analysis.merging->min_area_floor_m2 = pi * clearance * clearance;
        validate(*analysis.merging, cell_m);
    }

    // Record the actual settings used, not just the inputs from which they were
    // inferred. This keeps a run reproducible without the physical-scale helper.
    auto resolved = QJsonDocument::fromJson(QByteArray::fromStdString(analysis.source_json)).object();
    resolved["features"] = QJsonObject{{"smooth_sigma_cells", features.smooth_sigma_cells},
        {"curvature_sigma_m", features.curvature_sigma_m}, {"vrm_window_m", features.vrm_window_m},
        {"bpi_local_scale_m", features.bpi_local_scale_m}, {"bpi_broad_scale_m", features.bpi_broad_scale_m}};
    if (analysis.segmentation) {
        auto object = resolved["segmentation"].toObject();
        object["swath_m"] = analysis.segmentation->swath_m;
        object["border_crop_cells"] = analysis.segmentation->border_crop_cells;
        resolved["segmentation"] = object;
    }
    if (analysis.merging) {
        auto object = resolved["merging"].toObject();
        object["min_area_floor_m2"] = analysis.merging->min_area_floor_m2;
        resolved["merging"] = object;
    }
    analysis.source_json = serialize(resolved);
    input["tuning"] = tuning;
    analysis.physical_scales_json = serialize(QJsonObject{
        {"revision", "terrain_scale_subset_v1"}, {"inputs", input}, {"profile_sha256", QString::fromStdString(file_sha256(profile))},
        {"flat_bottom_swath_m", swath}, {"nominal_sample_spacing_m", sample_spacing},
        {"analysis_cell_m", cell_m}, {"acquisition_quality_prediction", false},
        {"equipment_profiles_automatically_connected", false}});
}

} // namespace offline::terrain
