#include "offline/terrain_io.hpp"
#include "offline/profile_json.hpp"
#include "offline/tuning_json.hpp"

#include <QCryptographicHash>
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace offline::terrain {
namespace {

void require_keys(const QJsonObject& object, std::initializer_list<const char*> names,
                  const std::string& context) {
    for (const auto& key : object.keys()) {
        bool found = false;
        for (const auto* name : names) if (key == QString::fromLatin1(name)) found = true;
        if (!found) throw std::runtime_error(context + ": unknown key " + key.toStdString());
    }
    for (const auto* name : names)
        if (!object.contains(QString::fromLatin1(name)))
            throw std::runtime_error(context + ": missing key " + name);
}

double number(const QJsonObject& object, const char* key) {
    const auto value = object[QString::fromLatin1(key)];
    if (!value.isDouble() || !std::isfinite(value.toDouble()))
        throw std::runtime_error(std::string("Expected a finite number for ") + key);
    return value.toDouble();
}

QJsonObject object_at(const QJsonObject& object, const char* key) {
    const auto value = object[QString::fromLatin1(key)];
    if (!value.isObject()) throw std::runtime_error(std::string("Expected an object for ") + key);
    return value.toObject();
}

} // namespace

Settings read_settings(const std::filesystem::path& path) {
    QFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::ReadOnly) || file.size() > 1024 * 1024)
        throw std::runtime_error("Cannot read configuration (maximum size 1 MiB): " + path.string());
    QJsonParseError error;
    const auto document = QJsonDocument::fromJson(profile_json(path, file.readAll()), &error);
    if (error.error != QJsonParseError::NoError || !document.isObject())
        throw std::runtime_error("Invalid JSON configuration: " + error.errorString().toStdString());
    auto root = document.object();
    const double version = number(root, "schema_version");
    if ((version != 2 && version != 3) || !root["description"].isString())
        throw std::runtime_error("Expected schema version 2 or 3: use curvature_sigma_m and remove vrm_flat/bpi_flat_mult");
    if (version == 2) require_keys(root, {"schema_version", "description", "features", "policy"}, "configuration");
    else if (root.contains("merging"))
        require_keys(root, {"schema_version", "description", "features", "policy", "segmentation", "merging"}, "configuration");
    else require_keys(root, {"schema_version", "description", "features", "policy", "segmentation"}, "configuration");
    const auto features = object_at(root, "features"), policy = object_at(root, "policy");
    require_keys(features, {"smooth_sigma_cells", "curvature_sigma_m", "vrm_window_m",
                            "bpi_local_scale_m", "bpi_broad_scale_m"}, "features");
    require_keys(policy, {"slope_flat_deg", "slope_steep_deg", "vrm_steep", "bpi_sigma",
                          "bpi_sigma_mult", "ridge_min_slope_deg",
                          "vrm_min_slope_deg", "mode_size_cells"}, "policy");
    Settings result;
    auto& f = result.features;
    f.smooth_sigma_cells = number(features, "smooth_sigma_cells");
    f.curvature_sigma_m = number(features, "curvature_sigma_m");
    f.vrm_window_m = number(features, "vrm_window_m");
    f.bpi_local_scale_m = number(features, "bpi_local_scale_m");
    f.bpi_broad_scale_m = number(features, "bpi_broad_scale_m");
    auto& p = result.policy;
    p.slope_flat_deg = number(policy, "slope_flat_deg");
    p.slope_steep_deg = number(policy, "slope_steep_deg");
    p.vrm_steep = number(policy, "vrm_steep");
    if (!policy["bpi_sigma"].isNull()) p.bpi_sigma = number(policy, "bpi_sigma");
    p.bpi_sigma_mult = number(policy, "bpi_sigma_mult");
    p.ridge_min_slope_deg = number(policy, "ridge_min_slope_deg");
    p.vrm_min_slope_deg = number(policy, "vrm_min_slope_deg");
    const double size = number(policy, "mode_size_cells");
    if (size < 0 || size > 255 || std::floor(size) != size)
        throw std::runtime_error("mode_size_cells must be an integer from 0 to 255");
    p.mode_size_cells = static_cast<int>(size);
    validate(p);
    if (version == 3) {
        auto segmentation = object_at(root, "segmentation");
        SegmentationSettings s;
        const auto slic_tuning = resolve_tuning(segmentation.take("tuning"), s.tuning);
        require_keys(segmentation, {"swath_m", "compactness", "channels", "border_crop_cells", "consensus_fraction"}, "segmentation");
        s.swath_m = number(segmentation, "swath_m");
        s.compactness = number(segmentation, "compactness");
        s.consensus_fraction = number(segmentation, "consensus_fraction");
        const double crop = number(segmentation, "border_crop_cells");
        if (crop < 0 || crop > 10000 || std::floor(crop) != crop)
            throw std::runtime_error("border_crop_cells must be an integer in 0..10000");
        s.border_crop_cells = static_cast<int>(crop);
        if (!segmentation["channels"].isArray()) throw std::runtime_error("SLIC channels must be a JSON array");
        s.channels.clear();
        for (const auto& name : segmentation["channels"].toArray()) {
            if (!name.isString()) throw std::runtime_error("SLIC channel names must be strings");
            s.channels.push_back(name.toString().toStdString());
        }
        validate(s, 1.0); // Check settings now; metric cell size is checked after reading the DEM.
        result.segmentation = s;
        segmentation["tuning"] = slic_tuning;
        root["segmentation"] = segmentation;
        if (root.contains("merging")) {
            auto merging = object_at(root, "merging");
            MergeSettings m;
            const auto merge_tuning = resolve_tuning(merging.take("tuning"), m.tuning);
            require_keys(merging, {"area_cap_m2", "min_area_m2", "min_area_floor_m2", "boundary_percentile"}, "merging");
            m.area_cap_m2 = number(merging, "area_cap_m2");
            m.min_area_m2 = number(merging, "min_area_m2");
            m.min_area_floor_m2 = number(merging, "min_area_floor_m2");
            m.boundary_percentile = number(merging, "boundary_percentile");
            validate(m, 1.0);
            result.merging = m;
            merging["tuning"] = merge_tuning;
            root["merging"] = merging;
        }
    }
    result.source_json = QJsonDocument(root).toJson(QJsonDocument::Compact).toStdString();
    return result;
}

std::string file_sha256(const std::filesystem::path& path) {
    QFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::ReadOnly)) throw std::runtime_error("Cannot hash: " + path.string());
    QCryptographicHash hash(QCryptographicHash::Sha256);
    if (!hash.addData(&file)) throw std::runtime_error("Cannot finish hash: " + path.string());
    return hash.result().toHex().toStdString();
}

void write_manifest(const std::filesystem::path& path, const std::filesystem::path& input,
                    const Raster& raster, const Settings& settings, const PolicyResult& policy,
                    const SegmentationResult* segmentation, const MergeResult* merging) {
    QJsonObject root;
    root["schema_version"] = segmentation ? 3 : 2;
    root["algorithm_revision"] = "metric_reflected_hessian_v2";
    root["curvature_units"] = "1/m";
    root["curvature_boundary_mode"] = "reflect";
    root["curvature_sigma_cells_resolved"] = settings.features.curvature_sigma_m / raster.cell_m;
    root["stage"] = segmentation ? "terrain_features_slic_and_consensus_policy" : "terrain_features_and_cell_policy";
    if (segmentation) {
        root["segmentation_revision"] = "masked_slic_island_support_v2";
        root["slic_initialization_seed"] = settings.segmentation->tuning.seed;
        root["slic_iterations_per_pass"] = settings.segmentation->tuning.iterations;
        root["slic_colour_conversion"] = false;
        root["segmentation_bpi_sigma_m"] = segmentation->bpi_sigma_m;
        root["slic_max_label"] = *std::max_element(segmentation->slic.values.begin(), segmentation->slic.values.end());
    }
    if (merging) {
        root["stage"] = "terrain_features_slic_consensus_and_initial_macro_merge";
        root["merge_revision"] = "rag_live_minimum_area_v2";
        root["small_regions_absorbed"] = merging->absorbed_small_regions;
        QJsonObject classes;
        for (const auto& entry : merging->classes) classes[QString::number(entry.first)] = entry.second;
        root["initial_macro_classes"] = classes;
    }
    root["complete_segmentation_pipeline"] = false;
    if (!settings.cleanup_json.empty()) {
        root["stage"] = "cleaned_terrain_and_planning_regions";
        root["cleanup_revision"] = "region_cleanup_projected_cells_current_eligibility_v2";
        root["cleanup"] = QJsonDocument::fromJson(QByteArray::fromStdString(settings.cleanup_json)).object();
    }
    root["input"] = QString::fromStdString(std::filesystem::canonical(input).string());
    if (!settings.knolls_json.empty()) {
        root["stage"] = "cleaned_terrain_and_planning_regions_with_knolls";
        root["knoll_revision"] = "plane_descent_supported_summit_resolved_axes_v2";
        root["knolls"] = QJsonDocument::fromJson(QByteArray::fromStdString(settings.knolls_json)).object();
        root["knoll_prominence_min_m"] = settings.knoll_prominence_m;
        root["knoll_descent_max_m"] = settings.knoll_descent_m;
    }
    root["input_sha256"] = QString::fromStdString(file_sha256(input));
    root["configuration"] = QJsonDocument::fromJson(QByteArray::fromStdString(settings.source_json)).object();
    if (!settings.preparation_json.empty())
        root["preparation"] = QJsonDocument::fromJson(QByteArray::fromStdString(settings.preparation_json)).object();
    if (!settings.physical_scales_json.empty())
        root["physical_scales"] = QJsonDocument::fromJson(QByteArray::fromStdString(settings.physical_scales_json)).object();
    root["rows"] = raster.grid.rows;
    root["straight_strip_inventory"] = settings.strip_inventory;
    if (settings.strip_inventory) {
        root["strip_revision"] = "centred_strips_cross_track_margin_v2";
        root["strip_scope"] = "Global and four-connected piece centre-lines on planning support; no connections, knoll exclusions or coverage qualification.";
    }
    root["cols"] = raster.grid.cols;
    root["cell_m"] = raster.cell_m;
    root["crs_wkt"] = QString::fromStdString(raster.projection_wkt);
    QJsonArray transform;
    for (double value : raster.transform) transform.append(value);
    root["gdal_transform"] = transform;
    root["vrm_window_cells"] = vrm_window_cells(settings.features.vrm_window_m, raster.cell_m);
    root["bpi_sigma_m"] = policy.bpi_sigma_m;
    QJsonArray counts;
    for (int cls = 0; cls <= 4; ++cls)
        counts.append(static_cast<double>(std::count(policy.filtered.values.begin(),
                                                    policy.filtered.values.end(), static_cast<float>(cls))));
    root["filtered_policy_counts_0_to_4"] = counts;
    root["warnings"] = QJsonArray{
        "Input finite cells define support; no independent measured-support certification.",
        "Hessian bending cues have units 1/m, but are not exact principal surface curvatures.",
        "curvature_boundary_affected.tif marks extended support; these cells are NOT removed.",
        "Flat is a low-slope policy class, not a low-roughness certification.",
        !settings.knolls_json.empty() ? "Knolls are feature candidates, not executable routes or validated coverage."
        : !settings.cleanup_json.empty() ? "Projected strip feasibility is a bounding-box proxy. No primitives, routes or acquisition simulation."
        : merging ? "Initial graph merge only; no island cleanup, morphology, lineability, arm pruning, primitives or routes."
        : segmentation ? "No macroregion merging, planning cleanup, primitives or routes in this stage."
                     : "No SLIC, border erosion, superpixel consensus, macroregions, primitives or routes in this stage."};
    QSaveFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::WriteOnly)) throw std::runtime_error("Cannot write manifest");
    const auto bytes = QJsonDocument(root).toJson(QJsonDocument::Indented);
    if (file.write(bytes) != bytes.size() || !file.commit()) throw std::runtime_error("Cannot finish manifest");
}

} // namespace offline::terrain
