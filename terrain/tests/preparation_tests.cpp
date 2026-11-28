#include "offline/preparation.hpp"
#include "offline/physical_scales.hpp"

#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QTemporaryDir>
#include <gdal_priv.h>
#include <ogr_spatialref.h>
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <stdexcept>

namespace t = offline::terrain;
namespace fs = std::filesystem;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void rejects(const std::function<void()>& operation) {
    bool threw = false;
    try { operation(); } catch (const std::exception&) { threw = true; }
    require(threw, "Invalid input was accepted");
}

void write_text(const fs::path& path, const QByteArray& bytes) {
    QFile file(QString::fromStdString(path.string()));
    require(file.open(QIODevice::WriteOnly) && file.write(bytes) == bytes.size(), "Cannot write test fixture");
}

t::Raster plane() {
    t::Raster raster;
    raster.grid = t::Grid(20, 20, -100);
    raster.transform = {500000, 0.5, 0, 4000010, 0, -0.5};
    raster.cell_m = 0.5;
    OGRSpatialReference crs;
    require(crs.SetFromUserInput("EPSG:32610") == OGRERR_NONE, "Cannot build test CRS");
    raster.projection_wkt = crs.exportToWkt();
    return raster;
}

void test_holes() {
    t::Grid dem(10, 10, -100), aoi(10, 10, 1);
    dem(3, 3) = t::nodata;                    // One enclosed cell: fill it.
    dem(0, 3) = dem(1, 3) = t::nodata;       // Connected to edge: preserve it.
    dem(6, 6) = dem(6, 7) = t::nodata;       // Too large for this limit.
    const auto filled = t::fill_enclosed_holes(dem, aoi, 0.5, 0.25);
    require(dem(3, 3) == -100 && filled(3, 3) == 1, "Interior hole was not filled");
    require(std::isnan(dem(0, 3)) && std::isnan(dem(1, 3)), "Open edge was extrapolated");
    require(std::isnan(dem(6, 6)), "Oversize hole was filled");
    dem(3, 3) = t::nodata;
    aoi(3, 4) = 0;
    (void)t::fill_enclosed_holes(dem, aoi, 0.5, 1);
    require(std::isnan(dem(3, 3)), "AOI boundary gap was filled");
    rejects([&] { (void)t::fill_enclosed_holes(dem, aoi, 0, 1); });
    aoi.values.clear();
    rejects([&] { (void)t::fill_enclosed_holes(dem, aoi, 0.5, 1); });
}

void test_preparation(const fs::path& root) {
    const auto path = root / "plane.tif";
    auto source = plane();
    t::write_raster(path, source.grid, source, "wrong elevation units", "ft");
    rejects([&] { (void)t::read_dem(path); });
    t::write_raster(path, source.grid, source, "plane", "m");
    t::PreparationSettings settings;
    settings.cell_m = 1;
    settings.target_crs = "EPSG:32610";
    auto result = t::prepare_dem(path, settings);
    require(result.analysis.grid.rows == 10 && result.analysis.grid.cols == 10, "Resampling lost edge cells");
    require(result.analysis.transform == std::array<double, 6>{500000, 1, 0, 4000010, 0, -1}, "Grid alignment changed");
    for (float value : result.analysis.grid.values) require(value == -100, "Constant field changed under resampling");

    // Set the right half to a deliberately absurd value. The polygon boundary
    // falls inside a target cell; source-side masking must exclude that value.
    for (int r = 0; r < 20; ++r)
        for (int c = 11; c < 20; ++c) source.grid(r, c) = 1000;
    t::write_raster(path, source.grid, source, "boundary contamination fixture", "m");
    const auto aoi = root / "aoi.geojson";
    write_text(aoi, R"({"type":"Polygon","coordinates":[[[500000,4000000],[500005.6,4000000],[500005.6,4000010],[500000,4000010],[500000,4000000]]]})");
    settings.aoi_file = aoi;
    settings.aoi_crs = "EPSG:32610";
    settings.resampling = "mean";
    result = t::prepare_dem(path, settings);
    for (int r = 0; r < 10; ++r) {
        require(result.analysis.grid(r, 5) == -100, "Outside-AOI values contaminated the analysis");
        require(std::isnan(result.analysis.grid(r, 6)), "Output grew beyond AOI");
        require(result.context(r, 6) == 1000, "Display context lost the outer frame");
    }
    settings.max_output_cells = 5;
    rejects([&] { (void)t::prepare_dem(path, settings); });
    settings.max_output_cells = 2000000;
    settings.target_crs = "EPSG:4326";
    rejects([&] { (void)t::prepare_dem(path, settings); });
    settings.target_crs = "EPSG:32610";
    write_text(aoi, R"({"type":"FeatureCollection","features":[]})");
    rejects([&] { (void)t::prepare_dem(path, settings); });

    // A separate geographic fixture tests transformation rather than a metric
    // copy. Its spatial scale is small enough that a constant surface is exact.
    source = plane();
    source.transform = {-123, 0.00001, 0, 36.1, 0, -0.00001};
    OGRSpatialReference geographic;
    geographic.SetFromUserInput("EPSG:4326");
    source.projection_wkt = geographic.exportToWkt();
    t::write_raster(path, source.grid, source, "geographic plane", "m");
    settings.aoi_file.clear(); settings.aoi_crs.clear();
    result = t::prepare_dem(path, settings);
    require(result.analysis.cell_m == 1, "Projected cell size changed");
    int finite = 0;
    for (float value : result.analysis.grid.values) if (std::isfinite(value)) {
        ++finite; require(value == -100, "Reprojection changed a constant surface");
    }
    require(finite > 100, "Geographic fixture has no useful projected support");
    OGRSpatialReference target;
    target.SetFromUserInput("EPSG:32610");
    geographic.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    target.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    std::unique_ptr<OGRCoordinateTransformation, decltype(&OCTDestroyCoordinateTransformation)> transform(
        OGRCreateCoordinateTransformation(&geographic, &target), OCTDestroyCoordinateTransformation);
    require(transform != nullptr, "Cannot create independent coordinate check");
    const auto& frame = result.analysis.transform;
    for (int row : {0, 20}) for (int col : {0, 20}) {
        double x = source.transform[0] + col * source.transform[1];
        double y = source.transform[3] + row * source.transform[5];
        require(transform->Transform(1, &x, &y), "Test corner projection failed");
        require(x >= frame[0] - 1e-8 && x <= frame[0] + result.analysis.grid.cols * frame[1] + 1e-8 &&
                y <= frame[3] + 1e-8 && y >= frame[3] + result.analysis.grid.rows * frame[5] - 1e-8,
                "Prepared envelope clipped a source corner");
    }
}

void test_profiles(const fs::path& root, const fs::path& source) {
    auto preparation_for = [&](const char* name) {
        const auto profile = source / "config/cases" / name / "preparation.jsonc";
        auto settings = t::read_preparation_settings(profile);
        const auto expected = source / "examples" / name / "analysis_aoi.geojson";
        require(settings.aoi_file.is_absolute() && fs::equivalent(settings.aoi_file, expected),
                "Preparation profile does not resolve to its own map boundary");
        return settings;
    };
    const auto preparation = preparation_for("Case1");
    preparation_for("Case2");
    preparation_for("Case3");
    auto analysis = t::read_settings(source / "config/shared/terrain_segmentation_reference.jsonc");
    t::apply_physical_scales(analysis, 0.5, source / "config/shared/physical_scales_example.jsonc");
    require(analysis.features.smooth_sigma_cells == 1 && analysis.features.vrm_window_m == 5.5,
            "Physical smoothing/VRM scales changed");
    require(analysis.features.bpi_local_scale_m == 5 && analysis.features.bpi_broad_scale_m == 25,
            "Physical BPI scales changed");
    require(analysis.segmentation->swath_m == 3 && analysis.segmentation->border_crop_cells == 3,
            "SLIC scale override/crop was ignored");
    require(std::abs(analysis.merging->min_area_floor_m2 - std::acos(-1.0) * 2.75 * 2.75) < 1e-10,
            "Physical minimum-area floor changed");
    const auto resolved = root / "resolved.json";
    write_text(resolved, QByteArray::fromStdString(analysis.source_json));
    require(t::read_settings(resolved).merging->min_area_floor_m2 == analysis.merging->min_area_floor_m2,
            "Resolved configuration does not reproduce effective settings");

    // Mutate the parsed profile rather than interpreting annotated text as strict JSON.
    auto object = QJsonDocument::fromJson(QByteArray::fromStdString(preparation.source_json)).object();
    object["cell_m"] = -1;
    write_text(resolved, QJsonDocument(object).toJson());
    rejects([&] { (void)t::read_preparation_settings(resolved); });
    object["cell_m"] = 0.5; object["typo"] = true;
    write_text(resolved, QJsonDocument(object).toJson());
    rejects([&] { (void)t::read_preparation_settings(resolved); });
}

int main(int argc, char** argv) {
    try {
        require(argc == 2, "Pass the project source directory");
        GDALAllRegister();
        QTemporaryDir directory;
        require(directory.isValid(), "Cannot create temporary test directory");
        const fs::path root = directory.path().toStdString();
        test_holes();
        test_preparation(root);
        test_profiles(root, argv[1]);
        std::cout << "Preparation, support, CRS, physical scales and configuration checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
