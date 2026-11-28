#include "offline/preparation.hpp"
#include "filters.hpp"
#include "json_config.hpp"

#include <gdal_alg.h>
#include <gdal_priv.h>
#include <gdal_utils.h>
#include <ogr_geometry.h>
#include <ogr_spatialref.h>
#include <QJsonArray>
#include <algorithm>
#include <iomanip>
#include <memory>
#include <sstream>

namespace offline::terrain {
namespace {
struct CloseDataset { void operator()(GDALDataset* p) const { if (p) GDALClose(p); } };
using Dataset = std::unique_ptr<GDALDataset, CloseDataset>;
using Geometry = std::unique_ptr<OGRGeometry>;

void check(CPLErr status, const char* operation) {
    if (status != CE_None) throw std::runtime_error(std::string(operation) + ": " + CPLGetLastErrorMsg());
}

OGRSpatialReference parse_crs(const std::string& text, bool require_metric = false) {
    OGRSpatialReference crs;
    if (text.empty() || crs.SetFromUserInput(text.c_str()) != OGRERR_NONE)
        throw std::runtime_error("Missing or invalid CRS: " + text);
    crs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER); // x/y always easting/northing or lon/lat.
    if (require_metric && (!crs.IsProjected() || std::abs(crs.GetLinearUnits() - 1) > 1e-9))
        throw std::runtime_error("Target CRS must be projected in metres");
    return crs;
}

Dataset memory_raster(const Raster& raster, const Grid& data) {
    auto* driver = GetGDALDriverManager()->GetDriverByName("MEM");
    if (!driver) throw std::runtime_error("GDAL MEM driver unavailable");
    Dataset result(driver->Create("", data.cols, data.rows, 1, GDT_Float32, nullptr));
    if (!result) throw std::runtime_error("Cannot allocate raster");
    auto transform = raster.transform;
    check(result->SetGeoTransform(transform.data()), "Set raster transform");
    check(result->SetProjection(raster.projection_wkt.c_str()), "Set raster CRS");
    auto* band = result->GetRasterBand(1);
    check(band->SetNoDataValue(nodata), "Set nodata");
    check(band->RasterIO(GF_Write, 0, 0, data.cols, data.rows, const_cast<float*>(data.values.data()),
                         data.cols, data.rows, GDT_Float32, 0, 0), "Write memory raster");
    return result;
}

std::vector<Geometry> load_polygons(const PreparationSettings& settings, const std::string& target_wkt) {
    if (settings.aoi_file.empty()) return {};
    const auto root = config_detail::read_object(settings.aoi_file);
    std::vector<QJsonObject> objects;
    const auto add_feature = [&](const QJsonValue& value) {
        if (!value.isObject() || value.toObject()["type"] != "Feature" || !value.toObject()["geometry"].isObject())
            throw std::runtime_error("AOI features must contain polygon geometry");
        objects.push_back(value.toObject()["geometry"].toObject());
    };
    if (root["type"] == "FeatureCollection") {
        if (!root["features"].isArray()) throw std::runtime_error("AOI features must be an array");
        for (const auto& feature : root["features"].toArray()) add_feature(feature);
    } else if (root["type"] == "Feature") add_feature(root);
    else objects.push_back(root);
    if (objects.empty()) throw std::runtime_error("Empty AOI");

    auto source_crs = parse_crs(settings.aoi_crs), target_crs = parse_crs(target_wkt);
    std::unique_ptr<OGRCoordinateTransformation, decltype(&OCTDestroyCoordinateTransformation)> transform(
        OGRCreateCoordinateTransformation(&source_crs, &target_crs), OCTDestroyCoordinateTransformation);
    if (!transform) throw std::runtime_error("Cannot transform AOI coordinates");
    std::vector<Geometry> polygons;
    for (const auto& object : objects) {
        Geometry geometry(OGRGeometryFactory::createFromGeoJson(config_detail::serialize(object).c_str()));
        if (!geometry || (wkbFlatten(geometry->getGeometryType()) != wkbPolygon &&
                          wkbFlatten(geometry->getGeometryType()) != wkbMultiPolygon) ||
            geometry->IsEmpty() || !geometry->IsValid())
            throw std::runtime_error("AOI must contain valid, nonempty Polygon/MultiPolygon geometries");
        if (geometry->transform(transform.get()) != OGRERR_NONE || !geometry->IsValid())
            throw std::runtime_error("AOI transformation failed");
        polygons.push_back(std::move(geometry));
    }
    return polygons;
}

Grid polygon_mask(const Raster& reference, const PreparationSettings& settings) {
    if (settings.aoi_file.empty()) return Grid(reference.grid.rows, reference.grid.cols, 1);
    auto polygons = load_polygons(settings, reference.projection_wkt);
    Grid result(reference.grid.rows, reference.grid.cols, 0);
    auto raster = memory_raster(reference, result);
    std::vector<OGRGeometryH> handles;
    for (const auto& polygon : polygons) handles.push_back(OGRGeometry::ToHandle(polygon.get()));
    std::vector<double> values(handles.size(), 1);
    const int band_number = 1;
    // Default rasterization uses pixel centres. Holes in polygons remain outside.
    check(GDALRasterizeGeometries(raster.get(), 1, &band_number, static_cast<int>(handles.size()),
                                  handles.data(), nullptr, nullptr, values.data(), nullptr, nullptr, nullptr), "Rasterize AOI");
    check(raster->GetRasterBand(1)->RasterIO(GF_Read, 0, 0, result.cols, result.rows, result.values.data(),
                                           result.cols, result.rows, GDT_Float32, 0, 0), "Read AOI mask");
    return result;
}

Raster read_source(const std::filesystem::path& path, const PreparationSettings& settings) {
    Dataset input(static_cast<GDALDataset*>(GDALOpen(path.string().c_str(), GA_ReadOnly)));
    if (!input || input->GetRasterCount() != 1) throw std::runtime_error("Input must be a single-band GDAL raster");
    const auto cells = static_cast<std::size_t>(input->GetRasterXSize()) * input->GetRasterYSize();
    if (cells > 100000000) throw std::runtime_error("Source exceeds 100 million cells; crop it before analysis");
    Raster result;
    check(input->GetGeoTransform(result.transform.data()), "Read source transform");
    for (double v : result.transform) if (!std::isfinite(v)) throw std::runtime_error("Non-finite source transform");
    double inverse[6];
    if (!GDALInvGeoTransform(result.transform.data(), inverse)) throw std::runtime_error("Singular source transform");
    auto crs = parse_crs(settings.source_crs.empty() ? input->GetProjectionRef() : settings.source_crs);
    result.projection_wkt = crs.exportToWkt();
    result.grid = Grid(input->GetRasterYSize(), input->GetRasterXSize());
    validate(result.grid);
    auto* band = input->GetRasterBand(1);
    int has_scale = 0, has_offset = 0;
    const auto scale = band->GetScale(&has_scale), offset = band->GetOffset(&has_offset);
    if ((has_scale && scale != 1) || (has_offset && offset != 0))
        throw std::runtime_error("Convert scaled bands to metre elevations before use");
    const std::string units = band->GetUnitType();
    if (!units.empty() && units != "m" && units != "metre" && units != "meter")
        throw std::runtime_error("Source elevation units conflict with the required metres");
    check(band->RasterIO(GF_Read, 0, 0, result.grid.cols, result.grid.rows, result.grid.values.data(),
                         result.grid.cols, result.grid.rows, GDT_Float32, 0, 0), "Read source elevations");
    int has_nodata = 0;
    const auto missing = band->GetNoDataValue(&has_nodata);
    std::vector<unsigned char> mask(cells);
    check(band->GetMaskBand()->RasterIO(GF_Read, 0, 0, result.grid.cols, result.grid.rows, mask.data(),
                                       result.grid.cols, result.grid.rows, GDT_Byte, 0, 0), "Read source mask");
    for (std::size_t i = 0; i < cells; ++i) {
        auto& value = result.grid.values[i];
        if (!mask[i] || !std::isfinite(value) || (has_nodata && value == static_cast<float>(missing))) value = nodata;
    }
    return result;
}

std::string precise(double value) {
    std::ostringstream stream;
    stream << std::setprecision(17) << value;
    return stream.str();
}

Raster warp(const Raster& source, const PreparationSettings& settings) {
    auto target_crs = parse_crs(settings.target_crs, true);
    const std::string target_wkt = target_crs.exportToWkt();
    auto input = memory_raster(source, source.grid);
    // Estimate the full projected envelope without allocating the output DEM.
    // Round outward: a rounded-down intermediate raster size can otherwise
    // discard a narrow source-edge strip before the final grid is aligned.
    const std::string destination = "DST_SRS=" + target_wkt;
    const char* transform_options[] = {destination.c_str(), nullptr};
    std::unique_ptr<void, decltype(&GDALDestroyGenImgProjTransformer)> transformer(
        GDALCreateGenImgProjTransformer2(input.get(), nullptr, transform_options), GDALDestroyGenImgProjTransformer);
    if (!transformer) throw std::runtime_error("Cannot project source footprint");
    std::array<double, 6> t;
    std::array<double, 4> extent;
    int suggested_cols = 0, suggested_rows = 0;
    check(GDALSuggestedWarpOutput2(input.get(), GDALGenImgProjTransform, transformer.get(), t.data(),
        &suggested_cols, &suggested_rows, extent.data(), GDAL_SWO_ROUND_UP_SIZE), "Project source envelope");
    const auto cell = settings.cell_m;
    const double xmin = std::floor(extent[0] / cell) * cell;
    const double ymin = std::floor(extent[1] / cell) * cell;
    const double xmax = std::ceil(extent[2] / cell) * cell;
    const double ymax = std::ceil(extent[3] / cell) * cell;
    const double rows = std::round((ymax - ymin) / cell), cols = std::round((xmax - xmin) / cell);
    if (!std::isfinite(rows * cols) || rows < 2 || cols < 2 || rows * cols > settings.max_output_cells)
        throw std::runtime_error("Prepared raster is too small or exceeds max_output_cells; check CRS and resolution");
    std::vector<std::string> arguments{"-of", "MEM", "-t_srs", target_wkt, "-tr", precise(cell), precise(cell),
        "-te", precise(xmin), precise(ymin), precise(xmax), precise(ymax), "-r",
        settings.resampling == "median" ? "med" : settings.resampling == "mean" ? "average" : "near",
        "-dstnodata", "nan", "-ot", "Float32", "-et", "0", "-wo", "NUM_THREADS=1"};
    std::vector<char*> argv;
    for (auto& arg : arguments) argv.push_back(arg.data());
    argv.push_back(nullptr);
    std::unique_ptr<GDALWarpAppOptions, decltype(&GDALWarpAppOptionsFree)> options(
        GDALWarpAppOptionsNew(argv.data(), nullptr), GDALWarpAppOptionsFree);
    if (!options) throw std::runtime_error("Cannot configure GDAL resampling");
    GDALWarpAppOptionsSetQuiet(options.get(), true);
    GDALDatasetH handle = input.get();
    int usage_error = 0;
    Dataset output(static_cast<GDALDataset*>(GDALWarp("", nullptr, 1, &handle, options.get(), &usage_error)));
    if (!output || usage_error) throw std::runtime_error("GDAL raster preparation failed");
    Raster result;
    result.grid = Grid(output->GetRasterYSize(), output->GetRasterXSize());
    result.cell_m = cell;
    result.projection_wkt = target_wkt;
    check(output->GetGeoTransform(result.transform.data()), "Read prepared transform");
    check(output->GetRasterBand(1)->RasterIO(GF_Read, 0, 0, result.grid.cols, result.grid.rows, result.grid.values.data(),
        result.grid.cols, result.grid.rows, GDT_Float32, 0, 0), "Read prepared elevations");
    return result;
}
} // namespace

Grid fill_enclosed_holes(Grid& dem, const Grid& aoi, double cell_m, double max_area_m2) {
    validate(dem);
    validate(aoi);
    if (aoi.rows != dem.rows || aoi.cols != dem.cols || !std::isfinite(cell_m) || cell_m <= 0 ||
        !std::isfinite(max_area_m2) || max_area_m2 < 0) throw std::invalid_argument("Invalid hole-fill arguments");
    Grid filled(dem.rows, dem.cols, 0);
    if (max_area_m2 == 0) return filled;
    std::vector<bool> seen(dem.values.size(), false);
    std::vector<std::size_t> accepted;
    // Components that touch the array edge or an AOI boundary are not holes.
    // This also preserves explicitly excluded islands and open gaps at the edge.
    for (std::size_t start = 0; start < dem.values.size(); ++start) {
        if (seen[start] || aoi.values[start] != 1 || std::isfinite(dem.values[start])) continue;
        std::vector<std::size_t> component{start};
        seen[start] = true;
        bool enclosed = true;
        for (std::size_t cursor = 0; cursor < component.size(); ++cursor) {
            const auto index = component[cursor];
            const int row = static_cast<int>(index / dem.cols), col = static_cast<int>(index % dem.cols);
            for (const auto& delta : {std::pair<int, int>{-1, 0}, {1, 0}, {0, -1}, {0, 1}}) {
                const int r = row + delta.first, c = col + delta.second;
                if (r < 0 || c < 0 || r == dem.rows || c == dem.cols) { enclosed = false; continue; }
                const auto next = dem.index(r, c);
                if (aoi.values[next] != 1) enclosed = false;
                else if (!seen[next] && !std::isfinite(dem.values[next])) {
                    seen[next] = true;
                    component.push_back(next);
                }
            }
        }
        if (enclosed && component.size() * cell_m * cell_m <= max_area_m2)
            accepted.insert(accepted.end(), component.begin(), component.end());
    }
    if (!accepted.empty()) {
        const auto nearest = detail::fill_nearest(dem);
        for (auto index : accepted) { dem.values[index] = nearest.values[index]; filled.values[index] = 1; }
    }
    return filled;
}

PreparedDem prepare_dem(const std::filesystem::path& input, const PreparationSettings& settings) {
    GDALAllRegister();
    if (!std::isfinite(settings.cell_m) || settings.cell_m <= 0 || settings.max_output_cells < 4 ||
        settings.max_output_cells > 100000000 || !std::isfinite(settings.fill_holes_max_area_m2) ||
        settings.fill_holes_max_area_m2 < 0)
        throw std::invalid_argument("Invalid preparation size/area limits");
    if (settings.resampling != "median" && settings.resampling != "mean" && settings.resampling != "nearest")
        throw std::invalid_argument("Unknown raster resampling method");
    if (settings.aoi_file.empty() != settings.aoi_crs.empty())
        throw std::invalid_argument("AOI path and CRS must be supplied together");
    auto source = read_source(input, settings);
    PreparedDem result;
    auto context = warp(source, settings);
    if (!settings.aoi_file.empty()) {
        result.context = std::move(context.grid);
        const auto source_mask = polygon_mask(source, settings);
        // Mask before aggregation: extrapolated cells must not influence valid
        // edge cells. A second mask after warping fixes the exact target support.
        for (std::size_t i = 0; i < source.grid.values.size(); ++i)
            if (source_mask.values[i] != 1) source.grid.values[i] = nodata;
        result.analysis = warp(source, settings);
    } else {
        result.context = context.grid;
        result.analysis = std::move(context);
    }
    result.aoi_mask = polygon_mask(result.analysis, settings);
    for (std::size_t i = 0; i < result.analysis.grid.values.size(); ++i)
        if (result.aoi_mask.values[i] != 1) result.analysis.grid.values[i] = nodata;
    if (std::none_of(result.analysis.grid.values.begin(), result.analysis.grid.values.end(),
                     [](float v) { return std::isfinite(v); })) throw std::runtime_error("AOI has no valid elevations");
    result.filled_mask = fill_enclosed_holes(result.analysis.grid, result.aoi_mask, settings.cell_m, settings.fill_holes_max_area_m2);
    QJsonObject provenance{
        {"algorithm", "gdal_raster_resampling_aoi_v1"}, {"gdal_version", GDALVersionInfo("RELEASE_NAME")},
        {"settings", QJsonDocument::fromJson(QByteArray::fromStdString(settings.source_json)).object()},
        {"source_crs_wkt", QString::fromStdString(source.projection_wkt)},
        {"filled_cells", static_cast<double>(std::count(result.filled_mask.values.begin(), result.filled_mask.values.end(), 1))},
        {"matches_legacy_point_regridding", false}};
    if (!settings.aoi_file.empty()) {
        provenance["aoi_file"] = QString::fromStdString(std::filesystem::canonical(settings.aoi_file).string());
        provenance["aoi_sha256"] = QString::fromStdString(file_sha256(settings.aoi_file));
        provenance["aoi_coordinates_crs"] = QString::fromStdString(settings.aoi_crs);
    }
    result.provenance_json = config_detail::serialize(provenance);
    return result;
}

} // namespace offline::terrain
