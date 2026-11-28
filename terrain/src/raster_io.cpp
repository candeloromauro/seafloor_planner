#include "offline/terrain_io.hpp"

#include <gdal_priv.h>
#include <ogr_spatialref.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

namespace offline::terrain {
namespace {
struct DatasetCloser {
    void operator()(GDALDataset* dataset) const { if (dataset) GDALClose(dataset); }
};
using Dataset = std::unique_ptr<GDALDataset, DatasetCloser>;

void check(CPLErr error, const std::string& action) {
    if (error != CE_None) throw std::runtime_error(action + ": " + CPLGetLastErrorMsg());
}
} // namespace

static Raster read_layer(const std::filesystem::path& path, bool elevation) {
    GDALAllRegister();
    Dataset dataset(static_cast<GDALDataset*>(GDALOpen(path.string().c_str(), GA_ReadOnly)));
    if (!dataset) throw std::runtime_error("Cannot open DEM: " + path.string());
    if (dataset->GetRasterCount() != 1) throw std::runtime_error("DEM must have exactly one band");
    Raster raster;
    check(dataset->GetGeoTransform(raster.transform.data()), "Read DEM geotransform");
    raster.projection_wkt = dataset->GetProjectionRef();
    OGRSpatialReference crs;
    if (raster.projection_wkt.empty() || crs.SetFromUserInput(raster.projection_wkt.c_str()) != OGRERR_NONE ||
        !crs.IsProjected() || std::abs(crs.GetLinearUnits() - 1.0) > 1e-9)
        throw std::runtime_error("DEM must use a projected CRS with metre units; reproject upstream");
    const auto& t = raster.transform;
    for (double value : t)
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite geotransform");
    if (t[1] <= 0 || t[5] >= 0 || t[2] != 0 || t[4] != 0 ||
        std::abs(t[1] + t[5]) > 1e-8 * t[1])
        throw std::runtime_error("DEM must be north-up with square, unrotated pixels");
    raster.cell_m = t[1];
    raster.grid = Grid(dataset->GetRasterYSize(), dataset->GetRasterXSize());
    validate(raster.grid);
    auto* band = dataset->GetRasterBand(1);
    const std::string unit = band->GetUnitType();
    if (elevation && !unit.empty() && unit != "m" && unit != "meter" && unit != "metre")
        throw std::runtime_error("Expected metre elevation band; found unit: " + unit);
    check(band->RasterIO(GF_Read, 0, 0, raster.grid.cols, raster.grid.rows,
                         raster.grid.values.data(), raster.grid.cols, raster.grid.rows,
                         GDT_Float32, 0, 0), "Read DEM elevations");
    int has_nodata = 0;
    const double stored_nodata = band->GetNoDataValue(&has_nodata);
    int has_scale = 0, has_offset = 0;
    const double scale = band->GetScale(&has_scale), offset = band->GetOffset(&has_offset);
    if ((has_scale && scale != 1) || (has_offset && offset != 0))
        throw std::runtime_error("Scaled/offset bands must be converted to metre elevations upstream");
    std::vector<std::uint8_t> mask(raster.grid.values.size());
    check(band->GetMaskBand()->RasterIO(GF_Read, 0, 0, raster.grid.cols, raster.grid.rows,
                                       mask.data(), raster.grid.cols, raster.grid.rows,
                                       GDT_Byte, 0, 0), "Read DEM validity mask");
    for (std::size_t i = 0; i < mask.size(); ++i) {
        float& value = raster.grid.values[i];
        if (!mask[i] || !std::isfinite(value) ||
            (has_nodata && value == static_cast<float>(stored_nodata))) value = nodata;
    }
    if (std::none_of(raster.grid.values.begin(), raster.grid.values.end(),
                     [](float value) { return std::isfinite(value); }))
        throw std::runtime_error("DEM has no valid elevations");
    return raster;
}

Raster read_dem(const std::filesystem::path& path) { return read_layer(path, true); }
Raster read_metric_layer(const std::filesystem::path& path) { return read_layer(path, false); }

void write_raster(const std::filesystem::path& path, const Grid& grid,
                  const Raster& reference, const std::string& description,
                  const std::string& units, bool policy_classes) {
    validate(grid);
    if (grid.rows != reference.grid.rows || grid.cols != reference.grid.cols)
        throw std::invalid_argument("Output raster shape differs from its reference");
    auto* driver = GetGDALDriverManager()->GetDriverByName("GTiff");
    if (!driver) throw std::runtime_error("GDAL GeoTIFF driver unavailable");
    Dataset dataset(driver->Create(path.string().c_str(), grid.cols, grid.rows, 1,
                                    policy_classes ? GDT_Byte : GDT_Float32, nullptr));
    if (!dataset) throw std::runtime_error("Cannot create raster: " + path.string());
    auto transform = reference.transform;
    check(dataset->SetGeoTransform(transform.data()), "Write geotransform");
    check(dataset->SetProjection(reference.projection_wkt.c_str()), "Write projection");
    auto* band = dataset->GetRasterBand(1);
    check(band->SetNoDataValue(policy_classes ? 0 : nodata), "Write nodata");
    band->SetDescription(description.c_str());
    check(band->SetUnitType(units.c_str()), "Write units");
    // GDAL converts float-valued class codes to bytes for the policy layers.
    check(band->RasterIO(GF_Write, 0, 0, grid.cols, grid.rows,
                         const_cast<float*>(grid.values.data()), grid.cols, grid.rows,
                         GDT_Float32, 0, 0), "Write raster values");
    check(dataset->FlushCache(), "Flush output raster");
}

void write_labels(const std::filesystem::path& path, const Labels& labels,
                  const Raster& reference, const std::string& description) {
    validate(labels);
    if (labels.rows != reference.grid.rows || labels.cols != reference.grid.cols)
        throw std::invalid_argument("Label shape differs from its reference");
    auto* driver = GetGDALDriverManager()->GetDriverByName("GTiff");
    if (!driver) throw std::runtime_error("GDAL GeoTIFF driver unavailable");
    Dataset dataset(driver->Create(path.string().c_str(), labels.cols, labels.rows, 1, GDT_Int32, nullptr));
    if (!dataset) throw std::runtime_error("Cannot create label raster: " + path.string());
    auto transform = reference.transform;
    check(dataset->SetGeoTransform(transform.data()), "Write label geotransform");
    check(dataset->SetProjection(reference.projection_wkt.c_str()), "Write label projection");
    auto* band = dataset->GetRasterBand(1);
    check(band->SetNoDataValue(0), "Write label nodata");
    band->SetDescription(description.c_str());
    check(band->RasterIO(GF_Write, 0, 0, labels.cols, labels.rows,
                         const_cast<std::int32_t*>(labels.values.data()), labels.cols, labels.rows,
                         GDT_Int32, 0, 0), "Write labels");
    check(dataset->FlushCache(), "Flush labels");
}

} // namespace offline::terrain
