#include "offline/terrain_io.hpp"
#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

int main(int argc, char** argv) {
    namespace t = offline::terrain;
    namespace fs = std::filesystem;
    try {
        require(argc == 2, "Pass output directory");
        const fs::path root = argv[1];
        const auto dem = t::read_dem(root / "dem_analysis.tif");
        const auto support = t::read_metric_layer(root / "segmentation_support.tif");
        const auto labels = t::read_metric_layer(root / "macro_initial_labels.tif");
        const auto policy = t::read_metric_layer(root / "macro_initial_policy.tif");
        for (const auto* raster : {&support, &labels, &policy})
            require(raster->transform == dem.transform && raster->grid.values.size() == dem.grid.values.size(), "Stage grids differ");
        QFile file(QString::fromStdString((root / "manifest.json").string()));
        require(file.open(QIODevice::ReadOnly), "Cannot read manifest");
        const auto manifest = QJsonDocument::fromJson(file.readAll()).object();
        const auto classes = manifest["initial_macro_classes"].toObject();
        std::set<int> observed;
        for (std::size_t i = 0; i < dem.grid.values.size(); ++i) {
            const bool kept = std::isfinite(support.grid.values[i]);
            require(!kept || std::isfinite(dem.grid.values[i]), "Support grew outside valid DEM");
            require(std::isfinite(labels.grid.values[i]) == kept, "Macro labels do not cover exactly the supported AOI");
            require(std::isfinite(policy.grid.values[i]) == kept, "Macro classes escaped AOI");
            if (kept) {
                const auto label = labels.grid.values[i];
                require(label > 0 && std::floor(label) == label, "Invalid region ID");
                require(policy.grid.values[i] == classes[QString::number(static_cast<int>(label))].toInt(), "Manifest class differs from raster");
                observed.insert(static_cast<int>(label));
            }
        }
        require(!observed.empty() && observed.size() == static_cast<std::size_t>(classes.size()), "Region summary is inconsistent");
        if (fs::exists(root / "analysis_aoi_mask.tif")) {
            const auto aoi = t::read_metric_layer(root / "analysis_aoi_mask.tif");
            const auto filled = t::read_metric_layer(root / "interpolated_holes.tif");
            for (std::size_t i=0;i<dem.grid.values.size();++i)
                require(std::isfinite(dem.grid.values[i])==std::isfinite(filled.grid.values[i]), "Interpolation flag lost valid zeros");
            for (std::size_t i = 0; i < dem.grid.values.size(); ++i)
                require(!std::isfinite(dem.grid.values[i]) || std::isfinite(aoi.grid.values[i]), "Analysis extends outside polygon");
        }
        std::cout << observed.size() << " initial regions; AOI, ownership and manifest checks passed\n";
        for (const auto* name : {"macro_clean", "planning", "piece"}) {
            const auto cleaned=t::read_metric_layer(root / (std::string(name)+"_labels.tif"));
            const auto cls=t::read_metric_layer(root / (std::string(name)+"_policy.tif"));
            require(cleaned.grid.values.size()==support.grid.values.size() && cls.grid.values.size()==support.grid.values.size(), "Cleanup shape changed");
            for (std::size_t i=0;i<support.grid.values.size();++i) {
                const bool valid=std::isfinite(support.grid.values[i]);
                require(std::isfinite(cleaned.grid.values[i])==valid && std::isfinite(cls.grid.values[i])==valid, "Cleanup changed ownership support");
                require(!valid || (cls.grid.values[i]>=1 && cls.grid.values[i]<=4), "Invalid final policy");
            }
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
