#include "offline/terrain_io.hpp"
#include "offline/preparation.hpp"
#include "offline/physical_scales.hpp"
#include "cleanup_io.hpp"
#include "knoll_io.hpp"

#include <iostream>
#include <cmath>
#include <stdexcept>

int main(int argc, char** argv) {
    namespace terrain = offline::terrain;
    namespace fs = std::filesystem;

    try {
        fs::path input, config, output, preparation, physical, cleanup, knolls;
        bool strips=false;
        
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option=="--strips") {
                if (strips) throw std::invalid_argument("Repeated option: --strips");
                strips=true;
                continue;
            }
            if (option == "--help") {
                std::cout << "Usage: terrain_analyze --input DEM.tif --config SETTINGS.jsonc --output NEW_DIR\n"
                            "Features and cell policy; schema 3 also runs masked SLIC and policy consensus.\n"
                            "Add --cleanup PROFILE.jsonc after merging for terrain and planning regions. No routes.\n"
                            "Add --knolls PROFILE.jsonc with --cleanup for plane-descent knoll candidates and footprints.\n"
                            "Add --strips with --cleanup for unconnected global and regional survey lines.\n"
                            "Input: AOI-masked, north-up, square pixels, projected metre CRS.\n"
                            "Add --preparation PREPARATION.jsonc to load raw GRD/GeoTIFF, project, resample and mask.\n"
                            "Add --physical SCALES.jsonc to derive feature scales from explicit physical assumptions.\n";
                return 0;
            }
            fs::path* destination = option == "--input" ? &input : option == "--config" ? &config :
                                    option == "--output" ? &output : option == "--preparation" ? &preparation :
                                    option == "--physical" ? &physical : option == "--cleanup" ? &cleanup :
                                    option == "--knolls" ? &knolls : nullptr;
            if (!destination) throw std::runtime_error("Unknown option: " + option);
            if (!destination->empty()) throw std::runtime_error("Repeated option: " + option);
            if (++i == argc) throw std::runtime_error("Missing value for " + option);
            *destination = argv[i];
        }
        
        if (input.empty() || config.empty() || output.empty())
            throw std::runtime_error("--input, --config and --output are required; see --help");
        // Refuse reuse so failed/old analyses cannot be mistaken for this run.
        // The manifest is written last and is the completion marker.
        if (fs::exists(output)) throw std::runtime_error("Output directory already exists: " + output.string());
        auto settings = terrain::read_settings(config);
        std::optional<terrain::CleanupSettings> cleanup_settings;
        if (!cleanup.empty()) {
            if (!settings.merging) throw std::invalid_argument("--cleanup requires a merging configuration");
            cleanup_settings=terrain::read_cleanup(cleanup,settings.cleanup_json);
        }
        std::optional<terrain::KnollSettings> knoll_settings;
        if (strips && !cleanup_settings) throw std::invalid_argument("--strips requires --cleanup");
        if (!knolls.empty()) {
            if (!cleanup_settings) throw std::invalid_argument("--knolls requires --cleanup");
            knoll_settings=terrain::read_knoll_settings(knolls,settings.knolls_json);
        }
        std::optional<terrain::PreparedDem> prepared;
        if (!preparation.empty()) {
            prepared = terrain::prepare_dem(input, terrain::read_preparation_settings(preparation));
            settings.preparation_json = prepared->provenance_json;
        }
        const auto raster = prepared ? std::move(prepared->analysis) : terrain::read_dem(input);
        if (!physical.empty()) terrain::apply_physical_scales(settings, raster.cell_m, physical);
        const auto features = terrain::extract_features(raster.grid, raster.cell_m, settings.features);
        const auto policy = terrain::classify_policy(features, settings.policy);
        std::optional<terrain::SegmentationResult> segmentation;
        if (settings.segmentation)
            segmentation = terrain::segment_terrain(raster.grid, features, raster.cell_m, settings.policy, *settings.segmentation);
        std::optional<terrain::MergeResult> merging;
        if (settings.merging) {
            auto cropped_slope = features.slope;
            for (std::size_t i = 0; i < cropped_slope.values.size(); ++i)
                if (!segmentation->support.values[i]) cropped_slope.values[i] = terrain::nodata;
            merging = terrain::merge_superpixels(segmentation->supported_slic, segmentation->policy_final,
                                                  cropped_slope, raster.cell_m, *settings.merging);
        }
        std::optional<terrain::PlanningRegions> regions;
        if (cleanup_settings) regions=terrain::clean_regions(*merging,features,raster.cell_m,*settings.merging,*cleanup_settings);
        if (!fs::create_directories(output)) throw std::runtime_error("Could not create a fresh output directory");
        const auto save = [&](const char* name, const terrain::Grid& grid, const char* units, bool classes = false) {
            terrain::write_raster(output / (std::string(name) + ".tif"), grid, raster, name, units, classes);
        };
        save("dem_analysis", raster.grid, "m");
        if (prepared) {
            save("dem_context", prepared->context, "m");
            save("analysis_aoi_mask", prepared->aoi_mask, "flag", true);
            // Zero means observed/not interpolated; it must not be encoded as byte-class nodata.
            for (std::size_t i=0;i<raster.grid.values.size();++i)
                if (!std::isfinite(raster.grid.values[i])) prepared->filled_mask.values[i]=terrain::nodata;
            save("interpolated_holes", prepared->filled_mask, "flag");
        }
        save("dem_smooth", features.smoothed_dem, "m");
        save("slope", features.slope, "rad");
        save("aspect", features.aspect, "rad");
        save("k1", features.k1, "1/m");
        save("k2", features.k2, "1/m");
        save("curvature_boundary_affected",
             terrain::curvature_boundary_affected(raster.grid, raster.cell_m, settings.features), "flag");
        save("vrm", features.vrm, "1");
        save("bpi", features.bpi, "m");
        save("policy_raw", policy.raw, "class", true);
        save("policy_filtered", policy.filtered, "class", true);
        if (segmentation) {
            terrain::write_labels(output / "slic_labels.tif", segmentation->slic, raster, "SLIC before support crop");
            terrain::write_labels(output / "slic_supported.tif", segmentation->supported_slic, raster, "SLIC on cropped support");
            save("segmentation_support", segmentation->support, "flag", true);
            save("segmentation_policy_raw", segmentation->policy_raw, "class", true);
            save("segmentation_policy_consensus", segmentation->policy_consensus, "class", true);
            save("segmentation_policy_final", segmentation->policy_final, "class", true);
        }
        if (merging) {
            terrain::write_labels(output / "macro_initial_labels.tif", merging->labels, raster, "Initial RAG macroregions (not planning regions)");
            terrain::Grid classes(raster.grid.rows, raster.grid.cols, 0);
            for (std::size_t i = 0; i < classes.values.size(); ++i)
                if (merging->labels.values[i]) classes.values[i] = merging->classes.at(merging->labels.values[i]);
            save("macro_initial_policy", classes, "class", true);
        }
        if (regions) {
            terrain::write_regions(output,raster,*regions);
            std::cout << "Terrain regions: " << regions->terrain_rows.size() << "; planning regions: "
                      << regions->planning_rows.size() << "; edge-connected pieces: " << regions->piece_rows.size()
                      << "; islands absorbed: " << regions->islands << "; strip-based absorptions: " << regions->absorbed
                      << "; BPI children: " << regions->split_children << "; arm reassignments: " << regions->pruned_arms << '\n';
        }
        if (knoll_settings) {
            auto analysis = raster.grid;
            for (std::size_t i=0; i<analysis.values.size(); ++i)
                if (!segmentation->support.values[i]) analysis.values[i]=terrain::nodata;
            const auto result=terrain::detect_knolls(analysis,prepared ? prepared->context : analysis,
                prepared ? prepared->aoi_mask : segmentation->support,regions->planning,
                regions->planning_rows,raster.cell_m,*knoll_settings);
            terrain::write_knolls(output,raster,result);
            settings.knoll_prominence_m=result.prominence_min_m;
            settings.knoll_descent_m=result.descent_max_m;
            std::cout << "Knoll candidates: " << result.candidates.size() << '\n';
        }
        if (strips) {
            const auto patterns=terrain::make_survey_strips(*regions,raster.cell_m,*cleanup_settings);
            terrain::write_strips(output,raster,patterns,cleanup_settings->min_lines);
            settings.strip_inventory=true;
        }
        terrain::write_manifest(output / "manifest.json", input, raster, settings, policy,
                                segmentation ? &*segmentation : nullptr, merging ? &*merging : nullptr);
        std::cout << "Terrain analysis complete: " << raster.grid.cols << " x " << raster.grid.rows
                  << ", cell=" << raster.cell_m << " m, BPI sigma=" << policy.bpi_sigma_m << " m\n"
                  << "Outputs: " << output << "\n"
                  << "Scope: " << (segmentation ? "features, masked SLIC and consensus policy" : "features and cell policy")
                  << (merging ? ", initial adjacency-graph merge" : "")
                  << (regions ? ", cleaned terrain and planning regions" : "")
                  << (knoll_settings ? ", knoll candidates and footprints" : "")
                  << (strips ? ", unconnected survey strips" : "") << "; no continuous routes.\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "Terrain analysis error: " << error.what() << '\n';
        return 1;
    }
}
