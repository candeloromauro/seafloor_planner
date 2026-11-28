#include "offline/clearance.hpp"
#include "offline/clearance_io.hpp"
#include "offline/terrain_io.hpp"

#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace clearance = offline::clearance;
namespace terrain = offline::terrain;
namespace fs = std::filesystem;

namespace {

constexpr double degrees = 180.0 / 3.14159265358979323846;

void require(bool ok, const std::string &message) {
    if (!ok)
        throw std::runtime_error(message);
}

double number(const std::map<std::string, std::string> &options, const std::string &key) {
    const auto &text = options.at(key);
    std::size_t used = 0;
    double value = 0;
    try {
        value = std::stod(text, &used);
    } catch (const std::exception &) {
        used = 0;
    }
    require(used == text.size() && std::isfinite(value), key + " needs a finite number");
    return value;
}

QJsonObject counts_json(const clearance::Counts &counts) {
    const auto share = [](std::size_t part, std::size_t whole) {
        return static_cast<double>(part) / static_cast<double>(whole);
    };
    const std::size_t valid = counts.valid(), known = counts.known();
    QJsonObject object{
        {"known_cells", static_cast<qint64>(counts.known())},
        {"nominal_cells", static_cast<qint64>(counts.nominal)},
        {"liftable_cells", static_cast<qint64>(counts.liftable)},
        {"unreachable_overhead_cells", static_cast<qint64>(counts.unreachable_overhead)},
        {"unknown_cells", static_cast<qint64>(counts.unknown)},
        {"nominal_of_valid", share(counts.nominal, valid)},
        {"liftable_of_valid", share(counts.liftable, valid)},
        {"unreachable_overhead_of_valid", share(counts.unreachable_overhead, valid)},
        {"unknown_of_valid", share(counts.unknown, valid)}};
    if (counts.known()) {
        object["nominal_of_known"] = share(counts.nominal, known);
        object["liftable_of_known"] = share(counts.liftable, known);
        object["unreachable_overhead_of_known"] = share(counts.unreachable_overhead, known);
    }
    return object;
}

const char *usage =
    "Usage: clearance_map --dem DEM.tif --envelope BOX.json --margin-horizontal M\n"
    "       --margin-vertical M --standoff M --max-range M --output NEW_DIR\n"
    "       [--heading-step DEG] [--support bilinear|nodal] [--per-heading]\n"
    "Static clearance screen of a level box vehicle on a prior DEM. For each heading it\n"
    "finds where the nominal standoff keeps the margins, where a lift within the range\n"
    "ceiling does, where no height does, and where the map cannot tell.\n"
    "DEM: north-up, square pixels, projected metre CRS. BOX: planning_box_envelope file.\n"
    "Headings are degrees counterclockwise from grid East, 15 degree step by default,\n"
    "over half a turn for a box centred on the sensor reference and a full turn otherwise.\n"
    "--per-heading also writes one relief raster per heading.\n"
    "Not a swept-volume, navigation-error or unmapped-obstacle certificate.\n";

} // namespace

int main(int argc, char **argv) {
    try {
        std::map<std::string, std::string> options{{"--heading-step", "15"},
                                                   {"--support", "bilinear"}};
        const char *required[] = {
            "--dem",       "--envelope", "--margin-horizontal", "--margin-vertical", "--standoff",
            "--max-range", "--output"};
        bool per_heading = false;
        std::map<std::string, bool> seen;
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--help") {
                std::cout << usage;
                return 0;
            }
            require(!seen[option], "Repeated option: " + option);
            seen[option] = true;
            if (option == "--per-heading") {
                per_heading = true;
                continue;
            }
            bool known = options.count(option) != 0;
            for (const char *name : required)
                known = known || option == name;
            require(known, "Unknown option: " + option);
            require(++i < argc, "Missing value for " + option);
            options[option] = argv[i];
        }
        for (const char *name : required)
            require(options.count(name) != 0, std::string(name) + " is required; see --help");

        const fs::path dem_path = options["--dem"], envelope_path = options["--envelope"];
        const fs::path output = options["--output"];
        // Refuse reuse so an old or failed screen cannot be mistaken for this run.
        // The summary is written last and is the completion marker.
        require(!fs::exists(output), "Output directory already exists: " + output.string());
        const clearance::Margins margins{number(options, "--margin-horizontal"),
                                         number(options, "--margin-vertical")};
        const clearance::Standoff standoff{number(options, "--standoff"),
                                           number(options, "--max-range")};
        const double step_deg = number(options, "--heading-step");
        require(options["--support"] == "bilinear" || options["--support"] == "nodal",
                "--support must be bilinear or nodal");
        const auto support = options["--support"] == "nodal" ? clearance::Support::nodal
                                                             : clearance::Support::bilinear;
        clearance::validate(margins);
        clearance::validate(standoff);

        const auto box = clearance::read_envelope(envelope_path);
        const auto raster = terrain::read_dem(dem_path);
        const bool full_turn = !box.envelope.centred();
        const auto headings = clearance::sweep_headings(step_deg, full_turn);
        const auto sweep = clearance::screen_headings(raster.grid, raster.cell_m, box.envelope,
                                                      margins, standoff, headings, support);
        const double reserve =
            clearance::standoff_reserve(box.envelope, margins, standoff.nominal_m);

        require(fs::create_directories(output), "Could not create a fresh output directory");
        QJsonArray written;
        const auto save = [&](const std::string &name, const terrain::Grid &grid, const char *units,
                              bool classes = false) {
            terrain::write_raster(output / (name + ".tif"), grid, raster, name, units, classes);
            written.append(QString::fromStdString(name + ".tif"));
        };
        const auto &best_relief = sweep.best_fixed_relief;
        save("relief_best_fixed_heading", best_relief, "m");
        save("lift_best_fixed_heading", clearance::required_lift(best_relief, reserve), "m");
        save("floor_best_fixed_heading",
             clearance::clearance_floor(raster.grid, best_relief, box.envelope, margins), "m");
        save("classes_best_fixed_heading",
             clearance::classify(raster.grid, best_relief, box.envelope, margins, standoff),
             "class", true);
        save("classes_per_cell_best_heading",
             clearance::classify(raster.grid, sweep.per_cell_relief, box.envelope, margins,
                                 standoff),
             "class", true);
        auto heading_deg = sweep.per_cell_heading;
        for (float &value : heading_deg.values)
            if (std::isfinite(value))
                value = static_cast<float>(std::round(value * degrees / step_deg) * step_deg);
        save("heading_per_cell_least_relief", heading_deg, "deg");
        if (per_heading) {
            for (std::size_t k = 0; k < headings.size(); ++k) {
                const auto footprint = clearance::make_footprint(box.envelope, margins, headings[k],
                                                                 raster.cell_m, support);
                char name[64];
                std::snprintf(name, sizeof name, "relief_heading_%07.3f",
                              static_cast<double>(k) * step_deg);
                save(name, clearance::relief_under_box(raster.grid, footprint), "m");
            }
        }

        QJsonArray rows;
        for (std::size_t k = 0; k < sweep.headings.size(); ++k) {
            auto row = counts_json(sweep.headings[k].counts);
            row["heading_deg"] = static_cast<double>(k) * step_deg;
            if (std::isfinite(sweep.headings[k].max_lift_m))
                row["max_lift_m"] = sweep.headings[k].max_lift_m;
            rows.append(row);
        }
        const auto &best = sweep.headings[sweep.best_fixed];
        const double best_heading_deg = static_cast<double>(sweep.best_fixed) * step_deg;
        QJsonObject summary{
            {"tool", "clearance_map"},
            {"schema_version", 1},
            {"dem", QString::fromStdString(dem_path.string())},
            {"dem_sha256", QString::fromStdString(terrain::file_sha256(dem_path))},
            {"rows", raster.grid.rows},
            {"cols", raster.grid.cols},
            {"cell_m", raster.cell_m},
            {"envelope",
             QJsonObject{{"file", QString::fromStdString(envelope_path.string())},
                         {"sha256", QString::fromStdString(terrain::file_sha256(envelope_path))},
                         {"id", QString::fromStdString(box.id)},
                         {"revision", box.revision},
                         {"status", QString::fromStdString(box.status)},
                         {"length_m", box.envelope.length_m},
                         {"width_m", box.envelope.width_m},
                         {"bottom_below_sensor_m", box.envelope.bottom_below_sensor_m},
                         {"forward_m", box.envelope.forward_m},
                         {"starboard_m", box.envelope.starboard_m}}},
            {"margins", QJsonObject{{"horizontal_m", margins.horizontal_m},
                                    {"vertical_m", margins.vertical_m}}},
            {"standoff", QJsonObject{{"nominal_m", standoff.nominal_m},
                                     {"max_range_m", standoff.max_range_m},
                                     {"reserve_m", reserve}}},
            {"support", QString::fromStdString(options["--support"])},
            {"heading_convention", "degrees counterclockwise from grid East"},
            {"heading_sweep", full_turn ? "full turn" : "half turn (centred box)"},
            {"class_codes", QJsonObject{{"outside", 0},
                                        {"nominal", 1},
                                        {"liftable", 2},
                                        {"unreachable_overhead", 3},
                                        {"unknown", 4}}},
            {"valid_cells", static_cast<qint64>(best.counts.valid())},
            {"headings", rows},
            {"best_fixed_heading_deg", best_heading_deg},
            {"per_cell_best_heading", counts_json(sweep.per_cell_counts)},
            {"rasters", written},
            {"limits", "Static level-box screen on the prior DEM. Not a swept-volume, "
                       "navigation-error or unmapped-obstacle certificate."}};
        if (box.envelope.centred()) {
            const double a = box.envelope.length_m / 2 + margins.horizontal_m;
            const double b = box.envelope.width_m / 2 + margins.horizontal_m;
            const auto slope = [&](double delta) {
                return clearance::critical_slope(box.envelope, margins, standoff.nominal_m, delta) *
                       degrees;
            };
            summary["critical_slope_deg"] =
                QJsonObject{{"heading_upslope", slope(0.0)},
                            {"heading_along_contour", slope(std::acos(0.0))},
                            {"worst_heading", slope(std::atan2(b, a))}};
        }
        QSaveFile file(QString::fromStdString((output / "summary.json").string()));
        require(file.open(QIODevice::WriteOnly) &&
                    file.write(QJsonDocument(summary).toJson(QJsonDocument::Indented)) > 0 &&
                    file.commit(),
                "Could not write summary.json");

        const auto percent = [&](std::size_t count) {
            return 100.0 * static_cast<double>(count) / static_cast<double>(best.counts.valid());
        };
        std::printf("Clearance screen complete: %d x %d, cell=%g m, %zu headings\n"
                    "Best fixed heading %g deg: %.1f%% nominal, %.1f%% liftable, "
                    "%.1f%% unreachable overhead, %.1f%% unknown (of valid cells)\n"
                    "Heading chosen per cell: %.1f%% nominal, %.1f%% unreachable overhead\n",
                    raster.grid.cols, raster.grid.rows, raster.cell_m, headings.size(),
                    best_heading_deg, percent(best.counts.nominal), percent(best.counts.liftable),
                    percent(best.counts.unreachable_overhead), percent(best.counts.unknown),
                    percent(sweep.per_cell_counts.nominal),
                    percent(sweep.per_cell_counts.unreachable_overhead));
        std::cout << "Outputs: " << output << "\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "Clearance map error: " << error.what() << '\n';
        return 1;
    }
}
