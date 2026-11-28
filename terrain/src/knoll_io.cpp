#include "knoll_io.hpp"
#include "offline/tuning_json.hpp"
#include "json_config.hpp"

#include <QJsonArray>
#include <fstream>
#include <iomanip>

namespace offline::terrain {

KnollSettings read_knoll_settings(const std::filesystem::path &path, std::string &json) {
    using namespace config_detail;
    auto root = read_object(path);
    KnollSettings s;
    const auto statistics = resolve_tuning(root.take("statistics"), s.statistics);
    const auto expansion = resolve_tuning(root.take("expansion"), s.expansion);
    const auto ranking = resolve_tuning(root.take("ranking"), s.ranking);
    keys(root, {"schema_version", "min_radius_m", "max_radius_m", "size_relax", "seed_separation_m",
                "prominence_window_m", "prominence_floor_m", "prominence_min_m", "descent_max_m",
                "level_step_m", "clearance_m", "relief_ratio_min", "max_axis_ratio", "min_roundness",
                "allowed_classes"});
    if (number(root, "schema_version") != 1)
        throw std::invalid_argument("Expected knoll schema 1");
    s.min_radius_m = number(root, "min_radius_m");
    s.max_radius_m = number(root, "max_radius_m");
    s.size_relax = number(root, "size_relax");
    s.seed_separation_m = number(root, "seed_separation_m");
    s.prominence_window_m = number(root, "prominence_window_m");
    s.prominence_floor_m = number(root, "prominence_floor_m");
    if (!root["prominence_min_m"].isNull())
        s.prominence_min_m = number(root, "prominence_min_m");
    if (!root["descent_max_m"].isNull())
        s.descent_max_m = number(root, "descent_max_m");
    s.level_step_m = number(root, "level_step_m");
    s.clearance_m = number(root, "clearance_m");
    s.relief_ratio_min = number(root, "relief_ratio_min");
    s.max_axis_ratio = number(root, "max_axis_ratio");
    s.min_roundness = number(root, "min_roundness");
    if (!root["allowed_classes"].isArray())
        throw std::invalid_argument("Expected array of knoll classes");
    s.allowed_classes.clear();
    for (auto v : root["allowed_classes"].toArray())
        s.allowed_classes.push_back(v.toInt(-1));
    root["statistics"] = statistics;
    root["expansion"] = expansion;
    root["ranking"] = ranking;
    json = serialize(root);
    return s;
}

void write_knolls(const std::filesystem::path &dir, const Raster &raster, const KnollResult &result) {
    // Use a membership table, not a single ID raster: adjacent objects may
    // overlap after dilation. No candidate can overwrite another's footprint.
    std::ofstream csv(dir / "knoll_candidates.csv"), pixels(dir / "knoll_cells.csv");
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    pixels.exceptions(std::ios::badbit | std::ios::failbit);
    csv << std::setprecision(16);
    csv << "id,seed_row,seed_col,seed_east_m,seed_north_m,peak_m,prominence_m,base_m,height_m,"
           "core_radius_m,core_area_m2,core_center_row,core_center_col,major_m,minor_m,axis_deg_raster,"
           "axis_ratio,roundness,buffered_radius_m,owner,cls,levels,descent_stop,score,status\n";
    pixels << "id,layer,row,col\n";
    const auto &t = raster.transform;
    int id = 0;
    for (const auto &p : result.candidates) {
        ++id;
        const int r = p.seed / raster.grid.cols, c = p.seed % raster.grid.cols;
        csv << id << ',' << r << ',' << c << ',' << t[0] + (c + 0.5) * t[1] + (r + 0.5) * t[2] << ','
            << t[3] + (c + 0.5) * t[4] + (r + 0.5) * t[5] << ',' << p.peak_m << ',';
        if (p.prominence_m)
            csv << *p.prominence_m;
        const auto &b = p.core;
        if (b.cells.empty())
            csv << ",,,,,,,,,,,";
        else {
            csv << ',' << p.peak_m - b.height_m << ',' << b.height_m << ',' << b.radius_m << ','
                << b.cells.size() * raster.cell_m * raster.cell_m << ',' << b.row << ',' << b.col;
            if (b.cells.size() >= 3)
                csv << ',' << b.major_m << ',' << b.minor_m << ',' << b.angle_deg;
            else
                csv << ",,,";
            csv << ',';
            if (b.axis_ratio)
                csv << *b.axis_ratio;
            csv << ',' << b.roundness;
        }
        csv << ',';
        if (!p.buffered_cells.empty())
            csv << p.buffered_radius_m;
        csv << ',' << p.owner << ',' << p.cls << ',' << p.levels << ',' << p.descent_stop << ',';
        if (p.score)
            csv << *p.score;
        csv << ',' << p.reason << '\n';
        auto write_layer = [&](const char *layer, const std::vector<int> &cells) {
            for (int i : cells)
                pixels << id << ',' << layer << ',' << i / raster.grid.cols << ','
                       << i % raster.grid.cols << '\n';
        };
        write_layer("core", b.cells);
        write_layer("buffered", p.buffered_cells);
    }
    pixels.close();
    csv.close();
}
} // namespace offline::terrain
