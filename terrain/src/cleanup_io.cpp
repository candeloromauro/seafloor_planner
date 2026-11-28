#include "cleanup_io.hpp"
#include "offline/tuning_json.hpp"
#include "json_config.hpp"
#include <QJsonArray>
#include <fstream>
#include <iomanip>
#include <set>

namespace offline::terrain {
CleanupSettings read_cleanup(const std::filesystem::path &path, std::string &config_json) {
    using namespace config_detail;
    auto root = read_object(path);
    CleanupSettings s;
    const auto tuning = resolve_tuning(root.take("tuning"), s.tuning);
    const auto policies = root.take("class_policy");
    if (!policies.isUndefined() && !policies.isObject())
        throw std::invalid_argument("class_policy must be an object");
    auto overrides = policies.toObject();
    QJsonObject effective;
    size_t index = 0;
    for (const char *name : {"flat", "gentle", "steep", "ridge_valley"})
        effective[name] = resolve_tuning(overrides.take(name), s.class_policy.at(index++));
    if (!overrides.isEmpty()) throw std::invalid_argument("Unknown terrain class in class_policy");
    keys(root, {"schema_version", "smooth_radius_cells", "min_lines",      "swath_m",
                "altitude_m",     "min_altitude_m",      "max_tilt_deg",   "min_line_length_m",
                "margin_m",       "split_complex",       "split_classes",  "split_area_m2",
                "child_area_m2",  "side_fraction",       "split_quantile", "min_abs_bpi_m",
                "split_range_m",  "prune_arms",          "arm_width_m",    "arm_area_m2",
                "core_fraction",  "arm_passes"});
    if (number(root, "schema_version") != 1)
        throw std::invalid_argument("Expected cleanup schema 1");
    auto integer = [&](const char *key) {
        const auto n = number(root, key);
        if (n < 0 || n > 10000 || std::floor(n) != n)
            throw std::invalid_argument(std::string("Invalid integer: ") + key);
        return static_cast<int>(n);
    };
    auto boolean = [&](const char *key) {
        if (!root[key].isBool())
            throw std::invalid_argument(std::string("Invalid boolean: ") + key);
        return root[key].toBool();
    };
    auto optional = [&](const char *key) -> std::optional<double> {
        if (root[key].isNull())
            return {};
        return number(root, key);
    };
    s.smooth_radius_cells = integer("smooth_radius_cells");
    s.min_lines = integer("min_lines");
    s.swath_m = number(root, "swath_m");
    s.altitude_m = number(root, "altitude_m");
    s.min_altitude_m = number(root, "min_altitude_m");
    s.max_tilt_deg = number(root, "max_tilt_deg");
    s.min_line_length_m = number(root, "min_line_length_m");
    s.margin_m = number(root, "margin_m");
    s.split_complex = boolean("split_complex");
    s.split_area_m2 = number(root, "split_area_m2");
    s.child_area_m2 = number(root, "child_area_m2");
    s.side_fraction = number(root, "side_fraction");
    s.split_quantile = number(root, "split_quantile");
    s.min_abs_bpi_m = number(root, "min_abs_bpi_m");
    s.split_range_m = optional("split_range_m");
    s.prune_arms = boolean("prune_arms");
    s.arm_width_m = optional("arm_width_m");
    s.arm_area_m2 = optional("arm_area_m2");
    s.core_fraction = number(root, "core_fraction");
    s.arm_passes = integer("arm_passes");
    if (!root["split_classes"].isArray())
        throw std::invalid_argument("split_classes must be an array");
    s.split_classes.clear();
    std::set<int> seen;
    for (const auto &v : root["split_classes"].toArray()) {
        int cls = v.toInt(-1);
        if (cls < 1 || cls > 4 || !seen.insert(cls).second)
            throw std::invalid_argument("Invalid or repeated split class");
        s.split_classes.push_back(cls);
    }
    root["tuning"] = tuning;
    root["class_policy"] = effective;
    config_json = serialize(root);
    return s;
}

namespace {
void write_partition(const std::filesystem::path &dir, const Raster &raster, const char *name,
                     const Labels &labels, const std::vector<RegionSummary> &rows,
                     const std::map<int, int> *parents = nullptr) {
    const std::string prefix = name;
    write_labels(dir / (prefix + "_labels.tif"), labels, raster, prefix + " region IDs");
    Grid policy(labels.rows, labels.cols, 0);
    std::map<int, int> classes;
    std::ofstream csv(dir / (prefix + "_regions.csv"));
    csv.exceptions(std::ios::failbit | std::ios::badbit);
    csv << "id,cls,area_m2,psi_deg,d_m,h_m,beta_deg,mean_slope_deg,mean_vrm,mean_bpi,viewshed_flag,"
           "lawnmower_width_m,lawnmower_length_m,lawnmower_line_count,lawnmower_required_width_m,"
           "lawnmower_required_length_m,lawnmower_feasible,connected_components_8";
    if (parents)
        csv << ",parent_planning_id";
    csv << '\n';
    csv << std::setprecision(15);
    for (const auto &r : rows) {
        classes[r.id] = r.cls;
        csv << r.id << ',' << r.cls << ',' << r.area_m2 << ',' << r.heading_deg << ',' << r.spacing_m
            << ',' << r.altitude_m << ',' << r.tilt_deg << ',' << r.slope_deg << ',' << r.vrm << ','
            << r.bpi_m << ',' << (r.cls == 4) << ',' << r.width_m << ',' << r.length_m << ','
            << r.line_count << ',' << r.required_width_m << ',' << r.required_length_m << ','
            << r.feasible << ',' << r.components;
        if (parents)
            csv << ',' << parents->at(r.id);
        csv << '\n';
    }
    csv.close();
    for (std::size_t i = 0; i < labels.values.size(); ++i)
        if (labels.values[i])
            policy.values[i] = classes.at(labels.values[i]);
    write_raster(dir / (prefix + "_policy.tif"), policy, raster, prefix + " policy", "class", true);
}
} // namespace
void write_regions(const std::filesystem::path &dir, const Raster &raster, const PlanningRegions &out) {
    write_partition(dir, raster, "macro_clean", out.terrain, out.terrain_rows);
    write_partition(dir, raster, "planning", out.planning, out.planning_rows);
    write_partition(dir, raster, "piece", out.pieces, out.piece_rows, &out.piece_parent);
}
void write_strips(const std::filesystem::path &dir, const Raster &raster,
                  const std::vector<StripPattern> &patterns, int min_lines) {
    std::ofstream tracks(dir / "survey_strips.csv"), summary(dir / "strip_summary.csv");
    tracks.exceptions(std::ios::failbit | std::ios::badbit);
    summary.exceptions(std::ios::failbit | std::ios::badbit);
    tracks << std::setprecision(16);
    summary << std::setprecision(16);
    tracks
        << "piece,parent,lane,start_east_m,start_north_m,end_east_m,end_north_m,length_m,meets_length\n";
    summary << "piece,parent,heading_deg,spacing_m,min_length_m,segments,usable_lanes,min_lines,passes_"
               "strip_size,total_strip_m\n";
    for (const auto &p : patterns) {
        double total = 0;
        for (const auto &s : p.strips) {
            tracks << p.piece << ',' << p.parent << ',' << s.lane << ','
                   << raster.transform[0] + s.start.x << ',' << raster.transform[3] + s.start.y << ','
                   << raster.transform[0] + s.finish.x << ',' << raster.transform[3] + s.finish.y << ','
                   << s.length_m << ',' << (s.length_m + 1e-9 >= p.min_length_m) << '\n';
            total += s.length_m;
        }
        summary << p.piece << ',' << p.parent << ',' << p.heading_deg << ',' << p.spacing_m << ','
                << p.min_length_m << ',' << p.strips.size() << ',' << p.usable_lanes << ',' << min_lines
                << ',' << (p.usable_lanes >= min_lines) << ',' << total << '\n';
    }
    tracks.close();
    summary.close();
}
} // namespace offline::terrain
