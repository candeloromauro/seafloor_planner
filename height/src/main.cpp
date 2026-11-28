#include "offline/clearance_io.hpp"
#include "offline/route_height.hpp"
#include "offline/terrain_io.hpp"
#include "stations_io.hpp"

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
#include <vector>

namespace clearance = offline::clearance;
namespace height = offline::height;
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

const char *state_name(height::State state) {
    switch (state) {
    case height::State::no_pose:
        return "no_pose";
    case height::State::nominal:
        return "nominal";
    case height::State::lifted:
        return "lifted";
    case height::State::beyond_range:
        return "beyond_range";
    case height::State::unknown:
        return "unknown";
    }
    return "";
}

const char *binding_name(height::Binding binding) {
    switch (binding) {
    case height::Binding::none:
        return "none";
    case height::Binding::standoff:
        return "standoff";
    case height::Binding::clearance:
        return "clearance";
    case height::Binding::grade:
        return "grade";
    }
    return "";
}

// Route length by state for the stations of one kind ("" = all). Each station
// stands for half of the step before it and half of the step after it.
QJsonObject lengths_json(const std::string &kind, const std::vector<std::string> &kinds,
                         const std::vector<double> &weight_m, const height::Profile &profile,
                         double bottom_below_sensor_m) {
    double by_state[5] = {0, 0, 0, 0, 0}, total = 0, lift_sum = 0, largest_lift = 0;
    double breach = 0, deepest_breach = 0, reached = 0;
    qint64 stations = 0;
    for (std::size_t i = 0; i < weight_m.size(); ++i) {
        if (!kind.empty() && kinds[i] != kind)
            continue;
        ++stations;
        total += weight_m[i];
        by_state[static_cast<int>(profile.state[i])] += weight_m[i];
        const double nominal = profile.nominal_m[i];
        if (std::isnan(nominal))
            continue;
        const double lift = profile.height_m[i] - nominal;
        lift_sum += lift * weight_m[i];
        largest_lift = std::max(largest_lift, lift);
        // The route flown as planned, at its nominal height.
        if (profile.floor_m[i] > nominal) {
            breach += weight_m[i];
            deepest_breach = std::max(deepest_breach, profile.floor_m[i] - nominal);
        }
        if (profile.highest_m[i] >= nominal - bottom_below_sensor_m)
            reached += weight_m[i];
    }
    const auto share = [&](double part) { return total > 0 ? part / total : 0.0; };
    const auto state = [&](height::State code) { return by_state[static_cast<int>(code)]; };
    return QJsonObject{
        {"stations", stations},
        {"length_m", total},
        {"nominal_m", state(height::State::nominal)},
        {"lifted_m", state(height::State::lifted)},
        {"beyond_range_m", state(height::State::beyond_range)},
        {"unknown_m", state(height::State::unknown)},
        {"no_pose_m", state(height::State::no_pose)},
        {"nominal_share", share(state(height::State::nominal))},
        {"lifted_share", share(state(height::State::lifted))},
        {"beyond_range_share", share(state(height::State::beyond_range))},
        {"unknown_share", share(state(height::State::unknown))},
        {"no_pose_share", share(state(height::State::no_pose))},
        {"largest_lift_m", largest_lift},
        {"mean_lift_m", share(lift_sum)},
        // If the route were flown at its nominal height: length on which the box
        // breaks its margins, and on which the seabed inside the horizontal margin
        // is as high as the bottom of the box.
        {"at_nominal_height", QJsonObject{{"margin_breach_m", breach},
                                          {"margin_breach_share", share(breach)},
                                          {"deepest_breach_m", deepest_breach},
                                          {"seabed_reaches_box_bottom_m", reached},
                                          {"seabed_reaches_box_bottom_share", share(reached)}}}};
}

QJsonObject timing_json(const height::Timing &timing) {
    return QJsonObject{{"total_s", timing.time_s.back()},
                       {"moving_s", timing.moving_s},
                       {"stationary_s", timing.stationary_s}};
}

const char *usage =
    "Usage: route_height --dem DEM.tif --stations STATIONS.csv --envelope BOX.json\n"
    "       --margin-horizontal M --margin-vertical M --standoff M --max-range M\n"
    "       --max-grade G --speed MPS --acceleration MPS2 --max-vertical-speed MPS\n"
    "       --yaw-rate DEG_S --yaw-acceleration DEG_S2\n"
    "       --pitch-rate DEG_S --pitch-acceleration DEG_S2 --output NEW_DIR\n"
    "Height of the sensor reference along a prepared route, and the time it takes.\n"
    "At each station the height is the lowest one that gives the nominal standoff,\n"
    "keeps the margins of the level vehicle box, and never climbs or descends more\n"
    "steeply than the grade limit G (metres of height per metre along the route).\n"
    "DEM: north-up, square pixels, projected metre CRS, one band.\n"
    "STATIONS: comma-separated with a header: s_m, east_m, north_m, heading_rad\n"
    "(radians counterclockwise from grid East), optional pitch_rad and kind.\n"
    "BOX: planning_box_envelope file. Writes stations_height.csv and summary.json.\n"
    "Valid on the DEM surface between stations too, for linear motion from one\n"
    "station to the next. Not a statement about navigation error, vehicle dynamics\n"
    "or terrain the DEM does not contain.\n";

} // namespace

int main(int argc, char **argv) {
    try {
        const char *required[] = {"--dem",
                                  "--stations",
                                  "--envelope",
                                  "--margin-horizontal",
                                  "--margin-vertical",
                                  "--standoff",
                                  "--max-range",
                                  "--max-grade",
                                  "--speed",
                                  "--acceleration",
                                  "--max-vertical-speed",
                                  "--yaw-rate",
                                  "--yaw-acceleration",
                                  "--pitch-rate",
                                  "--pitch-acceleration",
                                  "--output"};
        std::map<std::string, std::string> options;
        for (int i = 1; i < argc; ++i) {
            const std::string option = argv[i];
            if (option == "--help") {
                std::cout << usage;
                return 0;
            }
            bool known = false;
            for (const char *name : required)
                known = known || option == name;
            require(known, "Unknown option: " + option);
            require(options.count(option) == 0, "Repeated option: " + option);
            require(++i < argc, "Missing value for " + option);
            options[option] = argv[i];
        }
        for (const char *name : required)
            require(options.count(name) != 0, std::string(name) + " is required; see --help");

        const fs::path dem_path = options["--dem"], stations_path = options["--stations"];
        const fs::path envelope_path = options["--envelope"], output = options["--output"];
        // Refuse reuse so an old or failed run cannot be mistaken for this one.
        // The summary is written last and is the completion marker.
        require(!fs::exists(output), "Output directory already exists: " + output.string());

        height::Settings settings;
        settings.margins = {number(options, "--margin-horizontal"),
                            number(options, "--margin-vertical")};
        settings.standoff = {number(options, "--standoff"), number(options, "--max-range")};
        settings.max_grade = number(options, "--max-grade");
        height::Motion motion;
        motion.speed_mps = number(options, "--speed");
        motion.acceleration_mps2 = number(options, "--acceleration");
        motion.max_vertical_mps = number(options, "--max-vertical-speed");
        motion.yaw_rate_rps = number(options, "--yaw-rate") / degrees;
        motion.yaw_acceleration_rps2 = number(options, "--yaw-acceleration") / degrees;
        motion.pitch_rate_rps = number(options, "--pitch-rate") / degrees;
        motion.pitch_acceleration_rps2 = number(options, "--pitch-acceleration") / degrees;

        const auto box = clearance::read_envelope(envelope_path);
        settings.envelope = box.envelope;
        height::validate(settings);
        height::validate(motion);
        const auto raster = terrain::read_dem(dem_path);
        const height::Frame frame{raster.transform[0], raster.transform[3], raster.cell_m};
        const auto table = height::read_stations(stations_path);
        const auto &stations = table.stations;
        height::validate(stations);
        const std::size_t count = stations.size();

        const auto profile = height::plan_height(raster.grid, frame, stations, settings);
        const auto timing = height::time_route(stations, profile.height_m, motion);
        // The same route at its nominal height, and with no height change at all.
        const auto nominal_timing = height::time_route(stations, profile.nominal_m, motion);
        const auto level_timing =
            height::time_route(stations, std::vector<double>(count, 0.0), motion);

        std::vector<double> weight(count, 0.0);
        for (std::size_t i = 0; i + 1 < count; ++i) {
            const double half = (stations[i + 1].s_m - stations[i].s_m) / 2;
            weight[i] += half;
            weight[i + 1] += half;
        }

        require(fs::create_directories(output), "Could not create a fresh output directory");
        const fs::path table_path = output / "stations_height.csv";
        {
            std::FILE *file = std::fopen(table_path.string().c_str(), "w");
            require(file != nullptr, "Could not write stations_height.csv");
            std::fputs("s_m,east_m,north_m,heading_rad,pitch_rad,kind,seabed_m,nominal_m,"
                       "highest_m,floor_m,height_m,lift_m,state,binding,allowance_m,speed_mps,"
                       "time_s\n",
                       file);
            for (std::size_t i = 0; i < count; ++i) {
                const auto &station = stations[i];
                std::fprintf(file,
                             "%.6f,%.6f,%.6f,%.12f,%.12f,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,"
                             "%s,%s,%.6f,%.9f,%.6f\n",
                             station.s_m, station.east_m, station.north_m, station.heading_rad,
                             station.pitch_rad, table.kinds.empty() ? "" : table.kinds[i].c_str(),
                             profile.seabed_m[i], profile.nominal_m[i], profile.highest_m[i],
                             profile.floor_m[i], profile.height_m[i],
                             profile.height_m[i] - profile.nominal_m[i],
                             state_name(profile.state[i]), binding_name(profile.binding[i]),
                             profile.allowance_m[i], timing.speed_mps[i], timing.time_s[i]);
            }
            require(std::fclose(file) == 0, "Could not finish stations_height.csv");
        }

        QJsonObject by_kind;
        if (!table.kinds.empty()) {
            std::map<std::string, bool> names;
            for (const auto &kind : table.kinds)
                names[kind] = true;
            for (const auto &[kind, present] : names)
                if (present && !kind.empty())
                    by_kind[QString::fromStdString(kind)] =
                        lengths_json(kind, table.kinds, weight, profile,
                                     settings.envelope.bottom_below_sensor_m);
        }
        double largest_allowance = 0;
        for (double value : profile.allowance_m)
            largest_allowance = std::max(largest_allowance, value);
        const double reserve = clearance::standoff_reserve(settings.envelope, settings.margins,
                                                           settings.standoff.nominal_m);
        const auto all =
            lengths_json("", table.kinds, weight, profile, settings.envelope.bottom_below_sensor_m);

        QJsonObject summary{
            {"tool", "route_height"},
            {"schema_version", 1},
            {"dem", QString::fromStdString(dem_path.string())},
            {"dem_sha256", QString::fromStdString(terrain::file_sha256(dem_path))},
            {"stations", QString::fromStdString(stations_path.string())},
            {"stations_sha256", QString::fromStdString(terrain::file_sha256(stations_path))},
            {"station_count", static_cast<qint64>(count)},
            {"pitch_column", table.has_pitch},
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
            {"margins", QJsonObject{{"horizontal_m", settings.margins.horizontal_m},
                                    {"vertical_m", settings.margins.vertical_m}}},
            {"standoff", QJsonObject{{"nominal_m", settings.standoff.nominal_m},
                                     {"max_range_m", settings.standoff.max_range_m},
                                     {"reserve_m", reserve}}},
            {"max_grade", settings.max_grade},
            {"motion",
             QJsonObject{{"speed_mps", motion.speed_mps},
                         {"acceleration_mps2", motion.acceleration_mps2},
                         {"max_vertical_mps", motion.max_vertical_mps},
                         {"yaw_rate_deg_s", motion.yaw_rate_rps * degrees},
                         {"yaw_acceleration_deg_s2", motion.yaw_acceleration_rps2 * degrees},
                         {"pitch_rate_deg_s", motion.pitch_rate_rps * degrees},
                         {"pitch_acceleration_deg_s2", motion.pitch_acceleration_rps2 * degrees}}},
            {"largest_motion_allowance_m", largest_allowance},
            {"route", all},
            {"by_kind", by_kind},
            {"time_planned_height", timing_json(timing)},
            {"time_nominal_height", timing_json(nominal_timing)},
            {"time_level", timing_json(level_timing)},
            {"heading_convention", "radians counterclockwise from grid East"},
            {"state_meaning",
             QJsonObject{{"nominal", "planned height is the nominal height"},
                         {"lifted", "above nominal by no more than max_range - nominal standoff"},
                         {"beyond_range", "above nominal by more than that"},
                         {"unknown", "the map does not support the whole inflated box"},
                         {"no_pose", "the seabed the sensor refers to is off the map"}}},
            {"table", "stations_height.csv"},
            {"limits", "Level box on the prior DEM surface, linear motion between stations. "
                       "The profile has corners: vertical acceleration is not limited. Not a "
                       "navigation-error, vehicle-dynamics or unmapped-obstacle certificate."}};
        QSaveFile file(QString::fromStdString((output / "summary.json").string()));
        require(file.open(QIODevice::WriteOnly) &&
                    file.write(QJsonDocument(summary).toJson(QJsonDocument::Indented)) > 0 &&
                    file.commit(),
                "Could not write summary.json");

        const auto percent = [&](const char *key) { return 100.0 * all[key].toDouble(); };
        std::printf("Route height complete: %zu stations, %.1f m, grade limit %g\n"
                    "Nominal %.1f%%, lifted within range %.1f%%, beyond range %.1f%%, "
                    "unknown %.1f%%, no pose %.1f%% (of route length)\n"
                    "Largest lift %.2f m. Time %.0f s (at nominal height %.0f s, level %.0f s)\n",
                    count, all["length_m"].toDouble(), settings.max_grade, percent("nominal_share"),
                    percent("lifted_share"), percent("beyond_range_share"),
                    percent("unknown_share"), percent("no_pose_share"),
                    all["largest_lift_m"].toDouble(), timing.time_s.back(),
                    nominal_timing.time_s.back(), level_timing.time_s.back());
        std::cout << "Outputs: " << output << "\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "Route height error: " << error.what() << '\n';
        return 1;
    }
}
