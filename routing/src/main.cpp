#include "domain.hpp"
#include "offline/profile_json.hpp"
#include "offline/tuning_json.hpp"
#include "pivot_profile.hpp"
#include <QCryptographicHash>
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <QStringList>
#include <filesystem>
#include <iostream>
#include <map>
#include <ogr_spatialref.h>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace offline::route;
namespace {
QByteArray read(const fs::path &path) {
    QFile f(QString::fromStdString(path.string()));
    if (!f.open(QIODevice::ReadOnly) || f.size() > 4 * 1024 * 1024)
        throw std::runtime_error("Cannot read input (4 MiB limit): " + path.string());
    return f.readAll();
}
QJsonObject object(const QByteArray &bytes) {
    QJsonParseError e;
    auto doc = QJsonDocument::fromJson(bytes, &e);
    if (!doc.isObject() || e.error != QJsonParseError::NoError)
        throw std::invalid_argument("Expected JSON object");
    return doc.object();
}
QString sha(const QByteArray &bytes) {
    return QCryptographicHash::hash(bytes, QCryptographicHash::Sha256).toHex();
}
struct Inputs {
    QJsonObject config;
    QString crs, polygon_hash, config_hash, routing_profile_hash;
    Pose gate;
    double heading, spacing, phase, buffer;
    Options opts;
    Geometry target;
    QString turn_mode = "planner_selected";
    QString pivot_vehicle;
};

TurnMode parse_mode(const QString &name) {
    if (name == "planner_selected")
        return TurnMode::planner_selected;
    if (name == "adjacent_wide")
        return TurnMode::adjacent_wide;
    if (name == "adjacent_pivot")
        return TurnMode::adjacent_pivot;
    throw std::invalid_argument("Expected turn_mode planner_selected, adjacent_pivot or adjacent_wide");
}

// A mission may keep the search settings inline or reference a shared profile.
// Only solver settings may come from that profile: it cannot change the AOI,
// survey geometry or vehicle limits, and neither file silently overrides the other.
void load_routing_profile(QJsonObject &mission, const fs::path &mission_path, QString &hash) {
    if (!mission.contains("routing_profile"))
        return;
    const auto reference = mission.take("routing_profile").toString();
    if (reference.isEmpty())
        throw std::invalid_argument("Expected a file path for routing_profile");
    const auto path = mission_path.parent_path() / reference.toStdString();
    const auto bytes = read(path);
    auto profile = object(offline::profile_json(path, bytes));
    if (profile.take("schema_version") != QJsonValue(1))
        throw std::invalid_argument("Expected routing profile schema 1: " + path.string());
    const QStringList search_keys{"scaffold_radius_factors", "check_step_m", "containment_guard_m",
                                  "detour_grid_spacing_m", "maximum_via_trials", "neighbor_strips",
                                  "local_search_passes", "search_tuning"};
    for (auto it = profile.constBegin(); it != profile.constEnd(); ++it) {
        if (!search_keys.contains(it.key()))
            throw std::invalid_argument("Unknown routing profile setting: " + it.key().toStdString());
        if (mission.contains(it.key()))
            throw std::invalid_argument("Setting appears in both mission and routing profile: " +
                                        it.key().toStdString());
        mission.insert(it.key(), it.value());
    }
    hash = sha(bytes);
}
Inputs load(const fs::path &path) {
    Inputs in;
    auto bytes = read(path);
    in.config_hash = sha(bytes);
    auto obj = object(offline::profile_json(path, bytes));
    load_routing_profile(obj, path, in.routing_profile_hash);
    in.config = obj;
    if (obj.contains("turn_mode")) {
        in.turn_mode = obj.take("turn_mode").toString();
        parse_mode(in.turn_mode);
    }
    if (obj.contains("pivot_vehicle_profile")) {
        in.pivot_vehicle = obj.take("pivot_vehicle_profile").toString();
        if (in.pivot_vehicle.isEmpty())
            throw std::invalid_argument("Expected pivot_vehicle_profile path");
    }
    auto number = [&](const char *key) {
        auto v = obj.take(key);
        if (!v.isDouble() || !std::isfinite(v.toDouble()))
            throw std::invalid_argument(std::string("Expected number: ") + key);
        return v.toDouble();
    };
    auto integer = [&](const char *key, int low, int high) {
        double n = number(key);
        if (n < low || n > high || std::floor(n) != n)
            throw std::invalid_argument(std::string("Invalid integer: ") + key);
        return int(n);
    };
    if (number("schema_version") != 1)
        throw std::invalid_argument("Expected mission schema 1");
    auto file = obj.take("target_polygon").toString();
    auto source_crs = obj.take("polygon_crs").toString();
    in.crs = obj.take("metric_crs").toString();
    OGRSpatialReference crs;
    if (file.isEmpty() || in.crs.isEmpty() || crs.SetFromUserInput(in.crs.toUtf8()) != OGRERR_NONE ||
        !crs.IsProjected() || std::abs(crs.GetLinearUnits() - 1) > 1e-9)
        throw std::invalid_argument("Polygon and projected metre CRS required");
    // Metric distances are evaluated only after the declared source CRS is
    // transformed with conventional GIS axis order (longitude, latitude).
    auto source = read(path.parent_path() / file.toStdString());
    in.polygon_hash = sha(source);
    auto collection = object(source);
    if (collection["type"] != "FeatureCollection" || collection["features"].toArray().size() != 1)
        throw std::invalid_argument("Provide exactly one AOI polygon feature");
    auto geo = collection["features"].toArray().first().toObject()["geometry"].toObject();
    in.target.reset(
        OGRGeometryFactory::createFromGeoJson(QJsonDocument(geo).toJson(QJsonDocument::Compact)));
    OGRSpatialReference source_srs;
    if (!in.target || source_crs.isEmpty() ||
        source_srs.SetFromUserInput(source_crs.toUtf8()) != OGRERR_NONE)
        throw std::invalid_argument("Invalid source geometry or polygon CRS");
    crs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    source_srs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    std::unique_ptr<OGRCoordinateTransformation, decltype(&OCTDestroyCoordinateTransformation)> tx(
        OGRCreateCoordinateTransformation(&source_srs, &crs), OCTDestroyCoordinateTransformation);
    if (!tx || in.target->transform(tx.get()) != OGRERR_NONE)
        throw std::runtime_error("AOI reprojection failed");
    double x = number("gate_east_m"), y = number("gate_north_m"),
           h = number("gate_heading_clockwise_from_north_deg");
    const auto grid_heading = direction_degrees(h);
    in.gate = {{x, y}, {grid_heading.y, grid_heading.x}}; // Gate azimuth is clockwise from north.
    in.heading = number("survey_heading_ccw_from_east_deg");
    in.spacing = number("survey_spacing_m");
    in.phase = number("phase_fraction");
    in.buffer = number("maneuver_buffer_m");
    auto &o = in.opts;
    in.config["search_tuning"] = offline::resolve_tuning(obj.take("search_tuning"), o.tuning);
    o.radius_m = number("min_turn_radius_m");
    o.check_step_m = number("check_step_m");
    o.guard_m = number("containment_guard_m");
    o.grid_m = number("detour_grid_spacing_m");
    o.via_trials = integer("maximum_via_trials", 0, 100);
    o.neighbors = integer("neighbor_strips", 1, 250);
    o.passes = integer("local_search_passes", 0, 100);
    auto factors = obj.take("scaffold_radius_factors").toArray();
    o.scaffold_factors.clear();
    if (factors.isEmpty() || factors.size() > 16)
        throw std::invalid_argument("Invalid connector search limits");
    for (auto v : factors) {
        double m = v.toDouble(-1);
        if (!(m >= 1 && std::isfinite(m * o.radius_m)))
            throw std::invalid_argument("Invalid scaffold radius factor");
        o.scaffold_factors.push_back(m);
    }
    if (!obj.isEmpty())
        throw std::invalid_argument("Unknown mission setting: " + obj.keys().first().toStdString());
    return in;
}
QJsonArray xy(XY p) { return {p.x, p.y}; }
void run(const fs::path &config, const fs::path &output, const QString &override_mode) {
    if (fs::exists(output))
        throw std::runtime_error("Output directory already exists");
    auto in = load(config);
    if (!override_mode.isEmpty()) {
        in.turn_mode = override_mode;
        in.config["turn_mode"] = override_mode;
    }
    const auto mode = parse_mode(in.turn_mode);
    std::optional<PivotProfile> pivot;
    if (mode == TurnMode::adjacent_pivot) {
        if (in.pivot_vehicle.isEmpty())
            throw std::invalid_argument("Pivot mode requires pivot_vehicle_profile");
        pivot = load_pivot_profile(config.parent_path() / in.pivot_vehicle.toStdString());
    }
    Domain domain(std::move(in.target), in.buffer, in.opts);
    OGRPoint gate(in.gate.point.x, in.gate.point.y);
    if (!domain.guarded->Contains(&gate))
        throw std::runtime_error("Gate outside guarded maneuvering area");
    auto strips = domain.strips(in.heading, in.spacing, in.phase);
    SequenceMethod method = SequenceMethod::heuristic;
    const auto inside = [&](const Curve &c) { return domain.inside(c); };
    const auto vias = pivot ? std::vector<XY>{} : domain.vias();
    const auto legs = mode == TurnMode::planner_selected
                          ? closed_route(strips, in.gate, in.opts, inside, vias, &method)
                          : adjacent_route(strips, direction_degrees(in.heading), in.gate, mode, in.opts,
                                           inside, vias);
    auto ck = check_route(legs, domain, in.gate, pivot.has_value());
    QJsonObject lengths;
    QJsonArray pieces;
    double total = 0;
    int pivot_count = 0;
    double yaw_degrees = 0;
    std::optional<double> yaw_seconds = 0.0;
    for (const auto &leg : legs) {
        const auto &c = leg.curve;
        QString kind = QString::fromStdString(leg.kind);
        total += c.length;
        lengths[kind] = lengths.value(kind).toDouble() + c.length;
        QJsonObject part{{"type", c.sweep ? "mirrored_fermat" : "straight"},
                         {"start", xy(c.start)},
                         {"end", xy(c.end)},
                         {"length_m", c.length},
                         {"max_abs_curvature_inv_m", c.max_curvature}};
        if (c.stationary_yaw) {
            ++pivot_count;
            double degrees = std::abs(c.sweep) * 180 / pi;
            yaw_degrees += degrees;
            auto seconds = pivot->seconds(degrees);
            if (seconds && yaw_seconds)
                *yaw_seconds += *seconds;
            else
                yaw_seconds.reset();
            part["type"] = "stationary_yaw";
            part["max_abs_curvature_inv_m"] = QJsonValue::Null;
            part["heading_rad"] = c.heading;
            part["turn_rad"] = c.sweep;
            part["estimated_duration_s"] = seconds ? QJsonValue(*seconds) : QJsonValue(QJsonValue::Null);
        } else if (c.sweep) {
            part["heading_rad"] = c.heading;
            part["turn_rad"] = c.sweep;
            part["scale_m"] = c.scale;
            part["u_max"] = c.u_max;
        }
        QJsonObject item{
            {"kind", kind}, {"region", 0}, {"block", kind == "return" ? -1 : 0}, {"curve", part}};
        if (leg.survey_lane >= 0)
            item["survey_lane"] = leg.survey_lane + 1;
        pieces.append(item);
    }
    QJsonObject checks{
        {"max_join_gap_m", ck.gap},
        {"gate_position_error_m", ck.gate_error},
        {"gate_heading_error_deg", ck.gate_deg},
        {"max_join_heading_error_deg", ck.join_deg},
        {"outside_AOI_length_m", ck.outside_target},
        {"survey_length_outside_owner_m", ck.survey_outside},
        {"outside_permitted_transit_length_m", ck.outside_transit},
        {"maximum_survey_endpoint_distance_from_original_owner_boundary_m", ck.endpoint_error},
        {"minimum_horizontal_radius_m",
         ck.max_curvature > 0 ? QJsonValue(1 / ck.max_curvature) : QJsonValue(QJsonValue::Null)}};
    QJsonObject result{{"schema_version", pivot ? 2 : 1},
                       {"design", "global"},
                       {"turn_mode", in.turn_mode},
                       {"sequence_method", mode != TurnMode::planner_selected ? "consecutive_lanes"
                                           : method == SequenceMethod::exact_fallback
                                               ? "exact_small_graph_fallback"
                                               : "heuristic"},
                       {"status", "validated_planar_reference_only"},
                       {"configuration", in.config},
                       {"configuration_sha256", in.config_hash},
                       {"target_polygon_sha256", in.polygon_hash},
                       {"metric_crs", in.crs},
                       {"survey_strip_count", int(strips.size())},
                       {"complete_planar_length_m", total},
                       {"length_by_kind_m", lengths},
                       {"planar_checks", checks},
                       {"pieces", pieces},
                       {"complete_duration_h", QJsonValue::Null},
                       {"exterior_standoff_and_clearance", "unknown"},
                       {"full_T1_acceptance", "unknown"}};
    result["stationary_yaw_count"] = pivot_count;
    result["stationary_yaw_abs_deg"] = yaw_degrees;
    result["stationary_yaw_estimated_s"] =
        yaw_seconds ? QJsonValue(*yaw_seconds) : QJsonValue(QJsonValue::Null);
    if (pivot) {
        result["pivot_model"] = QJsonObject{
            {"vehicle_id", QString::fromStdString(pivot->id)},
            {"vehicle_sha256", QString::fromStdString(pivot->sha256)},
            {"turn_in_place_status", QString::fromStdString(pivot->permission_status)},
            {"rate_status", QString::fromStdString(pivot->rate_status)},
            {"acceleration_status", QString::fromStdString(pivot->acceleration_status)},
            {"rate_limit_deg_s",
             pivot->rate_deg_s ? QJsonValue(*pivot->rate_deg_s) : QJsonValue(QJsonValue::Null)},
            {"acceleration_limit_deg_s2", pivot->acceleration_deg_s2
                                              ? QJsonValue(*pivot->acceleration_deg_s2)
                                              : QJsonValue(QJsonValue::Null)},
            {"assumption",
             "rest-to-rest yaw; excludes translational braking, acceleration, drift and settling"}};
    }
    if (!in.routing_profile_hash.isEmpty())
        result["routing_profile_sha256"] = in.routing_profile_hash;
    if (!fs::create_directories(output))
        throw std::runtime_error("Cannot create fresh output directory");
    QSaveFile f(QString::fromStdString((output / "global_route.json").string()));
    auto data = QJsonDocument(result).toJson();
    if (!f.open(QIODevice::WriteOnly) || f.write(data) != data.size() || !f.commit())
        throw std::runtime_error("Could not finish route file");
    std::cout << strips.size() << " survey strips; " << legs.size() << " analytic pieces; " << total
              << " m planar. Output: " << output << "\n";
}
} // namespace
int main(int argc, char **argv) {
    try {
        fs::path config, output;
        QString mode;
        for (int i = 1; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "--help") {
                std::cout
                    << "global_route --config MISSION.jsonc --output NEW_DIR "
                       "[--turn-mode planner_selected|adjacent_pivot|adjacent_wide]\nClosed horizontal "
                       "centre-line only. No depth, vehicle clearance or sonar quality.\n";
                return 0;
            }
            if (arg == "--turn-mode") {
                if (!mode.isEmpty() || ++i == argc)
                    throw std::invalid_argument("Expected one --turn-mode value");
                mode = argv[i];
                parse_mode(mode);
                continue;
            }
            auto *dest = arg == "--config" ? &config : arg == "--output" ? &output : nullptr;
            if (!dest || !dest->empty() || ++i == argc)
                throw std::invalid_argument("Expected --config MISSION.jsonc --output NEW_DIR");
            *dest = argv[i];
        }
        if (config.empty() || output.empty())
            throw std::invalid_argument("Both --config and --output are required");
        run(config, output, mode);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Global route: " << e.what() << "\n";
        return 1;
    }
}
