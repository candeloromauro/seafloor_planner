// Exercise the public JSON interface, not just the C++ settings constructors.
#include "offline/profile_json.hpp"
#include <QCryptographicHash>
#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QProcess>
#include <QTemporaryDir>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}
QByteArray read(const QString &path) {
    QFile f(path);
    require(f.open(QIODevice::ReadOnly), "Could not read test input/output");
    return f.readAll();
}
QJsonObject json(const QString &path) {
    auto doc = QJsonDocument::fromJson(offline::profile_json(path.toStdString(), read(path)));
    require(doc.isObject(), "Invalid JSON from test fixture");
    return doc.object();
}
void save(const QString &path, QJsonObject object) {
    QFile f(path);
    const auto bytes = QJsonDocument(object).toJson();
    require(f.open(QIODevice::WriteOnly) && f.write(bytes) == bytes.size(), "Could not save test profile");
}
void run(const QString &exe, const QStringList &args, const QByteArray &expected_error = {}) {
    QProcess p;
    p.start(exe, args);
    require(p.waitForFinished(60000) && p.exitStatus() == QProcess::NormalExit, "CLI did not finish");
    auto errors = p.readAllStandardError();
    if ((expected_error.isEmpty() && p.exitCode() != 0) ||
        (!expected_error.isEmpty() && (p.exitCode() == 0 || !errors.contains(expected_error))))
        throw std::runtime_error("Unexpected CLI outcome: " + errors.toStdString());
}

void annotated_profiles(const QString &terrain, const QString &route, const QString &root,
                        const QString &dir) {
    const auto base = root + "/config/";
    for (const char *name :
         {"cases/Case1/preparation", "cases/Case2/preparation", "cases/Case3/preparation",
          "cases/Case1/global_route", "shared/physical_scales_example", "shared/terrain_analysis_reference",
          "shared/terrain_segmentation_reference", "shared/planning_cleanup", "shared/knolls_example",
          "shared/global_route_search"}) {
        require(!QFile::exists(base + name + ".json"), "Duplicate strict JSON planning profile");
        (void)json(base + name + ".jsonc");
    }
    // Comment-like text in strings (including an escaped quote) is data.
    const QByteArray sample = R"({"uri":"https://host/a/*b*/\"//","n":2/*note*/}// tail)";
    auto parsed = QJsonDocument::fromJson(offline::profile_json("example.jsonc", sample));
    require(parsed.object()["uri"].toString() == "https://host/a/*b*/\"//" && parsed.object()["n"] == 2,
            "Comments damaged string values");
    require(offline::profile_json("example.json", sample) == sample, "Strict JSON input was modified");
    require(QJsonDocument::fromJson(offline::profile_json("x.jsonc", "{\"n\":1/*x*/2}")).isNull(),
            "Removing a comment joined two invalid tokens");
    bool rejected = false;
    try {
        (void)offline::profile_json("x.jsonc", "{} /* unfinished");
    } catch (const std::runtime_error &) {
        rejected = true;
    }
    require(rejected, "Unterminated comment was accepted");

    const auto shared = base + "shared/";
    const auto case1 = base + "cases/Case1/";
    run(terrain,
        {"--config", shared + "terrain_segmentation_reference.jsonc", "--input",
         root + "/examples/Case1/ZTopoInt.grd", "--physical", shared + "physical_scales_example.jsonc",
         "--preparation", case1 + "preparation.jsonc", "--cleanup", shared + "planning_cleanup.jsonc",
         "--knolls", shared + "knolls_example.jsonc", "--strips", "--output", dir + "/annotated_terrain"});
    auto manifest = json(dir + "/annotated_terrain/manifest.json");
    require(manifest["cleanup"].toObject() == json(shared + "planning_cleanup.jsonc") &&
                manifest["knolls"].toObject() == json(shared + "knolls_example.jsonc"),
            "Annotated stage settings changed");
    run(route, {"--config", case1 + "global_route.jsonc", "--output", dir + "/annotated_route"});
    const auto result = json(dir + "/annotated_route/global_route.json");
    const auto search_path = shared + "global_route_search.jsonc";
    auto search = json(search_path);
    search.remove("schema_version");
    auto expected = json(case1 + "global_route.jsonc");
    expected.remove("routing_profile");
    for (const auto &key : search.keys())
        expected.insert(key, search[key]);
    require(result["configuration"].toObject() == expected, "Resolved route settings changed");
    require(result["routing_profile_sha256"].toString().toLatin1() ==
                QCryptographicHash::hash(read(search_path), QCryptographicHash::Sha256).toHex(),
            "Wrong routing profile hash");
}

void terrain_profiles(const QString &exe, const QString &root, const QString &dir) {
    const auto base = root + "/config/shared/";
    auto analysis = json(base + "terrain_segmentation_reference.jsonc");
    auto cleanup = json(base + "planning_cleanup.jsonc");
    auto knolls = json(base + "knolls_example.jsonc");
    QJsonObject segmentation = analysis["segmentation"].toObject();
    QJsonObject merging = analysis["merging"].toObject();
    // Legacy configuration files had none of these groups. The effective
    // settings recorded in their manifest must match the explicit reference.
    segmentation.remove("tuning");
    merging.remove("tuning");
    analysis["segmentation"] = segmentation;
    analysis["merging"] = merging;
    cleanup.remove("class_policy");
    cleanup.remove("tuning");
    for (const char *key : {"ranking", "expansion", "statistics"})
        knolls.remove(key);
    auto launch = [&](QString name, QByteArray error = {}) {
        save(dir + "/analysis.json", analysis);
        save(dir + "/cleanup.json", cleanup);
        save(dir + "/knolls.json", knolls);
        run(exe,
            {"--config", dir + "/analysis.json", "--cleanup", dir + "/cleanup.json", "--knolls",
             dir + "/knolls.json", "--input", root + "/examples/Case1/simplified.tif", "--strips",
             "--output", dir + "/" + name},
            error);
    };
    launch("legacy");
    auto old = json(dir + "/legacy/manifest.json");
    require(old["configuration"].toObject() == json(base + "terrain_segmentation_reference.jsonc") &&
                old["cleanup"].toObject() == json(base + "planning_cleanup.jsonc") &&
                old["knolls"].toObject() == json(base + "knolls_example.jsonc"),
            "Legacy terrain defaults drifted");

    cleanup["class_policy"] = QJsonObject{{"flat", QJsonObject{{"spacing_fraction", 0.4}}}};
    launch("custom");
    auto summary = read(dir + "/custom/piece_regions.csv").split('\n');
    bool saw_flat = false;
    for (auto line : summary) {
        auto columns = line.split(',');
        if (columns.size() > 4 && columns[1] == "1") {
            require(std::abs(columns[4].toDouble() - 1.2) < 1e-9, "Flat spacing did not change");
            saw_flat = true;
        }
    }
    require(saw_flat, "No flat piece in test fixture");
    require(read(dir + "/legacy/survey_strips.csv") != read(dir + "/custom/survey_strips.csv"),
            "Changing the class spacing did not change the strips");

    // Ranking weights only score candidates that pass the geometric gates.
    knolls["ranking"] = QJsonObject{{"height_weight", 0},
                                    {"prominence_weight", 0},
                                    {"relief_ratio_weight", 0},
                                    {"roundness_weight", 0},
                                    {"elongation_penalty", 0}};
    launch("unweighted_peaks");
    bool saw_peak = false;
    for (auto line : read(dir + "/unweighted_peaks/knoll_candidates.csv").split('\n')) {
        auto columns = line.split(',');
        if (columns.size() < 2 || columns.back() != "selected")
            continue;
        bool ok = false;
        const double score = columns.at(columns.size() - 2).toDouble(&ok);
        require(ok && score == 0, "Configured zero score did not reach knoll ranking");
        saw_peak = true;
    }
    require(saw_peak, "No selected knoll in reference map");
    knolls.remove("ranking");
    segmentation["tuning"] = QJsonObject{{"seed", 45}, {"iterations", 2}};
    analysis["segmentation"] = segmentation;
    launch("changed_slic");
    auto changed = json(dir + "/changed_slic/manifest.json");
    require(changed["slic_initialization_seed"].toInt() == 45 &&
                changed["slic_iterations_per_pass"].toInt() == 2,
            "Manifest did not report actual SLIC settings");
    require(read(dir + "/legacy/slic_labels.tif") != read(dir + "/changed_slic/slic_labels.tif"),
            "SLIC overrides did not reach segmentation");
    knolls["ranking"] = QJsonObject{{"height_weigth", 5}};
    launch("bad_knoll", "height_weigth");
    knolls["ranking"] = QJsonObject{{"height_weight", QJsonValue::Null}};
    launch("null_knoll", "height_weight");
    knolls.remove("ranking");
    segmentation["tuning"] = QJsonObject{{"iterations", 1.5}};
    analysis["segmentation"] = segmentation;
    launch("fractional_iterations", "iterations");
}

void routing_profiles(const QString &exe, const QString &root, const QString &dir) {
    // The resolved output is also a standalone mission, without a profile dependency.
    auto mission = json(dir + "/annotated_route/global_route.json")["configuration"].toObject();
    const auto defaults = mission.take("search_tuning");
    mission["target_polygon"] = root + "/examples/Case1/mission_aoi.geojson";
    mission.remove("turn_mode");
    mission.remove("pivot_vehicle_profile");
    auto launch = [&](QString name, QByteArray error = {}) {
        save(dir + "/mission.json", mission);
        run(exe, {"--config", dir + "/mission.json", "--output", dir + "/" + name}, error);
    };
    launch("legacy_route");
    auto route = json(dir + "/legacy_route/global_route.json");
    require(route["configuration"].toObject()["search_tuning"] == defaults,
            "Legacy route defaults drifted");
    require(route["turn_mode"] == "planner_selected", "Legacy turn mode changed");
    mission["turn_mode"] = "adjacent_pivot";
    launch("missing_vehicle", "requires pivot_vehicle_profile");
    auto local = dir + "/equipment";
    std::filesystem::copy((root + "/config/shared/equipment").toStdString(), local.toStdString(),
                          std::filesystem::copy_options::recursive);
    auto vehicle_file = local + "/vehicles/rov_lass.json";
    mission["pivot_vehicle_profile"] = vehicle_file;
    launch("valid_pivot");
    auto pivot = json(dir + "/valid_pivot/global_route.json");
    require(pivot["stationary_yaw_estimated_s"].toDouble() > 0 &&
                pivot["stationary_yaw_count"].toInt() > 0 &&
                !pivot["pivot_model"].toObject()["vehicle_sha256"].toString().isEmpty(),
            "Missing yaw timing/provenance");
    auto vehicle = json(vehicle_file), permission = vehicle["allow_turn_in_place"].toObject();
    permission["value"] = false;
    vehicle["allow_turn_in_place"] = permission;
    save(vehicle_file, vehicle);
    launch("no_hover", "does not explicitly allow turning in place");
    mission["turn_mode"] = "adjacent_wide";
    launch("valid_wide");
    mission["turn_mode"] = "typo";
    launch("bad_mode", "Expected turn_mode");
    mission.remove("turn_mode");
    mission["search_tuning"] = QJsonObject{{"exact_fallback_max_strips", 13}};
    launch("over_limit", "exact_fallback_max_strips");

    mission = json(root + "/config/cases/Case1/global_route.jsonc");
    mission["target_polygon"] = root + "/examples/Case1/mission_aoi.geojson";
    mission["routing_profile"] = "search.json";
    auto search = json(root + "/config/shared/global_route_search.jsonc");
    save(dir + "/search.json", search);
    mission["neighbor_strips"] = 2;
    launch("ambiguous", "both mission and routing profile: neighbor_strips");
    mission.remove("neighbor_strips");
    search["min_turn_radius_m"] = 1;
    save(dir + "/search.json", search);
    launch("misplaced_limit", "Unknown routing profile setting: min_turn_radius_m");
}
} // namespace

int main(int argc, char **argv) {
    try {
        require(argc == 4, "Expected terrain CLI, route CLI and project root");
        QTemporaryDir tmp;
        require(tmp.isValid(), "Could not create temporary test directory");
        annotated_profiles(argv[1], argv[2], argv[3], tmp.path());
        terrain_profiles(argv[1], argv[3], tmp.path());
        routing_profiles(argv[2], argv[3], tmp.path());
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
