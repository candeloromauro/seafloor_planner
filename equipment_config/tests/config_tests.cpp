#include "offline/equipment_config.hpp"
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QProcess>
#include <QTemporaryDir>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>

namespace fs = std::filesystem;
using namespace offline::equipment;
namespace {
int checks = 0;
void check(bool condition, const std::string &message) {
    if (!condition)
        throw std::runtime_error(message);
    ++checks;
}
QJsonObject read(const fs::path &path) {
    QFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::ReadOnly))
        throw std::runtime_error("Cannot read test input");
    return QJsonDocument::fromJson(file.readAll()).object();
}
void write(const fs::path &path, const QByteArray &bytes) {
    QFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::WriteOnly) || file.write(bytes) != bytes.size())
        throw std::runtime_error("Cannot write fixture");
}
void edit(const fs::path &path, const std::function<void(QJsonObject &)> &change) {
    auto object = read(path);
    change(object);
    write(path, QJsonDocument(object).toJson());
}
void mode(QJsonObject &sensor, const std::function<void(QJsonObject &)> &change) {
    auto modes = sensor["modes"].toArray();
    auto first = modes[0].toObject();
    auto parameters = first["parameters"].toObject();
    change(parameters);
    first["parameters"] = parameters;
    modes[0] = first;
    sensor["modes"] = modes;
}
QJsonObject known(QJsonValue value) {
    return {{"value", value}, {"status", "provisional"}, {"source", "Synthetic test only"}};
}
struct Fixture {
    QTemporaryDir temporary;
    fs::path root;
    explicit Fixture(const fs::path &source) {
        if (!temporary.isValid())
            throw std::runtime_error("Cannot create fixture directory");
        root = fs::path(temporary.path().toStdString()) / "equipment";
        fs::copy(source, root, fs::copy_options::recursive);
    }
};
void rejects(const fs::path &source, const std::string &name,
             const std::function<void(const fs::path &)> &mutate, const std::string &expected) {
    Fixture f(source);
    mutate(f.root);
    try {
        (void)load_equipment(f.root, "vehicles/rov_lass.json");
    } catch (const std::exception &e) {
        check(std::string(e.what()).find(expected) != std::string::npos,
              name + ": unexpected error: " + e.what());
        std::cout << "PASS " << name << '\n';
        return;
    }
    throw std::runtime_error(name + ": invalid configuration was accepted");
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 2)
            throw std::runtime_error("Expected equipment root argument");
        const fs::path root = fs::canonical(argv[1]);
        const auto rov = load_equipment(root, "vehicles/rov_lass.json");
        const auto auv = load_equipment(root, "vehicles/lasauv.json");
        check(rov.lass.instruments.size() == 9, "ROV must resolve all nine instruments");
        check(auv.lass.instruments.size() == 9, "LASAUV must resolve all nine instruments");
        check(!rov.lass.instruments[3].enabled && !auv.lass.instruments[3].enabled,
              "WiSSL inventory is retained but disabled in both planning profiles");
        for (const auto *equipment : {&rov, &auv}) {
            check(equipment->lass.instruments[0].enabled &&
                      equipment->lass.instruments[1].enabled &&
                      equipment->lass.instruments[2].enabled,
                  "multibeam and both cameras remain available for task selection");
        }
        check(rov.vehicle.mounting.joint.has_value() && !auv.vehicle.mounting.joint,
              "articulated/fixed distinction");
        check(rov.vehicle.mounting.joint->max_rate_deg_s.value == 2.0 &&
                  rov.vehicle.mounting.joint->max_rate_deg_s.status == Status::provisional,
              "2 deg/s remains a study slew limit, not measured actuator capability");
        check(rov.vehicle.mounting.joint->angle_limits_deg.value == Range{-13.6, 90.0} &&
                  rov.vehicle.mounting.joint->angle_limits_deg.status == Status::provisional,
              "logged software interval informs the study, not certified mechanical stops");
        int rov_dofs = 0, auv_dofs = 0;
        for (const auto &a : rov.vehicle.axes)
            rov_dofs += a.controlled;
        for (const auto &a : auv.vehicle.axes)
            auv_dofs += a.controlled;
        check(rov_dofs == 4 && auv_dofs == 6, "controlled body DOFs");
        check(rov.vehicle.mounting.body_to_mount.translation_m.value == Vector3{0, 0, 0} &&
                  rov.vehicle.mounting.body_to_mount.translation_m.status == Status::provisional,
              "virtual zero lever arm is an explicit assumption, not calibration");
        check(auv.vehicle.minimum_turn_radius_m.value == 2.0 &&
                  auv.vehicle.minimum_turn_radius_m.status == Status::provisional,
              "LASAUV matched-study radius remains provisional");

        // The loader only checks auxiliary-file references. These fixture checks
        // protect our declared box assumptions; they do not test route collision.
        for (const auto *equipment : {&rov, &auv}) {
            const auto &vehicle = equipment->vehicle;
            check(vehicle.hull_geometry_file.value.has_value() &&
                      vehicle.hull_geometry_file.status == Status::provisional,
                  "an explicit nominal assembly envelope replaces the missing CAD reference");
            const auto box = read(root / "vehicles" / *vehicle.hull_geometry_file.value);
            check(box["reference_frame"].toString().toStdString() == vehicle.body_frame.id &&
                      box["shape"].toString() == "box" && box["includes_payload_sweep"].toBool(),
                  "whole-assembly envelope is expressed in the correct body frame");
            const auto size = box["size_xyz_m"].toObject()["value"].toArray();
            const auto center = box["center_m"].toObject()["value"].toArray();
            check(size.size() == 3 && center.size() == 3,
                  "box specifies three dimensions and an offset center");
            for (int i = 0; i < 3; ++i) {
                check(size[i].isDouble() && std::isfinite(size[i].toDouble()) &&
                          size[i].toDouble() > 0 && center[i].isDouble() &&
                          std::isfinite(center[i].toDouble()),
                      "box dimensions are positive and its center is finite");
            }
            check(box["clearance_margin_parameter"].toString() ==
                          "vehicle.minimum_hull_clearance_m" &&
                      vehicle.minimum_hull_clearance_m.value == 1.0 && !box.contains("padding_m"),
                  "1 m face margin has a single source, not duplicated box padding");
        }

        // Populating the example profiles must not remove the loader's unknown-value
        // behavior. Exercise that contract with a deliberately incomplete fixture.
        Fixture unknown_mount(root);
        edit(unknown_mount.root / "vehicles/rov_lass.json", [](auto &o) {
            auto mounting = o["mounting"].toObject();
            auto transform = mounting["body_to_mount"].toObject();
            transform["translation_m"] = QJsonObject{
                {"value", QJsonValue::Null}, {"status", "unknown"}, {"source", "Unmeasured"}};
            mounting["body_to_mount"] = transform;
            o["mounting"] = mounting;
        });
        check(!load_equipment(unknown_mount.root, "vehicles/rov_lass.json")
                   .vehicle.mounting.body_to_mount.translation_m.value,
              "unknown lever arm remains optional, never silently zero");
        const auto &sonar = std::get<Multibeam>(rov.lass.instruments[0].sensor.modes[0].parameters);
        check(sonar.frequency_khz.value == 400.0 &&
                  sonar.frequency_khz.status == Status::documented,
              "sonar mode and provenance");
        check(sonar.beam_count.value == 1024, "integer beam count");
        check(std::holds_alternative<Camera>(rov.lass.instruments[1].sensor.modes[0].parameters),
              "typed camera variant");
        check(std::holds_alternative<Lidar>(rov.lass.instruments[3].sensor.modes[0].parameters),
              "typed lidar variant");

        // These are regression checks for the supplied study configuration, not
        // additional generic loader rules or evidence of physical sensor performance.
        const auto &left = rov.lass.instruments[1];
        const auto &right = rov.lass.instruments[2];
        const auto &camera = std::get<Camera>(left.sensor.modes[0].parameters);
        const auto &light =
            std::get<Illumination>(rov.lass.instruments[8].sensor.modes[0].parameters);
        check(left.sensor.model == "Prosilica GX1920" && right.sensor.model == "Prosilica GX1920" &&
                  left.sensor.variant.status == Status::documented &&
                  right.sensor.variant.status == Status::documented,
              "both camera identities follow the available ROV notes");
        check(camera.image_size_px.value == std::array<int, 2>{1936, 1456} &&
                  camera.image_size_px.status == Status::nominal,
              "reference camera size is nominal, not installed calibration");
        const auto intrinsics = camera.intrinsics_fx_fy_cx_cy_px.value.value();
        const double pi = std::acos(-1.0);
        const double horizontal_fov = 2 * std::atan(1936 / (2 * intrinsics[0])) * 180 / pi;
        const double vertical_fov = 2 * std::atan(1456 / (2 * intrinsics[1])) * 180 / pi;
        check(std::abs(intrinsics[0] - 5.0 / 0.00454) < 1e-9 && intrinsics[0] == intrinsics[1] &&
                  std::abs(horizontal_fov - 82.6273217526755) < 1e-9 &&
                  std::abs(vertical_fov - 66.9313209730189) < 1e-9 &&
                  camera.intrinsics_fx_fy_cx_cy_px.status == Status::provisional,
              "FOV follows manufacturer pixel pitch and recorded 5 mm lens, with ideal port "
              "assumption");
        check(camera.frame_rate_hz.value == 0.44 &&
                  camera.frame_rate_hz.status == Status::documented,
              "recorded 0.44 Hz checklist cadence replaces the earlier 0.5 Hz assumption");
        const auto q = left.lass_to_sensor.rotation_wxyz.value.value();
        check(std::abs(q[0] - std::sqrt(0.5)) < 1e-12 && q[1] == 0 && q[2] == 0 &&
                  std::abs(q[3] - std::sqrt(0.5)) < 1e-12,
              "optical x maps to starboard and optical z remains downward");
        check(std::abs(right.lass_to_sensor.translation_m.value.value()[1] -
                       left.lass_to_sensor.translation_m.value.value()[1] - 0.2) < 1e-12,
              "virtual stereo baseline is 0.20 m");
        check(camera.exposure_s.value.value()[0] >= light.pulse_duration_s.value.value(),
              "shortest study exposure contains the centered flash");
        check(camera.frame_rate_hz.value.value() <= light.max_trigger_rate_hz.value.value() &&
                  camera.frame_rate_hz.value.value() * light.recharge_time_s.value.value() <= 1,
              "camera cadence respects study strobe cadence and recycle time");
        const auto &laser = std::get<Lidar>(rov.lass.instruments[3].sensor.modes[0].parameters);
        check(laser.scan_rate_hz.value == 50.0 && laser.scan_rate_hz.status == Status::documented,
              "WiSSL2 50 Hz checklist setting is documented, not achieved-rate validation");
        check(laser.sample_rate_hz.value == 4000 * laser.scan_rate_hz.value.value() &&
                  laser.sample_rate_hz.status == Status::provisional,
              "200 kHz emitted pulse rate is derived, not an accepted-return rate");
        check(!laser.vertical_sector_deg.value && !laser.beam_divergence_deg.value &&
                  !laser.initial_beam_diameter_m.value,
              "missing scan geometry and beam size are not filled from design precision");
        check(!sonar.bandwidth_khz.value && !camera.readout_time_s.value,
              "missing FM bandwidth and electronic readout remain unknown");
        const auto &ins = rov.lass.instruments[4].sensor;
        const auto &dvl = rov.lass.instruments[5].sensor;
        check(ins.model == "Phins C7" && ins.variant.status == Status::documented &&
                  std::get<InertialNavigation>(ins.modes[0].parameters).update_rate_hz.status ==
                      Status::provisional,
              "documented C7 identity does not establish its configured output rate");
        check(dvl.model == "Tasman 600 kHz" && dvl.variant.status == Status::documented &&
                  std::get<Dvl>(dvl.modes[0].parameters).update_rate_hz.status ==
                      Status::provisional,
              "documented Tasman identity does not establish its achieved ping rate");
        for (std::size_t i = 0; i < rov.lass.instruments.size(); ++i) {
            check(rov.lass.instruments[i].sensor_file == auv.lass.instruments[i].sensor_file &&
                      rov.lass.instruments[i].default_mode == auv.lass.instruments[i].default_mode,
                  "same equipment and default mode for matched vehicle comparison");
        }
        check(rov.sources.size() == 11, "complete profile dependency snapshot");
        const auto snapshot =
            QJsonDocument::fromJson(QByteArray::fromStdString(resolved_json(rov))).object();
        check(snapshot["source_files"].toArray().size() == 11 &&
                  !snapshot["operationally_validated"].toBool(),
              "snapshot scope");
        check(snapshot["diagnostics"].toArray().size() ==
                  static_cast<qsizetype>(rov.diagnostics.size()),
              "all warnings exported");
        check(format_summary(rov).find("NOT sensor, mission or operational validation") !=
                  std::string::npos,
              "summary claim boundary");
        check(resolved_json(rov) == resolved_json(load_equipment(root, "vehicles/rov_lass.json")),
              "deterministic snapshot");
        for (const auto &source : rov.sources)
            check(source.sha256.size() == 64, "source SHA256 captured");

        rejects(
            root, "unsupported version",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) { o["schema_version"] = "2.0"; });
            },
            "schema_version");
        rejects(
            root, "wrong profile kind",
            [](const fs::path &p) {
                edit(p / "payloads/lass_rov.json", [](auto &o) { o["kind"] = "sensor"; });
            },
            "expected lass");
        rejects(
            root, "missing required vehicle field",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) { o.remove("axes"); });
            },
            "required field");
        rejects(
            root, "unknown key",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) { o["minimum_turn_raduis_m"] = 2; });
            },
            "unknown field");
        rejects(
            root, "unknown status",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) { o["status"] = "probably"; });
            },
            "unsupported provenance");
        rejects(
            root, "null cannot be confirmed",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    o["hull_geometry_file"] = QJsonObject{
                        {"value", QJsonValue::Null}, {"status", "confirmed"}, {"source", "Test"}};
                });
            },
            "cannot be null");
        rejects(
            root, "unknown cannot hide value",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    o["minimum_turn_radius_m"] =
                        QJsonObject{{"value", 0}, {"status", "unknown"}, {"source", "Test"}};
                });
            },
            "requires a null");
        rejects(
            root, "source required",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto a = o["minimum_turn_radius_m"].toObject();
                    a.remove("source");
                    o["minimum_turn_radius_m"] = a;
                });
            },
            ".source");
        rejects(
            root, "zero moving radius",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json",
                     [](auto &o) { o["minimum_turn_radius_m"] = known(0); });
            },
            "must be positive");
        rejects(
            root, "duplicate axis",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto a = o["axes"].toArray();
                    a[1] = a[0];
                    o["axes"] = a;
                });
            },
            "repeated motion axis");
        rejects(
            root, "reversed axis limits",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto a = o["axes"].toArray();
                    auto first = a[0].toObject();
                    first["velocity_limits"] = known(QJsonArray{1, -1});
                    a[0] = first;
                    o["axes"] = a;
                });
            },
            "ordered bounds");
        rejects(
            root, "nonunit joint axis",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto m = o["mounting"].toObject();
                    auto j = m["joint"].toObject();
                    j["axis_in_mount"] = known(QJsonArray{0, 2, 0});
                    m["joint"] = j;
                    o["mounting"] = m;
                });
            },
            "unit norm");
        rejects(
            root, "fixed joint conflict",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto m = o["mounting"].toObject();
                    m["type"] = "fixed";
                    o["mounting"] = m;
                });
            },
            "fixed mounting");
        rejects(
            root, "nonunit quaternion",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto m = o["mounting"].toObject();
                    auto t = m["body_to_mount"].toObject();
                    t["rotation_wxyz"] = known(QJsonArray{0, 0, 0, 0});
                    m["body_to_mount"] = t;
                    o["mounting"] = m;
                });
            },
            "unit norm");
        rejects(
            root, "bad transform dimension",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [](auto &o) {
                    auto m = o["mounting"].toObject();
                    auto t = m["body_to_mount"].toObject();
                    t["translation_m"] = known(QJsonArray{0, 0});
                    m["body_to_mount"] = t;
                    o["mounting"] = m;
                });
            },
            "exactly 3");
        rejects(
            root, "missing referenced file",
            [](const fs::path &p) { fs::remove(p / "sensors/lidar.json"); },
            "referenced file does not exist");
        rejects(
            root, "absolute reference rejected",
            [](const fs::path &p) {
                edit(p / "vehicles/rov_lass.json", [&](auto &o) {
                    o["lass_file"] =
                        QString::fromStdString((p / "payloads/lass_rov.json").string());
                });
            },
            "must be relative");
        rejects(
            root, "path escape rejected",
            [](const fs::path &p) {
                fs::copy_file(p / "payloads/lass_rov.json", p.parent_path() / "outside.json");
                edit(p / "vehicles/rov_lass.json",
                     [](auto &o) { o["lass_file"] = "../../outside.json"; });
            },
            "escapes equipment root");
        rejects(
            root, "symlink escape rejected",
            [](const fs::path &p) {
                fs::copy_file(p / "payloads/lass_rov.json", p.parent_path() / "outside.json");
                fs::remove(p / "payloads/lass_rov.json");
                fs::create_symlink(p.parent_path() / "outside.json", p / "payloads/lass_rov.json");
            },
            "escapes equipment root");
        rejects(
            root, "malformed JSON",
            [](const fs::path &p) { write(p / "sensors/lidar.json", "{broken"); }, "JSON error");
        rejects(
            root, "nonobject JSON",
            [](const fs::path &p) { write(p / "sensors/lidar.json", "[]"); },
            "root must be an object");
        rejects(
            root, "oversized file",
            [](const fs::path &p) {
                write(p / "sensors/lidar.json", QByteArray(1024 * 1024 + 1, ' '));
            },
            "1 MiB");
        rejects(
            root, "unsupported sensor",
            [](const fs::path &p) {
                edit(p / "sensors/lidar.json", [](auto &o) { o["sensor_type"] = "generic"; });
            },
            "unsupported sensor_type");
        rejects(
            root, "type-specific required field",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json",
                     [](auto &o) { mode(o, [](auto &m) { m.remove("image_size_px"); }); });
            },
            "image_size_px");
        rejects(
            root, "wrong sensor fields",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json",
                     [](auto &o) { mode(o, [](auto &m) { m["ping_rate_hz"] = known(5); }); });
            },
            "unknown field");
        rejects(
            root, "negative frequency",
            [](const fs::path &p) {
                edit(p / "sensors/multibeam.json",
                     [](auto &o) { mode(o, [](auto &m) { m["frequency_khz"] = known(-400); }); });
            },
            "must be positive");
        rejects(
            root, "fractional beam count",
            [](const fs::path &p) {
                edit(p / "sensors/multibeam.json",
                     [](auto &o) { mode(o, [](auto &m) { m["beam_count"] = known(10.5); }); });
            },
            "expected an integer");
        rejects(
            root, "beam count mismatch",
            [](const fs::path &p) {
                edit(p / "sensors/multibeam.json", [](auto &o) {
                    mode(o, [](auto &m) { m["beam_angles_deg"] = known(QJsonArray{-10, 0, 10}); });
                });
            },
            "beam count does not match");
        rejects(
            root, "bad camera dimensions",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json", [](auto &o) {
                    mode(o, [](auto &m) { m["image_size_px"] = known(QJsonArray{0, 200}); });
                });
            },
            "width and height");
        rejects(
            root, "negative focal length",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json", [](auto &o) {
                    mode(o, [](auto &m) {
                        m["intrinsics_fx_fy_cx_cy_px"] = known(QJsonArray{-10, 10, 20, 20});
                    });
                });
            },
            "focal lengths");
        rejects(
            root, "negative uncertainty",
            [](const fs::path &p) {
                edit(p / "sensors/ins.json", [](auto &o) {
                    mode(o, [](auto &m) { m["position_sigma_m"] = known(QJsonArray{1, -1, 1}); });
                });
            },
            "nonnegative");
        rejects(
            root, "duplicate profile ID",
            [](const fs::path &p) {
                edit(p / "sensors/camera_right.json",
                     [](auto &o) { o["id"] = "lass_camera_left"; });
            },
            "profile ID also used");
        rejects(
            root, "duplicate installed ID",
            [](const fs::path &p) {
                edit(p / "payloads/lass_rov.json", [](auto &o) {
                    auto a = o["instruments"].toArray();
                    a[1] = a[0];
                    o["instruments"] = a;
                });
            },
            "repeated installed");
        rejects(
            root, "unknown default mode",
            [](const fs::path &p) {
                edit(p / "payloads/lass_rov.json", [](auto &o) {
                    auto a = o["instruments"].toArray();
                    auto first = a[0].toObject();
                    first["default_mode"] = "missing";
                    a[0] = first;
                    o["instruments"] = a;
                });
            },
            "mode does not exist");
        rejects(
            root, "stereo pair type mismatch",
            [](const fs::path &p) {
                edit(p / "payloads/lass_rov.json", [](auto &o) {
                    auto a = o["stereo_pairs"].toArray();
                    auto first = a[0].toObject();
                    first["left"] = "multibeam";
                    a[0] = first;
                    o["stereo_pairs"] = a;
                });
            },
            "distinct installed cameras");
        rejects(
            root, "illumination link mismatch",
            [](const fs::path &p) {
                edit(p / "payloads/lass_rov.json", [](auto &o) {
                    o["camera_lights"] =
                        QJsonArray{QJsonObject{{"camera", "camera_left"}, {"light", "lidar"}}};
                });
            },
            "camera and illumination");
        rejects(
            root, "invalid beamwidth",
            [](const fs::path &p) {
                edit(p / "sensors/multibeam.json", [](auto &o) {
                    mode(o, [](auto &m) { m["along_beamwidth_deg"] = known(181); });
                });
            },
            "beamwidth");
        rejects(
            root, "unknown shutter model",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json", [](auto &o) {
                    mode(o, [](auto &m) { m["shutter_type"] = known("instantaneous_magic"); });
                });
            },
            "global or rolling");
        rejects(
            root, "raw IMU cannot masquerade as navigation",
            [](const fs::path &p) {
                edit(p / "sensors/ins.json", [](auto &o) {
                    mode(o, [](auto &m) { m["output_kind"] = known("raw_imu"); });
                });
            },
            "not raw IMU");
        rejects(
            root, "missing calibration reference",
            [](const fs::path &p) {
                edit(p / "sensors/camera_left.json",
                     [](auto &o) { o["calibration_file"] = known("missing_calibration.json"); });
            },
            "referenced file does not exist");

        // Loading takes a copy. Later disk edits must not retroactively change
        // the old report or its hashes, and a fresh load must see the new values.
        Fixture changed(root);
        const auto before = load_equipment(changed.root, "vehicles/rov_lass.json");
        edit(changed.root / "sensors/multibeam.json",
             [](auto &o) { mode(o, [](auto &m) { m["frequency_khz"] = known(500); }); });
        const auto after = load_equipment(changed.root, "vehicles/rov_lass.json");
        check(std::get<Multibeam>(before.lass.instruments[0].sensor.modes[0].parameters)
                      .frequency_khz.value == 400.0,
              "loaded values are immutable copies");
        check(std::get<Multibeam>(after.lass.instruments[0].sensor.modes[0].parameters)
                      .frequency_khz.value == 500.0,
              "reloading observes changes");
        check(before.sources[2].sha256 != after.sources[2].sha256,
              "sensor change invalidates source fingerprint");

        // Changing cwd must not change relative dependency resolution.
        const auto cwd = fs::current_path();
        fs::current_path(fs::temp_directory_path());
        const auto portable = load_equipment(root, "vehicles/rov_lass.json");
        fs::current_path(cwd);
        check(portable.sources.size() == rov.sources.size(), "cwd-independent references");
        const auto executable = fs::absolute(argv[0]).parent_path() / "equipment_inspect";
        QProcess cli;
        cli.start(QString::fromStdString(executable.string()),
                  {"--root", QString::fromStdString(root.string()), "--vehicle",
                   "vehicles/rov_lass.json", "--require-confirmed"});
        check(cli.waitForFinished(30000) && cli.exitStatus() == QProcess::NormalExit &&
                  cli.exitCode() == 2,
              "strict CLI rejects unconfirmed profiles");
        Fixture exported(root);
        const fs::path report = exported.root.parent_path() / "resolved.json";
        cli.start(QString::fromStdString(executable.string()),
                  {"--root", QString::fromStdString(exported.root.string()), "--vehicle",
                   "vehicles/lasauv.json", "--resolved", QString::fromStdString(report.string())});
        check(cli.waitForFinished(30000) && cli.exitCode() == 0, "CLI exports LASAUV record");
        check(read(report)["vehicle_id"].toString() == "lasauv",
              "exported record identifies selected vehicle");
        const auto original_vehicle = read(exported.root / "vehicles/rov_lass.json");
        cli.start(QString::fromStdString(executable.string()),
                  {"--root", QString::fromStdString(exported.root.string()), "--vehicle",
                   "vehicles/rov_lass.json", "--resolved",
                   QString::fromStdString((exported.root / "vehicles/rov_lass.json").string())});
        check(cli.waitForFinished(30000) && cli.exitCode() == 1,
              "CLI forbids report overwriting equipment");
        check(read(exported.root / "vehicles/rov_lass.json") == original_vehicle,
              "equipment file preserved");
        std::cout << "All " << checks << " checks passed.\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
}
