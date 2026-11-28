#include "config_reader.hpp"
#include <QCryptographicHash>
#include <QFile>

namespace offline::equipment {

const char *status_name(Status s) {
    switch (s) {
    case Status::confirmed:
        return "confirmed";
    case Status::documented:
        return "documented";
    case Status::nominal:
        return "nominal";
    case Status::provisional:
        return "provisional";
    case Status::unknown:
        return "unknown";
    case Status::not_applicable:
        return "not_applicable";
    }
    throw std::logic_error("Invalid evidence status");
}

namespace detail {

std::filesystem::path Context::reference(const std::filesystem::path &parent,
                                         const std::string &ref, const std::string &field) const {
    const std::filesystem::path relative(ref);
    if (relative.is_absolute())
        fail(field, "references must be relative to their declaring file");
    std::error_code error;
    const auto resolved = std::filesystem::canonical(parent.parent_path() / relative, error);
    if (error || !std::filesystem::is_regular_file(resolved))
        fail(field, "referenced file does not exist: " + ref);
    const auto inside = resolved.lexically_relative(root);
    if (inside.empty() || *inside.begin() == "..")
        fail(field, "reference escapes equipment root: " + ref);
    return resolved;
}

Object Context::document(const std::filesystem::path &file) {
    const auto key = file.lexically_relative(root).generic_string();
    const auto cached = documents.find(key);
    if (cached != documents.end())
        return Object(cached->second, key);
    QFile input(QString::fromStdString(file.string()));
    if (!input.open(QIODevice::ReadOnly))
        fail(key, input.errorString().toStdString());
    constexpr qint64 max_profile_bytes = 1024 * 1024;
    if (input.size() > max_profile_bytes)
        fail(key, "profile exceeds the 1 MiB size limit");
    const auto bytes = input.read(max_profile_bytes + 1);
    if (input.error() != QFileDevice::NoError || bytes.size() > max_profile_bytes)
        fail(key, "could not read a complete bounded profile");
    QJsonParseError error;
    const auto json = QJsonDocument::fromJson(bytes, &error);
    if (error.error != QJsonParseError::NoError)
        fail(key, "JSON error at byte " + std::to_string(error.offset) + ": " +
                      error.errorString().toStdString());
    if (!json.isObject())
        fail(key, "profile root must be an object");
    documents.emplace(key, json.object());
    sources.push_back(
        {key, QCryptographicHash::hash(bytes, QCryptographicHash::Sha256).toHex().toStdString(),
         bytes.toStdString()});
    return Object(json.object(), key);
}

Metadata Context::metadata(Object &o, const char *expected_kind) {
    if (text(o, "schema_version") != "1.0")
        fail(o.path + ".schema_version", "only equipment schema 1.0 is supported");
    Metadata m;
    m.kind = text(o, "kind");
    if (m.kind != expected_kind)
        fail(o.path + ".kind", std::string("expected ") + expected_kind);
    m.id = text(o, "id");
    identifier(m.id, o.path + ".id");
    const auto existing = profile_ids.find(m.id);
    if (existing != profile_ids.end() && existing->second != o.path)
        fail(o.path + ".id", "profile ID also used by " + existing->second);
    profile_ids[m.id] = o.path;
    m.name = text(o, "name");
    m.revision = decode<int>(o.take("revision"), o.path + ".revision");
    if (m.revision < 1)
        fail(o.path + ".revision", "must be at least 1");
    m.status = status(text(o, "status"), o.path + ".status");
    if (m.status == Status::not_applicable)
        fail(o.path + ".status", "a profile cannot be not_applicable");
    m.notes = text(o, "notes");
    for (const auto &v : array(o.take("sources"), o.path + ".sources"))
        m.sources.push_back(decode<std::string>(v, o.path + ".sources[]"));
    if (m.sources.empty())
        fail(o.path + ".sources", "at least one source or assumption description is required");
    note(o.path, m.status);
    return m;
}

static Vehicle load_vehicle(Context &c, const std::filesystem::path &file) {
    auto o = c.document(file);
    Vehicle v;
    v.metadata = c.metadata(o, "vehicle");
    v.body_frame = frame(o.object("body_frame"));
    v.hull_geometry_file = c.file_reference(o, "hull_geometry_file", file);
    v.energy_model_file = c.file_reference(o, "energy_model_file", file);
    const std::set<std::string> expected_axes{"surge", "sway", "heave", "roll", "pitch", "yaw"};
    std::set<std::string> seen;
    const auto axes = array(o.take("axes"), o.path + ".axes");
    for (qsizetype i = 0; i < axes.size(); ++i) {
        Object a(axes[i], o.path + ".axes[" + std::to_string(i) + "]");
        AxisLimits limits;
        limits.axis = text(a, "axis");
        if (!expected_axes.count(limits.axis) || !seen.insert(limits.axis).second)
            fail(a.path + ".axis", "unknown or repeated motion axis");
        limits.controlled = decode<bool>(a.take("controlled"), a.path + ".controlled");
        limits.position_limits = c.interval(a, "position_limits", false, true);
        limits.velocity_limits = c.interval(a, "velocity_limits");
        limits.acceleration_limits = c.interval(a, "acceleration_limits");
        limits.tracking_tolerance = c.scalar(a, "tracking_tolerance");
        a.finish();
        v.axes.push_back(std::move(limits));
    }
    if (seen != expected_axes)
        fail(o.path + ".axes", "all six axes must be described, including uncontrolled axes");
    v.allow_sideways = c.parameter<bool>(o, "allow_sideways");
    v.allow_reverse = c.parameter<bool>(o, "allow_reverse");
    v.allow_turn_in_place = c.parameter<bool>(o, "allow_turn_in_place");
    const auto controlled = [&](const char *axis) {
        for (const auto &a : v.axes)
            if (a.axis == axis)
                return a.controlled;
        return false;
    };
    if (v.allow_sideways.value.value_or(false) && !controlled("sway"))
        fail(o.path, "sideways motion requires controlled sway");
    if (v.allow_turn_in_place.value.value_or(false) && !controlled("yaw"))
        fail(o.path, "turning in place requires controlled yaw");
    v.minimum_turn_radius_m = c.scalar(o, "minimum_turn_radius_m", true);
    v.minimum_hull_clearance_m = c.scalar(o, "minimum_hull_clearance_m", true);
    v.lass_file = text(o, "lass_file");

    auto mount = o.object("mounting");
    v.mounting.type = text(mount, "type");
    v.mounting.body_to_mount = transform(c, mount.object("body_to_mount"));
    v.mounting.mount_to_lass_zero = transform(c, mount.object("mount_to_lass_zero"));
    const auto joint_value = mount.take("joint");
    if (v.mounting.type == "fixed") {
        if (!joint_value.isNull())
            fail(mount.path + ".joint", "fixed mounting must have null joint");
    } else if (v.mounting.type == "revolute") {
        Object joint(joint_value, mount.path + ".joint");
        Joint j;
        j.axis_in_mount = c.parameter<Vector3>(joint, "axis_in_mount");
        unit_vector(j.axis_in_mount, joint.path + ".axis_in_mount");
        j.angle_limits_deg = c.interval(joint, "angle_limits_deg");
        j.max_rate_deg_s = c.scalar(joint, "max_rate_deg_s", true);
        j.max_acceleration_deg_s2 = c.scalar(joint, "max_acceleration_deg_s2", true);
        joint.finish();
        v.mounting.joint = j;
    } else
        fail(mount.path + ".type", "expected fixed or revolute");
    mount.finish();
    o.finish();
    return v;
}

static Payload load_payload(Context &c, const std::filesystem::path &file) {
    auto o = c.document(file);
    Payload p;
    p.metadata = c.metadata(o, "lass");
    p.reference_frame = frame(o.object("reference_frame"));
    p.envelope_geometry_file = c.file_reference(o, "envelope_geometry_file", file);
    std::map<std::string, std::string> types;
    const auto instruments = array(o.take("instruments"), o.path + ".instruments");
    if (instruments.isEmpty() || instruments.size() > 64)
        fail(o.path + ".instruments", "expected 1 to 64 installed instruments");
    for (qsizetype i = 0; i < instruments.size(); ++i) {
        Object item(instruments[i], o.path + ".instruments[" + std::to_string(i) + "]");
        Instrument instrument;
        instrument.id = text(item, "id");
        identifier(instrument.id, item.path + ".id");
        if (types.count(instrument.id))
            fail(item.path + ".id", "repeated installed instrument ID");
        instrument.enabled = decode<bool>(item.take("enabled"), item.path + ".enabled");
        instrument.sensor_file = text(item, "sensor_file");
        instrument.default_mode = text(item, "default_mode");
        instrument.lass_to_sensor = transform(c, item.object("lass_to_sensor"));
        instrument.sensor =
            load_sensor(c, c.reference(file, instrument.sensor_file, item.path + ".sensor_file"));
        bool mode_exists = false;
        for (const auto &mode : instrument.sensor.modes)
            mode_exists |= mode.id == instrument.default_mode;
        if (!mode_exists)
            fail(item.path + ".default_mode", "mode does not exist in referenced sensor profile");
        types.emplace(instrument.id, instrument.sensor.sensor_type);
        item.finish();
        p.instruments.push_back(std::move(instrument));
    }
    // Relationships point to installed instances, not to model names. Two copies
    // of one camera model are still two instruments with distinct placements.
    std::set<std::string> pairs;
    for (const auto &value : array(o.take("stereo_pairs"), o.path + ".stereo_pairs")) {
        Object pair(value, o.path + ".stereo_pairs[]");
        StereoPair s{text(pair, "id"), text(pair, "left"), text(pair, "right"),
                     c.file_reference(pair, "calibration_file", file)};
        if (!pairs.insert(s.id).second || s.left == s.right || !types.count(s.left) ||
            !types.count(s.right) || types.at(s.left) != "camera" || types.at(s.right) != "camera")
            fail(pair.path, "stereo pair must have a unique ID and two distinct installed cameras");
        pair.finish();
        p.stereo_pairs.push_back(std::move(s));
    }
    for (const auto &value : array(o.take("camera_lights"), o.path + ".camera_lights")) {
        Object link(value, o.path + ".camera_lights[]");
        const auto camera = text(link, "camera"), light = text(link, "light");
        if (!types.count(camera) || types.at(camera) != "camera" || !types.count(light) ||
            types.at(light) != "illumination")
            fail(link.path, "expected installed camera and illumination IDs");
        link.finish();
        p.camera_lights.push_back({camera, light});
    }
    o.finish();
    return p;
}
} // namespace detail

Equipment load_equipment(const std::filesystem::path &root,
                         const std::filesystem::path &vehicle_file) {
    detail::Context context;
    std::error_code error;
    context.root = std::filesystem::canonical(root, error);
    if (error || !std::filesystem::is_directory(context.root))
        detail::fail(root.string(), "equipment root is not a directory");
    const auto vehicle_path =
        context.reference(context.root / "entry", vehicle_file.generic_string(), "vehicle_file");
    Equipment result;
    result.vehicle = detail::load_vehicle(context, vehicle_path);
    const auto lass_path =
        context.reference(vehicle_path, result.vehicle.lass_file, "vehicle.lass_file");
    result.lass = detail::load_payload(context, lass_path);
    result.diagnostics = std::move(context.diagnostics);
    result.sources = std::move(context.sources);
    return result;
}
} // namespace offline::equipment
