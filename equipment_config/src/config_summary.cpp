#include "offline/equipment_config.hpp"
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <sstream>

namespace offline::equipment {
namespace {
QString q(const std::string &s) {
    return QString::fromStdString(s);
}
} // namespace

std::string format_summary(const Equipment &e) {
    std::ostringstream out;
    out << "Vehicle: " << e.vehicle.metadata.name << " [" << e.vehicle.metadata.id << ", revision "
        << e.vehicle.metadata.revision << "]\nControlled axes:";
    for (const auto &axis : e.vehicle.axes)
        if (axis.controlled)
            out << ' ' << axis.axis;
    out << "\nLASS: " << e.lass.metadata.name << " [" << e.lass.metadata.id
        << "]\nMounting: " << e.vehicle.mounting.type;
    if (e.vehicle.mounting.joint) {
        const auto &j = *e.vehicle.mounting.joint;
        if (j.angle_limits_deg.value)
            out << "; joint range " << (*j.angle_limits_deg.value)[0] << " to "
                << (*j.angle_limits_deg.value)[1] << " deg ("
                << status_name(j.angle_limits_deg.status) << ')';
        if (j.max_rate_deg_s.value)
            out << "; maximum rate " << *j.max_rate_deg_s.value << " deg/s ("
                << status_name(j.max_rate_deg_s.status) << ')';
    }
    out << "\nInstalled instruments:\n";
    for (const auto &i : e.lass.instruments) {
        out << "  " << i.id << ": " << i.sensor.sensor_type << ", ";
        if (i.sensor.manufacturer == "Unconfirmed" && i.sensor.model == "Unconfirmed")
            out << "model unconfirmed";
        else
            out << i.sensor.manufacturer << ' ' << i.sensor.model;
        out << "; default mode " << i.default_mode << (i.enabled ? " [enabled]" : " [disabled]")
            << '\n';
    }
    std::size_t unknown = 0;
    for (const auto &d : e.diagnostics)
        unknown += d.status == Status::unknown;
    out << "Profile files: " << e.sources.size()
        << "\nUnconfirmed entries: " << e.diagnostics.size() << " (" << unknown << " missing)\n"
        << "Structure/reference checks passed. This is NOT sensor, mission or operational "
           "validation.\n";
    if (!e.diagnostics.empty())
        out << "Use --resolved to inspect every assumption and missing field.\n";
    return out.str();
}

std::string resolved_json(const Equipment &e) {
    QJsonArray files, diagnostics, instruments, controlled_axes;
    for (const auto &file : e.sources) {
        files.append(QJsonObject{
            {"path", q(file.relative_path)},
            {"sha256", q(file.sha256)},
            {"document", QJsonDocument::fromJson(QByteArray::fromStdString(file.json)).object()}});
    }
    for (const auto &d : e.diagnostics)
        diagnostics.append(QJsonObject{
            {"path", q(d.path)}, {"status", status_name(d.status)}, {"message", q(d.message)}});
    for (const auto &i : e.lass.instruments)
        instruments.append(QJsonObject{{"instance_id", q(i.id)},
                                       {"sensor_id", q(i.sensor.metadata.id)},
                                       {"sensor_type", q(i.sensor.sensor_type)},
                                       {"manufacturer", q(i.sensor.manufacturer)},
                                       {"model", q(i.sensor.model)},
                                       {"default_mode", q(i.default_mode)},
                                       {"enabled", i.enabled}});
    for (const auto &axis : e.vehicle.axes)
        if (axis.controlled)
            controlled_axes.append(q(axis.axis));
    const QJsonObject record{
        {"record_type", "resolved_equipment_configuration"},
        {"schema_version", "1.0"},
        {"vehicle_id", q(e.vehicle.metadata.id)},
        {"lass_id", q(e.lass.metadata.id)},
        {"controlled_axes", controlled_axes},
        {"mounting_type", q(e.vehicle.mounting.type)},
        {"instruments", instruments},
        {"diagnostics", diagnostics},
        {"source_files", files},
        {"structurally_valid", true},
        {"operationally_validated", false},
        {"scope", "Equipment load-time snapshot only. No mission overrides, route, sensor "
                  "simulation, or product acceptance evaluation."}};
    return QJsonDocument(record).toJson(QJsonDocument::Indented).toStdString();
}
} // namespace offline::equipment
