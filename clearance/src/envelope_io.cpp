#include "offline/clearance_io.hpp"

#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <array>
#include <cmath>
#include <stdexcept>

namespace offline::clearance {
namespace {

std::array<double, 3> vector3(const QJsonObject &object, const char *key, const std::string &file) {
    const auto values = object[key].toObject()["value"].toArray();
    if (values.size() != 3)
        throw std::runtime_error(file + ": " + key + ".value must hold three numbers");
    std::array<double, 3> result{};
    for (int i = 0; i < 3; ++i) {
        if (!values[i].isDouble() || !std::isfinite(values[i].toDouble()))
            throw std::runtime_error(file + ": " + key + ".value must be finite numbers");
        result[static_cast<std::size_t>(i)] = values[i].toDouble();
    }
    return result;
}

} // namespace

EnvelopeFile read_envelope(const std::filesystem::path &path) {
    const std::string name = path.string();
    QFile file(QString::fromStdString(name));
    if (!file.open(QIODevice::ReadOnly) || file.size() > 1024 * 1024)
        throw std::runtime_error("Cannot read envelope file (limit 1 MiB): " + name);
    QJsonParseError error;
    const auto document = QJsonDocument::fromJson(file.readAll(), &error);
    if (error.error != QJsonParseError::NoError || !document.isObject())
        throw std::runtime_error("Invalid JSON object: " + name);
    const auto object = document.object();
    if (object["kind"].toString() != "planning_box_envelope" || object["shape"].toString() != "box")
        throw std::runtime_error(name + " is not a planning box envelope");

    const auto centre = vector3(object, "center_m", name);
    const auto size = vector3(object, "size_xyz_m", name);
    if (size[0] <= 0 || size[1] <= 0 || size[2] <= 0)
        throw std::runtime_error(name + ": size_xyz_m.value must be positive");
    EnvelopeFile result;
    result.envelope.length_m = size[0];
    result.envelope.width_m = size[1];
    result.height_m = size[2];
    // z is down, so the lowest face is half a height below the box centre.
    result.envelope.bottom_below_sensor_m = centre[2] + size[2] / 2;
    result.envelope.forward_m = centre[0];
    result.envelope.starboard_m = centre[1];
    result.id = object["id"].toString().toStdString();
    result.status = object["status"].toString().toStdString();
    result.reference_frame = object["reference_frame"].toString().toStdString();
    result.revision = object["revision"].toInt();
    validate(result.envelope);
    return result;
}

} // namespace offline::clearance
