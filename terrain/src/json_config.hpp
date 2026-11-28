#pragma once
#include "offline/profile_json.hpp"

#include <QFile>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSet>
#include <cmath>
#include <filesystem>
#include <stdexcept>

namespace offline::terrain::config_detail {

inline QJsonObject read_object(const std::filesystem::path& path) {
    QFile file(QString::fromStdString(path.string()));
    if (!file.open(QIODevice::ReadOnly) || file.size() > 1024 * 1024)
        throw std::runtime_error("Cannot read JSON (limit 1 MiB): " + path.string());
    QJsonParseError error;
    const auto document = QJsonDocument::fromJson(profile_json(path, file.readAll()), &error);
    if (error.error != QJsonParseError::NoError || !document.isObject())
        throw std::runtime_error("Invalid JSON object: " + path.string());
    return document.object();
}

inline void keys(const QJsonObject& object, std::initializer_list<const char*> required) {
    QSet<QString> expected;
    for (const auto* key : required) {
        expected.insert(QString::fromLatin1(key));
        if (!object.contains(key)) throw std::runtime_error(std::string("Missing setting: ") + key);
    }
    for (const auto& key : object.keys())
        if (!expected.contains(key)) throw std::runtime_error("Unknown setting: " + key.toStdString());
}

inline double number(const QJsonObject& object, const char* key) {
    const auto value = object[key];
    if (!value.isDouble() || !std::isfinite(value.toDouble()))
        throw std::runtime_error(std::string("Expected finite numeric setting: ") + key);
    return value.toDouble();
}

inline std::string string(const QJsonObject& object, const char* key, bool nullable = false) {
    const auto value = object[key];
    if (nullable && value.isNull()) return {};
    if (!value.isString() || value.toString().trimmed().isEmpty())
        throw std::runtime_error(std::string("Expected nonempty string: ") + key);
    return value.toString().toStdString();
}

inline std::string serialize(const QJsonObject& object) {
    return QJsonDocument(object).toJson(QJsonDocument::Compact).toStdString();
}

} // namespace offline::terrain::config_detail
