#pragma once

#include "offline/equipment_config.hpp"
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QJsonValue>
#include <QSet>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace offline::equipment::detail {

[[noreturn]] inline void fail(const std::string &path, const std::string &message) {
    throw std::runtime_error(path + ": " + message);
}

// Every object is consumed explicitly, then checked for unused keys. This makes
// misspellings fail instead of quietly selecting a default or dropping a limit.
class Object {
  public:
    Object(QJsonValue value, std::string path) : path(std::move(path)) {
        if (!value.isObject())
            fail(this->path, "expected an object");
        data = value.toObject();
    }
    QJsonValue take(const char *key) {
        const QString name = QString::fromLatin1(key);
        if (!data.contains(name))
            fail(path + "." + key, "required field is missing");
        used.insert(name);
        return data.value(name);
    }
    Object object(const char *key) { return Object(take(key), path + "." + key); }
    void finish() const {
        for (auto it = data.begin(); it != data.end(); ++it)
            if (!used.contains(it.key()))
                fail(path + "." + it.key().toStdString(), "unknown field");
    }
    std::string path;

  private:
    QJsonObject data;
    QSet<QString> used;
};

template <typename T> T decode(const QJsonValue &value, const std::string &path);
template <> inline double decode<double>(const QJsonValue &v, const std::string &p) {
    if (!v.isDouble() || !std::isfinite(v.toDouble()))
        fail(p, "expected a finite number");
    return v.toDouble();
}
template <> inline int decode<int>(const QJsonValue &v, const std::string &p) {
    const double n = decode<double>(v, p);
    if (n != std::floor(n) || n < std::numeric_limits<int>::min() ||
        n > std::numeric_limits<int>::max())
        fail(p, "expected an integer in the supported range");
    return static_cast<int>(n);
}
template <> inline bool decode<bool>(const QJsonValue &v, const std::string &p) {
    if (!v.isBool())
        fail(p, "expected true or false");
    return v.toBool();
}
template <> inline std::string decode<std::string>(const QJsonValue &v, const std::string &p) {
    if (!v.isString() || v.toString().trimmed().isEmpty() || v.toString().contains(QChar(0)))
        fail(p, "expected a nonempty string without NUL characters");
    return v.toString().toStdString();
}
inline QJsonArray array(const QJsonValue &v, const std::string &p) {
    if (!v.isArray())
        fail(p, "expected an array");
    return v.toArray();
}
template <typename T, std::size_t N>
std::array<T, N> fixed_array(const QJsonValue &v, const std::string &p) {
    const auto a = array(v, p);
    if (a.size() != N)
        fail(p, "expected exactly " + std::to_string(N) + " elements");
    std::array<T, N> result{};
    for (std::size_t i = 0; i < N; ++i)
        result[i] = decode<T>(a[static_cast<qsizetype>(i)], p + "[" + std::to_string(i) + "]");
    return result;
}
template <> inline Range decode<Range>(const QJsonValue &v, const std::string &p) {
    return fixed_array<double, 2>(v, p);
}
template <> inline Vector3 decode<Vector3>(const QJsonValue &v, const std::string &p) {
    return fixed_array<double, 3>(v, p);
}
template <> inline Quaternion decode<Quaternion>(const QJsonValue &v, const std::string &p) {
    return fixed_array<double, 4>(v, p);
}
template <>
inline std::array<int, 2> decode<std::array<int, 2>>(const QJsonValue &v, const std::string &p) {
    return fixed_array<int, 2>(v, p);
}
template <>
inline std::vector<double> decode<std::vector<double>>(const QJsonValue &v, const std::string &p) {
    const auto a = array(v, p);
    std::vector<double> result;
    for (qsizetype i = 0; i < a.size(); ++i)
        result.push_back(decode<double>(a[i], p + "[" + std::to_string(i) + "]"));
    return result;
}
inline std::string text(Object &o, const char *key) {
    return decode<std::string>(o.take(key), o.path + "." + key);
}
inline Status status(const std::string &name, const std::string &path) {
    for (Status s : {Status::confirmed, Status::documented, Status::nominal, Status::provisional,
                     Status::unknown, Status::not_applicable})
        if (name == status_name(s))
            return s;
    fail(path, "unsupported provenance status '" + name + "'");
}

struct Context {
    std::filesystem::path root;
    std::vector<Diagnostic> diagnostics;
    std::vector<SourceFile> sources;
    std::map<std::string, std::string> profile_ids;
    std::map<std::string, QJsonObject> documents;

    Object document(const std::filesystem::path &file);
    std::filesystem::path reference(const std::filesystem::path &parent, const std::string &ref,
                                    const std::string &field) const;
    Metadata metadata(Object &o, const char *expected_kind);
    void note(const std::string &path, Status s) {
        if (s != Status::confirmed && s != Status::not_applicable)
            diagnostics.push_back(
                {path,
                 s == Status::unknown
                     ? "Value is missing; do not substitute zero or unlimited capability."
                     : "Not confirmed for this installation; retain its source and assumption "
                       "status.",
                 s});
    }

    template <typename T>
    Parameter<T> parameter(Object &o, const char *key, bool allow_na = false) {
        auto p = o.object(key);
        Parameter<T> result;
        result.status = status(text(p, "status"), p.path + ".status");
        result.source = text(p, "source");
        const auto value = p.take("value");
        if (result.status == Status::unknown || result.status == Status::not_applicable) {
            if (!value.isNull())
                fail(p.path, "unknown/not_applicable requires a null value");
            if (result.status == Status::not_applicable && !allow_na)
                fail(p.path, "not_applicable is not allowed here");
        } else {
            if (value.isNull())
                fail(p.path, "a known/provisional value cannot be null");
            result.value = decode<T>(value, p.path + ".value");
        }
        p.finish();
        note(p.path, result.status);
        return result;
    }
    Scalar scalar(Object &o, const char *key, bool strictly_positive = false) {
        auto result = parameter<double>(o, key);
        if (result.value && (strictly_positive ? *result.value <= 0 : *result.value < 0))
            fail(o.path + "." + key,
                 strictly_positive ? "must be positive" : "must be nonnegative");
        return result;
    }
    Interval interval(Object &o, const char *key, bool nonnegative = false, bool allow_na = false) {
        auto result = parameter<Range>(o, key, allow_na);
        if (result.value &&
            ((*result.value)[0] > (*result.value)[1] || (nonnegative && (*result.value)[0] < 0)))
            fail(o.path + "." + key, "invalid ordered bounds");
        return result;
    }
    Text file_reference(Object &o, const char *key, const std::filesystem::path &parent,
                        bool allow_na = false) {
        auto p = parameter<std::string>(o, key, allow_na);
        if (p.value)
            reference(parent, *p.value, o.path + "." + key);
        return p;
    }
};

inline void identifier(const std::string &value, const std::string &path) {
    for (unsigned char c : value)
        if (!((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
              c == '_' || c == '-' || c == '.'))
            fail(path, "identifier must contain only ASCII letters, digits, _, - or .");
}
inline Frame frame(Object o) {
    Frame f{text(o, "id"), text(o, "origin"), text(o, "axes")};
    identifier(f.id, o.path + ".id");
    o.finish();
    return f;
}
template <std::size_t N>
void unit_vector(const Parameter<std::array<double, N>> &p, const std::string &path) {
    if (!p.value)
        return;
    double norm2 = 0;
    for (double x : *p.value)
        norm2 += x * x;
    if (std::abs(norm2 - 1.0) > 1e-6)
        fail(path, "must have unit norm (not silently normalized)");
}
inline Transform transform(Context &c, Object o) {
    Transform t{c.parameter<Vector3>(o, "translation_m"),
                c.parameter<Quaternion>(o, "rotation_wxyz")};
    unit_vector(t.rotation_wxyz, o.path + ".rotation_wxyz");
    o.finish();
    return t;
}
Sensor load_sensor(Context &context, const std::filesystem::path &file);

} // namespace offline::equipment::detail
