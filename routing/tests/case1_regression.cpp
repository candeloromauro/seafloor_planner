#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QProcess>
#include <QTemporaryDir>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
QJsonObject read(QString path) {
    QFile f(path);
    if (!f.open(QIODevice::ReadOnly))
        throw std::runtime_error("Cannot read comparison file");
    auto doc = QJsonDocument::fromJson(f.readAll());
    if (!doc.isObject())
        throw std::runtime_error("Invalid route JSON");
    return doc.object();
}
void near(QJsonValue actual, QJsonValue ref, double tolerance, const std::string &field) {
    if (!actual.isDouble() || !ref.isDouble() ||
        std::abs(actual.toDouble() - ref.toDouble()) > tolerance)
        throw std::runtime_error("Reference mismatch: " + field);
}
} // namespace
int main(int argc, char **argv) {
    try {
        if (argc != 4)
            throw std::runtime_error("Expected binary, mission and test reference");
        QTemporaryDir tmp;
        if (!tmp.isValid())
            throw std::runtime_error("Cannot create test workspace");
        auto out = tmp.filePath("route");
        QStringList args{"--config", argv[2], "--output", out};
        if (QProcess::execute(argv[1], args) != 0)
            throw std::runtime_error("Generation failed");
        const auto got = read(out + "/global_route.json"), ref = read(argv[3]);
        near(got["complete_planar_length_m"], ref["total_m"], 1e-5, "total");
        near(got["survey_strip_count"], ref["strips"], 0, "survey inventory");
        for (auto key : ref["lengths"].toObject().keys())
            near(got["length_by_kind_m"].toObject()[key], ref["lengths"].toObject()[key], 1e-5,
                 key.toStdString());
        for (auto key : ref["checks"].toObject().keys())
            near(got["planar_checks"].toObject()[key], ref["checks"].toObject()[key], 1e-5,
                 key.toStdString());
        auto pieces = got["pieces"].toArray(), expected = ref["pieces"].toArray();
        if (pieces.empty() || pieces.size() != expected.size())
            throw std::runtime_error("Wrong piece count");
        for (int i = 0; i < pieces.size(); ++i) {
            auto p = pieces[i].toObject(), q = expected[i].toObject(), c = p["curve"].toObject();
            if (p["kind"] != q["kind"] || c["type"] != q["type"])
                throw std::runtime_error("Piece role/curve family mismatch");
            for (auto key : {"start", "end"}) {
                auto a = c[key].toArray(), b = q[key].toArray();
                if (a.size() != 2 || b.size() != 2)
                    throw std::runtime_error("Invalid endpoint");
                for (int j = 0; j < 2; ++j)
                    near(a[j], b[j], 1e-6, "piece " + std::to_string(i) + " " + key);
            }
            if (q["type"] == "mirrored_fermat") {
                for (auto key : {"length_m", "turn_rad", "scale_m", "u_max", "max_abs_curvature_inv_m"})
                    near(c[key], q[key], 1e-6, "piece " + std::to_string(i) + " " + key);
                if (!c["heading_rad"].isDouble() ||
                    std::abs(std::remainder(c["heading_rad"].toDouble() - q["heading_rad"].toDouble(),
                                            2 * std::acos(-1.0))) > 1e-6)
                    throw std::runtime_error("Fermat heading mismatch");
            }
        }
        if (QProcess::execute(argv[1], args) == 0)
            throw std::runtime_error("Overwrote existing route");
        std::cout << pieces.size() << " analytic pieces match the saved Python mission\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
