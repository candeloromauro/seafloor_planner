// Standalone replay of the acoustic gate on supplied ENU sensor poses.
#include "offline/acoustic.hpp"
#include <QFile>
#include <QJsonArray>
#include <QJsonDocument>
#include <QJsonObject>
#include <QSaveFile>
#include <filesystem>
#include <fstream>
#include <gdal_priv.h>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <ogr_spatialref.h>
#include <sstream>
#include <stdexcept>

using namespace offline::acoustic;
namespace fs = std::filesystem;
namespace {
void require(bool ok, const std::string &error) {
    if (!ok)
        throw std::runtime_error(error);
}
Grid read_grid(const fs::path &path) {
    GDALAllRegister();
    std::unique_ptr<GDALDataset, decltype(&GDALClose)> ds(
        static_cast<GDALDataset *>(GDALOpen(path.c_str(), GA_ReadOnly)), GDALClose);
    require(ds && ds->GetRasterCount() == 3, "Expected three-band evaluation grid");
    double t[6];
    auto crs = ds->GetSpatialRef();
    require(ds->GetGeoTransform(t) == CE_None && t[1] > 0 && t[5] < 0 && t[2] == 0 && t[4] == 0 && crs &&
                crs->IsProjected() && std::abs(crs->GetLinearUnits() - 1) < 1e-9,
            "Expected north-up projected metre grid");
    Grid g{ds->GetRasterYSize(), ds->GetRasterXSize(), t[0], t[3], t[1], t[5], {}, {}, {}};
    auto size = static_cast<size_t>(g.rows) * g.cols;
    require(g.rows >= 2 && g.cols >= 2 && size <= 2000000, "Grid outside supported size");
    auto band = [&](int i, const char *name) {
        auto b = ds->GetRasterBand(i);
        std::vector<double> values(size);
        require(std::string(b->GetDescription()) == name &&
                    b->RasterIO(GF_Read, 0, 0, g.cols, g.rows, values.data(), g.cols, g.rows, GDT_Float64, 0,
                                0) == CE_None,
                "Invalid band: " + std::string(name));
        return values;
    };
    g.z = band(1, "elevation_m");
    int has_nodata = 0;
    const double nodata = ds->GetRasterBand(1)->GetNoDataValue(&has_nodata);
    if (has_nodata && std::isfinite(nodata))
        for (double &z : g.z)
            if (z == nodata)
                z = missing;
    auto mask = [&](int i, const char *name) {
        std::vector<unsigned char> result;
        for (double v : band(i, name)) {
            require(v == 0 || v == 1, "Mask must be binary");
            result.push_back(v != 0);
        }
        return result;
    };
    g.target = mask(2, "target_bin");
    g.rect = mask(3, "supported_interpolation_rectangle");
    for (int k = 0; k < int(size); ++k)
        if (g.rect[k]) {
            require(k / g.cols < g.rows - 1 && k % g.cols < g.cols - 1,
                    "Interpolation rectangle exceeds grid");
            for (int j : {k, k + 1, k + g.cols, k + g.cols + 1})
                require(g.target[j] && std::isfinite(g.z[j]),
                        "Invalid elevation or target support in rectangle");
        }
    return g;
}
Model read_model(const fs::path &path) {
    QFile f(QString::fromStdString(path.string()));
    require(f.open(QIODevice::ReadOnly) && f.size() <= 1024 * 1024,
            "Cannot read acoustic model (1 MiB limit)");
    auto doc = QJsonDocument::fromJson(f.readAll());
    require(doc.isObject(), "Invalid model JSON");
    auto obj = doc.object();
    auto n = [&](const char *key) {
        auto v = obj.take(key);
        require(v.isDouble(), std::string("Expected number: ") + key);
        return v.toDouble();
    };
    auto pair = [&](const char *key) {
        auto a = obj.take(key).toArray();
        require(a.size() == 2 && a[0].isDouble() && a[1].isDouble(),
                std::string("Expected numeric pair: ") + key);
        return std::array<double, 2>{a[0].toDouble(), a[1].toDouble()};
    };
    double beams = n("beams");
    require(beams >= 2 && beams <= 16384 && beams == std::floor(beams), "Invalid beam count");
    Model m{int(beams),
            pair("sector_deg"),
            pair("beamwidth_deg"),
            pair("range_m"),
            pair("footprint_limits_m"),
            pair("sampling_limits_m"),
            n("speed_mps"),
            n("ping_hz")};
    require(obj.isEmpty(), "Unexpected model setting");
    return m;
}
double number(const std::string &x) {
    size_t used = 0;
    double v = std::stod(x, &used);
    require(used == x.size(), "Bad station number");
    return v;
}
void replay(const fs::path &file, const Grid &g, const Screen &screen, std::vector<Bin> &bins) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in, line)), "Cannot read stations");
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    require(line == "s_m,east_m,north_m,z_m,heading_rad,pitch_rad,dx_ds,dy_ds,dz_"
                    "ds,dh_ds,db_ds,eligible,kind",
            "Unexpected station schema");
    double previous = -1;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        std::istringstream fields(line);
        std::vector<std::string> a;
        std::string v;
        while (std::getline(fields, v, ','))
            a.push_back(v);
        require(a.size() == 13, "Malformed station");
        double s = number(a[0]);
        require(std::isfinite(s) && s >= 0 && s > previous, "Non-increasing station distance");
        previous = s;
        require(a[11] == "0" || a[11] == "1", "Invalid station eligibility");
        require(a[12] == "survey" || a[12] == "turn" || a[12] == "transfer" || a[12] == "return",
                "Unknown leg kind");
        if (a[11] == "0")
            continue;
        Station st{{number(a[1]), number(a[2]), number(a[3])},
                   {number(a[6]), number(a[7]), number(a[8])},
                   number(a[4]),
                   number(a[5]),
                   number(a[9]),
                   number(a[10]),
                   a[12] == "survey"};
        require(std::isfinite(norm(st.origin)) && std::isfinite(st.yaw) && std::isfinite(st.pitch) &&
                    std::isfinite(st.dyaw_ds) && std::isfinite(st.dpitch_ds) && std::isfinite(st.dp_ds.x) &&
                    std::isfinite(st.dp_ds.y) && !std::isinf(st.dp_ds.z),
                "Invalid eligible pose");
        screen.add(g, st, bins);
    }
    require(previous >= 0 && !in.bad(), "No stations or incomplete input");
}
} // namespace
int main(int argc, char **argv) {
    const char *usage = "t1_multibeam_screen --grid GRID.tif --stations "
                        "POSES.csv --model MODEL.json --output NEW.csv";
    try {
        if (argc == 2 && std::string(argv[1]) == "--help") {
            std::cout << usage << "\n";
            return 0;
        }
        std::map<std::string, fs::path> args;
        for (int i = 1; i + 1 < argc; i += 2)
            require(args.emplace(argv[i], argv[i + 1]).second, usage);
        require(argc == 9 && args.count("--grid") && args.count("--stations") && args.count("--model") &&
                    args.count("--output"),
                usage);
        auto out = args.at("--output");
        require(!fs::exists(out), "Output already exists");
        auto g = read_grid(args.at("--grid"));
        Screen screen(read_model(args.at("--model")));
        std::vector<Bin> bins(g.z.size());
        replay(args.at("--stations"), g, screen, bins);
        QSaveFile f(QString::fromStdString(out.string()));
        require(f.open(QIODevice::WriteOnly), "Cannot open output");
        std::ostringstream data;
        data << std::setprecision(17)
             << "row,col,seen,score,major_m,minor_m,along_m,across_m,incidence_deg,"
                "range_m,survey_score\n";
        for (size_t k = 0; k < bins.size(); ++k)
            if (g.target[k]) {
                const auto &b = bins[k];
                const auto &v = b.all;
                data << k / g.cols << ',' << k % g.cols << ',' << b.seen << ',' << v.score << ',' << v.major
                     << ',' << v.minor << ',' << v.along << ',' << v.across << ',' << v.incidence << ','
                     << v.range << ',' << b.survey.score << '\n';
            }
        auto bytes = QByteArray::fromStdString(data.str());
        require(f.write(bytes) == bytes.size() && f.commit(), "Cannot finish output");
    } catch (const std::exception &e) {
        std::cerr << "Multibeam screen: " << e.what() << "\n";
        return 1;
    }
}
