#include "offline/clearance.hpp"
#include "offline/clearance_io.hpp"
#include "offline/terrain_io.hpp"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace c = offline::clearance;
namespace fs = std::filesystem;

namespace {

void check(bool ok, const std::string &why) {
    if (!ok)
        throw std::runtime_error(why);
}

// Node counts from the Python reference (offline_cpp, src/clearance_free_space.py,
// 26 November 2026) on the example maps: 3.0 m nominal standoff, 3.67 m range
// ceiling, headings every 15 degrees over half a turn. The two implementations
// share no code, so equal counts check the dilation, the support rule and the
// raster and heading conventions together.
struct Reference {
    int map;
    const char *box;
    double margin_horizontal_m, margin_vertical_m;
    c::Support support;
    double best_heading_deg;
    std::size_t nominal, liftable, unreachable, unknown, per_cell_nominal, per_cell_unreachable;
};

const Reference references[] = {
    {1, "rov", 1.0, 1.0, c::Support::bilinear, 165, 27634, 651, 1269, 4995, 28937, 978},
    {1, "rov", 1.0, 1.0, c::Support::nodal, 0, 28904, 529, 1052, 4064, 30187, 743},
    {1, "rov", 1.0, 0.5, c::Support::bilinear, 0, 28233, 357, 1072, 4887, 29311, 793},
    {1, "lasauv", 1.0, 0.5, c::Support::bilinear, 0, 29464, 256, 765, 4064, 30338, 564},
    {2, "rov", 1.0, 0.5, c::Support::bilinear, 75, 29258, 3533, 4428, 5981, 31646, 3220},
    {2, "lasauv", 1.0, 0.5, c::Support::bilinear, 75, 33841, 3120, 1139, 5100, 36062, 396},
    {3, "rov", 1.0, 0.5, c::Support::bilinear, 90, 40999, 1852, 2649, 5460, 43810, 1531},
    {3, "lasauv", 1.0, 0.5, c::Support::bilinear, 0, 44049, 935, 1640, 4336, 45967, 1045},
};

void shipped_envelopes(const fs::path &geometry) {
    const auto rov = c::read_envelope(geometry / "rov_assembly_box.json");
    check(rov.envelope.length_m == 4.0 && rov.envelope.width_m == 2.5 && rov.height_m == 3.0 &&
              rov.envelope.bottom_below_sensor_m == 0.5 && rov.envelope.centred() &&
              rov.id == "rov_assembly_box" && rov.status == "provisional" && rov.revision == 1,
          "ROV assembly box");
    const auto auv = c::read_envelope(geometry / "lasauv_assembly_box.json");
    check(auv.envelope.length_m == 3.2 && auv.envelope.width_m == 1.6 &&
              auv.envelope.bottom_below_sensor_m == 0.25 && auv.envelope.centred(),
          "LASAUV assembly box");
    for (const auto &path : {geometry / "../vehicles/rov_lass.json", geometry / "missing.json"}) {
        bool refused = false;
        try {
            c::read_envelope(path);
        } catch (const std::runtime_error &) {
            refused = true;
        }
        check(refused, "Accepted a file that is not a planning box envelope");
    }
}

} // namespace

int main(int argc, char **argv) {
    try {
        check(argc == 2, "Usage: clearance_case_tests PROJECT_ROOT");
        const fs::path root = argv[1];
        const fs::path geometry = root / "config/shared/equipment/geometry";
        shipped_envelopes(geometry);
        const c::Standoff standoff{3.0, 3.67};
        const auto headings = c::sweep_headings(15.0, false);
        for (const auto &expected : references) {
            const std::string label = "Case " + std::to_string(expected.map) + " " + expected.box;
            const auto raster = offline::terrain::read_dem(
                root / "examples" / ("Case" + std::to_string(expected.map)) / "simplified.tif");
            const auto box =
                c::read_envelope(geometry / (std::string(expected.box) + "_assembly_box.json"));
            const c::Margins margins{expected.margin_horizontal_m, expected.margin_vertical_m};
            const auto sweep = c::screen_headings(raster.grid, raster.cell_m, box.envelope, margins,
                                                  standoff, headings, expected.support);
            const auto &best = sweep.headings[sweep.best_fixed];
            check(std::abs(best.heading_rad * 180 / std::acos(-1.0) - expected.best_heading_deg) <
                      1e-9,
                  label + ": best fixed heading differs from the Python reference");
            check(best.counts.nominal == expected.nominal &&
                      best.counts.liftable == expected.liftable &&
                      best.counts.unreachable_overhead == expected.unreachable &&
                      best.counts.unknown == expected.unknown,
                  label + ": class counts differ from the Python reference");
            check(sweep.per_cell_counts.nominal == expected.per_cell_nominal &&
                      sweep.per_cell_counts.unreachable_overhead == expected.per_cell_unreachable,
                  label + ": per-cell heading counts differ from the Python reference");
        }
        std::cout << "clearance case tests passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "clearance case test failed: " << error.what() << '\n';
        return 1;
    }
}
