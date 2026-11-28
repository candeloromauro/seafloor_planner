#pragma once
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace offline::acoustic {
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
struct Vec {
    double x, y, z;
};
inline Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec operator*(Vec a, double k) { return {a.x * k, a.y * k, a.z * k}; }
inline double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline double norm(Vec a) { return std::sqrt(dot(a, a)); }

// North-up ENU grid. A valid rectangle requires four supported samples AND
// the entire rectangle between their centers to be inside the acquisition AOI.
struct Grid {
    int rows, cols;
    double west, north, dx, dy; // Corner coordinates; dx>0, dy<0.
    std::vector<double> z;
    std::vector<unsigned char> target, rect;
    int bin(Vec p) const;
};
enum class RayState { unknown, no_hit, below, hit };
struct Hit {
    RayState state = RayState::unknown;
    double range = missing;
    Vec point{missing, missing, missing}, normal{missing, missing, missing};
};
Hit first_hit(const Grid &, Vec origin, Vec unit_direction, double max_range);

struct Model {
    int beams;
    std::array<double, 2> sector_deg, widths_deg, range_m, footprint_m, spacing_m;
    double speed, ping_hz;
};
struct Station {
    Vec origin, dp_ds;
    double yaw, pitch, dyaw_ds, dpitch_ds;
    bool survey;
};
// Fields from ONE observation, never an independent per-metric minimum.
struct Best {
    double score = std::numeric_limits<double>::infinity();
    double major = missing, minor = missing, along = missing, across = missing, incidence = missing,
           range = missing;
};
struct Bin {
    bool seen = false;
    Best all, survey;
};
class Screen {
  public:
    explicit Screen(Model model);
    void add(const Grid &, const Station &, std::vector<Bin> &) const;

  private:
    Model m;
    double delta;
    std::vector<double> sine, cosine;
};
} // namespace offline::acoustic
