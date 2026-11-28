#include "offline/acoustic.hpp"
#include <algorithm>

namespace offline::acoustic {
namespace {
struct Cell {
    int index;
    double u, v;
};
// Reject outside coordinates before converting them to integer indices.
Cell locate(const Grid &g, Vec p) {
    double x = (p.x - g.west) / g.dx - .5, y = (p.y - g.north) / g.dy - .5;
    if (!(x >= 0 && y >= 0 && x < g.cols - 1 && y < g.rows - 1))
        return {-1, 0, 0};
    int j = int(x), i = int(y), k = i * g.cols + j;
    return {g.rect[k] ? k : -1, x - j, y - i};
}
double height(const Grid &g, int k, double u, double v) {
    return (g.z[k] * (1 - u) + g.z[k + 1] * u) * (1 - v) +
           (g.z[k + g.cols] * (1 - u) + g.z[k + g.cols + 1] * u) * v;
}
Vec normal(const Grid &g, Vec point) {
    auto [k, u, v] = locate(g, point);
    if (k < 0)
        return {missing, missing, missing};
    double a = g.z[k], b = g.z[k + 1], c = g.z[k + g.cols], d = g.z[k + g.cols + 1];
    Vec n{-((b - a) * (1 - v) + (d - c) * v) / g.dx, -((c - a) * (1 - u) + (d - b) * u) / g.dy, 1};
    return n * (1 / norm(n));
}
double edge_distance(double fraction, double rate) {
    return std::abs(rate) < 1e-14 ? std::numeric_limits<double>::infinity()
                                  : ((rate > 0 ? 1.0 : 0.0) - fraction) / rate;
}
} // namespace
int Grid::bin(Vec p) const {
    double x = (p.x - west) / dx, y = (p.y - north) / dy;
    return x >= 0 && y >= 0 && x < cols && y < rows ? int(y) * cols + int(x) : -1;
}
Hit first_hit(const Grid &g, Vec p, Vec d, double limit) {
    double t = 0, du = d.x / g.dx, dv = d.y / g.dy;
    while (t <= limit) {
        Vec q = p + d * t;
        const Cell cell = locate(g, q);
        const int k = cell.index;
        const double u = cell.u, v = cell.v;
        if (k < 0)
            return {}; // Never see through missing support.
        double width = std::max(0., std::min({limit - t, edge_distance(u, du), edge_distance(v, dv)}));
        auto gap = [&](double s) { return q.z + d.z * s - height(g, k, u + du * s, v + dv * s); };
        double c = gap(0), mid = gap(width / 2), end = gap(width);
        if (t == 0 && c <= 0)
            return {RayState::below};
        // Bilinear height minus a straight ray is quadratic in traversal
        // distance. Solve on [0,1] inside this cell and keep the first root.
        double a = 2 * (end + c - 2 * mid), b = end - c - a, root = std::numeric_limits<double>::infinity();
        auto consider = [&](double r) {
            if (r >= -1e-8 && r <= 1 + 1e-8)
                root = std::min(root, std::clamp(r, 0., 1.));
        };
        if (std::abs(a) < 1e-11) {
            if (std::abs(b) > 1e-12)
                consider(-c / b);
        } else if (double disc = b * b - 4 * a * c; disc >= 0) {
            double h = -.5 * (b + std::copysign(std::sqrt(disc), b));
            consider(h / a);
            if (std::abs(h) > 1e-20)
                consider(c / h);
        }
        if (std::isfinite(root)) {
            double r = t + root * width;
            Vec point = p + d * r;
            return {RayState::hit, r, point, normal(g, point)};
        }
        if (t + width >= limit - 1e-10)
            return {RayState::no_hit};
        t += width + 1e-8; // Step across the cell edge, including at a grid corner.
    }
    return {RayState::no_hit};
}
} // namespace offline::acoustic
