#include "offline/acoustic.hpp"
#include <algorithm>
#include <stdexcept>

namespace offline::acoustic {
namespace {
constexpr double rad = 0.017453292519943295;
Vec project(Vec v, Vec d, Vec n) {
    const double den = dot(n, d);
    return std::abs(den) > 1e-10 ? v - d * (dot(n, v) / den) : Vec{missing, missing, missing};
}
} // namespace
Screen::Screen(Model model) : m(model) {
    auto positive = [](auto pair) {
        return std::isfinite(pair[0]) && std::isfinite(pair[1]) && pair[0] > 0 && pair[1] > 0;
    };
    if (m.beams < 2 || m.beams > 16384 ||
        !(m.sector_deg[0] > -90 && m.sector_deg[1] < 90 && m.sector_deg[0] < m.sector_deg[1]) ||
        !positive(m.range_m) || m.range_m[0] >= m.range_m[1] || !positive(m.widths_deg) ||
        !positive(m.footprint_m) || !positive(m.spacing_m) ||
        !(std::isfinite(m.speed) && m.speed > 0 && std::isfinite(m.ping_hz) && m.ping_hz > 0))
        throw std::invalid_argument("Invalid fan geometry, speed, cadence or limits");
    delta = (m.sector_deg[1] - m.sector_deg[0]) * rad / (m.beams - 1);
    for (int i = 0; i < m.beams; ++i) {
        double angle = m.sector_deg[0] * rad + i * delta;
        sine.push_back(std::sin(angle));
        cosine.push_back(std::cos(angle));
    }
}
void Screen::add(const Grid &g, const Station &s, std::vector<Bin> &bins) const {
    Vec f{std::cos(s.yaw), std::sin(s.yaw), 0}, right{f.y, -f.x, 0}, down{0, 0, -1};
    double sb = std::sin(s.pitch), cb = std::cos(s.pitch);
    Vec bore = f * sb + down * cb, along = f * cb - down * sb;
    Vec dbore = along * s.dpitch_ds - right * (sb * s.dyaw_ds);
    std::vector<Hit> hits(m.beams);
    for (int i = 0; i < m.beams; ++i)
        hits[i] = first_hit(g, s.origin, right * sine[i] + bore * cosine[i], m.range_m[1]);
    for (int i = 0; i < m.beams; ++i) {
        const auto &h = hits[i];
        if (h.state != RayState::hit)
            continue;
        int k = g.bin(h.point);
        if (k < 0 || !g.target[k])
            continue;
        Bin &bin = bins[k];
        bin.seen = true;
        // Scoring requires a finite neighbor spacing on each side (one at
        // the fan ends). A first hit with incomplete sampling stays unscored.
        const Hit &left = hits[i ? i - 1 : 1], &rgt = hits[i + 1 < m.beams ? i + 1 : i - 1];
        if (left.state != RayState::hit || rgt.state != RayState::hit || !std::isfinite(s.dp_ds.z))
            continue;
        Vec ray = right * sine[i] + bore * cosine[i], across = right * cosine[i] - bore * sine[i];
        Vec pa = project(along, ray, h.normal), pc = project(across, ray, h.normal);
        Vec v1 = pa * (h.range * m.widths_deg[0] * rad), v2 = pc * (h.range * m.widths_deg[1] * rad);
        // Singular values of the two projected full-width vectors are the
        // footprint axes on the local tangent plane, even on a cross-slope.
        double a = dot(v1, v1), c = dot(v2, v2), disc = std::hypot(a - c, 2 * dot(v1, v2));
        if (!std::isfinite(disc))
            continue;
        Best obs;
        obs.major = std::sqrt(std::max(0., (a + c + disc) / 2));
        obs.minor = std::sqrt(std::max(0., (a + c - disc) / 2));
        Vec dr = f * (sine[i] * s.dyaw_ds) + dbore * cosine[i];
        obs.along =
            norm(project(s.dp_ds + dr * h.range, ray, h.normal)) * m.speed / (norm(s.dp_ds) * m.ping_hz);
        obs.across =
            std::max({h.range * norm(pc) * delta, norm(left.point - h.point), norm(rgt.point - h.point)});
        obs.range = h.range;
        obs.incidence = std::acos(std::clamp(-dot(ray, h.normal), -1., 1.)) / rad;
        if (!std::isfinite(obs.along) || !std::isfinite(obs.across) || !(h.range > 0))
            continue;
        obs.score =
            std::max({obs.major / m.footprint_m[0], obs.minor / m.footprint_m[1], obs.along / m.spacing_m[0],
                      obs.across / m.spacing_m[1], m.range_m[0] / h.range, h.range / m.range_m[1]});
        if (obs.score < bin.all.score)
            bin.all = obs;
        if (s.survey && obs.score < bin.survey.score)
            bin.survey = obs;
    }
}
} // namespace offline::acoustic
