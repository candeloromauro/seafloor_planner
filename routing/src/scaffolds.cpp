#include "scaffolds.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace offline::route {
namespace {
double wrap(double a) {
    a = std::fmod(a, tau);
    return a < 0 ? a + tau : a;
}
struct Arc {
    XY start, end, center;
    double sweep;
};
Arc tangent_arc(XY p, XY q, XY t) {
    XY chord = q - p, n = normal(t);
    double den = 2 * dot(chord, n);
    if (std::abs(den) < 1e-9 * std::max(1., norm(chord)))
        return {p, q, {}, 0};
    const double r = dot(chord, chord) / den;
    XY center = p + r * n, a = p - center, b = q - center;
    const double turn = std::atan2(cross(a, b), dot(a, b));
    return {p, q, center, r > 0 ? wrap(turn) : -wrap(-turn)};
}
XY tangent(const Arc &a, bool end) {
    if (a.sweep == 0)
        return unit(a.end - a.start);
    return unit(std::copysign(1., a.sweep) * normal((end ? a.end : a.start) - a.center));
}
double arc_length(const Arc &a) {
    return a.sweep == 0 ? norm(a.end - a.start) : std::abs(a.sweep) * norm(a.start - a.center);
}
std::vector<Arc> biarc(Pose f, Pose t, const RouteTuning &tuning) {
    const XY v = t.point - f.point;
    const double a = std::max(0., 2 * (1 - dot(f.tangent, t.tangent))),
                 b = dot(v, f.tangent + t.tangent);
    XY mid = f.point + .5 * v;
    if (a >= 1e-10) {
        double root = std::sqrt(b * b + a * dot(v, v));
        double d = b >= 0 ? dot(v, v) / (root + b) : (root - b) / a;
        mid = f.point + .5 * (v + d * (f.tangent - t.tangent));
    }
    auto first = tangent_arc(f.point, mid, f.tangent), back = tangent_arc(t.point, mid, -1 * t.tangent);
    if (arc_length(first) + arc_length(back) > tuning.biarc_max_length_chords * norm(v) ||
        (!first.sweep && dot(mid - f.point, f.tangent) < -1e-8) ||
        (!back.sweep && dot(mid - t.point, -1 * t.tangent) < -1e-8))
        return {};
    std::vector<Arc> result;
    if (arc_length(first) > 1e-8)
        result.push_back(first);
    if (arc_length(back) > 1e-8)
        result.push_back({mid, t.point, back.center, -back.sweep});
    return result;
}
bool matches(const std::vector<Arc> &a, Pose f, Pose t) {
    if (a.empty() || dot(tangent(a.front(), false), f.tangent) < 1 - 1e-6 ||
        dot(tangent(a.back(), true), t.tangent) < 1 - 1e-6)
        return false;
    for (std::size_t i = 1; i < a.size(); ++i)
        if (dot(tangent(a[i - 1], true), tangent(a[i], false)) < 1 - 1e-6)
            return false;
    return true;
}
} // namespace

std::optional<Link> from_biarc(Pose f, Pose t, const RouteTuning &tuning) {
    if (norm(t.point - f.point) < 1e-8)
        return {};
    auto arcs = biarc(f, t, tuning);
    if (arcs.empty())
        return {};
    if (!matches(arcs, f, t)) {
        const auto chord = t.point - f.point;
        const auto axis = unit(chord);
        double best = std::numeric_limits<double>::infinity();
        arcs.clear();
        for (double sign : {-1., 1.}) {
            Pose via{.5 * (f.point + t.point) + (sign * tuning.biarc_lateral_offset_chords * norm(chord)) * normal(axis), axis};
            auto first = biarc(f, via, tuning), second = biarc(via, t, tuning);
            if (first.empty() || second.empty())
                continue;
            first.insert(first.end(), second.begin(), second.end());
            double len = 0;
            for (const auto &a : first)
                len += arc_length(a);
            if (len < best && matches(first, f, t)) {
                arcs = first;
                best = len;
            }
        }
    }
    std::vector<Arc> merged;
    for (const auto &a : arcs) {
        if (!merged.empty() && merged.back().sweep * a.sweep > 0 &&
            norm(merged.back().center - a.center) <= 1e-7 * std::max(1., norm(a.start - a.center)) &&
            std::abs(merged.back().sweep + a.sweep) < tau - 1e-10) {
            merged.back().end = a.end;
            merged.back().sweep += a.sweep;
        } else
            merged.push_back(a);
    }
    if (merged.empty())
        return {};
    Link link;
    for (const auto &a : merged)
        link.push_back(std::abs(a.sweep) <= 1e-10
                           ? Curve::straight(a.start, a.end)
                           : Curve::fermat(a.start, a.end, angle(tangent(a, false)), a.sweep));
    return link;
}

// Port of the six normalized PythonRobotics Dubins solvers. The circles
// supply endpoint poses; they are not the final trajectory (see PYTHONROBOTICS_LICENSE.txt).
std::vector<Word> dubins_words(double a, double b, double d) {
    const double sa = std::sin(a), sb = std::sin(b), ca = std::cos(a), cb = std::cos(b),
                 ab = std::cos(a - b);
    std::vector<Word> out;
    auto add = [&](const char *modes, double x, double y, double z) {
        out.push_back({{wrap(x), y, wrap(z)}, modes});
    };
    double p = 2 + d * d - 2 * ab + 2 * d * (sa - sb);
    if (p >= 0) {
        double t = std::atan2(cb - ca, d + sa - sb);
        add("LSL", -a + t, std::sqrt(p), b - t);
    }
    p = 2 + d * d - 2 * ab + 2 * d * (sb - sa);
    if (p >= 0) {
        double t = std::atan2(ca - cb, d - sa + sb);
        add("RSR", a - t, std::sqrt(p), -b + t);
    }
    p = -2 + d * d + 2 * ab + 2 * d * (sa + sb);
    if (p >= 0) {
        double l = std::sqrt(p), t = std::atan2(-ca - cb, d + sa + sb) - std::atan2(-2., l);
        add("LSR", -a + t, l, -b + t);
    }
    p = d * d - 2 + 2 * ab - 2 * d * (sa + sb);
    if (p >= 0) {
        double l = std::sqrt(p), t = std::atan2(ca + cb, d - sa - sb) - std::atan2(2., l);
        add("RSL", a - t, l, b - t);
    }
    double v = (6 - d * d + 2 * ab + 2 * d * (sa - sb)) / 8;
    if (std::abs(v) <= 1) {
        double l = wrap(tau - std::acos(v)), x = wrap(a - std::atan2(ca - cb, d - sa + sb) + l / 2);
        add("RLR", x, l, a - b - x + l);
    }
    v = (6 - d * d + 2 * ab + 2 * d * (-sa + sb)) / 8;
    if (std::abs(v) <= 1) {
        double l = wrap(tau - std::acos(v)), x = wrap(-a - std::atan2(ca - cb, d + sa - sb) + l / 2);
        add("LRL", x, l, b - a - x + l);
    }
    return out;
}
Link from_word(Pose f, Pose t, const Word &word, double r) {
    XY p{};
    double h = angle(f.tangent);
    Link result;
    for (int i = 0; i < 3; ++i) {
        const auto mode = word.modes[i];
        const double amount = word.amounts[i];
        if (amount * r < 1e-9)
            continue;
        if (mode == 'S') {
            XY q = p + (amount * r) * direction(h);
            result.push_back(Curve::straight(p + f.point, q + f.point));
            p = q;
            continue;
        }
        const double sign = mode == 'L' ? 1 : -1;
        const int count = std::max(1, int(std::ceil(amount / pi)));
        double turn = sign * amount / count;
        for (int j = 0; j < count; ++j) {
            XY center = p + (sign * r) * normal(direction(h)), radial = p - center;
            XY q = center + std::cos(turn) * radial + std::sin(turn) * normal(radial);
            result.push_back(Curve::fermat(p + f.point, q + f.point, h, turn));
            p = q;
            h += turn;
        }
    }
    if (norm(p - (t.point - f.point)) > 1e-7 * std::max({1., r, norm(t.point - f.point)}) ||
        result.empty())
        throw std::domain_error("Scaffold does not close");
    auto &end = result.back();
    end = end.sweep == 0 ? Curve::straight(end.start, t.point)
                         : Curve::fermat(end.start, t.point, end.heading, end.sweep);
    return result;
}
} // namespace offline::route
