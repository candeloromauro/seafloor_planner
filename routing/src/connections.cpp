#include "scaffolds.hpp"
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace offline::route {
void validate(const Options &o) {
    validate_tuning(o.tuning);
    for (double v : {o.radius_m, o.check_step_m, o.guard_m})
        if (!(v > 0) || !std::isfinite(v))
            throw std::invalid_argument("Expected positive finite connector scales");
    if (!std::isfinite(o.grid_m) || (o.via_trials > 0 && !(o.grid_m > 0)))
        throw std::invalid_argument("Enabled detours require positive finite grid spacing");
    if (o.check_step_m * o.check_step_m / (8 * o.radius_m) >= o.guard_m || o.scaffold_factors.empty() ||
        o.scaffold_factors.size() > 16 || o.neighbors < 1 || o.neighbors > 250 || o.via_trials < 0 ||
        o.via_trials > 100 || o.passes < 0 || o.passes > 100)
        throw std::invalid_argument("Invalid connector bounds or sampling guard");
    for (double f : o.scaffold_factors)
        if (!(f >= 1) || !std::isfinite(f * o.radius_m))
            throw std::invalid_argument("Invalid scaffold radius factor");
}
namespace {
std::optional<Link> direct(Pose f, Pose t, const Options &o, const Inside &inside) {
    std::optional<Link> best;
    double best_length = std::numeric_limits<double>::infinity();
    // Never rank a shorter curve ahead of one that actually satisfies the
    // heading, curvature and manoeuvring constraints.
    auto consider = [&](const Link &parts) {
        double len = length(parts);
        if (parts.empty() || len >= best_length)
            return;
        XY tangent = f.tangent;
        for (const auto &c : parts) {
            if (c.max_curvature > (1 + 1e-8) / o.radius_m ||
                dot(tangent, direction(c.heading)) < 1 - 1e-6)
                return;
            tangent = direction(c.heading + c.sweep);
        }
        if (dot(tangent, t.tangent) < 1 - 1e-6)
            return;
        for (const auto &c : parts)
            if (!inside(c))
                return;
        best_length = len;
        best = parts;
    };
    try {
        if (auto compact = from_biarc(f, t, o.tuning))
            consider(*compact);
    } catch (const std::domain_error &) { /* Degenerate scaffold. */
    }
    const double axis = angle(t.point - f.point);
    auto wrap = [](double x) {
        x = std::fmod(x, tau);
        return x < 0 ? x + tau : x;
    };
    for (double mult : o.scaffold_factors) {
        const double r = mult * o.radius_m;
        for (const auto &word :
             dubins_words(wrap(angle(f.tangent) - axis), wrap(angle(t.tangent) - axis),
                          norm(t.point - f.point) / r)) {
            try {
                consider(from_word(f, t, word, r));
            } catch (const std::domain_error &) { /* Try the next word. */
            }
        }
    }
    return best;
}
} // namespace
std::optional<Link> connect(Pose from, Pose to, const Options &o, const Inside &inside,
                            const std::vector<XY> &vias) {
    validate(o);
    if (!std::isfinite(norm(to.point - from.point)))
        throw std::invalid_argument("Nonfinite connector endpoints");
    from.tangent = unit(from.tangent);
    to.tangent = unit(to.tangent);
    if (norm(from.point - to.point) < 1e-7 && dot(from.tangent, to.tangent) > 1 - 1e-10)
        return Link{};
    if (auto parts = direct(from, to, o, inside))
        return parts;
    if (o.via_trials == 0) return std::nullopt;
    auto sorted = vias;
    auto detour = [&](XY p) { return norm(p - from.point) + norm(to.point - p); };
    std::stable_sort(sorted.begin(), sorted.end(), [&](XY a, XY b) { return detour(a) < detour(b); });
    std::optional<Link> best;
    double limit = std::numeric_limits<double>::infinity();
    for (int i = 0; i < std::min(o.via_trials, int(sorted.size())); ++i) {
        const XY v = sorted[i];
        if (norm(v - from.point) < 1e-8 || norm(to.point - v) < 1e-8)
            continue;
        XY t = unit(v - from.point) + unit(to.point - v);
        if (norm(t) < 1e-8) {
            t = to.point - from.point;
            if (norm(t) < 1e-8)
                continue;
        }
        Pose via{v, unit(t)};
        auto a = direct(from, via, o, inside);
        if (!a)
            continue;
        auto b = direct(via, to, o, inside);
        if (!b)
            continue;
        double len = length(*a) + length(*b);
        if (len < limit) {
            a->insert(a->end(), b->begin(), b->end());
            best = std::move(a);
            limit = len;
        }
    }
    return best;
}
} // namespace offline::route
