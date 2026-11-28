#include "offline/planar_route.hpp"
#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>

namespace offline::route {
namespace {
// Candidate for two antiparallel lines with unequal endpoint positions. Align
// the endpoints by extending the shorter line as *transit*, then turn outside
// the strips. A single half-turn works when there is room; otherwise two
// shoulder turns make a symmetric bulb, without reducing the turning radius.
std::optional<Link> outward_turn(Pose from, Pose to, double radius, const Inside &inside) {
    if (norm(from.tangent + to.tangent) > 1e-9)
        return std::nullopt;
    const XY d = to.point - from.point;
    const double along = dot(d, from.tangent), lateral = cross(from.tangent, d);
    const double width = std::abs(lateral), side = std::copysign(1., lateral);
    if (width < 1e-8)
        return std::nullopt;
    // Peak curvature scales inversely with chord length for a fixed sweep.
    auto chord = [&](double turn) {
        return radius * Curve::fermat({0, 0}, direction(turn / 2), 0, turn).max_curvature;
    };
    Link parts;
    XY p = from.point;
    double h = angle(from.tangent);
    auto straight = [&](double length) {
        if (length <= 1e-9)
            return;
        XY q = p + length * direction(h);
        parts.push_back(Curve::straight(p, q));
        p = q;
    };
    auto bend = [&](double turn, double length) {
        XY q = p + length * direction(h + turn / 2);
        parts.push_back(Curve::fermat(p, q, h, turn));
        p = q;
        h += turn;
    };
    straight(std::max(0., along));
    if (width >= chord(pi) * (1 - 1e-9)) {
        bend(side * pi, width);
    } else {
        // The two identical counter-turns cancel along-track displacement.
        // Increase their angle until the three Fermat chords span exactly
        // one lane spacing; the upper bracket already bends past zero width.
        double lo = 0, hi = 3 * pi / 8;
        for (int i = 0; i < 48; ++i) {
            const double a = (lo + hi) / 2;
            const double span = chord(pi + 2 * a) - 2 * chord(a) * std::sin(a / 2);
            if (span > width)
                lo = a;
            else
                hi = a;
        }
        const double a = (lo + hi) / 2, arm = chord(a), mid = chord(pi + 2 * a);
        bend(-side * a, arm);
        bend(side * (pi + 2 * a), mid);
        bend(-side * a, arm);
    }
    straight(std::max(0., -along));
    if (norm(p - to.point) > 1e-7)
        return std::nullopt;
    for (const auto &c : parts)
        if (c.max_curvature > (1 + 1e-8) / radius || !inside(c))
            return std::nullopt;
    return parts;
}
// The centre-line is discontinuous in direction but NOT in body heading:
// explicit stationary moves carry yaw from one straight segment to the next.
std::optional<Link> pivot_transfer(Pose from, Pose to, const Inside &inside) {
    Link link;
    auto yaw = [&](XY point, XY before, XY after) {
        double turn = std::atan2(cross(before, after), dot(before, after));
        if (std::abs(turn) > 1e-12)
            link.push_back({point, point, angle(before), turn, 0, 0, 0, 0, true});
    };
    if (norm(to.point - from.point) > 1e-9) {
        auto chord = Curve::straight(from.point, to.point);
        auto tangent = direction(chord.heading);
        yaw(from.point, from.tangent, tangent);
        link.push_back(chord);
        yaw(to.point, tangent, to.tangent);
    } else {
        yaw(from.point, from.tangent, to.tangent);
    }
    for (const auto &curve : link)
        if (!inside(curve))
            return std::nullopt;
    return link;
}
} // namespace

std::vector<Leg> adjacent_route(const std::vector<Line> &strips, XY axis, Pose gate, TurnMode mode,
                                const Options &options, const Inside &inside,
                                const std::vector<XY> &vias) {
    validate(options);
    if (strips.empty() || strips.size() > 250 || mode == TurnMode::planner_selected)
        throw std::invalid_argument("Invalid adjacent-lane request");
    axis = unit(axis);
    // A concavity can split a lane. Visit its fragments in travel order;
    // crossing the missing interval is a transfer, never a surveying segment.
    std::map<int, std::vector<Line>> lanes;
    for (auto line : strips) {
        if (line.lane < 0)
            throw std::invalid_argument("Adjacent routing requires physical lane IDs");
        if (dot(line.end - line.start, axis) < 0)
            std::swap(line.start, line.end);
        lanes[line.lane].push_back(line);
    }
    std::vector<int> ids;
    for (auto &[id, parts] : lanes) {
        ids.push_back(id);
        std::sort(parts.begin(), parts.end(),
                  [&](auto a, auto b) { return dot(a.start - b.start, axis) < 0; });
    }
    // Choose the shortest complete feasible traversal among four possibilities:
    // either end of the lane stack and either heading on the first lane.
    double best_length = std::numeric_limits<double>::infinity();
    std::vector<Leg> best;
    std::string failures;
    for (bool reverse_lanes : {false, true})
        for (bool first_backwards : {false, true}) {
            std::vector<Leg> trial;
            Pose current = gate;
            std::string previous = "gate", failed;
            double meters = 0;
            auto attach = [&](Pose dest, const std::string &next, const char *role) {
                auto link = mode == TurnMode::adjacent_pivot
                                ? pivot_transfer(current, dest, inside)
                                : connect(current, dest, options, inside, vias);
                if (mode == TurnMode::adjacent_wide && std::string_view(role) == "turn") {
                    try {
                        auto bulb = outward_turn(current, dest, options.radius_m, inside);
                        if (bulb && (!link || length(*bulb) < length(*link)))
                            link = std::move(bulb);
                    } catch (const std::domain_error &) {
                        // A degenerate bulb does not invalidate the other connector families.
                    }
                }
                if (!link) {
                    failed = previous + " -> " + next;
                    return false;
                }
                for (const auto &c : *link)
                    trial.push_back({role, c});
                meters += length(*link);
                return true;
            };
            for (size_t i = 0; i < ids.size() && failed.empty(); ++i) {
                const int id = ids[reverse_lanes ? ids.size() - 1 - i : i];
                const bool backwards = first_backwards != (i % 2 != 0);
                const auto &parts = lanes.at(id);
                for (size_t j = 0; j < parts.size(); ++j) {
                    auto line = parts[backwards ? parts.size() - 1 - j : j];
                    if (backwards)
                        std::swap(line.start, line.end);
                    XY tangent = unit(line.end - line.start);
                    auto next = "lane " + std::to_string(id + 1);
                    if (parts.size() > 1)
                        next +=
                            " fragment " + std::to_string((backwards ? parts.size() - 1 - j : j) + 1);
                    if (!attach({line.start, tangent}, next,
                                previous == "gate" || j > 0 ? "transfer" : "turn"))
                        break;
                    auto survey = Curve::straight(line.start, line.end);
                    trial.push_back({"survey", survey, id});
                    meters += survey.length;
                    previous = next;
                    current = {line.end, tangent};
                }
            }
            if (failed.empty())
                attach(gate, "gate", "return");
            if (!failed.empty()) {
                failures += (failures.empty() ? "" : "; ") + failed;
                continue;
            }
            if (meters < best_length) {
                best_length = meters;
                best = std::move(trial);
            }
        }
    if (best.empty())
        throw std::runtime_error("No adjacent traversal found within the maneuver area; "
                                 "blocked transitions (one per traversal): " +
                                 failures);
    return best;
}
} // namespace offline::route
