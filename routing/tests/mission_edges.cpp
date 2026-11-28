#include "../src/domain.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace offline::route;
namespace {
void require(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}
template <class Action> void must_report(Action run, const std::string &message) {
    try {
        run();
    } catch (const std::exception &error) {
        if (std::string(error.what()).find(message) != std::string::npos)
            return;
        throw;
    }
    throw std::runtime_error("Expected failure: " + message);
}

Geometry rectangle(XY origin, double along, double across, double angle) {
    const XY u = direction(angle * pi / 180), v = normal(u);
    OGRLinearRing ring;
    for (auto p :
         {origin, origin + along * u, origin + along * u + across * v, origin + across * v, origin})
        ring.addPoint(p.x, p.y);
    auto poly = std::make_unique<OGRPolygon>();
    poly->addRing(&ring);
    return poly;
}

void periodic_sweeps() {
    const XY origin{562745, 4030415};
    for (double h : {0., 30., 90.}) {
        Domain d(rectangle(origin, 20, 10, h), 10, Options{});
        const auto reference = d.strips(h, 5, .25);
        for (double shift : {-720., -360., 0., 360., 720.}) {
            const auto strips = d.strips(h + shift, 5, .25);
            require(strips.size() == 2 && reference.size() == 2,
                    "Exact fit gained a strip after rotation");
            for (int i = 0; i < 2; ++i) {
                require(norm(strips[i].end - strips[i].start) > 19.999999, "Truncated strip");
                require(norm(strips[i].start - reference[i].start) < 1e-8 &&
                            norm(strips[i].end - reference[i].end) < 1e-8,
                        "Full turn changed an endpoint");
            }
        }
        const auto reversed = d.strips(h + 180, 5, 0);
        const auto forward = d.strips(h, 5, 0);
        require(reversed.size() == 2 && forward.size() == 2,
                "Reversal changed the zero-phase lane count");
        for (const Line &a : forward) {
            require(std::any_of(reversed.begin(), reversed.end(),
                                [&](const Line &b) {
                                    return std::min(norm(a.start - b.start) + norm(a.end - b.end),
                                                    norm(a.start - b.end) + norm(a.end - b.start)) <
                                           1e-6;
                                }),
                    "Reversal changed the zero-phase lane positions");
        }
        Domain wider(rectangle(origin, 20, 10.00002, h), 10, Options{});
        require(wider.strips(h, 5, 0).size() == 3, "Genuinely wider target was rounded down");
    }
    Domain horizontal(rectangle(origin, 20, 10, 0), 10, Options{});
    auto low_y = [](const auto &s) { return std::min(s[0].start.y, s[1].start.y); };
    require(std::abs(low_y(horizontal.strips(0, 5, .25)) - low_y(horizontal.strips(180, 5, .25)) - 2.5) <
                1e-7,
            "Reversing the axis must reverse the sign of a nonzero phase in world coordinates");
}

void direct_only() {
    Options o;
    o.via_trials = 0;
    for (double spacing : {12., .01, 0.}) {
        o.grid_m = spacing;
        Domain d(rectangle({0, 0}, 20, 10, 0), 10, o);
        require(d.vias().empty(), "Disabled detours generated a grid");
        Pose gate{{10, 5}, {1, 0}};
        auto legs = closed_route(
            d.strips(0, 5, 0), gate, o, [&](const Curve &c) { return d.inside(c); }, d.vias());
        check_route(legs, d, gate);
        double total = 0;
        for (const auto &leg : legs)
            total += leg.curve.length;
        require(std::abs(total - 113.438953) < 1e-5, "Unused grid spacing changed the route");
    }
    o.via_trials = 1;
    o.grid_m = .01;
    Domain d(rectangle({0, 0}, 20, 10, 0), 10, o);
    must_report([&] { d.vias(); }, "oversized detour grid");
}

void five_strip_witness() {
    for (XY origin : {XY{0, 0}, XY{562745, 4030415}}) {
        Options o;
        Domain d(rectangle(origin, 25, 18, 0), 5, o);
        const XY h = direction_degrees(330);
        const Pose gate{origin + XY{25, 10}, {h.y, h.x}};
        auto lines = d.strips(30, 7, 0);
        require(lines.size() == 5, "Five-strip fixture changed");
        auto inside = [&](const Curve &c) { return d.inside(c); };
        o.tuning.exact_fallback_max_strips = 4;
        must_report([&] { closed_route(lines, gate, o, inside, d.vias()); }, "feasibility is undetermined");
        o.tuning.exact_fallback_max_strips = 5;
        for (int neighbors : {8, 1}) {
            o.neighbors = neighbors;
            SequenceMethod method;
            auto legs = closed_route(lines, gate, o, inside, d.vias(), &method);
            if (neighbors == Options{}.neighbors)
                require(method == SequenceMethod::exact_fallback,
                        "Default five-strip fixture did not exercise the exact fallback");
            auto checks = check_route(legs, d, gate);
            double length = 0;
            int surveys = 0;
            for (const auto &leg : legs) {
                length += leg.curve.length;
                surveys += leg.kind == "survey";
            }
            // Independent exhaustive oracle: 48 of 5! * 2^5 combinations close.
            require(surveys == 5 && std::abs(length - 276.886908) < 1e-5 &&
                        checks.outside_transit == 0 && checks.gate_error < 1e-7 &&
                        checks.max_curvature <= (1 + 1e-8) / o.radius_m,
                    "Invalid fallback tour or length");
        }
    }
}
void search_failure_scope() {
    Options o;
    o.via_trials = 0;
    std::vector<Line> lines;
    for (int n = 1; n <= 13; ++n) {
        lines.push_back({{0., double(n)}, {20., double(n)}});
        if (n != 1 && n != 13)
            continue;
        must_report(
            [&] { closed_route(lines, {{-5, -3}, {1, 0}}, o, [](const Curve &) { return false; }, {}); },
            n == 1 ? "evaluated connector graph" : "feasibility is undetermined");
    }
}
void consecutive_tracks() {
    Options o;
    Domain d(rectangle({0, 0}, 24, 12, 0), 12, o);
    Pose gate{{12, 6}, {1, 0}};
    auto lines = d.strips(0, 3, 0); // Spacing is less than the 4 m turning diameter.
    auto inside = [&](const Curve &c) { return d.inside(c); };
    for (auto mode : {TurnMode::adjacent_pivot, TurnMode::adjacent_wide}) {
        auto legs = adjacent_route(lines, {1, 0}, gate, mode, o, inside, d.vias());
        auto checks = check_route(legs, d, gate, mode == TurnMode::adjacent_pivot);
        std::vector<int> ids;
        unsigned yaws = 0, bends = 0;
        double surveyed = 0;
        for (const auto &leg : legs) {
            const auto &c = leg.curve;
            if (leg.kind == "survey") {
                ids.push_back(leg.survey_lane);
                surveyed += c.length;
            }
            yaws += c.stationary_yaw;
            bends += !c.stationary_yaw && c.sweep != 0;
        }
        require((ids == std::vector<int>{0, 1, 2, 3} || ids == std::vector<int>{3, 2, 1, 0}) &&
                    std::abs(surveyed - 96) < 1e-7,
                "Skipped, reordered or shortened adjacent lane");
        require(checks.outside_transit == 0 && checks.gate_error < 1e-7, "Nonclosing or exterior route");
        if (mode == TurnMode::adjacent_pivot) {
            require(yaws > 0 && !bends, "Pivot route did not stop and yaw");
            must_report([&] { check_route(legs, d, gate); }, "Invalid stationary yaw");
        } else
            require(!yaws && bends && checks.max_curvature <= 0.5 + 1e-8,
                    "Wide turn violates curvature");
    }
    must_report(
        [&] {
            adjacent_route(lines, {1, 0}, gate, TurnMode::adjacent_wide, o,
                           [](const Curve &) { return false; }, {});
        },
        "blocked transitions");
    // Two clipped fragments of one lane must never become one survey across
    // the gap, even when the neighbouring lane is initially listed first.
    std::vector<Line> fragments{{{0, 3}, {9, 3}, 1}, {{5, 0}, {9, 0}, 0}, {{0, 0}, {3, 0}, 0}};
    auto legs = adjacent_route(fragments, {1, 0}, gate, TurnMode::adjacent_pivot, o,
                               [](const Curve &) { return true; }, {});
    std::vector<int> ids;
    double sum = 0;
    for (const auto &leg : legs)
        if (leg.kind == "survey") {
            ids.push_back(leg.survey_lane);
            sum += leg.curve.length;
        }
    require((ids == std::vector<int>{0, 0, 1} || ids == std::vector<int>{1, 0, 0}) && sum == 16,
            "Missing fragment or false survey over a notch");
}
} // namespace
int main() {
    try {
        periodic_sweeps();
        direct_only();
        five_strip_witness();
        search_failure_scope();
        consecutive_tracks();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
