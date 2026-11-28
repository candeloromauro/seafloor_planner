#include "../src/domain.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

using namespace offline::route;
namespace {
void expect(bool pass, const char *message) {
    if (!pass)
        throw std::runtime_error(message);
}
template <class F> void must_fail(F action, const char *message) {
    try {
        action();
    } catch (const std::exception &) {
        return;
    }
    throw std::runtime_error(message);
}
Geometry polygon() {
    return Geometry(OGRGeometryFactory::createFromGeoJson(
        R"({"type":"Polygon","coordinates":[[[0,0],[25,0],[25,20],[0,20],[0,0]],[[8,6],[8,14],[16,14],[16,6],[8,6]]]})"));
}
} // namespace
int main() {
    try {
        Options o;
        auto curve = Curve::fermat({0, 0}, {0, 8}, 0, pi);
        expect(norm(curve.at(0) - XY{0, 0}) == 0 && norm(curve.at(1) - XY{0, 8}) == 0,
               "Fermat endpoints");
        double sampled = 0;
        auto pts = curve.sample(.02);
        for (std::size_t i = 1; i < pts.size(); ++i) {
            double d = norm(pts[i] - pts[i - 1]);
            expect(d <= .02000001, "Fermat sampling bound");
            sampled += d;
        }
        expect(std::abs(curve.length - sampled) < .001, "Fermat length versus dense chords");
        auto mirror = Curve::fermat({0, 0}, {0, -8}, 0, -pi);
        expect(std::abs(mirror.length - curve.length) < 1e-12 &&
                   std::abs(mirror.at(.3).y + curve.at(.3).y) < 1e-12,
               "Mirrored turn");
        Domain d(polygon(), 0, o);
        expect(!d.inside(Curve::straight({4, 10}, {21, 10})), "Chord crossing a hole accepted");
        expect(d.inside(Curve::straight({2, 2}, {23, 2})), "Interior chord rejected");
        auto strips = d.strips(0, 2, 0);
        expect(strips.size() == 14, "Hole should split four of ten lanes");
        for (auto s : strips)
            if (s.start.y > 6 && s.start.y < 14)
                expect(std::max(s.start.x, s.end.x) <= 8 + 1e-9 ||
                           std::min(s.start.x, s.end.x) >= 16 - 1e-9,
                       "Survey strip bridges hole");
        Pose a{{0, 0}, {1, 0}}, b{{15, 6}, {-1, 0}};
        auto connector = connect(a, b, o, [](auto &) { return true; }, {});
        expect(connector.has_value() && !connector->empty(), "No admissible test connector");
        expect(!connect(a, b, o, [](auto &) { return false; }, {}),
               "Rejected links must not fall back to straight");
        auto invalid = o;
        invalid.check_step_m = 100;
        must_fail([&] { Domain unused(polygon(), 4, invalid); }, "Invalid containment guard accepted");
        must_fail([&] { closed_route({}, a, o, [](auto &) { return true; }, {}); },
                  "Empty route accepted");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
