#include "offline/acoustic.hpp"
#include <iostream>
#include <stdexcept>
using namespace offline::acoustic;
void check(bool value, const char *why) {
    if (!value)
        throw std::runtime_error(why);
}
int main() {
    try {
        Grid g{20,
               20,
               0,
               20,
               1,
               -1,
               std::vector<double>(400, 0),
               std::vector<unsigned char>(400, 1),
               std::vector<unsigned char>(400, 1)};
        Vec p{10.25, 10.25, 3}, down{0, 0, -1};
        auto direct = first_hit(g, p, down, 10);
        check(direct.state == RayState::hit && std::abs(direct.range - 3) < 1e-10, "Flat nadir range");
        check(first_hit(g, p, down, 1).state == RayState::no_hit, "Range cap");
        check(first_hit(g, {p.x, p.y, -1}, down, 10).state == RayState::below, "Subsurface origin");
        auto holed = g;
        holed.rect[9 * 20 + 10] = 0;
        check(first_hit(holed, p, {.8, 0, -.6}, 10).state == RayState::unknown, "Ray must stop at hole");
        Model m{3, {-20, 20}, {1, .5}, {1, 10}, {.10, .05}, {.05, 2}, .2, 5};
        Station s{p, {1, 0, 0}, 0, 0, 0, 0, false};
        std::vector<Bin> bins(400);
        Screen(m).add(g, s, bins);
        const auto &v = bins[g.bin(p)].all;
        check(v.score <= 1 && std::abs(v.along - .04) < 1e-10 &&
                  std::abs(v.major - 3 * std::acos(-1.) / 180) < 1e-10,
              "Nadir sampling and footprint");
        check(!std::isfinite(bins[g.bin(p)].survey.score), "Transfer not survey");
        s.survey = true;
        s.dp_ds.z = missing;
        std::vector<Bin> unknown(400);
        Screen(m).add(g, s, unknown);
        check(unknown[g.bin(p)].seen && !std::isfinite(unknown[g.bin(p)].all.score),
              "No derivative, no credit");
        for (int i = 0; i < 20; ++i)
            for (int j = 0; j < 20; ++j)
                g.z[i * 20 + j] = .2 * (j + .5 - p.x);
        auto slope = first_hit(g, p, {.6, 0, -.8}, 10);
        check(slope.state == RayState::hit && std::abs(slope.range - 3 / .92) < 1e-8,
              "Sloping plane intersection");
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
