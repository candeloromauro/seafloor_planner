#include "offline/terrain.hpp"
#include "../src/filters.hpp"

#include <cmath>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>

namespace t = offline::terrain;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

void rejects(const std::function<void()>& operation) {
    bool threw = false;
    try { operation(); } catch (const std::invalid_argument&) { threw = true; }
    require(threw, "Invalid input was accepted");
}

void test_nearest_fill() {
    std::mt19937 random(17);
    for (int trial = 0; trial < 40; ++trial) {
        t::Grid input(3 + trial % 7, 3 + trial % 11);
        input(0, 0) = 0;
        for (std::size_t i = 1; i < input.values.size(); ++i)
            if (random() % 4 == 0) input.values[i] = static_cast<float>(i);
        const auto filled = t::detail::fill_nearest(input);
        // Deliberately simple independent oracle. Source columns take priority
        // in exact-distance ties, followed by source rows.
        for (int row = 0; row < input.rows; ++row) {
            for (int col = 0; col < input.cols; ++col) {
                int distance = std::numeric_limits<int>::max();
                float expected = t::nodata;
                for (int c = 0; c < input.cols; ++c) {
                    for (int r = 0; r < input.rows; ++r) {
                        const int candidate = (r - row) * (r - row) + (c - col) * (c - col);
                        if (std::isfinite(input(r, c)) && candidate < distance) {
                            distance = candidate;
                            expected = input(r, c);
                        }
                    }
                }
                require(filled(row, col) == expected, "Nearest fill differs from exhaustive search");
            }
        }
    }
    rejects([] { (void)t::detail::fill_nearest(t::Grid(3, 3)); });
}

void test_features() {
    t::FeatureSettings settings;
    settings.smooth_sigma_cells = 0;
    t::Grid plane(35, 37);
    for (int row = 0; row < plane.rows; ++row)
        for (int col = 0; col < plane.cols; ++col)
            plane(row, col) = 0.1f * col - 0.2f * row;
    const auto features = t::extract_features(plane, 0.5, settings);
    require(std::abs(features.slope(17, 17) - std::atan(std::hypot(0.2, 0.4))) < 1e-6,
            "Plane slope is incorrect");
    require(std::abs(features.aspect(17, 17) - std::atan2(0.4, 0.2)) < 1e-6,
            "Aspect is not in north-up East/North coordinates");
    require(std::abs(features.vrm(17, 17)) < 2e-7, "Plane normals should have negligible dispersion");
    require(t::vrm_window_cells(5.5, 0.5) == 11, "Physical VRM scale conversion");
    require(t::vrm_window_cells(2.0, 0.5) == 3, "Odd-window tie should select smaller window");

    plane(8, 8) = t::nodata;
    plane(0, 0) = std::numeric_limits<float>::infinity();
    const auto masked = t::extract_features(plane, 0.5, settings);
    for (const t::Grid* grid : {&masked.smoothed_dem, &masked.slope, &masked.aspect,
                               &masked.k1, &masked.k2, &masked.vrm, &masked.bpi}) {
        require(std::isnan((*grid)(8, 8)) && std::isnan((*grid)(0, 0)), "Feature expanded support");
        require(std::isfinite((*grid)(8, 9)), "A hole contaminated adjacent supported cells");
    }
    rejects([&] { (void)t::extract_features(t::Grid(1, 3), 0.5, settings); });
    rejects([&] { (void)t::extract_features(plane, 0, settings); });
    settings.bpi_broad_scale_m = settings.bpi_local_scale_m;
    rejects([&] { (void)t::extract_features(plane, 0.5, settings); });
}

void test_policy() {
    t::Features features;
    features.slope = t::Grid(2, 3);
    features.vrm = t::Grid(2, 3, 0);
    features.bpi = t::Grid(2, 3, 0);
    const float radians = static_cast<float>(std::acos(-1.0) / 180);
    features.slope.values = {2 * radians, 8 * radians, 20 * radians, 4 * radians, 8 * radians, t::nodata};
    features.bpi.values = {10, 0, 10, 10, 0, 0};
    features.vrm.values[4] = 0.07f;
    t::PolicySettings settings;
    settings.bpi_sigma = 1;
    settings.mode_size_cells = 0;
    const auto policy = t::classify_policy(features, settings);
    require(policy.raw.values == std::vector<float>({1, 2, 3, 4, 3, 0}),
            "Policy priorities or nodata handling changed");
    features.bpi.values[3] = 1;
    settings.bpi_sigma = 1.00000002;
    require(t::classify_policy(features, settings).raw.values[3] == 4,
            "Scalar thresholds must round to float32 before comparison");
    t::Grid labels(3, 3);
    labels.values = {0, 1, 1, 0, 2, 1, 0, 0, 0};
    const auto filtered = t::policy_mode_filter(labels, 3);
    require(filtered(1, 1) == 1, "Mode did not select majority");
    for (std::size_t i = 0; i < labels.values.size(); ++i)
        if (labels.values[i] == 0) require(filtered.values[i] == 0, "Mode grew into nodata");
    rejects([&] { (void)t::policy_mode_filter(labels, -1); });
    labels(1, 1) = 1.5f;
    rejects([&] { (void)t::policy_mode_filter(labels, 3); });
    settings.slope_flat_deg = 30;
    rejects([&] { (void)t::classify_policy(features, settings); });
}

void test_metric_curvature() {
    t::FeatureSettings settings;
    for (float elevation : {-1200.0f, -100.0f, 0.0f}) {
        const auto features = t::extract_features(t::Grid(31, 33, elevation), 0.5, settings);
        for (const auto* grid : {&features.k1, &features.k2})
            for (float value : grid->values) require(value == 0, "Flat terrain gained edge curvature");
    }
    for (double cell : {0.25, 0.5, 1.0}) {
        t::Grid surface(81, 81);
        for (int row = 0; row < 81; ++row)
            for (int col = 0; col < 81; ++col) {
                const double x = (col - 40) * cell, y = (row - 40) * cell;
                surface(row, col) = static_cast<float>(0.125 * x*x + 0.0625 * y*y);
            }
        settings.smooth_sigma_cells = 0.5 / cell;
        const auto features = t::extract_features(surface, cell, settings);
        require(std::abs(features.k1(40, 40) - 0.25) < 1e-5, "Metric k1 changed with resolution");
        require(std::abs(features.k2(40, 40) - 0.125) < 1e-5, "Metric k2 changed with resolution");
        surface(40, 40) = t::nodata;
        const auto affected = t::curvature_boundary_affected(surface, cell, settings);
        require(std::isnan(affected(40, 40)) && affected(40, 41) == 1 && affected(0, 0) == 1,
                "Curvature boundary diagnostic mishandled support");
    }
}

int main() {
    try {
        test_nearest_fill();
        test_features();
        test_policy();
        test_metric_curvature();
        std::cout << "Passed: nearest fill, analytic terrain, support, units, policy and invalid inputs\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
