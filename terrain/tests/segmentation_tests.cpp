#include "offline/segmentation.hpp"
#include <algorithm>

#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>

namespace t = offline::terrain;
void require(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
void rejects(const std::function<void()>& function) {
    bool rejected = false;
    try { function(); } catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "Invalid segmentation input accepted");
}

void support_and_consensus() {
    t::Grid dem(9, 9, 0);
    dem(4, 4) = t::nodata;
    const auto mask = t::eroded_support(dem, 1);
    require(mask(1, 1) == 1 && mask(0, 1) == 0 && mask(3, 3) == 0 && mask(2, 2) == 1,
            "Square support erosion is incorrect");
    t::Labels labels(2, 3);
    labels.values = {1, 1, 1, 2, 2, 0};
    t::Grid policy(2, 3);
    policy.values = {1, 1, 0, 2, 3, 0};
    const auto result = t::superpixel_consensus(policy, labels, 0.5);
    require(result.values == std::vector<float>({1, 1, 0, 2, 2, 0}), "Consensus ties or nodata preservation incorrect");
    rejects([&] { (void)t::superpixel_consensus(policy, labels, t::nodata); });
    labels.values[0] = -1;
    rejects([&] { (void)t::superpixel_consensus(policy, labels, 0.5); });
}

void class_after_absorption() {
    // Two small Flat patches join before absorption. Their root wins by number
    // of nodes, but must inherit the much larger Steep neighbor's class.
    t::Labels labels(4, 8);
    t::Grid policy(4, 8), slope(4, 8, 0);
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 8; ++c) {
        labels(r, c) = c == 0 ? 1 : c == 1 ? 2 : 3;
        policy(r, c) = c < 2 ? 1 : 3;
    }
    t::MergeSettings settings;
    settings.min_area_m2 = 10;
    auto result = t::merge_superpixels(labels, policy, slope, 1, settings);
    require(result.classes.size() == 1 && result.classes.begin()->second == 3,
            "Merged class must reflect pre-merge area, not root node count");
    require(result.absorbed_small_regions == 1, "Small-component merge count");
    settings.min_area_m2 = 0;
    result = t::merge_superpixels(labels, policy, slope, 1, settings);
    require(result.classes.size() == 2, "Different classes merged without absorption");
    labels(0, 0) = 1000000000;
    result = t::merge_superpixels(labels, policy, slope, 1, settings);
    require(result.labels(0, 0) > 0, "Sparse large IDs must not require dense allocation");
    slope(0, 0) = t::nodata;
    rejects([&] { (void)t::merge_superpixels(labels, policy, slope, 1, settings); });
}

void slic_repeatability() {
    t::Grid dem(15, 17, -1200);
    dem(0, 0) = t::nodata;
    const auto features = t::extract_features(dem, 0.5, {});
    t::SegmentationSettings settings;
    const auto first = t::masked_slic(features, 0.5, settings);
    const auto second = t::masked_slic(features, 0.5, settings);
    require(first.values == second.values, "SLIC must be deterministic");
    for (std::size_t i = 0; i < first.values.size(); ++i)
        require((first.values[i] > 0) == std::isfinite(dem.values[i]), "SLIC support changed");
    settings.channels = {"slope", "slope"};
    rejects([&] { (void)t::masked_slic(features, 0.5, settings); });
}

void qualified_union_survives_graph_absorption() {
    t::Labels labels(2, 5);
    t::Grid policy(2, 5), slope(2, 5);
    t::MergeSettings s;
    s.area_cap_m2 = 1; // Isolate the small-region pass from the initial same-class joins.
    s.min_area_m2 = 4;
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 5; ++c) {
            labels(r, c) = c == 0 ? 1 : c == 1 ? 2 : 3;
            policy(r, c) = c < 2 ? 1 : 2;
            slope(r, c) = c == 0 ? 0 : .4f;
        }
    auto checked = [&](bool prejoined) {
        const auto result = t::merge_superpixels(labels, policy, slope, 1, s);
        require(result.absorbed_small_regions == (prejoined ? 0 : 1) && result.classes.size() == 2,
                "A qualified union was absorbed a second time");
        for (int r = 0; r < 2; ++r)
            for (int c = 0; c < 5; ++c)
                require(result.classes.at(result.labels(r, c)) == policy(r, c),
                        "Qualified Flat union was erased");
    };
    checked(false);
    for (int r = 0; r < 2; ++r)
        labels(r, 0) = 2;
    checked(true);
}

void detached_support() {
    t::Grid dem(100, 100);
    for (int r = 65; r < 95; ++r)
        for (int c = 65; c < 95; ++c)
            dem(r, c) = -100;
    t::SegmentationSettings s;
    auto run = [&] { return t::segment_terrain(dem, t::extract_features(dem, .5, {}), .5, {}, s); };
    const auto clean = run();
    dem(5, 5) = -100;
    const auto isolated = run();
    require(clean.support.values == isolated.support.values &&
                clean.policy_final.values == isolated.policy_final.values,
            "An irrelevant island changed the flat patch policy or its cropped support");
    require(isolated.slic(5, 5) > 0 && isolated.supported_slic(5, 5) == 0,
            "Detached cell must exist before crop only");
    s.border_crop_cells = 0;
    const auto uncropped = run();
    const int island_id = uncropped.supported_slic(5, 5);
    require(island_id > 0 &&
                std::count(uncropped.slic.values.begin(), uncropped.slic.values.end(), island_id) == 1,
            "Detached cell silently discarded or joined across nodata");
}

int main() {
    try {
        support_and_consensus(); class_after_absorption(); qualified_union_survives_graph_absorption();
        slic_repeatability(); detached_support();
        std::cout << "Segmentation invariants passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
