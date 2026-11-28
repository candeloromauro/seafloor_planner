#pragma once
#include "offline/planar_route.hpp"
namespace offline::route {
struct Word {
    std::array<double, 3> amounts;
    std::string modes;
};
std::vector<Word> dubins_words(double alpha, double beta, double distance);
Link from_word(Pose from, Pose to, const Word &, double radius);
std::optional<Link> from_biarc(Pose from, Pose to, const RouteTuning &tuning);
} // namespace offline::route
