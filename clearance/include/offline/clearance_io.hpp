#pragma once

#include "offline/clearance.hpp"

#include <filesystem>
#include <string>

namespace offline::clearance {

// A planning_box_envelope equipment file reduced to what the level-box screen uses.
// Status is kept because the shipped boxes are provisional study dimensions.
struct EnvelopeFile {
    Envelope envelope;
    double height_m = 0.0;
    std::string id, status, reference_frame;
    int revision = 0;
};

// Reads config/shared/equipment/geometry/*.json (x forward, y starboard, z down;
// centre and size relative to the sensor reference). Throws std::runtime_error
// naming the file and field on any other kind, shape or value.
EnvelopeFile read_envelope(const std::filesystem::path &path);

} // namespace offline::clearance
