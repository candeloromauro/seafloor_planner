#pragma once

#include <array>
#include <filesystem>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace offline::equipment {

// Provenance is part of the data, not a comment that disappears after parsing.
// Unknown is never a zero value; not_applicable is an explicit schema choice.
enum class Status { confirmed, documented, nominal, provisional, unknown, not_applicable };
template <typename T> struct Parameter {
    std::optional<T> value;
    Status status = Status::unknown;
    std::string source;
};
using Range = std::array<double, 2>;
using Vector3 = std::array<double, 3>;
using Quaternion = std::array<double, 4>;
using Scalar = Parameter<double>;
using Interval = Parameter<Range>;
using Text = Parameter<std::string>;

struct Metadata {
    std::string id, name, kind, notes;
    int revision = 0;
    Status status = Status::unknown;
    std::vector<std::string> sources;
};
struct Frame {
    std::string id, origin, axes;
};
struct Transform {
    // Translation is the child's origin expressed in the parent frame.
    // The unit quaternion [w,x,y,z] rotates child components into the parent.
    Parameter<Vector3> translation_m;
    Parameter<Quaternion> rotation_wxyz;
};
struct AxisLimits {
    std::string axis; // surge/sway/heave in m; roll/pitch/yaw in degrees
    bool controlled = false;
    Interval position_limits, velocity_limits, acceleration_limits;
    Scalar tracking_tolerance; // deterministic study bound, not navigation sigma
};
struct Joint {
    Parameter<Vector3> axis_in_mount;
    Interval angle_limits_deg;
    Scalar max_rate_deg_s, max_acceleration_deg_s2;
};
struct Mounting {
    std::string type; // fixed or revolute
    Transform body_to_mount, mount_to_lass_zero;
    std::optional<Joint> joint;
};
struct Vehicle {
    Metadata metadata;
    Frame body_frame;
    Text hull_geometry_file, energy_model_file;
    std::vector<AxisLimits> axes;
    Parameter<bool> allow_sideways, allow_reverse, allow_turn_in_place;
    Scalar minimum_turn_radius_m, minimum_hull_clearance_m;
    Mounting mounting;
    std::string lass_file;
};

// Each acquisition mode has a type-specific structure. Consumers use std::get
// or std::visit instead of guessing whether a generic "FOV" means a sonar fan,
// a camera rectangle, or a laser scan. Units are explicit in the field names.
struct Multibeam {
    Scalar frequency_khz, along_beamwidth_deg, across_beamwidth_deg;
    Parameter<int> beam_count;
    Interval sector_deg, range_gate_m;
    Parameter<std::vector<double>> beam_angles_deg;
    Text beam_distribution, pulse_type;
    Scalar ping_rate_hz, pulse_duration_us, bandwidth_khz, beamwidth_reference_sound_speed_mps;
    Scalar range_sigma_m, angle_sigma_deg;
    Text return_validity_model;
};
struct Camera {
    Parameter<std::array<int, 2>> image_size_px;
    Parameter<std::array<double, 4>> intrinsics_fx_fy_cx_cy_px;
    Parameter<std::vector<double>> distortion_coefficients;
    Text distortion_model, housing_model, shutter_type;
    Interval exposure_s, usable_range_m;
    Scalar frame_rate_hz, readout_time_s, reprojection_sigma_px;
};
struct Lidar {
    Text scan_pattern, return_validity_model;
    Interval horizontal_sector_deg, vertical_sector_deg, usable_range_m;
    Scalar scan_rate_hz, sample_rate_hz, beam_divergence_deg, initial_beam_diameter_m;
    Scalar range_sigma_m, angle_sigma_deg;
};
struct InertialNavigation {
    Text output_kind, uncertainty_model;
    Scalar update_rate_hz;
    Parameter<Vector3> attitude_sigma_deg, position_sigma_m, velocity_sigma_mps;
};
struct Dvl {
    Parameter<int> beam_count;
    Parameter<std::vector<double>> beam_tilt_angles_deg, beam_azimuth_angles_deg;
    Scalar frequency_khz, update_rate_hz, velocity_sigma_mps;
    Interval bottom_track_range_m;
    Text bottom_lock_model;
};
struct Pressure {
    Interval measurement_range_pa;
    Scalar update_rate_hz, pressure_sigma_pa, bias_pa, drift_pa_per_hour;
    Text pressure_reference, depth_conversion_model;
};
struct Ctd {
    Interval temperature_range_c, conductivity_range_s_m, pressure_range_pa;
    Scalar update_rate_hz, temperature_sigma_c, conductivity_sigma_s_m, pressure_sigma_pa;
    Text sound_speed_model;
};
struct Illumination {
    Text light_type, emission_model;
    Interval horizontal_sector_deg, vertical_sector_deg, usable_range_m;
    Scalar max_trigger_rate_hz, recharge_time_s, pulse_duration_s, energy_per_flash_j;
};
using SensorParameters =
    std::variant<Multibeam, Camera, Lidar, InertialNavigation, Dvl, Pressure, Ctd, Illumination>;
struct SensorMode {
    std::string id;
    SensorParameters parameters;
};
struct Sensor {
    Metadata metadata;
    std::string sensor_type, manufacturer, model;
    Text variant, serial_number, calibration_file;
    Frame measurement_frame;
    Scalar latency_s, time_offset_s;
    std::vector<SensorMode> modes;
};
struct Instrument {
    std::string id, sensor_file, default_mode;
    bool enabled = true;
    Transform lass_to_sensor;
    Sensor sensor;
};
struct StereoPair {
    std::string id, left, right;
    Text calibration_file;
};
struct Payload {
    Metadata metadata;
    Frame reference_frame;
    Text envelope_geometry_file;
    std::vector<Instrument> instruments;
    std::vector<StereoPair> stereo_pairs;
    std::vector<std::array<std::string, 2>> camera_lights;
};
struct Diagnostic {
    std::string path, message;
    Status status;
};
struct SourceFile {
    std::string relative_path, sha256, json;
};
struct Equipment {
    Vehicle vehicle;
    Payload lass;
    std::vector<Diagnostic> diagnostics;
    // The original documents and hashes make this an exact load-time snapshot.
    // Future mission overrides must be recorded alongside, not replace these.
    std::vector<SourceFile> sources;
};

// References are resolved relative to the declaring file, inside equipment_root.
// On invalid structure, references or values, throws std::runtime_error with the
// filename and field. A successful load is NOT physical or mission validation.
Equipment load_equipment(const std::filesystem::path &equipment_root,
                         const std::filesystem::path &vehicle_file);
std::string format_summary(const Equipment &equipment);
std::string resolved_json(const Equipment &equipment);
const char *status_name(Status status);

} // namespace offline::equipment
