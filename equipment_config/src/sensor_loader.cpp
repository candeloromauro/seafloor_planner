#include "config_reader.hpp"

namespace offline::equipment::detail {
namespace {

Parameter<int> positive_integer(Context &c, Object &o, const char *key) {
    auto p = c.parameter<int>(o, key);
    if (p.value && *p.value <= 0)
        fail(o.path + "." + key, "must be a positive integer");
    return p;
}
void angular_range(const Interval &p, const std::string &field) {
    if (p.value && ((*p.value)[0] < -180 || (*p.value)[1] > 180))
        fail(field, "angles must lie within [-180,180] degrees");
}
Parameter<Vector3> nonnegative_vector(Context &c, Object &o, const char *key) {
    auto p = c.parameter<Vector3>(o, key);
    if (p.value)
        for (double v : *p.value)
            if (v < 0)
                fail(o.path + "." + key, "uncertainties must be nonnegative");
    return p;
}

Multibeam multibeam(Context &c, Object &o) {
    Multibeam p;
    p.frequency_khz = c.scalar(o, "frequency_khz", true);
    p.along_beamwidth_deg = c.scalar(o, "along_beamwidth_deg", true);
    p.across_beamwidth_deg = c.scalar(o, "across_beamwidth_deg", true);
    if ((p.along_beamwidth_deg.value && *p.along_beamwidth_deg.value > 180) ||
        (p.across_beamwidth_deg.value && *p.across_beamwidth_deg.value > 180))
        fail(o.path, "beamwidth cannot exceed 180 degrees");
    p.beam_count = positive_integer(c, o, "beam_count");
    p.sector_deg = c.interval(o, "sector_deg");
    angular_range(p.sector_deg, o.path + ".sector_deg");
    p.range_gate_m = c.interval(o, "range_gate_m", true);
    p.beam_distribution = c.parameter<std::string>(o, "beam_distribution");
    if (p.beam_distribution.value && *p.beam_distribution.value != "equiangular" &&
        *p.beam_distribution.value != "explicit")
        fail(o.path + ".beam_distribution", "supported descriptions are equiangular or explicit");
    p.beam_angles_deg = c.parameter<std::vector<double>>(o, "beam_angles_deg", true);
    if (p.beam_angles_deg.value) {
        if (p.beam_angles_deg.value->empty())
            fail(o.path, "explicit beam angles cannot be empty");
        if (p.beam_count.value &&
            p.beam_angles_deg.value->size() != static_cast<std::size_t>(*p.beam_count.value))
            fail(o.path, "beam count does not match explicit beam angles");
        for (double a : *p.beam_angles_deg.value)
            if (a < -180 || a > 180 ||
                (p.sector_deg.value &&
                 (a < (*p.sector_deg.value)[0] || a > (*p.sector_deg.value)[1])))
                fail(o.path + ".beam_angles_deg", "beam is outside the declared sector");
    }
    if (p.beam_distribution.value == std::optional<std::string>("explicit") &&
        p.beam_angles_deg.status == Status::not_applicable)
        fail(o.path, "explicit beam layout cannot mark angles not_applicable");
    p.ping_rate_hz = c.scalar(o, "ping_rate_hz", true);
    p.pulse_type = c.parameter<std::string>(o, "pulse_type");
    p.pulse_duration_us = c.scalar(o, "pulse_duration_us", true);
    p.bandwidth_khz = c.scalar(o, "bandwidth_khz", true);
    p.beamwidth_reference_sound_speed_mps =
        c.scalar(o, "beamwidth_reference_sound_speed_mps", true);
    p.range_sigma_m = c.scalar(o, "range_sigma_m");
    p.angle_sigma_deg = c.scalar(o, "angle_sigma_deg");
    p.return_validity_model = c.parameter<std::string>(o, "return_validity_model");
    return p;
}

Camera camera(Context &c, Object &o) {
    Camera p;
    p.image_size_px = c.parameter<std::array<int, 2>>(o, "image_size_px");
    if (p.image_size_px.value &&
        ((*p.image_size_px.value)[0] <= 0 || (*p.image_size_px.value)[1] <= 0))
        fail(o.path + ".image_size_px", "image width and height must be positive integers");
    p.intrinsics_fx_fy_cx_cy_px =
        c.parameter<std::array<double, 4>>(o, "intrinsics_fx_fy_cx_cy_px");
    if (p.intrinsics_fx_fy_cx_cy_px.value && ((*p.intrinsics_fx_fy_cx_cy_px.value)[0] <= 0 ||
                                              (*p.intrinsics_fx_fy_cx_cy_px.value)[1] <= 0))
        fail(o.path + ".intrinsics_fx_fy_cx_cy_px", "focal lengths must be positive");
    p.distortion_model = c.parameter<std::string>(o, "distortion_model");
    p.distortion_coefficients = c.parameter<std::vector<double>>(o, "distortion_coefficients");
    p.housing_model = c.parameter<std::string>(o, "housing_model");
    p.shutter_type = c.parameter<std::string>(o, "shutter_type");
    if (p.shutter_type.value && *p.shutter_type.value != "global" &&
        *p.shutter_type.value != "rolling")
        fail(o.path + ".shutter_type", "expected global or rolling");
    p.exposure_s = c.interval(o, "exposure_s", true);
    p.usable_range_m = c.interval(o, "usable_range_m", true);
    p.frame_rate_hz = c.scalar(o, "frame_rate_hz", true);
    p.readout_time_s = c.scalar(o, "readout_time_s");
    p.reprojection_sigma_px = c.scalar(o, "reprojection_sigma_px");
    return p;
}

Lidar lidar(Context &c, Object &o) {
    Lidar p;
    p.scan_pattern = c.parameter<std::string>(o, "scan_pattern");
    p.return_validity_model = c.parameter<std::string>(o, "return_validity_model");
    p.horizontal_sector_deg = c.interval(o, "horizontal_sector_deg");
    p.vertical_sector_deg = c.interval(o, "vertical_sector_deg");
    angular_range(p.horizontal_sector_deg, o.path + ".horizontal_sector_deg");
    angular_range(p.vertical_sector_deg, o.path + ".vertical_sector_deg");
    p.usable_range_m = c.interval(o, "usable_range_m", true);
    p.scan_rate_hz = c.scalar(o, "scan_rate_hz", true);
    p.sample_rate_hz = c.scalar(o, "sample_rate_hz", true);
    p.beam_divergence_deg = c.scalar(o, "beam_divergence_deg", true);
    p.initial_beam_diameter_m = c.scalar(o, "initial_beam_diameter_m", true);
    p.range_sigma_m = c.scalar(o, "range_sigma_m");
    p.angle_sigma_deg = c.scalar(o, "angle_sigma_deg");
    return p;
}

InertialNavigation ins(Context &c, Object &o) {
    InertialNavigation p;
    p.output_kind = c.parameter<std::string>(o, "output_kind");
    if (p.output_kind.value && *p.output_kind.value != "navigation_solution")
        fail(o.path + ".output_kind",
             "this profile describes a navigation solution, not raw IMU signals");
    p.uncertainty_model = c.parameter<std::string>(o, "uncertainty_model");
    p.update_rate_hz = c.scalar(o, "update_rate_hz", true);
    p.attitude_sigma_deg = nonnegative_vector(c, o, "attitude_sigma_deg");
    p.position_sigma_m = nonnegative_vector(c, o, "position_sigma_m");
    p.velocity_sigma_mps = nonnegative_vector(c, o, "velocity_sigma_mps");
    return p;
}

Dvl dvl(Context &c, Object &o) {
    Dvl p;
    p.beam_count = positive_integer(c, o, "beam_count");
    p.beam_tilt_angles_deg = c.parameter<std::vector<double>>(o, "beam_tilt_angles_deg");
    p.beam_azimuth_angles_deg = c.parameter<std::vector<double>>(o, "beam_azimuth_angles_deg");
    for (const auto *angles : {&p.beam_tilt_angles_deg, &p.beam_azimuth_angles_deg}) {
        if (!angles->value)
            continue;
        if (angles->value->empty() ||
            (p.beam_count.value &&
             angles->value->size() != static_cast<std::size_t>(*p.beam_count.value)))
            fail(o.path, "beam count does not match DVL angle array");
        for (double a : *angles->value)
            if (a < -180 || a > 180)
                fail(o.path, "DVL angles must lie within [-180,180]");
    }
    if (p.beam_tilt_angles_deg.value && p.beam_azimuth_angles_deg.value &&
        p.beam_tilt_angles_deg.value->size() != p.beam_azimuth_angles_deg.value->size())
        fail(o.path, "DVL beam angle array sizes differ");
    p.frequency_khz = c.scalar(o, "frequency_khz", true);
    p.update_rate_hz = c.scalar(o, "update_rate_hz", true);
    p.velocity_sigma_mps = c.scalar(o, "velocity_sigma_mps");
    p.bottom_track_range_m = c.interval(o, "bottom_track_range_m", true);
    p.bottom_lock_model = c.parameter<std::string>(o, "bottom_lock_model");
    return p;
}

Pressure pressure(Context &c, Object &o) {
    Pressure p;
    p.measurement_range_pa = c.interval(o, "measurement_range_pa", true);
    p.update_rate_hz = c.scalar(o, "update_rate_hz", true);
    p.pressure_sigma_pa = c.scalar(o, "pressure_sigma_pa");
    p.bias_pa = c.parameter<double>(o, "bias_pa"); // a bias may be signed
    p.drift_pa_per_hour = c.scalar(o, "drift_pa_per_hour");
    p.pressure_reference = c.parameter<std::string>(o, "pressure_reference");
    p.depth_conversion_model = c.parameter<std::string>(o, "depth_conversion_model");
    return p;
}

Ctd ctd(Context &c, Object &o) {
    Ctd p;
    p.temperature_range_c = c.interval(o, "temperature_range_c");
    p.conductivity_range_s_m = c.interval(o, "conductivity_range_s_m", true);
    p.pressure_range_pa = c.interval(o, "pressure_range_pa", true);
    p.update_rate_hz = c.scalar(o, "update_rate_hz", true);
    p.temperature_sigma_c = c.scalar(o, "temperature_sigma_c");
    p.conductivity_sigma_s_m = c.scalar(o, "conductivity_sigma_s_m");
    p.pressure_sigma_pa = c.scalar(o, "pressure_sigma_pa");
    p.sound_speed_model = c.parameter<std::string>(o, "sound_speed_model");
    return p;
}

Illumination illumination(Context &c, Object &o) {
    Illumination p;
    p.light_type = c.parameter<std::string>(o, "light_type");
    p.emission_model = c.parameter<std::string>(o, "emission_model");
    p.horizontal_sector_deg = c.interval(o, "horizontal_sector_deg");
    p.vertical_sector_deg = c.interval(o, "vertical_sector_deg");
    angular_range(p.horizontal_sector_deg, o.path + ".horizontal_sector_deg");
    angular_range(p.vertical_sector_deg, o.path + ".vertical_sector_deg");
    p.usable_range_m = c.interval(o, "usable_range_m", true);
    p.max_trigger_rate_hz = c.scalar(o, "max_trigger_rate_hz", true);
    p.recharge_time_s = c.scalar(o, "recharge_time_s");
    p.pulse_duration_s = c.scalar(o, "pulse_duration_s", true);
    p.energy_per_flash_j = c.scalar(o, "energy_per_flash_j");
    return p;
}

SensorParameters parameters(Context &c, Object &o, const std::string &type) {
    if (type == "multibeam")
        return multibeam(c, o);
    if (type == "camera")
        return camera(c, o);
    if (type == "lidar")
        return lidar(c, o);
    if (type == "inertial_navigation")
        return ins(c, o);
    if (type == "dvl")
        return dvl(c, o);
    if (type == "pressure")
        return pressure(c, o);
    if (type == "ctd")
        return ctd(c, o);
    if (type == "illumination")
        return illumination(c, o);
    fail(o.path, "unsupported sensor_type '" + type + "'; no generic fallback is permitted");
}
} // namespace

Sensor load_sensor(Context &c, const std::filesystem::path &file) {
    auto o = c.document(file);
    Sensor s;
    s.metadata = c.metadata(o, "sensor");
    s.sensor_type = text(o, "sensor_type");
    s.manufacturer = text(o, "manufacturer");
    s.model = text(o, "model");
    s.variant = c.parameter<std::string>(o, "variant");
    s.serial_number = c.parameter<std::string>(o, "serial_number");
    s.calibration_file = c.file_reference(o, "calibration_file", file);
    s.measurement_frame = frame(o.object("measurement_frame"));
    s.latency_s = c.scalar(o, "latency_s");
    // Positive offset means sensor timestamp + offset = the common mission time.
    s.time_offset_s = c.parameter<double>(o, "time_offset_s");
    std::set<std::string> ids;
    const auto modes = array(o.take("modes"), o.path + ".modes");
    if (modes.isEmpty() || modes.size() > 64)
        fail(o.path + ".modes", "expected 1 to 64 acquisition modes");
    for (qsizetype i = 0; i < modes.size(); ++i) {
        Object mode(modes[i], o.path + ".modes[" + std::to_string(i) + "]");
        SensorMode m;
        m.id = text(mode, "id");
        identifier(m.id, mode.path + ".id");
        if (!ids.insert(m.id).second)
            fail(mode.path + ".id", "repeated acquisition mode");
        auto settings = mode.object("parameters");
        m.parameters = parameters(c, settings, s.sensor_type);
        settings.finish();
        mode.finish();
        s.modes.push_back(std::move(m));
    }
    o.finish();
    return s;
}
} // namespace offline::equipment::detail
