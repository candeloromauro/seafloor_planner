# Equipment profiles

The [equipment files](../../config/shared/equipment/) describe hardware, not the mission the operator wants to run.
Vehicle choice resolves a LASS installation and its reusable instrument profiles.
Mission type, AOI, speed/standoff setpoints, required overlap, product quality,
budget and operator edits remain interface inputs. They are deliberately absent
from this equipment directory.

The [C++ loader](loader.md) resolves these files; the experimental MB-System
panel uses it to display the selected equipment. Loading a profile does not run
the planner, validate a mission or simulate the sensor it describes.

## File ownership

Paths below are relative to the equipment configuration directory.

| Files | Responsibility |
| --- | --- |
| `vehicles/rov_lass.json`, `vehicles/lasauv.json` | Body motion capabilities, limits, geometry references, and LASS mounting/articulation |
| `payloads/lass_rov.json`, `payloads/lass_lasauv.json` | Payload reference frame, installed instrument IDs, sensor references, placements and stereo/light associations |
| `sensors/*.json` | Instrument identity, calibration references, measurement frame, timing and type-specific acquisition modes |
| `auxiliary/illumination.json` | Strobe description, timing and emission assumptions; loaded by the same instrument reader |
| `geometry/*_assembly_box.json` | Assumed whole-vehicle boxes for a future collision evaluator; referenced by the vehicle profiles |

References are relative to the file that declares them, not the shell's working
directory. References must resolve inside this equipment directory. Thus a vehicle
uses `../payloads/lass_rov.json`, and that payload uses `../sensors/multibeam.json`.
All referenced profiles are validated, including disabled installed instruments.
The loader is intentionally limited to vehicle -> LASS -> instrument; there is no
recursive inheritance mechanism or implicit merging of profiles.

The two installations currently share the same sensor specifications for the
agreed same-payload comparison. This does not establish transferable calibration.
Create a distinct sensor profile if a physical unit has different calibration.
Two camera files are supplied so left/right intrinsics can differ; their stereo
baseline is derived from installation geometry, never specified a second time.
Current mapping scope is camera and multibeam. WiSSL is disabled in both payloads
but its reusable profile is kept. Consumers must honor `enabled`; supporting
navigation/light instruments do not automatically become mapping objectives.

## Reading and editing a parameter

JSON does not support comments. Each file therefore contains `notes`, `sources`,
and a source explanation beside each physical parameter. Read these before using
the value as a hardware capability.

```json
"max_rate_deg_s": {
  "value": 2.0,
  "status": "provisional",
  "source": "Agreed study assumption; installed actuator rate needs confirmation"
}
```

| Status | Meaning |
| --- | --- |
| `confirmed` | Explicitly confirmed for the installation; the source must identify the evidence |
| `documented` | Recorded in a note or specification; not necessarily verified in operation |
| `nominal` | Reference or manufacturer value; installed applicability still needs checking |
| `provisional` | Declared study assumption, not measured or approved capability |
| `unknown` | Must have `value: null`; never interpreted as zero or unlimited |
| `not_applicable` | Explicitly inapplicable, with `value: null`; allowed only in selected fields |

Do not mark values confirmed merely to remove warnings. A file-level status does
not override individual parameter statuses. Increase `revision` when updating a
profile. Keep `id` stable for the same profile identity and use unique JSON keys.
Unknown/misspelled fields, wrong types and inconsistent known values are errors.
Missing hardware information is a diagnostic, so incomplete configurations remain
inspectable. A future planner must check the specific values required by its task.

Revision 2 supplies nominal reference specifications and explicit **study**
values; selected profiles are at revisions 3/4 following source review and the
user's camera/multibeam-only nominal-planning decision.
See [DATA_REVIEW.md](DATA_REVIEW.md) for the current values and assumptions, and
[SOURCE_REVIEW_20261112.md](SOURCE_REVIEW_20261112.md) for evidence, conflicting
values and unapplied mounting candidates. No value has been promoted to confirmed.
The ROV retains the 2 m moving-turn radius, 1 m clearance and 2 deg/s LASS rate.
LASAUV is the fixed-payload six-DOF concept, not Dorado; its separately declared
2 m radius is a matched-study smoothing choice, not an inherited hardware limit.
Both installations now contain explicitly virtual coincident mounting references
and a 0.20 m camera baseline. These are not measured lever arms. Camera intrinsics
derive an ideal pinhole from the manufacturer pixel pitch and recorded 5 mm lens,
with assumed ideal dome optics. Installed calibration is not a prerequisite for
this nominal comparison. Serial/calibration references remain null; whole-assembly
box references replace missing CAD for the declared geometric study.

### Assumed collision boxes

Each box descriptor has `shape: box`, a body `reference_frame`, and provenance-
wrapped `center_m` and `size_xyz_m` in forward/starboard/down metres. These are
un-inflated assembly dimensions, not a point-clearance radius:

| Vehicle | Assumed length x width x height | Center relative to virtual sonar/body origin |
| --- | --- | --- |
| ROV-LASS | 4.0 x 2.5 x 3.0 m | [0, 0, -1.0] m |
| LASAUV | 3.2 x 1.6 x 1.0 m | [0, 0, -0.25] m |

`includes_payload_sweep: true` declares that the *assumed* entire payload motion
fits this assembly box. It is not evidence of actual articulated containment.
Use `vehicle.minimum_hull_clearance_m` as the only margin source. At the agreed
1 m margin, increase each half-extent by 1 m, so full dimensions become
6.0 x 4.5 x 5.0 m and 5.2 x 3.6 x 3.0 m respectively. Do not apply a second 1 m
clearance after inflation. The box and its offset center rotate with body pose;
independent ROV LASS tilt does not rotate the whole vehicle box. Sensor standoff
is separate from hull clearance.

The equipment loader currently checks that the referenced files exist; it does
not parse these descriptors into collision geometry or enforce them on routes.
The future collision evaluator must validate and snapshot them, transform the
box with the full attitude, and check the swept route against supported terrain.

The populated mode ID is `provisional_study`, except the preserved multibeam
`legacy_400khz` mode. Always resolve the installation's `default_mode`; do not
hardcode mode names in the interface.

## Geometry and motion conventions

The internal convention is documented here and in the C++ types, not in another
operator-maintained conventions file. Values carry units in their names, except
the repeated axis-limit fields whose units follow the axis:

- `surge`, `sway`, `heave`: body-axis velocities in m/s, accelerations in m/s2,
  and linear deterministic tracking tolerances in m. Spatial bounds belong to the
  mission, so these axes have no equipment `position_limits`.
- `roll`, `pitch`, `yaw`: attitude bounds/tolerances in degrees; velocity and
  acceleration bounds describe body angular rates in deg/s and deg/s2. These are
  not generally Euler-angle derivatives. Heading wraps; passive ROV roll/pitch
  still need bounded attitudes even though they are not commanded DOFs.
- Body and nominal LASS axes are forward/starboard/down. Sensors declare their
  own measurement frame (for example camera x-right/y-down/z-forward). Frame
  descriptions are human-readable conventions, not an automatic axes converter.
- Every transform's `translation_m` is the child's origin in parent coordinates.
  `rotation_wxyz` is a unit quaternion rotating child components into the parent.
  Unknown transforms remain absent in C++; no identity/zero transform is filled.
- `body_to_mount` defines the pivot reference. `mount_to_lass_zero` defines the
  LASS reference at zero joint angle. The joint axis is expressed in mount axes;
  its angle follows the right-hand rule. A fixed mount requires `joint: null`.
- For a revolute mounting the complete transform is
  `T_body_mount * T_joint(q) * T_mount_lass_zero * T_lass_sensor`.
  Applying the joint rotation to this chain moves offset sensor origins too.
  This module loads these data; it does not yet compute trajectories or poses.
- Minimum turn radius applies to moving **horizontal ground tracks** under the
  documented study envelope. It is not an angular-DOF limit. Heading need not
  follow velocity; hovering does not imply instantaneous reorientation.
- `tracking_tolerance` is a deterministic bound, while sensor fields named
  `sigma` are one-standard-deviation quantities. Neither is automatically a
  final product accuracy or a 95% confidence limit.

The map CRS and vertical reference must be supplied by the future mission adapter.
Scalar pressure/CTD instruments still need positions for lever-arm corrections;
their axes do not define a directional sensor footprint.

## Type-specific acquisition fields

The C++ `SensorParameters` variant selects one of the following structures. Every
listed field must exist; unconfirmed values use the parameter wrapper above.
Different acquisition modes are separate named entries in `modes`, and the LASS
chooses a `default_mode`. Mission overrides must select and record compatible
settings rather than quietly modifying a reusable equipment file.

| `sensor_type` | Mode parameters |
| --- | --- |
| `multibeam` | `frequency_khz`, `along_beamwidth_deg`, `across_beamwidth_deg`, `beam_count`, `sector_deg`, `range_gate_m`, `beam_distribution`, `beam_angles_deg`, `ping_rate_hz`, `pulse_type`, `pulse_duration_us`, `bandwidth_khz`, `beamwidth_reference_sound_speed_mps`, `range_sigma_m`, `angle_sigma_deg`, `return_validity_model` |
| `camera` | `image_size_px` [width,height], `intrinsics_fx_fy_cx_cy_px`, `distortion_model`, `distortion_coefficients`, `housing_model`, `shutter_type`, `exposure_s`, `usable_range_m`, `frame_rate_hz`, `readout_time_s`, `reprojection_sigma_px` |
| `lidar` | `scan_pattern`, `horizontal_sector_deg`, `vertical_sector_deg`, `usable_range_m`, `scan_rate_hz`, `sample_rate_hz`, `beam_divergence_deg`, `initial_beam_diameter_m`, `range_sigma_m`, `angle_sigma_deg`, `return_validity_model` |
| `inertial_navigation` | `output_kind`, `uncertainty_model`, `update_rate_hz`, `attitude_sigma_deg`, `position_sigma_m`, `velocity_sigma_mps`; vectors require a declared frame/model interpretation |
| `dvl` | `beam_count`, `beam_tilt_angles_deg`, `beam_azimuth_angles_deg`, `frequency_khz`, `update_rate_hz`, `velocity_sigma_mps`, `bottom_track_range_m`, `bottom_lock_model` |
| `pressure` | `measurement_range_pa`, `update_rate_hz`, `pressure_sigma_pa`, `bias_pa`, `drift_pa_per_hour`, `pressure_reference`, `depth_conversion_model` |
| `ctd` | `temperature_range_c`, `conductivity_range_s_m`, `pressure_range_pa`, `update_rate_hz`, `temperature_sigma_c`, `conductivity_sigma_s_m`, `pressure_sigma_pa`, `sound_speed_model` |
| `illumination` | `light_type`, `emission_model`, `horizontal_sector_deg`, `vertical_sector_deg`, `usable_range_m`, `max_trigger_rate_hz`, `recharge_time_s`, `pulse_duration_s`, `energy_per_flash_j` |

All instruments additionally describe `manufacturer`, `model`, `variant`,
`serial_number`, `calibration_file`, `measurement_frame`, `latency_s` and
`time_offset_s`. Common time is sensor timestamp plus the signed time offset.
The camera exposure reference (start/midpoint/end), scan timing, environment and
uncertainty-model details must be confirmed before an acquisition evaluator uses
the data. Model names are descriptions, not automatically implemented simulators.

Calibration/geometry/model-file values, when supplied, must reference existing
files inside this directory. Their existence is checked, not their scientific
contents. The resolved equipment record embeds and hashes the JSON profiles;
it does not embed calibration binaries or replace a future complete mission
manifest. No sensor accuracy, optical visibility, stereo reconstruction quality,
full-body safety or mission completion is certified by this loader.
