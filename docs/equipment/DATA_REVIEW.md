# Equipment data review

Reviewed 2026-11-12. Applies to the current revision-2/revision-3/revision-4 set.
See [SOURCE_REVIEW_20261112.md](SOURCE_REVIEW_20261112.md) for the supplied-manual
review, exact local sources, conflicts and mounting candidates not yet applied.

These are **usable configuration examples for studies**, not deployment files.
The user authorized sensible provisional values where evidence is missing.
Each parameter retains its own value, status and source. Numbers selected for
the study remain `provisional`, even when plausible. No parameter is newly
`confirmed`. A successful loader run checks structure, not sensor performance,
full-body safety, implemented simulation models or mission acceptance.

## Scope and evidence

The comparison uses a four-controlled-DOF ROV with independent LASS pitch and
a six-controlled-DOF LASAUV with a fixed LASS. Both use the **same current sensor
suite**, not Dorado equipment and not the proposed future Voyis camera package.
The interface still owns mission speed/standoff, task, AOI, product requirements
and budget. Equipment envelopes below are not those mission setpoints.

### Current study scope: camera and multibeam

Following the user's scope decision, WiSSL is disabled in both installations.
Its profile is retained for later reuse; its missing calibration and scan fields
are not prerequisites for the present camera/multibeam study. Navigation and
illumination stay as supporting inventory, not separate mapping objectives.

The goal is **nominal offline path comparison**, not reconstruction of an already
recorded survey or certification of a deployed vehicle. The sonar origin, stereo
baseline, boresights and vehicle envelope can therefore be explicit assumptions.
Measured calibration is deferred rather than treated as a blocker. Its importance
depends on the claim being evaluated:

| Needed now | Can be assumed now | Needed to validate installed performance later |
| --- | --- | --- |
| Camera image dimensions, lens geometry, cadence and exposure | Nominal pinhole and ideal dome; 0.20 m baseline; declared illumination | Underwater calibration, actual baseline and timestamps; reconstruction residuals |
| Sonar fan, beamwidth, ping rate and range | Effective acoustic origin, nominal sound speed and geometric footprint | Array/boresight calibration, waveform/bandwidth, water column and sounding errors |
| Vehicle/payload DOFs, bounds and terrain geometry | Box envelope, 1 m margin, ideal tracking or stated error bounds | Actual swept geometry, tracking, actuator and navigation characterization |

Nominal coverage, overlap, incidence, projected pixel size, geometric acoustic
footprint, route length and nominal time can be compared under those assumptions.
These are not achieved reconstruction accuracy, empirically qualified sounding
quality, validated energy consumption or operational safety. In particular,
missing FM bandwidth need not block angular-footprint evaluation, but it prevents
claiming a validated compressed-pulse resolution. Do not mark an unavailable
product-accuracy check as passed or silently relax existing mission thresholds.

Keep shared sensor assumptions fixed across planners/vehicles. A small later
sensitivity study on FOV, pointing and tracking bounds is more relevant at this
stage than collecting every calibration parameter. Physical limits such as
turning radius, pitch and slew remain part of the planner even when provisional.

Existing local records checked:

- [Journal manuscript, target vehicles](../journal_manuscript/sections/02_survey_platforms.tex):
  vehicle models and instrument inventory.
- `MBARI/docs/profiles/rov_lass_multibeam.json`, revision 5: recorded T50 settings
  and agreed ROV study limits. It preserves note references and the original
  note's SHA256. The earlier Desktop/Sensors file remains unavailable, but the
  original July 22 notes and processing platform were recovered under
  `terrain_following/input/20260722d1/` and checked directly for revision 3.
- `MBARI/docs/profiles/rov_lass_study_geometry.json`: previously agreed virtual
  zero-offset point geometry. This is not installation metrology.
- `MBARI/docs/lasauv_design_20261029/working/sensors_notes.txt` and
  `parameter_register.txt`: source-linked concept requirements. They are not
  performance measurements. In particular, 0.35 versus 0.5 m/s vertical motion
  remains unresolved, and an axis-unspecified 22 deg/s value was not applied to
  all rotational axes.
- Supplied T-Series operating manual and WiSSL2 design review: nominal geometry
  and design requirements, not installed calibration. The new source review
  separates these from the July 22 recorded operating settings.

Here `MBARI` means `/Users/mcandeloro/Documents/ChatGPT sources/MBARI`.
Local conceptual source material remains local; no publication/upload was made.

## Manufacturer and author references

All links checked on the review date. Exact installed applicability still needs
confirmation; a manufacturer's nominal maximum is not an achieved mission rate.

| Reference | What it supports | What it does not establish |
| --- | --- | --- |
| [Teledyne T50-S leaflet](https://www.teledynemarine.com/en-us/products/SiteAssets/RESON/SeaBat%20T50-S%20Product%20Leaflet.pdf) | 400 kHz reference, 1 degree along/0.5 degree across nominal unsteered widths, up to 1024 beams and 170-degree equiangular sector | Installed variant, FM bandwidth, calibrated uncertainty, usable returns throughout that sector |
| [Allied Vision GX1920 datasheet](https://www.alliedvision.com/assets/support/Camera-Documentation/Allied-Vision/Cameras/Prosilica-GX/Data-Sheets/Prosilica_GX_1920_DataSheet_en.pdf) | GX1920 reference dimensions 1936 x 1456 and global shutter; family identified in July 22 notes | Actual acquisition crop, calibrated lens/FOV, underwater calibration or achieved trigger rate |
| [MBARI OCEANS 2026 abstract TuBP.67](https://controls.papercept.net/conferences/conferences/OCEANS26B/program/OCEANS26B_ContentListWeb_2.html) | WiSSL2 single-head circular-disk scan, approximately 120-degree seafloor-directed sector, approximately 10 m range in moderately clear water; 3D at Depth is part of Kraken Robotics | Cone angle, scan timing, beam size or guaranteed returns |
| [Exail Phins Subsea datasheet](https://www.exail.com/media-file/104/exail-datasheet-phins-subsea.pdf) | Earlier generic reference for aiding-dependent performance definitions | Not C7-specific evidence. July 22 notes identify C7; actual output rate and covariance still unconfirmed |
| [Teledyne Tasman guide, April 2026](https://www.teledynemarine.com/en-us/support/SiteAssets/RDI/Manuals%20and%20Guides/Tasman/Tasman_DVL_Guide.pdf) | 600 kHz class uses 614.4 kHz, four 30-degree beams; nominal 0.15-100 m bottom altitude, excluding XRT | Beam numbering/alignment, actual ping cadence or bottom-lock probability on slopes |
| [Paroscientific Series 8000](https://paroscientific.com/pdf/D50_Series_8000.pdf) | Selected 7000 m-class reference has 68.9 MPa absolute full scale | Installed model/range, full-vehicle depth rating or calibrated depth accuracy |
| [Sea-Bird SBE 49 datasheet](https://www.seabird.com/hubfs/Product%20Assets/SBE%2049/Datasheets/SBE_49DS53May25.pdf?hsLang=en) | Reference temperature/conductivity range and 16 Hz sampling | Actual LASS CTD identity. SBE 49 is only a replaceable example |
| [OIS 3831 datasheet](https://www.oceanimagingsystems.com/docs/3831A_Strobe_Data_Sheet.pdf) | Reference strobe family with power-dependent recycle time | Current installed light model/count, emission pattern, flash duration or electrical energy |

## Vehicle study envelope

All entries in this table are provisional; these independent-axis bounds do not
model coupled thrust, hydrodynamics, tether forces, vehicle balance or currents.
Angular velocity/acceleration means body angular rates, not Euler derivatives.

| Parameter | ROV-LASS | LASAUV |
| --- | --- | --- |
| Controlled body axes | Surge, sway, heave, yaw | All six |
| Surge velocity | -0.50 to +0.50 m/s | -0.50 to +0.50 m/s |
| Sway velocity | -0.25 to +0.25 m/s | -0.50 to +0.50 m/s |
| Heave velocity | -0.20 to +0.20 m/s | -0.35 to +0.35 m/s |
| Linear acceleration, each axis | +/-0.05 m/s2 | +/-0.05 m/s2 |
| Body roll envelope | +/-10 degrees, passive | +/-30 degrees, controlled |
| Body pitch envelope | +/-10 degrees, passive | +/-60 degrees, controlled |
| Roll/pitch rates; accelerations | +/-2 deg/s; +/-1 deg/s2, disturbance limits | +/-2 deg/s; +/-1 deg/s2 |
| Yaw rate; acceleration | +/-10 deg/s; +/-5 deg/s2 | Same |
| Deterministic body-axis tracking errors | 0.25/0.25/0.30 m; 2/2/3 degrees | Same matched-study bounds |
| Moving horizontal turn radius | 2 m | 2 m matched-study smoothing choice |
| Hull/payload clearance requirement | 1 m around the assumed assembly box; checker not yet connected | Same |
| LASS joint | -13.6 to +90 degrees study interval, 2 deg/s, 1 deg/s2 | No joint; fixed payload |

Reverse, lateral motion and turn-in-place are declared study capabilities, not
proof of controllability. All moving segments still need radius checks. When
heading follows the tangent, speed/radius must also respect the yaw-rate bound:
at 0.5 m/s and 2 m radius it is about 14.3 deg/s, above the chosen 10 deg/s. A
planner must slow down or use a wider turn, not assume the radius alone suffices.
The LASAUV pitch envelope does not guarantee vertical-wall inspection.
The ROV angle interval follows recorded software limits, not certified mechanical
stops. The logged 2 deg/s spring-recovery setting does not establish maximum slew;
the same numerical study limit remains provisional.

Useful later sensitivity cases: translational/rate limits at 0.5x/1x/2x the
study values; LASS slew 1/2/5 deg/s; LASAUV pitch bounds +/-30/45/60 degrees.
These are proposed experiments, not additional confirmed modes.

## Sensor study modes

| Instrument | Populated settings | Qualification |
| --- | --- | --- |
| Multibeam | 400 kHz, 1024 equiangular beams, +/-85 degrees, 5 Hz, 1000 us FM, 1-10 m gate | Recorded legacy settings; 0.01 m range sigma and 0.05-degree angle sigma are new sensitivity assumptions. FM bandwidth remains unknown |
| Each camera | GX1920; nominal 1936 x 1456 at 4.54 um square pixels; recorded 5 mm lens; derived 82.63 x 66.93-degree pinhole FOV; recorded 0.44 Hz, 2-5 ms exposure, 2-5 m viewing interval | Manufacturer sensor specification plus an identified installation note, not the conflicting heritage-slide FOV. Ideal centered-dome optics and zero distortion assumed; no measured underwater calibration |
| WiSSL2 (disabled) | Existing documented/derived settings retained for future use | No lidar mapping objective or lidar-calibration prerequisite in this study |
| Phins C7 navigation output | 100 Hz; attitude sigma 0.05/0.05/0.10 degrees; position sigma 0.25/0.25/0.10 m ENU; velocity sigma 0.005 m/s per axis | Identity documented; cadence and one-epoch diagonal sensitivity budget assumed, not a trajectory covariance or measured accuracy |
| Tasman 600 kHz class | Four beams, 30-degree tilt, 614.4 kHz, 5 Hz, 0.005 m/s velocity sigma | Identity documented; cadence, azimuth ordering and sigma assumed. Range field stores flat-bottom central-axis altitude, not beam slant range |
| Digiquartz reference | Absolute 0-68.9 MPa, 10 Hz, 1000 Pa sigma, zero nominal bias, 100 Pa/h drift allowance | Rate/noise/bias/drift are study choices; pressure is not directly bathymetric depth |
| CTD reference | -5 to 35 degC, 0-9 S/m, provisional 0-70 MPa, 16 Hz | Installed model unconfirmed. Sigma 0.005 degC, 0.001 S/m and 50 kPa are sensitivity choices, not vendor-accuracy conversions |
| Effective illumination | 90 x 70-degree angular envelope, 2-5 m, 2 ms flash, 2 s recycle, maximum 0.5 Hz, 250 J electrical per aggregate flash | Timing/geometry/energy proxy, not a calibrated number of physical lights or radiometric model |

Sensor uncertainty is not product accuracy. Do not add independent DVL and
pressure errors to an INS solution that already includes their aiding. Nor may
a constant one-epoch sigma be reduced by treating densely sampled observations
as independent. Temporal correlation, biases, water conditions and calibration
must be addressed by the evaluator. Textual model descriptions in these files
are contracts for future implementation, not executable models.

## Virtual mounting and timing

All non-camera sensor origins, the virtual body reference, the payload reference
and the ROV pivot coincide in this study. Their zero-angle axes are aligned.
This preserves the earlier explicit point-geometry convention; it does not
claim the real ROV pivot is at its sonar or INS. Actual lever-arm calibration
remains missing even though the configuration contains numeric proxy transforms.

The cameras lie at [0,-0.10,0] and [0,+0.10,0] m in LASS coordinates. Their
0.20 m baseline is illustrative, not measured and not adopted as evidence from
the future Voyis proposal. Quaternion [sqrt(0.5),0,0,sqrt(0.5)] maps optical
x-right to LASS starboard, optical y-down to LASS aft, and the optical axis to
LASS down. This avoids the wrong identity rotation between different conventions.

Both installations share that geometry intentionally for nominal comparison.
Measured replacements are needed to validate installed lever-arm effects or
actual stereo reconstruction, not to run the assumed geometry. Whole-assembly
boxes are configured for later clearance checking; their dimensions, placement
and one-time 1 m inflation are described in README.md. Quaternion composition
is also specified there; the loader does not compute posed sensors or collisions.
The July 22 platform file now supplies candidate offsets, but its datum/attitude
conventions, duplicated camera positions and separate sonar array origins need
reconciliation. The source review preserves those candidates without mixing them
into the virtual geometry.

All clock offsets and additional delivery latency are explicitly zero in an
ideal acquisition-clock study. They are not synchronization measurements. Camera
timestamps refer to exposure midpoint in the intended evaluator; navigation must
be evaluated at that time. Flash centers must coincide with both exposures.
Sonar/scanner transmit/receive timing and sound-travel time are not made zero by
the additional-latency assumption. Electronic camera readout time remains unknown.

## Deferred installed-system validation

The following remain valuable for deployment or validation against actual survey
products. They do not block the declared nominal camera/multibeam comparison:

1. **Installed identities and settings:** T50 variant, configured FM bandwidth,
   actual ping times/beam tables; current GX1920 units, exact lens, active crop and
   underwater port; actual CTD, pressure and light variants.
2. **Calibration and geometry:** body/INS/pivot datums; every lever arm and
   boresight, stereo baseline/intrinsics/distortion, LASS zero/axis/angle encoder;
   complete posed hull, payload, lights and appendage envelopes.
3. **WiSSL2 scan definition:** cone angle, phase law, accepted sector, achieved
   timing/return counts, time tags, beam diameter/divergence and range/angular
   calibration. The 50 Hz/200 kHz study mode alone does not define sampling on terrain.
4. **Acquisition timing and uncertainty:** trigger/exposure/flash alignment,
   latency/clock logs, camera readout, real INS covariance/drift/aiding,
   sounding validity/quality and water-column sound speed.
5. **Vehicle feasibility:** verified per-axis limits and coupled control envelope,
   current/tether restrictions, allowable inclination, tracking and actuator
   response. Geometry plus a 1 m scalar clearance is not safety certification.
6. **Energy:** connect an identified vehicle model and measure state-dependent
   payload consumption. The 250 J effective flash is not a mission energy model.

The CLI currently reports **28 missing parameter entries per vehicle**, mostly
serial/calibration/file references plus the acquisition fields intentionally
left unknown. Many populated values still need confirmation; a lower missing
count is not a readiness score. Use `equipment_inspect --resolved FILE` for the exact
field-by-field status list and profile source hashes. The count includes disabled
WiSSL and optional installed-calibration fields, not just task requirements.
Strict mode must still reject these
profiles as unconfirmed (`--require-confirmed` returns exit status 2).

Do not tune uncertain values merely to make a mission pass. For the next study,
hold the shared sensor assumptions fixed across vehicles, report sensitivity,
and state which product checks cannot yet be evaluated.
