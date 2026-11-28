# Equipment source review: 2026-11-12

Historical source-audit snapshot for revision 3. A subsequent same-day user
decision disables WiSSL, selects manufacturer-based camera geometry instead of
the heritage FOV, and authorizes nominal mounting and box envelopes without
measured calibration. See [DATA_REVIEW.md](DATA_REVIEW.md) and
[README.md](README.md) for the current study configuration; the source conflicts
and deferred calibration evidence below are preserved for traceability.

This supplements [DATA_REVIEW.md](DATA_REVIEW.md). Selected profiles are now
revision 3; unchanged revision-2 profiles remain valid. No schema, profile ID,
default-mode ID or public C++ API changed. No new value is marked `confirmed`.

## Evidence and handling

The supplied parameter summary is a useful source index, not independent
calibration evidence. Its distinction between documented, derived, assumed and
target values is preserved. The JSON schema has no `derived` status: a calculated
study value is `provisional`, with its derivation in `source`.

Local sources checked:

| ID | Source | Relevant location |
| --- | --- | --- |
| S1 | `/Users/mcandeloro/Desktop/T-Series Subsea_OpMan 12 (OM16226-12) .pdf` | Version 12, December 14, 2021; sections 6.2.6-6.2.8; Table 5, printed p.55 / physical PDF p.66 |
| S2 | `/Users/mcandeloro/Desktop/WiSSL Gen2 Design Review July 2023_R3.pdf` | Draft July 2023; physical pp.4, 6, 8-11, 25, 43, 66 |
| S3 | `terrain_following/input/20260722d1/0A_20260722d1_Notes.txt` | Instrument identities 67-70; cameras 177-264 and 584; sonar 598-622; scanner 644-648 |
| S4 | `terrain_following/input/20260722d1/platform/20260722ROVDocRicketts.plf` | MB-System processing platform file generated July 25, 2026 |
| S5 | `/Users/mcandeloro/.codex/attachments/7b408f3b-bc76-4983-a3c7-bbbe4ae090b5/Pasted text.txt` | User-supplied consolidated ROV-LASS / LASAUV parameter summary |
| S6 | `stonefish_sim/integration/ventana/GEOMETRY_AUDIT.md` | Adopted geometry, unresolved datums, mock dynamics and recorded joint-limit interpretation |
| S7 | `MBARI/docs/lasauv_design_20261029/evidence/K_source.pdf` | Heritage camera summaries, physical pp.2 and 4 |
| S8 | `terrain_following/output/20260722d1_seq57_upslope_nudge/OCEANIMAGING_SLEDCONTROLLER.csv` | 7,696 samples with logged software limits and recovery-rate setting |

Here `terrain_following` and `stonefish_sim` are under
`/Users/mcandeloro/python_projects`; `MBARI` is
`/Users/mcandeloro/Documents/ChatGPT sources/MBARI`.

S2 explicitly carries a confidential/proprietary notice. This review and the
source-linked profiles are for local research use. The supplied PDFs and raw
summary have not been copied into this repository or uploaded. Review permission
before publishing internal design information, excerpts or these local review
notes; a public manufacturer specification is not permission to publish a
separate internal document.

Source fingerprints (SHA256):

```text
S1 2963e8349faeea3ff7e3886ba2a619bbb2881c7f87d7264ab1ca43451bb4f799
S2 6501bb7259d51ba334e096c4a84a9167f5f95bb8e10c7cc510f7b2e1bbf60f8e
S3 5497bc5335c661c21a14f91e537e546fb90365435e4cad787d8352e67b704774
S4 1413152d5e473620747bc1c22a40775231ccbf6bedfc64a70c229a93fdee6b57
S5 0fc4bf9e912e8c6bb4f34089c834b0ca5f941749e161a5a14263284cbf50acc8
```

## What changed in the profiles

| Parameter | Stored value | Evidence and limit of the claim |
| --- | --- | --- |
| Camera identity / optics | Prosilica GX1920; 5 mm lens with corrective optics and dome | Documented in S3, not an underwater calibration or exact lens/port part number |
| Camera cadence | 0.44 Hz | Recorded checklist rate; used as a regularized study cadence, not a complete timestamp series |
| Camera image size | 1936 x 1456 | Nominal GX1920 full sensor; actual crop unverified |
| Camera effective FOV | 80 x 62 degrees via pinhole intrinsics | Provisional heritage-based approximation, not calibrated rays |
| WiSSL2 scan rate | 50 Hz | Documented checklist setting in S3 |
| WiSSL2 emitted pulse rate | 200,000/s | Derived from 4,000 pulses/rotation times 50 rotations/s; provisional full-rotation interpretation, not accepted soundings/s |
| Navigation identity | Exail Phins C7 in the Phinstasmic assembly | S3 and S4; 100 Hz output rate and uncertainty still provisional |
| DVL identity | Teledyne RDI Tasman 600 kHz class | S3; nominal 614.4 kHz center retained from manufacturer guide; 5 Hz study cadence unverified |
| ROV LASS angle interval | -13.6 to +90 degrees | Provisional study interval informed by S8 software settings, not measured mechanical stops |
| Multibeam source traceability | Existing 400 kHz, 1024 beams, 170 degrees, 5 Hz and 1 ms FM retained | S1 supports nominal geometry; S3 directly documents settings. Tracker can change pulse length |

The LASAUV installation intentionally shares these ROV-derived sensor modes for
a controlled comparison. This does not establish that LASAUV acquired data with
these instruments/settings. Its six controlled body axes and fixed payload stay
separate from the articulated four-controlled-axis ROV abstraction.

## Conflicts and quantities that must not be substituted

### Cameras

The [GX technical manual](https://www.alliedvision.com/assets/support/Camera-Documentation/Allied-Vision/Cameras/Prosilica-GX/Install/Prosilica_GX_TechMan.pdf),
printed p.54, specifies 1936 x 1456 for GX1920/GX1920C. S7 instead contains
1936 x 1436 on p.2 and 1935 x 1460 on p.4. We use the manufacturer's full sensor
size as `nominal`, not as proof of the mission's image dimensions. Image headers
or the saved acquisition ROI must resolve the crop. The
[GX1920 datasheet](https://www.alliedvision.com/assets/support/Camera-Documentation/Allied-Vision/Cameras/Prosilica-GX/Data-Sheets/Prosilica_GX_1920_DataSheet_en.pdf)
supports the nominal global shutter; it replaces the earlier GT-family reference.

S7 gives approximately 80 x 62 degrees on p.2 and 80 x 60 on p.4. The study
selects 80 x 62 and sets `fx = 1936/(2 tan 40deg)`,
`fy = 1456/(2 tan 31deg)`, with principal point `(967.5, 727.5)`.
Separate focal lengths fit the approximate FOVs; they do not establish calibrated
pixel aspect ratio. Zero distortion and the effective underwater pinhole remain
assumptions. Do not apply a second refraction correction to this proxy.

The copied master-camera recipe requests 0.5 Hz, but the actual checklist states
0.44 Hz. The recipe permits 1-8 ms automatic exposure with nominal value 4 ms;
the study retains a narrower 2-5 ms interval to contain its assumed 2 ms flash.
The 2-3 m focus setting is not a validated usable-range interval. Camera unit
IDs/serials occur in a copied historical recipe (left UID 127258 / 6039, right
UID 122327 / 6008), so installed serial numbers remain unknown. The 1.8 m heritage
strobe-to-camera distance is not a stereo baseline. Global shutter, trigger
latency and maximum frame rate do not establish electronic readout time or
end-to-end timestamp accuracy.

### WiSSL2

S2 is a design review, not an installed calibration. Its 350 kHz sampling goal,
90-degree design example and simulated data-path tests do not supersede the
later recorded 50 Hz / 4,000-pulse setting. The profile retains the approximately
120-degree seafloor-directed sector interpretation from the later MBARI author
abstract. Neither sector specifies the scanner's cone angle or phase law.

Design precision requirements (less than 3 mm range and 100 microradians angle)
do not state a statistical definition. They are not one-sigma errors, and angular
precision is not optical beam divergence. The profile keeps its explicitly
provisional uncertainty budget and leaves beam divergence/diameter and vertical
scan geometry unknown. Laser wavelength/source requirements are available in
S2 p.25 but are not needed by the present geometric-profile schema.

The checklist's range value of 20 is annotated as doubled by a reporting bug.
It must not become a 20 m operating-range claim. The existing 1-10 m study
interval is unchanged. S2's modeled longer-range result depends on water,
reflectance and incidence assumptions; it is not a guaranteed return range.

### Multibeam

The manual's 34/66 kHz receiver sample rates are not the transmitted FM sweep
bandwidth. Bandwidth remains unknown, so the review does not establish compressed
pulse resolution. Likewise, the stated 6 mm depth resolution is not calibrated
range standard deviation. The nominal 0.5-degree receive / 1-degree transmit
beamwidth reference remains separate from Table 5's 0.54-degree receive-center
simulation at 1440 m/s. The configured 170-degree sector is not a guaranteed
quality-qualified sector; section 6.2.8.3 describes steering broadening, including
twice the center width at a 60-degree steering angle.

The nominal 50 Hz maximum is not the recorded 5 Hz acquisition rate. The
1,000 microsecond setting is documented, but enabled pulse-length tracking means
it cannot be assumed constant for all pings without the acquisition record.

### Joint limits and uncertainty

S8 records -13.6/+90 degrees and `limits_springdegpersec=2` throughout the selected
sequence. The latter is a recovery setting, not maximum hydraulic slew. Retain
2 deg/s as the agreed study limit, with 1/2/5 deg/s sensitivity cases; acceleration
remains assumed. The recorded axle angle reaches about 91.67 degrees, further
warning against treating configured limits as guaranteed physical bounds. The
separate 65-degree controller cap and legacy 100-degree simulator cap do not
define the installed mechanical envelope.

No supplied source establishes calibrated covariance or installed timing errors.
Noiseless simulation, zero processing latency entries and hardware precision
targets must not replace a measured uncertainty budget.

## Mounting information recovered but not applied

S4 describes the Doc Ricketts processing platform. Its position axes are
starboard/forward/up; configuration axes are forward/starboard/down (FSD).
For positions only, `[x_FSD,y_FSD,z_FSD] = [y_source,x_source,-z_source]`.
This component conversion alone does not reconcile physical reference points.

| Source entry | Candidate position, metres FSD | Unresolved interpretation |
| --- | --- | --- |
| INS C7 | [0, 0, 0] | Physical datum and relation to the adopted pivot drawing |
| Pressure | [-0.041340, 0.192950, 0.027330] | Reference-point applicability to current installation |
| T50 offset 0 | [0.268770, -0.423000, 0.264840] | Identify transmit/receive array reference before selecting an acoustic origin |
| T50 offset 1 | [0.464170, -0.423000, 0.295830] | A single-origin model cannot faithfully represent both arrays |
| WiSSL2 | [0.576130, -0.423000, -0.027330] | Optical reference, scan axis and boresight convention |
| Camera offsets 0 and 1 | Both [-0.106901, -0.559430, 0.136561] | Duplicated processing positions do not establish a physical stereo baseline |

S4 also gives heading/roll/pitch corrections of [0.2, 0.05, -0.05] degrees for
both sonar offsets and [0, -1.63, 5.96] for WiSSL2. These are stored here in the
source convention, not silently interpreted as our sensor-to-LASS quaternions.
Its selected position/heading/roll-pitch/heave source is sensor 5 (VN-100), not
sensor 0 (C7). That selection and the zero-offset INS entries need interpretation
before treating the file as a complete current calibration.

S6 adopts INS-to-pivot [0.241755, 0.231050, -0.017292] m in moving LASS FSD
coordinates and a right-handed +Y pitch rotation. It explicitly warns that the
underlying drawing shows a legacy INS; applicability to the C7 reference is
unconfirmed. DVL/INS coincidence is assumed. Thus the equipment profiles retain
their declared virtual zero origins and illustrative 0.20 m stereo baseline.
No candidate measurement is lost, and none is presented as newly calibrated.

## Concept and simulator data kept separate

S5 provides useful LASAUV concept dimensions (3.048 x 1.422 x 0.610 m, excluding
appendages) and a preliminary 1872.4 kg dry mass. A box envelope is not displaced
volume or a collision mesh, and box-derived inertias are not identified dynamics.
These values are retained as concept evidence here, not converted into a
validated `hull_geometry_file` or `energy_model_file`.

The ROV simulator's small hull, two-actuator surge/heave model and mock LASS mass
do not replace the planning study's four controlled body axes. Likewise, assumed
LASAUV thruster limits, sensor placements and fixed payload do not establish an
as-built platform. The summary's inconsistent energy totals/idle powers require
reconciliation before connecting an energy evaluator. No new operational speed,
clearance, thrust or energy capability is inferred from those surrogate models.

## Next information to request

1. Current sensor/pivot CAD datum and boresights, separate sonar array origins,
   true camera baseline and a complete collision envelope for each vehicle.
2. A representative image pair with headers and underwater calibration; actual
   exposure/flash timestamps and current camera/lens/port identities.
3. WiSSL2 scan calibration/phase law, emitted-beam divergence/diameter and
   timestamped samples with accepted-return flags.
4. Sonar per-ping beam table, FM bandwidth/waveform, pulse duration and quality
   flags; measured water-column sound speed and installation calibration.
5. Navigation covariance/aiding configuration, synchronization residuals,
   calibrated LASS angle/zero, measured slew and coupled vehicle/control limits.

Both profiles still contain 29 missing parameter entries after this revision.
The decrease from 32 is not a readiness score: most physical geometry, uncertainty
and control limits are still explicit assumptions. Loader tests verify data
contracts only; they do not validate mapping products or operational safety.
