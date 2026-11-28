# Standalone-stage verification, 2026-11-17

Historical snapshot of the first standalone build. For the stages available today,
see the [planner guide](../planner_guide.md); the counts below belong to this run.

## Scope and ownership

The authoritative source is `/Users/mcandeloro/cpp_projects/seafloor_planner`.
It runs from single-band bathymetry to initial macroregions without Python.
Native raster preparation and optional physical-scale derivation were added
to close the upstream dependency gap. No final planning cleanup, knoll detector,
route generator, sensor evaluator or MB-System UI implementation is claimed.

The research checkout retains its active Python pipeline and comparison tools.
Its former C++ and equipment directories are archived under `legacy/`; local
compatibility symlinks point to this project. Old build trees are historical.
The manuscript, original data and unrelated worktree edits were left intact.
The compatibility links are local conveniences: publishing the research repo
alone does not publish this standalone source. No GitHub update was performed.

## Checks completed

- Clean Release build from the new location: 9/9 CTest targets passed.
- AddressSanitizer + UndefinedBehaviorSanitizer: 9/9 CTest targets passed.
  Leak detection was disabled on macOS; no leak-free claim is made.
- Existing research tests plus optional C++ comparison tests: 375 passed,
  with five existing Matplotlib deprecation warnings.
- The 61 optional comparison tests also passed against the sanitizer build.
- Full simplified Case 1/2/3 comparison: all exported discrete segmentation
  stages and macroregion classes match the Python reference exactly.
- Raw Case 1/2/3: native preparation and analysis completed; output checks
  verified support preservation, complete ownership on the cropped support,
  and consistency between region rasters and manifest classes.
- Source-envelope corner retention, source-side AOI masking, geographic
  projection, small-hole filling, invalid settings and allocation limits have
  native regression tests. Both vehicle profiles still load through the old
  compatibility paths, with missing/provisional values retained.

Build environment: AppleClang 21, Qt6 Core, GDAL 3.11.4. Release executable SHA256:
`0329cd993f98983523633bd7443cc9f726a69bd7316322b755473227a6c3f696`.

## Retained outputs

Results are in `output/verification_20261117/` (generated, ignored by Git).

| Input | Folder | Initial macroregions |
| --- | --- | ---: |
| Simplified boulder | `case1` | 25 |
| Simplified canyon | `case2` | 13 |
| Simplified vents | `case3` | 21 |
| Original Case 1 | `raw_case1` | 30 |
| Original Case 2 | `raw_case2` | 23 |
| Original Case 3 | `raw_case3` | 45 |

Simplified runs use the resolved reference analysis configuration unchanged.
Raw runs use the per-case preparation configuration and optional provisional
physical-scale example. These counts are not a controlled real-versus-synthetic
comparison, and they are not final planning-region counts. The raw runs filled
zero holes at the configured 1 m2 limit. Exact settings, input/AOI hashes and
intermediate rasters accompany every result.

`case*/segmentation_stages.png` are diagnostic views of native outputs drawn
by the optional Python reference tool, not by the native executable. They are
retained for convenience; Python is not required to generate the underlying
GeoTIFFs. `python_reference_comparison.json` records that separate verification.

## Scientific and implementation boundaries

The new GDAL resampling front end is an explicit method change, not a byte-for-
byte port of the former raster -> XYZ -> raster path. Exact parity is assessed
on common prepared DEMs. AOI polygons remain supplied study inputs; the loader
does not discover measured support or certify the source bathymetry.

The standalone project contains no Python files and no symlink back to the
research project. Only small fixtures are bundled. Loading external Case 2/3
raw grids for extra checks is an input-data choice, not a software dependency.
Fixtures are local study data; public redistribution rights need confirmation.

Next port: final region cleanup and summaries, with explicit ownership,
connectivity, area/lineability diagnostics and agreement tests against the same
Python inputs/settings. Keep knoll detection and routing as later bounded stages.
