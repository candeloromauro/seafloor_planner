# T1: multibeam screen on supplied poses

This C++ replay asks whether a target DEM bin contains **at least one modeled first
hit** jointly meeting range, footprint and local sampling limits. It is not a count
of actual pings or a certification of coverage, accuracy, vehicle clearance or safety.

From the project root, with a prepared study directory in `$STUDY`:

```sh
./build/acquisition/t1_multibeam_screen \
  --grid "$STUDY/screen_grid.tif" --model "$STUDY/acoustic_model.json" \
  --stations "$STUDY/step_0.125/stations.csv" --output "$STUDY/replay.csv"
```

- **Grid:** projected north-up metre GeoTIFF with bands named `elevation_m`,
  `target_bin` and `supported_interpolation_rectangle`. The last mask marks
  the north-west sample of each admissible bilinear rectangle. Nodata and missing
  support stop a ray; they must not be bridged to reach a farther surface.
- **Stations:** ordered planar distance, ENU sonar origin, yaw CCW from east and
  forward payload pitch in radians, their derivatives per metre of planar travel,
  eligibility and leg kind. Supply derivative gaps as NaN, not zero. All positions
  must be in the grid's frame. The CLI consumes poses, not just XY waypoints:
  the Case 1 research adapter constructs the continuous slew-bounded schedule.
- **Model:** effective equiangular fan count and sector, along/across full angular
  widths, slant-range envelope, nominal 3-D speed and ping cadence, maximum major/minor
  footprint axes and along/across sample spacings. This adapter does not silently
  select values from the current hardware inventory. Study settings are not calibration.
- **Output:** one row per requested bin, including bins with no hit. Footprint axes
  use the singular values of the beam projected onto the local terrain tangent.
  Along spacing uses projected hit velocity / ping rate; across spacing checks the
  projected differential and actual adjacent beam centers. The best observation
  minimizes the **largest** limit ratio. A finite score <= 1 passes; a larger score
  fails the local screen. Infinite score means unknown, even when a hit was seen.
  `survey_score` excludes turns and transfers; `score` includes them on equal terms.

The [simplified boulder study](../../../Documents/ChatGPT%20sources/MBARI/docs/results/case1_simplified_t1_global/README.md)
contains the figure, gap inventory, comparison row, cross-language check and
reproduction commands (local research workspace only). The CLI itself has no Python dependency.
