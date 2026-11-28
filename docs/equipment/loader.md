# C++ equipment configuration loader

A small C++17 library for the proposed vehicle selector and loaded-configuration
summary. It resolves vehicle -> LASS -> instrument files into ordinary C++ types,
validates their structure and declared values, and retains missing/provisional
information. It does not modify the current Python pipeline or MB-System UI.

See [equipment profile documentation](README.md) for file
ownership, parameters, units, status rules and physical-model limitations.

## Build and inspect

Requirements: a C++17 compiler, CMake >= 3.16 and Qt >= 6.2 Core. Qt's JSON parser
is used instead of a custom parser; no GUI initialization is necessary. Qt is
already a dependency of the experimental MB-System planning panel. No dependency
is downloaded by this build. If CMake cannot find Qt, set `CMAKE_PREFIX_PATH` to
the installed Qt prefix.

From the standalone project root:

```sh
cmake -S equipment_config -B build/equipment -DCMAKE_BUILD_TYPE=Debug
cmake --build build/equipment
ctest --test-dir build/equipment --output-on-failure

./build/equipment/equipment_inspect --root config/shared/equipment --vehicle vehicles/rov_lass.json
./build/equipment/equipment_inspect --root config/shared/equipment --vehicle vehicles/lasauv.json
```

Export a load-time record outside the equipment input directory:

```sh
./build/equipment/equipment_inspect --root config/shared/equipment \
  --vehicle vehicles/rov_lass.json --resolved /tmp/rov_equipment.json
```

Exit codes: `0` structurally valid (possibly incomplete), `1` invalid input or I/O
error, `2` unconfirmed entries when using `--require-confirmed`. The supplied
study profiles intentionally return `2` in strict mode. This mode is a provenance
gate, not an operational or mission validator. `--help` describes the CLI.

## Use from another C++ target

The public header has no Qt types. The implementation uses Qt Core, and CMake
propagates the required link dependency. From a parent CMake project:

```cmake
add_subdirectory(path/to/seafloor_planner/equipment_config equipment_config)
target_link_libraries(your_planner_target PRIVATE offline::equipment_config)
```

```cpp
#include <offline/equipment_config.hpp>

namespace eq = offline::equipment;

// Resolve into a new value before replacing the UI's previous configuration.
// Catch std::runtime_error at the UI boundary and keep the old state on failure.
auto candidate = eq::load_equipment(equipment_root, "vehicles/rov_lass.json");
auto summary = eq::format_summary(candidate);

for (const auto& installed : candidate.lass.instruments) {
    if (!installed.enabled) continue; // WiSSL is retained in inventory but disabled.
    for (const auto& mode : installed.sensor.modes) {
        if (mode.id != installed.default_mode) continue;
        if (const auto* sonar = std::get_if<eq::Multibeam>(&mode.parameters)) {
            // A future evaluator must explicitly require its needed parameters.
            // Do not use value_or(0) for unknown geometry or measurement limits.
            if (!sonar->ping_rate_hz.value) {
                // Report this missing acquisition setting to the operator.
                continue;
            }
            const double cadence_hz = *sonar->ping_rate_hz.value;
            (void)cadence_hz; // Pass to the acquisition evaluator when integrated.
        }
    }
}
```

`Equipment::diagnostics` contains field paths and provenance statuses for an
expandable warning list. `resolved_json()` supplies a structured summary, original
profile documents and their SHA256 hashes. It records default modes, not future
mission overrides. Loading succeeds only after the complete dependency graph is
valid; incomplete scientific knowledge remains explicitly represented.

The `geometry/*.json` files are nominal box-envelope descriptors referenced by
the vehicle profiles. Like other auxiliary geometry/calibration references, their
existence is checked, but their contents are not yet parsed into C++ geometry or
included in the profile-document snapshot. A collision evaluator must consume,
validate and snapshot these descriptors before claiming box-clearance checks.
No route collision code or public loader API is introduced by this data update.

## Source guide

Paths below are relative to the [loader source directory](../../equipment_config/).

- `include/offline/equipment_config.hpp`: public types and API; start here.
- `src/config_reader.hpp`: shared strict JSON and provenance readers.
- `src/config_loader.cpp`: dependency resolution, vehicles, mountings and LASS.
- `src/sensor_loader.cpp`: focused acquisition readers for each sensor type.
- `src/config_summary.cpp`: human-readable and JSON summaries for consumers.
- `src/main.cpp`: command-line example, error handling and record export.
- `tests/config_tests.cpp`: valid profiles and deliberately corrupted fixtures.

Each field is consumed explicitly; unknown keys are rejected to catch typos.
References are relative to their declaring file and cannot escape the equipment
root, including through symlinks. Profiles are bounded to 1 MiB, 64 instruments
per LASS, and 64 modes per instrument. The loader does not execute configuration
strings, import Python modules or open GUI applications.

The experimental panel uses this API for its vehicle selector and equipment
summary. The [integration reference](../related_work.md#interface-and-verification)
links its current build and behavior notes. For study values and the remaining
measurements, see the [equipment data review](DATA_REVIEW.md).
