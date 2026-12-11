# Command-line reference

Use the simulation command to load a JSON configuration, check inputs and run ion
trajectories. A local CMake build produces `build/src/icarion_main`; installation
also provides `icarion` (`icarion.exe` on Windows). Adding `build/src` to `PATH`
alone exposes `icarion_main`, not an automatically created `icarion` alias.

```bash
icarion --help
icarion --version
icarion config.json
icarion --config config.json
```

Examples here assume a small valid `config.json` and its referenced files. Replace
`icarion` by the local build executable if using an uninstalled build. The
[configuration guide](CONFIG_GUIDE.md) defines physical settings and supported model
combinations. CLI acceptance does not establish physical accuracy or artifact validity.

## Options

The simulation CLI has options, not subcommands. A configuration path is required
except for help, version and the six information options below.

| Option | Argument and default | Behavior |
| --- | --- | --- |
| `--help`, `-h` | none | Print parser help and exit |
| `--version`, `-v` | none | Print software version, git description and compiled features, then exit |
| `--config` or positional argument | file | Select main JSON configuration |
| `--seed` | unsigned integer | Override simulation RNG seed; otherwise use configuration (default 42) |
| `--dry-run` | none | Follow normal input/override validation, then stop before physical setup |
| `--validate-config` | none | Load and validate typed configuration with database preselection; return before other normal overrides |
| `--no-reactions` | none | Disable runtime reactions after initial database loading |
| `--log-level` | `DEBUG`, `INFO`, `WARN`, `ERROR`; default `INFO` | Set logger threshold |
| `--verbose` | none | Set `DEBUG`, including when `--log-level` was also given |
| `--log-file` | file; absent by default | Send logger output to the named file; some direct stdout/stderr messages remain separate |
| `--log-format` | `text` or `json`; default `text` | Select logger format; it does not convert every direct print into JSON |
| `--output`, `-o` | file | Override trajectory filename |
| `--output-dir` | directory | Override output folder |
| `--buffer-byte-cap` | unsigned byte count | Set the runtime trajectory-buffer cap and snapshot value; overrides JSON and `--set`, with 0 disabling the cap |
| `--note` | text | Attach an inline annotation |
| `--note-file` | file | Read annotation bytes from a file in the working directory |
| `--set` | `KEY=VALUE`, repeatable | Apply a supported override key; not arbitrary JSON editing |
| `--threads` | positive integer | Set OpenMP maximum threads when compiled with OpenMP; otherwise warn |
| `--benchmark` | none | Enable profiling and print timing summary after successful run |
| `--profile` | none | Enable profiling |
| `--profile-output` | file | Export profiling after run; default `profile.json` when benchmark/profile enabled |

`--profile-output` alone does not enable profiling. A filename containing `.csv` selects CSV;
other names use JSON export, with `.json` appended when that substring is absent. Profiling flags do not replace numerical convergence
checks. `--threads` controls thread count, separately from the configuration's
OpenMP enable setting. A CUDA request still has to satisfy the supported model
contract; a CPU build or fallback is not proof of CUDA qualification.

`--note` and `--note-file` are mutually exclusive. Notes must be nonempty NUL-free
UTF-8 of at most 65,536 bytes. Their exact bytes and SHA-256 are stored separately
from physical configuration. CLI notes override a configured annotation.

```bash
icarion --seed 42 --output-dir ./results --output run.h5 config.json
icarion --note "Drift comparison at the selected timestep" config.json
icarion --note-file note.txt --dry-run config.json
icarion --verbose --log-file debug.log --dry-run config.json
icarion --log-level INFO --log-format json --dry-run config.json
icarion --threads 2 --benchmark config.json
icarion --profile --profile-output profile.csv config.json
```

## Validation and startup order

`--validate-schema` invokes `schema/validator.py` using `python3`, with `schema/`
located under the current working directory. It validates the original JSON
against schemas and does not apply runtime CLI overrides. The launcher passes an
argument vector without a shell, preserving script, schema and configuration paths
containing spaces. Python must be available on PATH (`python3` on Linux, `python`
on Windows). Run from the project root so its `schema/` directory can be found.
A missing interpreter/script or validator failure produces an error status.
JSON schema validation and runtime validation cover different constraints.

`--validate-config` loads typed settings, derives schedules and loads databases
using effective database overrides, then prints validation warnings/errors. It
returns before other `--set` options, dedicated output/seed/annotation/reaction
flags, ion generation and physical setup. When combined with `--dry-run`, this
earlier validation branch wins. For example, a bad interval supplied only through
`--set` is not checked by `--validate-config`; use `--dry-run` for that override path.

`--dry-run` follows normal database loading and supported overrides, recomputes
derived values, applies dedicated flags, validates and prints the simulation
summary. It stops before the FieldSolver preprocessing solve, snapshot writing,
ion generation, field loading and collision/SC setup. Neither check proves that
all physical artifacts or later model combinations are valid. Run a small actual
simulation before a large calculation.

```bash
icarion --validate-schema config.json
icarion --validate-config config.json
icarion --dry-run --set simulation.write_interval=2 config.json
```

Normal startup uses this precedence:

1. Load the original JSON, selecting database overrides before dependent data.
2. Apply other supported `--set` values and recompute derived settings.
3. Apply dedicated output, seed, annotation and reaction-disable flags.
4. Validate, then perform physical setup and run unless dry-run was requested.

`--no-reactions` cannot bypass an invalid reaction database that initial loading
already requires. Likewise, late non-database overrides do not repair an invalid
initial JSON schedule that prevents loading. In particular, use a positive interval
in the original configuration as well as in any override.

Help takes precedence over version; the information branch precedes validation.
If several information flags occur together, the first branch in executable order
wins: build info, HDF5 schema, config schema, collision models, integrators, dependencies.
Information flags also bypass normal parsing of configuration-dependent options.
Use one information action at a time.

## Supported override keys

The table lists every accepted key and alias. The value is parsed according to
the target setting; syntax `--set key=value` uses the first equals sign as separator.
Repeated occurrences of the same key keep the last value. Distinct keys are applied
in sorted-key order, not command-line order. Canonical database names consequently
win over `database.*` aliases. Unknown keys warn and are ignored. Unknown long CLI
options can also be silently accepted by the permissive parser, so a zero exit
status does not certify spelling or that an intended option took effect.

| Setting | Accepted keys | Value |
| --- | --- | --- |
| Base timestep | `simulation.dt_s`, `simulation.timestep` | seconds |
| Duration | `simulation.total_time_s`, `simulation.total_time` | seconds |
| Output interval | `simulation.write_interval` | positive integer steps |
| Seed | `simulation.rng_seed`, `simulation.seed` | unsigned integer |
| Integrator | `simulation.integrator` | `RK4`, `RK45`, `Boris` |
| RK45 absolute minimum | `simulation.rk45_min_step_s` | seconds |
| Execution switches | `simulation.enable_gpu`, `simulation.enable_openmp` | boolean |
| Collision model | `physics.collision_model` | supported selector; `EHSS` is the legacy alias for `GR-HSS` |
| Physics switches | `physics.enable_reactions`, `physics.enable_space_charge`, `physics.enable_space_charge_gpu`, `physics.enable_ou_thermalization` | boolean, subject to supported combinations |
| SC selector | `physics.space_charge_model` | `auto`, `direct`, `grid`, `gpu`, `fem_reaction`; unsupported GPU SC requests reject |
| Collision subcycling | `physics.collision_multi_event_mode` | boolean |
| Subcycle counts | `physics.collision_max_events_per_step`, `physics.collision_subcycles_per_step` | integer; first is a legacy minimum-subcycle name, not a physical event cap |
| IPM orientation | `physics.ipm_orientation_mode`, `physics.ipm_fixed_orientation_index` | `random`/`fixed`, integer index |
| IPM CSV prefixes | `physics.ipm_vrel_log_prefix`, `physics.ipm_momentum_log_prefix` | path prefix |
| Output folder | `output.folder` | path |
| Trajectory file | `output.trajectory_file`, `output.file` | filename/path |
| Output mode | `output.trajectory_mode` | `full` or `minimal` |
| Progress and FEM energy | `output.print_progress`, `output.space_charge_energy` | boolean; energy requires supported FEM configuration |
| Buffer cap | `output.buffer_byte_cap` | unsigned byte count; 0 disables |
| Deep collision mode | `output.deep_analysis.mode`, `output.deep_analysis_mode` | `off`, `summary`, `sampled_events`, `full_events` |
| Species database | `species_database`, `database.species` | selected input file |
| Reaction database | `reaction_database`, `database.reactions` | selected input file |

`physics.collision_time_centered` and `physics.collision_time_randomized` are
recognized removed keys and throw an error. Other JSON options, including arbitrary
domain indices, are not available through `--set`. Boolean values accept
`true/false`, `yes/no`, `on/off` and `1/0` without case sensitivity. Numeric parsing
uses the current C++ converters; do not rely on every malformed numeric suffix
being rejected. Runtime configuration validation still applies to parsed values.

```bash
icarion --dry-run --set simulation.dt_s=1e-8 --set simulation.write_interval=2 config.json
icarion --dry-run --set species_database=species_B.json config.json
icarion --set output.trajectory_mode=minimal --no-reactions config.json
icarion --set output.deep_analysis.mode=summary config.json
```

Database selection occurs before the existing species/reaction loaders run, so
selected reactions validate against selected species and output records those
selected files. Empty, missing and malformed selected database files reject.
CLI-relative database paths use the working directory independently of `path_base`.
JSON database paths resolve from the main configuration directory. Other project
paths retain their documented `path_base` rules; CLI output paths use the working
directory. See [path resolution](CONFIG_GUIDE.md#file-paths-and-portable-projects).

The adjacent `.config.json` and embedded configuration snapshot are partial overlays
of the original input, not a complete serialization of effective defaults and
runtime state. All supported `--set` values are recorded by their runtime assignments, and
dedicated output, seed, buffer-cap and reaction-disable flags are recorded with
their final precedence. CLI annotations remain separate metadata. Preserve the
exact command line, input files and output provenance; see
[HDF5 configuration metadata](HDF5_OUTPUT_STRUCTURE.md#original-inputs-and-effective-settings).

## Information options and other executables

These six options require no configuration and exit after printing:

```bash
icarion --dump-build-info
icarion --dump-hdf5-schema
icarion --dump-config-schema
icarion --list-collision-models
icarion --list-integrators
icarion --check-deps
```

Build information records features and compiler descriptions; dependency checking
prints compiled availability and does not audit all installed runtime files.
The built-in HDF5 schema text is a partial summary with legacy descriptions; the
[HDF5 reference](HDF5_OUTPUT_STRUCTURE.md) defines the actual current writer behavior.
The collision-model listing is also abbreviated; it omits
`InteractionPotentialModel`, which the runtime accepts. The integrator listing's
per-domain wording does not establish per-domain dispatch: select the production
integrator globally.

Full builds provide the standalone `fieldsolver` target. Collision tools are
`ccs_precompute`, `ehss_samples_precompute`, `ehss_offline_precompute` and
`interaction_potential_precompute`, under `build/src/` before installation.
Each has its own parser and format, separate from the simulation options.
In the current tools, `fieldsolver --help` returns 0; the four collision tools
print usage and return 1 for `--help`. Do not apply simulation exit-status rules
to these usage invocations.

```bash
fieldsolver --help
ccs_precompute --help
ehss_samples_precompute --help
ehss_offline_precompute --help
interaction_potential_precompute --help
```

See [standalone FieldSolver](../rtd/fieldsolver.md), the
[tool reference](../tools/README.md), [collision models](COLLISION_MODELS.md) and
[IPM precomputation](../rtd/ipm-precomputation.md) for complete tool workflows.
Strict GR-HSS version-2 tables, historical EHSS tables and IPM tables are different
formats. IPM's deliberate incomplete-checkpoint exit code 2 is specific to that
tool and is not a simulation success code.

## Exit status and analysis

The simulation returns 0 after a successful run or successful information/validation
operation, and 1 for handled argument, validation or runtime errors. OS signals and
unhandled failures can produce other process statuses. Profiling export and some
optional output operations report warnings without necessarily changing a successful
exit. Check logs and required HDF5 structures as well as the process status.

Run comparisons with explicit seeds and distinct output directories. Change one
physical or numerical parameter at a time, preserve the command line and assess
timestep convergence for the observable of interest. See
[the output guide](../rtd/output-files.md) before interpreting completion, losses or
reaction information.
