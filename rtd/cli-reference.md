# Run ICARION from the command line

A simulation starts from a JSON configuration file. Use `icarion` after installation,
or replace it with `build/src/icarion_main` in a local build. The
[detailed CLI reference](../docs/CLI_USAGE.md) lists all options and supported override
keys. The [configuration guide](configuration.md) explains the physical inputs.

```bash
icarion --help
icarion --version
icarion config.json
```

## Check inputs before a run

Use both structural and runtime checks:

```bash
icarion --validate-schema config.json
icarion --validate-config config.json
icarion --dry-run config.json
```

`--validate-schema` checks the original JSON using Python and the `schema/` directory
in the working directory. Run it from the project root. The launcher preserves
paths containing spaces without invoking a shell; Python must be available on PATH.
See the detailed reference for platform interpreter names.

`--validate-config` loads typed configuration and databases and prints warnings or
errors. Database overrides are included, but other CLI overrides and dedicated flags
are not applied in this earlier branch. `--dry-run` follows the normal override
path, validates and stops before ion generation, field loading, collision setup or
any FieldSolver preprocessing solve. Use dry-run to check intended CLI changes.
Neither check establishes scientific accuracy or validates every later artifact
and model combination. Follow them with a small actual run.

## Keep comparisons reproducible

Set a seed and write each calculation to a separate directory:

```bash
icarion --seed 42 --output-dir ./results/comparison --output run.h5 config.json
```

The dedicated seed and output options take precedence over JSON and `--set` values.
Keep the exact command and referenced input files. The saved configuration snapshot
contains only implemented overlays, not every effective runtime setting or default.
See [output files](output-files.md) for provenance and completion checks.

Add human context with either `--note` or `--note-file`:

```bash
icarion --note "Reference drift calculation" config.json
icarion --note-file note.txt --dry-run config.json
```

CLI annotations override configured annotations. Note files resolve from the working
directory; notes are UTF-8 and limited to 65,536 bytes.

## Change supported settings

The CLI accepts a fixed list of override keys, rather than arbitrary JSON editing.
For example:

```bash
icarion --dry-run --set simulation.write_interval=2 config.json
icarion --dry-run --set species_database=species_B.json config.json
icarion --set output.trajectory_mode=minimal --no-reactions config.json
```

Species and reaction database selections take effect before physical data are
loaded. CLI-relative database paths use the working directory; JSON database paths
use the main configuration directory. Other supported overrides are applied later.
Unknown override keys warn and are ignored, and unknown CLI options can also be
ignored. Check spelling and the printed settings. Repeating the same key keeps the
last value; aliases have the precedence described in the complete reference.

A trajectory buffer cap can be supplied in JSON or with
`--set output.buffer_byte_cap=...`, or with `--buffer-byte-cap BYTES`. The dedicated
option overrides JSON and `--set`; its enforced value is also recorded in the
configuration snapshot. Zero disables the cap. This concerns the trajectory buffer,
not total memory.

## Logs and timing

```bash
icarion --verbose --log-file debug.log --dry-run config.json
icarion --threads 2 --benchmark config.json
icarion --profile --profile-output profile.csv config.json
```

`--verbose` selects DEBUG logging. `--log-format json` controls logger messages;
some direct output still uses text. `--threads` controls OpenMP thread count when
that feature was compiled. Timing depends on fields, collision model, output and
particle population; compare the observable as well as runtime.

For build information use `icarion --dump-build-info`. Other information flags and
the separate FieldSolver and collision precomputation tools are described in the
[detailed CLI reference](../docs/CLI_USAGE.md#information-options-and-other-executables).
Check the process exit status and output completion before analysis. Exit 0 also
covers successful validation or help, so it does not always mean a trajectory was run.
