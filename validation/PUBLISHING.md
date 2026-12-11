# Publishing validation results (without large `.h5` files)

Goal: publish scientifically useful validation evidence (report + plots + logs) while keeping the repository lightweight and results reproducible.

## Recommended policy

Keep in git:
- Validation report: `validation/VALIDATION_REPORT_v1.0.0.md`
- Curated plots (PNG/SVG) referenced by the report
- Curated summary logs/tables (TXT/CSV/JSON)
- Reproducibility metadata and configs **used for the run** (small JSON)

Do **not** keep in git:
- Large simulation artifacts (especially `*.h5`)

## Why nested folders happen

Many configs use a relative output like:

```json
{"output": {"folder": "validation/results/..."}}
```

If `icarion_main` is launched with a working directory inside `validation/`, that relative path becomes `validation/validation/results/...`.
The suite runners fix this by invoking `icarion_main` from the **repo root**.

## Reproducible runs

Use a new, unused run directory for each invocation. The repaired suite runners
reject existing run directories; instrument and performance `--baseline-output`
are disabled to protect historical evidence. Previously these options could
write into the versioned baseline. Use `--run-dir` instead, and retain the
configuration snapshots, process logs and explicit analysis status when
exporting results. Execution-only reports must not be published as physical
validation passes.

The performance and space-charge configuration generators now require
`--output-dir NEW_DIRECTORY` and do not generate files when imported. Their
legacy geometry migration is incomplete; generated files require schema and
effective-parameter review before use. This interface change prevents implicit
overwrites of checked-in configurations and historical output directories.

The thermalization generator also requires a new `--output-dir`. Its 90 generated
configs pass the current schema and use the current-tree species database.
The effective HSS/strict-GRHSS input-equivalence trace and sample identities are
recorded in `audits/v1.2/B1_MIGRATION_REPORT.md`. This is not a claim of historical
legacy-EHSS reproduction. The mandatory embedding-cap contract now passes its
real E2E check; see `audits/v1.2/B1_FINAL_SCOPE.md` for scoped campaign coverage.

Reaction, thermalization and instrument runners invoke the existing analyzers.
Retain their JSON summaries and per-case process diagnostics. Counts distinguish
execution, readable output and analysis where implemented; a diagnostic
`ANALYSIS_PASS` is not `PHYSICAL_VALIDATION_PASS`. The default instrument and
thermalization selections are checked against the B1 inventory for missing
configurations. Custom directories define custom selections, not full-suite
coverage. See `audits/v1.2/B1_REPAIR_STATUS.md` for remaining limitations.

Standalone reaction plotting now requires `--output-dir NEW_DIRECTORY`; it
reads the supplied scenario directory without writing beside historical HDF5
inputs. Existing figure directories are rejected.

Gas-mixture mobility and adaptive space-charge parity accept `--icarion-bin`
and `--output-dir`. Their output directories must be new. Adaptive parity is
an integrator comparison, not an independent physical reference.

Run suites with a stable run id:

```bash
./validation/scripts/run_physics_suite.sh --run-id v1.0.0_physics
./validation/scripts/run_instrument_suite.sh --run-id v1.0.0_instruments
./validation/scripts/performance/run_performance_suite.sh --run-id v1.0.0_performance
```

Each run writes a `manifest.json` into the run directory with:
- git commit + dirty flag
- command line
- run id + run directory

## Export a git-friendly bundle

To publish a run without `.h5`, export it:

```bash
./validation/scripts/export_run_bundle.sh \
  --run-dir validation/runs/v1.0.0_physics \
  --out-dir validation/published/v1.0.0.0_physics
```

This copies:
- `manifest.json`
- `logs/`
- `figures/`
- JSON config snapshots found under `results/`

but excludes `*.h5`.

## Suggested published layout (in git)

Create a curated, versioned bundle under `validation/published/` and reference *only* those artifacts from the report.

Recommended naming:

```
validation/published/
`-- v1.0.0/
    |-- physics/
    |-- instruments/
    `-- performance/
```

Each bundle should contain (small files only):
- `manifest.json` (git commit, command line, run id)
- `README.md` (human summary + how to reproduce)
- `logs/` (key text outputs)
- `figures/` (PNGs/SVGs referenced by the report)
- `configs/` (snapshotted JSON configs used for the run, when available)

Example export:

```bash
./validation/scripts/export_run_bundle.sh \
  --run-dir validation/runs/v1.0.0_physics \
  --out-dir validation/published/v1.0.0.0/physics
```

Then update `validation/VALIDATION_REPORT_v1.0.0.md` to link to:
- `validation/published/v1.0.0.0/physics/figures/...`
- `validation/published/v1.0.0.0/physics/logs/...`

This keeps the report stable and avoids linking to transient `validation/runs/...` paths.

## Tips

- Prefer generators + parameter grids over checking in thousands of configs.
- For publication-grade runs, snapshot the exact configs used (the suite runners and some validators already do this for sensitive cases like space charge / reactions).
