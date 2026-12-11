# Troubleshooting

Start with the command's error message and preserve the configuration, referenced
files and log. Configuration errors concern the input or an unsupported setup;
numerical failures can require a mesh or timestep study. A completed calculation
can still use an unsuitable physical model. The checks below address these cases
without replacing scientific validation.

## Executable or library is missing

An uninstalled source build is normally started as `build/src/icarion_main`.
The `icarion` alias is installed later. Check your installation with:

```bash
icarion --version
icarion --dump-build-info
icarion --check-deps
```

Information flags describe compiled capabilities; they do not audit every runtime
file. On Linux, a loader message about a missing shared library can be investigated
with `ldd` on the actual executable. Use dependencies compatible with the package
and operating system. A portable directory is not a universal static runtime.
On Windows, keep supplied DLLs with the binaries and follow the compiler-runtime
requirements for that asset. See [installation](installation.md) and
[packaging requirements](../docs/PACKAGING.md#runtime-dependencies-relocation-and-launchers).

## JSON, databases or overrides fail

From the source root, or an installed resource directory containing `schema/`:

```bash
icarion --validate-schema config.json
icarion --validate-config config.json
icarion --dry-run config.json
```

Schema validation checks the original JSON and needs Python/jsonschema. Runtime
validation loads typed settings and selected databases. `--validate-config` returns
before other normal CLI overrides; `--dry-run` checks that override path but stops
before physical setup and field loading. Neither certifies every later model or
artifact. See [CLI workflows](cli-reference.md).

Check syntax, required arrays, exact species IDs and supported selector names.
Field sections are `DC`, `RF` and `AC`. Database JSON paths resolve from the main
configuration directory; relative CLI database selections use the working directory.
For example, the supplied species database is `data/species_database_v1.json` in
the source/resources tree; choose the path relative to the relevant base.
Reaction products must exist in the selected species database. Database overrides
select those physical inputs before loading and output records the selected files.

Unknown `--set` keys warn and are ignored; unknown long options can also be ignored.
Check spelling and the printed settings. `--no-reactions` is applied after initial
loading, so it cannot bypass an invalid reaction database already required by that
configuration. Correct the input rather than relying on a late disable flag.
[Configuration](configuration.md) explains defaults, path bases and restrictions.

Paths containing spaces are supported by the schema argument-vector launcher.
Quote paths in your shell so each is one argument. If schema validation fails,
check the working directory's `schema/validator.py`, Python on PATH (`python3` on
Linux, `python` on Windows) and `jsonschema`. Full preprocessing can use
`ICARION_PYTHON`; that variable does not change the schema launcher's interpreter.

## A field file is missing, invalid or unsupported

Dry-run stops before field loading, so a later missing-file or artifact error is
possible after a successful dry-run. Verify the file path, format, units, coordinate
convention, grid/mesh and required provenance. An example installed without its
excluded generated HDF5 field needs that artifact generated or supplied separately.
See [FieldArray format](../docs/FIELD_ARRAY_FORMAT.md),
[native FEM artifacts](../docs/NATIVE_FEM_ARTIFACT.md) and
[FieldSolver](fieldsolver.md).

For Cartesian FieldArray data, `OutsideGrid` concerns the stored extent and
`InvalidMask` concerns unsupported interpolation support. Check the ion coordinates
and domain placement against valid field space. An ion starting outside supported
space is an input error even with the supported numerical absorb policy. Invalid
coordinates, corrupt field values and unrelated numerical failures must be diagnosed
as errors, not relabelled as absorption. Do not select the zero-field policy merely
to suppress an error; it changes the physical force outside supported space.
[Boundary conditions](boundary-conditions.md) gives the policy contracts and
supported combinations.

## FieldSolver or a model combination rejects

Full is required for field solving, geometry preprocessing, native FEM implementations
and FEM-reaction space charge. A Core-only rejection does not select substitute
physics. Geometry construction additionally needs its Python dependencies and,
on Linux, Gmsh's GL/GLU libraries. An existing supported mesh does not require Gmsh
for every solve. A missing child executable and a child returning an error are
different failures: check the command/path first, then the child's own diagnostic.

Check mesh/geometry units, electrode selection and boundary conditions before
changing tolerances. Poor conditioning, mesh resolution or a large P2 problem can
prevent convergence or exhaust resources. P2 includes vertex and edge degrees of
freedom. `numerics.maximum_dofs` and `numerics.maximum_matrix_bytes` can reject an
oversized P2 setup before unsafe allocation. Use mesh/refinement and timestep studies
for the intended observable; a coarser successful solve alone does not establish
accuracy. See [FieldSolver](fieldsolver.md).

Unsupported collision, boundary, integrator or space-charge combinations should
remain errors. Select a documented combination that represents your calculation;
do not bypass validation. [Collision models](collision-models.md),
[space charge](space-charge.md) and [configuration](configuration.md) define support.

## Output is large or incomplete

Full trajectories grow with particle count and stored states. Increase the requested
recording period `write_interval * dt_s`, shorten a diagnostic run, or choose
`output.trajectory_mode="minimal"` when final states suffice. A larger recording
period does not refine the integrator. A positive `write_interval` is required.

`--buffer-byte-cap BYTES` constrains the trajectory buffer, overrides JSON and
`--set output.buffer_byte_cap`, and records its enforced value. Zero disables it.
It does not reduce disk output or bound total process memory. A cap failure may
require fewer buffered states or a larger appropriate cap, not a changed physical
model. See [output files](output-files.md).

Minimal mode omits trajectory snapshots and writes compact final states. Missing
arrays in Full output can indicate failure before a flush. Check process status,
logs and `/metadata/completion/success`; an absent marker or 0 does not establish
completion. A value of 1 alone is not a full integrity proof because some final
writes can warn. Check the shapes and optional datasets required by your analysis.
Numeric species indices require their complete pool; a historical numeric-only file
without it cannot be mapped through the filtered initial species table.

## Ions disappear or results look unphysical

Check initial coordinates, cloud size, domain origin, field validity and timestep.
Numerical Cartesian absorption retains the last accepted state and step-start death
time; it does not localize a conductor impact. `field_boundary_status` codes describe
only those numerical losses, not every termination cause. Other geometry/contact
rules have separate contracts. Death time is not generally a scoring-plane arrival
time. See [boundaries](boundary-conditions.md) and [output interpretation](output-files.md).

For collision results, check species properties, gas conditions, model choice and
timestep convergence. GR-HSS needs resolved molecular geometries and one complete
vdW parameter set; HSS uses its species cross section. Deterministic drag and
stochastic scattering describe different aspects of motion. A smooth plot does not
establish that the chosen model predicts the intended measurement.

## OpenMP or CUDA behaves differently

Check compiled features and requested settings separately. OpenMP is detected at
build time; configuration controls its use, and `--threads` controls the available
thread count when compiled. Excess threads can increase overhead. Preserve seeds
and compare the observable, not just wall time.

CUDA support is experimental. A GPU request does not establish that a model ran on
a GPU or that that path is qualified. Some supported handlers fall back to CPU;
unsupported GPU space charge rejects. CUDA batch reaction counters remain incomplete
for batch events. Consult the model and release notes before interpreting counters
or performance. Developer build/debug procedures are in the separate
[technical troubleshooting guide](../docs/TROUBLESHOOTING.md).
