# Technical troubleshooting

Preserve the exact command, stdout/stderr, effective configuration, input artifacts
and source/executable identity before changing a calculation. The
[introductory troubleshooting page](../rtd/troubleshooting.md) covers first checks;
this reference explains implementation-specific diagnoses. A configuration that
runs successfully can still use an unsuitable model or unresolved timestep/mesh.

## Build graph and dependencies

Use `cmake --build` for the selected generator, not an assumed `make` executable.
A build cache belongs to one source/generator/toolchain/options combination; use a
new build directory for a different configuration rather than deleting evidence.
The declared CMake floor is 3.19 and host code requires C++20. Required imported
packages include jsoncpp, HDF5 C/C++, BLAS, OpenSSL and Threads; OpenMP is optional.
Tests additionally need Catch2 and the documented headers/Python dependencies.

```bash
cmake --build build --target icarion_main --parallel 2
build/src/icarion_main --dump-build-info
build/src/icarion_main --check-deps
```

Build information describes compiled settings, not every runtime file. Check the
actual target/profile and library loader. A Core-only build has no standalone
FieldSolver or native FEM/FEM-response implementation. CUDA compilation does not
establish device availability or physical qualification. See
[packaging](PACKAGING.md#build-requirements) for dependencies, platform and resource
layout instead of mixing unrelated system libraries into a package.

## Configuration, paths and databases

These commands have different scope:

```bash
build/src/icarion_main --validate-schema examples/ims/ims_basic.json
build/src/icarion_main --validate-config examples/ims/ims_basic.json
build/src/icarion_main --dry-run examples/ims/ims_basic.json
```

Schema validation checks the original JSON through Python/jsonschema. Runtime
validation loads typed settings and selected databases. The validate-config early
return does not apply every normal-run override; dry-run exercises the normal
configuration/override checks but stops before physical setup and field loading.
Neither proves a later artifact or physical model can initialize.

Use supported section/selector names and exact species IDs. Database selection
is applied before dependent physical data loads; relative database JSON and CLI
paths have their documented bases. `--no-reactions` cannot bypass a required invalid
database already loaded earlier. Unknown generic override keys warn and can be
ignored: inspect the effective snapshot and printed settings, not only exit status.
Validate finite timestep/duration and positive output interval; invalid schedules
are rejected before construction. See [configuration](CONFIG_GUIDE.md) and
[CLI overrides](CLI_USAGE.md).

A schema child-process launch error differs from a nonzero validator exit.
The launcher passes an argument vector, so quote a path in the shell as one argument;
do not construct shell strings inside configuration. Check interpreter, validator
location and dependency before treating it as invalid physics. Full preprocessing
can select a Python Geometry Builder independently of the schema launcher's Python.

## Field input, interpolation and termination

A field input error after successful dry-run is possible because dry-run does not
load fields. Check path base, artifact version, dimensions, coordinate/axis/storage
order, SI units, finite data, mask, mesh and required provenance. Cartesian HDF5
input exceptions are translated with file context; damaged files remain errors.
A native coefficient artifact is not a Cartesian FieldArray.

`OutsideGrid` means outside stored Cartesian extent; `InvalidMask` means required
interpolation support is invalid. Neither is by itself a physical conductor-contact
classification. The default `error` policy rejects failed samples. `zero` applies
only to OutsideGrid and is not a repair for mask/corrupt-data failures. Never change
to zero field merely to make a run finish.

Supported Cartesian `absorb` uses one non-TWIMS CPU RK4 absorbing domain, no space
charge/reactions/GPU and no native/RZ provider. Stage or weighted-endpoint failure
retains the last accepted position/velocity and records death at step start.
An invalid start is an error. Field-boundary codes distinguish outside grid from
masked support; do not reconstruct an exact crossing from those records. Native
physical contact uses a different geometry and connected-segment support contract.
See [FieldArray format](FIELD_ARRAY_FORMAT.md), [native artifacts](NATIVE_FEM_ARTIFACT.md)
and [boundaries](../rtd/boundary-conditions.md).

Check actual ion coordinates and the original physical geometry before moving
boundaries. Enlarging a domain, radius or field map can change axial field scaling,
confinement, losses and the scientific problem. There is no universal entrance-buffer
length or radius/length rule. If a changed geometry is physically justified, preserve
the intended fields and revalidate the changed model; do not hide real losses.

## FieldSolver and preprocessing

Full preprocessing can launch Geometry Builder and call the shared FieldSolver
runner. A failed geometry child process, invalid imported mesh, incompatible boundary
conditions and numerical nonconvergence are different failures. Retain generated
inputs and per-stage logs. Geometry building needs Gmsh; independent reference
comparisons have additional dependencies.

Inspect solver convergence status, residual definition/tolerance, iteration limit,
mesh quality and requested output support. Refining solve mesh and Cartesian export
grid are separate studies. Higher potential order still uses affine tetrahedral
geometry. Do not mark an unconverged solve or masked conductor nodes as usable to
satisfy a trajectory. See [FieldSolver](../rtd/fieldsolver.md) and [validation](../validation/README.md).

## Collisions, reactions and space charge

For collision setup inspect species/gas identity, pressure, temperature, number
density, units, geometry and precomputed-table compatibility. Event-rate cross
section, momentum-transfer cross section and projected area are different quantities.
A generic `1/(n sigma)` estimate cannot establish the implemented relative-velocity
hazard or transport precision for every model. Use the
[collision reference](COLLISION_MODELS.md) and configuration-specific convergence.

Strict GR-HSS requires compatible resolved rigid-site inputs or a version-2 table;
legacy EHSS utilities do not produce that strict table. IPM needs the matching
ion/gas/model/coverage artifact and completed precompute metadata. Changing physical
parameters, temperature coverage or sampling modes to bypass incompatibility is not
validation. Reaction products and neutral concentrations must match the selected
databases. Rate units/order/model and HDF5 legacy sentinels must be respected.

Runtime specular/diffuse/thermal reflection is rejected. Standalone action classes
are not supported production reflection trajectories. Space-charge auto selects
direct only below its threshold and otherwise requires explicit physical-model
selection; direct/free-space and grid/Dirichlet walls are different problems.
Runtime GPU SC, unsupported grid/FieldArray electrode coupling and inappropriate
FEM response combinations are rejected. Do not choose another backend merely to
bypass that physical contract. See [space charge](../rtd/space-charge.md).

## Numerical behavior and execution paths

Investigate timestep, mesh/interpolation, RF phase/frequency, magnetic rotation,
collision resolution and stochastic uncertainty for the actual observable.
No generic nanosecond timestep, fixed energy-error band or collision-count promise
is valid for every instrument. A kinetic moment with bulk drift differs from a
thermal temperature; sampled arrivals, occupancy and lifecycle survival differ.
Do not increase pressure, disable interactions or change a physical field to obtain
a nominal pass. A simpler control is a separate diagnosed model, not substitute evidence.

OpenMP availability, `enable_openmp`, thread count, synchronization, adaptive strategy,
batch eligibility and problem size affect scaling. `ctest -j` controls test-process
parallelism, not simulation threads. RK45 disables engine OpenMP. Absorbing per-ion
RK4 deliberately bypasses its usual batch path. Do not assume a speedup table or
change timestep before verifying convergence.

CUDA wrappers have separate provider/force/domain thresholds and fallback rules.
Non-grid/snapshot-only providers fall back to CPU; device field interpolation has
its own precision/support limits. The legacy engine initialization diagnostic
refers only to that path; selected factory wrappers keep their own dispatch rules. CPU reaction-counter correctness does not
include omitted CUDA batch statistics. See [GPU architecture](GPU_ARCHITECTURE.md).

## HDF5 output, buffering and completion

Check output-directory permissions, free space and the actual exception. Logger
files, OutputManager text progress and trajectory HDF5 are independent destinations.
A readable file, stdout result marker or log message is not successful completion.
Inspect `/metadata/completion/success`, final time/counts and per-ion state/death/
termination records. Minimal mode does not contain every full-history dataset.

`--buffer-byte-cap` and `output.buffer_byte_cap` are byte limits, with zero disabling
the cap. OutputManager can flush earlier but rejects a batch that exceeds the cap;
a cap below a required batch size cannot be satisfied by silently dropping samples.
Review output cadence, ion count, mode and available memory. Changing sampling can
affect observables and needs a stated reason. Compression or a smaller log level
does not repair invalid HDF5 data. See [output contracts](HDF5_OUTPUT_STRUCTURE.md).

## Python analysis and installed resources

A numeric species history needs its accompanying complete species pool. Filtered
`metadata/species/names` is not a numeric ID map. Shared readers reject malformed
indices/maps and support specified historical strings. Death at zero is recorded;
negative death means no recorded death. Explicit producer final records take
precedence where defined. TIMS's positive-death proxy is not detector elution and
its no-proxy count is not a surviving population.

Inspect the intended full/minimal datasets, cohort, clocks, sampling and analysis
arguments before treating an error or changed plot as physics. Do not clip indices,
guess species mappings or discard invalid records to obtain a result. Use the
[analysis guide](../analysis/README.md) and [validation interfaces](../validation/scripts/README.md).

Installed resources and complete source tools differ. Example HDF5 fields can be
excluded from packages and must be generated/supplied. Full-only tools, custom
prefixes and launchers have different path requirements. Use explicit resource paths
and writable output locations; installed analysis must not import source-only
validation. See [installed contents](PACKAGING.md#installed-contents).

For structured-log parsing failures retain the raw message and stderr. Logger
records are JSON-serialized, but redirected console output can also contain direct
plain messages. Parse the logger file when a JSON Lines stream is required; check
for truncation or damage rather than silently dropping records. See
[JSON logging](JSON_LOGGING.md); diagnostic records cannot replace HDF5 provenance
or strict validation evidence.
