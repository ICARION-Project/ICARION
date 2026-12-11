# Contributing

Contributions can improve physical models, numerical methods, tests, validation
cases or documentation. Start from the component and scientific question affected
by the change. The project repository is linked in the [README](https://github.com/ICARION-Project/ICARION/blob/main/README.md).

## Obtain and build the source

Use a complete checkout or source archive for development. Follow
[installation](installation.md) for a CPU build and the
[developer guide](https://github.com/ICARION-Project/ICARION/blob/main/docs/DEVELOPERS_GUIDE.md#source-and-build-environment) for a build
with tests. Full is needed for field solving and native FEM; Core-only is sufficient
for the supported runtime subset. Use separate build directories for different
options. Python dependencies depend on whether the work concerns analysis,
validation, geometry or documentation.

The [architecture](architecture.md) introduces the scientific workflow. Its
[technical module map](https://github.com/ICARION-Project/ICARION/blob/main/docs/ARCHITECTURE.md#module-map) identifies configuration,
fields, forces, integration, lifecycle, output and analysis owners. Read the actual
interface and nearby tests before implementing a change. Factories are compiled
code rather than dynamically installed plugins.

## Report a reproducible issue

Open an issue in the project repository. Include the expected and observed behavior,
version/source identity, platform, compiler/build options, command, effective
configuration, seed, relevant log and a small input that reproduces the problem.
Identify required databases, geometry, mesh and field artifacts by path and hash,
and explain how to generate them if they are too large to attach. Include the
completion status and relevant HDF5 datasets for an output or analysis issue.
Remove private material before sharing files.

For a scientific discrepancy, state the physical assumptions, observable, units,
reference data and convergence checks. Separate a failed comparison from an
unsupported configuration or an unresolved experimental assumption. A small
analytical limiting case is often useful.

## Implement and test a change

Work on a local branch or fork and submit changes through a GitHub pull request.
An issue can be used to discuss the scope before substantial work; no separate
contributor agreement or additional mandatory review service is specified here.
The repository has pull-request-triggered FieldSolver checks and a separate
packaging workflow. Their existence does not imply that every subsystem or
scientific acceptance case runs automatically for every change.

Keep changes focused. Reuse existing configuration, field-status, species and
lifecycle authorities. Update typed settings, loaders, schemas, CLI snapshots and
validation together when an input changes. Review source-tree and installed
resource use when modifying paths or Python imports. Follow the
[developer guide](https://github.com/ICARION-Project/ICARION/blob/main/docs/DEVELOPERS_GUIDE.md#locate-and-extend-a-component) for the
actual force, collision, reaction and integration interfaces.

Add or update relevant tests and confirm that they are registered or explicitly
run. Use CTest discovery to check names; a source file alone is not a test run.
Describe which configurations were exercised, including serial/OpenMP or GPU
when the change affects them. Retain failure-path and compatibility checks.
[Validation](validation.md) is separate from build and regression testing.

Physical-model contributions should explain equations, assumptions, units,
parameter sources and validity range. Numerical changes need appropriate limiting,
conservation or convergence checks. Scientific validation cases should provide
traceable inputs, reference values, analysis definitions and stated tolerances,
with commands that reproduce the comparison. Do not silently relax acceptance
criteria after a failed result. Label exploratory results and missing evidence.

## Documentation and submission

Use `rtd/` for the introductory manual and `docs/` for detailed technical
references. Keep focused tool/example instructions beside their inputs. Link to
owning references instead of duplicating full option or format tables. State
supported configurations and numerical limitations directly. Follow
`.editorconfig`, `.clang-format` and nearby maintained code; format only the files
needed for the change. The developer guide describes targeted lint, documentation
builds, file-header and licensing conventions.

A pull request should describe the problem, resulting behavior, physical/numerical
assumptions, compatibility effects and relevant test commands/results. Include
source and input identities when scientific evidence depends on them. State any
unexecuted checks and why. Keep generated build products and large transient
outputs outside the source change. Repository licensing is described in
[LICENSE](https://github.com/ICARION-Project/ICARION/blob/main/LICENSE); preserve attribution and third-party notices.
