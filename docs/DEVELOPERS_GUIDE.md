# Developer guide

Start with the [architecture](ARCHITECTURE.md) for component ownership and the
[contributing page](../rtd/contributing.md) for issues and pull requests. This guide
covers work in a complete source checkout. Runtime packages contain selected
resources and executables, not a complete development tree.

## Source and build environment

The repository linked in the [README](../README.md) contains `src/`, `tests/`,
`validation/`, `analysis/`, `tools/`, `schema/`, `data/`, `examples/`, `cmake/`,
`packaging/`, `docs/` and `rtd/`. There is no separately installed public C++ SDK
contract. `icarion_core` is the internal static library shared by application and
test targets.

Host compilation requires C++20 and CMake 3.19 or later. Required CMake dependencies
include jsoncpp >= 1.9, HDF5 C/C++ >= 1.10, Threads, BLAS and OpenSSL Crypto.
cxxopts and spdlog use installed packages or pinned FetchContent fallbacks.
OpenMP >= 4.5 is optional. Tests require Catch2 >= 3; an instrument test also uses
nlohmann-json headers. Use [the packaging reference](PACKAGING.md#build-requirements)
for installation details and platform limitations.

Python tools have separate requirements for analysis, geometry construction,
validation and documentation. Current checks use Python 3.12; the Windows workflow
selects 3.11. This is not a declared universal minimum for every script. A basic C++
trajectory run does not require Python. Gmsh is required by the Geometry Builder;
CUDA/cuFFT are needed only for experimental CUDA builds. Host C++20 and the CUDA
translation units' configured C++17 standard are separate settings.

From the source root, configure a CPU development build:

```bash
cmake -S . -B build-dev -DCMAKE_BUILD_TYPE=Debug -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_TESTS=ON
cmake --build build-dev --target icarion_main --parallel 2
```

Tests are enabled by default, but building `icarion_main` alone does not build the
test executables. Use a separate directory for Core-only:

```bash
cmake -S . -B build-core-dev -DCMAKE_BUILD_TYPE=Debug -DUSE_GPU_ACCEL=OFF -DICARION_BUILD_CORE_ONLY=ON -DICARION_BUILD_TESTS=ON
cmake --build build-core-dev --target icarion_main --parallel 2
```

Full is the default. It includes field-solving/native FEM code and the standalone
`fieldsolver` target. Core-only omits that target, native FEM/FEM-reaction features
and Full-only preprocessing. It can use supported analytical and external Cartesian
fields. Both build graphs declare `icarion_main`, `icarion_core`, `ccs_precompute`,
`ehss_samples_precompute`, `ehss_offline_precompute` and
`interaction_potential_precompute`. Installation also supplies the `icarion`
command alias. See [packaging](PACKAGING.md) for complete target/install/resource
rules rather than assuming every declared target was built in a local directory.

## Locate and extend a component

Use the [module map](ARCHITECTURE.md#module-map) and inspect the nearest production
implementation and its registered tests before editing. Factories are compiled
code. Adding a source file does not register a model name or make its configuration
valid. Some CMake source groups use globbing; rerun configuration after adding a
file and check the generated target/discovery graph.

| Change | Interfaces and wiring to inspect |
| --- | --- |
| Deterministic force | `IForce`, `ForceState`, `ForceContext`, `ForceRegistry` and `src/main/setup/PhysicsSetup.cpp`. Implement the actual `compute` and `compute_soa` contracts. Trial-stage evaluations must read the supplied state. |
| Stochastic collision | `ICollisionHandler`, `IonCollisionData`, `CollisionHandlerFactory`, physics enum conversion and setup. Supply the environment and per-ion RNG through the existing interface. Keep event counting, rate definitions and precompute provenance consistent. |
| Reaction | `IReactionHandler`, `IonReactionData`, `ReactionHandlerFactory`, `StochasticReactionHandler`, reaction loader and rate models. Preserve species-pool indices, rate units and parallel statistics semantics. |
| Field or geometry | `IFieldModel`, `IFieldProvider`, `IDomainGeometry`, `DomainManager` and setup. Decide coordinate, support, timing and contact contracts explicitly. Numerical field support is not conductor geometry. |
| Numerical strategy | `IIntegrationStrategy`, `IntegrationStrategyFactory`, RK4/RK45/Boris implementations and `SimulationEngineIntegration.cpp`. Inspect per-ion time use, optional batch hooks, adaptive state, rollback, lifecycle and synchronized space-charge stages. |
| Space charge | `ISpaceChargeModel`, `SpaceChargeModelFactory`, force registry and engine stage-refresh paths. A different electrostatic boundary condition is a physical-model change. |
| FieldSolver backend | `IFieldSolverBackend`, public/prepared configuration, `FieldSolverPipeline`, runner and artifact writers. Keep public parsing and export formats outside backend discretization. |
| Analysis | `analysis/trajectory.py` for shared species/lifecycle reading, then the specific observable. Check full/minimal histories, historical layouts, units, cohorts and installed imports. |

Do not infer support for a model combination from the presence of two interfaces.
Define allowed integrators, boundaries, domains, CPU/GPU paths and output modes;
reject unsupported combinations through the existing validation/setup contracts.
Do not add a silent approximation or fallback that changes physical meaning.

## Configuration changes

Typed fields live in `src/core/config/types/`; loaders live in
`src/core/config/loader/`. String/enum mappings and supported generic CLI overrides
have separate conversion/utility owners. Update the relevant schema, effective
snapshot handling, semantic validation, defaults, help/reference and tests together.
Review both JSON runs and direct C++ callers. Schema acceptance alone does not
establish runtime support.

Database selectors must be applied before dependent data is loaded. Derived
schedules must be constructed only from validated finite inputs. Refer to
[configuration](CONFIG_GUIDE.md) for path rules and to [CLI usage](CLI_USAGE.md)
for supported overrides. Avoid a second decoder, field-support predicate or
termination-code table in a new caller. Shared process launching belongs in
`src/core/utils/Process`, which distinguishes launch failures from child exit
status and passes arguments without shell command construction.

## Tests and debugging

CTest registration is defined by the relevant `tests/**/CMakeLists.txt`. A test
source or build target can exist without an `add_test` registration. CUDA tests are
conditional. Python cases may be registered through CTest or run separately.
Use [the test inventory](../tests/README.md) and actual discovery for the build.
For example, build and run the existing RK4 target:

```bash
cmake --build build-dev --target test_rk4_strategy --parallel 2
ctest --test-dir build-dev -N -R '^test_rk4_strategy$'
ctest --test-dir build-dev --output-on-failure -R '^test_rk4_strategy$'
```

A bounded Python check of the shared analysis contract is:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 tests/integration/test_analysis_contracts.py .
```

Choose tests that answer the change's numerical and compatibility questions.
Include failure paths, known limiting cases, units and an independent expected
result. Test both initial invalid state and numerical boundary crossing where
relevant. Changes involving parallel state need serial/OpenMP checks; backend
changes need the appropriate backend evidence. Do not equate unit regression
coverage with scientific acceptance.

A Debug build can be run under a debugger with the same explicit configuration:

```bash
gdb --args build-dev/src/icarion_main --dry-run examples/ims/ims_basic.json
```

`--dry-run` checks startup/configuration, not trajectories. For numerical debugging,
retain the seed, effective snapshot, database/field identities, build information,
log and smallest failing input. Keep generated output outside source inputs.
Never treat a partial HDF5 file as a completed result.

Formatting follows `.editorconfig` and `.clang-format`; existing code also contains
older local conventions. Follow the surrounding interface names and unit suffixes
rather than rewriting unrelated files. The targeted FieldSolver Python lint is:

```bash
ruff check --no-cache validation/scripts/fieldsolver tools/fieldsolver_geometry_build.py schema/validator.py
```

This scope does not cover every Python file. FieldSolver pytest uses the
repository-owned `validation.scripts.fieldsolver.junit_subtests` plugin selected in
`pyproject.toml`; preserve that configuration and child-process import paths.
Use private cache/output directories when testing immutable source identities.

## Resources, output and compatibility

Test supported source-tree and installed use when changing imports, launchers,
configuration paths or databases. Runtime resources are installed below
`share/icarion` by default, including analysis, data, schemas and selected examples.
Validation is source-only; installed analysis must not import it. Example HDF5
artifacts are excluded from installation, so commands may require explicitly
created inputs. Full-only tools and custom installation prefixes need the
[documented resource layout](PACKAGING.md#installed-contents).
Keep input resources readable and outputs writable independently of the current
directory.

For HDF5 changes, inspect `OutputManager`, `hdf5Writer`, the
[format reference](HDF5_OUTPUT_STRUCTURE.md) and actual readers. Preserve completion,
per-ion time/termination and species-pool semantics. Reaction legacy NaN/0 sentinels
are intentional metadata, not missing finite two-body rates to replace. New output
must state units, shape and meaning. Test full and minimal modes and malformed
input where applicable.

## Scientific validation and provenance

Document the physical assumptions, governing equations, numerical method, units,
validity range and unresolved errors. A change to a model requires appropriate
analytical, convergence or reference-data evidence; performance alone is not
validation. Separate geometry, mesh, interpolation and timestep errors. Native
segment support and Cartesian field absorption have different meanings and must
retain their own tests. The [validation guide](../rtd/validation.md) describes the
scientific workflows and their limits.

Build information records an epoch from `SOURCE_DATE_EPOCH`, the base commit, or
zero for an archive without Git metadata. It records the origin explicitly.
This avoids compiler wall-clock timestamps; it does not prove reproducibility
across toolchains. Record source/dependency identities, compiler/options and actual
executable SHA256 separately. A configured Git state is not a live attestation of
later source changes. Keep reference inputs and expected values traceable rather
than updating acceptance thresholds to accommodate a failed change.

## Documentation and licensing

The introductory manual is in `rtd/`; detailed implementation/format references
are in `docs/`, with focused READMEs beside tools and examples. Link to the owning
reference instead of copying complete option tables. Use direct scientific English,
state limitations precisely and keep planned work out of current feature claims.
Check links, anchors, JSON fragments and command prerequisites. Documentation builds
use `mkdocs.yml` and `rtd/requirements.txt`:

```bash
python3 -m mkdocs build --site-dir /tmp/icarion-docs-preview
```

Choose a fresh writable output directory. Review warnings, including paths outside
the manual tree; successful generation alone does not verify scientific content.

C++ source under `src/` uses the project identity, SPDX identifier
`GPL-3.0-only` and copyright notice at the top of the file. Preserve existing
attribution and follow nearby maintained files for additions. The repository's
[LICENSE](https://github.com/ICARION-Project/ICARION/blob/main/LICENSE) contains GPLv3. Third-party dependencies retain their own
licenses. Header and version changes across unrelated files are not part of a
component change.
