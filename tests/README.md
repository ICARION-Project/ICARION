# Software regression tests

CMake/CTest and Python tests check defined software and numerical contracts.
[Scientific validation](../validation/README.md) additionally needs physical references,
observables, uncertainty and applicable criteria. A test source, a registered CTest,
a Catch2 case, a pytest parameter expansion, an assertion and a completed run are
different inventory units. No test-count total alone establishes acceptance.

## Configure, discover and run

Use C++20, CMake >=3.19 and the build dependencies in
[the developer guide](../docs/DEVELOPERS_GUIDE.md#source-and-build-environment).
Enable `ICARION_BUILD_TESTS`; Catch2 >=3 and the instrument test's nlohmann-json
headers are required. Python regressions need their corresponding requirements.
Full is the default; `ICARION_BUILD_CORE_ONLY=ON` selects a separate Core build.
CUDA tests require a CUDA-enabled build and suitable hardware where assumed.

After building the relevant targets, inspect and run from the source root:

```bash
ctest --test-dir build -N
ctest --test-dir build --output-on-failure -R '^(AnalysisContracts|NumericSpeciesReader)$'
```

For structured discovery:

```bash
ctest --test-dir build --show-only=json-v1
```

Discovery can succeed in a configured tree whose executables have not been built.
It is not a test pass. Build the required targets before execution. CTest also invokes
Python/scripts and fixtures; its entries are not all standalone C++ binaries.
`ctest -j` runs independent test processes concurrently; it does not enable OpenMP
inside a simulation. Check output ownership, memory and shared fixtures before
parallel execution. Preserve fresh logs and process statuses.

## Current registration and layout

With tests ON, CUDA OFF and Python available, the current source graph discovers
104 Full and 96 Core CTests. The JsonLogging registration contains 19 internal logging cases. The separate
standalone Python acceptance inventory contains 484 distinct nodes; those logging
cases are not added to that count. These are configuration-specific discovery counts,
not executed-case or assertion totals. Reconfigure and discover after a change;
do not carry these numbers into a different source/build identity.

| Directory | Representative registered coverage |
| --- | --- |
| `unit/` | IonEnsemble, engine SoA, domain lookup and SoA/OpenMP benchmarks. Benchmarks can take longer than unit tests. |
| `config/` | Loaders, overrides, waveforms, species/reactions/ions, schemas, FieldArray terms, analytical fixture and Full-only FieldSolver loader. |
| `io/`, `utils/` | HDF5 writer/full-minimal compatibility, annotations, hashes and Full-only field writer. |
| `physics/forces/` | Force composition, analytical/provider fields, RF/reduced-field behavior and documentation/audit regressions. |
| `physics/collisions/` | HSS/GR-HSS geometry, kinematics, sampling, precompute/schema contracts, energy, mixture and IPM tests. |
| `physics/reactions/` | Stochastic handler/factory, mixtures and CPU SoA parity; conditional GPU parity. |
| `physics/spacecharge/` | Direct/grid/factory, deposition/Poisson, synchronized coupling and hardening. Full-only fixture sections are conditional. |
| `physics/fieldsolver/` | Full-only public/backend/artifact/native/P1/P2 analytical contracts. A single executable can contain many cases. |
| `integrator/` | RK4/RK45/Boris, engine clocks, domains, lifecycle, boundary actions, RNG compaction, switching and ring contact. |
| `integration/` | Main/config/output/preprocessor workflows, Python readers, endpoint absorption, output contracts and examples. |
| `gpu/` | Conditional CUDA helper/kernel tests; these do not add a general supported production GPU model. |

The eight additional Full registrations are `FieldSolverConfigLoader`,
`FieldSolverContracts`, `FieldWriter`, `FieldSolverPreprocessor`, `TwimsFieldDomain`,
`FieldSolverPortableProject`, `NativeTetFieldWorkflow` and
`FieldSolverEinzelLensExample`. Core also has `SpaceChargeGPUModelTest` for
availability behavior; that does not make runtime GPU space charge supported.
Other tests may compile different internal sections under Full/Core even when
the CTest name is the same.

CMake under collision, reaction, integrator and GPU directories conditionally adds
CUDA tests, including integration/interpolation, collision/reaction parity and helper
boundaries/space-charge/damping. The CPU discovery counts exclude those branches.
Some tests assume a device rather than skip; hardware absence is not parity evidence.

## Fixtures and recent regressions

`FieldArrayE2EFixture` generates and verifies the analytical map under the test build
directory; `FieldArrayE2E` declares that fixture dependency. It is not a requirement
to overwrite the source examples. Other integration tests generate private fields,
configurations or HDF5 data and need a matching built main/fieldsolver executable.

Keep these registered contracts in the inventory when changing related components:

- `DocumentationCorrections` and `ReleaseAuditRegressions`: supported/rejected
  configuration, waveform/phase and analytical/interface regressions.
- `ConfigLoader`, `ConfigOverride` and loader tests: database selection, snapshots,
  semantic validation and invalid schedule/configuration handling.
- `test_rk4_strategy`, `FieldModelProvider`, `AbsorbRk4Endpoint`: stages/endpoint,
  typed field-support failures, initial-state rejection, retained state/time/reason
  and unaffected ions. The endpoint integration case exercises serial and OpenMP.
- `StochasticReactionHandler`: concurrent CPU reaction statistics and existing
  reaction behavior; no universal CUDA statistics claim.
- `HDF5Writer`, `HDF5WriterV2`, `FieldArrayEmbedding`, `CollisionResultContract`:
  output metadata/species pools, compatibility and input/diagnostic contracts.
- `AnalysisContracts` and `NumericSpeciesReader`: shared numeric/string species
  histories, malformed mappings, birth/death semantics and analysis populations.
- `WaveformRK4`, `RingContacts`, `NativeTetFieldWorkflow` and native FieldSolver
  cases: scheduling, connected segment support and physical-contact restrictions.

Standalone reader checks use an explicit source root:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 tests/integration/test_analysis_contracts.py .
PYTHONDONTWRITEBYTECODE=1 python3 tests/integration/test_species_reader.py .
```

These do not replace end-to-end producer, installed-resource or scientific tests.
Packaging checks live partly in `.github/workflows/release-packages.yml`; installed
resource layouts, launchers and platforms require actual package checks outside the
basic CTest count. The FieldSolver workflow is path-filtered and has additional
scientific stages. A CI workflow file is a plan, not an execution receipt.

## Python tests and source-only diagnostics

FieldSolver pytest includes contract, gate, schema, analytical/reference and mock
regressions. Collection requires the scientific dependencies in
`requirements-fieldsolver-validation.txt` as well as pytest and the configured
repository-owned JUnit plugin. Read `pyproject.toml`; disabling third-party plugin
autoload does not remove that explicit plugin requirement.

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -m pytest validation/scripts/fieldsolver/tests --collect-only -q
```

Current collection expands 458 pytest cases with the required environment. It
executes none. A different dependency/source identity can change or fail collection.
A full run can invoke substantial field/reference fixtures; choose a bounded subset
when answering a specific regression question.

The additional `validation/scripts/tests/test_framework_contracts.py` is outside
that FieldSolver directory and outside CTest registration. Other diagnostic collision
sources and `integrator/quarantined/test_integration_batch_dt.cpp` are not automatically
CTest runs. Consult actual `add_executable` and `add_test` declarations rather than
assuming a file is registered. Some targets are build-only diagnostics.

<a id="known-test-inconsistency"></a>

### Framework and validation-helper regressions

The framework field-method regression evaluates both `enum` and `const` schema
constraints. It checks that default/legacy Cartesian selectors do not select native
FEM implicitly, and that explicit native selection rejects legacy-only options.
It does not require production schema changes to match an outdated enum inventory.

`validation/scripts/tests/test_validation_helpers.py` checks analytical Orbitrap
frequencies, species/mass selection and equivalent string/numeric histories, import
and standalone behavior, singular-analyzer compatibility, negative/zero/positive TIMS
terminations, unchanged positive-proxy gates and schema mutation controls.
These 18 cases are outside the 458-case FieldSolver directory collection and are
not additional CTest registrations. Run the complete focused Python group with:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -m pytest validation/scripts/fieldsolver/tests/test_scientific_claims.py validation/scripts/tests/test_framework_contracts.py validation/scripts/tests/test_validation_helpers.py -q
```

This selects 47 existing claim/framework cases and 18 helper regressions. None of
these discovery numbers counts the full scientific acceptance campaign as executed.

## Evidence and scientific acceptance

Keep commands, return codes, discovered names, actual testcase nodes and source/
executable/input hashes. Release evidence helpers require nonempty, consistent JUnit
inventories and reject failures/errors/skips; a console “passed” line is insufficient.
Catch2 hidden or may-fail cases and unregistered diagnostics need explicit accounting.
Use new CTest control/log directories when reusing immutable historical build evidence.

Reconcile a changed source/test graph with source/import, test-list and model-specific
evidence bindings. Do not change those bindings implicitly or substitute successful
smoke tests for required scientific, platform/package or strict documentation checks.

## Ballistic OpenMP benchmark

`benchmark_openmp_soa` propagates 20,000 noninteracting ions at 100 m/s for
5 microseconds with a 1 ns timestep. The initial cloud is inside the configured
10 mm radius, 100 mm long cylinder. No forces or collision handler are installed.
This measures the SoA engine, including initialization and HDF5 output. The legacy
input arm additionally times conversion into the same SoA engine.

Elapsed intervals use `std::chrono::steady_clock` and double milliseconds. The
three measured SoA rounds request [1,2,4], [2,4,1] and [4,1,2] workers. Every
sample is reported; the median per count defines speedup and efficiency. Both
strict requirements remain: four-worker speedup >0.8 and efficiency >20%.
The legacy 1/4 comparison and conditional eight-worker diagnostic are retained.
CTest registration and its 180-second timeout are unchanged.

Outside each timer, the benchmark checks authoritative DomainManager membership,
born/active flags, actual requested team size, final ballistic states, exact
one-/multi-worker state equivalence, termination records and HDF5 completion.
The nominal 5000 steps retain the qualified floating-point residual batch.
Each arm retains its HDF5 file in a separate subdirectory of
`/tmp/openmp_bench_<pid>`. This benchmark's temporary-path/process-ID convention
currently targets POSIX execution; an OpenMP-enabled native Windows benchmark
requires separately reviewed portability work. Performance samples require a
quiescent host and remain hardware dependent. They are not collision-model or
physical-contact validation.
