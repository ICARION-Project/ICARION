# ICARION architecture

ICARION calculates ion trajectories from configured fields, gas environments,
collision models and reaction data. Host code uses C++20. Python tools prepare
some inputs and analyze HDF5 output. Components are selected by compiled factories
and setup code; there is no general runtime plugin loader. This page describes
implementation boundaries. The [introductory architecture page](../rtd/architecture.md)
explains the scientific workflow.

## Execution and dependencies

The normal CPU trajectory path is:

```text
JSON + CLI overrides + species/reaction databases
    -> ConfigLoader -> FullConfig -> main validation and effective snapshot
    -> ion generation -> IonEnsemble + PhysicsSetup
    -> SimulationEngine
         DomainManager / per-domain ForceRegistry / integration strategy
         collision handler / reaction handler
    -> OutputManager -> HDF5 writer
    -> analysis tools
```

Optional field preparation has a separate path:

```text
geometry recipe -> Python Geometry Builder + Gmsh -> mesh
FieldSolver JSON + geometry/mesh
    -> public config loader/bridge -> prepared problem -> selected backend
    -> Cartesian FieldArray, rotational RZ artifact or native tetrahedral artifact
    -> trajectory field provider
```

A solve can run through the standalone `fieldsolver` executable or through
configured preprocessing in `icarion_main`. Preprocessing calls the shared C++
FieldSolver runner in process; geometry construction launches the Python tool
through the shared process utility. A trajectory with existing fields does
not require a new solve. Geometry construction, solving, runtime sampling and
analysis remain separate operations.

## Module map

| Location | Responsibility and principal interfaces |
| --- | --- |
| `src/main/` | CLI orchestration; `setup/PhysicsSetup` builds physical modules; `setup/FieldSolverPreprocessor` prepares optional child-process jobs. |
| `src/core/config/` | Typed configuration, loaders, enum conversion, validation, waveforms and model configuration. |
| `src/core/types/` | `IonEnsemble`, `IonState`, particle views, vectors and grid storage. |
| `src/core/integrator/` | Engine scheduling, domains, lifecycle and output coordination; numerical strategies and boundary actions. |
| `src/core/physics/` | Forces, collisions, reactions, field sampling and space-charge models. |
| `src/core/io/` | HDF5 trajectories, field input, annotations and serialized metadata. |
| `src/fieldsolver/` | Public/prepared field problems, solver backends, geometry contracts, providers and artifact I/O. Some providers are used by the trajectory runtime. |
| `src/core/gpu/` | Conditional CUDA helpers and kernels. Their presence does not establish support for all CPU configurations. |
| `src/core/utils/`, `src/utils/` | Shared numerical, RNG, process, CLI and support code. |
| `analysis/` | Installed Python trajectory readers, selection, plots and derived observables. |
| `validation/`, `tests/` | Scientific comparisons and CMake/CTest or Python regression checks. They have different purposes and discovery rules. |
| `tools/`, `schema/`, `data/` | Standalone tools, JSON schemas/validator and physical databases. |

## Configuration and state ownership

`ConfigLoader::load` parses JSON and applies database-selection overrides before
loading dependent species and reaction data. Section loaders construct typed
configuration. `FullConfig::finalize_all` computes derived settings;
`SimulationConfig::compute_derived` validates its inputs before constructing the
output schedule. `FullConfig::load_databases` resolves explicit paths or searches
for the documented fallback databases. Reaction loading can depend on the selected
species database. Explicit paths are preferable for reproducible and installed use.

`ConfigOverride` owns the supported generic override dispatch and updates both
typed settings and the effective JSON snapshot. The normal main path also applies
CLI output, seed and reaction switches, finalizes as needed and checks the combined
validation result before simulation. JSON Schema checking is a separate Python
operation; the runtime loader is not a universal JSON Schema validator. Defaults,
loader rules, schemas and runtime checks must agree when a setting changes.
See [configuration](CONFIG_GUIDE.md) and [CLI usage](CLI_USAGE.md).

The main function retains its loaded configuration while setup modules are in use.
`SimulationEngine` stores a copy of `FullConfig` and rebinds each force registry's
domain pointer to that copy. This does not rebind every borrowed configuration
pointer in every model. `PhysicsSetup` retains loaded arrays and field models in
static vectors of `unique_ptr`; providers can borrow these arrays and registries
can borrow field models. `DomainManager` owns geometry, boundary actions and its
fallback field models. Keep referenced configuration and arrays alive through all
calls. The setup path does not promise concurrent construction of independent
simulations in one process.

`IonEnsemble` owns structure-of-arrays particle storage: positions, velocities,
physical properties, flags, clocks, species indices and the species pool. Its
collision and reaction views refer to this storage. `IonState` remains useful for
initialization, compatibility and selected scratch evaluations; the timestep loop
does not operate on a vector of `IonState` objects. A force-stage snapshot or
scratch ensemble is temporary numerical state, not an accepted trajectory state.

## Fields and forces

`IFieldModel` exposes electric fields in global coordinates, with optional magnetic,
trajectory, time-interval and conductor-geometry hooks. `AnalyticalFieldModel` and
`TIMSAxialFieldModel` implement selected instrument approximations. The domain loader converts `EN_Td` into an axial value or scaled waveform using
the gas density and length. The analytical model evaluates that axial setting at
runtime. Waveform `EN_Td` with time-dependent pressure requires explicit `axial_V`;
explicit axial voltage takes precedence. Analytical RF uses the configured phase
in its cosine. Time-dependent frequency in such a cosine
is not an accumulated phase integral. Coordinate transforms and geometry parameters
belong to the selected model, not to a universal instrument-independent formula.

`FieldProviderModel` adapts `IFieldProvider` to this interface. `PhysicsSetup`
selects a unity-scaled `GridFieldProvider` where applicable, or a
`CompositeFieldProvider` for scaled/superposed maps and supported analytical
overlays. `FieldArrayTermScaling` owns common term scaling. Cartesian sampling and
its `FieldSampleStatus` are defined by `fieldArrayLoader`; stored-field trilinear
interpolation and the supported trilinear-potential gradient have different
numerical properties. `load_field_array` translates HDF5 input exceptions into
`std::runtime_error` with file context. It does not turn damaged input into a
boundary event. See [the field format](FIELD_ARRAY_FORMAT.md).

`IForce::compute` reads an ensemble and ion index; `compute_soa` reads a
`ForceState`. `ForceRegistry` composes contributions. Electric force uses the
injected field model when available. Magnetic force and damping have separate
implementations. Boris treats magnetic rotation internally, so setup omits a
separate magnetic force for Boris. This division does not permit arbitrary force,
field and strategy combinations without checking their contracts.

## Integration, domains and termination

`IIntegrationStrategy` defines per-ion stepping and optional batch hooks. The
factory selects RK4, Dormand–Prince RK45 or Boris. RK45 has adaptive state and the
engine disables its OpenMP execution. Batch dispatch requires a compatible common
step across the participating ions. Coupled space charge uses synchronized RK
stages with field refresh; an unsupported stale-field fallback is rejected.

`SimulationEngine::process_timestep` updates dynamic environments and particle
caches, clips steps to the simulation horizon, prepares births/domain assignments,
updates space charge, and integrates. It then applies collisions and reactions
using the elapsed steps, finalizes particle lifecycle and advances engine time.
Sharp domain changes can leave collisions/reactions using the pre-step environment;
timestep convergence is needed. Recognized discontinuous field waveforms have a
restricted scheduling path: one CPU RK4 domain, zero birth times, no space charge
and no reactions. See [waveform integration](../rtd/waveform-time-integration.md).

`DomainManager` resolves containment, transitions and boundary intersections.
Lifecycle code commits flags, clocks and termination state. Production validation
rejects specular, diffuse and thermal reflection, although standalone reflection
actions exist. Their presence is not a supported production trajectory mode.

### Numerical Cartesian field absorption

The Cartesian provider reports `OutsideGrid` for positions outside grid bounds and
`InvalidMask` for an unusable interpolation stencil. Only these statuses are
eligible for `FieldSampleAbsorption`, through `is_absorbable_field_status`.
Invalid coordinates, non-finite field data and unrelated numerical failures remain
errors. The default policy is `error`; `zero` permits zero field only for
`OutsideGrid`.

The `absorb` policy is restricted to one non-TWIMS absorbing CPU RK4 domain without
space charge or reactions, and excludes native FEM/RZ providers. It uses per-ion
integration instead of the RK4 batch shortcut. RK4 checks the weighted endpoint
through the same field model before committing position or velocity; intermediate
stages use that model as well. This adds an endpoint field evaluation to each
completed absorbing step and can cost more than the batch path. Existing `error`
and `zero` paths do not acquire this endpoint evaluation.

The engine catches only the typed absorption event. A position already outside
field support at step start is an error. A numerical crossing retains the last
accepted position and velocity, records death at step-start time and deactivates
the ion. There is no exact crossing localization or physical conductor-contact
accuracy claim; termination depends on timestep and field representation.
`NumericalFieldBoundaryCode` in `IonEnsemble.h` owns the serialized status values:
0 means no numerical field-boundary termination, 1 means outside grid, and 2 means
masked stencil. See [boundary conditions](../rtd/boundary-conditions.md) and
[HDF5 output](HDF5_OUTPUT_STRUCTURE.md).

### Native tetrahedral fields and physical contact

Full builds can evaluate native P1/P2 potential and its gradient on affine
tetrahedra without Cartesian resampling. The native artifact reader validates the
format, mesh and geometry contract. Native physical contact uses the supplied
conductor geometry and event-aware cylinder step, separately from Cartesian
numerical absorption. Its production scope is one absorbing CPU RK4 domain,
without space charge or reactions, in global coordinates. Supported term scaling
and geometry restrictions are specified in [the native artifact reference](NATIVE_FEM_ARTIFACT.md).

The contact approach checks support along the connected segment through the mesh.
`TetSegmentSupport` uses OpenSSL BIGNUM arithmetic for exact comparisons of the
stored binary64 coordinates; it can span connected tetrahedra and rejects gaps.
This computational support check does not establish exact physical geometry or
trajectory accuracy. Native P2 potential still uses affine geometric elements.
Mesh, geometry and timestep convergence remain scientific requirements.

## Collisions, reactions and space charge

`ICollisionHandler` updates an `IonCollisionData` view using a supplied environment,
elapsed time and per-ion `PhysicsRng`. Its factory selects the implemented collision
models; deterministic damping is a force. Geometry-resolved collisions and
interaction-potential models have their own geometry/precomputation requirements.
See [collision models](COLLISION_MODELS.md).

`IReactionHandler` updates an `IonReactionData` view using the selected databases
and environment. The CPU stochastic handler uses atomic reaction/lookup counters
and synchronized warning bookkeeping. Snapshots of separate counters during a run
are not an atomic transaction; reset belongs outside concurrent handling.
These mechanisms do not certify every handler or CUDA statistic as thread-safe or
complete. See [reactions](../rtd/reactions.md).

`ISpaceChargeModel` separates charge-field construction from force evaluation.
Direct means a free-space model; grid uses homogeneous Dirichlet transport-domain
walls. `auto` selects direct below 1000 ions and requires an explicit physical model
at larger counts. It does not change boundary conditions silently. Grid coupling to
FieldArray electrodes and runtime GPU space charge are rejected. The experimental
Full-only `fem_reaction` model is a distinct P1 vacuum, fixed-Dirichlet coupling with
verified electrode/mesh provenance and synchronized RK4/RK45 stages. It is not
general P2 electrode response. See [space charge](../rtd/space-charge.md) for all
restrictions and energy definitions.

## CPU, CUDA and reproducibility

OpenMP is optional. Runtime flags control eligible loops; batch RK4, collisions and
reactions have different parallel paths. Collision failures are collected outside
parallel work; RK4 batch failures restore position/velocity arrays before rethrow.
These bounded mechanisms are not a guarantee of transactional rollback for every
operation. HDF5 output is coordinated by the engine outside those ion loops.

The engine owns persistent per-ion RNG streams; `RngUtils` seeds and remaps them
when the ensemble changes. `DomainManager` also has boundary RNG state. Reusing a
seed alone does not establish reproducibility across changed particle ordering,
algorithms, backend, compiler or dependencies. Record these along with effective
inputs and executable identity.

CUDA is experimental. `GPUIntegrationStrategy` wraps a CPU strategy and checks
batch, domain, threshold, force and uploadable-grid constraints. Non-grid and
snapshot-only fields fall back to CPU; they must not be interpreted as valid
zero-field GPU calculations. Collision/reaction wrappers have separate dispatch
rules. Strict GR-HSS records a whole-handler CPU fallback rather than substituting
HSS physics. GPU reaction counts and history have documented limitations. CUDA
compilation, a fallback and a CPU test pass do not establish numerical equivalence
for a requested scientific calculation.

## Field preparation, output and analysis

FieldSolver public parsing, shared defaults, configuration bridging and
`PreparedFieldProblem` are separate from backend discretization/solution.
`FieldSolverRunner` selects rotational finite differences, rotational FEM or
imported tetrahedral FEM, and dispatches requested artifact writers. The Python
Geometry Builder uses Gmsh for the supported primitives and Boolean operations;
it is not a general CAD importer. Exporting a Cartesian map adds sampling and
interpolation error. Native and Cartesian artifacts have different provenance
contracts; the generic replay tool is not a native-artifact replay guarantee.
See [FieldSolver](../rtd/fieldsolver.md) and [P2 FEM](../rtd/fieldsolver-p2.md).

`OutputManager` owns scheduling and buffering; `hdf5Writer` owns dataset and
metadata serialization, including completion records. An existing HDF5 file does
not prove successful completion. The complete local species pool accompanying a
numeric trajectory/final-state group owns its index mapping. Filtered species
metadata is not a substitute. Reaction metadata declares `reaction_summary_v1`,
base-rate units, order and model; some legacy fields use NaN/0 when inapplicable.
Readers must respect those meanings rather than assume all rates are two-body.

`analysis/trajectory.py` owns shared species decoding and birth/death predicates.
The validation HDF5 helper delegates to it, and installed analysis does not import
source-only validation. Historical string histories and supported numeric/pool
layouts are read explicitly; malformed mappings raise errors. Nonnegative death
times are recorded deaths, including zero; activity reconstructed from clocks uses
birth <= time < death, with negative death meaning no recorded death. Explicit
producer completion flags/counts take precedence in final summaries. Some analysis
observables use geometric or sampled cohorts instead of lifecycle survival; shared
readers do not make those observables interchangeable. See [analysis](../analysis/README.md).

The standalone `ccs_precompute`, `ehss_samples_precompute`,
`ehss_offline_precompute` and `interaction_potential_precompute` targets prepare
collision inputs. The EHSS tools are compatibility entry points. Their existence
does not add a separate supported runtime collision model.

## Architectural principles and limits

Use existing typed settings, status enums, model interfaces and shared readers as
authorities within their scope. Keep physics, numerical trial state, lifecycle
commitment and serialization distinct. These are development principles, not a
claim that every subsystem has one immutable global configuration or identical
resource ownership. Compiled factories, adapters, copied derived settings and
legacy compatibility paths coexist.

A changed interface requires inspection of callers, borrowed lifetimes, validation,
output readers, installation and relevant scientific comparisons. Preserve format
compatibility deliberately; additive HDF5 datasets and explicit reader support do
not guarantee every external script will accept new semantics. Build identity uses
a deterministic epoch, but does not guarantee byte equality across toolchains.
The [developer guide](DEVELOPERS_GUIDE.md) explains practical changes and checks.
