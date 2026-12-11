# Experimental CUDA architecture

CUDA code exists for selected integration, collision and reaction operations. Its
presence and successful compilation do not establish hardware qualification or
CPU/GPU equivalence. CPU scientific support and configuration restrictions remain
as described in [architecture](ARCHITECTURE.md), [collisions](COLLISION_MODELS.md),
[reactions](../rtd/reactions.md) and [space charge](../rtd/space-charge.md).
This reference describes actual dispatch and implementation limits, not performance
or accuracy guarantees.

## Build and initialization

`USE_GPU_ACCEL=ON` requests CUDA compilation and defines `ICARION_USE_GPU`.
Host C++ remains C++20; CUDA translation units use the configured C++17 standard.
The build requires the CUDA toolkit and cuFFT. NCCL is optional and its absence
excludes the associated multi-GPU source. Architecture defaults are supplied only
when `CMAKE_CUDA_ARCHITECTURES` is unset. Use
[the build reference](PACKAGING.md#windows-source-builds-and-cuda) for dependencies
and options; no universal minimum toolkit or hardware acceptance follows from them.

`simulation.enable_gpu` influences compiled factories. Integration, collision and
reaction wrappers create their own `GPUContext`/helper paths. Their application
constructors request device 0; there is no general CLI device-selector interface.
`GPUContext::create` checks availability and device range, sets the CUDA device and
creates a stream. Failed creation returns no context/helper or is caught by the
wrapper, allowing its CPU path where implemented.

`SimulationEngine::initialize_gpu` is a separate legacy path that returns early.
Its diagnostic identifies only the disabled engine-owned initialization and states
that independently selected GPU wrappers retain their own dispatch and CPU fallback
rules. Inspect the selected strategy/handlers and dispatch conditions to identify
the actual backend; a strategy name containing “GPU” does not establish GPU use.

## Dispatch boundaries

| Operation | Implemented path | Restrictions and qualification limits |
| --- | --- | --- |
| Integration | `IntegrationStrategyFactory` can wrap RK4/RK45/Boris in `GPUIntegrationStrategy`. Batch helpers and kernels exist. | Engine needs compatible uniform dt. Wrapper checks a single participating domain, threshold, one electric force, provider and force mix. Per-ion calls use the CPU strategy. Kernel availability is not parity evidence. |
| Electric field | Eligible grid-backed `FieldArray` can be uploaded to CUDA textures. | Only a `GridFieldProvider` with a real uploadable array passes the wrapper. Analytical, composite/native and snapshot-only providers fall back to CPU. Texture sampling is a separate numerical contract. |
| Magnetic/damping | Kernels/helpers expose constant-field or damping operations. | Wrapper rejects a magnetic force; damping needs explicit helper/strategy setters not wired from normal configuration. Do not equate helper APIs with supported application combinations. |
| HSS collisions | `GPUCollisionHandler` gathers a batch for `GPUCollisionHelper`. | Threshold/availability/handler rules apply. GPU and CPU RNG streams and diagnostics differ. |
| GR-HSS | Strict multi-site production factory keeps the reference CPU handler and records whole-handler fallback when CUDA was requested. | Legacy EHSS device geometry plumbing is not an implemented/qualified strict GR-HSS kernel. |
| Reactions | `GPUReactionHandler` delegates eligible uniform-dt batches to `GPUReactionBackend`; per-ion calls use its CPU handler. | Device species updates and host property updates exist, but batch events are omitted from the CPU statistics exposed by the wrapper. No complete event-history/equivalence claim. |
| Space charge | Legacy GPU/P3M helpers exist in source. | Runtime `gpu`/`enable_space_charge_gpu` requests are rejected by the factory. They do not automatically fall back to an equivalent electrostatic model. |
| Boundaries | Cylindrical absorption helper exists. | It is not the production engine boundary dispatcher. Native contact and Cartesian absorb have their own CPU configuration restrictions. |

Default integration/collision thresholds are 5000 ions in their wrapper interfaces;
other paths have their own parameters. Small batches or unsupported cases can use
CPU. A fallback retains that CPU implementation's semantics; it does not prove that
a previously eligible GPU batch produced the same result.

## Particle storage and transfers

The accepted simulation state lives on the host in `IonEnsemble` arrays. Integration
and collision wrappers gather selected active ions into temporary `IonState` vectors
and map returned values to their ensemble indices. Device `IonStateGPU` stores
separate arrays, including double positions, velocities, mass and charge, and integer
identity/state fields. There is no universal direct upload of the ensemble itself.
Reaction batches instead upload species/domain indices and active/born flags, then
copy back species indices and update host mass/charge/CCS/mobility as available.

Contexts own streams. Helpers own or manage their device buffers, capacity and field
textures, releasing them in cleanup/destructors; wrappers retain CPU fallbacks.
Async transfers and kernel launches use streams, and helpers synchronize before
using downloaded results. Allocation/transfer/synchronization and error handling
are path-specific; not every raw CUDA call is checked in the same way. This is not
a general transactional rollback or multi-stream concurrency guarantee.

Host/device gathering, uploads, downloads and synchronization can dominate a small
batch. No speedup or optimal threshold is promised. Measure an independently
qualified configuration rather than using a general scaling table.

## FieldArray numerical contract

The upload validator requires a consistent finite Cartesian array, uniform spacing
and an all-valid mask. It rejects masked/nonuniform/incomplete maps rather than
uploading them as supported fields. The conversion uploads stored Ex/Ey/Ez into
single-precision textures. It does not upload potential coefficients, native geometry
or magnetic components from a Cartesian FieldArray.

The device interpolator uses texture coordinates and its own bound test, returning
zero when no field is present or beyond that device bound. This is not the CPU
checked-sampling `FieldSampleStatus`, mask or `error`/`zero`/`absorb` policy mechanism.
It does not reproduce the CPU `trilinear_phi_gradient` choice by uploading phi.
The wrapper's provider/upload guards must be distinguished from low-level helpers,
which can operate without an uploaded field. Unsupported providers do not cause the
application wrapper to deliberately dispatch a zero-field trajectory.

Do not use the device's zero return to conceal invalid field support or assume it
implements physical conductor contact. CPU field-boundary absorption is restricted
to the supported CPU RK4 configuration. Use the qualified CPU path for contracts
not established on CUDA. Even inside supported grid bounds, float textures and
hardware interpolation do not imply double-precision CPU interpolation parity.

## Integrators, randomness and statistics

RK4, adaptive RK45 and Boris kernels are separate implementations. CUDA RK45 has
its own parameters, error calculation, accepted-solution and maximum-substep logic;
it is not the CPU strategy executed on another processor. A batch interface does
not itself establish that every adaptive path reaches the requested horizon.
Finite-step/horizon behavior needs configuration-specific evidence before a
scientific claim.

Collision helpers own device cuRAND states, initialized from the supplied seed and
index. Reaction batches own XORWOW states and do not consume the supplied host RNG
pool; growth can reinitialize device states. CPU per-ion RNG continuation, particle
compaction/order and GPU streams are not automatically identical. Equal seeds are
not a cross-backend reproducibility certificate.

GPU reaction kernels apply their implemented reaction selection and return species
updates. `GPUReactionHandler::get_stats`/`reset_stats` forward to the wrapped CPU
handler; GPU batch events are not accumulated there. CPU fallback statistics and
GPU batch activity must not be conflated. The corrected CPU reaction counters do
not repair this omission. Collision monitoring also has explicit incomplete-batch
accounting. Neither diagnostic logs nor these counters provide a full GPU event
history.

## Tests and interpretation

Conditional CMake tests cover integration, field interpolation, HSS/mixtures,
reactions and device helpers. Some expect a CUDA device; helper tests can cover
features rejected in the production factory. CPU-only availability tests are not
GPU executions. See [the test inventory](../tests/README.md) for registration and
the distinction between discovery and completed runs.

Before using CUDA evidence scientifically, identify the actual GPU, compiler/toolkit,
source, executable, selected path, field contract, precision, seed and fallback
behavior. Apply the model's existing numerical/statistical acceptance criteria.
No universal CPU/GPU equivalence, complete GPU reaction statistics, strict GR-HSS
CUDA scattering or production GPU space charge is established by this architecture.
